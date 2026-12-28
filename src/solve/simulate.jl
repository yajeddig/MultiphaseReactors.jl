# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    EventRecord

An event that occurred during a simulation: `time`, `kind` (`:addition`, `:withdrawal`,
`:control`, `:appearance`, `:exhaustion`, `:renewal`, `:freeze`, `:release`), `name` of
the solid, component or event, and a
`value` (amount of reagent added by a controller, fraction withdrawn, amount that the
particles of an exhausted solid would hold when a feed brings it again; `NaN` otherwise).
"""
struct EventRecord
    time::Float64
    kind::Symbol
    name::String
    value::Float64
end

"""
    IntegrationFailure

Thrown by [`simulate`](@ref) when the solver stops before the end: `retcode` of the
solver, `time` and `state` where it stopped, `events` recorded until then and names of
the `frozen` components at that time.
"""
struct IntegrationFailure <: Exception
    retcode::Symbol
    time::Float64
    state::Vector{Float64}
    events::Vector{EventRecord}
    frozen::Vector{String}
end

function Base.showerror(io::IO, failure::IntegrationFailure)
    print(io, "the integration stopped: ", failure.retcode, " at t = ", failure.time, " after ",
        length(failure.events), " events")
    isempty(failure.events) || print(io, " (last: ", failure.events[end].kind, " of ",
        failure.events[end].name, " at t = ", failure.events[end].time, ")")
    isempty(failure.frozen) || print(io, "; frozen components: ", join(failure.frozen, ", "))
end

"""
    Simulation

Result of [`simulate`](@ref).

- `model`: the [`ReactorModel`](@ref).
- `solution`: the solution object of the ODE solver (`solution.t`, `solution.u`,
  `solution.stats`, interpolation `solution(t)`).
- `events`: [`EventRecord`](@ref)s, in order.
- `element_error`: largest relative deviation of the element balance over the saved
  states (reactor content minus net inputs, against the initial content or, for an
  element brought from outside, against what has come in).
- `charge_error`: largest relative charge imbalance of the solution.
- `ionic_strength`: largest ionic strength (mol/kg) over the saved states.
- `time_outside_domain`: time spent above the largest ionic strength of the activity
  model ([`max_ionic_strength`](@ref)), from the saved states.
- `repairs`: number of steps after which the species of a component present as a trace
  were recomputed from its total, because the step had left them without relation to it.
  The state is then modified outside the solver; zero in a simulation that needed none.

Use [`aqueous_state`](@ref), [`solid_amount`](@ref) and [`extent`](@ref) to read it.
"""
struct Simulation{M<:ReactorModel,S}
    model::M
    solution::S
    events::Vector{EventRecord}
    element_error::Float64
    charge_error::Float64
    ionic_strength::Float64
    time_outside_domain::Float64
    repairs::Int
end

# Without a number of repairs: none.
Simulation(model::ReactorModel, solution, events::Vector{EventRecord}, element_error::Real, charge_error::Real,
    ionic_strength::Real, time_outside_domain::Real) =
    Simulation(model, solution, events, element_error, charge_error, ionic_strength, time_outside_domain, 0)

function Base.show(io::IO, simulation::Simulation)
    stats = simulation.solution.stats
    print(io, "Simulation(", simulation.solution.retcode, ", ", stats.naccept,
        " steps accepted, ", stats.nreject, " rejected, ", length(simulation.events), " events, ")
    simulation.repairs == 0 || print(io, simulation.repairs, " repairs of the species of a trace, ")
    print(io, "element balance ", round(simulation.element_error; sigdigits = 2), ")")
end

const BALANCE_TOLERANCE = 1e-8
const SOLID_TOLERANCE = 1e-6
"""
A component is frozen, and a solid is taken as exhausted, when its amount falls below
`FREEZE_FACTOR` times its absolute tolerance. At 100 times the tolerance the integrator
still resolves the amount to about 1 %; below, it is only numerical noise.
"""
const FREEZE_FACTOR = 100.0
"""
An age class is taken as exhausted when its particles hold less than this fraction of
what they held intact: their size is then under 5 % of what it was. A class empties at
every window, and the amount of shrinking particles nears zero as the cube of the time
left: the solver follows it with steps in proportion to that time, about one step per
factor of two. Down to the threshold of the other solids (1e-8 for the usual tolerance)
that took 10 to 13 steps per class and per window on example 7; down to 1e-4 it takes
half of them. What is left reacts at once, as for any solid: 1e-4 of the amount of a
class, at most 5 % of the life of a particle too early. The class that is the last of its
solid to hold particles keeps the threshold of the other solids: the exhaustion of the
solid is dated as before.
"""
const CLASS_EXHAUSTION = 1e-4

# Values of a state, a time or a number that may carry derivatives (dual numbers).
plain(x::Real) = ForwardDiff.value(x)
plain(u::AbstractVector{Float64}) = u
plain(u::AbstractVector) = ForwardDiff.value.(u)

function algebraic_residual(u::AbstractVector, model::ReactorModel, runtime::Runtime)
    L = model.layout
    arguments = (model.equations, view(u, L.solutes), exp(u[L.water]), view(u, 1:L.nc), model.scale)
    residual = any(runtime.frozen) ?
               speciation_residual(arguments...; masked = runtime.masked, held = runtime.held) :
               speciation_residual(arguments...)
    return maximum(abs ∘ plain, residual)
end

# Algebraic unknowns that carry the derivatives of the totals: the implicit function
# theorem applied to the speciation equations at their solution `y`,
# `dy = -(∂F/∂y)^-1 (∂F/∂totals) dtotals`.
function implicit_unknowns(model::ReactorModel, y::Vector{Float64},
    totals::AbstractVector{D}) where {Tag,N,D<:ForwardDiff.Dual{Tag,Float64,N}}
    ns = length(y) - 1
    residual(unknowns, amounts) = speciation_residual(model.equations, view(unknowns, 1:ns),
        exp(unknowns[end]), amounts, model.scale)
    jacobian = ForwardDiff.jacobian(unknowns -> residual(unknowns, plain(totals)), y)
    sensitivity = residual(D.(y), totals)
    partials = [ForwardDiff.partials(sensitivity[i], k) for i in eachindex(y), k in 1:N]
    change = -(jacobian \ partials)
    return [D(y[i], ForwardDiff.Partials(ntuple(k -> change[i, k], N))) for i in eachindex(y)]
end

"""
    make_consistent!(u, model[, runtime]; tolerance = 1e-8) -> AqueousState

Recompute the algebraic unknowns of the state `u` from its totals with the speciation
solver of the package, then check the residual of the algebraic equations. Throws an
error above `tolerance`: the consistency of the state is the responsibility of the
package, not of the ODE solver, at the start and after every event.
"""
function make_consistent!(u::Vector{T}, model::ReactorModel,
    runtime::Runtime = idle_runtime(model, 0.0, T); tolerance::Real = 1e-8) where {T<:Real}
    L = model.layout
    state = speciate(SpeciationProblem(model.system, model.equations.model, plain(u[1:L.nc]);
        temperature = model.temperature, logk_source = model.logk_source))
    unknowns = [log.(state.molalities[model.equations.solutes]); log(state.water_mass)]
    polish_unknowns!(unknowns, model, runtime, plain(u[1:L.nc]), tolerance)
    # When the state carries derivatives, the algebraic unknowns get those implied by
    # the totals.
    consistent = T === Float64 ? unknowns : implicit_unknowns(model, unknowns, u[1:L.nc])
    u[L.solutes] .= consistent[1:end-1]
    u[L.water] = consistent[end]
    runtime.held .= u[L.solutes]
    residual = algebraic_residual(u, model, runtime)
    residual <= tolerance || error("inconsistent state: the residual of the algebraic " *
                                   "equations is $residual, above the tolerance $tolerance")
    return state
end

# The speciation converges on residuals scaled by the current totals, the reactor checks
# them on its own scale, fixed at the start: for a component that has grown by orders of
# magnitude the second criterion is the stricter one. A few Newton iterations on the
# residual of the reactor bring the unknowns within it.
function polish_unknowns!(unknowns::Vector{Float64}, model::ReactorModel, runtime::Runtime,
    totals::Vector{Float64}, tolerance::Real)
    ns = length(unknowns) - 1
    held = plain(runtime.held)
    residual(y) = any(runtime.frozen) ?
                  speciation_residual(model.equations, view(y, 1:ns), exp(y[end]), totals, model.scale;
        masked = runtime.masked, held = held) :
                  speciation_residual(model.equations, view(y, 1:ns), exp(y[end]), totals, model.scale)
    for _ in 1:3
        value = residual(unknowns)
        maximum(abs, value) <= tolerance / 10 && break
        step = ForwardDiff.jacobian(residual, unknowns) \ value
        all(isfinite, step) && maximum(abs, step) < 1 || break
        unknowns .-= step
    end
    return unknowns
end

# Amount of each component that the species of a state carry, mol.
function carried_amounts(model::ReactorModel, u::AbstractVector)
    eq, L = model.equations, model.layout
    water = exp(plain(u[L.water]))
    carried = zeros(L.nc)
    for (j, a) in enumerate(eq.solutes)
        molality = exp(plain(u[L.solutes[j]]))
        for c in 1:L.nc
            eq.stoichiometry[a, c] == 0 || (carried[c] += water * eq.stoichiometry[a, c] * molality)
        end
    end
    return carried
end

"""
    restore_species!(u, model, runtime, components; tolerance = 1e-8) -> Bool

Recompute the algebraic unknowns of the state `u` when the species of one of the
`components` no longer carry its total: less than half of it, or more than twice. Returns
true if the state was changed. [`simulate`](@ref) counts these repairs
(`simulation.repairs`): each one modifies the state outside the solver.

The balance of a component is checked on a scale fixed at the start, never below 1e-4 mol
per kg of water. For a component present as a trace (1e-12 mol when it has just been
released) this check sees nothing, and one linearised stage of the solver can send the
logarithms of its species thousands of units away: when the trace is produced by a
reaction whose rate has a kink (a proportional regulation that starts), the stage gives a
total that is negative by more than the trace, within the tolerance of everything else.
The molalities then underflow to zero, the balance of the component no longer depends on
its unknowns, the error estimate does not see them and the step is accepted. From there
the matrices of the solver are singular: every trial step is rejected, the step falls to
the resolution of the time and the integration stops ("Unstable"). The totals of such a
state are right: its species are recomputed from them, as after an event.

The components are those that can be frozen: a component that a species can produce (H+
through OH-) has a total that does not measure what its species hold.
"""
function restore_species!(u::AbstractVector, model::ReactorModel, runtime::Runtime,
    components::Vector{Int}; tolerance::Real = 1e-8)
    carried = carried_amounts(model, u)
    lost = false
    for c in components
        runtime.frozen[c] && continue
        total = plain(u[c])
        total > 0 || continue
        lost |= !(total / 2 <= carried[c] <= 2 * total)
    end
    lost && make_consistent!(u, model, runtime; tolerance)
    return lost
end

# Components that can be frozen: solutes that no species produces from the others.
freezable_components(model::ReactorModel) = [c for c in 1:model.layout.nc
                                             if c != model.system.solvent && model.aqueous_position[c] != 0 &&
                                                !any(<(0), view(model.system.nu_secondary, :, c))]

idle_runtime(model::ReactorModel, t0::Float64, ::Type{T} = Float64) where {T} = update_mask!(Runtime{T}(
        trues(length(model.reactions)), fill(t0, length(model.reactions)), zeros(length(model.reactions)),
        [s.initial for s in model.solids], falses(model.layout.nc),
        falses(size(model.equations.stoichiometry, 1)),
        zeros(T, length(model.equations.solutes)), zeros(length(model.phases)),
        zeros(length(model.phases)), Any[], ones(Int, length(model.rings)),
        falses(length(model.rings)), falses(length(model.rings)),
        Float64[piecewise_rate(feed.times, feed.rates, t0) for feed in model.feeds],
        piecewise_rate(model.outflow.times, model.outflow.rates, t0), 0), model)

function solution_pH(u::AbstractVector{Float64}, simulator::Simulator, proton::Int)
    _, ln_a = solution_state(simulator.model.equations, view(u, simulator.model.layout.solutes),
        simulator.runtime.masked)
    return -ln_a[proton] / log(10)
end

# Natural logarithm of the total saturation of a solid solution, sum(IAP_e / K_e).
function ln_total_saturation(u::AbstractVector{Float64}, simulator::Simulator, phase::SolidSolution)
    _, ln_a = solution_state(simulator.model.equations, view(u, simulator.model.layout.solutes),
        simulator.runtime.masked)
    return log(sum(phase_ratios(phase, ln_a)))
end

phase_total(u::AbstractVector, model::ReactorModel, phase::SolidSolution) =
    sum(u[model.layout.solid_amount[s]] for s in phase.members)

function ln_saturation(u::AbstractVector{Float64}, simulator::Simulator, law::PrecipitationLaw)
    _, ln_a = solution_state(simulator.model.equations, view(u, simulator.model.layout.solutes),
        simulator.runtime.masked)
    return ln_saturation(law.nu, law.ln_k, ln_a)
end

record!(simulator::Simulator, t, kind, name, value = NaN) =
    push!(simulator.runtime.log, EventRecord(plain(t), kind, name, plain(value)))

# Add `amount` mol of a reagent of the given composition, counted as an input.
function add_reagent!(u, model::ReactorModel, components::Vector{Float64}, amount::Real)
    L = model.layout
    u[1:L.nc] .+= amount .* components
    u[L.inputs] .+= amount .* (model.component_elements * components)
    return u
end

# Add the solids of an addition: intact particles, counted as an input. They join the
# solid itself, or the age class that receives.
function add_solids!(u, model::ReactorModel, runtime::Runtime, brought::Vector{Pair{Int,Float64}})
    L = model.layout
    for (s, amount) in brought
        solid = model.solids[s]
        r = receiving_solid(model, runtime, s)
        u[L.solid_amount[r]] += amount
        u[L.solid_count[r]] += amount / solid.reference
        u[L.inputs] .+= amount .* solid.elements
    end
    return u
end

# Dates at which the age classes of a solid turn: one window apart, from the first time
# at which a feed or an addition can bring the solid (the start of the simulation if it is
# later) to the end of the window that holds the last.
function rotation_dates(model::ReactorModel, ring::ClassRing, t0::Float64, t1::Float64)
    first_supply, last_supply = Inf, -Inf
    for feed in model.feeds
        any(p -> first(p) == ring.solid, feed.solids) || continue
        for (i, rate) in enumerate(feed.rates)
            rate > 0 || continue
            first_supply = min(first_supply, feed.times[i])
            last_supply = max(last_supply, i < length(feed.times) ? feed.times[i+1] : Inf)
        end
    end
    for event in model.events
        (event isa Addition && any(p -> first(p) == ring.solid, event.solids)) || continue
        first_supply = min(first_supply, event.time)
        last_supply = max(last_supply, event.time)
    end
    origin, stop = max(t0, first_supply), min(t1, last_supply + ring.window)
    dates = Float64[]
    isfinite(origin) || return dates
    k = 1
    while origin + k * ring.window < stop
        push!(dates, origin + k * ring.window)
        k += 1
    end
    return dates
end

# The date of the sorted list `known` that is within `tolerance` of `date`, or `date`.
function same_date(date::Float64, known::Vector{Float64}, tolerance::Float64)
    i = searchsortedfirst(known, date)
    for j in (i - 1, i)
        1 <= j <= length(known) && abs(known[j] - date) <= tolerance && return known[j]
    end
    return date
end

# Release the frozen components that are produced again, or whose total was raised by
# an event. Returns true if one was released.
function release!(state::AbstractVector, simulator::Simulator, time, thresholds, sources)
    model, runtime = simulator.model, simulator.runtime
    u, t = plain(state), plain(time)
    released = false
    for c in 1:model.layout.nc
        runtime.frozen[c] || continue
        if u[c] > 2 * thresholds[c] || production_rate(model, runtime, u, t, c) > sources[c]
            runtime.frozen[c] = false
            released = true
            record!(simulator, t, :release, model.system.components[c].name)
        end
    end
    released && update_mask!(runtime, model)
    return released
end

# Times at which the solver must stop just after the start, one decade apart. After its
# first step the solver may multiply the step by 10 000: with a component present as a
# trace (just released, or nearly absent from the initial solution) such a jump sends the
# logarithms of its species far away and the integration fails. These stops limit the
# growth of the step to a factor of ten while the traces build up.
#
# A stop that the resolution of the time does not tell from the start is left out: when
# the start is far from the origin of times or close to the end, the first stops are
# within one unit in the last place of the start, and a step of that length is refused
# by the solver.
start_ramp(t0::Float64, t1::Float64) =
    filter(stop -> stop - t0 > eps(abs(t0)), [t0 + (t1 - t0) * 10.0^k for k in -14:-5])

# The events of a simulation, in a form whose type does not depend on the model.
#
# The solver is compiled for the type of its callbacks. One callback per event would make
# that type depend on the number of events, so on the model, and the solver would be
# compiled again for every structure of model. The events that depend on the state are
# gathered in one vector callback, those at a given time in one discrete callback: the
# conditions and the effects are kept in vectors, and called through them.

# An event that depends on the state: `condition(u, t, integrator)` on the values of the
# state, `up(integrator)` when it rises through zero, `down(integrator)` when it falls
# through zero. `nothing` in a direction: no effect in that direction.
struct StateEvent
    condition::Any
    up::Any
    down::Any
end

# An event at a given time: `condition(t)`, and `effect(integrator)`, which returns whether
# it modified the state.
struct DatedEvent
    condition::Any
    effect::Any
end

# Conditions of all the state events. They are evaluated on the values of the state: when
# the simulation is differentiated, the dates of the events carry no derivative.
struct StateConditions
    events::Vector{StateEvent}
end
function (conditions::StateConditions)(out, u, t, integrator)
    state, instant = plain(u), plain(t)
    for (i, event) in enumerate(conditions.events)
        out[i] = event.condition(state, instant, integrator)::Float64
    end
    return nothing
end

# Effects of the state events that cross zero at the same time. `crossings[i]` is 1 when
# the condition of event `i` rises through zero, -1 when it falls, 0 otherwise. The events
# that cross together are applied together, in the order of their declaration. A crossing
# in a direction that has no effect leaves the state as it is: the step has stopped at the
# crossing, and the integration goes on.
struct StateEffects
    events::Vector{StateEvent}
end
function (effects::StateEffects)(integrator, crossings::AbstractVector)
    applied = false
    for (i, event) in enumerate(effects.events)
        crossing = crossings[i]
        crossing == 0 && continue
        effect = crossing > 0 ? event.up : event.down
        effect === nothing && continue
        effect(integrator)
        applied = true
    end
    applied || mark_modified!(integrator, false)
    return nothing
end
# Older versions of the solver interface give the index of one event, without its direction.
(effects::StateEffects)(integrator, index::Integer) = throw(ArgumentError(
    "this version of the solver interface (SciMLBase, DiffEqBase) is not supported: update the packages"))

# The dated events are applied together, in the order of their declaration, when the
# condition of one of them holds: the state is then saved once before and once after.
# The solver is told once whether the state was modified: it was if one effect says so.
# Were each effect to tell the solver itself, the last one would undo what the others
# declared (a release that releases nothing, after a dose at the same date).
struct DatedCondition
    events::Vector{DatedEvent}
end
function (condition::DatedCondition)(u, t, integrator)
    instant = plain(t)
    return any(event -> event.condition(instant)::Bool, condition.events)
end
struct DatedEffects
    events::Vector{DatedEvent}
end
function (effects::DatedEffects)(integrator)
    instant = plain(integrator.t)
    modified = false
    for event in effects.events
        (event.condition(instant)::Bool) || continue
        modified |= event.effect(integrator)::Bool
    end
    mark_modified!(integrator, modified)
    return nothing
end

function build_callbacks(simulator::Simulator, tolerance::Float64, thresholds::Vector{Float64},
    sources::Vector{Float64}, solid_thresholds::Vector{Float64}; span::Tuple{Float64,Float64} = (0.0, 0.0))
    model = simulator.model
    runtime = simulator.runtime
    L = model.layout
    stops = Float64[]
    # Events that depend on the state: a condition, the effect when it rises through zero
    # and the effect when it falls through zero (`nothing`: no effect in that direction).
    state_events = StateEvent[]
    continuous(condition, up, down) = (push!(state_events, StateEvent(condition, up, down)); nothing)
    # Events at a given time: a condition on the time, and the effect.
    dated_events = DatedEvent[]
    # After an event: release what must be, recompute the speciation, check it.
    finish!(integrator) = begin
        release!(integrator.u, simulator, integrator.t, thresholds, sources)
        make_consistent!(integrator.u, model, runtime; tolerance)
        mark_modified!(integrator, true)
    end

    # Largest amount reached by each solid, reference of the exhaustion thresholds.
    freezable = freezable_components(model)
    track!(integrator) = begin
        for s in eachindex(model.solids)
            runtime.peak[s] = max(runtime.peak[s], plain(integrator.u[L.solid_amount[s]]))
        end
        for (p, phase) in enumerate(model.phases)
            runtime.phase_peak[p] = max(runtime.phase_peak[p], plain(phase_total(integrator.u, model, phase)))
        end
        # Whether the age class that receives holds particles: read by the event that turns the classes.
        for (k, ring) in enumerate(model.rings)
            runtime.filled[k] = plain(integrator.u[L.solid_count[ring.classes[runtime.receiver[k]]]]) > 0
        end
        # A step can leave the species of a trace component without relation to its total.
        # Their repair modifies the state outside the solver: it is counted.
        repaired = restore_species!(integrator.u, model, runtime, freezable; tolerance)
        runtime.repairs += repaired
        mark_modified!(integrator, repaired)
    end
    tracking = DiscreteCallback((u, t, integrator) -> true, track!; save_positions = (false, false))

    # Exhaustion of a solid consumed by a reaction. The trace left reacts at once, so
    # that the balance stays exact.
    consumers_of = Dict{Int,Vector{Int}}()
    for (s, solid) in enumerate(model.solids)
        consumers = [j for (j, r) in enumerate(model.reactions)
                     if !r.reversible && any(p -> first(p) == s && last(p) < 0, r.solids)]
        (isempty(consumers) || solid.reference == 0) && continue
        consumers_of[s] = consumers
        if model.ring_of[s] != 0
            # A solid that has age classes, or one of its classes. When its particles are
            # consumed they leave it, and stay counted in what the solid would hold had it
            # not reacted. Its reactions stay on: without particle it has no surface. The
            # event is recorded once, under the name of the solid, when none of its
            # classes holds a particle any more.
            k = model.ring_of[s]
            ring = model.rings[k]
            members = vcat(ring.solid, ring.classes)
            feeding = [i for (i, f) in enumerate(model.feeds) if any(p -> first(p) == ring.solid, f.solids)]
            # The class that receives is not exhausted while a feed runs.
            receiving = t -> receiving_solid(model, runtime, ring.solid) == s &&
                             any(i -> runtime.feed_rates[i] > 0, feeding)
            # A class has its own threshold. The particles of the solid itself (its charge,
            # and what left the classes) keep that of the other solids, and so does the
            # class that is the last to hold particles: it dates the exhaustion of the solid.
            last_level = cbrt(solid_thresholds[s] / solid.reference)
            class_level = s == ring.solid ? last_level : cbrt(CLASS_EXHAUSTION)
            class_condition = (u, t, integrator) -> begin
                count = u[L.solid_count[s]]
                (count > 0 && !receiving(t)) || return 1.0
                level = any(m -> m != s && u[L.solid_count[m]] > 0, members) ? class_level : last_level
                return cbrt(max(u[L.solid_amount[s]], 0.0) / (count * solid.reference)) - level
            end
            sweep! = integrator -> begin
                u = integrator.u
                reaction = model.reactions[first(consumers)]
                coefficient = last(only(p for p in reaction.solids if first(p) == s))
                progress = u[L.solid_amount[s]] / -coefficient
                add_reaction!(u, model, reaction, simulator.parameters, progress)
                u[L.solid_amount[s]] = 0.0
                u[ring.consumed] += u[L.solid_count[s]]
                u[L.solid_count[s]] = 0.0
                if all(m -> plain(u[L.solid_count[m]]) == 0, members)
                    runtime.spent[k] = true
                    record!(simulator, integrator.t, :exhaustion, model.solids[ring.solid].name)
                end
                finish!(integrator)
            end
            continuous(class_condition, nothing, sweep!)
            continue
        end
        # Feeds that bring the solid: it is not exhausted while one of them runs.
        suppliers = [i for (i, f) in enumerate(model.feeds) if any(p -> first(p) == s, f.solids)]
        supplied = t -> any(i -> runtime.feed_rates[i] > 0, suppliers)
        # The cube root of the fraction left decreases linearly for shrinking spheres.
        level = cbrt(solid_thresholds[s] / solid.reference)
        condition = (u, t, integrator) -> begin
            any(j -> runtime.active[j], consumers) || return 1.0
            count = u[L.solid_count[s]]
            # A solid that no feed has brought yet holds no particle.
            (count > 0 && !supplied(t)) || return 1.0
            return cbrt(max(u[L.solid_amount[s]], 0.0) / (count * solid.reference)) - level
        end
        exhaust! = integrator -> begin
            u = integrator.u
            reaction = model.reactions[first(consumers)]
            coefficient = last(only(p for p in reaction.solids if first(p) == s))
            progress = u[L.solid_amount[s]] / -coefficient
            add_reaction!(u, model, reaction, simulator.parameters, progress)
            u[L.solid_amount[s]] = 0.0
            runtime.active[consumers] .= false
            record!(simulator, integrator.t, :exhaustion, solid.name)
            finish!(integrator)
        end
        continuous(condition, nothing, exhaust!)
    end

    # A solid that was exhausted and that a feed brings again: its former particles are
    # gone, those brought are intact, and its reactions start again.
    restart!(integrator, s) = begin
        if model.ring_of[s] != 0
            # A solid that has age classes: the particles consumed are those of the event.
            k = model.ring_of[s]
            runtime.spent[k] || return false
            ring = model.rings[k]
            record!(simulator, integrator.t, :renewal, model.solids[s].name,
                integrator.u[ring.consumed] * model.solids[s].reference)
            integrator.u[ring.consumed] = 0.0
            runtime.spent[k] = false
            return true
        end
        consumers = get(consumers_of, s, Int[])
        (isempty(consumers) || any(runtime.active[consumers])) && return false
        # What the particles consumed would hold is recorded: they stay counted in the
        # amount that the solid would hold had it not reacted.
        record!(simulator, integrator.t, :renewal, model.solids[s].name,
            integrator.u[L.solid_count[s]] * model.solids[s].reference)
        integrator.u[L.solid_count[s]] = 0.0
        runtime.active[consumers] .= true
        return true
    end

    # A reagent added at once can take the solution beyond the threshold of a solid without
    # any crossing in time: the solids that it makes appear are switched on after it.
    appearances = Function[]
    appear_after!(integrator) = foreach(appear -> appear(integrator), appearances)

    # Appearance and disappearance of the solids formed by reversible reactions.
    for (j, reaction) in enumerate(model.reactions)
        (reaction.reversible && reaction.phase == 0) || continue
        law = reaction.law::PrecipitationLaw
        s = first(only(reaction.solids))
        solid = model.solids[s]
        appear_condition = (u, t, integrator) -> (runtime.active[j] || blocked(reaction, runtime.frozen)) ?
                                                 -1.0 : ln_saturation(u, simulator, law) - log(law.omega_critical)
        switch_on! = integrator -> begin
            runtime.active[j] = true
            runtime.onset[j] = plain(integrator.t)
            runtime.onset_ln_omega[j] = ln_saturation(plain(integrator.u), simulator, law)
            runtime.peak[s] = 0.0
            record!(simulator, integrator.t, :appearance, solid.name)
        end
        appear! = integrator -> begin
            switch_on!(integrator)
            finish!(integrator)
        end
        continuous(appear_condition, appear!, nothing)
        push!(appearances, integrator -> appear_condition(plain(integrator.u), plain(integrator.t), integrator) > 0 &&
                                         switch_on!(integrator))

        # The solid must first have grown clearly above the threshold.
        vanish_condition = (u, t, integrator) ->
            (runtime.active[j] && runtime.peak[s] > 2 * solid_thresholds[s]) ?
            u[L.solid_amount[s]] - solid_thresholds[s] : 1.0
        vanish! = integrator -> begin
            u = integrator.u
            u[1:L.nc] .-= u[L.solid_amount[s]] .* reaction.components
            u[L.solid_amount[s]] = 0.0
            # The crystals disappear with the solid.
            law isa NucleationGrowthRate && (u[L.solid_count[s]] = 0.0)
            runtime.active[j] = false
            runtime.peak[s] = 0.0
            record!(simulator, integrator.t, :exhaustion, solid.name)
            finish!(integrator)
        end
        continuous(vanish_condition, nothing, vanish!)
    end

    # Appearance and disappearance of the solid solutions: the phase as a whole.
    for (p, phase) in enumerate(model.phases)
        members = model.phase_reactions[p]
        threshold = runtime.seed[p]
        appear_condition = (u, t, integrator) -> any(j -> runtime.active[j], members) ? -1.0 :
                                                 ln_total_saturation(u, simulator, phase) - log(phase.omega_critical)
        switch_on! = integrator -> begin
            runtime.active[members] .= true
            runtime.onset[members] .= plain(integrator.t)
            runtime.phase_peak[p] = 0.0
            record!(simulator, integrator.t, :appearance, phase.name)
        end
        appear! = integrator -> begin
            switch_on!(integrator)
            finish!(integrator)
        end
        continuous(appear_condition, appear!, nothing)
        push!(appearances, integrator -> appear_condition(plain(integrator.u), plain(integrator.t), integrator) > 0 &&
                                         switch_on!(integrator))

        vanish_condition = (u, t, integrator) ->
            (any(j -> runtime.active[j], members) && runtime.phase_peak[p] > 2 * threshold) ?
            phase_total(u, model, phase) - threshold : 1.0
        vanish! = integrator -> begin
            u = integrator.u
            for j in members
                reaction = model.reactions[j]
                s = first(only(reaction.solids))
                u[1:L.nc] .-= u[L.solid_amount[s]] .* reaction.components
                u[L.solid_amount[s]] = 0.0
                # The crystals disappear with the phase.
                reaction.law isa NucleationGrowthRate && (u[L.solid_count[s]] = 0.0)
            end
            runtime.active[members] .= false
            runtime.phase_peak[p] = 0.0
            record!(simulator, integrator.t, :exhaustion, phase.name)
            finish!(integrator)
        end
        continuous(vanish_condition, nothing, vanish!)
    end

    # Components that vanish are frozen; they are released when produced again.
    # A component that a species can produce (H+ through OH-) is never frozen: its total
    # can be zero or negative in a solution where it is well defined.
    for c in freezable
        name = model.system.components[c].name
        # The production rate is only evaluated once the total is under the threshold.
        freeze_condition = (u, t, integrator) -> begin
            (runtime.frozen[c] || u[c] >= thresholds[c]) && return max(u[c] - thresholds[c], 1.0)
            return production_rate(model, runtime, u, t, c) > sources[c] ? 1.0 : u[c] - thresholds[c]
        end
        freeze! = integrator -> begin
            runtime.frozen[c] = true
            update_mask!(runtime, model)
            runtime.held .= integrator.u[L.solutes]
            record!(simulator, integrator.t, :freeze, name)
            mark_modified!(integrator, true)
        end
        continuous(freeze_condition, nothing, freeze!)
        # A frozen component accumulates what produces it (a regulation that starts to add
        # a component absent until then): it is released once its total is above the trace.
        release_condition = (u, t, integrator) -> runtime.frozen[c] ? u[c] - 2 * thresholds[c] : -1.0
        release_now! = integrator -> begin
            if runtime.frozen[c]
                runtime.frozen[c] = false
                update_mask!(runtime, model)
                record!(simulator, integrator.t, :release, name)
                # The component comes back as a trace: the growth of the step is limited
                # as at the start of the integration.
                for stop in start_ramp(integrator.t, integrator.sol.prob.tspan[2])
                    SciMLBase.add_tstop!(integrator, stop)
                end
            end
            finish!(integrator)
        end
        continuous(release_condition, release_now!, nothing)
    end

    # Changes of rate of a feed or of the withdrawal. The rates in force are held by the
    # state of the simulation and changed here, at the date: the step that ends at the
    # date is computed with the rates of the period that ends (see `set_rates!`). First of
    # the dated events: those that follow at the same date see the new rates.
    changes = Set(t for series in (model.outflow.times, (f.times for f in model.feeds)...) for t in series if isfinite(t))
    isempty(changes) || push!(dated_events, DatedEvent(t -> t in changes, integrator -> begin
        former = (copy(runtime.feed_rates), runtime.outflow_rate)
        set_rates!(runtime, model, plain(integrator.t))
        return (runtime.feed_rates, runtime.outflow_rate) != former
    end))

    # Age classes: at the end of a window, the oldest class of the ring leaves it and
    # receives in its turn. What it held joins the particles of the solid itself, amount
    # and number of particles. Nothing turns when nothing was brought during the window.
    # These events come before the additions: a dose at the end of a window goes to the
    # class of the window that starts.
    # A date at which classes turn is computed from a window. When it differs by the
    # rounding of this computation from a date that the model gives (change of a feed or
    # of the withdrawal, addition, withdrawal at once) or from the date at which other
    # classes turn, it is that date: the integration does not stop twice.
    known = Float64[event.time for event in model.events if event isa Union{Addition,Withdrawal}]
    foreach(feed -> append!(known, filter(isfinite, feed.times)), model.feeds)
    append!(known, filter(isfinite, model.outflow.times))
    sort!(unique!(known))
    for (k, ring) in enumerate(model.rings)
        dates = [same_date(date, known, 1e-9 * ring.window) for date in rotation_dates(model, ring, span...)]
        isempty(dates) && continue
        sort!(unique!(append!(known, dates)))
        append!(stops, dates)
        instants = Set(dates)
        turn! = integrator -> begin
            u = integrator.u
            position = mod1(runtime.receiver[k] + 1, length(ring.classes))
            oldest = ring.classes[position]
            u[L.solid_amount[ring.solid]] += u[L.solid_amount[oldest]]
            u[L.solid_count[ring.solid]] += u[L.solid_count[oldest]]
            u[L.solid_amount[oldest]] = 0.0
            u[L.solid_count[oldest]] = 0.0
            runtime.receiver[k] = position
            runtime.filled[k] = false
            return true
        end
        push!(dated_events, DatedEvent(t -> runtime.filled[k] && t in instants, turn!))
    end

    proton = any(e -> e isa Controller, model.events) ? proton_index(model.system) : 0
    for event in model.events
        if event isa Addition
            push!(stops, event.time)
            act! = integrator -> begin
                add_reagent!(integrator.u, model, event.components, 1.0)
                foreach(p -> restart!(integrator, first(p)), event.solids)
                add_solids!(integrator.u, model, runtime, event.solids)
                record!(simulator, integrator.t, :addition, event.name)
                finish!(integrator)
                appear_after!(integrator)
                return true
            end
            push!(dated_events, DatedEvent(t -> t == event.time, act!))
        elseif event isa Withdrawal
            push!(stops, event.time)
            act! = integrator -> begin
                u = integrator.u
                keep = [runtime.frozen[c] ? 0.0 : event.fraction for c in 1:L.nc]
                u[L.inputs] .-= model.component_elements * (keep .* u[1:L.nc])
                u[1:L.nc] .*= 1 .- keep
                for (s, solid) in enumerate(model.solids)
                    u[L.inputs] .-= event.fraction .* u[L.solid_amount[s]] .* solid.elements
                    u[L.solid_amount[s]] *= 1 - event.fraction
                    u[L.solid_count[s]] *= 1 - event.fraction
                end
                for ring in model.rings
                    u[ring.consumed] *= 1 - event.fraction
                end
                record!(simulator, integrator.t, :withdrawal, event.name, event.fraction)
                finish!(integrator)
                return true
            end
            push!(dated_events, DatedEvent(t -> t == event.time, act!))
        elseif event isa Controller
            condition = (u, t, integrator) -> event.rising ?
                                              solution_pH(u, simulator, proton) - event.threshold :
                                              event.threshold - solution_pH(u, simulator, proton)
            act! = integrator -> begin
                amount = control_amount(integrator.u, model, event)
                add_reagent!(integrator.u, model, event.components, amount)
                record!(simulator, integrator.t, :control, event.name, amount)
                finish!(integrator)
                appear_after!(integrator)
            end
            continuous(condition, act!, nothing)
        end
    end

    # Changes of feed or withdrawal rate: the integration stops there, and a frozen
    # component that a feed starts to bring is released.
    for series in (model.outflow.times, (f.times for f in model.feeds)...)
        append!(stops, filter(isfinite, series))
    end
    feed_times = Set(t for f in model.feeds for t in f.times if isfinite(t))
    isempty(feed_times) || push!(dated_events, DatedEvent(
        t -> t in feed_times && any(runtime.frozen),
        integrator -> release!(integrator.u, simulator, integrator.t, thresholds, sources) &&
                      (finish!(integrator); true)))
    # A feed that starts to bring a solid that was exhausted.
    restarts = [(f, t) for f in model.feeds if !isempty(f.solids) for t in f.times if isfinite(t)]
    exhausted = s -> model.ring_of[s] != 0 ? runtime.spent[model.ring_of[s]] :
                     (consumers = get(consumers_of, s, Int[]); !isempty(consumers) && !any(runtime.active[consumers]))
    brings_exhausted = (f, t) -> piecewise_rate(f.times, f.rates, t) > 0 && any(p -> exhausted(first(p)), f.solids)
    isempty(restarts) || push!(dated_events, DatedEvent(
        t -> any(r -> last(r) == t && brings_exhausted(first(r), t), restarts),
        integrator -> begin
            for (f, t) in restarts
                (t == plain(integrator.t) && piecewise_rate(f.times, f.rates, t) > 0) || continue
                foreach(p -> restart!(integrator, first(p)), f.solids)
            end
            return true
        end))
    # The vector callback needs one condition at least.
    isempty(state_events) && continuous((u, t, integrator) -> 1.0, nothing, nothing)
    return CallbackSet(
        VectorContinuousCallback(StateConditions(state_events), StateEffects(state_events), length(state_events)),
        tracking, DiscreteCallback(DatedCondition(dated_events), DatedEffects(dated_events))),
    sort!(unique!(stops))
end

# Amount of reagent that brings the solution to the target pH of a controller.
control_amount(u::AbstractVector, model::ReactorModel, event::Controller) = throw(ArgumentError(
    "a simulation with a pH controller cannot be differentiated: the amount of reagent " *
    "added is the solution of an equation that is not differentiated"))
function control_amount(u::Vector{Float64}, model::ReactorModel, event::Controller)
    state = speciate(SpeciationProblem(model.system, model.equations.model,
        u[1:model.layout.nc]; temperature = model.temperature,
        logk_source = model.logk_source, pH = event.target, reagent = event.components))
    return state.reagent_added
end

# Absolute tolerance of each variable: proportional to its scale for amounts, uniform
# for the logarithms.
function absolute_tolerances(model::ReactorModel, abstol::Float64)
    L = model.layout
    u0 = model.initial
    floor = 1e-4 * exp(u0[L.water])
    scale = ones(length(u0))
    for c in 1:L.nc
        scale[c] = max(abs(u0[c]), floor)
    end
    for (s, solid) in enumerate(model.solids)
        scale[L.solid_amount[s]] = max(solid.initial, solid.reference, floor)
    end
    scale[L.extents] .= floor
    scale[L.inputs] .= max.(abs.(reactor_elements(model, u0)) .* 1e-3, floor)
    return abstol .* scale
end

# A solid that nucleates starts from nothing and grows over twenty orders of magnitude: the
# growth of its first crystals sets when it becomes visible. Its amount is followed from
# the first nucleus (absolute tolerance at the scale of one nucleus, so that the relative
# tolerance rules), as is its number of crystals. The thresholds of exhaustion keep the
# usual tolerances.
function crystal_tolerances!(tolerances::Vector{Float64}, model::ReactorModel, abstol::Float64)
    L = model.layout
    for reaction in model.reactions
        law = reaction.law
        law isa NucleationGrowthRate || continue
        s = first(only(reaction.solids))
        tolerances[L.solid_count[s]] = abstol
        # A solid solution is absent when all its end members are.
        members = reaction.phase == 0 ? [s] : model.phases[reaction.phase].members
        all(member -> model.solids[member].initial == 0, members) &&
            (tolerances[L.solid_amount[s]] = abstol * crystal_amount(law, law.nucleus_size))
    end
    return tolerances
end

# The factorisation of the linear systems of the solver is fixed: LU written in Julia,
# whatever the number of unknowns. Left to the solver packages, the choice changes with
# the size: the same factorisation up to 256 unknowns, then the one of the MKL library
# where it is available. MKL runs it on several threads that wait actively: a simulation
# of 258 unknowns then used 2.7 cores for the speed of one, and three simulations at once
# on four cores took forty times longer each. The result no longer depends on the number
# of unknowns passing a threshold, nor on which library the machine has.
const SOLVERS = (rodas5p = () -> Rodas5P(linsolve = GenericLUFactorization()),
    fbdf = () -> FBDF(linsolve = GenericLUFactorization()))

"""
    simulate(model, tspan; solver = :rodas5p, reltol = 1e-6, abstol = 1e-10,
             saveat = [], maxiters = 1_000_000, checks = :error,
             consistency_tolerance = 1e-8, parameters = model.parameters) -> Simulation

Integrate a [`ReactorModel`](@ref) over `tspan = (t0, t1)`, in the time unit of the rate
constants.

- `solver`: `:rodas5p` (Rosenbrock method, default, the only solver that is guaranteed)
  or `:fbdf` (multistep BDF, experimental: 2 to 4 times faster, but it leaves the balance
  criterion and can become unstable at high ionic strength).
- `reltol`: relative tolerance. `abstol` is relative to the scale of each amount (mol);
  the logarithmic unknowns get it as a uniform absolute tolerance.
- `checks`: what to do when the element balance or the electroneutrality deviates by
  more than 1e-8, or when a solid becomes negative beyond the accuracy of the
  integration: `:error`, `:warn` or `:none`.

- `parameters`: values of the parameters of the model (`model.parameter_names`; the
  coefficients of the solid coproducts), the nominal ones by default.

# Derivatives
`parameters` can hold the dual numbers of ForwardDiff: the states of the result then
carry the derivatives with respect to the parameters (`simulation.solution.u`). The
dates of the events are computed on the values and carry no derivative: the derivative
of a state is exact as long as no event that depends on the state (exhaustion,
appearance, freezing, controller) moves with the parameter between the start and the
time considered. A pH controller cannot be differentiated.

The system is a differential-algebraic system in mass matrix form. The package makes
the state consistent itself, at the start and after every event
([`make_consistent!`](@ref)), and the consistency check of the ODE solver is disabled.

# Solids that are exhausted
A solid consumed by a reaction is taken as exhausted when its amount falls below 100
times its absolute tolerance. The trace left reacts at once, so that the balance stays
exact, and the reactions that consume it stop. For shrinking spheres the exhaustion is
then dated `(100 * abstol_n / n0)^(1/3)` too early, in relative terms. An age class is
taken as exhausted when its particles hold less than 1e-4 of what they held intact, except
the last class of its solid to hold particles, which dates the exhaustion of the solid.

# Components that vanish
When the total of a component falls below 100 times its absolute tolerance and nothing
produces it, the component is *frozen*: its total is kept (the trace stays in the
balances), the molalities of its species are held, they leave the activity model, and
the reactions that consume it stop. It is released, and the speciation recomputed, as
soon as a reaction, a feed or an event produces it again. The number of unknowns does
not change. Events `:freeze` and `:release` are recorded.
"""
function simulate(model::ReactorModel, tspan::Tuple{<:Real,<:Real}; solver::Symbol = :rodas5p,
    reltol::Real = 1e-6, abstol::Real = 1e-10, saveat = Float64[], maxiters::Integer = 1_000_000,
    checks::Symbol = :error, consistency_tolerance::Real = 1e-8,
    parameters::AbstractVector{<:Real} = model.parameters)

    length(parameters) == length(model.parameters) || throw(ArgumentError(
        "the model has $(length(model.parameters)) parameters ($(join(model.parameter_names, ", "))), " *
        "got $(length(parameters)) values"))
    T = promote_type(eltype(parameters), Float64)
    haskey(SOLVERS, solver) || throw(ArgumentError(
        "unknown solver \"$solver\", expected one of $(keys(SOLVERS))"))
    checks in (:error, :warn, :none) || throw(ArgumentError(
        "checks must be :error, :warn or :none"))
    L = model.layout
    t0, t1 = Float64(tspan[1]), Float64(tspan[2])
    runtime = idle_runtime(model, t0, T)
    runtime.frozen .= model.initially_frozen
    update_mask!(runtime, model)
    simulator = Simulator(model, runtime, parameters)
    u0 = Vector{T}(model.initial)
    tolerances = absolute_tolerances(model, Float64(abstol))
    thresholds = FREEZE_FACTOR .* tolerances[1:L.nc]
    # A production that would bring less than the tolerance over the whole simulation
    # does not count as a source.
    sources = tolerances[1:L.nc] ./ (t1 - t0)
    make_consistent!(u0, model, runtime; tolerance = consistency_tolerance)

    # A reversible reaction starts active if its solid is present or the solution is
    # already beyond its nucleation threshold.
    solid_thresholds = FREEZE_FACTOR .* tolerances[L.solid_amount]
    for (p, phase) in enumerate(model.phases)
        runtime.seed[p] = maximum(solid_thresholds[phase.members])
        present = sum(model.solids[s].initial for s in phase.members)
        runtime.phase_peak[p] = present
        active = present > 0 || ln_total_saturation(plain(u0), simulator, phase) > log(phase.omega_critical)
        runtime.active[model.phase_reactions[p]] .= active
        active && present == 0 && record!(simulator, t0, :appearance, phase.name)
    end
    for (j, reaction) in enumerate(model.reactions)
        (reaction.reversible && reaction.phase == 0) || continue
        law = reaction.law::PrecipitationLaw
        s = first(only(reaction.solids))
        runtime.onset_ln_omega[j] = ln_saturation(plain(u0), simulator, law)
        runtime.active[j] = model.solids[s].initial > 0 || runtime.onset_ln_omega[j] > log(law.omega_critical)
        runtime.active[j] && model.solids[s].initial == 0 &&
            record!(simulator, t0, :appearance, model.solids[s].name)
    end
    # A controller whose threshold is already crossed acts at the start.
    for event in model.events
        event isa Controller || continue
        value = solution_pH(plain(u0), simulator, proton_index(model.system))
        (event.rising ? value > event.threshold : value < event.threshold) || continue
        amount = control_amount(u0, model, event)
        add_reagent!(u0, model, event.components, amount)
        record!(simulator, t0, :control, event.name, amount)
    end
    release!(u0, simulator, t0, thresholds, sources)
    make_consistent!(u0, model, runtime; tolerance = consistency_tolerance)

    callback, stops = build_callbacks(simulator, Float64(consistency_tolerance), thresholds,
        sources, solid_thresholds; span = (t0, t1))
    crystal_tolerances!(tolerances, model, Float64(abstol))
    weights = equation_weights(model)
    mass = Diagonal([weights; zeros(length(u0) - L.differential)])
    problem = ODEProblem(ODEFunction(WeightedEquations(weights); mass_matrix = mass), u0, (t0, t1), simulator)
    # The options are converted to fixed types: the solver is compiled again for every
    # type of option (a range of times instead of a vector, for instance).
    solution = solve(problem, SOLVERS[solver](); reltol = Float64(reltol), abstol = tolerances, callback,
        tstops = vcat(start_ramp(t0, t1), filter(t -> t0 < t < t1, stops)),
        saveat = saveat isa Number ? Float64(saveat) : collect(Float64, saveat),
        maxiters = Int(maxiters), initializealg = NoInit())
    successful_retcode(solution) || throw(IntegrationFailure(Symbol(solution.retcode),
        plain(solution.t[end]), plain(solution.u[end]), EventRecord[e for e in runtime.log],
        String[model.system.components[c].name for c in 1:L.nc if runtime.frozen[c]]))

    states = [plain(u) for u in solution.u]
    element_error, charge_error, lowest = balance_errors(model, states)
    strength, outside = domain_report(model, plain.(solution.t), states)
    simulation = Simulation(model, solution, EventRecord[e for e in runtime.log],
        element_error, charge_error, strength, outside, runtime.repairs)
    for name in vcat([solid.name for solid in model.solids], [phase.name for phase in model.phases])
        crystal_positions(model, name) === nothing && continue
        share = nuclei_fraction(simulation, name, plain(t1))
        share > NUCLEI_WARNING && @warn string("solid \"", name, "\": at the end of the simulation ",
            round(100 * share; sigdigits = 3), " % of its amount is the mass of its nuclei. The result depends on the ",
            "size of the nucleus (`nucleus_size`), which is a convention")
    end
    limit = max_ionic_strength(model.equations.model)
    outside > 0 && @warn string("the ionic strength reached ", round(strength; sigdigits = 3),
        " mol/kg, above the limit of the activity model (", limit, " mol/kg), during ",
        round(outside; sigdigits = 3), " time units out of ", round(t1 - t0; sigdigits = 3),
        ": activities and saturation indices are unreliable there")
    for entry in imposed_domains(simulation)
        entry.inside || @warn string("reaction \"", entry.reaction, "\": the imposed concentration of ", entry.name,
            " goes from ", round(entry.range[1]; sigdigits = 3), " to ", round(entry.range[2]; sigdigits = 3),
            ", outside the domain of its rate law (", entry.domain[1], " to ", entry.domain[2], ")")
    end
    for entry in law_domains(simulation)
        bounded(entry.domain) || continue
        entry.temperature_inside || @warn string("reaction \"", entry.reaction, "\": the temperature (",
            model.temperature, " K) is outside the domain of its rate law (", entry.domain.temperature[1],
            " to ", entry.domain.temperature[2], " K)")
        entry.outside > 0 && @warn string("reaction \"", entry.reaction, "\": the oxidised to reduced ratio went from ",
            round(entry.ratio[1]; sigdigits = 3), " to ", round(entry.ratio[2]; sigdigits = 3),
            ", outside the domain of its rate law (", entry.domain.ratio[1], " to ", entry.domain.ratio[2],
            ") during ", round(entry.outside; sigdigits = 3), " time units out of ", round(t1 - t0; sigdigits = 3))
    end
    if checks != :none
        problems = String[]
        element_error > BALANCE_TOLERANCE &&
            push!(problems, "element balance deviates by $element_error")
        charge_error > BALANCE_TOLERANCE &&
            push!(problems, "charge imbalance of the solution $charge_error")
        lowest < 0 && push!(problems, "a solid amount became negative ($lowest mol)")
        if !isempty(problems)
            message = "balance checks failed: " * join(problems, "; ")
            checks == :error ? error(message) : @warn message
        end
    end
    return simulation
end

# Oxidised to reduced ratio seen by a law at a saved state.
law_ratio(law::NominalRatioRate, model::ReactorModel, u, ln_a) =
    sum(u[c] for c in law.oxidized) / sum(u[c] for c in law.reduced)
law_ratio(law::ElectrochemicalRate, model::ReactorModel, u, ln_a) = exp(ln_a[law.oxidized] - ln_a[law.reduced])

"""
    law_domains(simulation) -> Vector{NamedTuple}

For each reaction whose rate law is written on a redox ratio ([`NominalRatioRate`](@ref),
[`ElectrochemicalRate`](@ref)): `reaction`, `ratio` (lowest and highest ratio over the
saved states), `domain` (the [`ValidityDomain`](@ref) of the law), `outside` (time spent
with the ratio outside the domain) and `temperature_inside`.
"""
function law_domains(simulation::Simulation)
    model = simulation.model
    times = plain.(simulation.solution.t)
    states = [plain(u) for u in simulation.solution.u]
    report = NamedTuple[]
    for reaction in model.reactions
        law = reaction.law
        law isa Union{NominalRatioRate,ElectrochemicalRate} || continue
        ratios = map(states) do u
            _, ln_a = solution_state(model.equations, view(u, model.layout.solutes))
            law_ratio(law, model, u, ln_a)
        end
        low, high = law.domain.ratio
        outside = 0.0
        for i in 2:length(times)
            inside = low <= ratios[i-1] <= high && low <= ratios[i] <= high
            inside || (outside += times[i] - times[i-1])
        end
        push!(report, (reaction = reaction.name, ratio = extrema(ratios), domain = law.domain, outside = outside,
            temperature_inside = law.domain.temperature[1] <= model.temperature <= law.domain.temperature[2]))
    end
    return report
end

"""
    imposed_domains(simulation) -> Vector{NamedTuple}

For each [`ImposedConcentration`](@ref) of a rate law: `reaction`, `name`, `range` (lowest
and highest imposed value over the simulated interval), `domain` of the law and `inside`
(the whole range lies within the domain).
"""
function imposed_domains(simulation::Simulation)
    t0, t1 = plain(first(simulation.solution.t)), plain(last(simulation.solution.t))
    report = NamedTuple[]
    for reaction in simulation.model.reactions
        reaction.law isa GenericRate || continue
        for imposed in reaction.law.imposed
            inner = [v for (t, v) in zip(imposed.times, imposed.values) if t0 < t < t1]
            range = extrema(vcat(imposed(t0), inner, imposed(t1)))
            push!(report, (reaction = reaction.name, name = imposed.name, range = range, domain = imposed.domain,
                inside = imposed.domain[1] <= range[1] && range[2] <= imposed.domain[2]))
        end
    end
    return report
end

# Largest ionic strength over the saved states and time spent above the limit of the
# activity model. Between two saved states the ionic strength is taken as linear.
function domain_report(model::ReactorModel, times, states)
    limit = max_ionic_strength(model.equations.model)
    z = model.equations.charges
    strength(u) = ionic_strength(first(solution_state(model.equations,
            view(u, model.layout.solutes))), z)
    values = [strength(u) for u in states]
    outside = 0.0
    for i in 2:length(times)
        a, b = values[i-1] - limit, values[i] - limit
        span = times[i] - times[i-1]
        if a > 0 && b > 0
            outside += span
        elseif a > 0 || b > 0
            outside += span * max(a, b) / (abs(a) + abs(b))
        end
    end
    return maximum(values), outside
end

# Largest relative deviation of the element balance and of the charge, and the lowest
# solid amount (zero if none is negative beyond rounding).
function balance_errors(model::ReactorModel, states)
    L = model.layout
    reference = reactor_elements(model, first(states)) .- first(states)[L.inputs]
    # Relative to what the reactor holds at the start or, for an element that is brought
    # from outside (the sodium of a base, absent at the start), to what has come in.
    brought = [maximum(abs(u[i]) for u in states) for i in L.inputs]
    denominator = max.(abs.(reference), brought, 1e-9 * maximum(abs, reference))
    z = charges(model.system.components)
    element_error = charge_error = lowest = 0.0
    for u in states
        balance = reactor_elements(model, u) .- u[L.inputs]
        element_error = max(element_error, maximum(abs.(balance .- reference) ./ denominator))
        charge_error = max(charge_error, abs(sum(z .* u[1:L.nc])) / sum(abs.(z .* u[1:L.nc])))
        for (s, solid) in enumerate(model.solids)
            amount = u[L.solid_amount[s]]
            # Slightly negative amounts within the accuracy of the integration are not
            # reported: the threshold is relative to the initial amount.
            amount < -SOLID_TOLERANCE * max(solid.initial, solid.reference, 1e-6) && (lowest = min(lowest, amount))
        end
    end
    return element_error, charge_error, lowest
end

"""
    AqueousState(model::ReactorModel, u)

Solution described by a state vector of the reactor, read as it is, without solving
anything. Its algebraic equations hold to the accuracy of the ODE solver only.
"""
function AqueousState(model::ReactorModel, u::AbstractVector{<:Real})
    L = model.layout
    state = Vector{Float64}(u)
    m, ln_a = solution_state(model.equations, view(state, L.solutes))
    m[model.equations.solvent] = 1 / model.equations.water_molar_mass
    residual = maximum(abs, speciation_residual(model.equations, view(state, L.solutes),
        exp(state[L.water]), view(state, 1:L.nc), model.scale))
    return AqueousState(model.system, model.temperature, model.logk_source,
        exp(state[L.water]), state[1:L.nc], m, ln_a, 0.0, 0, residual)
end

"""
    aqueous_state(simulation, t; recompute = true) -> AqueousState

Solution at time `t`. By default the speciation is recomputed from the totals of the
components at that time, so that the exported quantities (pH, Eh, saturation indices,
molalities) satisfy the equilibrium equations to rounding errors. With
`recompute = false` the algebraic unknowns of the integration are read as they are,
accurate to the tolerance of the solver.
"""
function aqueous_state(simulation::Simulation, t::Real; recompute::Bool = true)
    model = simulation.model
    u = simulation.solution(t)
    recompute || return AqueousState(model, u)
    return speciate(SpeciationProblem(model.system, model.equations.model,
        u[1:model.layout.nc]; temperature = model.temperature, logk_source = model.logk_source))
end

"""
    solid_amounts(simulation, t) -> Vector{Float64}

Amount (mol) of each solid at time `t`, in the order of `model.solids`. The age classes
of a solid ([`AgeClasses`](@ref)) are solids of the model: each has its own amount, and
the amount given for the solid itself is that of its particles outside the classes.
"""
function solid_amounts(simulation::Simulation, t::Real)
    model = simulation.model
    L = model.layout
    u = simulation.solution(t)
    return [u[L.solid_amount[s]] for s in eachindex(model.solids)]
end

"""
    solid_amount(simulation, name, t)

Amount (mol) of one solid at time `t`. A solid that has age classes
([`AgeClasses`](@ref)) is taken as a whole, its classes included.
"""
function solid_amount(simulation::Simulation, name::AbstractString, t::Real)
    model = simulation.model
    return solid_total(model, simulation.solution(t), solid_index(model.solids, name))
end

# Solids made of a mineral.
function mineral_solids(model::ReactorModel, mineral::AbstractString)
    members = findall(solid -> solid.mineral == mineral, model.solids)
    isempty(members) && throw(ArgumentError("no solid is made of the mineral \"$mineral\""))
    return members
end

"""
    mineral_amount(simulation, mineral, t)

Amount (mol) of a mineral at time `t`: the sum of the solids made of it (field `mineral`
of [`SolidPhase`](@ref)), such as the jarosite of an ore and the jarosite that
precipitates.
"""
function mineral_amount(simulation::Simulation, mineral::AbstractString, t::Real)
    model = simulation.model
    u = simulation.solution(t)
    return sum(u[model.layout.solid_amount[s]] for s in mineral_solids(model, mineral))
end

# The number of particles of the solid is a number of crystals (nucleation and growth).
counts_crystals(model::ReactorModel, s::Integer) =
    any(r -> r.law isa NucleationGrowthRate && any(p -> first(p) == s, r.solids), model.reactions)

# Fraction of what the reactor held at time `a` that is still in it at time `b`: what the
# continuous withdrawal and the dated withdrawals have left.
function remaining_fraction(model::ReactorModel, a::Real, b::Real)
    times, rates = model.outflow.times, model.outflow.rates
    withdrawn = 0.0
    for i in eachindex(times)
        start, stop = max(times[i], a), min(i < length(times) ? times[i+1] : Inf, b)
        stop > start && (withdrawn += rates[i] * (stop - start))
    end
    fraction = exp(-withdrawn)
    for event in model.events
        event isa Withdrawal && a < event.time < b && (fraction *= 1 - event.fraction)
    end
    return fraction
end

# Amount (mol) that solid `s` would hold at time `t`, in the state `u`, had it not
# reacted: its particles, and those consumed before it was fed again (events `:renewal`),
# less what the withdrawals took of them. Zero for a solid that only forms in the reactor.
#
# At the date of an event the state of a simulation is the one before the event: the
# particles consumed are then still in the number of particles, and a renewal or a
# withdrawal at `t` itself is not counted.
function unreacted(simulation::Simulation, u::AbstractVector, s::Integer, t::Real)
    model = simulation.model
    solid = model.solids[s]
    solid.reference > 0 || return zero(eltype(u))
    counts_crystals(model, s) && throw(ArgumentError(
        "solid \"$(solid.name)\" nucleates and grows: its number of particles is a number of " *
        "crystals, and the amount it would hold unreacted is not followed"))
    amount = u[model.layout.solid_count[s]] * solid.reference
    # A solid that has age classes: its particles consumed since it was last fed again.
    k = model.ring_of[s]
    k != 0 && model.rings[k].solid == s && (amount += u[model.rings[k].consumed] * solid.reference)
    for event in simulation.events
        event.kind == :renewal && event.name == solid.name && event.time < t || continue
        amount += event.value * remaining_fraction(model, event.time, t)
    end
    return amount
end

"""
    unreacted_amount(simulation, mineral, t)

Amount (mol) that the solids of a mineral would hold at time `t` had they not reacted:
what was charged and what the feeds brought, less what the withdrawals took. With
[`mineral_amount`](@ref) it gives the conversion of a mineral in a reactor that is fed
and withdrawn, `1 - mineral_amount / unreacted_amount`. Zero for a mineral that only
forms in the reactor.
"""
function unreacted_amount(simulation::Simulation, mineral::AbstractString, t::Real)
    model = simulation.model
    u = simulation.solution(t)
    return sum(unreacted(simulation, u, s, t) for s in mineral_solids(model, mineral))
end

"""
    tail_share(simulation, solid, t)

Share of the amount of a solid that has age classes ([`AgeClasses`](@ref)) which, at
time `t`, is outside the classes: the particles present at the start and those that have
left the ring, taken together at the size of their mean volume. Zero when the solid
holds nothing.

A large share for a solid that a feed has brought for long means that the ring is too
short: the particles leave it before they are consumed, and the result gets closer to
that of a single population.
"""
function tail_share(simulation::Simulation, solid::AbstractString, t::Real)
    model = simulation.model
    L = model.layout
    s = solid_index(model.solids, solid)
    k = model.ring_of[s]
    (k != 0 && model.rings[k].solid == s) || throw(ArgumentError("solid \"$solid\" has no age classes"))
    u = simulation.solution(t)
    own = max(u[L.solid_amount[s]], 0.0)
    total = own + sum(max(u[L.solid_amount[c]], 0.0) for c in model.rings[k].classes)
    return total > 0 ? own / total : 0.0
end

# Share of a solid made of the mass of its nuclei above which `simulate` warns.
const NUCLEI_WARNING = 0.01

"""
    crystal_count(simulation, name, t)

Number of crystals at time `t` of a solid, or of a solid solution, that forms by
nucleation and growth ([`NucleationGrowthRate`](@ref)).
"""
function crystal_count(simulation::Simulation, name::AbstractString, t::Real)
    model = simulation.model
    p = findfirst(phase -> phase.name == name, model.phases)
    if p !== nothing
        phase = model.phases[p]
        first(phase.laws) isa NucleationGrowthRate || throw(ArgumentError(
            "solid solution \"$name\" has no nucleation and growth law"))
        return simulation.solution(t)[model.layout.solid_count[first(phase.members)]]
    end
    s = solid_index(model.solids, name)
    any(r -> r.law isa NucleationGrowthRate && r.phase == 0 && first(only(r.solids)) == s, model.reactions) ||
        throw(ArgumentError("solid \"$name\" has no nucleation and growth law"))
    return simulation.solution(t)[model.layout.solid_count[s]]
end

# Law of nucleation and growth of a solid or of a solid solution, with the position of its
# number of crystals in the state and those of its amounts; `nothing` for another law.
function crystal_positions(model::ReactorModel, name::AbstractString)
    L = model.layout
    p = findfirst(phase -> phase.name == name, model.phases)
    if p !== nothing
        phase = model.phases[p]
        law = first(phase.laws)
        law isa NucleationGrowthRate || return nothing
        return law, L.solid_count[first(phase.members)], [L.solid_amount[s] for s in phase.members]
    end
    s = solid_index(model.solids, name)
    r = findfirst(r -> r.law isa NucleationGrowthRate && r.phase == 0 && first(only(r.solids)) == s, model.reactions)
    r === nothing && return nothing
    return model.reactions[r].law, L.solid_count[s], [L.solid_amount[s]]
end

"""
    nuclei_fraction(simulation, name, t)

Share of the amount of a solid, or of a solid solution, that is the mass of the nuclei of
its crystals at time `t`: `n_0 N / n`, with `N` its number of crystals, `n` its amount and
`n_0` the amount of one nucleus ([`NucleationGrowthRate`](@ref)); zero while the solid is
absent. Close to zero, the solid is made by the growth of its crystals and the size of the
nucleus does not matter. When it is not small, the solid is made of its nuclei: the
result then depends on `nucleus_size`, which is a convention, and the amount formed no
longer depends on the nucleation and on the growth through `A_n k_g³` only. The crystals
of a seeded solid are counted like the others. [`simulate`](@ref) warns when the share
exceeds 1 % at the end of a simulation.
"""
function nuclei_fraction(simulation::Simulation, name::AbstractString, t::Real)
    found = crystal_positions(simulation.model, name)
    found === nothing && throw(ArgumentError("\"$name\" has no nucleation and growth law"))
    law, count, amounts = found
    u = simulation.solution(t)
    amount = sum(u[i] for i in amounts)
    return amount > 0 ? min(1.0, crystal_amount(law, law.nucleus_size) * u[count] / amount) : 0.0
end

function phase_index(model::ReactorModel, name::AbstractString)
    p = findfirst(phase -> phase.name == name, model.phases)
    p === nothing && throw(ArgumentError("unknown solid solution \"$name\""))
    return p
end

"""
    phase_amount(simulation, name, t)

Total amount (mol) of the solid solution `name` at time `t`: the sum of its end members.
"""
function phase_amount(simulation::Simulation, name::AbstractString, t::Real)
    model = simulation.model
    return phase_total(simulation.solution(t), model, model.phases[phase_index(model, name)])
end

"""
    phase_composition(simulation, name, t) -> Vector{Pair{String,Float64}}

Mole fraction of each end member of the solid solution `name` at time `t`, in the order
of its end members. The fractions are `NaN` while the phase is absent.
"""
function phase_composition(simulation::Simulation, name::AbstractString, t::Real)
    model = simulation.model
    phase = model.phases[phase_index(model, name)]
    u = simulation.solution(t)
    amounts = [max(u[model.layout.solid_amount[s]], 0.0) for s in phase.members]
    total = sum(amounts)
    return [model.solids[s].name => (total > 0 ? amounts[e] / total : NaN)
            for (e, s) in enumerate(phase.members)]
end

"""
    total_saturation(state, members) -> Float64

Total saturation `Ω_tot = sum(IAP_e / K_e)` of an ideal solid solution whose end members
are the minerals `members`, in the solution `state`. The phase can form when it exceeds
one; the composition of the nucleus is `(IAP_e / K_e) / Ω_tot`.
"""
total_saturation(state::AqueousState, members::AbstractVector{<:AbstractString}) =
    sum(10.0^saturation_index(state, member) for member in members)

"""
    extent(simulation, reaction, t)

Cumulative extent (mol) of a reaction at time `t`. For a reaction that consumes a solid
that has age classes ([`AgeClasses`](@ref)), it is the extent over the solid as a whole:
the reaction and its copies for the classes.
"""
function extent(simulation::Simulation, reaction::AbstractString, t::Real)
    model = simulation.model
    j = findfirst(r -> r.name == reaction, model.reactions)
    j === nothing && throw(ArgumentError("unknown reaction \"$reaction\""))
    u = simulation.solution(t)
    return u[model.layout.extents[j]] + sum((u[model.layout.extents[c]] for c in model.copies[j]); init = 0.0)
end
