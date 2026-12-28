# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    ObservationOperator

Supertype of the observation operators: what a measurement sees of a simulation. An
operator `O <: ObservationOperator` implements

    observe(operator::O, simulation, t)

and returns the simulated value of the measured quantity at time `t`, in the unit of the
measurement. Operators that only need the solution implement
`observe(operator, state::AqueousState)` instead.
"""
abstract type ObservationOperator end

"""
    observe(operator, simulation, t)
    observe(operator, simulation, times::AbstractVector)
    observe(operator, state::AqueousState)

Simulated value of the quantity measured by an [`ObservationOperator`](@ref).
"""
observe(operator::ObservationOperator, simulation::Simulation, t::Real) =
    observe(operator, aqueous_state(simulation, t))
observe(operator::ObservationOperator, simulation::Simulation, times::AbstractVector{<:Real}) =
    [observe(operator, simulation, t) for t in times]

function component_indices(system::ChemicalSystem, names)
    available = species_names(system.components)
    return map(names) do name
        index = findfirst(==(string(name)), available)
        index === nothing && throw(ArgumentError("\"$name\" is not a component of the system"))
        index
    end
end

# Total of a list of components, in mol per kg of water.
nominal_molality(state::AqueousState, components::Vector{Int}) =
    sum(state.totals[c] for c in components) / state.water_mass

"""
    TotalConcentration(system, components; scale = 1.0, offset = 0.0, extensive = false)

Total dissolved amount of one or several components per kg of water, times `scale`, or,
with `extensive = true`, their total amount in the reactor (mol) times `scale`: the yield
of a metal is its dissolved amount over the amount in the feed. Total iron per kg of water:
total iron is `TotalConcentration(system, ["Fe+2", "Fe+3"])`. With
`scale = molar mass in mg/mol` the value is in mg per kg of water, which is compared with
measurements in mg/L under the assumption that one litre of solution holds one kg of
water. `offset` is added to the scaled value: with `offset = 100` and
`scale = -100 / c0`, the operator gives the percentage of an initial concentration `c0`
that has left the solution.
"""
struct TotalConcentration <: ObservationOperator
    components::Vector{Int}
    scale::Float64
    offset::Float64
    extensive::Bool
end

TotalConcentration(system::ChemicalSystem, components; scale::Real = 1.0, offset::Real = 0.0, extensive::Bool = false) =
    TotalConcentration(component_indices(system, components), Float64(scale), Float64(offset), extensive)

observe(operator::TotalConcentration, state::AqueousState) = operator.offset + operator.scale *
    nominal_molality(state, operator.components) * (operator.extensive ? state.water_mass : 1.0)

"""
    NernstPotential(couple; scale = 1.0)

Redox potential of the solution from the Nernst equation on the activities of a
[`RedoxCouple`](@ref), in volts against the standard hydrogen electrode times `scale`
(`scale = 1000` for millivolts). See [`Eh`](@ref).
"""
struct NernstPotential <: ObservationOperator
    couple::RedoxCouple
    scale::Float64
end

NernstPotential(couple::RedoxCouple; scale::Real = 1.0) = NernstPotential(couple, Float64(scale))

observe(operator::NernstPotential, state::AqueousState) = operator.scale * Eh(state, operator.couple)

"""
    NominalPotential(system, oxidized, reduced; quadratic, linear, constant)

Redox potential given by an empirical correlation on the *nominal* concentrations of a
couple, that is the total of each oxidation state whatever its speciation, in millivolts
against the standard hydrogen electrode:

    E = quadratic * T^2 + linear * T + constant
        + (R T ln10 / F) * 1000 * log10(C_ox,nominal / C_red,nominal)        T in kelvin

`oxidized` and `reduced` are lists of components. [`YuePotential`](@ref) gives the
coefficients of Yue et al. (2016) for the ferric/ferrous couple.
"""
struct NominalPotential <: ObservationOperator
    oxidized::Vector{Int}
    reduced::Vector{Int}
    quadratic::Float64
    linear::Float64
    constant::Float64
end

NominalPotential(system::ChemicalSystem, oxidized, reduced; quadratic::Real, linear::Real,
    constant::Real) = NominalPotential(component_indices(system, oxidized),
    component_indices(system, reduced), Float64(quadratic), Float64(linear), Float64(constant))

"""
    YuePotential(system, oxidized, reduced)

Correlation of Yue, Guezennec and Asselin (2016, Hydrometallurgy 164, 334-342,
doi 10.1016/j.hydromet.2016.06.027) for the
potential of the ferric/ferrous couple in sulfate solutions, on nominal concentrations:

    E (mV, SHE) = -1e-3 * T^2 + 0.91 * T + 492 + (R T ln10 / F) * 1000 * log10(Fe(III) / Fe(II))

It gives 679.5 mV at 42 degC for a ratio of one. It is defined on total concentrations,
not on activities: applying it to activities is not its definition.

What the article states about its use:

- The expression was established for the system H2SO4-Fe2(SO4)3-FeSO4-H2O, from 25 to
  150 degC (Yue et al., 2014, Hydrometallurgy 147-148, 196-209,
  doi 10.1016/j.hydromet.2014.05.008, as cited in the 2016 article and not read: its
  ranges of iron and acid concentrations are not verified here). The 2016 article checks it at 25 and 40 degC in leaching and
  bioleaching solutions that also hold copper and other metals, for nominal ratios from
  0.01 to 1000, and recommends a validation for each new solution chemistry.
- Its potentials refer to the standard hydrogen electrode **at 25 degC**. A potential
  measured against the hydrogen electrode at the temperature of the solution differs by
  the thermal correction of that electrode: about 10 mV at 40 degC according to the
  article, not given at higher temperatures. This correction is not applied here.
"""
YuePotential(system::ChemicalSystem, oxidized, reduced) =
    NominalPotential(system, oxidized, reduced; quadratic = -1e-3, linear = 0.91, constant = 492.0)

function observe(operator::NominalPotential, state::AqueousState)
    T = state.temperature
    ratio = nominal_molality(state, operator.oxidized) / nominal_molality(state, operator.reduced)
    return operator.quadratic * T^2 + operator.linear * T + operator.constant +
           1000 * nernst_slope(T) * log10(ratio)
end

"""
    ReagentAdded(name; scale = 1.0, offset = 0.0)

Cumulative amount of reagent added by the controller called `name` up to the time
considered, in mol times `scale`, plus `offset` (what was consumed before the start of
the simulation, in the unit of the measurement). It is the consumption of protons measured by the acid
added to hold the pH: `ReagentAdded("pH_control"; scale = 2000)` for sulfuric acid, in
mmol of H+.
"""
struct ReagentAdded <: ObservationOperator
    name::String
    scale::Float64
    offset::Float64
end

ReagentAdded(name::AbstractString; scale::Real = 1.0, offset::Real = 0.0) =
    ReagentAdded(String(name), Float64(scale), Float64(offset))

function observe(operator::ReagentAdded, simulation::Simulation, t::Real)
    # A continuous regulation is a reaction of the model: its extent is the amount added.
    added = any(r -> r.name == operator.name, simulation.model.reactions) ?
            extent(simulation, operator.name, t) :
            sum((event.value for event in simulation.events
                 if event.kind == :control && event.name == operator.name && event.time <= t); init = 0.0)
    return operator.offset + operator.scale * added
end

"""
    SolidAmount(solid; scale = 1.0, offset = 0.0)

Amount of a solid of the model, in mol times `scale`, plus `offset`: what a final analysis
of the residue measures (elemental sulfur formed, for example).
"""
struct SolidAmount <: ObservationOperator
    solid::String
    scale::Float64
    offset::Float64
end

SolidAmount(solid::AbstractString; scale::Real = 1.0, offset::Real = 0.0) =
    SolidAmount(String(solid), Float64(scale), Float64(offset))

observe(operator::SolidAmount, simulation::Simulation, t::Real) =
    operator.offset + operator.scale * solid_amount(simulation, operator.solid, t)

"""
    MineralAmount(mineral; scale = 1.0, offset = 0.0)

Amount of a mineral, in mol times `scale`, plus `offset`: the sum of the solids made of
it ([`mineral_amount`](@ref)).
"""
struct MineralAmount <: ObservationOperator
    mineral::String
    scale::Float64
    offset::Float64
end

MineralAmount(mineral::AbstractString; scale::Real = 1.0, offset::Real = 0.0) =
    MineralAmount(String(mineral), Float64(scale), Float64(offset))

observe(operator::MineralAmount, simulation::Simulation, t::Real) =
    operator.offset + operator.scale * mineral_amount(simulation, operator.mineral, t)

"""
    ResidueYield(system, element; scale = 1.0, solids = [])

Leaching yield of an element read on the solids, as an analysis of the residue gives it:
`1 - held / unreacted`, times `scale` (`100` for a percentage).

- `held`: amount of the element in the solids of the reactor at the time considered,
  whatever holds it: what is left of the minerals, and the solids formed since (the iron
  of a jarosite).
- `unreacted`: amount of the element that the solids charged and fed would hold at that
  time had none of them reacted: their intact particles, which the feeds bring and the
  withdrawals take ([`unreacted_amount`](@ref)).

It is the mass balance of the element on the solid: the yield that the masses and the
contents of the feed and of the residue give. A yield computed from the contents alone
(`1 - content of the residue / content of the feed`) differs from it by the change of
mass of the solid. A solid that only forms in the reactor, and one that nucleates and
grows, hold the element without having been charged or fed: they count in `held` only.
`solids` restricts both sums to some solids of the model (all of them when empty).
"""
struct ResidueYield <: ObservationOperator
    element::Int
    solids::Vector{String}
    scale::Float64
end

function ResidueYield(system::ChemicalSystem, element::AbstractString; scale::Real = 1.0, solids = String[])
    index = findfirst(==(String(element)), system.elements)
    index === nothing && throw(ArgumentError("\"$element\" is not an element of the chemical system"))
    return ResidueYield(index, String[string(name) for name in solids], Float64(scale))
end

function observe(operator::ResidueYield, simulation::Simulation, t::Real)
    model = simulation.model
    L = model.layout
    u = simulation.solution(t)
    # A solid that has age classes is named as a whole.
    chosen = isempty(operator.solids) ? eachindex(model.solids) :
             reduce(vcat, [solid_parts(model, solid_index(model.solids, name)) for name in operator.solids])
    held = intact = 0.0
    for s in chosen
        content = model.solids[s].elements[operator.element]
        content == 0 && continue
        held += content * max(u[L.solid_amount[s]], 0.0)
        counts_crystals(model, s) || (intact += content * unreacted(simulation, u, s, t))
    end
    intact > 0 || throw(ArgumentError(
        "residue yield: no solid charged or fed holds \"$(model.system.elements[operator.element])\""))
    return operator.scale * (1 - held / intact)
end

"""
    BiomassAmount(solid; scale = 1.0)

Amount of biomass times `scale` (`1 / volume` for a concentration): the solid `solid` when
the biomass is a state of the model, or else the imposed profile of the biological
oxidation. The unit is that of the biomass of the configuration (cells, gene copies).
"""
struct BiomassAmount <: ObservationOperator
    solid::String
    scale::Float64
end

BiomassAmount(solid::AbstractString = "Biomass"; scale::Real = 1.0) = BiomassAmount(String(solid), Float64(scale))

function observe(operator::BiomassAmount, simulation::Simulation, t::Real)
    model = simulation.model
    any(s -> s.name == operator.solid, model.solids) &&
        return operator.scale * solid_amount(simulation, operator.solid, t)
    for reaction in model.reactions
        law = reaction.law
        law isa BioOxidationRate{BiomassProfile} && return operator.scale * law.biomass(t)
    end
    throw(ArgumentError("biomass operator: no solid \"$(operator.solid)\" and no imposed biomass"))
end

"""
    Log10Of(operator)

Decimal logarithm of what `operator` observes, for a quantity measured over several
orders of magnitude (biomass): its residuals are then on `log10` and its uncertainty is
in decades. A value that is not positive gives `-Inf`.
"""
struct Log10Of{O<:ObservationOperator} <: ObservationOperator
    operator::O
end

decimal_logarithm(value) = value > 0 ? log10(value) : -Inf
observe(operator::Log10Of, simulation::Simulation, t::Real) =
    decimal_logarithm(observe(operator.operator, simulation, t))
observe(operator::Log10Of, simulation::Simulation, times::AbstractVector{<:Real}) =
    decimal_logarithm.(observe(operator.operator, simulation, times))

"""
    SolidConversion(solid; scale = 1.0)

Fraction of the initial amount of a solid that has left it, `1 - n(t) / n(0)`, times
`scale` (`100` for a yield in percent). For a metal carried by one solid of fixed
composition this is its leaching yield. Withdrawals are not corrected for.
"""
struct SolidConversion <: ObservationOperator
    solid::String
    scale::Float64
end

SolidConversion(solid::AbstractString; scale::Real = 1.0) = SolidConversion(String(solid), Float64(scale))

function observe(operator::SolidConversion, simulation::Simulation, t::Real)
    s = solid_index(simulation.model.solids, operator.solid)
    initial = simulation.model.solids[s].initial
    initial > 0 || throw(ArgumentError("solid \"$(operator.solid)\" has no initial amount"))
    return operator.scale * (1 - solid_amount(simulation, operator.solid, t) / initial)
end

# Root of the continuous function `f` between `a` and `b`, where it takes the values `fa`
# and `fb` of opposite signs: false position with the Illinois correction, which keeps
# the bracket and halves the weight of an end that stays in place.
function bracketed_root(f, a::Float64, b::Float64, fa::Float64, fb::Float64; tolerance::Float64 = 1e-12)
    fa * fb <= 0 || throw(ArgumentError("the function does not change sign on the interval"))
    width = abs(b - a)
    for _ in 1:200
        (fa == 0 || abs(b - a) <= tolerance * width) && return a
        fb == 0 && return b
        x = (a * fb - b * fa) / (fb - fa)
        fx = f(x)
        if fx * fb < 0
            a, fa = b, fb
        else
            fa /= 2
        end
        b, fb = x, fx
    end
    return b
end

# Reaction by which the pure solid `s` of the model precipitates.
function precipitation_reaction(model::ReactorModel, s::Integer)
    r = findfirst(r -> r.law isa PrecipitationLaw && r.phase == 0 && first(only(r.solids)) == s, model.reactions)
    r === nothing && throw(ArgumentError(
        "solid \"$(model.solids[s].name)\" has no precipitation law: no amount at equilibrium"))
    return model.reactions[r]
end

"""
    equilibrium_amount(simulation, solid) -> Float64

Amount (mol) that the solid holds once at equilibrium with the solution of the end of the
simulation: its amount at that time plus what the solution can still deposit (or less
what it can still dissolve), the reactor being closed from then on and no other reaction
advancing. The solubility is that of the precipitation law of the solid. In a closed
reactor where the solid alone reacts, the result does not depend on the simulated
duration; it is what a crystallised fraction is normalised by.
"""
function equilibrium_amount(simulation::Simulation, solid::AbstractString)
    model = simulation.model
    L = model.layout
    s = solid_index(model.solids, solid)
    reaction = precipitation_reaction(model, s)
    law = reaction.law
    u = simulation.solution.u[end]
    totals, held = u[1:L.nc], u[L.solid_amount[s]]
    # Logarithm of the saturation ratio once `extent` mol more of the solid have formed.
    function ln_omega(extent)
        state = speciate(SpeciationProblem(model.system, model.equations.model,
            totals .+ extent .* reaction.components; temperature = model.temperature,
            logk_source = model.logk_source))
        return ln_saturation(law.nu, law.ln_k, state.ln_activities)
    end
    now = ln_omega(0.0)
    if now > 0
        # No more than what the scarcest component allows.
        limit = minimum(totals[c] / -reaction.components[c] for c in eachindex(totals)
                        if reaction.components[c] < 0 && totals[c] > 0)
        upper, value = limit / 2, ln_omega(limit / 2)
        while value > 0
            upper = (upper + limit) / 2
            limit - upper > 1e-12 * limit || throw(ArgumentError(
                "solid \"$solid\": no equilibrium before a component is exhausted"))
            value = ln_omega(upper)
        end
        return held + bracketed_root(ln_omega, 0.0, upper, now, value)
    elseif now < 0 && held > 0
        emptied = ln_omega(-held)
        emptied <= 0 && return 0.0
        return held + bracketed_root(ln_omega, -held, 0.0, emptied, now)
    end
    return held
end

# Amount of the solid at the start of the simulation and amount that makes a crystallised
# fraction of one.
function fraction_bounds(simulation::Simulation, solid::AbstractString, normalisation)
    s = solid_index(simulation.model.solids, solid)
    i = simulation.model.layout.solid_amount[s]
    solution = simulation.solution
    initial = first(solution.u)[i]
    reference = if normalisation === :final
        last(solution.u)[i]
    elseif normalisation === :equilibrium
        equilibrium_amount(simulation, solid)
    else
        first(solution.t) <= normalisation <= last(solution.t) || throw(ArgumentError(
            "solid \"$solid\": the time of the normalisation ($normalisation) is outside the simulated interval"))
        solution(normalisation)[i]
    end
    reference > initial || throw(ArgumentError(
        "solid \"$solid\": nothing has formed at the reference of the normalisation"))
    return i, initial, reference
end

function checked_normalisation(normalisation)
    normalisation isa Real && return Float64(normalisation)
    normalisation in (:final, :equilibrium) || throw(ArgumentError(
        "the normalisation is `:final`, `:equilibrium` or a time"))
    return normalisation
end

"""
    CrystallisedFraction(solid; normalisation = :equilibrium, scale = 1.0)

Fraction of a solid that has crystallised, `(n(t) - n(0)) / (n_ref - n(0))` times `scale`:
what the normalised area of a diffraction peak follows. `n(0)` is the amount at the
start of the simulation and `n_ref` depends on `normalisation`:

- `:equilibrium`: the amount at equilibrium with the solution, computed by the package
  ([`equilibrium_amount`](@ref)). The fraction then does not depend on the simulated
  duration, and it stays below one as long as the equilibrium is not reached.
- `:final`: the amount at the end of the simulation. The fraction is one at that time
  whatever the model: it depends on the simulated duration, which must be that of the
  measurement.
- a time: the amount at that time, in the time unit of the simulation.

A measurement normalised by its last point is compared with `:final`, or with the time
of that point, only if the crystallisation was complete; otherwise the two differ by the
ratio of the reference amounts.
"""
struct CrystallisedFraction <: ObservationOperator
    solid::String
    normalisation::Union{Symbol,Float64}
    scale::Float64
end

CrystallisedFraction(solid::AbstractString; normalisation = :equilibrium, scale::Real = 1.0) =
    CrystallisedFraction(String(solid), checked_normalisation(normalisation), Float64(scale))

# The reference amount is computed once for all the times.
function observe(operator::CrystallisedFraction, simulation::Simulation, times::AbstractVector{<:Real})
    i, initial, reference = fraction_bounds(simulation, operator.solid, operator.normalisation)
    return [operator.scale * (simulation.solution(t)[i] - initial) / (reference - initial) for t in times]
end

observe(operator::CrystallisedFraction, simulation::Simulation, t::Real) = only(observe(operator, simulation, [t]))

"""
    InductionTime(solid; threshold, normalisation = :equilibrium, scale = 1.0)

Time, counted from the start of the simulation and multiplied by `scale`, at which the
crystallised fraction of a solid ([`CrystallisedFraction`](@ref), same `normalisation`)
first reaches `threshold`: the induction time read on a curve of crystallisation, whose
detection limit the threshold stands for. The crossing is located between two steps of
the solver, then on its continuous interpolation. The time at which the operator is
evaluated is not used: the series holds one point, whose value is the measured time.

When the fraction `alpha_end` at the end `t_end` of the simulation is below the
threshold, the operator returns `t_end * (threshold / alpha_end)^(1/4)`: the time at
which the threshold would be reached if the fraction went on growing as the fourth power
of time, which is how it starts at constant supersaturation. This continuation equals
`t_end` when the threshold is just reached, so that the observation is continuous in the
parameters. It is not a prediction: a simulation long enough avoids it. When nothing has
formed at the end, there is no induction time and an error is raised (a failed
simulation for a calibration).

An induction time spans orders of magnitude: observe it in log10 (`log10: true` in a
configuration file, [`Log10Of`](@ref) otherwise).
"""
struct InductionTime <: ObservationOperator
    solid::String
    threshold::Float64
    normalisation::Union{Symbol,Float64}
    scale::Float64
end

function InductionTime(solid::AbstractString; threshold::Real, normalisation = :equilibrium, scale::Real = 1.0)
    0 < threshold < 1 || throw(ArgumentError("induction time: the threshold is a fraction between 0 and 1"))
    return InductionTime(String(solid), Float64(threshold), checked_normalisation(normalisation), Float64(scale))
end

function induction_time(operator::InductionTime, simulation::Simulation)
    i, initial, reference = fraction_bounds(simulation, operator.solid, operator.normalisation)
    solution = simulation.solution
    start, stop = first(solution.t), last(solution.t)
    target = initial + operator.threshold * (reference - initial)
    k = findfirst(u -> u[i] >= target, solution.u)
    if k === nothing
        reached = (last(solution.u)[i] - initial) / (reference - initial)
        reached > 0 || throw(ArgumentError(
            "solid \"$(operator.solid)\": nothing has formed at the end of the simulation, no induction time"))
        return operator.scale * (stop - start) * (operator.threshold / reached)^(1 / 4)
    end
    k == 1 && return 0.0
    below, above = solution.t[k-1], solution.t[k]
    for _ in 1:60
        above - below > 1e-12 * (stop - start) || break
        middle = (below + above) / 2
        solution(middle)[i] >= target ? (above = middle) : (below = middle)
    end
    return operator.scale * (above - start)
end

observe(operator::InductionTime, simulation::Simulation, ::Real) = induction_time(operator, simulation)
observe(operator::InductionTime, simulation::Simulation, times::AbstractVector{<:Real}) =
    fill(induction_time(operator, simulation), length(times))

"""
    ObservationSeries

A measured series: `name`, `times`, `values`, `unit`, and the `status` of each point as
given by the data file.
"""
struct ObservationSeries
    name::String
    times::Vector{Float64}
    values::Vector{Float64}
    unit::String
    status::Vector{String}
end

"""
    load_series(file; series = "serie", time = "t_jour", value = "valeur", unit = "unite",
                status = "statut") -> Dict{String,ObservationSeries}

Read the measured series of a CSV file with one row per point. The keyword arguments
give the names of the columns; the defaults are those of the files of
`data/experiments`. Times and values are kept in the units of the file.
"""
function load_series(file::AbstractString; series::AbstractString = "serie",
    time::AbstractString = "t_jour", value::AbstractString = "valeur",
    unit::AbstractString = "unite", status::AbstractString = "statut")
    isfile(file) || throw(ArgumentError("data file not found: $file"))
    lines = filter(!isempty, strip.(readlines(file)))
    header = String.(strip.(split(first(lines), ',')))
    function column(name)
        index = findfirst(==(name), header)
        index === nothing && throw(ArgumentError("$file: no column \"$name\""))
        return index
    end
    is, it, iv = column(series), column(time), column(value)
    iu, ist = findfirst(==(unit), header), findfirst(==(status), header)
    result = Dict{String,ObservationSeries}()
    for line in lines[2:end]
        fields = String.(strip.(split(line, ',')))
        length(fields) == length(header) || throw(ArgumentError(
            "$file: a row does not have $(length(header)) fields: $line"))
        entry = get!(result, fields[is]) do
            ObservationSeries(fields[is], Float64[], Float64[],
                iu === nothing ? "" : fields[iu], String[])
        end
        push!(entry.times, parse(Float64, fields[it]))
        push!(entry.values, parse(Float64, fields[iv]))
        push!(entry.status, ist === nothing ? "" : fields[ist])
    end
    return result
end

"Environment variable that overrides the directory of the measured data."
const DATA_VARIABLE = "MULTIPHASEREACTORS_DATA"

"""
    observations_path(config) -> String

Directory of the measured data of a configuration: the environment variable
`MULTIPHASEREACTORS_DATA` if it is set, otherwise the key `observations` of the file,
searched from the directory of the file and then from the package. The data are not
part of the package: the directory may be outside the repository. Throws an error when
it is not given or does not exist.
"""
function observations_path(config::ModelConfig)
    given = get(ENV, DATA_VARIABLE, "")
    if isempty(given)
        section = get(config.sections, "observations", nothing)
        section isa AbstractDict && (section = get(section, "directory", nothing))
        section === nothing && throw(ArgumentError(
            "no data directory: set the key `observations` of the configuration (a path, or " *
            "a mapping with `directory`) or the environment variable $DATA_VARIABLE"))
        given = string(section)
    end
    candidates = isabspath(given) ? [given] :
                 [joinpath(dirname(config.path), given), joinpath(pkgdir(@__MODULE__), given), given]
    for candidate in candidates
        isdir(candidate) && return abspath(candidate)
    end
    throw(ArgumentError("data directory not found: $given (searched: $(join(candidates, ", ")))"))
end

"""
    deviation(operator, simulation, series; time_factor = 1.0) -> NamedTuple

Deviation between a simulation and a measured series: `rms`, `bias` (mean of model minus
data), `largest` (largest absolute deviation) and the number of points `count`.
`time_factor` converts the times of the series into the time unit of the simulation
(1440 from days to minutes). Points outside the simulated interval are ignored.
"""
function deviation(operator::ObservationOperator, simulation::Simulation,
    series::ObservationSeries; time_factor::Real = 1.0)
    first_time, last_time = first(simulation.solution.t), last(simulation.solution.t)
    times = series.times .* time_factor
    inside = findall(t -> first_time <= t <= last_time, times)
    differences = observe(operator, simulation, times[inside]) .- series.values[inside]
    isempty(differences) && throw(ArgumentError(
        "series \"$(series.name)\": no point in the simulated interval"))
    return (rms = sqrt(sum(abs2, differences) / length(differences)),
        bias = sum(differences) / length(differences),
        largest = maximum(abs, differences), count = length(differences))
end

"""
    Observation

A measured series with what it sees of the model: `name`, `operator`
([`ObservationOperator`](@ref)), `series` ([`ObservationSeries`](@ref)), the standard
uncertainty `sigma` of each point, and `time_factor`, which converts the times of the
series into the time unit of the simulation.
"""
struct Observation
    name::String
    operator::ObservationOperator
    series::ObservationSeries
    sigma::Vector{Float64}
    time_factor::Float64
    group::String
end

const OBSERVATION_KEYS = ("directory", "metadata", "time_factor", "series")
const SERIES_KEYS = ("name", "file", "series", "operator", "uncertainty", "group")

# Normalisation of a crystallised fraction: `equilibrium` (default), `final` or a time.
function parse_normalisation(entry::AbstractDict, context)
    given = option(entry, "normalisation", "equilibrium")
    given isa Real && return Float64(given)
    string(given) in ("equilibrium", "final") || throw(ArgumentError(
        "$context: the normalisation is `equilibrium`, `final` or a time"))
    return Symbol(string(given))
end

function parse_operator(config::ModelConfig, entry::AbstractDict, context)
    system = config.system
    kind = string(required(entry, "type", context))
    scale = Float64(option(entry, "scale", 1.0))
    couple() = config.redox_couple === nothing ? throw(ArgumentError(
        "$context: this operator needs a `redox_couple` in the configuration")) : config.redox_couple
    aqueous = species_names(aqueous_species(system))
    if kind == "nernst"
        return NernstPotential(couple(); scale)
    elseif kind == "yue"
        return YuePotential(system, [aqueous[couple().oxidized]], [aqueous[couple().reduced]])
    elseif kind == "total_concentration"
        return TotalConcentration(system, string_list(required(entry, "components", context), "components");
            scale, offset = Float64(option(entry, "offset", 0.0)),
            extensive = string(option(entry, "per", "water")) == "reactor")
    elseif kind == "reagent_added"
        return ReagentAdded(string(required(entry, "controller", context)); scale,
            offset = Float64(option(entry, "offset", 0.0)))
    elseif kind == "solid_amount"
        return SolidAmount(string(required(entry, "solid", context)); scale,
            offset = Float64(option(entry, "offset", 0.0)))
    elseif kind == "solid_conversion"
        return SolidConversion(string(required(entry, "solid", context)); scale)
    elseif kind == "mineral_amount"
        return MineralAmount(string(required(entry, "mineral", context)); scale,
            offset = Float64(option(entry, "offset", 0.0)))
    elseif kind == "residue_yield"
        return ResidueYield(system, string(required(entry, "element", context)); scale,
            solids = string_list(option(entry, "solids", String[]), "solids"))
    elseif kind == "biomass"
        return BiomassAmount(string(option(entry, "solid", "Biomass")); scale)
    elseif kind == "crystallised_fraction"
        return CrystallisedFraction(string(required(entry, "solid", context));
            normalisation = parse_normalisation(entry, context), scale)
    elseif kind == "induction_time"
        return InductionTime(string(required(entry, "solid", context));
            threshold = Float64(required(entry, "threshold", context)),
            normalisation = parse_normalisation(entry, context), scale)
    end
    throw(ArgumentError("$context: unknown operator \"$kind\""))
end

# Operator of an entry of the series of the `observations` section, in log10 when the
# entry asks for it.
function series_operator(config::ModelConfig, entry::AbstractDict, context)
    operator_entry = required(entry, "operator", context)
    operator = parse_operator(config, operator_entry, context)
    return Bool(option(operator_entry, "log10", false)) ? Log10Of(operator) : operator
end

"""
    observation_operators(config) -> Vector{ObservationOperator}

Operators of the series of the `observations` section, in the order of the series,
without reading the data files again: what changes when a number of an operator is a
calibration parameter (the threshold of an induction time).
"""
function observation_operators(config::ModelConfig)
    section = get(config.sections, "observations", nothing)
    section isa AbstractDict && haskey(section, "series") || throw(ArgumentError(
        "the configuration has no `observations` section with `series`"))
    return ObservationOperator[series_operator(config, entry,
        "observation \"$(required(entry, "name", "observations"))\"") for entry in section["series"]]
end

# Standard uncertainty of each point of a series. `rule` is a number, or a mapping
# `{resolution, minimum}`: the uncertainty of a point is its number of pixels (given per
# status of the point) times the resolution of the digitization, and at least `minimum`.
function point_uncertainties(series::ObservationSeries, rule, pixels::AbstractDict, context)
    rule isa Real && return fill(Float64(rule), length(series.values))
    rule isa AbstractDict || throw(ArgumentError("$context: no uncertainty for this series"))
    resolution = Float64(option(rule, "resolution", 0.0))
    minimum_value = Float64(option(rule, "minimum", 0.0))
    default = Float64(get(pixels, "default", 2.0))
    sigma = [max(minimum_value, resolution * Float64(get(pixels, status, default))) for status in series.status]
    all(>(0), sigma) || throw(ArgumentError("$context: the uncertainty must be positive"))
    return sigma
end

"""
    load_observations(config) -> Vector{Observation}

Measured series of a configuration, from its `observations` section:

```yaml
observations:
  directory: data/experiments/hubau2020/donnees
  metadata: ../metadata.yaml
  time_factor: 1.0
  series:
    - name: Eh
      file: fig9_abiotiques_Eh_consommation_H.csv
      series: Eh_abiotique_eau_acidifiee
      operator: {type: nernst, scale: 1000}
```

Operators: `nernst`, `yue`, `total_concentration` (`components`, `per: water` or
`reactor`, `offset`), `reagent_added` (`controller`, `offset`), `solid_conversion` (`solid`),
`solid_amount` (`solid`, `offset`), `mineral_amount` (`mineral`, `offset`: the sum of the
solids made of a mineral), `residue_yield` (`element`, optional list of `solids`: the yield
read on the solids, [`ResidueYield`](@ref)), `biomass` (`solid`, by default `Biomass`; the imposed
profile when there is no such solid), `crystallised_fraction` (`solid`, `normalisation`:
`equilibrium`, `final` or a time), `induction_time` (`solid`, `threshold`,
`normalisation`), each with a `scale`. With `log10: true` the
operator observes the decimal logarithm of the quantity ([`Log10Of`](@ref)): the measured
values are converted, and the `uncertainty` of the series, required, is in decades.

The uncertainty of each point comes from the key `uncertainty` of the series (a number),
or from the block `observation_uncertainty` of the metadata file: `pixels` gives a number
of pixels per status of a point, and `series` gives, per prefix of series name, the
`resolution` of the digitization per pixel and an optional `minimum`.
"""
function load_observations(config::ModelConfig)
    section = get(config.sections, "observations", nothing)
    section isa AbstractDict || throw(ArgumentError(
        "the `observations` section must be a mapping with `directory` and `series`"))
    known_keys(section, OBSERVATION_KEYS, "observations")
    directory = observations_path(config)
    rules, pixels = Dict{String,Any}(), Dict{String,Any}()
    if haskey(section, "metadata")
        file = normpath(joinpath(directory, string(section["metadata"])))
        isfile(file) || throw(ArgumentError("observations: metadata file not found: $file"))
        block = get(YAML.load_file(file), "observation_uncertainty", Dict())
        rules = string_keys(get(block, "series", Dict()))
        pixels = string_keys(get(block, "pixels", Dict()))
    end
    factor = Float64(option(section, "time_factor", 1.0))
    files = Dict{String,Dict{String,ObservationSeries}}()
    return map(required(section, "series", "observations")) do entry
        name = string(required(entry, "name", "observations"))
        context = "observation \"$name\""
        known_keys(entry, SERIES_KEYS, context)
        file = string(required(entry, "file", context))
        table = get!(() -> load_series(joinpath(directory, file)), files, file)
        key = string(required(entry, "series", context))
        haskey(table, key) || throw(ArgumentError("$context: no series \"$key\" in $file"))
        series = table[key]
        rule = haskey(entry, "uncertainty") ? entry["uncertainty"] :
               let prefixes = [p for p in keys(rules) if startswith(key, p)]
            isempty(prefixes) ? nothing : rules[argmax(length, prefixes)]
        end
        operator = series_operator(config, entry, context)
        if operator isa Log10Of
            haskey(entry, "uncertainty") || throw(ArgumentError(
                "$context: a series observed in log10 needs its `uncertainty`, in decades"))
            all(>(0), series.values) || throw(ArgumentError("$context: log10 of a value that is not positive"))
            series = ObservationSeries(series.name, series.times, log10.(series.values),
                "log10(" * series.unit * ")", series.status)
        end
        Observation(name, operator, series, point_uncertainties(series, rule, pixels, context), factor,
            string(option(entry, "group", name)))
    end
end
