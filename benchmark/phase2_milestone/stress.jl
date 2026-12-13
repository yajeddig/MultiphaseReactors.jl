# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Stress tests of the mass matrix formulation, after the risk milestone:
#   a. realistic ionic strength: total iron from 8 to about 21 g/L;
#   b. discontinuities: a dated addition of acid and the exhaustion of a solid;
#   and the cost of one Jacobian evaluation.
#
# Same prototype as milestone.jl (rate laws written here, arbitrary parameter values),
# with the dense Jacobian and the generic speciation residual of the package.
#
#     julia --project=benchmark benchmark/phase2_milestone/stress.jl

using MultiphaseReactors
using MultiphaseReactors: solution_state, speciation_residual, balance_scale
using ForwardDiff
using LinearAlgebra
using OrdinaryDiffEqBDF: FBDF
using OrdinaryDiffEqRosenbrock: Rodas5P
using Printf
using SciMLBase: CallbackSet, ContinuousCallback, DiscreteCallback, NoInit, ODEFunction,
    ODEProblem, solve, successful_retcode, u_modified!

const T = 315.15
const DAY = 24 * 60.0
const IRON_MOLAR_MASS = 55.847
const db = load_thermoddem()

# Everything the right-hand side needs, in one concretely typed object.
struct Prototype{E}
    system::ChemicalSystem
    equations::E
    nc::Int
    ns::Int
    ferrous::Int
    ferric::Int
    pyrite::Vector{Float64}          # stoichiometry in components
    oxidation::Vector{Float64}
    jarosite::Vector{Float64}
    ln_k_jarosite::Float64
    pyrite_0::Float64
    k_pyrite::Float64
    k_oxidation::Float64
    k_jarosite::Float64
    scale::Vector{Float64}
    pyrite_active::Base.RefValue{Bool}
    inputs::Vector{Float64}          # elements brought by dated additions
end

const EXTRA = ["Co+2" => "CoSO4", "Ni+2" => "NiSO4", "Zn+2" => "ZnSO4", "Mg+2" => "MgSO4",
    "Ca+2" => "CaSO4", "Na+" => "Na2SO4", "NH4+" => "(NH4)2SO4"]

function build(; recipe, pyrite_0, k_pyrite, k_oxidation = 1e-2, k_jarosite = 2e-5,
    target_pH = 1.8, large = false)
    extra = large ? EXTRA : Pair{String,String}[]
    system = ChemicalSystem(db, ["H2O"; "H+"; "SO4-2"; "Fe+2"; "Fe+3"; "K+"; first.(extra)];
        minerals = ["Jarosite(K)"], solvent = "H2O")
    model = activity_model(:bdot, db, system)
    nc = length(system.components)
    names = species_names(aqueous_species(system))
    index(name) = findfirst(==(name), names)
    solution = solution_recipe(system; recipe = merge(recipe, Dict(last(p) => 0.005 for p in extra)),
        pH = target_pH, adjust_with = "H2SO4")
    initial = speciate(SpeciationProblem(system, model, solution; temperature = T))
    equations = SpeciationEquations(system, model, T, trues(nc))
    ln_m = log.(initial.molalities[equations.solutes])
    oxidation = zeros(nc)
    oxidation[index("Fe+2")] = -1.0
    oxidation[index("H+")] = -1.0
    oxidation[index("Fe+3")] = 1.0
    oxidation[index("H2O")] = 0.5
    prototype = Prototype(system, equations, nc, length(equations.solutes), index("Fe+2"),
        index("Fe+3"), formula_components(system, "FeS2"), oxidation,
        system.nu_minerals[1, :], log(10) * logk(system.logk_minerals[1], T), pyrite_0,
        k_pyrite, k_oxidation, k_jarosite,
        balance_scale(equations, ln_m, initial.water_mass, initial.totals), Ref(true),
        zeros(length(system.elements)))
    u0 = [initial.totals; pyrite_0; 0.0; 0.0; ln_m; log(initial.water_mass)]
    return prototype, u0, initial
end

function rhs!(du, u, p::Prototype, t)
    nc, ns = p.nc, p.ns
    ln_m = view(u, nc+4:nc+3+ns)
    water = exp(u[end])
    m, ln_a = solution_state(p.equations, ln_m)
    dissolution = zero(eltype(u))
    if p.pyrite_active[]
        area = p.pyrite_0 * 23.94e-6 * 6 / 10e-6 * (max(u[nc+1], 0) / p.pyrite_0)^(2 / 3)
        dissolution = p.k_pyrite * area * exp(0.57 * (ln_a[p.ferric] - ln_a[p.ferrous]))
    end
    oxidation = p.k_oxidation * m[p.ferrous] * water
    ln_omega = -p.ln_k_jarosite
    for c in 1:nc
        p.jarosite[c] == 0 || (ln_omega += p.jarosite[c] * ln_a[c])
    end
    precipitation = p.k_jarosite * water * max(exp(ln_omega / 6) - 1, 0)
    for c in 1:nc
        du[c] = p.pyrite[c] * dissolution + p.oxidation[c] * oxidation - p.jarosite[c] * precipitation
    end
    du[nc+1] = -dissolution
    du[nc+2] = precipitation
    du[nc+3] = oxidation / 4
    du[nc+4:end] .= speciation_residual(p.equations, ln_m, water, view(u, 1:nc), p.scale)
    return du
end

mass_matrix(p::Prototype, n) = Diagonal([ones(p.nc + 3); zeros(n - p.nc - 3)])

# Recompute the algebraic unknowns from the totals after a discontinuous change.
function respeciate!(u, p::Prototype)
    state = speciate(SpeciationProblem(p.system, p.equations.model, u[1:p.nc]; temperature = T))
    u[p.nc+4:p.nc+3+p.ns] .= log.(state.molalities[p.equations.solutes])
    u[end] = log(state.water_mass)
    return state
end

algebraic_residual(u, p) = maximum(abs, rhs!(similar(u), u, p, 0.0)[p.nc+4:end])

# Elements in the solution, the solids and the oxygen consumed, minus dated inputs.
function element_totals(u, p::Prototype)
    elements = p.system.elements
    column(e) = findfirst(==(e), elements)
    totals = element_matrix(p.system.components, elements)' * u[1:p.nc]
    totals[column("Fe")] += u[p.nc+1]
    totals[column("S")] += 2 * u[p.nc+1]
    for (e, n) in p.system.minerals[1].elements
        totals[column(e)] += n * u[p.nc+2]
    end
    totals[column("O")] -= 2 * u[p.nc+3]
    return totals
end

function balance_errors(solution, p, inputs_at)
    reference = element_totals(solution.u[1], p)
    z = charges(p.system.components)
    elements = charge = 0.0
    for (i, (t, u)) in enumerate(zip(solution.t, solution.u))
        # A time saved twice is an event: the second point is the state after it.
        after_event = i > 1 && solution.t[i-1] == t
        difference = element_totals(u, p) .- inputs_at(t, after_event) .- reference
        elements = max(elements, maximum(abs.(difference) ./ abs.(reference)))
        charge = max(charge, abs(sum(z .* u[1:p.nc])) / sum(abs.(z .* u[1:p.nc])))
    end
    return elements, charge
end

const HEADER = @sprintf("%-28s %4s  %-8s %6s %6s %7s %5s %8s  %9s %9s", "case / solver", "n",
    "retcode", "accept", "reject", "f", "jac", "time ms", "elements", "charge")

function run_case(label, make, algorithm; duration, callback = nothing, tstops = Float64[],
    inputs_at = p -> ((t, after_event) -> 0.0), options = (;))
    integrate() = begin
        p, u0, _ = make()
        problem = ODEProblem(ODEFunction(rhs!; mass_matrix = mass_matrix(p, length(u0))), u0,
            (0.0, duration), p)
        solution = solve(problem, algorithm; reltol = 1e-6, abstol = 1e-10,
            callback = callback === nothing ? nothing : callback(p), tstops, options...)
        return solution, p
    end
    solution, p = integrate()
    elapsed = minimum(@elapsed(integrate()) for _ in 1:3)
    elements, charge = balance_errors(solution, p, inputs_at(p))
    @printf("%-28s %4d  %-8s %6d %6d %7d %5d %8.1f  %9.1e %9.1e\n", label, length(solution.u[1]),
        string(solution.retcode), solution.stats.naccept, solution.stats.nreject,
        solution.stats.nf, solution.stats.njacs, 1000 * elapsed, elements, charge)
    return solution, p
end

function describe(u, p)
    state = speciate(SpeciationProblem(p.system, p.equations.model, u[1:p.nc]; temperature = T))
    iron = (state.totals[p.ferrous] + state.totals[p.ferric]) / state.water_mass
    return state, iron * IRON_MOLAR_MASS
end

# ============================================================== a. realistic ionic strength
println("== a. Realistic ionic strength (total iron 8 g/L at start) ==\n")
const K_PYRITE_A = parse(Float64, get(ENV, "K_PYRITE_A", "5e-6"))
# Little potassium, so that jarosite does not take the iron out of solution, and a fast
# dissolution: total iron rises from 8 to more than 20 g/L in 14 days. There is no pH
# control in this prototype: the pH starts at 2 and falls as pyrite is oxidised.
make_a() = build(; recipe = Dict("FeSO4" => 0.020, "Fe2(SO4)3" => 0.0616, "K2SO4" => 0.002),
    pyrite_0 = 1.0, k_pyrite = K_PYRITE_A, target_pH = 2.0)

println("Newton at initialisation, same recipe scaled (pH 2 reached with H2SO4):")
@printf("%-8s %-10s %6s %8s %10s\n", "factor", "converged", "iter.", "I", "Fe g/L")
for factor in (0.5, 1.0, 2.0, 3.0, 4.0)
    try
        p, u0, initial = build(; recipe = Dict("FeSO4" => 0.020 * factor,
                "Fe2(SO4)3" => 0.0616 * factor, "K2SO4" => 0.002 * factor),
            pyrite_0 = 1.0, k_pyrite = 6e-7, target_pH = 2.0)
        @printf("%-8.1f %-10s %6d %8.3f %10.2f\n", factor, "yes", initial.iterations,
            ionic_strength(initial), describe(u0, p)[2])
    catch err
        @printf("%-8.1f %-10s %s\n", factor, "NO", first(sprint(showerror, err), 90))
    end
end

println("\n", HEADER)
solution_a, p_a = run_case("a, Rodas5P", make_a, Rodas5P(); duration = 14DAY)
solution_a_bdf, _ = run_case("a, FBDF", make_a, FBDF(); duration = 14DAY)
println("\nTrajectory (Rodas5P):")
@printf("%-6s %8s %8s %8s %10s %12s %12s\n", "day", "pH", "I", "Fe g/L", "SI jar.", "pyrite mol", "jarosite mol")
for day in (0, 2, 5, 9, 14)
    u = solution_a(day * DAY)
    state, iron = describe(u, p_a)
    @printf("%-6d %8.3f %8.3f %8.2f %10.3f %12.4f %12.4f\n", day, pH(state),
        ionic_strength(state), iron, saturation_index(state, "Jarosite(K)"), u[p_a.nc+1], u[p_a.nc+2])
end
@printf("Rodas5P against FBDF, final differential variables: %.1e (relative)\n",
    maximum(abs.(solution_a.u[end][1:p_a.nc+3] .- solution_a_bdf.u[end][1:p_a.nc+3]) ./
            max.(abs.(solution_a.u[end][1:p_a.nc+3]), 1e-12)))

# ========================================================================= b. discontinuities
println("\n== b. Discontinuities: acid added at day 5, pyrite exhausted ==\n")
const ACID_TIME = 5DAY
const ACID_AMOUNT = 0.05                 # mol of H2SO4
const EVENT_LOG = Tuple{String,Float64,Float64,Float64,Float64}[]

make_b() = build(; recipe = Dict("FeSO4" => 0.01, "Fe2(SO4)3" => 0.02, "K2SO4" => 0.02),
    pyrite_0 = 0.001, k_pyrite = 2e-4, target_pH = 1.8)

function callbacks_b(p::Prototype)
    acid = formula_components(p.system, "H2SO4")
    function add_acid!(integrator)
        u = integrator.u
        before = pH(respeciate!(copy(u), p))
        u[1:p.nc] .+= ACID_AMOUNT .* acid
        state = respeciate!(u, p)
        push!(EVENT_LOG, ("acid added", integrator.t / DAY, before, pH(state), algebraic_residual(u, p)))
        u_modified!(integrator, true)
    end
    function exhaust!(integrator)
        u = integrator.u
        before = pH(respeciate!(copy(u), p))
        # The remaining trace of solid goes into solution, so that the balance stays exact.
        u[1:p.nc] .+= u[p.nc+1] .* p.pyrite
        u[p.nc+1] = 0.0
        p.pyrite_active[] = false
        state = respeciate!(u, p)
        push!(EVENT_LOG, ("pyrite exhausted", integrator.t / DAY, before, pH(state), algebraic_residual(u, p)))
        u_modified!(integrator, true)
    end
    threshold = 1e-6 * p.pyrite_0
    return CallbackSet(
        DiscreteCallback((u, t, integrator) -> t == ACID_TIME, add_acid!),
        ContinuousCallback((u, t, integrator) -> u[p.nc+1] - threshold, exhaust!))
end

# Elements brought by the acid, to be subtracted from the totals after the addition.
function inputs_b(p::Prototype)
    acid = element_matrix(p.system.components, p.system.elements)' * formula_components(p.system, "H2SO4")
    return (t, after_event) -> (t > ACID_TIME || (t == ACID_TIME && after_event)) ?
                               ACID_AMOUNT .* acid : zero(acid)
end

println(HEADER)
# With a continuous event, FBDF checks the algebraic equations on the state it
# interpolates at the event time, before the event is applied, and stops: the
# interpolant satisfies them to 2e-9 only. `NoInit` removes this check. The state is
# then made consistent by the event itself, which recomputes the speciation.
for (label, algorithm, options) in (("b, Rodas5P", Rodas5P(), (;)), ("b, FBDF", FBDF(), (;)),
    ("b, FBDF, NoInit", FBDF(), (; initializealg = NoInit())))
    empty!(EVENT_LOG)
    local solution, p
    try
        solution, p = run_case(label, make_b, algorithm; duration = 14DAY,
            callback = callbacks_b, tstops = [ACID_TIME], inputs_at = inputs_b, options)
    catch err
        println(label, ": FAILED, ", first(sprint(showerror, err), 160))
        for event in EVENT_LOG
            println("    events before the failure: ", event)
        end
        continue
    end
    seen = Set{String}()
    for (name, day, before, after, residual) in EVENT_LOG
        name in seen && continue          # the case is run several times for the timing
        push!(seen, name)
        @printf("    %-18s day %6.3f   pH %.3f -> %.3f   algebraic residual after the event %.1e\n",
            name, day, before, after, residual)
    end
    final = solution.u[end]
    @printf("    final: pyrite %.1e mol, jarosite %.4f mol, pH %.3f, residual %.1e\n", final[p.nc+1],
        final[p.nc+2], pH(describe(final, p)[1]), algebraic_residual(final, p))
end

# ================================================================== cost of one Jacobian
println("\n== Cost of one Jacobian evaluation (dense, ForwardDiff) ==\n")
@printf("%-10s %6s %14s %14s %12s\n", "system", "n", "rhs (µs)", "jacobian (µs)", "LU (µs)")
for large in (false, true)
    p, u0, _ = build(; recipe = Dict("FeSO4" => 0.01, "Fe2(SO4)3" => 0.02, "K2SO4" => 0.02),
        pyrite_0 = 0.5, k_pyrite = 1.5e-6, large)
    du = similar(u0)
    f! = (out, u) -> rhs!(out, u, p, 0.0)
    config = ForwardDiff.JacobianConfig(f!, du, u0)
    jacobian = zeros(length(u0), length(u0))
    ForwardDiff.jacobian!(jacobian, f!, du, u0, config)
    time_rhs = minimum(@elapsed(rhs!(du, u0, p, 0.0)) for _ in 1:2000)
    time_jacobian = minimum(@elapsed(ForwardDiff.jacobian!(jacobian, f!, du, u0, config)) for _ in 1:500)
    w = jacobian - 0.1 * mass_matrix(p, length(u0))
    time_lu = minimum(@elapsed(lu(w)) for _ in 1:500)
    @printf("%-10s %6d %14.1f %14.1f %12.1f\n", large ? "13 comp." : "6 comp.", length(u0),
        1e6 * time_rhs, 1e6 * time_jacobian, 1e6 * time_lu)
end
