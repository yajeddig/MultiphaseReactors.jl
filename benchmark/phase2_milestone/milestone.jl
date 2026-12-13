# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Risk milestone of phase 2: can the mass matrix formulation integrate a Fe-SO4-H2O
# system with a dissolving sulfide and a precipitating solid?
#
# System, at 42 degC:
#   - aqueous phase H2O, H+, SO4-2, Fe+2, Fe+3, K+ with the B-dot model;
#   - pyrite FeS2, electrochemical rate law, mono-size surface, sulfate yield 1;
#   - oxidation of ferrous iron by oxygen, first order (stands for the biology);
#   - K-jarosite, precipitation driven by its saturation.
#
# This is a prototype for measurement: the rate laws are written here, not in the
# package. Parameter values are arbitrary, chosen to exercise the couplings.
#
# Run from the repository root (the first command installs the environment):
#     julia --project=benchmark -e 'using Pkg; Pkg.develop(path = "."); Pkg.instantiate()'
#     julia --project=benchmark benchmark/phase2_milestone/milestone.jl
#     LARGE=1 julia --project=benchmark benchmark/phase2_milestone/milestone.jl

using MultiphaseReactors
using MultiphaseReactors: solution_state, speciation_residual, balance_scale, equation_count
using ADTypes: AutoForwardDiff, AutoSparse, jacobian_sparsity
using ForwardDiff
using LinearAlgebra
using OrdinaryDiffEqBDF: FBDF
using OrdinaryDiffEqRosenbrock: Rodas5P
using Printf
using SciMLBase: ODEFunction, ODEProblem, solve, successful_retcode
using SparseArrays
using SparseConnectivityTracer: TracerSparsityDetector
using SparseMatrixColorings: GreedyColoringAlgorithm

const T = 315.15                      # K
const DURATION = 14 * 24 * 60.0       # min

# ---------------------------------------------------------------------------- chemistry
# Globals are declared `const`: an untyped global read inside the right-hand side would
# make it type-unstable and distort the timings.
const db = load_thermoddem()
# LARGE=1 adds seven spectator cations (the components of example 5 of the
# specification) to measure the effect of the size of the system.
const LARGE = get(ENV, "LARGE", "0") == "1"
const EXTRA = LARGE ? ["Co+2" => "CoSO4", "Ni+2" => "NiSO4", "Zn+2" => "ZnSO4",
    "Mg+2" => "MgSO4", "Ca+2" => "CaSO4", "Na+" => "Na2SO4", "NH4+" => "(NH4)2SO4"] :
              Pair{String,String}[]
const system = ChemicalSystem(db, ["H2O"; "H+"; "SO4-2"; "Fe+2"; "Fe+3"; "K+"; first.(EXTRA)];
    minerals = ["Jarosite(K)"], solvent = "H2O")
const model = activity_model(:bdot, db, system)
const nc = length(system.components)
const names = species_names(aqueous_species(system))
index(name) = findfirst(==(name), names)
const FE2 = index("Fe+2")
const FE3 = index("Fe+3")

const recipe = solution_recipe(system; recipe = merge(Dict("FeSO4" => 0.01,
            "Fe2(SO4)3" => 0.02, "K2SO4" => 0.02), Dict(last(p) => 0.005 for p in EXTRA)),
    pH = 1.8, adjust_with = "H2SO4")
const initial = speciate(SpeciationProblem(system, model, recipe; temperature = T))
const equations = SpeciationEquations(system, model, T, trues(nc))
const ns = length(equations.solutes)

# --------------------------------------------------------------------------- reactions
# Stoichiometry in components, per mole of reaction.
const PYRITE = formula_components(system, "FeS2")     # FeS2 + 14 Fe+3 + 8 H2O -> ...
const OXIDATION = let v = zeros(nc)                   # Fe+2 + H+ + 1/4 O2 -> Fe+3 + 1/2 H2O
    v[index("Fe+2")] = -1.0
    v[index("H+")] = -1.0
    v[index("Fe+3")] = 1.0
    v[index("H2O")] = 0.5
    v
end
const JAROSITE = system.nu_minerals[1, :]             # dissolution of K-jarosite
const LN_K_JAROSITE = log(10) * logk(system.logk_minerals[1], T)

const PYRITE_0 = 0.5                                  # mol
const PYRITE_AREA_0 = PYRITE_0 * 23.94e-6 * 6 / 10e-6 # m2, spheres of 10 micrometres
const K_PYRITE = 1.5e-6                               # mol/m2/min
const ORDER = 0.57
const K_OXIDATION = 2.0e-3                            # 1/min
const K_JAROSITE = 2.0e-5                             # mol/min per kg of water
const JAROSITE_IONS = 6.0

# State layout: [b (nc) | pyrite, jarosite, oxygen consumed | algebraic unknowns]
const N_DIFFERENTIAL = nc + 3

function rates(ln_a, m, water, pyrite)
    area = PYRITE_AREA_0 * (max(pyrite, zero(pyrite)) / PYRITE_0)^(2 / 3)
    dissolution = K_PYRITE * area * exp(ORDER * (ln_a[FE3] - ln_a[FE2]))
    oxidation = K_OXIDATION * m[FE2] * water
    ln_omega = -LN_K_JAROSITE
    for c in 1:nc
        JAROSITE[c] == 0 || (ln_omega += JAROSITE[c] * ln_a[c])
    end
    precipitation = K_JAROSITE * water * max(exp(ln_omega / JAROSITE_IONS) - 1, zero(ln_omega))
    return dissolution, oxidation, precipitation
end

function differential_part!(du, u, dissolution, oxidation, precipitation)
    for c in 1:nc
        du[c] = PYRITE[c] * dissolution + OXIDATION[c] * oxidation - JAROSITE[c] * precipitation
    end
    du[nc+1] = -dissolution
    du[nc+2] = precipitation
    du[nc+3] = oxidation / 4
    return du
end

# ------------------------------------------------------------- variant 1: dense Jacobian
# Algebraic unknowns: ln m of every solute, ln W. The activity coefficients are computed
# from all the molalities inside the residual.
const SCALE = balance_scale(equations, log.(initial.molalities[equations.solutes]),
    initial.water_mass, initial.totals)

function dense_rhs!(du, u, p, t)
    ln_m = view(u, N_DIFFERENTIAL+1:N_DIFFERENTIAL+ns)
    water = exp(u[end])
    m, ln_a = solution_state(equations, ln_m)
    differential_part!(du, u, rates(ln_a, m, water, u[nc+1])...)
    du[N_DIFFERENTIAL+1:end] .= speciation_residual(equations, ln_m, water, view(u, 1:nc), SCALE)
    return du
end

dense_u0 = [initial.totals; PYRITE_0; 0.0; 0.0;
    log.(initial.molalities[equations.solutes]); log(initial.water_mass)]

# ------------------------------------ variant 2: ionic strength as an auxiliary unknown
# Algebraic unknowns: ln m of every solute, ln W, the ionic strength I and the sum of the
# molalities S. The B-dot equations are written with I and S, so each mass action law
# involves only a few unknowns and the Jacobian is sparse.
const CHARGES = equations.charges
const ION_SIZE = model.ion_size
const DH = debye_huckel(db.debye_huckel, T)

function sparse_rhs!(du, u, p, t)
    S = eltype(u)
    offset = N_DIFFERENTIAL
    ln_m = view(u, offset+1:offset+ns)
    water = exp(u[offset+ns+1])
    strength = u[offset+ns+2]
    total = u[offset+ns+3]
    a, b, bdot = DH
    root = sqrt(strength)
    na = length(names)
    m = zeros(S, na)
    ln_a = zeros(S, na)
    for (j, s) in enumerate(equations.solutes)
        m[s] = exp(ln_m[j])
        gamma = CHARGES[s] == 0 ? zero(S) :
                log(10) * (-a * CHARGES[s]^2 * root / (1 + ION_SIZE[s] * b * root) + bdot * strength)
        ln_a[s] = ln_m[j] + gamma
    end
    ln_a[equations.solvent] = log(1 - 0.017 * total)
    differential_part!(du, u, rates(ln_a, m, water, u[nc+1])...)

    row = offset
    for i in equations.secondary
        value = ln_a[nc+i] + equations.ln_k[i]
        for c in 1:nc
            nu = equations.stoichiometry[nc+i, c]
            nu == 0 || (value -= nu * ln_a[c])
        end
        du[row+=1] = value
    end
    for (n, c) in enumerate(equations.balanced)
        sum_c = zero(S)
        for s in equations.solutes
            nu = equations.stoichiometry[s, c]
            nu == 0 || (sum_c += nu * m[s])
        end
        du[row+=1] = (water * sum_c - u[c]) / SCALE[n]
    end
    bound = zero(S)
    for i in equations.secondary
        nu = equations.stoichiometry[nc+i, equations.solvent]
        nu == 0 || (bound += nu * m[nc+i])
    end
    du[row+=1] = (water * (1 / equations.water_molar_mass + bound) - u[equations.solvent]) / SCALE[end]
    du[row+=1] = strength - sum(CHARGES[s]^2 * m[s] for s in equations.solutes) / 2
    du[row+=1] = total - sum(m[s] for s in equations.solutes)
    return du
end

sparse_u0 = [dense_u0; ionic_strength(initial);
    sum(initial.molalities[equations.solutes])]

# ----------------------------------------------------------------------------- balances
# Elements held by the solution, the solids and the oxygen consumed.
const ELEMENTS = system.elements
const COMPONENT_ELEMENTS = element_matrix(system.components, ELEMENTS)
const SOLID_ELEMENTS = let rows = zeros(3, length(ELEMENTS))
    column(e) = findfirst(==(e), ELEMENTS)
    rows[1, column("Fe")] = 1.0
    rows[1, column("S")] = 2.0
    for (e, n) in system.minerals[1].elements
        rows[2, column(e)] = n
    end
    rows[3, column("O")] = -2.0       # oxygen brought from outside, counted as an input
    rows
end

element_totals(u) = COMPONENT_ELEMENTS' * u[1:nc] + SOLID_ELEMENTS' * u[nc+1:nc+3]

function balance_errors(solution)
    reference = element_totals(solution.u[1])
    worst = 0.0
    charge = 0.0
    z = charges(system.components)
    for u in solution.u
        worst = max(worst, maximum(abs.(element_totals(u) .- reference) ./ abs.(reference)))
        charge = max(charge, abs(sum(z .* u[1:nc])) / sum(abs.(z .* u[1:nc])))
    end
    return worst, charge
end

# -------------------------------------------------------------------------- experiments
function mass_matrix(n)
    diagonal = zeros(n)
    diagonal[1:N_DIFFERENTIAL] .= 1.0
    return Diagonal(diagonal)
end

function measure(label, rhs!, u0, algorithm; prototype = nothing)
    n = length(u0)
    arguments = prototype === nothing ? (; mass_matrix = mass_matrix(n)) :
                (; mass_matrix = mass_matrix(n), jac_prototype = prototype)
    problem = ODEProblem(ODEFunction(rhs!; arguments...), u0, (0.0, DURATION))
    run() = solve(problem, algorithm; reltol = 1e-6, abstol = 1e-10)
    solution = run()                       # first call compiles
    elapsed = minimum(@elapsed(run()) for _ in 1:5)
    elements, charge = balance_errors(solution)
    final = solution.u[end]
    @printf("%-34s %4d  %-8s %6d %6d %7d %6d %9.2f  %9.1e %9.1e\n", label, n,
        string(solution.retcode), solution.stats.naccept, solution.stats.nreject,
        solution.stats.nf, solution.stats.njacs, 1000 * elapsed, elements, charge)
    return solution
end

function sparsity_pattern(rhs!, u0)
    jacobian = ForwardDiff.jacobian((du, u) -> rhs!(du, u, nothing, 0.0), similar(u0), u0 .* (1 .+ 0.01 .* sin.(1:length(u0))))
    return sparse(jacobian .!= 0)
end

dense_pattern = sparsity_pattern(dense_rhs!, dense_u0)
# Structural pattern of the auxiliary variant, from operator overloading: it must be
# the pattern that the sparse differentiation itself detects.
sparse_pattern = jacobian_sparsity((du, u) -> sparse_rhs!(du, u, nothing, 0.0),
    similar(sparse_u0), sparse_u0, TracerSparsityDetector())
# The solver works on W = M - gamma * J: the diagonal belongs to the pattern.
sparse_pattern = sparse(sparse_pattern .| sparse(I, size(sparse_pattern)...))
sparse_ad = AutoSparse(AutoForwardDiff(); sparsity_detector = TracerSparsityDetector(),
    coloring_algorithm = GreedyColoringAlgorithm())

println("Initial solution: pH ", round(pH(initial); digits = 3), ", I = ",
    round(ionic_strength(initial); digits = 3), " mol/kg, ", ns, " solutes")
@printf("Jacobian fill: dense variant %d x %d, %.0f %% non-zero; auxiliary variant %d x %d, %.0f %% non-zero\n\n",
    size(dense_pattern)..., 100 * nnz(dense_pattern) / length(dense_pattern),
    size(sparse_pattern)..., 100 * nnz(sparse_pattern) / length(sparse_pattern))

@printf("%-34s %4s  %-8s %6s %6s %7s %6s %9s  %9s %9s\n", "variant / solver", "n", "retcode",
    "accept", "reject", "f", "jac", "time ms", "elements", "charge")
results = Dict{String,Any}()
results["dense Rodas5P"] = measure("dense, Rodas5P", dense_rhs!, dense_u0, Rodas5P())
results["dense FBDF"] = measure("dense, FBDF", dense_rhs!, dense_u0, FBDF())
results["aux Rodas5P"] = measure("auxiliary I, dense LU, Rodas5P", sparse_rhs!, sparse_u0, Rodas5P())
results["aux FBDF"] = measure("auxiliary I, dense LU, FBDF", sparse_rhs!, sparse_u0, FBDF())
# Sparse differentiation and sparse linear algebra on the auxiliary variant. With the
# package versions of this environment the run stops on a mismatch between the given
# pattern and the one used by the solver: the outcome is reported, not hidden.
for (label, algorithm) in (("Rodas5P", Rodas5P(autodiff = sparse_ad)), ("FBDF", FBDF(autodiff = sparse_ad)))
    try
        results["sparse " * label] = measure("auxiliary I, sparse, " * label, sparse_rhs!,
            sparse_u0, algorithm; prototype = float.(sparse_pattern))
    catch err
        println("auxiliary I, sparse, ", label, ": not obtained (",
            last(split(strip(sprint(showerror, err)), '\n')), ")")
    end
end

# ------------------------------------------------------------------------------ outcome
reference = results["dense Rodas5P"]
final = reference.u[end]
state = speciate(SpeciationProblem(system, model, final[1:nc]; temperature = T))
println("\nFinal state (dense, Rodas5P), after 14 days:")
@printf("  pyrite dissolved   %.4f mol of %.1f (%.1f %%)\n", PYRITE_0 - final[nc+1], PYRITE_0,
    100 * (PYRITE_0 - final[nc+1]) / PYRITE_0)
@printf("  jarosite formed    %.4f mol\n", final[nc+2])
@printf("  oxygen consumed    %.4f mol\n", final[nc+3])
@printf("  pH %.3f, I = %.3f mol/kg, SI jarosite %.3f\n", pH(state), ionic_strength(state),
    saturation_index(state, "Jarosite(K)"))
@printf("  algebraic residual of the final state: %.1e (independent speciation of the totals: max |d ln m| = %.1e)\n",
    maximum(abs, dense_rhs!(similar(final), final, nothing, 0.0)[N_DIFFERENTIAL+1:end]),
    maximum(abs.(log.(state.molalities[equations.solutes]) .- final[N_DIFFERENTIAL+1:N_DIFFERENTIAL+ns])))

println("\nAgreement between runs, relative difference on the final differential variables:")
for (label, solution) in sort!(collect(results); by = first)
    difference = maximum(abs.(solution.u[end][1:N_DIFFERENTIAL] .- final[1:N_DIFFERENTIAL]) ./
                         max.(abs.(final[1:N_DIFFERENTIAL]), 1e-12))
    @printf("  %-16s %.1e\n", label, difference)
end
