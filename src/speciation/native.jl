# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    NativeEngine(; maxiter = 200, tolerance = 1e-11, max_step = 5.0)

Equilibrium solver of the package.

# Method
The unknowns are the logarithms of the molalities of all the solutes (and the logarithm
of the mass of water when it is not fixed). The equations are the mass action law of
each secondary species and the mass balance of each component:

    ln m_i + ln γ_i = sum_k nu[i, k] * ln a_k - ln K_i
    W * ( m_k + sum_i nu[i, k] * m_i ) = b_k

The activity coefficients are evaluated inside the residual, so the system is solved
fully coupled by a damped Newton method. The Jacobian comes from automatic
differentiation (ForwardDiff), through the activity model. An ideal solution is solved
first to get a starting point.

A target pH is reached by an outer root search on the amount of reagent, each
evaluation being a speciation at fixed totals.

- `maxiter`: maximum number of Newton iterations per stage.
- `tolerance`: convergence threshold on the largest scaled residual.
- `max_step`: largest change of an unknown (in natural log units) in one iteration.
"""
Base.@kwdef struct NativeEngine <: SpeciationEngine
    maxiter::Int = 200
    tolerance::Float64 = 1e-11
    max_step::Float64 = 5.0
end

"""
    speciate(problem; engine = NativeEngine()) -> AqueousState
    speciate(engine, problem) -> AqueousState

Solve a [`SpeciationProblem`](@ref) with a [`SpeciationEngine`](@ref).
"""
speciate(problem::SpeciationProblem; engine::SpeciationEngine = NativeEngine()) =
    speciate(engine, problem)

# One solve: the equations, the given totals and the mass of water when it is fixed.
# Unknowns: [ln m of the present solutes | ln W (when the mass of water is unknown)].
struct SpeciationKernel{M<:ActivityModel}
    equations::SpeciationEquations{M}
    totals::Vector{Float64}
    water_mass::Float64                # NaN when unknown
end

water_unknown(k::SpeciationKernel) =
    isnan(k.water_mass) ? length(k.equations.solutes) + 1 : 0
unknown_count(k::SpeciationKernel) = length(k.equations.solutes) + isnan(k.water_mass)
solute_unknowns(k::SpeciationKernel, x::AbstractVector) =
    view(x, 1:length(k.equations.solutes))

function water_mass(k::SpeciationKernel, x::AbstractVector)
    i = water_unknown(k)
    return i == 0 ? k.water_mass : exp(x[i])
end

# Residual of the solve: the speciation equations, without the balance of the solvent
# when the mass of water is fixed.
function residual(k::SpeciationKernel, x::AbstractVector, scale::Vector{Float64})
    out = speciation_residual(k.equations, solute_unknowns(k, x), water_mass(k, x),
        k.totals, scale)
    return water_unknown(k) == 0 ? out[1:end-1] : out
end

balance_scale(k::SpeciationKernel, x::Vector{Float64}) =
    balance_scale(k.equations, solute_unknowns(k, x), water_mass(k, x), k.totals)

# Damped Newton iterations. Returns the solution, the iteration count and the residual.
function newton(k::SpeciationKernel, x::Vector{Float64}, engine::NativeEngine)
    scale = balance_scale(k, x)
    f = residual(k, x, scale)
    for iteration in 0:engine.maxiter
        norm_max = maximum(abs, f)
        norm_max <= engine.tolerance && return x, iteration, norm_max
        iteration == engine.maxiter && break
        jacobian = ForwardDiff.jacobian(y -> residual(k, y, scale), x)
        step = -(jacobian \ f)
        all(isfinite, step) || break
        fraction = min(1.0, engine.max_step / maximum(abs, step))
        norm_2 = norm(f)
        candidate = x
        for _ in 1:30
            candidate = x + fraction * step
            trial = residual(k, candidate, scale)
            if all(isfinite, trial) && norm(trial) <= (1 - 1e-4 * fraction) * norm_2
                break
            end
            fraction /= 2
        end
        x = candidate
        scale = balance_scale(k, x)
        f = residual(k, x, scale)
        all(isfinite, f) || break
    end
    return x, engine.maxiter, maximum(abs, f)
end

function speciate(engine::NativeEngine, problem::SpeciationProblem)
    isnan(problem.target_pH) && return solve_totals(engine, problem, problem.totals, 0.0)
    return solve_target_pH(engine, problem)
end

# Amount of reagent that brings the solution to the target pH. The pH is a monotonic
# function of the amount added: the root is bracketed, then refined by the Illinois
# variant of the false position method. Each evaluation is a speciation at fixed totals.
function solve_target_pH(engine::NativeEngine, problem::SpeciationProblem)
    state_at(amount) = solve_totals(engine, problem,
        problem.totals .+ amount .* problem.reagent, amount)
    gap(state) = pH(state) - problem.target_pH
    tolerance = 1e-11

    low = 0.0
    state_low = state_at(low)
    gap_low = gap(state_low)
    abs(gap_low) <= tolerance && return state_low

    # Bracket: increase the amount until the pH crosses the target.
    scale = isnan(problem.water_mass) ? 1.0 : problem.water_mass
    high = 1e-8 * scale
    state_high = state_at(high)
    gap_high = gap(state_high)
    while sign(gap_high) == sign(gap_low)
        abs(gap_high) > abs(gap_low) + 1e-9 && throw(ArgumentError(
            "the reagent moves the pH away from the target $(problem.target_pH) " *
            "(pH $(round(pH(state_low); digits = 3)) without reagent)"))
        low, gap_low = high, gap_high
        high *= 4
        high > 1e3 * scale && throw(ArgumentError(
            "the target pH $(problem.target_pH) cannot be reached with this reagent"))
        state_high = state_at(high)
        gap_high = gap(state_high)
    end

    for _ in 1:200
        abs(gap_high) <= tolerance && return state_high
        middle = high - gap_high * (high - low) / (gap_high - gap_low)
        state_middle = state_at(middle)
        gap_middle = gap(state_middle)
        if sign(gap_middle) == sign(gap_high)
            gap_low /= 2                     # Illinois: avoid a stagnant end point
        else
            low, gap_low = high, gap_high
        end
        high, gap_high, state_high = middle, gap_middle, state_middle
    end
    error("pH adjustment did not converge: pH $(pH(state_high)) for a target " *
          "$(problem.target_pH)")
end

# Speciation with given totals of the components.
function solve_totals(engine::NativeEngine, problem::SpeciationProblem,
    totals::Vector{Float64}, added::Float64)
    system = problem.system
    nc = length(system.components)
    solvent = system.solvent
    nu = system.nu_secondary

    # A component without any amount is absent, with all the species that hold it,
    # unless a species can produce it (negative coefficient, like OH- for H+).
    active = trues(nc)
    for c in 1:nc
        c == solvent && continue
        produced = any(<(0), view(nu, :, c))
        active[c] = totals[c] != 0 || produced
        totals[c] < 0 && !produced && throw(ArgumentError(
            "negative total for component \"$(system.components[c].name)\", " *
            "which no species can balance"))
    end
    kernel(model) = SpeciationKernel(SpeciationEquations(system, model,
            problem.temperature, active; logk_source = problem.logk_source),
        totals, problem.water_mass)

    # Starting point: every component free, secondary species from the mass action law.
    ideal = kernel(Ideal())
    equations = ideal.equations
    balanced, secondary, ln_k = equations.balanced, equations.secondary, equations.ln_k
    water_molar_mass = equations.water_molar_mass
    initial_water = isnan(problem.water_mass) ?
                    totals[solvent] * water_molar_mass : problem.water_mass
    x = zeros(unknown_count(ideal))
    guess = fill(log(1e-7), nc)
    for (j, c) in enumerate(balanced)
        totals[c] > 0 && (guess[c] = log(totals[c] / initial_water))
        x[j] = guess[c]
    end
    guess[solvent] = 0.0
    for (j, i) in enumerate(secondary)
        value = -ln_k[i]
        for c in 1:nc
            nu[i, c] == 0 || (value += nu[i, c] * guess[c])
        end
        x[length(balanced)+j] = clamp(value, log(1e-30), log(10.0))
    end
    water_unknown(ideal) == 0 || (x[water_unknown(ideal)] = log(initial_water))

    x, iterations, norm_max = newton(ideal, x, engine)
    if !(problem.model isa Ideal)
        x, more, norm_max = newton(kernel(problem.model), x, engine)
        iterations += more
    end
    norm_max <= engine.tolerance || error(
        "speciation did not converge: residual $norm_max after $iterations iterations")

    final = kernel(problem.model)
    m, ln_a = solution_state(final.equations, solute_unknowns(final, x))
    w = water_mass(final, x)
    result_totals = copy(totals)
    result_totals[solvent] = w * solvent_per_kg(final.equations, m)
    m[solvent] = 1 / water_molar_mass
    return AqueousState(system, problem.temperature, problem.logk_source, w,
        result_totals, m, ln_a, added, iterations, norm_max)
end
