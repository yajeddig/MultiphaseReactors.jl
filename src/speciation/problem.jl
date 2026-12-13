# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    SpeciationEngine

Supertype of the equilibrium solvers. An engine `E <: SpeciationEngine` implements

    speciate(engine::E, problem::SpeciationProblem) -> AqueousState

The package provides [`NativeEngine`](@ref). An external code (PHREEQC, Reaktoro) can be
plugged in by defining a new engine type and this method.
"""
abstract type SpeciationEngine end

"""
    SpeciationProblem(system, model, totals; temperature = 298.15, water_mass = nothing,
                      logk_source = :polynomial, pH = nothing, reagent = nothing)

Equilibrium speciation of an aqueous solution.

- `system`: [`ChemicalSystem`](@ref) with a declared solvent.
- `model`: [`ActivityModel`](@ref).
- `totals`: total amount of each component in the aqueous phase, in mol, in the order of
  `system.components`.
- `water_mass`: mass of solvent in kg. When it is given, the entry of the solvent in
  `totals` is ignored and computed from the result. When it is `nothing`, the mass of
  solvent is an unknown, determined by the total of the solvent.
- `logk_source`: `:polynomial` or `:table` (see [`logk`](@ref)).
- `pH` and `reagent`: optional pH to reach by adding a reagent. `reagent` gives the
  amount of each component brought by one mole of reagent; the amount added is an
  unknown of the problem.
"""
struct SpeciationProblem
    system::ChemicalSystem
    model::ActivityModel
    temperature::Float64
    totals::Vector{Float64}
    water_mass::Float64
    logk_source::Symbol
    target_pH::Float64
    reagent::Vector{Float64}
end

function SpeciationProblem(system::ChemicalSystem, model::ActivityModel,
    totals::AbstractVector{<:Real}; temperature::Real = 298.15,
    water_mass::Union{Nothing,Real} = nothing, logk_source::Symbol = :polynomial,
    pH::Union{Nothing,Real} = nothing,
    reagent::Union{Nothing,AbstractVector{<:Real}} = nothing)

    nc = length(system.components)
    system.solvent == 0 && throw(ArgumentError(
        "the chemical system has no solvent: build it with the `solvent` keyword"))
    length(totals) == nc || throw(DimensionMismatch(
        "expected $nc totals (one per component), got $(length(totals))"))
    logk_source in (:polynomial, :table) || throw(ArgumentError(
        "unknown log K source \"$logk_source\", expected :polynomial or :table"))
    (pH === nothing) == (reagent === nothing) || throw(ArgumentError(
        "`pH` and `reagent` must be given together"))
    reagent === nothing || length(reagent) == nc || throw(DimensionMismatch(
        "expected $nc reagent coefficients, got $(length(reagent))"))
    water_mass === nothing || water_mass > 0 || throw(ArgumentError(
        "the mass of water must be positive"))
    water_mass === nothing && !(totals[system.solvent] > 0) && throw(ArgumentError(
        "the total of the solvent must be positive when `water_mass` is not given"))

    return SpeciationProblem(system, model, Float64(temperature), Float64.(totals),
        water_mass === nothing ? NaN : Float64(water_mass), logk_source,
        pH === nothing ? NaN : Float64(pH),
        reagent === nothing ? zeros(nc) : Float64.(reagent))
end

"""
    AqueousState

Equilibrium state of an aqueous solution, as returned by [`speciate`](@ref).

Vectors indexed by aqueous species follow [`aqueous_species`](@ref): components, then
secondary species.

- `system`, `temperature` (kelvin), `logk_source`.
- `water_mass`: kg of solvent.
- `totals`: mol of each component, consistent with the state (the reagent added to
  reach a pH is included, and the total of the solvent is computed).
- `molalities`: mol/kg of water. The entry of the solvent is `1 / M_w`.
- `ln_activities`: natural logarithm of the activities (molal scale; the entry of the
  solvent is the logarithm of the water activity). `-Inf` for an absent species.
- `reagent_added`: mol of reagent added to reach the target pH (`0.0` without target).
- `iterations`, `residual`: Newton iterations and final scaled residual.
"""
struct AqueousState
    system::ChemicalSystem
    temperature::Float64
    logk_source::Symbol
    water_mass::Float64
    totals::Vector{Float64}
    molalities::Vector{Float64}
    ln_activities::Vector{Float64}
    reagent_added::Float64
    iterations::Int
    residual::Float64
end

function Base.show(io::IO, state::AqueousState)
    print(io, "AqueousState(", length(state.molalities), " species, T = ",
        state.temperature, " K, pH = ", round(pH(state); digits = 3), ", I = ",
        round(ionic_strength(state); sigdigits = 4), " mol/kg)")
end
