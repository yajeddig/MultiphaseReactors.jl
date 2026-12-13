# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"Molar gas constant, J/mol/K."
const GAS_CONSTANT = 8.31446261815324
"Faraday constant, C/mol."
const FARADAY_CONSTANT = 96485.33212

"""
    RedoxCouple(db, system, oxidized, reduced)

Redox couple used to compute the potential of a solution, for example
`RedoxCouple(db, system, "Fe+3", "Fe+2")`.

The half reaction is taken from the database: the reaction of the oxidized species is
rewritten with the reduced species, the electron and other aqueous species of the system
(protons and water when the half reaction needs them):

    oxidized + n e-  <=>  sum_j coefficients[j] * species_j

# Fields
- `oxidized`, `reduced`: indices among the aqueous species of the system.
- `coefficients`: one per aqueous species.
- `electrons`: number of electrons `n`.
- `logk`: [`LogK`](@ref) of the half reaction as written above.
"""
struct RedoxCouple
    oxidized::Int
    reduced::Int
    coefficients::Vector{Float64}
    electrons::Float64
    logk::LogK
end

function RedoxCouple(db::ThermoDatabase, system::ChemicalSystem,
    oxidized::AbstractString, reduced::AbstractString)
    names = species_names(aqueous_species(system))
    for name in (oxidized, reduced)
        name in names || throw(ArgumentError(
            "redox couple: \"$name\" is not an aqueous species of the system"))
    end
    isempty(db.electron) && throw(ArgumentError("the database defines no electron"))
    # Stop the substitution at the species of the system, except the oxidized species
    # itself and the redox reference, which must be expanded down to the electron.
    terminals = setdiff(names, [oxidized], db.redox_reference)
    coefficients, constant = expand_reaction(db, db.aqueous[oxidized], terminals)
    electrons = -get(coefficients, db.electron, 0.0)
    electrons > 0 || throw(ArgumentError(
        "\"$oxidized\" is not an oxidized form of \"$reduced\" in the database"))
    haskey(coefficients, reduced) || throw(ArgumentError(
        "the reaction of \"$oxidized\" does not involve \"$reduced\""))
    vector = zeros(length(names))
    for (name, nu) in coefficients
        name == db.electron && continue
        i = findfirst(==(name), names)
        i === nothing && throw(ArgumentError(
            "redox couple $oxidized/$reduced: the half reaction needs \"$name\", " *
            "which is not in the chemical system"))
        vector[i] = nu
    end
    return RedoxCouple(findfirst(==(oxidized), names), findfirst(==(reduced), names),
        vector, electrons, constant)
end

nernst_slope(T::Real) = GAS_CONSTANT * T * log(10) / FARADAY_CONSTANT

"""
    standard_potential(couple, T; source = :polynomial)

Standard potential `E0(T)` of the couple, in volts against the standard hydrogen
electrode, from the database constant: `E0 = (R T ln10 / F) * log10 K / n`.
"""
standard_potential(couple::RedoxCouple, T::Real; source::Symbol = :polynomial) =
    nernst_slope(T) * logk(couple.logk, T; source) / couple.electrons

"""
    pe(state, couple)

Electron activity `pe = -log10 a(e-)` at which the couple would be at equilibrium in the
solution.
"""
function pe(state::AqueousState, couple::RedoxCouple)
    value = logk(couple.logk, state.temperature; source = state.logk_source) +
            state.ln_activities[couple.oxidized] / log(10)
    for (i, nu) in enumerate(couple.coefficients)
        nu == 0 || (value -= nu * state.ln_activities[i] / log(10))
    end
    return value / couple.electrons
end

"""
    Eh(state, couple)

Redox potential of the solution given by the couple, in volts against the standard
hydrogen electrode (Nernst equation on activities):

    Eh = E0(T) + (R T ln10 / (n F)) * log10( a_ox / prod_j a_j^coefficients[j] )
"""
Eh(state::AqueousState, couple::RedoxCouple) = nernst_slope(state.temperature) * pe(state, couple)
