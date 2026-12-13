# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Quantities derived from an AqueousState.

function aqueous_index(system::ChemicalSystem, name::AbstractString)
    i = findfirst(s -> s.name == name, system.components)
    i === nothing || return i
    i = findfirst(s -> s.name == name, system.secondary)
    i === nothing && throw(ArgumentError("\"$name\" is not an aqueous species of the system"))
    return length(system.components) + i
end

"""
    proton_index(system) -> Int

Index of the proton among the aqueous species: the species made of one hydrogen atom
with a charge of +1. It is found from the data of the species, not from a name.
"""
function proton_index(system::ChemicalSystem)
    i = findfirst(s -> s.charge == 1 && length(s.elements) == 1 &&
                       last(first(s.elements)) == 1 &&
                       isapprox(s.molar_mass, 1.008; atol = 0.01), aqueous_species(system))
    i === nothing && throw(ArgumentError("the chemical system has no proton"))
    return i
end

"""
    molality(state, name)

Molality (mol/kg of water) of an aqueous species.
"""
molality(state::AqueousState, name::AbstractString) =
    state.molalities[aqueous_index(state.system, name)]

"""
    activity(state, name)

Activity of an aqueous species (molal scale), or of water for the solvent.
"""
activity(state::AqueousState, name::AbstractString) =
    exp(state.ln_activities[aqueous_index(state.system, name)])

"""
    activity_coefficient(state, name)

Activity coefficient of an aqueous solute.
"""
function activity_coefficient(state::AqueousState, name::AbstractString)
    i = aqueous_index(state.system, name)
    return exp(state.ln_activities[i]) / state.molalities[i]
end

"""
    water_activity(state)

Activity of the solvent.
"""
water_activity(state::AqueousState) = exp(state.ln_activities[state.system.solvent])

"""
    pH(state)

`pH = -log10(γ_H+ * m_H+)`, on the molal scale.
"""
pH(state::AqueousState) = -state.ln_activities[proton_index(state.system)] / log(10)

# Molalities of the solutes only (the solvent entry is set to zero).
function solute_molalities(state::AqueousState)
    m = copy(state.molalities)
    m[state.system.solvent] = 0.0
    return m
end

"""
    ionic_strength(state)

Ionic strength of the solution, `I = 1/2 * sum(z_i^2 * m_i)`, in mol/kg of water.
"""
ionic_strength(state::AqueousState) =
    ionic_strength(solute_molalities(state), charges(aqueous_species(state.system)))

"""
    charge_imbalance(state)

Relative charge imbalance of the solution, `sum(z_i * m_i) / sum(|z_i| * m_i)`.
It is the electroneutrality check of the model: no equation enforces it.
"""
function charge_imbalance(state::AqueousState)
    m = solute_molalities(state)
    z = charges(aqueous_species(state.system))
    return sum(z .* m) / sum(abs.(z) .* m)
end

# log10 of the ion activity product of each row of `nu`, minus log K.
function log_saturation(state::AqueousState, nu::Matrix{Float64}, logks::Vector{LogK})
    nc = length(state.system.components)
    result = zeros(size(nu, 1))
    for i in axes(nu, 1)
        value = -logk(logks[i], state.temperature; source = state.logk_source)
        for c in 1:nc
            nu[i, c] == 0 && continue
            value += nu[i, c] * state.ln_activities[c] / log(10)
        end
        result[i] = value
    end
    return result
end

"""
    saturation_indices(state) -> Vector{Float64}

Saturation index `SI = log10(IAP / K)` of each mineral of the system, in the order of
`state.system.minerals`. `-Inf` when a component of the mineral is absent.
"""
saturation_indices(state::AqueousState) =
    log_saturation(state, state.system.nu_minerals, state.system.logk_minerals)

"""
    saturation_index(state, mineral)

Saturation index of one mineral, by name.
"""
function saturation_index(state::AqueousState, mineral::AbstractString)
    i = findfirst(s -> s.name == mineral, state.system.minerals)
    i === nothing && throw(ArgumentError("\"$mineral\" is not a mineral of the system"))
    return saturation_indices(state)[i]
end

"""
    log_fugacities(state) -> Vector{Float64}

Decimal logarithm of the fugacity of each gas of the system at equilibrium with the
solution, in the pressure unit of the database constants.
"""
log_fugacities(state::AqueousState) =
    log_saturation(state, state.system.nu_gases, state.system.logk_gases)
