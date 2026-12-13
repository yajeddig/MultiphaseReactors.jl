# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    element_matrix(species, elements) -> Matrix{Float64}

Elemental composition of a list of [`Species`](@ref): one row per species, one column
per element of `elements`.
"""
function element_matrix(species::Vector{Species}, elements::Vector{String})
    column = Dict(e => j for (j, e) in enumerate(elements))
    composition = zeros(length(species), length(elements))
    for (i, s) in enumerate(species), (e, n) in s.elements
        composition[i, column[e]] += n
    end
    return composition
end

"""
    charges(species) -> Vector{Float64}

Electric charge of each species of the list.
"""
charges(species::Vector{Species}) = Float64[s.charge for s in species]

"""
    balance_residuals(system) -> (elements = ..., charge = ...)

Largest violation of the conservation of elements and of charge over all the reactions
of the system (secondary species, minerals, gases). Both are zero, to rounding errors,
for a consistent system.
"""
function balance_residuals(system::ChemicalSystem)
    component_elements = element_matrix(system.components, system.elements)
    component_charges = charges(system.components)
    worst_element = 0.0
    worst_charge = 0.0
    for (species, nu) in ((system.secondary, system.nu_secondary),
        (system.minerals, system.nu_minerals), (system.gases, system.nu_gases))
        isempty(species) && continue
        element_residual = nu * component_elements - element_matrix(species, system.elements)
        charge_residual = nu * component_charges - charges(species)
        worst_element = max(worst_element, maximum(abs, element_residual))
        worst_charge = max(worst_charge, maximum(abs, charge_residual))
    end
    return (elements = worst_element, charge = worst_charge)
end

"""
    check_balances(system; atol = 1e-8)

Throw an error if a reaction of the system does not conserve the elements or the charge
within `atol`. Returns the residuals otherwise.
"""
function check_balances(system::ChemicalSystem; atol::Real = 1e-8)
    residuals = balance_residuals(system)
    residuals.elements <= atol || error(
        "element balance violated by a reaction (residual $(residuals.elements))")
    residuals.charge <= atol || error(
        "charge balance violated by a reaction (residual $(residuals.charge))")
    return residuals
end
