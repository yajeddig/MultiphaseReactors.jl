# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Remove rounding noise left by the linear solve: exact zeros and exact integers are
# restored when the value is within `atol` of them.
function clean_stoichiometry!(nu::AbstractMatrix{Float64}; atol::Float64 = 1e-10)
    for i in eachindex(nu)
        nearest = round(nu[i])
        if abs(nu[i] - nearest) < atol
            nu[i] = nearest + 0.0      # also turns -0.0 into 0.0
        end
    end
    return nu
end

"""
    change_basis(system, components) -> ChemicalSystem

Rewrite a [`ChemicalSystem`](@ref) with another set of components.

`components` are names of aqueous species of the system (current components or secondary
species), as many as the current components, and linearly independent. The former
components that are left out become secondary species. The solvent, if one is declared,
must remain a component. The set of species and the
equilibrium state described by the system are unchanged: only the stoichiometric
matrices and the constants are rewritten.

# Method
With `N = [I; nu_secondary]` the stoichiometry of all aqueous species in the current
basis and `B` the rows of `N` for the new components, the new stoichiometry is
`N * inv(B)` and the constants follow from `logK' = logK - (N * inv(B)) * logK_B`.
"""
function change_basis(system::ChemicalSystem, components::AbstractVector{<:AbstractString})
    nc = length(system.components)
    aqueous = [system.components; system.secondary]
    names = species_names(aqueous)
    position = Dict(n => i for (i, n) in enumerate(names))

    length(components) == nc || throw(ArgumentError(
        "expected $nc components, got $(length(components))"))
    allunique(components) || throw(ArgumentError("duplicate components in $(components)"))
    for name in components
        haskey(position, name) || throw(ArgumentError(
            "\"$name\" is not an aqueous species of the system"))
    end

    stoichiometry = [Matrix{Float64}(I, nc, nc); system.nu_secondary]
    polynomials = [fill(zero(LogK), nc); system.logk_secondary]
    new_rows = [position[name] for name in components]
    basis_matrix = stoichiometry[new_rows, :]
    factorization = lu(basis_matrix; check = false)
    (issuccess(factorization) && cond(basis_matrix) < 1e12) || throw(ArgumentError(
        "the species $(collect(components)) are not independent: they cannot form a basis"))
    basis_polynomials = polynomials[new_rows]

    # Stoichiometry in the new basis and matching constants, for any block of species.
    function transform(nu::Matrix{Float64}, logks::Vector{LogK})
        new_nu = clean_stoichiometry!(nu / factorization)
        new_logks = [logks[i] - sum(new_nu[i, j] * basis_polynomials[j] for j in 1:nc)
                     for i in axes(new_nu, 1)]
        return new_nu, new_logks
    end

    aqueous_nu, aqueous_logk = transform(stoichiometry, polynomials)
    mineral_nu, mineral_logk = transform(system.nu_minerals, system.logk_minerals)
    gas_nu, gas_logk = transform(system.nu_gases, system.logk_gases)

    # Secondary species keep their relative order, former components come first.
    is_component = falses(length(aqueous))
    is_component[new_rows] .= true
    others = findall(!, is_component)

    solvent = 0
    if system.solvent != 0
        solvent = findfirst(==(system.solvent), new_rows)
        solvent === nothing && throw(ArgumentError(
            "the solvent \"$(names[system.solvent])\" must remain a component"))
    end

    return ChemicalSystem(aqueous[new_rows], aqueous[others], system.minerals,
        system.gases, system.elements, aqueous_nu[others, :], mineral_nu, gas_nu,
        aqueous_logk[others], mineral_logk, gas_logk, solvent)
end
