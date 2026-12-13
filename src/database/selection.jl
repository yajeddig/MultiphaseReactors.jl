# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Selection of the species that can be formed from a list of components, and rewriting
# of their reactions in terms of these components.

const STOICHIOMETRY_ATOL = 1e-12
const MAX_SUBSTITUTION_DEPTH = 32

function accumulate_reaction!(coefficients::Dict{String,Float64}, db::ThermoDatabase,
    name::String, nu::Float64, terminals, depth::Int)
    depth > MAX_SUBSTITUTION_DEPTH &&
        throw(ArgumentError("circular reaction definitions around species \"$name\""))
    species = db.aqueous[name]
    if name in terminals || species.class == PRIMARY
        coefficients[name] = get(coefficients, name, 0.0) + nu
        return zero(LogK)
    end
    polynomial = nu * LogK(species)
    for (child, coefficient) in species.reaction
        polynomial += accumulate_reaction!(coefficients, db, child, nu * coefficient,
            terminals, depth + 1)
    end
    return polynomial
end

"""
    expand_reaction(db, species, terminals) -> (coefficients, logk)

Rewrite the dissociation reaction of `species` by substituting, recursively, every
species that is neither in `terminals` nor a primary species of the database.

Returns the coefficients as a `Dict(name => nu)` and the [`LogK`](@ref) of the rewritten
reaction. The result may still name primary species that are not in
`terminals`: see [`rewrite_reaction`](@ref).
"""
function expand_reaction(db::ThermoDatabase, species::DatabaseSpecies, terminals)
    coefficients = Dict{String,Float64}()
    polynomial = LogK(species)
    for (name, nu) in species.reaction
        polynomial += accumulate_reaction!(coefficients, db, name, nu, terminals, 1)
    end
    filter!(p -> abs(p.second) > STOICHIOMETRY_ATOL, coefficients)
    return coefficients, polynomial
end

"""
    rewrite_reaction(db, species, components) -> (nu, logk) or nothing

Dissociation reaction of `species` written with the species of `components` only.

`nu` is a vector aligned with `components`. Returns `nothing` when the species cannot be
formed from `components`, which includes every primary species of the database.

# Redox decoupling
The substitution stops at the declared components. A redox species declared as a
component (for example a second oxidation state of a metal) is therefore treated as an
independent entity: it is never replaced by its own redox reaction, and species written
with it in the database keep it.
"""
function rewrite_reaction(db::ThermoDatabase, species::DatabaseSpecies,
    components::AbstractVector{<:AbstractString})
    # A basis species of the database has no reaction: it is either a component or absent.
    species.class == PRIMARY && return nothing
    position = Dict{String,Int}(c => i for (i, c) in enumerate(components))
    coefficients, polynomial = expand_reaction(db, species, keys(position))
    nu = zeros(length(components))
    for (name, value) in coefficients
        i = get(position, name, 0)
        i == 0 && return nothing
        nu[i] = value
    end
    return nu, polynomial
end

function select_from(db::ThermoDatabase, table::SpeciesTable, components, exclude)
    skip = Set{String}(exclude)
    selected = String[]
    for species in table
        species.name in skip && continue
        rewrite_reaction(db, species, components) === nothing && continue
        push!(selected, species.name)
    end
    return selected
end

"""
    select_aqueous(db, components; exclude = String[],
                   redox_reference = db.redox_reference, redox_equilibrium = String[])

Names of the aqueous species, other than the components themselves, that can be formed
from `components`, in database order.

Redox is decoupled by default: a species whose reaction, written with `components`,
involves one of the `redox_reference` species (dissolved oxygen, deduced from the
database) is an electron transfer and is left out, unless it is listed in
`redox_equilibrium`. Pass `redox_reference = String[]` to keep all of them.
"""
function select_aqueous(db::ThermoDatabase, components::AbstractVector{<:AbstractString};
    exclude = String[], redox_reference = db.redox_reference,
    redox_equilibrium = String[])
    skip = Set{String}(union(exclude, components))
    reference = [i for (i, c) in enumerate(components) if c in redox_reference]
    selected = String[]
    for species in db.aqueous
        species.name in skip && continue
        rewritten = rewrite_reaction(db, species, components)
        rewritten === nothing && continue
        if species.name ∉ redox_equilibrium && any(!iszero, view(rewritten[1], reference))
            continue
        end
        push!(selected, species.name)
    end
    return selected
end

"""
    select_minerals(db, components; exclude = String[]) -> Vector{String}

Names of the minerals whose dissolution reaction can be written with `components`.
"""
select_minerals(db::ThermoDatabase, components::AbstractVector{<:AbstractString};
    exclude = String[]) = select_from(db, db.minerals, components, exclude)

"""
    select_gases(db, components; exclude = String[]) -> Vector{String}

Names of the gases whose dissolution reaction can be written with `components`.
"""
select_gases(db::ThermoDatabase, components::AbstractVector{<:AbstractString};
    exclude = String[]) = select_from(db, db.gases, components, exclude)

"""
    atomic_masses(db) -> Dict{String,Float64}

Atomic mass (g/mol) of every element of the database, obtained by least squares from the
molar masses and elemental formulas of all species. Used to compute the molar mass of a
solid defined by its formula in a configuration file.
"""
function atomic_masses(db::ThermoDatabase)
    species = [s for table in (db.aqueous, db.minerals, db.gases) for s in table
               if s.molar_mass > 0 && !isempty(s.elements)]
    elements = sort!(unique!([e for s in species for (e, _) in s.elements]))
    column = Dict(e => j for (j, e) in enumerate(elements))
    composition = zeros(length(species), length(elements))
    for (i, s) in enumerate(species), (e, n) in s.elements
        composition[i, column[e]] += n
    end
    masses = composition \ [s.molar_mass for s in species]
    return Dict(e => masses[column[e]] for e in elements)
end
