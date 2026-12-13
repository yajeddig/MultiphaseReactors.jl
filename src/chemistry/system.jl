# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    Species

A chemical species of a [`ChemicalSystem`](@ref): `name`, `formula`, `charge`,
`molar_mass` (g/mol), `molar_volume` (cm3/mol, `NaN` if unknown), `ion_size` (angstrom,
`NaN` if unknown) and elemental composition `elements` (`element => count`).
"""
struct Species
    name::String
    formula::String
    charge::Int
    molar_mass::Float64
    molar_volume::Float64
    ion_size::Float64
    elements::Vector{Pair{String,Float64}}
end

Species(s::DatabaseSpecies) = Species(s.name, s.formula, s.charge, s.molar_mass,
    s.molar_volume, s.ion_size, copy(s.elements))

Base.show(io::IO, s::Species) = print(io, s.name)

"""
    ChemicalSystem

Components and derived species of a chemical system, with their stoichiometry.

Every derived species `i` (secondary aqueous species, mineral or gas) is defined by its
dissociation into the components `k`:

    species_i  <=>  sum_k nu[i, k] * component_k        K_i = prod_k a_k^nu[i, k] / a_i

For a secondary species this gives the mass action law of the specification,
`ln a_i = sum_k nu[i, k] * ln a_k - ln K_i`; for a mineral, `K_i` is the solubility
product and the saturation ratio is `prod_k a_k^nu[i, k] / K_i`.

# Fields
- `components`, `secondary`, `minerals`, `gases`: vectors of [`Species`](@ref).
- `elements`: names of the chemical elements present.
- `nu_secondary`, `nu_minerals`, `nu_gases`: stoichiometric matrices, one row per
  species, one column per component.
- `logk_secondary`, `logk_minerals`, `logk_gases`: one [`LogK`](@ref) per species.
- `solvent`: index of the solvent among the components (`0` if none was declared).

# Constructor

    ChemicalSystem(db, components; exclude = String[], minerals = String[],
                   gases = String[], solvent = nothing,
                   redox_reference = db.redox_reference, redox_equilibrium = String[])

Build the system from a [`ThermoDatabase`](@ref) and a list of component names.

- All aqueous species that can be formed from the components are selected, except those
  listed in `exclude` and, by default, the electron transfer reactions (see
  [`select_aqueous`](@ref) for `redox_reference` and `redox_equilibrium`).
- `solvent` is the name of the component that is the solvent. It is required for
  speciation calculations.
- `minerals` and `gases` are lists of database names, or `:all` for every phase that can
  be formed from the components.
- A component can be a primary species of the database, a redox species (it is then
  decoupled from its redox reaction, see [`rewrite_reaction`](@ref)) or an aqueous
  complex. A complex must bring exactly one primary species that is not declared: it
  takes its place in the basis (for example an ammonium ion in place of ammonia).
"""
struct ChemicalSystem
    components::Vector{Species}
    secondary::Vector{Species}
    minerals::Vector{Species}
    gases::Vector{Species}
    elements::Vector{String}
    nu_secondary::Matrix{Float64}
    nu_minerals::Matrix{Float64}
    nu_gases::Matrix{Float64}
    logk_secondary::Vector{LogK}
    logk_minerals::Vector{LogK}
    logk_gases::Vector{LogK}
    solvent::Int
end

"""
    species_names(list) -> Vector{String}

Names of a list of [`Species`](@ref), for example `species_names(system.secondary)`.
"""
species_names(list::Vector{Species}) = [s.name for s in list]

"""
    aqueous_species(system) -> Vector{Species}

All the aqueous species of the system: the components, then the secondary species. This
is the order of every vector indexed by aqueous species (molalities, activities).
"""
aqueous_species(system::ChemicalSystem) = [system.components; system.secondary]

function collect_elements(lists::Vector{Species}...)
    elements = String[]
    for list in lists, s in list, (e, _) in s.elements
        e in elements || push!(elements, e)
    end
    return sort!(elements)
end

# Rows of the stoichiometric matrix and log K of the named species of one table.
function assemble(db::ThermoDatabase, table::SpeciesTable, names, basis::Vector{String})
    species = Species[]
    nu = zeros(length(names), length(basis))
    polynomials = LogK[]
    for (i, name) in enumerate(names)
        haskey(table, name) ||
            throw(ArgumentError("species \"$name\" not found in the database"))
        rewritten = rewrite_reaction(db, table[name], basis)
        rewritten === nothing && throw(ArgumentError(
            "species \"$name\" cannot be formed from the components $(basis)"))
        nu[i, :] = rewritten[1]
        push!(polynomials, rewritten[2])
        push!(species, Species(table[name]))
    end
    return species, nu, polynomials
end

# The primary species that a complex declared as a component replaces in the basis.
function replaced_primary(db::ThermoDatabase, name::String, declared::Vector{String})
    coefficients, _ = expand_reaction(db, db.aqueous[name], setdiff(declared, [name]))
    missing_species = sort!([n for n in keys(coefficients) if n ∉ declared])
    length(missing_species) == 1 && return only(missing_species)
    isempty(missing_species) && throw(ArgumentError(
        "component \"$name\" is not independent of the other components"))
    throw(ArgumentError("component \"$name\" needs several undeclared species " *
                        "$(missing_species): declare all but one of them as components"))
end

function ChemicalSystem(db::ThermoDatabase, components::AbstractVector{<:AbstractString};
    exclude::AbstractVector{<:AbstractString} = String[],
    minerals::Union{Symbol,AbstractVector{<:AbstractString}} = String[],
    gases::Union{Symbol,AbstractVector{<:AbstractString}} = String[],
    solvent::Union{Nothing,AbstractString} = nothing,
    redox_reference::AbstractVector{<:AbstractString} = db.redox_reference,
    redox_equilibrium::AbstractVector{<:AbstractString} = String[])

    declared = String.(components)
    isempty(declared) && throw(ArgumentError("at least one component is required"))
    allunique(declared) || throw(ArgumentError("duplicate components in $(declared)"))
    for name in declared
        haskey(db.aqueous, name) || throw(ArgumentError(
            "component \"$name\" is not an aqueous species of the database"))
        name in exclude && throw(ArgumentError("component \"$name\" is also excluded"))
    end
    solvent === nothing || solvent in declared || throw(ArgumentError(
        "the solvent \"$solvent\" must be one of the components"))
    for name in redox_equilibrium
        haskey(db.aqueous, name) || throw(ArgumentError(
            "redox_equilibrium: \"$name\" is not an aqueous species of the database"))
    end

    minerals isa Symbol && minerals !== :all &&
        throw(ArgumentError("minerals must be a list of names or :all"))
    gases isa Symbol && gases !== :all &&
        throw(ArgumentError("gases must be a list of names or :all"))

    # Basis used to read the database: complexes are swapped in afterwards.
    basis = copy(declared)
    for (k, name) in enumerate(declared)
        db.aqueous[name].class == COMPLEX || continue
        basis[k] = replaced_primary(db, name, declared)
    end
    allunique(basis) || throw(ArgumentError(
        "several components replace the same primary species: $(declared)"))

    aqueous_names = select_aqueous(db, basis; exclude, redox_reference, redox_equilibrium)
    mineral_names = minerals isa Symbol ? select_minerals(db, basis) : String.(minerals)
    gas_names = gases isa Symbol ? select_gases(db, basis) : String.(gases)
    allunique(mineral_names) || throw(ArgumentError("duplicate minerals"))
    allunique(gas_names) || throw(ArgumentError("duplicate gases"))

    component_species = [Species(db.aqueous[name]) for name in basis]
    secondary, nu_secondary, logk_secondary = assemble(db, db.aqueous, aqueous_names, basis)
    mineral_species, nu_minerals, logk_minerals = assemble(db, db.minerals, mineral_names, basis)
    gas_species, nu_gases, logk_gases = assemble(db, db.gases, gas_names, basis)

    system = ChemicalSystem(component_species, secondary, mineral_species, gas_species,
        collect_elements(component_species, secondary, mineral_species, gas_species),
        nu_secondary, nu_minerals, nu_gases, logk_secondary, logk_minerals, logk_gases,
        solvent === nothing ? 0 : findfirst(==(solvent), basis))
    return basis == declared ? system : change_basis(system, declared)
end

function print_species_list(io::IO, title::AbstractString, list::Vector{Species})
    print(io, "\n  ", title, " (", length(list), ")")
    isempty(list) || print(io, ": ", join(species_names(list), ", "))
end

function Base.show(io::IO, ::MIME"text/plain", system::ChemicalSystem)
    print(io, "ChemicalSystem with ", length(system.elements), " elements: ",
        join(system.elements, ", "))
    system.solvent == 0 || print(io, "\n  Solvent: ", system.components[system.solvent].name)
    print_species_list(io, "Components", system.components)
    print_species_list(io, "Secondary species", system.secondary)
    print_species_list(io, "Minerals", system.minerals)
    print_species_list(io, "Gases", system.gases)
end

function Base.show(io::IO, system::ChemicalSystem)
    print(io, "ChemicalSystem(", length(system.components), " components, ",
        length(system.secondary), " secondary species, ", length(system.minerals),
        " minerals, ", length(system.gases), " gases)")
end
