# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    SpeciesClass

Category of a database species.

| Value     | Thermoddem section      | Meaning                                         |
|-----------|-------------------------|-------------------------------------------------|
| `PRIMARY` | `EspecesPrimaires`      | Basis species of the database                   |
| `REDOX`   | `EspecesSecondaires`    | Aqueous species in another oxidation state      |
| `COMPLEX` | `EspecesAqueusesAutres` | Other aqueous species (complexes, ion pairs)    |
| `MINERAL` | `Mineraux`              | Solid phases                                    |
| `GAS`     | `Gaz`                   | Gases                                           |
"""
@enum SpeciesClass PRIMARY REDOX COMPLEX MINERAL GAS

"""
    DatabaseSpecies

A species as read from the thermodynamic database.

# Reaction convention
Whatever the convention of the source file, `reaction` is stored as the **dissociation**
of the species into other aqueous species:

    species  <=>  sum_j nu_j * species_j          K = prod_j a_j^nu_j / a_species

and `logk` is the constant of this reaction. For a mineral, `K` is the solubility product;
for a gas, the dissolution constant. Primary species have an empty reaction.

# Fields
- `name`, `formula`: database name and chemical formula.
- `class`: [`SpeciesClass`](@ref).
- `charge`: electric charge.
- `molar_mass`: g/mol (`0.0` for the electron).
- `molar_volume`: cm3/mol (`NaN` when the database gives none).
- `ion_size`: ion size parameter of the extended Debye-Hueckel equation, in angstrom
  (`NaN` when the database gives none).
- `elements`: elemental composition, `element => count`.
- `reaction`: dissociation reaction, `species name => coefficient`.
- `logk`: [`LogKPolynomial`](@ref) of the dissociation reaction.
- `logk_points`: tabulated values of the database, same sign convention as `logk`.
  `LogK(species)` gathers both in a [`LogK`](@ref).
- `gibbs_formation`, `enthalpy_formation` (J/mol), `entropy`, `heat_capacity` (J/mol/K):
  standard properties at 25 degC, `NaN` when missing. Reserved for the enthalpy balance.
"""
struct DatabaseSpecies
    name::String
    formula::String
    class::SpeciesClass
    charge::Int
    molar_mass::Float64
    molar_volume::Float64
    ion_size::Float64
    elements::Vector{Pair{String,Float64}}
    reaction::Vector{Pair{String,Float64}}
    logk::LogKPolynomial
    logk_points::Vector{LogKPoint}
    gibbs_formation::Float64
    enthalpy_formation::Float64
    entropy::Float64
    heat_capacity::Float64
end

LogK(s::DatabaseSpecies) = LogK(s.logk, LogKTable(s.logk_points))

"""
    DebyeHuckelTable

Parameters of the extended Debye-Hueckel (B-dot) equation tabulated against temperature
in the database: `temperatures` (kelvin), `a` (kg^1/2 mol^-1/2), `b`
(kg^1/2 mol^-1/2 angstrom^-1) and `bdot` (kg/mol).
"""
struct DebyeHuckelTable
    temperatures::Vector{Float64}
    a::Vector{Float64}
    b::Vector{Float64}
    bdot::Vector{Float64}
end

"""
    debye_huckel(table, T; interpolation = :linear) -> (a, b, bdot)

Debye-Hueckel parameters at temperature `T` (kelvin). `interpolation` is `:linear` (the
method of PHREEQC between the temperatures of the table) or `:spline` (natural cubic
spline). No extrapolation outside the table.
"""
function debye_huckel(table::DebyeHuckelTable, T::Real; interpolation::Symbol = :linear)
    x = table.temperatures
    return (interpolate(x, table.a, T, interpolation),
        interpolate(x, table.b, T, interpolation),
        interpolate(x, table.bdot, T, interpolation))
end

"""
    SpeciesTable

Ordered collection of [`DatabaseSpecies`](@ref) with lookup by name: `table["Fe+2"]`,
`haskey(table, "Fe+2")`, `names(table)`, iteration in database order.
"""
struct SpeciesTable
    species::Vector{DatabaseSpecies}
    index::Dict{String,Int}
end

SpeciesTable(species::Vector{DatabaseSpecies}) =
    SpeciesTable(species, Dict(s.name => i for (i, s) in enumerate(species)))

Base.length(t::SpeciesTable) = length(t.species)
Base.iterate(t::SpeciesTable, state...) = iterate(t.species, state...)
Base.eltype(::Type{SpeciesTable}) = DatabaseSpecies
Base.haskey(t::SpeciesTable, name::AbstractString) = haskey(t.index, name)
Base.names(t::SpeciesTable) = [s.name for s in t.species]

function Base.getindex(t::SpeciesTable, name::AbstractString)
    i = get(t.index, name, 0)
    i == 0 && throw(KeyError(name))
    return t.species[i]
end

"""
    ThermoDatabase

Content of a thermodynamic database file.

Aqueous species, minerals and gases live in three separate tables, because the same name
can designate an aqueous species and a mineral (for example `FeSO4`). Species named in a
reaction always refer to the `aqueous` table.

# Fields
- `path`, `origin`, `version`, `created`: provenance of the file.
- `aqueous`, `minerals`, `gases`: [`SpeciesTable`](@ref)s.
- `debye_huckel`: [`DebyeHuckelTable`](@ref).
- `electron`: name of the electron, the primary species without mass (`""` if none).
- `redox_reference`: redox species defined directly from the electron (dissolved oxygen
  in Thermoddem). The database writes every redox reaction with them.
- `skipped`: entries of the file that were not loaded, with the reason.
"""
struct ThermoDatabase
    path::String
    origin::String
    version::String
    created::String
    aqueous::SpeciesTable
    minerals::SpeciesTable
    gases::SpeciesTable
    debye_huckel::DebyeHuckelTable
    electron::String
    redox_reference::Vector{String}
    skipped::Vector{Pair{String,String}}
end

function Base.show(io::IO, db::ThermoDatabase)
    print(io, "ThermoDatabase(", db.origin, " ", db.version, ": ",
        length(db.aqueous), " aqueous species, ", length(db.minerals), " minerals, ",
        length(db.gases), " gases)")
end
