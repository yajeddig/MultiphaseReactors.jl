# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Reader for the Thermoddem XML export (BRGM).
#
# Layout of the file (element names are French in the source):
#
#   Root
#   |-- Source                    provenance (date, origin, version)
#   |-- Parametres_Thermo         Debye-Hueckel A, B, B-dot tabulated against temperature
#   |-- EspecesPrimaires          basis species
#   |-- EspecesSecondaires        redox species
#   |-- EspecesAqueusesAutres     aqueous complexes
#   |-- Mineraux                  minerals
#   `-- Gaz                       gases
#
# Each species (`Espece`) holds its name, charge, molar mass and volume, elemental
# formula, reaction, log K at 8 temperatures and a 5-term polynomial fit of log K(T).
#
# Reaction convention of the file: the species itself is implicit. Aqueous species are
# written as formation reactions (species as product), minerals and gases as dissolution
# reactions (species as reactant). Everything is converted to dissociation reactions here.

const KELVIN_OFFSET = 273.15

const THERMODDEM_SECTIONS = (
    ("EspecesPrimaires", PRIMARY),
    ("EspecesSecondaires", REDOX),
    ("EspecesAqueusesAutres", COMPLEX),
    ("Mineraux", MINERAL),
    ("Gaz", GAS),
)

"""
    default_database_path()

Path of the Thermoddem file distributed with the package.
"""
default_database_path() = joinpath(pkgdir(@__MODULE__), "data", "thermoddem",
    "xml_thermoddem_lvl2_no-org_10jul26.xml")

parse_float(text::AbstractString) = parse(Float64, strip(text))

# Value of an optional attribute, NaN when the attribute is absent or empty.
function attribute_float(node::EzXML.Node, key::AbstractString)
    haskey(node, key) || return NaN
    text = strip(node[key])
    return isempty(text) ? NaN : parse(Float64, text)
end

function parse_pairs(node::EzXML.Node, child::AbstractString)
    pairs = Pair{String,Float64}[]
    for item in eachelement(node)
        nodename(item) == child || continue
        push!(pairs, String(strip(item["Nom"])) => parse_float(item["stoechio"]))
    end
    return pairs
end

function parse_polynomial(node::EzXML.Node)
    coefficients = Dict{String,Float64}()
    for item in eachelement(node)
        coefficients[nodename(item)] = parse_float(nodecontent(item))
    end
    return LogKPolynomial(coefficients["Constante"], coefficients["Coeff_T"],
        coefficients["Coef_1sT"], coefficients["Coef_LogT"], coefficients["Coef_1sT2"])
end

function parse_logk_points(node::EzXML.Node)
    points = LogKPoint[]
    for item in eachelement(node)
        nodename(item) == "LogK" || continue
        push!(points, LogKPoint(parse_float(item["temperature"]) + KELVIN_OFFSET,
            parse_float(item["pression"]), parse_float(item["value"])))
    end
    return points
end

function parse_species(node::EzXML.Node, class::SpeciesClass)
    name = ""
    formula = ""
    charge = 0
    molar_mass = 0.0
    molar_volume = NaN
    ion_size = NaN
    elements = Pair{String,Float64}[]
    reaction = Pair{String,Float64}[]
    polynomial = zero(LogKPolynomial)
    points = LogKPoint[]
    gibbs = enthalpy = entropy = heat_capacity = NaN

    for child in eachelement(node)
        tag = nodename(child)
        if tag == "Nom"
            name = String(strip(nodecontent(child)))
        elseif tag == "FormuleChimique"
            formula = String(strip(nodecontent(child)))
        elseif tag == "Valence"
            text = strip(nodecontent(child))
            charge = isempty(text) ? 0 : parse(Int, text)
        elseif tag == "MasseMolaire"
            text = strip(nodecontent(child))
            molar_mass = isempty(text) ? 0.0 : parse(Float64, text)
        elseif tag == "VolumeMolaire"
            molar_volume = attribute_float(child, "value")
        elseif tag == "RayonIonique"
            ion_size = attribute_float(child, "value")
        elseif tag == "Elemental_Formula"
            elements = parse_pairs(child, "Element")
        elseif tag == "ReactionChimique"
            reaction = parse_pairs(child, "Compose")
        elseif tag == "CalculLogK"
            for item in eachelement(child)
                if nodename(item) == "Polynome"
                    polynomial = parse_polynomial(item)
                elseif nodename(item) == "Points"
                    points = parse_logk_points(item)
                end
            end
        elseif tag == "DeltaG"
            gibbs = attribute_float(child, "value")
        elseif tag == "HF"
            enthalpy = attribute_float(child, "value")
        elseif tag == "S"
            entropy = attribute_float(child, "value")
        elseif tag == "CP"
            heat_capacity = attribute_float(child, "value")
        end
    end

    # A species without molar mass (the electron) carries no chemical element.
    molar_mass == 0.0 && empty!(elements)

    if class == PRIMARY
        # A basis species is defined by itself. Anything else is a pseudo-species.
        is_basis = length(reaction) == 1 && first(reaction) == (name => 1.0)
        empty!(reaction)
        empty!(points)
        polynomial = zero(LogKPolynomial)
        is_basis || push!(reaction, "" => NaN)   # flagged, removed by the caller
    elseif class == REDOX || class == COMPLEX
        # Formation reaction in the file: flip it into a dissociation reaction.
        reaction = [n => -nu for (n, nu) in reaction]
        polynomial = -polynomial
        points = [LogKPoint(p.temperature, p.pressure, -p.value) for p in points]
    end

    return DatabaseSpecies(name, formula, class, charge, molar_mass, molar_volume,
        ion_size, elements, reaction, polynomial, points, gibbs, enthalpy, entropy, heat_capacity)
end

same_definition(a::DatabaseSpecies, b::DatabaseSpecies) =
    a.class == b.class && a.charge == b.charge && a.elements == b.elements &&
    a.reaction == b.reaction && a.logk == b.logk

# Add a species to a list, ignoring exact duplicates and refusing conflicting ones.
function push_unique!(list::Vector{DatabaseSpecies}, seen::Dict{String,Int},
    species::DatabaseSpecies)
    i = get(seen, species.name, 0)
    if i == 0
        push!(list, species)
        seen[species.name] = length(list)
    elseif !same_definition(list[i], species)
        throw(ArgumentError("species \"$(species.name)\" is defined twice with " *
                            "different data in the database"))
    end
    return list
end

function source_field(root::EzXML.Node, tag::AbstractString)
    node = findfirst("Source/" * tag, root)
    return node === nothing ? "" : String(strip(nodecontent(node)))
end

function parse_parameter_table(root::EzXML.Node, group::AbstractString)
    node = findfirst("Parametres_Thermo/" * group, root)
    temperatures = Float64[]
    values = Float64[]
    node === nothing && return temperatures, values
    for item in eachelement(node)
        haskey(item, "value") && haskey(item, "temperature") || continue
        push!(temperatures, parse_float(item["temperature"]) + KELVIN_OFFSET)
        push!(values, parse_float(item["value"]))
    end
    return temperatures, values
end

function parse_debye_huckel(root::EzXML.Node)
    temperatures, a = parse_parameter_table(root, "ADH_s")
    temperatures_b, b = parse_parameter_table(root, "BDH_s")
    temperatures_bdot, bdot = parse_parameter_table(root, "Bdot_s")
    temperatures == temperatures_b == temperatures_bdot || throw(ArgumentError(
        "Debye-Hueckel parameters are tabulated on different temperature grids"))
    return DebyeHuckelTable(temperatures, a, b, bdot)
end

"""
    load_thermoddem(path = default_database_path()) -> ThermoDatabase

Read a Thermoddem XML export.

- Reactions are converted to the dissociation convention of [`DatabaseSpecies`](@ref).
- Entries duplicated in the file are loaded once.
- Entries that cannot be used (pseudo-species, reactions naming an unknown species) are
  left out and listed in the `skipped` field of the result.
"""
function load_thermoddem(path::AbstractString = default_database_path())
    isfile(path) || throw(ArgumentError("database file not found: $path"))
    root = EzXML.root(readxml(path))

    aqueous = DatabaseSpecies[]
    minerals = DatabaseSpecies[]
    gases = DatabaseSpecies[]
    seen = (Dict{String,Int}(), Dict{String,Int}(), Dict{String,Int}())
    skipped = Pair{String,String}[]

    for (section, class) in THERMODDEM_SECTIONS
        node = findfirst(section, root)
        node === nothing && continue
        for item in eachelement(node)
            nodename(item) == "Espece" || continue
            species = parse_species(item, class)
            if class == PRIMARY && !isempty(species.reaction)
                push!(skipped, species.name => "pseudo-species, not a basis species")
            elseif class == MINERAL
                push_unique!(minerals, seen[2], species)
            elseif class == GAS
                push_unique!(gases, seen[3], species)
            else
                push_unique!(aqueous, seen[1], species)
            end
        end
    end

    # Every species named in a reaction must be a known aqueous species.
    known = seen[1]
    for list in (aqueous, minerals, gases)
        filter!(list) do species
            for (name, _) in species.reaction
                if !haskey(known, name)
                    push!(skipped, species.name => "reaction names unknown species \"$name\"")
                    return false
                end
            end
            return true
        end
    end

    # The electron is the primary species without mass. The redox species defined
    # directly from it are the reference of all the redox reactions of the database.
    electrons = [s.name for s in aqueous if s.class == PRIMARY && s.molar_mass == 0.0]
    electron = length(electrons) == 1 ? only(electrons) : ""
    redox_reference = [s.name for s in aqueous
                       if s.class == REDOX && any(p -> first(p) == electron, s.reaction)]

    return ThermoDatabase(String(path), source_field(root, "Origine"),
        source_field(root, "Version_BDD"), source_field(root, "Date_Creation"),
        SpeciesTable(aqueous), SpeciesTable(minerals), SpeciesTable(gases),
        parse_debye_huckel(root), electron, redox_reference, skipped)
end
