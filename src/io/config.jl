# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Reader for YAML configuration files. Only the chemistry is interpreted for now: the
# sections used by later stages of the model are checked for their name and kept as read.

const CHEMISTRY_KEYS = ("database", "solvent", "activity_model", "activity_interpolation",
    "logk_source", "temperature", "components", "exclude_species", "redox_reference",
    "redox_equilibrium", "redox_couple", "solids", "gases", "solution", "logk_overrides",
    "extra_species")
const EXTRA_SPECIES_KEYS = ("name", "reaction", "log_k", "delta_h", "temperature", "ion_size", "source")
const OVERRIDE_KEYS = ("species", "reaction", "log_k", "temperature", "source", "kind", "mode",
    "relative_to", "delta_h")
const SOLUTION_KEYS = ("water_mass", "totals", "recipe", "charge_balance", "pH")
const DEFAULT_SOLVENT = "H2O"
const LOGK_WARNING_THRESHOLD = 0.05
const DEFERRED_KEYS = ("biology", "reactor", "solver", "observations", "reactions", "calibration")
const ACTIVITY_MODELS = (:ideal, :davies, :bdot)
const SOLID_DEFINITION_KEYS = ("name", "formula", "solid_solution", "mineral")

"""
    SolidConfig

A solid declared in a configuration file.

- `name`: name given in the configuration.
- `kind`: `:database` (mineral of the database with the same name), `:custom` (defined by
  its `formula`) or `:solid_solution` (several database minerals as end members).
- `end_members`: database minerals behind this solid (empty for a custom solid).
- `formula`, `molar_mass`: elemental formula and molar mass (g/mol) of a custom solid.
- `mixing`: mixing model of a solid solution.
- `options`: remaining keys (initial amount, surface, rate laws), kept as read.
"""
struct SolidConfig
    name::String
    kind::Symbol
    end_members::Vector{String}
    formula::Vector{Pair{String,Float64}}
    molar_mass::Float64
    mixing::Symbol
    options::Dict{String,Any}
end

"""
    ModelConfig

Content of a configuration file, as returned by [`load_config`](@ref).

- `path`: configuration file.
- `database`: the [`ThermoDatabase`](@ref) that was loaded.
- `system`: the [`ChemicalSystem`](@ref) built from the components and solids.
- `temperature`: kelvin.
- `activity_model`: `:ideal`, `:davies` or `:bdot`.
- `model`: the [`ActivityModel`](@ref) built for the system.
- `logk_source`: `:polynomial` or `:table`.
- `redox_couple`: [`RedoxCouple`](@ref) used for the potential, or `nothing`.
- `solution`: [`SolutionRecipe`](@ref) of the initial solution, or `nothing`.
- `overrides`: one [`LogKOverride`](@ref) per constant replaced in the configuration.
- `solids`: one [`SolidConfig`](@ref) per declared solid.
- `raw`: content of the file as read, after the resolution of `extends`. A model with
  other parameter values is rebuilt from it (see [`with_values`](@ref)).
- `sections`: sections not interpreted yet (`biology`, `reactor`, `solver`,
  `observations`), kept as read.
"""
struct ModelConfig
    path::String
    database::ThermoDatabase
    system::ChemicalSystem
    temperature::Float64
    activity_model::Symbol
    model::ActivityModel
    logk_source::Symbol
    redox_couple::Union{Nothing,RedoxCouple}
    solution::Union{Nothing,SolutionRecipe}
    overrides::Vector{LogKOverride}
    solids::Vector{SolidConfig}
    sections::Dict{String,Any}
    raw::Dict{String,Any}
end

function Base.show(io::IO, ::MIME"text/plain", config::ModelConfig)
    println(io, "ModelConfig from ", config.path)
    println(io, "  Database: ", config.database)
    println(io, "  Temperature: ", config.temperature, " K, activity model: ",
        config.activity_model, ", log K: ", config.logk_source)
    if !isempty(config.solids)
        println(io, "  Solids: ", join(("$(s.name) [$(s.kind)]" for s in config.solids), ", "))
    end
    show(io, MIME"text/plain"(), config.system)
end

# YAML.jl returns dictionaries with keys of any type: convert them recursively.
string_keys(value) = value
string_keys(value::AbstractVector) = Any[string_keys(v) for v in value]
string_keys(value::AbstractDict) =
    Dict{String,Any}(string(k) => string_keys(v) for (k, v) in value)

function string_list(value, key::AbstractString)
    value === nothing && return String[]
    value isa AbstractVector || throw(ArgumentError("\"$key\" must be a list"))
    return String[string(v) for v in value]
end

# A relative path is looked up from the configuration file, then from the package root.
function resolve_path(path::AbstractString, config_dir::AbstractString)
    isabspath(path) && return String(path)
    for base in (config_dir, pkgdir(@__MODULE__))
        candidate = joinpath(base, path)
        ispath(candidate) && return candidate
    end
    throw(ArgumentError("file not found: $path (searched from $config_dir and from " *
                        "the package directory)"))
end

function parse_solid(entry, db::ThermoDatabase, masses)
    entry isa AbstractDict && haskey(entry, "name") || throw(ArgumentError(
        "each solid must be a mapping with a \"name\" key, got: $entry"))
    name = string(entry["name"])
    options = Dict{String,Any}(k => v for (k, v) in entry if k ∉ SOLID_DEFINITION_KEYS)
    haskey(entry, "formula") && haskey(entry, "solid_solution") && throw(ArgumentError(
        "solid \"$name\": \"formula\" and \"solid_solution\" are exclusive"))

    if haskey(entry, "solid_solution")
        definition = entry["solid_solution"]
        definition isa AbstractDict || throw(ArgumentError(
            "solid solution \"$name\": \"solid_solution\" must be a mapping"))
        # `members` names solids declared in the list (the same mineral can then be in
        # two phases); `end_members` names minerals, which become solids.
        if haskey(definition, "members")
            haskey(definition, "end_members") && throw(ArgumentError(
                "solid solution \"$name\": give \"members\" or \"end_members\", not both"))
            members = string_list(definition["members"], "members")
            length(members) >= 2 || throw(ArgumentError(
                "solid solution \"$name\" needs at least two members"))
            options["members"] = members
            return SolidConfig(name, :solid_solution, String[], Pair{String,Float64}[],
                NaN, Symbol(get(definition, "mixing", "ideal")), options)
        end
        haskey(definition, "end_members") ||
            throw(ArgumentError("solid solution \"$name\" needs an \"end_members\" list"))
        end_members = string_list(definition["end_members"], "end_members")
        length(end_members) >= 2 || throw(ArgumentError(
            "solid solution \"$name\" needs at least two end members"))
        mixing = Symbol(get(definition, "mixing", "ideal"))
        return SolidConfig(name, :solid_solution, end_members, Pair{String,Float64}[],
            NaN, mixing, options)
    elseif haskey(entry, "formula")
        definition = entry["formula"]
        definition isa AbstractDict || throw(ArgumentError(
            "solid \"$name\": \"formula\" must map elements to coefficients"))
        formula = sort!([string(e) => Float64(n) for (e, n) in definition])
        for (element, _) in formula
            haskey(masses, element) || throw(ArgumentError(
                "solid \"$name\": unknown element \"$element\""))
        end
        molar_mass = sum(n * masses[e] for (e, n) in formula)
        return SolidConfig(name, :custom, String[], formula, molar_mass, :none, options)
    else
        # `mineral` gives the database mineral behind a solid that carries another name.
        mineral = string(get(entry, "mineral", name))
        haskey(db.minerals, mineral) || throw(ArgumentError(
            "solid \"$name\": \"$mineral\" is not a mineral of the database: give a " *
            "\"formula\", a \"mineral\" or use a database name"))
        return SolidConfig(name, :database, [mineral], Pair{String,Float64}[],
            db.minerals[mineral].molar_mass, :none, options)
    end
end

"""
    logk_discrepancies(system, T; threshold = 0.05) -> Vector{Pair{String,Float64}}

Species of the system (secondary species, minerals, gases) whose `log K` at temperature
`T` differs by more than `threshold` between the database polynomial and the spline
through the tabulated values. Each entry is `name => polynomial - table`.
"""
function logk_discrepancies(system::ChemicalSystem, T::Real; threshold::Real = 0.05)
    found = Pair{String,Float64}[]
    for (species, logks) in ((system.secondary, system.logk_secondary),
        (system.minerals, system.logk_minerals), (system.gases, system.logk_gases))
        for (s, k) in zip(species, logks)
            difference = logk(k, T; source = :polynomial) - logk(k, T; source = :table)
            abs(difference) > threshold && push!(found, s.name => difference)
        end
    end
    return found
end

function parse_solution(entry, system::ChemicalSystem)
    entry isa AbstractDict || throw(ArgumentError("\"solution\" must be a mapping"))
    for key in keys(entry)
        key in SOLUTION_KEYS || throw(ArgumentError("unknown key \"$key\" in \"solution\""))
    end
    mapping(key) = begin
        value = get(entry, key, nothing)
        value === nothing && return Dict{String,Float64}()
        value isa AbstractDict || throw(ArgumentError(
            "solution: \"$key\" must map names to amounts"))
        Dict{String,Float64}(string(k) => Float64(v) for (k, v) in value)
    end
    target = nothing
    reagent = nothing
    if haskey(entry, "pH")
        adjustment = entry["pH"]
        (adjustment isa AbstractDict && haskey(adjustment, "target") &&
         haskey(adjustment, "adjust_with")) || throw(ArgumentError(
            "solution: \"pH\" needs \"target\" and \"adjust_with\" (a neutral reagent)"))
        target = Float64(adjustment["target"])
        reagent = string(adjustment["adjust_with"])
    end
    balance = get(entry, "charge_balance", nothing)
    return solution_recipe(system; water_mass = Float64(get(entry, "water_mass", 1.0)),
        totals = mapping("totals"), recipe = mapping("recipe"),
        charge_balance = balance === nothing ? nothing : string(balance),
        pH = target, adjust_with = reagent)
end

"""
    load_config(path) -> ModelConfig

Read a YAML configuration file and build the chemical system it describes.

Species are designated by their database names (for example `Fe+3`, `SO4-2`).

| Key | Meaning | Default |
|---|---|---|
| `database` | Thermoddem XML file | file of the package |
| `solvent` | Component that is the solvent | `H2O` |
| `components` | Component names (required) | |
| `exclude_species` | Aqueous species to leave out | none |
| `redox_reference` | Species that mark an electron transfer | deduced from the database |
| `redox_equilibrium` | Redox species kept at equilibrium | none |
| `temperature` | Kelvin | 298.15 |
| `activity_model` | `ideal`, `davies` or `bdot` | `bdot` |
| `activity_interpolation` | `linear` or `spline`, for the Debye-Hueckel parameters | `linear` |
| `logk_source` | `polynomial` or `table` | `polynomial` |
| `redox_couple` | `[oxidized, reduced]`, for the potential | none |
| `solids`, `gases` | Solids and gases of the system | none |
| `solution` | Initial solution, see [`solution_recipe`](@ref) | none |
| `logk_overrides` | Constants replaced, see [`override_logk`](@ref) | none |

A solid is either a database mineral (`name` only), a solid defined by its `formula`
(a mapping from elements to coefficients), or a `solid_solution` with a list of
`end_members` taken from the database. Database minerals and end members are added to
the chemical system. The other keys of a solid, and the sections `biology`, `reactor`,
`solver` and `observations`, are kept as read for later use. Unknown keys are refused.

A warning lists the species whose `log K` differs by more than 0.05 between the two
sources at the working temperature (see [`logk_discrepancies`](@ref)).
"""
function load_config(path::AbstractString)
    return build_config(read_configuration(path), path)
end

# Content of a configuration file. A file with a key `extends` is merged on top of the
# file it names (relative to its own directory): mappings are merged key by key, lists of
# named entries (`name`) are merged entry by entry, and an entry `{name: ..., remove: true}`
# removes the entry of that name. A key set to `null` is removed.
function read_configuration(path::AbstractString)
    isfile(path) || throw(ArgumentError("configuration file not found: $path"))
    content = YAML.load_file(path)
    content isa AbstractDict || throw(ArgumentError(
        "the configuration file must contain a mapping at top level"))
    raw = string_keys(content)
    haskey(raw, "extends") || return raw
    base = read_configuration(joinpath(dirname(abspath(path)), string(pop!(raw, "extends"))))
    return merge_configuration(base, raw)
end

# Name of an entry of a list: its `name`, or its `species` for the log K overrides.
entry_name(item) = item isa AbstractDict ?
                   (haskey(item, "name") ? string(item["name"]) :
                    haskey(item, "species") ? string(item["species"]) : nothing) : nothing
named(list) = list isa AbstractVector && !isempty(list) && all(item -> entry_name(item) !== nothing, list)

function merge_configuration(base, overlay)
    if base isa AbstractDict && overlay isa AbstractDict
        result = Dict{String,Any}(string(k) => v for (k, v) in base)
        for (key, value) in overlay
            key = string(key)
            if value === nothing
                delete!(result, key)
            else
                result[key] = haskey(result, key) ? merge_configuration(result[key], value) : value
            end
        end
        return result
    elseif named(base) && named(overlay)
        result = Any[item for item in base]
        for item in overlay
            position = findfirst(existing -> entry_name(existing) == entry_name(item), result)
            if get(item, "remove", false) == true
                position === nothing && throw(ArgumentError(
                    "extends: no entry \"$(entry_name(item))\" to remove"))
                deleteat!(result, position)
            elseif position === nothing
                push!(result, item)
            else
                result[position] = merge_configuration(result[position], item)
            end
        end
        return result
    end
    return overlay
end

"""
    build_config(raw, path; database = nothing) -> ModelConfig

Build a [`ModelConfig`](@ref) from the content of a configuration file already read.
`database` avoids reading the thermodynamic database again when a model is rebuilt many
times (calibration).
"""
function build_config(raw::AbstractDict, path::AbstractString;
    database::Union{Nothing,ThermoDatabase} = nothing)
    raw = Dict{String,Any}(string(k) => v for (k, v) in raw)
    for key in keys(raw)
        key in CHEMISTRY_KEYS || key in DEFERRED_KEYS || throw(ArgumentError(
            "unknown configuration key \"$key\""))
    end
    haskey(raw, "components") || throw(ArgumentError("missing key \"components\""))

    config_dir = dirname(abspath(path))
    db = database !== nothing ? database :
         haskey(raw, "database") ?
         load_thermoddem(resolve_path(string(raw["database"]), config_dir)) :
         load_thermoddem()

    temperature = Float64(get(raw, "temperature", 298.15))
    temperature > 0 || throw(ArgumentError("temperature must be in kelvin and positive"))
    activity_name = Symbol(get(raw, "activity_model", "bdot"))
    activity_name in ACTIVITY_MODELS || throw(ArgumentError(
        "unknown activity model \"$activity_name\", expected one of $(ACTIVITY_MODELS)"))
    logk_source = Symbol(get(raw, "logk_source", "polynomial"))
    logk_source in (:polynomial, :table) || throw(ArgumentError(
        "unknown logk_source \"$logk_source\", expected polynomial or table"))

    solid_entries = get(raw, "solids", nothing)
    solid_entries === nothing && (solid_entries = Any[])
    solid_entries isa AbstractVector || throw(ArgumentError("\"solids\" must be a list"))
    masses = atomic_masses(db)
    solids = SolidConfig[parse_solid(entry, db, masses) for entry in solid_entries]
    allunique(s.name for s in solids) || throw(ArgumentError("duplicate solid names"))
    minerals = unique!(String[m for s in solids for m in s.end_members])

    reference = haskey(raw, "redox_reference") ?
                string_list(raw["redox_reference"], "redox_reference") : db.redox_reference
    system = ChemicalSystem(db, string_list(raw["components"], "components");
        exclude = string_list(get(raw, "exclude_species", nothing), "exclude_species"),
        minerals = minerals,
        gases = string_list(get(raw, "gases", nothing), "gases"),
        solvent = string(get(raw, "solvent", DEFAULT_SOLVENT)),
        redox_reference = reference,
        redox_equilibrium = string_list(get(raw, "redox_equilibrium", nothing),
            "redox_equilibrium"))
    check_balances(system)

    # Aqueous species absent from the database, before the overrides.
    for entry in something(get(raw, "extra_species", nothing), Any[])
        entry isa AbstractDict || throw(ArgumentError("each extra species must be a mapping, got: $entry"))
        for key in ("name", "reaction", "log_k", "source")
            haskey(entry, key) || throw(ArgumentError("extra species: missing key \"$key\" in $entry"))
        end
        for key in keys(entry)
            string(key) in EXTRA_SPECIES_KEYS || throw(ArgumentError(
                "extra species \"$(entry["name"])\": unknown key \"$key\""))
        end
        local reaction, options
        reaction = entry["reaction"]
        options = (; source = string(entry["source"]), delta_h = Float64(get(entry, "delta_h", 0.0)),
            temperature = Float64(get(entry, "temperature", 298.15)),
            ion_size = Float64(get(entry, "ion_size", 4.0)))
        system = reaction isa AbstractString ?
                 add_species(system, string(entry["name"]), String(reaction), Float64(entry["log_k"]);
            options..., logk_source) :
                 add_species(system, string(entry["name"]),
            [string(k) => Float64(v) for (k, v) in reaction], Float64(entry["log_k"]); options...)
    end

    entries = get(raw, "logk_overrides", nothing)
    entries === nothing && (entries = Any[])
    entries isa AbstractVector || throw(ArgumentError("\"logk_overrides\" must be a list"))
    parsed = NamedTuple[]
    for entry in entries
        entry isa AbstractDict || throw(ArgumentError(
            "each log K override must be a mapping, got: $entry"))
        for key in keys(entry)
            key in OVERRIDE_KEYS || throw(ArgumentError(
                "unknown key \"$key\" in a log K override"))
        end
        for key in ("species", "log_k", "source")
            haskey(entry, key) || throw(ArgumentError(
                "a log K override needs \"species\", \"log_k\" and \"source\""))
        end
        mode = Symbol(get(entry, "mode", haskey(entry, "relative_to") ? "relative_to" : "shift"))
        mode in (:shift, :relative_to, :value) || throw(ArgumentError(
            "log K override: unknown mode \"$mode\", expected shift, relative_to or value"))
        (mode == :relative_to) == haskey(entry, "relative_to") || throw(ArgumentError(
            "log K override: mode relative_to goes with the key \"relative_to\""))
        mode == :value || !haskey(entry, "delta_h") || throw(ArgumentError(
            "log K override: \"delta_h\" goes with mode value"))
        # Names local to the loop: `temperature` is also the temperature of the model.
        local name, value, enthalpy, kind, stored, nu, options
        name = string(entry["species"])
        value = Float64(entry["log_k"])
        reference_temperature = Float64(get(entry, "temperature", 298.15))
        enthalpy = haskey(entry, "delta_h") ? Float64(entry["delta_h"]) : nothing
        kind = haskey(entry, "kind") ? Symbol(entry["kind"]) : nothing
        if haskey(entry, "reaction")
            # Constant given for a reaction written explicitly: converted to the
            # dissociation that the system stores, and checked against its composition.
            stored = stored_stoichiometry(system, name, kind)
            nu, value, enthalpy = reaction_constant(system, name, string(entry["reaction"]), value;
                temperature = reference_temperature, delta_h = enthalpy, logk_source)
            maximum(abs, nu .- stored) < 1e-8 || throw(ArgumentError(
                "log K override of \"$name\": the reaction \"$(entry["reaction"])\" does not give the " *
                "composition that the system has for this species"))
        else
            @warn "log K override of \"$name\": a constant without its reaction is read as that of the dissociation into the components of the system; write the reaction explicitly"
        end
        options = (; name, value, source = string(entry["source"]), temperature = reference_temperature, kind)
        mode == :relative_to && (options = (; options..., relative_to = string(entry["relative_to"])))
        mode == :value && (options = (; options..., absolute = true, delta_h = enthalpy))
        push!(parsed, options)
    end
    system, overrides = apply_overrides(system, parsed)

    model = activity_model(activity_name, db, system;
        interpolation = Symbol(get(raw, "activity_interpolation", "linear")))

    couple = nothing
    if haskey(raw, "redox_couple")
        names = string_list(raw["redox_couple"], "redox_couple")
        length(names) == 2 || throw(ArgumentError(
            "\"redox_couple\" must be [oxidized species, reduced species]"))
        couple = RedoxCouple(db, system, names[1], names[2])
    end

    solution = haskey(raw, "solution") ? parse_solution(raw["solution"], system) : nothing

    discrepancies = logk_discrepancies(system, temperature; threshold = LOGK_WARNING_THRESHOLD)
    if !isempty(discrepancies)
        listing = join(("$name ($(round(value; digits = 3)))" for (name, value) in discrepancies), ", ")
        @warn "log K at $(temperature) K: the database polynomial and the tabulated " *
              "values differ by more than $(LOGK_WARNING_THRESHOLD) for: $listing. " *
              "Source in use: $logk_source."
    end

    sections = Dict{String,Any}(k => raw[k] for k in DEFERRED_KEYS if haskey(raw, k))
    return ModelConfig(abspath(path), db, system, temperature, activity_name, model,
        logk_source, couple, solution, overrides, solids, sections, raw)
end

"""
    initial_state(config; engine = NativeEngine()) -> AqueousState

Speciation of the initial solution described in the `solution` section of a
configuration file.
"""
function initial_state(config::ModelConfig; engine::SpeciationEngine = NativeEngine())
    config.solution === nothing && throw(ArgumentError(
        "the configuration has no \"solution\" section"))
    problem = SpeciationProblem(config.system, config.model, config.solution;
        temperature = config.temperature, logk_source = config.logk_source)
    return speciate(engine, problem)
end
