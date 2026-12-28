# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Construction of a reactor model from a configuration file: the kinetic options of the
# solids and the sections `reactor` and `solver`.

const REACTOR_KEYS = ("volume", "solid_load", "feeds", "outflow", "withdrawals")
const FEED_KEYS = ("name", "reagent", "stream", "solids", "trigger", "cohorts")
const STREAM_KEYS = ("solution", "solids")
const COHORT_KEYS = ("count", "window", "solids")
const SOLID_COHORT_KEYS = ("count", "window")
const OUTFLOW_KEYS = ("rate", "times", "rates", "follows")
const DATED_TRIGGER_KEYS = ("type", "times", "amount")
const CONTINUOUS_TRIGGER_KEYS = ("type", "rate", "residence_time", "from", "until")
const SOLVER_KEYS = ("formulation", "method", "rtol", "atol")
const SOLID_OPTION_KEYS = ("initial", "surface", "dissolution", "precipitation", "molar_volume")

option(entry::AbstractDict, key, default) = get(entry, key, default)
function required(entry::AbstractDict, key, context)
    haskey(entry, key) || throw(ArgumentError("$context: missing key \"$key\""))
    return entry[key]
end
function known_keys(entry::AbstractDict, allowed, context)
    for key in keys(entry)
        key in allowed || throw(ArgumentError("$context: unknown key \"$key\""))
    end
end

function parse_surface(entry, context)
    entry === nothing && return NoSurface()
    kind = string(required(entry, "model", context))
    # Optional factor on the geometric area (reactive or BET surface over smooth spheres).
    rough(model) = haskey(entry, "roughness") ? RoughSurface(model, Float64(entry["roughness"])) : model
    kind == "monosize" && return rough(MonoSize(Float64(required(entry, "d0", context))))
    kind == "distribution" && return rough(SizeDistribution(
        Float64.(required(entry, "diameters", context)), Float64.(required(entry, "fractions", context))))
    kind == "constant" && return ConstantSurface(Float64(required(entry, "specific_area", context)))
    throw(ArgumentError("$context: unknown surface model \"$kind\""))
end

# Initial amount in mol: a number, {amount: mol}, {mass: g} or {mass_fraction: f} of the
# solid load of the reactor.
function parse_amount(entry, molar_mass, reactor, context)
    entry === nothing && return 0.0
    entry isa Real && return Float64(entry)
    haskey(entry, "amount") && return Float64(entry["amount"])
    mass = if haskey(entry, "mass")
        Float64(entry["mass"])
    elseif haskey(entry, "mass_fraction")
        (haskey(reactor, "solid_load") && haskey(reactor, "volume")) || throw(ArgumentError(
            "$context: a mass fraction needs `solid_load` (g/L) and `volume` (L) in the reactor section"))
        Float64(entry["mass_fraction"]) * Float64(reactor["solid_load"]) * Float64(reactor["volume"])
    else
        throw(ArgumentError("$context: give `amount` (mol), `mass` (g) or `mass_fraction`"))
    end
    molar_mass > 0 || throw(ArgumentError("$context: the molar mass of the solid is unknown"))
    return mass / molar_mass
end

function aqueous_orders(system::ChemicalSystem, entry)
    entry === nothing && return Pair{Int,Float64}[]
    return [aqueous_index(system, string(name)) => Float64(order) for (name, order) in entry]
end

# Rate law of a dissolution, or of the redissolution of a precipitate.
function parse_rate_law(config::ModelConfig, entry::AbstractDict, mineral, context)
    system = config.system
    kind = string(required(entry, "law", context))
    energy = Float64(option(entry, "Ea", 0.0))
    reference = Float64(option(entry, "T_ref", 298.15))
    if kind == "constant"
        return ConstantRate(Float64(required(entry, "rate", context)))
    elseif kind == "electrochemical"
        couple = config.redox_couple
        oxidized = haskey(entry, "oxidized") ? aqueous_index(system, string(entry["oxidized"])) :
                   couple === nothing ? throw(ArgumentError(
            "$context: give `oxidized` and `reduced`, or a `redox_couple` in the configuration")) :
                   couple.oxidized
        reduced = haskey(entry, "reduced") ? aqueous_index(system, string(entry["reduced"])) :
                  couple.reduced
        return ElectrochemicalRate(Float64(required(entry, "k_ref", context)), oxidized, reduced;
            order = Float64(required(entry, "order", context)), activation_energy = energy,
            reference_temperature = reference, domain = parse_domain(entry, context))
    elseif kind == "nominal_ratio"
        couple = config.redox_couple
        aqueous = species_names(aqueous_species(system))
        group(key, fallback) = haskey(entry, key) ? string_list(entry[key], key) :
                               couple === nothing ? throw(ArgumentError(
            "$context: give `oxidized` and `reduced`, or a `redox_couple` in the configuration")) :
                               [aqueous[fallback]]
        return NominalRatioRate(Float64(required(entry, "k_ref", context)),
            component_indices(system, group("oxidized", couple === nothing ? 0 : couple.oxidized)),
            component_indices(system, group("reduced", couple === nothing ? 0 : couple.reduced));
            order = Float64(required(entry, "order", context)), activation_energy = energy,
            reference_temperature = reference, domain = parse_domain(entry, context))
    elseif kind == "tst"
        mineral === nothing && throw(ArgumentError(
            "$context: the affinity law needs a mineral of the database"))
        nu, ln_k = mineral_constants(system, mineral, config.temperature; logk_source = config.logk_source)
        return TransitionStateRate(Float64(required(entry, "k_ref", context)), nu, ln_k;
            orders = aqueous_orders(system, option(entry, "orders", nothing)),
            theta = Float64(option(entry, "theta", 1.0)), eta = Float64(option(entry, "eta", 1.0)),
            activation_energy = energy, reference_temperature = reference,
            dissolution_only = Bool(option(entry, "dissolution_only", false)))
    end
    kind == "generic" && return parse_generic_law(config, entry, mineral, context; per_water = false)
    haskey(RATE_LAW_REGISTRY, kind) && return RATE_LAW_REGISTRY[kind](config, entry; mineral)::RateLaw
    throw(ArgumentError("$context: unknown rate law \"$kind\""))
end

const GENERIC_LAW_KEYS = ("law", "type", "k_ref", "Ea", "T_ref", "activities", "molalities", "nominal",
    "imposed", "affinity", "sign", "coproducts", "stoichiometry", "open", "name")

# Generic law of the configuration: `k_ref`, `Ea`, `T_ref`, `activities` and `molalities`
# (species to order), `nominal` (list of `{components, order}`), `affinity` (`{mineral,
# theta, eta}`, the mineral being by default that of the solid) and `sign`.
function parse_generic_law(config::ModelConfig, entry::AbstractDict, mineral, context; per_water::Bool)
    system = config.system
    known_keys(entry, GENERIC_LAW_KEYS, context)
    nominal = map(option(entry, "nominal", Any[])) do group
        component_indices(system, string_list(required(group, "components", context), "components")) =>
            Float64(required(group, "order", context))
    end
    affinity = option(entry, "affinity", nothing)
    theta, eta, constants = 1.0, 1.0, nothing
    if affinity !== nothing
        affinity isa AbstractDict || (affinity = Dict{String,Any}())
        known_keys(affinity, ("mineral", "theta", "eta"), context * ", affinity")
        name = option(affinity, "mineral", mineral)
        name === nothing && throw(ArgumentError(
            "$context: the affinity term needs a mineral of the database (key `mineral`)"))
        constants = mineral_constants(system, string(name), config.temperature; logk_source = config.logk_source)
        theta, eta = Float64(option(affinity, "theta", 1.0)), Float64(option(affinity, "eta", 1.0))
    end
    imposed = map(option(entry, "imposed", Any[])) do item
        known_keys(item, ("name", "order", "profile", "domain"), context * ", imposed")
        profile = required(item, "profile", context * ", imposed")
        domain = option(item, "domain", nothing)
        ImposedConcentration(string(required(item, "name", context * ", imposed")),
            Float64.(required(profile, "times", context * ", imposed profile")),
            Float64.(required(profile, "values", context * ", imposed profile"));
            order = Float64(option(item, "order", 1.0)),
            domain = domain === nothing ? (0.0, Inf) : (Float64(domain[1]), Float64(domain[2])))
    end
    return GenericRate(Float64(required(entry, "k_ref", context));
        imposed,
        activities = aqueous_orders(system, option(entry, "activities", nothing)),
        molalities = aqueous_orders(system, option(entry, "molalities", nothing)),
        nominal, affinity = constants, theta, eta, sign = Float64(option(entry, "sign", 1.0)), per_water,
        activation_energy = Float64(option(entry, "Ea", 0.0)),
        reference_temperature = Float64(option(entry, "T_ref", 298.15)))
end

# Keys of the two precipitation laws that the other one does not have: a configuration
# that mixes them is refused.
const DELAY_LAW_KEYS = ("k", "omega_crit", "t_induction", "induction_width", "B_induction", "Ea_induction")
const CRYSTAL_LAW_KEYS = ("A_n", "B_n", "k_g", "Ea_n", "Ea_g", "nucleus_size", "reference_size")
const NUCLEATION_GROWTH_KEYS = ("law", "order", "ions", "T_ref", "dissolution", CRYSTAL_LAW_KEYS...)

function refuse_keys(entry::AbstractDict, refused, context, law, other)
    for key in refused
        haskey(entry, key) && throw(ArgumentError(
            "$context: the key \"$key\" belongs to the law `$other`, not to `$law`"))
    end
end

# Number of crystals of a solid present at the start, from its `initial` entry:
# `crystal_size` (diameter of spheres of the same size, m) or `count`.
function initial_crystals(initial, amount::Real, molar_volume::Real, context)
    initial isa AbstractDict || (initial = Dict{String,Any}())
    haskey(initial, "crystal_size") && haskey(initial, "count") && throw(ArgumentError(
        "$context: give `crystal_size` or `count` in `initial`, not both"))
    if amount == 0
        (haskey(initial, "crystal_size") || haskey(initial, "count")) && throw(ArgumentError(
            "$context: `crystal_size` and `count` describe a solid present at the start"))
        return 0.0
    end
    haskey(initial, "count") && return Float64(initial["count"])
    haskey(initial, "crystal_size") || throw(ArgumentError(
        "$context: a solid present at the start needs `crystal_size` (m) or `count` in `initial`"))
    size = Float64(initial["crystal_size"])
    size > 0 || throw(ArgumentError("$context: `crystal_size` must be positive"))
    return amount * molar_volume / (π / 6 * size^3)
end

# `solid` and `initial` (the entry of the configuration) are those of the solid that
# precipitates; the law of nucleation and growth needs its molar volume and its crystals.
function parse_precipitation_law(config::ModelConfig, entry::AbstractDict, mineral, context;
    solid::Union{Nothing,SolidPhase} = nothing, initial = nothing)
    system = config.system
    nu, ln_k = mineral_constants(system, mineral, config.temperature; logk_source = config.logk_source)
    # Number of ions of the formula: the species other than the solvent in its reaction.
    ions = Float64(option(entry, "ions",
        sum(abs(nu[c]) for c in eachindex(nu) if c != system.solvent)))
    kind = string(required(entry, "law", context))
    kind == "nucleation_growth" || refuse_keys(entry, CRYSTAL_LAW_KEYS, context, kind, "nucleation_growth")
    if kind == "nucleation_growth"
        refuse_keys(entry, DELAY_LAW_KEYS, context, kind, "nucleation")
        haskey(entry, "Ea") && throw(ArgumentError(
            "$context: this law has two activation energies, `Ea_n` (nucleation) and `Ea_g` (growth)"))
        known_keys(entry, NUCLEATION_GROWTH_KEYS, context)
        solid === nothing && throw(ArgumentError("$context: this law needs a solid"))
        isfinite(solid.molar_volume) || throw(ArgumentError(
            "$context: the molar volume of the solid is unknown"))
        return NucleationGrowthRate(nu, ln_k; ions,
            nucleation = Float64(required(entry, "A_n", context)),
            barrier = Float64(required(entry, "B_n", context)),
            growth = Float64(required(entry, "k_g", context)),
            order = Float64(option(entry, "order", 1.0)),
            nucleation_energy = Float64(option(entry, "Ea_n", 0.0)),
            growth_energy = Float64(option(entry, "Ea_g", 0.0)),
            reference_temperature = Float64(option(entry, "T_ref", 298.15)),
            molar_volume = solid.molar_volume,
            nucleus_size = Float64(option(entry, "nucleus_size", 1e-9)),
            reference_size = Float64(option(entry, "reference_size", 1e-6)),
            crystals = initial_crystals(initial, solid.initial, solid.molar_volume, context))
    elseif kind == "fast_equilibrium"
        return fast_equilibrium(nu, ln_k; ions, k = Float64(option(entry, "k", 1.0)))
    elseif kind == "nucleation"
        induction = Float64(option(entry, "t_induction", 0.0))
        return PrecipitationRate(Float64(required(entry, "k", context)), nu, ln_k; ions,
            order = Float64(option(entry, "order", 1.0)),
            omega_critical = Float64(option(entry, "omega_crit", 1.0)), induction_time = induction,
            induction_width = Float64(option(entry, "induction_width", induction / 10)),
            activation_energy = Float64(option(entry, "Ea", 0.0)),
            reference_temperature = Float64(option(entry, "T_ref", 298.15)),
            induction_barrier = Float64(option(entry, "B_induction", 0.0)),
            induction_energy = Float64(option(entry, "Ea_induction", 0.0)))
    end
    throw(ArgumentError("$context: unknown precipitation law \"$kind\""))
end

const SOLID_SOLUTION_KEYS = ("initial", "precipitation", "members")
const SOLID_SOLUTION_LAW_KEYS = ("law", "k", "order", "omega_crit", "t_induction",
    "induction_width", "ions", "Ea", "T_ref", CRYSTAL_LAW_KEYS...)
# Keys of `initial` that describe the crystals of a phase present at the start, beside
# the amounts of its end members.
const CRYSTAL_INITIAL_KEYS = ("crystal_size", "count")

# Solid solution of a configuration file: its end members are added to `solids`.
function parse_solid_solution!(solids, config::ModelConfig, solid::SolidConfig)
    system = config.system
    context = "solid solution \"$(solid.name)\""
    known_keys(solid.options, SOLID_SOLUTION_KEYS, context)
    solid.mixing === :ideal || throw(ArgumentError(
        "$context: unknown mixing model \"$(solid.mixing)\", only `ideal` is available"))
    initial = option(solid.options, "initial", 0)
    amounts = initial isa AbstractDict ?
              Dict(string(k) => Float64(v) for (k, v) in initial if !(string(k) in CRYSTAL_INITIAL_KEYS)) :
              initial == 0 ? Dict{String,Float64}() : throw(ArgumentError(
        "$context: `initial` is 0 or a mapping from end members to mol"))
    members, minerals = solid.end_members, solid.end_members
    if haskey(solid.options, "members")
        # Members are solids of the list, each with its own mineral and initial amount.
        isempty(amounts) || throw(ArgumentError(
            "$context: with `members`, the initial amounts are those of the member solids"))
        members = String[string(m) for m in solid.options["members"]]
        minerals = map(members) do member
            position = findfirst(s -> s.name == member && s.kind == :database, config.solids)
            position === nothing && throw(ArgumentError(
                "$context: member \"$member\" is not a solid declared with a mineral"))
            only(config.solids[position].end_members)
        end
    else
        for name in keys(amounts)
            name in members || throw(ArgumentError(
                "$context: \"$name\" in `initial` is not an end member"))
        end
        for member in members
            any(s -> s.name == member, solids) && throw(ArgumentError(
                "$context: end member \"$member\" is already declared as a solid"))
            push!(solids, mineral_solid(system, member; amount = get(amounts, member, 0.0)))
        end
    end
    entry = required(solid.options, "precipitation", context)
    known_keys(entry, SOLID_SOLUTION_LAW_KEYS, context * ", precipitation")
    kind = string(required(entry, "law", context))
    kind in ("nucleation", "fast_equilibrium", "nucleation_growth") || throw(ArgumentError(
        "$context: unknown precipitation law \"$kind\""))
    # Number of ions of the formula: the species other than the solvent in the reaction
    # of the first end member.
    nu, _ = mineral_constants(system, first(minerals), config.temperature)
    ions = Float64(option(entry, "ions",
        sum(abs(nu[c]) for c in eachindex(nu) if c != system.solvent)))
    if kind == "nucleation_growth"
        lawcontext = context * ", precipitation"
        refuse_keys(entry, DELAY_LAW_KEYS, lawcontext, kind, "nucleation")
        haskey(entry, "Ea") && throw(ArgumentError(
            "$lawcontext: this law has two activation energies, `Ea_n` (nucleation) and `Ea_g` (growth)"))
        # Crystals of a phase present at the start: of the same size, from the volume of
        # its end members.
        indices = [solid_index(solids, member) for member in members]
        volume = sum(solids[s].initial * solids[s].molar_volume for s in indices)
        present = sum(solids[s].initial for s in indices)
        crystals = initial_crystals(initial, present, present > 0 ? volume / present : 1.0, lawcontext)
        return SolidSolution(system, solids, solid.name, members, config.temperature; minerals, ions,
            nucleation = Float64(required(entry, "A_n", lawcontext)),
            barrier = Float64(required(entry, "B_n", lawcontext)),
            growth = Float64(required(entry, "k_g", lawcontext)),
            order = Float64(option(entry, "order", 1.0)),
            nucleation_energy = Float64(option(entry, "Ea_n", 0.0)),
            growth_energy = Float64(option(entry, "Ea_g", 0.0)),
            reference_temperature = Float64(option(entry, "T_ref", 298.15)),
            nucleus_size = Float64(option(entry, "nucleus_size", 1e-9)),
            reference_size = Float64(option(entry, "reference_size", 1e-6)),
            crystals, logk_source = config.logk_source)
    end
    refuse_keys(entry, CRYSTAL_LAW_KEYS, context * ", precipitation", kind, "nucleation_growth")
    induction = Float64(option(entry, "t_induction", 0.0))
    return SolidSolution(system, solids, solid.name, members, config.temperature; minerals,
        k = kind == "nucleation" ? Float64(required(entry, "k", context)) : Float64(option(entry, "k", 1.0)),
        ions, order = Float64(option(entry, "order", 1.0)),
        omega_critical = Float64(option(entry, "omega_crit", 1.0)), induction_time = induction,
        induction_width = Float64(option(entry, "induction_width", induction / 10)),
        activation_energy = Float64(option(entry, "Ea", 0.0)),
        reference_temperature = Float64(option(entry, "T_ref", 298.15)),
        logk_source = config.logk_source)
end

# Validity domain of a law written on a redox ratio: `domain: {ratio: [low, high],
# temperature: [low, high]}`, each optional.
function parse_domain(entry::AbstractDict, context)
    domain = option(entry, "domain", nothing)
    domain === nothing && return ValidityDomain()
    known_keys(domain, ("ratio", "temperature"), context * ", domain")
    range(key) = haskey(domain, key) ? (Float64(domain[key][1]), Float64(domain[key][2])) : (0.0, Inf)
    all(r -> r[1] < r[2], (range("ratio"), range("temperature"))) || throw(ArgumentError(
        "$context: the bounds of the domain must be increasing"))
    return ValidityDomain(; ratio = range("ratio"), temperature = range("temperature"))
end

const REACTION_KEYS = ("name", "stoichiometry", "open", "law", "coproducts")

# Rate law of a reaction between dissolved species.
function parse_aqueous_law(config::ModelConfig, entry::AbstractDict, context)
    system = config.system
    kind = string(required(entry, "type", context))
    if kind == "constant"
        return ConstantRate(Float64(required(entry, "rate", context)))
    elseif kind == "mass_action"
        return MassActionRate(Float64(required(entry, "k", context)),
            aqueous_orders(system, option(entry, "orders", nothing)))
    elseif kind == "nominal_mass_action"
        orders = map(required(entry, "orders", context)) do group
            component_indices(system, string_list(required(group, "components", context), "components")) =>
                Float64(required(group, "order", context))
        end
        return NominalMassActionRate(Float64(required(entry, "k_ref", context)), orders;
            activation_energy = Float64(option(entry, "Ea", 0.0)),
            reference_temperature = Float64(option(entry, "T_ref", 298.15)))
    end
    kind == "generic" && return parse_generic_law(config, entry, nothing, context; per_water = true)
    haskey(RATE_LAW_REGISTRY, kind) && return RATE_LAW_REGISTRY[kind](config, entry; mineral = nothing)::RateLaw
    throw(ArgumentError("$context: unknown rate law \"$kind\""))
end

# Solid of the model named in a reaction or as a coproduct: a declared solid, or a mineral
# of the database that is then added to the solids.
function reaction_solid!(solids::Vector{SolidPhase}, config::ModelConfig, name::AbstractString, context)
    any(s -> s.name == name, solids) && return name
    haskey(config.database.minerals, name) || throw(ArgumentError(
        "$context: \"$name\" is neither a component, a declared solid nor a mineral of the database"))
    push!(solids, mineral_solid(config.system, config.database.minerals[name]))
    return name
end

# Stoichiometry of a reaction of the configuration, as a mapping from components to
# coefficients or as an equation, `"A + 2 B = C + D"`, which can name solids. Returns the
# coefficients of the components and those of the solids.
function parse_stoichiometry!(solids::Vector{SolidPhase}, config::ModelConfig, entry, context)
    terms = entry isa AbstractString ? parse_equation(entry) :
            [string(k) => Float64(v) for (k, v) in entry]
    components = species_names(config.system.components)
    dissolved, solid_terms = Dict{String,Float64}(), Pair{String,Float64}[]
    for (name, coefficient) in terms
        name in components ? (dissolved[name] = coefficient) :
        push!(solid_terms, reaction_solid!(solids, config, name, context) => coefficient)
    end
    return dissolved, solid_terms
end

# Reaction between dissolved species, from the `reactions` section. It can form or consume
# solids without surface (coproducts), named in the equation or under `coproducts`.
function parse_reaction!(solids::Vector{SolidPhase}, config::ModelConfig, entry::AbstractDict)
    name = string(required(entry, "name", "reaction"))
    context = "reaction \"$name\""
    known_keys(entry, REACTION_KEYS, context)
    stoichiometry, products = parse_stoichiometry!(solids, config, required(entry, "stoichiometry", context), context)
    for (product, amount) in option(entry, "coproducts", Dict{String,Any}())
        push!(products, reaction_solid!(solids, config, string(product), context) => Float64(amount))
    end
    law = parse_aqueous_law(config, required(entry, "law", context), context)
    return aqueous_reaction(config.system, name, stoichiometry, law;
        open = Bool(option(entry, "open", false)), solids, coproducts = products)
end

const BIOLOGY_KEYS = ("model", "name", "reaction", "substrate", "inhibitor", "mu_max", "activity", "Ks", "Ki",
    "yield", "maintenance", "decay", "Ea", "T_ref", "oxygen", "biomass", "solid_oxidation")
const SOLID_OXIDATION_KEYS = ("name", "solid", "reaction", "rate", "order")
const OXYGEN_KEYS = ("gas", "partial_pressure", "half_saturation")
const BIOMASS_KEYS = ("name", "initial", "profile")

# Biology of a configuration file: the biomass is added to `solids` when it is a state,
# and the reactions are returned.
function parse_biology!(solids, config::ModelConfig, entry::AbstractDict)
    system = config.system
    context = "biology"
    known_keys(entry, BIOLOGY_KEYS, context)
    kind = string(required(entry, "model", context))
    kind == "monod_pirt" || throw(ArgumentError("$context: unknown model \"$kind\""))
    names = species_names(system.components)
    aqueous = species_names(aqueous_species(system))
    couple = config.redox_couple
    # By default the substrate is the reduced species of the redox couple and the
    # inhibitor its oxidized species.
    group(key, fallback) = haskey(entry, key) ? string_list(entry[key], key) :
                           fallback === nothing ? String[] : [aqueous[fallback]]
    substrate = group("substrate", couple === nothing ? nothing : couple.reduced)
    isempty(substrate) && throw(ArgumentError(
        "$context: give a `substrate`, or a `redox_couple` in the configuration"))
    inhibition = Float64(option(entry, "Ki", Inf))
    inhibitor = isfinite(inhibition) ? group("inhibitor", couple === nothing ? nothing : couple.oxidized) : String[]
    indices(group_names) = map(group_names) do name
        index = findfirst(==(name), names)
        index === nothing && throw(ArgumentError("$context: \"$name\" is not a component of the system"))
        index
    end
    oxygen, half_saturation = Inf, 0.0
    if haskey(entry, "oxygen")
        settings = entry["oxygen"]
        known_keys(settings, OXYGEN_KEYS, "$context, oxygen")
        # Dissolved oxygen at saturation with the gas phase, from the database.
        oxygen = gas_solubility(config.database, string(required(settings, "gas", "$context, oxygen")),
            config.temperature; logk_source = config.logk_source,
            partial_pressure = Float64(required(settings, "partial_pressure", "$context, oxygen")))
        half_saturation = Float64(required(settings, "half_saturation", "$context, oxygen"))
    end
    # Two of the growth rate, the activity per unit of biomass and the yield, bound by
    # `mu_max = activity * yield`.
    count(key -> haskey(entry, key), ("mu_max", "activity", "yield")) == 2 || throw(ArgumentError(
        "$context: give two of `mu_max` (maximum specific growth rate), `activity` (substrate per unit of biomass " *
        "and per time) and `yield` (biomass per unit of substrate); the third is `mu_max = activity * yield`"))
    mu_max = haskey(entry, "mu_max") ? Float64(entry["mu_max"]) :
             Float64(entry["activity"]) * Float64(entry["yield"])
    growth_yield = haskey(entry, "yield") ? Float64(entry["yield"]) : mu_max / Float64(entry["activity"])
    kinetics = MonodPirt(indices(substrate), indices(inhibitor);
        mu_max,
        half_saturation = Float64(required(entry, "Ks", context)),
        yield = growth_yield, inhibition,
        maintenance = Float64(option(entry, "maintenance", 0.0)),
        decay = Float64(option(entry, "decay", 0.0)), oxygen,
        oxygen_half_saturation = half_saturation,
        activation_energy = Float64(option(entry, "Ea", 0.0)),
        reference_temperature = Float64(option(entry, "T_ref", 298.15)))
    settings = required(entry, "biomass", context)
    known_keys(settings, BIOMASS_KEYS, "$context, biomass")
    haskey(settings, "initial") == haskey(settings, "profile") && throw(ArgumentError(
        "$context, biomass: give either `initial` (biomass as a state) or `profile` (imposed)"))
    biomass = if haskey(settings, "profile")
        profile = settings["profile"]
        BiomassProfile(Float64.(required(profile, "times", "$context, profile")),
            Float64.(required(profile, "values", "$context, profile")))
    else
        name = string(option(settings, "name", "Biomass"))
        push!(solids, biomass_solid(system; name, amount = Float64(settings["initial"])))
        name
    end
    stoichiometry = Dict(string(k) => Float64(v) for (k, v) in required(entry, "reaction", context))
    reactions = biological_oxidation(system, solids, stoichiometry, kinetics; biomass,
        name = string(option(entry, "name", "biological oxidation")))
    # Solids that the same biomass oxidises (elemental sulfur): no growth is attached.
    carrier = biomass isa BiomassProfile ? biomass : solid_index(solids, biomass)
    for item in option(entry, "solid_oxidation", Any[])
        name = string(required(item, "name", "$context, solid_oxidation"))
        item_context = "$context, solid oxidation \"$name\""
        known_keys(item, SOLID_OXIDATION_KEYS, item_context)
        solid = string(required(item, "solid", item_context))
        dissolved, solid_terms = parse_stoichiometry!(solids, config, required(item, "reaction", item_context), item_context)
        consumed = [value for (other, value) in solid_terms if other == solid]
        length(consumed) == 1 && only(consumed) < 0 || throw(ArgumentError(
            "$item_context: the reaction must consume \"$solid\""))
        index = solid_index(solids, solid)
        law = BiomassSolidRate(Float64(required(item, "rate", item_context)) / abs(only(consumed)), carrier, index,
            solids[index].initial; order = Float64(option(item, "order", 2 / 3)))
        push!(reactions, aqueous_reaction(system, name, dissolved, law; open = true, solids, coproducts = solid_terms))
    end
    return reactions
end

# What the reading of the feeds needs beyond the chemical system: the reactor section, the
# solids of the model, the names of those of the charge (declared in the `solids` section
# and present at the start), the water (kg) of the initial solution, the continuous pulps
# read so far, by name (`outflow: {follows}`), and the age classes of the solids that the
# feeds read so far bring (`nothing`: one population).
struct FeedReading
    config::ModelConfig
    reactor::AbstractDict
    solids::Vector{SolidPhase}
    charge::Vector{String}
    water::Float64
    streams::Dict{String,Feed}
    cohorts::Dict{String,Union{Nothing,AgeClasses}}
end

mapping(entry, context) = entry isa AbstractDict ? entry :
                          throw(ArgumentError("$context: a mapping is expected, got $(repr(entry))"))

# Solids of a pulp (`per_water`: per kg of its water) or of a dose, as `name => mol`. They
# are named with their amounts (`amounts`), or they are those of the charge, in the same
# proportions: at the pulp density `load` (g/L) for a pulp, for a `mass` (g) for a dose.
function parse_fed_solids(reading::FeedReading, entry, context; per_water::Bool)
    key = per_water ? "load" : "mass"
    entry = mapping(entry, context * ", solids")
    known_keys(entry, (key, "amounts"), context * ", solids")
    haskey(entry, key) == haskey(entry, "amounts") && throw(ArgumentError(
        "$context, solids: give either `$key` (the solids of the charge, in the same proportions) " *
        "or `amounts` (solid to mol)"))
    haskey(entry, "amounts") &&
        return Pair{String,Float64}[string(name) => Float64(amount) for (name, amount) in mapping(entry["amounts"], context)]
    reactor = reading.reactor
    isempty(reading.charge) && throw(ArgumentError(
        "$context, solids: `$key` takes the solids of the charge, and no solid is present at the start"))
    haskey(reactor, "solid_load") && haskey(reactor, "volume") || throw(ArgumentError(
        "$context, solids: `$key` needs the mass of the charge, `solid_load` (g/L) and `volume` (L) " *
        "of the reactor section"))
    # Per gram of the charge. A pulp density is per litre of pulp, taken as one kg of water.
    factor = Float64(entry[key]) / (Float64(reactor["solid_load"]) * Float64(reactor["volume"]))
    return Pair{String,Float64}[name => factor * reading.solids[solid_index(reading.solids, name)].initial
                                for name in reading.charge]
end

# Composition of a pulp per kg of its water: the totals of its solution, brought to its pH
# if one is asked for, and its solids.
function parse_stream(reading::FeedReading, entry, context)
    config = reading.config
    entry = mapping(entry, context * ", stream")
    known_keys(entry, STREAM_KEYS, context * ", stream")
    recipe = parse_solution(mapping(required(entry, "solution", context * ", stream"), context), config.system)
    state = speciate(SpeciationProblem(config.system, config.model, recipe;
        temperature = config.temperature, logk_source = config.logk_source))
    brought = haskey(entry, "solids") ? parse_fed_solids(reading, entry["solids"], context; per_water = true) :
              Pair{String,Float64}[]
    return state.totals ./ state.water_mass, brought
end

# Age classes asked for by `{count, window}`: `nothing` for one population (`count: 1`,
# the default).
function parse_age_classes(entry, context)
    count = option(entry, "count", 1)
    (count isa Real && isinteger(count) && count >= 1) || throw(ArgumentError(
        "$context: `count` is a whole number of classes, one at least"))
    if count == 1
        haskey(entry, "window") && throw(ArgumentError(
            "$context: a `window` goes with two classes at least (`count`)"))
        return nothing
    end
    haskey(entry, "window") || throw(ArgumentError(
        "$context: age classes need a `window`, the time during which a class receives"))
    return AgeClasses(Int(count), Float64(entry["window"]))
end

# Age classes of the solids that a feed brings (`cohorts`). `count` and `window` apply to
# the solids of the feed whose particles a reaction consumes; `solids` gives other values
# to some of them, by name. A solid that two feeds bring has the same classes in both.
function parse_cohorts!(reading::FeedReading, reactions, entry::AbstractDict, brought, context)
    context *= ", cohorts"
    cohorts = mapping(option(entry, "cohorts", Dict{String,Any}()), context)
    known_keys(cohorts, COHORT_KEYS, context)
    common = parse_age_classes(cohorts, context)
    named = mapping(option(cohorts, "solids", Dict{String,Any}()), context * ", solids")
    names = [reading.solids[s].name for (s, _) in brought]
    for name in keys(named)
        string(name) in names || throw(ArgumentError("$context: the feed does not bring \"$name\""))
    end
    for (s, _) in brought
        solid = reading.solids[s]
        ages = if haskey(named, solid.name)
            own = mapping(named[solid.name], context * ", solid \"$(solid.name)\"")
            known_keys(own, SOLID_COHORT_KEYS, context * ", solid \"$(solid.name)\"")
            parse_age_classes(own, context * ", solid \"$(solid.name)\"")
        else
            consumed = is_geometric(solid.surface) &&
                       any(r -> any(p -> first(p) == s && last(p) < 0, r.solids), reactions)
            consumed ? common : nothing
        end
        haskey(reading.cohorts, solid.name) && reading.cohorts[solid.name] !== ages && throw(ArgumentError(
            "$context: another feed brings \"$(solid.name)\" with other age classes"))
        reading.cohorts[solid.name] = ages
    end
    return nothing
end

# Reference amounts of the solids that the feeds bring by name: what the reactor would
# hold of them once filled with the pulp, or the largest dose. Read before the solids are
# built, for those that are absent at the start.
function fed_references(reactor::AbstractDict, water::Float64)
    references = Dict{String,Float64}()
    for entry in option(reactor, "feeds", Any[])
        entry isa AbstractDict || continue
        trigger = option(entry, "trigger", nothing)
        trigger isa AbstractDict || continue
        dated = string(option(trigger, "type", "")) == "dated"
        stream = option(entry, "stream", nothing)
        brought = stream isa AbstractDict ? option(stream, "solids", nothing) : option(entry, "solids", nothing)
        brought isa AbstractDict && option(brought, "amounts", nothing) isa AbstractDict || continue
        scale = dated ? Float64(option(trigger, "amount", 1.0)) : water
        for (name, amount) in brought["amounts"]
            references[string(name)] = max(get(references, string(name), 0.0), scale * Float64(amount))
        end
    end
    return references
end

function parse_feed!(feeds, events, reactions, reading::FeedReading, entry::AbstractDict)
    system = reading.config.system
    name = string(option(entry, "name", "feed"))
    context = "feed \"$name\""
    known_keys(entry, FEED_KEYS, context)
    count(key -> haskey(entry, key), ("reagent", "stream", "solids")) == 1 || throw(ArgumentError(
        "$context: give one of `reagent` (a formula), `stream` (a solution, with or without solids) " *
        "and `solids` (a dose of solid)"))
    trigger = required(entry, "trigger", context)
    kind = string(required(trigger, "type", context))
    reagent = haskey(entry, "reagent")
    reagent && haskey(entry, "cohorts") && throw(ArgumentError(
        "$context: `cohorts` goes with a feed that brings solids"))
    composition, named = if reagent
        formula_components(system, string(entry["reagent"])), Pair{String,Float64}[]
    elseif haskey(entry, "stream")
        parse_stream(reading, entry["stream"], context)
    else
        zeros(length(system.components)), parse_fed_solids(reading, entry["solids"], context; per_water = false)
    end
    brought = feed_solids(reading.solids, named)
    reagent || parse_cohorts!(reading, reactions, entry, brought, context)
    reagent || kind in ("dated", "continuous") || throw(ArgumentError(
        "$context: a pulp or a dose of solid takes a trigger of type `dated` or `continuous`"))
    haskey(entry, "solids") && kind != "dated" && throw(ArgumentError(
        "$context: a dose of solid takes a trigger of type `dated`; a solid fed continuously is that of a pulp (`stream`)"))
    if kind == "controller"
        string(option(trigger, "variable", "pH")) == "pH" || throw(ArgumentError(
            "$context: only the pH can be controlled"))
        low, high = Float64.(required(trigger, "range", context))
        # An acid acts when the pH rises above the range, a base when it falls below.
        acid = composition[proton_index(system)] > 0
        push!(events, acid ? Controller(composition; threshold = high, target = low, rising = true, name) :
                      Controller(composition; threshold = low, target = high, rising = false, name))
    elseif kind == "proportional"
        string(option(trigger, "variable", "pH")) == "pH" || throw(ArgumentError(
            "$context: only the pH can be controlled"))
        haskey(trigger, "setpoint") == haskey(trigger, "range") && throw(ArgumentError(
            "$context: a proportional regulation takes either a `setpoint` or a `range`"))
        # With a range, an acid holds the pH at the upper bound and a base at the lower
        # one: an acid and a base with the same range keep the pH between the two bounds,
        # each acting on one side only.
        setpoint = if haskey(trigger, "range")
            bounds = Float64.(trigger["range"])
            length(bounds) == 2 && bounds[1] < bounds[2] || throw(ArgumentError(
                "$context: `range` is [low, high], with low < high"))
            composition[proton_index(system)] > 0 ? bounds[2] : bounds[1]
        else
            Float64(trigger["setpoint"])
        end
        push!(reactions, proportional_control(system, composition; name, pH = setpoint,
            time_constant = Float64(required(trigger, "time_constant", context))))
    elseif kind == "dated"
        known_keys(trigger, DATED_TRIGGER_KEYS, context * ", trigger")
        # Mol of a reagent, kg of water of a pulp, number of doses of solid (one by default).
        amount = haskey(entry, "solids") ? Float64(option(trigger, "amount", 1.0)) :
                 Float64(required(trigger, "amount", context))
        for time in required(trigger, "times", context)
            push!(events, Addition(Float64(time), composition, amount; name, solids = brought))
        end
    elseif kind == "continuous"
        known_keys(trigger, CONTINUOUS_TRIGGER_KEYS, context * ", trigger")
        haskey(trigger, "rate") == haskey(trigger, "residence_time") && throw(ArgumentError(
            "$context: a continuous feed takes either a `rate` or, for a pulp, a `residence_time`"))
        # Mol of a reagent or kg of water of a pulp per unit of time. With a residence time,
        # the pulp brings the water of the initial solution once per residence time.
        rate = if haskey(trigger, "rate")
            Float64(trigger["rate"])
        else
            reagent && throw(ArgumentError("$context: `residence_time` goes with a pulp (`stream`)"))
            time = Float64(trigger["residence_time"])
            time > 0 || throw(ArgumentError("$context: the residence time must be positive"))
            reading.water / time
        end
        from, until = Float64(option(trigger, "from", -Inf)), Float64(option(trigger, "until", Inf))
        from < until || throw(ArgumentError("$context: `from` must be before `until`"))
        times, rates = isfinite(until) ? ([from, until], [rate, 0.0]) : ([from], [rate])
        feed = Feed(composition, times, rates; solids = brought)
        push!(feeds, feed)
        haskey(entry, "stream") && (reading.streams[name] = feed)
    elseif kind == "curve"
        push!(feeds, cumulative_feed(composition, Float64.(required(trigger, "times", context)),
            Float64.(required(trigger, "amounts", context))))
    else
        throw(ArgumentError("$context: unknown trigger type \"$kind\""))
    end
end

# Withdrawal of the suspension: a constant `rate`, piecewise constant `rates` from given
# `times`, or the rate that holds the water of the reactor under a continuous pulp
# (`follows`: the fraction of the water of the initial solution that it brings per unit of
# time, over the same interval).
function parse_outflow(reading::FeedReading, entry)
    entry = mapping(entry, "outflow")
    known_keys(entry, OUTFLOW_KEYS, "outflow")
    forms = (haskey(entry, "rate"), haskey(entry, "times") || haskey(entry, "rates"), haskey(entry, "follows"))
    count(forms) == 1 || throw(ArgumentError(
        "outflow: give one of `rate`, `times` with `rates`, and `follows` (the name of a continuous pulp)"))
    if haskey(entry, "follows")
        name = string(entry["follows"])
        haskey(reading.streams, name) || throw(ArgumentError(
            "outflow: `follows` names a continuous feed of a pulp (`stream`), and \"$name\" is not one"))
        feed = reading.streams[name]
        return Outflow(feed.times, feed.rates ./ reading.water)
    elseif haskey(entry, "rate")
        return Outflow(Float64(entry["rate"]))
    end
    times = Float64.(required(entry, "times", "outflow"))
    rates = Float64.(required(entry, "rates", "outflow"))
    length(times) == length(rates) && issorted(times) || throw(ArgumentError(
        "outflow: one rate per time, with increasing times"))
    return Outflow(times, rates)
end

# One dissolution reaction of a solid: its law, its stoichiometry and its coproducts.
# Stoichiometry: the equation of the file if there is one; otherwise the reaction of the
# database for a mineral without coproduct; otherwise the balance of the elements and of
# the charge, which must have a single solution.
function parse_dissolution!(solids::Vector{SolidPhase}, config::ModelConfig, solid::SolidConfig, mineral,
    entry::AbstractDict, name::AbstractString, context::AbstractString)
    system = config.system
    coproducts = Pair{String,Float64}[]
    for (product, amount) in option(entry, "coproducts", Dict{String,Any}())
        push!(coproducts, reaction_solid!(solids, config, string(product), context) => Float64(amount))
    end
    law = parse_rate_law(config, entry, mineral, context)
    open = Bool(option(entry, "open", false))
    if haskey(entry, "stoichiometry")
        dissolved, others = parse_stoichiometry!(solids, config, entry["stoichiometry"], context)
        return dissolution(system, solids, solid.name, law; coproducts, name, open,
            stoichiometry = dissolved, solid_terms = others)
    end
    open && throw(ArgumentError("$context: `open` goes with an explicit `stoichiometry`"))
    database_reaction = mineral === nothing || !isempty(coproducts) ? nothing :
                        system.nu_minerals[findfirst(m -> m.name == mineral, system.minerals), :]
    return dissolution(system, solids, solid.name, law; coproducts, name, database_reaction)
end

"""
    ReactorModel(config::ModelConfig)

Reactor described by a configuration file: the initial `solution`, the kinetic options
of the `solids` and the `reactor` section.

Options of a solid:

| Key | Content |
|---|---|
| `initial` | mol, or `{amount: mol}`, `{mass: g}`, `{mass_fraction: f}` of `solid_load * volume` |
| `surface` | `{model: monosize, d0}`, `{model: distribution, diameters, fractions}` or `{model: constant, specific_area}` |
| `molar_volume` | m3/mol, for a solid defined by its formula |
| `dissolution` | `{law: electrochemical, k_ref, order, Ea, T_ref, oxidized, reduced}`, `{law: tst, k_ref, orders, theta, eta}` or `{law: constant, rate}`, with optional `coproducts: {solid: mol}` |
| `precipitation` | `{law: fast_equilibrium, k}` or `{law: nucleation, k, order, omega_crit, t_induction, induction_width, ions}`, or `{law: nucleation_growth, A_n, B_n, k_g, order, Ea_n, Ea_g, T_ref, nucleus_size, ions}` ([`NucleationGrowthRate`](@ref); a solid present at the start then gives `crystal_size` or `count` in `initial`), with an optional `dissolution` law used below saturation |

A coproduct is another solid of the list, or a mineral of the database, which is then
added as an inert solid. The `reactor` section takes `feeds`, `outflow` and
`withdrawals: [{time, fraction}]`.

A feed has a `name`, a `trigger` and what it brings, one of:

| Key | Content | Unit of the feed |
|---|---|---|
| `reagent` | A formula | mol |
| `stream` | A pulp: `solution` (the keys of the `solution` section; the composition is taken per kg of water) and, optionally, `solids`: `{load}`, the solids of the charge in the same proportions at this pulp density (g/L, with `solid_load`), or `{amounts: {solid: mol}}` per kg of water | kg of water |
| `solids` | A dose of solid: `{mass}`, the solids of the charge in the same proportions (g, with `solid_load` and `volume`), or `{amounts: {solid: mol}}` | dose |

| Trigger | Keys |
|---|---|
| `controller` | `variable: pH`, `range` (a reagent) |
| `proportional` | `variable: pH`, `setpoint` or `range`, `time_constant` (a reagent) |
| `dated` | `times`, `amount` in units of the feed (one by default for a dose of solid) |
| `continuous` | `rate` in units of the feed per unit of time or, for a pulp, `residence_time`: the pulp brings the water of the initial solution once per residence time. Optional `from` and `until` |
| `curve` | `times`, `amounts`: a measured cumulative amount (a reagent) |

The particles that a feed brings are intact. By default they join those of the same
solid: one population per solid (`cohorts: {count: 1}`). `cohorts: {count, window}` gives
age classes ([`AgeClasses`](@ref)) to the solids of the feed whose particles a reaction
consumes: `count` classes, each of which receives during one `window` of time. `cohorts:
{solids: {name: {count, window}}}` gives other values to some solids of the feed, `{count:
1}` for one population. One litre of pulp is taken as one kg of water. `outflow` is `{rate}` (fraction of the
content per unit of time), `{times, rates}` (piecewise constant, for a change of
operating mode) or `{follows: name}`: the rate that holds the water of the reactor under
the continuous pulp `name`, over the same interval.

The `biology` section describes a biomass that oxidises a dissolved substrate
([`MonodPirt`](@ref), [`biological_oxidation`](@ref)):

| Key | Content |
|---|---|
| `model` | `monod_pirt` |
| `reaction` | Stoichiometry per mole of substrate consumed, component to mol added to the solution. The elements it does not conserve (oxygen) come from outside the reactor and are counted as inputs |
| `substrate`, `inhibitor` | Lists of components; by default the reduced and the oxidized species of `redox_couple` |
| `mu_max`, `Ks`, `yield` | Required. Optional: `Ki`, `maintenance`, `decay`, `Ea`, `T_ref`. `activity` (substrate per unit of biomass and per time) can replace `mu_max` or `yield`: the three are bound by `mu_max = activity * yield`, and two of them are given |
| `solid_oxidation` | List of `{name, solid, reaction, rate, order}`: a solid that the same biomass oxidises (elemental sulfur), at `rate * X * (n / n0)^order` mol of solid per time (`order` 2/3 by default); `reaction` names the solid with a negative coefficient; open to oxygen; no growth attached |
| `oxygen` | `{gas, partial_pressure, half_saturation}`: dissolved oxygen at saturation with the gas at the given partial pressure (bar), from the constant of the database. Without this key the oxygen does not limit the growth |
| `biomass` | `{initial: amount}` for a biomass that is a state of the model (optional `name`), or `{profile: {times, values}}` for an imposed biomass |

A solid can carry another name than its mineral: `{name: Ore jarosite (K), mineral:
Jarosite(K)}`. The same mineral can then be present as two solids. A solid solution
groups such solids with `solid_solution: {members: [names of solids]}`; the initial
amounts are then those of the member solids.

The `reactions` section lists reactions between dissolved species: `name`,
`stoichiometry` (component to mol added to the solution), `open: true` when elements come
from outside the reactor, and a `law` of `type` `mass_action` (`k`, `orders` on species),
`nominal_mass_action` (`k_ref`, `Ea`, `T_ref`, `orders: [{components, order}]` on total
concentrations) or `constant` (`rate`). The dissolution of a solid also takes the law
`nominal_ratio` (`k_ref`, `order`, `Ea`, `T_ref`, optional `oxidized` and `reduced` lists
of components, by default those of `redox_couple`).

A solid declared with `solid_solution: {end_members: [...], mixing: ideal}` becomes a
[`SolidSolution`](@ref). It takes `initial` (0, or a mapping from end members to mol) and
`precipitation: {law: nucleation, k, order, omega_crit, t_induction, induction_width,
ions}`, `{law: fast_equilibrium, k}` or `{law: nucleation_growth, ...}` (the phase then
has one number of crystals, and `initial` can hold `crystal_size` or `count` beside the
amounts of the end members); the law is shared by the end members and `omega_crit`
applies to the total saturation of the phase.
"""
function ReactorModel(config::ModelConfig)
    system = config.system
    reactor = get(config.sections, "reactor", Dict{String,Any}())
    known_keys(reactor, REACTOR_KEYS, "reactor")
    initial = initial_state(config)

    solids = SolidPhase[]
    phases = SolidSolution[]
    charge = String[]
    references = fed_references(reactor, initial.water_mass)
    for solid in config.solids
        context = "solid \"$(solid.name)\""
        # Solid solutions are built after the solids: their members may be declared later.
        solid.kind == :solid_solution && continue
        known_keys(solid.options, SOLID_OPTION_KEYS, context)
        surface = parse_surface(option(solid.options, "surface", nothing), context)
        amount = parse_amount(option(solid.options, "initial", nothing), solid.molar_mass, reactor, context)
        amount > 0 && push!(charge, solid.name)
        # A solid absent at the start that a feed brings: its reference amount is that of the feed.
        reference = amount > 0 ? amount : get(references, solid.name, 0.0)
        if solid.kind == :database
            push!(solids, mineral_solid(system, only(solid.end_members); amount, surface,
                name = solid.name, reference))
        else
            push!(solids, checked_solid(solid.name, element_vector(system, solid.formula, solid.name),
                Float64(option(solid.options, "molar_volume", NaN)), surface, amount; reference))
        end
    end

    # A solid solution without kinetic options only gives saturation indices.
    for solid in config.solids
        solid.kind == :solid_solution && length(solid.options) > (haskey(solid.options, "members") ? 1 : 0) &&
            push!(phases, parse_solid_solution!(solids, config, solid))
    end

    reactions = KineticReaction[]
    for solid in config.solids
        solid.kind == :solid_solution && continue
        context = "solid \"$(solid.name)\""
        mineral = solid.kind == :database ? only(solid.end_members) : nothing
        if haskey(solid.options, "dissolution")
            entry = solid.options["dissolution"]
            # One law, or a list of pathways on the common surface of the solid.
            if entry isa AbstractVector
                names = [string(required(path, "name", context * ", dissolution pathway")) for path in entry]
                allunique(names) || throw(ArgumentError("$context: two dissolution pathways have the same name"))
                for (path, name) in zip(entry, names)
                    push!(reactions, parse_dissolution!(solids, config, solid, mineral, path,
                        "dissolution of $(solid.name): $name", context * ", pathway \"$name\""))
                end
            else
                push!(reactions, parse_dissolution!(solids, config, solid, mineral, entry,
                    "dissolution of $(solid.name)", context * ", dissolution"))
            end
        end
        if haskey(solid.options, "precipitation")
            mineral === nothing && throw(ArgumentError(
                "$context: only a mineral of the database can precipitate"))
            entry = solid.options["precipitation"]
            law = parse_precipitation_law(config, entry, mineral, context * ", precipitation";
                solid = solids[solid_index(solids, solid.name)], initial = option(solid.options, "initial", nothing))
            reverse = haskey(entry, "dissolution") ?
                      parse_rate_law(config, entry["dissolution"], mineral, context * ", redissolution") : nothing
            push!(reactions, precipitation(system, solids, solid.name, law; dissolution = reverse,
                mineral))
        end
    end

    for entry in option(config.sections, "reactions", Any[])
        push!(reactions, parse_reaction!(solids, config, entry))
    end
    haskey(config.sections, "biology") &&
        append!(reactions, parse_biology!(solids, config, config.sections["biology"]))

    feeds = Feed[]
    events = ReactorEvent[]
    reading = FeedReading(config, reactor, solids, charge, initial.water_mass, Dict{String,Feed}(),
        Dict{String,Union{Nothing,AgeClasses}}())
    for entry in option(reactor, "feeds", Any[])
        parse_feed!(feeds, events, reactions, reading, entry)
    end
    for entry in option(reactor, "withdrawals", Any[])
        push!(events, Withdrawal(Float64(required(entry, "time", "withdrawal")),
            Float64(required(entry, "fraction", "withdrawal"))))
    end
    outflow = haskey(reactor, "outflow") ? parse_outflow(reading, reactor["outflow"]) : nothing
    # In the order of the solids: the solids of the classes follow it in the model.
    cohorts = Pair{String,AgeClasses}[solid.name => reading.cohorts[solid.name] for solid in solids
                                      if get(reading.cohorts, solid.name, nothing) !== nothing]
    return ReactorModel(system, config.model, initial; solids, reactions,
        solid_solutions = phases, feeds, outflow, events, cohorts)
end

"""
    simulate(config::ModelConfig, tspan; kwargs...) -> Simulation

Build the reactor of a configuration file and integrate it. The `solver` section of the
file gives the `method` (`Rodas5P` or `FBDF`), `rtol` and `atol`; keyword arguments take
precedence.
"""
function simulate(config::ModelConfig, tspan::Tuple{<:Real,<:Real}; kwargs...)
    solver = get(config.sections, "solver", Dict{String,Any}())
    known_keys(solver, SOLVER_KEYS, "solver")
    string(option(solver, "formulation", "mass_matrix")) == "mass_matrix" || throw(ArgumentError(
        "solver: only the mass_matrix formulation is available"))
    options = Dict{Symbol,Any}()
    haskey(solver, "method") && (options[:solver] = Symbol(lowercase(string(solver["method"]))))
    haskey(solver, "rtol") && (options[:reltol] = Float64(solver["rtol"]))
    haskey(solver, "atol") && (options[:abstol] = Float64(solver["atol"]))
    return simulate(ReactorModel(config), tspan; options..., kwargs...)
end
