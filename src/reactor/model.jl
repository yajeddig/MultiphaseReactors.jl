# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    SolidPhase

A solid of the reactor.

- `name`.
- `elements`: elemental composition per mole, in the order of `system.elements`.
- `molar_volume`: m3/mol (`NaN` if unknown; required by geometric surface models).
- `surface`: [`SurfaceModel`](@ref).
- `initial`: amount at the start, in mol.
- `mineral`: name of the mineral the solid is made of. Solids of the same mineral (the
  jarosite of an ore and the jarosite that precipitates) are added up by
  [`mineral_amount`](@ref). By default the name of the solid.
- `reference`: amount (mol) of intact particles that a relative number of particles of one
  stands for: `initial`, unless it is given. A solid absent at the start that a feed brings
  needs one (see [`Feed`](@ref)).

Build it with [`mineral_solid`](@ref) or [`formula_solid`](@ref).
"""
struct SolidPhase
    name::String
    elements::Vector{Float64}
    molar_volume::Float64
    surface::SurfaceModel
    initial::Float64
    mineral::String
    reference::Float64
end

SolidPhase(name, elements, molar_volume, surface, initial) =
    SolidPhase(name, elements, molar_volume, surface, initial, name, initial)

function checked_solid(name, elements, molar_volume, surface, amount;
    mineral = name, reference = amount)
    amount >= 0 || throw(ArgumentError("solid \"$name\": the amount must not be negative"))
    reference >= 0 || throw(ArgumentError("solid \"$name\": the reference amount must not be negative"))
    amount == 0 || reference > 0 || throw(ArgumentError(
        "solid \"$name\": a solid present at the start needs a positive reference amount"))
    if is_geometric(surface)
        molar_volume > 0 || throw(ArgumentError(
            "solid \"$name\": a geometric surface model needs a molar volume"))
        reference > 0 || throw(ArgumentError(
            "solid \"$name\": a geometric surface model needs a positive initial amount, or the " *
            "`reference` amount of a solid that a feed brings"))
    end
    return SolidPhase(String(name), elements, Float64(molar_volume), surface, Float64(amount),
        String(mineral), Float64(reference))
end

# The same solid with another reference amount.
with_reference(solid::SolidPhase, reference::Real) = checked_solid(solid.name, solid.elements,
    solid.molar_volume, solid.surface, solid.initial; mineral = solid.mineral, reference)

function element_vector(system::ChemicalSystem, composition, name)
    vector = zeros(length(system.elements))
    for (element, count) in composition
        i = findfirst(==(element), system.elements)
        i === nothing && throw(ArgumentError(
            "solid \"$name\": element \"$element\" is not in the chemical system"))
        vector[i] += count
    end
    return vector
end

"""
    mineral_solid(system, mineral; amount = 0.0, surface = NoSurface(), name = mineral,
                  reference = amount)

[`SolidPhase`](@ref) for a mineral. `name` gives the solid another name than the mineral,
so that the same mineral can be present as two distinct solids (the jarosite of an ore
and a jarosite that precipitates). `mineral` is the name of a mineral of the system, or
a [`DatabaseSpecies`](@ref) for a solid that is not part of the equilibrium description
(an inert product such as elemental sulfur). The molar volume comes from the database.
`reference` is the amount (mol) of intact particles that a relative number of particles
of one stands for: to be given for a solid absent at the start that a feed brings.
"""
function mineral_solid(system::ChemicalSystem, mineral::AbstractString; amount::Real = 0.0,
    surface::SurfaceModel = NoSurface(), name::AbstractString = mineral, reference::Real = amount)
    i = findfirst(s -> s.name == mineral, system.minerals)
    i === nothing && throw(ArgumentError("\"$mineral\" is not a mineral of the system"))
    species = system.minerals[i]
    return checked_solid(name, element_vector(system, species.elements, mineral),
        species.molar_volume * 1e-6, surface, amount; mineral, reference)
end

mineral_solid(system::ChemicalSystem, mineral::DatabaseSpecies; amount::Real = 0.0,
    surface::SurfaceModel = NoSurface(), reference::Real = amount) = checked_solid(mineral.name,
    element_vector(system, mineral.elements, mineral.name), mineral.molar_volume * 1e-6,
    surface, amount; reference)

"""
    formula_solid(system, name, formula; amount = 0.0, molar_volume = NaN,
                  surface = NoSurface(), reference = amount)

[`SolidPhase`](@ref) defined by a chemical formula (see [`parse_formula`](@ref)), for a
solid that is not in the database. `molar_volume` in m3/mol. `reference`: see
[`mineral_solid`](@ref).
"""
formula_solid(system::ChemicalSystem, name::AbstractString, formula::AbstractString;
    amount::Real = 0.0, molar_volume::Real = NaN, surface::SurfaceModel = NoSurface(),
    reference::Real = amount) =
    checked_solid(name, element_vector(system, parse_formula(formula), name), molar_volume,
        surface, amount; reference)

"""
    StoichiometryTerm

Part of the stoichiometry of a reaction that is proportional to a parameter: the
coefficient of a solid coproduct, for example the elemental sulfur left by a sulfide.

- `name`, `nominal`: name and nominal value of the parameter.
- `parameter`: its index among the parameters of the [`ReactorModel`](@ref).
- `components`, `solids`: change of the stoichiometry of the reaction per unit of the
  parameter.

The stoichiometry of the reaction is `nominal stoichiometry + (θ - nominal) * term`,
where `θ` is the value given to [`simulate`](@ref). The conservation of the elements
makes the stoichiometry linear in such a coefficient, so this is exact.
"""
struct StoichiometryTerm
    name::String
    nominal::Float64
    parameter::Int
    components::Vector{Float64}
    solids::Vector{Pair{Int,Float64}}
end

"""
    KineticReaction

A reaction with a rate law.

- `name`, `law`.
- `components`: mol of each component added to the solution per mole of reaction.
- `solids`: `solid index => mol of solid` formed (positive) or consumed (negative) per
  mole of reaction.
- `carrier`: index of the solid whose surface carries the reaction (`0` if none). The
  law then gives a rate per unit of surface.
- `open_elements`: mol of each element brought from outside the reactor per mole of
  reaction (a gas that is not described, for example). Zero for a closed reaction.
- `reversible`: the reaction forms a solid that can appear and disappear; events switch
  it on at supersaturation and off when the solid is exhausted.
- `reverse_law`: optional law used below saturation by a reversible reaction, as a
  positive dissolution rate in mol/time; `nothing` to use `law` in both directions.
- `phase`, `member`: index of the [`SolidSolution`](@ref) the reaction belongs to and
  position of its end member in it (`0` for a reaction outside a solid solution).
- `terms`: [`StoichiometryTerm`](@ref)s, the parts of the stoichiometry that depend on a
  parameter. `components` and `solids` hold the stoichiometry at the nominal values.

Build it with [`dissolution`](@ref), [`precipitation`](@ref) or
[`aqueous_reaction`](@ref), which compute and check the stoichiometry.
"""
struct KineticReaction
    name::String
    law::RateLaw
    components::Vector{Float64}
    solids::Vector{Pair{Int,Float64}}
    carrier::Int
    open_elements::Vector{Float64}
    reversible::Bool
    reverse_law::Union{Nothing,RateLaw}
    phase::Int
    member::Int
    terms::Vector{StoichiometryTerm}
end

KineticReaction(name, law, components, solids, carrier, open_elements, reversible, reverse_law,
    phase = 0, member = 0) =
    KineticReaction(name, law, components, solids, carrier, open_elements, reversible,
        reverse_law, phase, member, StoichiometryTerm[])

function solid_index(solids::Vector{SolidPhase}, name::AbstractString)
    i = findfirst(s -> s.name == name, solids)
    i === nothing && throw(ArgumentError("unknown solid \"$name\""))
    return i
end

# Elements gained by the reactor per mole of reaction: must be zero unless the reaction
# is declared open. The charge must always balance.
function reaction_imbalance(system::ChemicalSystem, solids::Vector{SolidPhase},
    components::Vector{Float64}, changes::Vector{Pair{Int,Float64}}, name)
    elements = element_matrix(system.components, system.elements)' * components
    for (s, coefficient) in changes
        elements .+= coefficient .* solids[s].elements
    end
    charge = sum(charges(system.components) .* components)
    abs(charge) < 1e-9 || throw(ArgumentError(
        "reaction \"$name\" does not conserve the charge (imbalance $charge)"))
    return elements
end

"""
    dissolution(system, solids, solid, law; coproducts = [], name = "dissolution of ...",
                stoichiometry = nothing, solid_terms = [], open = false,
                database_reaction = nothing)

Dissolution of a solid into the solution, per mole of solid.

The stoichiometry in components is, in this order:

1. `stoichiometry`, a mapping `component => coefficient` given explicitly, with
   `solid_terms` (`solid => coefficient`) for the solids of the equation: the solid that
   dissolves, with a negative coefficient by which everything is normalised, and solids
   formed. The elements and the charge are checked; with `open = true`, the elements that
   the equation does not balance come from outside the reactor (the oxygen of a gas) and
   are counted as inputs;
2. `database_reaction`, the stoichiometry of the mineral in the database, when there is
   no coproduct;
3. the balance of the elements and of the charge on the components, which must have a
   single solution. Otherwise an explicit stoichiometry is asked for.

`coproducts` lists solids formed by the reaction, `name => mol per mole dissolved`: for
a sulfide with a sulfate yield `β`, `["Sulfur" => 2 * (1 - β)]`. Their elements are
taken out of what goes into solution, so the balance closes on solution plus solids.
The coefficient of each coproduct is a parameter of the model, named
`"<reaction> / <coproduct>"`: the value given here is its nominal value, and
[`simulate`](@ref) accepts other values, including the dual numbers of automatic
differentiation, without rebuilding the model. With an explicit stoichiometry the
coproducts are those of the equation and are not parameters.

When the solid has a surface model, the law is a rate per unit of surface. Several
dissolutions of the same solid (pathways) share its surface and add up.
"""
function dissolution(system::ChemicalSystem, solids::Vector{SolidPhase},
    solid::AbstractString, law::RateLaw;
    coproducts::AbstractVector{<:Pair{<:AbstractString,<:Real}} = Pair{String,Float64}[],
    name::AbstractString = "dissolution of $solid", stoichiometry = nothing,
    solid_terms::AbstractVector{<:Pair{<:AbstractString,<:Real}} = Pair{String,Float64}[],
    open::Bool = false, database_reaction::Union{Nothing,AbstractVector{<:Real}} = nothing)
    s = solid_index(solids, solid)
    carrier = solids[s].surface isa NoSurface ? 0 : s
    if stoichiometry !== nothing
        isempty(coproducts) || throw(ArgumentError(
            "reaction \"$name\": with an explicit stoichiometry the coproducts are written in the equation"))
        position = findfirst(t -> first(t) == solid, solid_terms)
        own = position === nothing ? -1.0 : Float64(last(solid_terms[position]))
        own < 0 || throw(ArgumentError(
            "reaction \"$name\": \"$solid\" must be on the left of its dissolution"))
        names = species_names(system.components)
        components = zeros(length(names))
        for (component, value) in stoichiometry
            c = findfirst(==(string(component)), names)
            c === nothing && throw(ArgumentError(
                "reaction \"$name\": \"$component\" is not a component of the system"))
            components[c] = value / -own
        end
        changes = Pair{Int,Float64}[s => -1.0]
        for (other, value) in solid_terms
            other == solid && continue
            push!(changes, solid_index(solids, other) => value / -own)
        end
        imbalance = reaction_imbalance(system, solids, components, changes, name)
        open || maximum(abs, imbalance) < 1e-8 || throw(ArgumentError(
            "reaction \"$name\" does not conserve the elements: declare it `open` if they " *
            "come from outside the reactor"))
        return KineticReaction(String(name), law, components, changes, carrier, imbalance, false, nothing)
    end
    changes = Pair{Int,Float64}[s => -1.0]
    if database_reaction !== nothing && isempty(coproducts)
        components = Float64.(database_reaction)
        imbalance = reaction_imbalance(system, solids, components, changes, name)
        maximum(abs, imbalance) < 1e-8 || throw(ArgumentError(
            "reaction \"$name\": the reaction of the database does not match the composition of \"$solid\""))
        return KineticReaction(String(name), law, components, changes, carrier,
            zeros(length(system.elements)), false, nothing)
    end
    released = copy(solids[s].elements)
    terms = StoichiometryTerm[]
    for (product, coefficient) in coproducts
        p = solid_index(solids, product)
        push!(changes, p => Float64(coefficient))
        released .-= coefficient .* solids[p].elements
        # One more mole of coproduct takes its elements out of the solution.
        push!(terms, StoichiometryTerm("$name / $product", Float64(coefficient), 0,
            -balanced_components(system, solids[p].elements, "coproduct \"$product\" of \"$name\""),
            Pair{Int,Float64}[p => 1.0]))
    end
    components = balanced_components(system, released, "reaction \"$name\"")
    imbalance = reaction_imbalance(system, solids, components, changes, name)
    maximum(abs, imbalance) < 1e-8 || throw(ArgumentError(
        "reaction \"$name\" does not conserve the elements"))
    return KineticReaction(String(name), law, components, changes, carrier,
        zeros(length(system.elements)), false, nothing, 0, 0, terms)
end

# Components that hold given amounts of elements with no net charge. When the balance
# has no single solution (several redox states of an element among the components), the
# stoichiometry must be written explicitly.
function balanced_components(system::ChemicalSystem, elements::AbstractVector{<:Real}, label::AbstractString)
    balance = [element_matrix(system.components, system.elements)'; charges(system.components)']
    rank(balance) == length(system.components) || throw(ArgumentError(
        "$label: the balance of the elements and of the charge does not determine its " *
        "stoichiometry with these components; write it explicitly (key `stoichiometry`, " *
        "for example \"Solid + 2 H+ = Fe+2 + ...\")"))
    return components_from_elements(system, elements; label)
end

"""
    mineral_constants(system, mineral, T; logk_source = :polynomial) -> (nu, ln_k)

Stoichiometry in components and natural logarithm of the constant of a mineral of the
system at temperature `T`: the arguments of the saturation-driven rate laws.
"""
function mineral_constants(system::ChemicalSystem, mineral::AbstractString, T::Real;
    logk_source::Symbol = :polynomial)
    i = findfirst(s -> s.name == mineral, system.minerals)
    i === nothing && throw(ArgumentError("\"$mineral\" is not a mineral of the system"))
    return system.nu_minerals[i, :],
    log(10) * logk(system.logk_minerals[i], T; source = logk_source)
end

"""
    precipitation(system, solids, solid, law; dissolution = nothing,
                  name = "precipitation of ...")

Precipitation of a mineral of the system, with the stoichiometry of the database. The
reaction is reversible: it starts when the saturation ratio exceeds the threshold of the
law, the solid redissolves below saturation, and the reaction stops when the solid is
exhausted. `law` is a [`PrecipitationLaw`](@ref): a [`PrecipitationRate`](@ref), or a
[`NucleationGrowthRate`](@ref), whose number of crystals is then a state of the solid.

`mineral` names the mineral of the system when the solid carries another name.

By default the same law gives the redissolution. `dissolution` replaces it below
saturation by another law, which must return a positive rate in mol/time.
"""
function precipitation(system::ChemicalSystem, solids::Vector{SolidPhase},
    solid::AbstractString, law::PrecipitationLaw;
    dissolution::Union{Nothing,RateLaw} = nothing,
    name::AbstractString = "precipitation of $solid", mineral::AbstractString = solid)
    s = solid_index(solids, solid)
    law isa NucleationGrowthRate && check_crystals(solids[s], law)
    i = findfirst(m -> m.name == mineral, system.minerals)
    i === nothing && throw(ArgumentError("\"$mineral\" is not a mineral of the system"))
    components = -system.nu_minerals[i, :]
    changes = Pair{Int,Float64}[s => 1.0]
    imbalance = reaction_imbalance(system, solids, components, changes, name)
    maximum(abs, imbalance) < 1e-8 || throw(ArgumentError(
        "reaction \"$name\" does not conserve the elements"))
    return KineticReaction(String(name), law, components, changes, 0,
        zeros(length(system.elements)), true, dissolution)
end

# A solid that nucleates and grows: its surface is that of its crystals, and it has
# crystals if and only if it is present at the start.
function check_crystals(solid::SolidPhase, law::NucleationGrowthRate)
    context = "solid \"$(solid.name)\", nucleation and growth"
    solid.surface isa NoSurface || throw(ArgumentError(
        "$context: the surface is that of the crystals, no surface model can be given"))
    isapprox(solid.molar_volume, law.molar_volume; rtol = 1e-8) || throw(ArgumentError(
        "$context: the molar volume of the law is not that of the solid"))
    (solid.initial > 0) == (law.crystals > 0) || throw(ArgumentError(
        "$context: a solid present at the start needs a number of crystals, and an absent one has none"))
    return nothing
end

"""
    aqueous_reaction(system, name, stoichiometry, law; open = false, solids = [],
                     coproducts = [])

Reaction between dissolved species. `stoichiometry` maps component names to the mol
added to the solution per mole of reaction (negative for a reactant). `coproducts` lists
solids of `solids` that the reaction forms (`name => mol per mole of reaction`) or, for a
solid without surface, consumes (negative coefficient).

The reaction must conserve the charge. If it does not conserve the elements it must be
declared `open`: the missing elements come from outside the reactor (oxygen from a gas
phase that is not described, for example) and are counted as inputs in the balances.
"""
function aqueous_reaction(system::ChemicalSystem, name::AbstractString,
    stoichiometry::AbstractDict, law::RateLaw; open::Bool = false,
    solids::Vector{SolidPhase} = SolidPhase[],
    coproducts::AbstractVector{<:Pair{<:AbstractString,<:Real}} = Pair{String,Float64}[])
    names = species_names(system.components)
    components = zeros(length(names))
    for (component, value) in stoichiometry
        c = findfirst(==(string(component)), names)
        c === nothing && throw(ArgumentError(
            "reaction \"$name\": \"$component\" is not a component of the system"))
        components[c] = value
    end
    changes = Pair{Int,Float64}[solid_index(solids, product) => Float64(value) for (product, value) in coproducts]
    for (s, value) in changes
        solids[s].surface isa NoSurface || value > 0 || throw(ArgumentError(
            "reaction \"$name\": a solid with a surface is consumed by its own dissolution, not by a reaction in solution"))
    end
    imbalance = reaction_imbalance(system, solids, components, changes, name)
    open || maximum(abs, imbalance) < 1e-8 || throw(ArgumentError(
        "reaction \"$name\" does not conserve the elements: declare it `open` if they " *
        "come from outside the reactor"))
    return KineticReaction(String(name), law, components, changes, 0, imbalance,
        false, nothing)
end

"""
    proportional_control(system, composition; pH, time_constant, name = "pH control")

Continuous regulation of the pH by a neutral reagent of the given `composition` in
components, as a reaction whose rate is a [`ProportionalControlRate`](@ref): the reagent
comes from outside the reactor and is counted as an input, and the extent of the reaction
is the amount added. Unlike the on-off [`Controller`](@ref) it creates no event, so the
simulated quantities vary smoothly with the parameters of the model: this is the
regulation to use in a calibration. An acid is recognised by the protons it brings.

The regulation acts on one side only: an acid when the pH is above its setpoint, a base
when it is below. An acid with a setpoint at the upper bound of a range and a base with a
setpoint at the lower bound keep the pH between the two bounds, and nothing is added
between them (`range` of the `proportional` trigger of a configuration file).
"""
function proportional_control(system::ChemicalSystem, composition::AbstractVector{<:Real};
    pH::Real, time_constant::Real, name::AbstractString = "pH control")
    components = Float64.(composition)
    proton = proton_index(system)
    brought = reaction_imbalance(system, SolidPhase[], components, Pair{Int,Float64}[], name)
    law = ProportionalControlRate(proton, pH, time_constant;
        acid = components[proton] > 0)
    return KineticReaction(String(name), law, components, Pair{Int,Float64}[], 0, brought, false, nothing)
end

"""
    biomass_solid(system; name = "Biomass", amount = 0.0)

Biomass carried as a solid of the reactor: one state variable, withdrawn with the
suspension like the other solids. It holds no element: the carbon, nitrogen and
phosphorus taken up by the cells are not described.
"""
biomass_solid(system::ChemicalSystem; name::AbstractString = "Biomass", amount::Real = 0.0) =
    checked_solid(name, zeros(length(system.elements)), NaN, NoSurface(), amount)

"""
    biological_oxidation(system, solids, stoichiometry, kinetics; biomass = "Biomass",
                         name = "biological oxidation", open = true)

Reactions of a biomass that oxidises a dissolved substrate with [`MonodPirt`](@ref)
kinetics. `stoichiometry` maps component names to the mol added to the solution per mole
of substrate consumed, as in [`aqueous_reaction`](@ref): for the oxidation of ferrous
iron by oxygen, `Dict("Fe+2" => -1, "H+" => -1, "Fe+3" => 1, "H2O" => 0.5)`. The reaction
is open by default: the oxygen consumed comes from outside the reactor and is counted as
an input in the balances.

`biomass` is the name of a solid built with [`biomass_solid`](@ref), or a
[`BiomassProfile`](@ref). With a solid, two reactions are returned: the oxidation and
the growth of the biomass (`"<name>: growth"`). With a profile, only the oxidation.
"""
function biological_oxidation(system::ChemicalSystem, solids::Vector{SolidPhase},
    stoichiometry::AbstractDict, kinetics::MonodPirt;
    biomass::Union{AbstractString,BiomassProfile} = "Biomass",
    name::AbstractString = "biological oxidation", open::Bool = true)
    carrier = biomass isa BiomassProfile ? biomass : solid_index(solids, biomass)
    for c in kinetics.substrate
        get(stoichiometry, system.components[c].name, 0.0) < 0 || throw(ArgumentError(
            "reaction \"$name\": the substrate \"$(system.components[c].name)\" must be consumed"))
    end
    reactions = [aqueous_reaction(system, name, stoichiometry, BioOxidationRate(kinetics, carrier); open)]
    carrier isa Int && push!(reactions, KineticReaction("$name: growth",
        BiomassGrowthRate(kinetics, carrier), zeros(length(system.components)),
        Pair{Int,Float64}[carrier => 1.0], 0, zeros(length(system.elements)), false, nothing))
    return reactions
end

"""
    SolidSolution(system, solids, name, members, T; k, ions, order = 1,
                  omega_critical = 1, induction_time = 0, induction_width = 0,
                  activation_energy = 0, reference_temperature = 298.15,
                  mixing = IdealMixing(), logk_source = :polynomial)

A solid phase with several end members (a solid solution), formed by precipitation.
`members` are names of solids; `minerals` gives the mineral of the system behind each of
them when the solids carry other names (by default the same names). Every end
member keeps its own amount (one state variable each), and the phase groups them for
its appearance, its disappearance and the outputs.

    x_e = n_e / sum(n)                      mole fraction of end member e
    a_e = x_e * λ_e(x, T)                   activity in the solid (`mixing`)
    Ω_e = IAP_e / (K_e(T) * a_e)            saturation ratio of end member e
    r_e = x_e * k(T) * W * (Ω_e^(1/ions) - 1)^order * f_ind(t - t_onset)

- The phase appears when the total saturation `Ω_tot = sum(IAP_e / K_e)` exceeds
  `omega_critical`; the composition of the nucleus is `x_e = (IAP_e / K_e) / Ω_tot`.
- Once the phase is present every end member grows or dissolves at its own rate `r_e`
  (the induction factor applies to growth only). The factor `x_e` makes the solid grow
  with the composition of the nucleus when it appears and dissolve congruently; an
  exhausted end member stops dissolving. At equilibrium `IAP_e / K_e = a_e` for every
  end member.
- The composition used by the rates is smoothed by a small seed amount
  ([`smoothed_composition`](@ref)), 100 times the absolute tolerance of the solid
  amounts: it is the composition of the nucleus while the phase is negligible.
- The phase disappears, and its reactions stop, when its total amount falls below the
  exhaustion threshold of the solids.

The solid is homogeneous: zoned growth is not described. The rate constant `k`, the
number of ions `ions` and the other parameters of the law are those of
[`PrecipitationRate`](@ref) and are shared by the end members.

# Nucleation and growth
With `growth` (and `nucleation`, `barrier`) in place of `k`, the phase follows the law of
[`NucleationGrowthRate`](@ref), whose keywords it takes. The phase has one number of
crystals `N`, formed at the rate `J` of the total saturation `Ω_tot`, each nucleus with
the composition of the nucleus above; its crystals are spheres of the same size that
hold the volume of all the end members; and the rate of an end member is

    r_e = x_e * k_g(T) * A_c * (Ω_e^(1/ions) - 1)^order + x_e_nucleus * n_0 * J * W

The same factor `x_e` and the same smoothed composition are used: the equilibrium is
that of the other law. `crystals` is the number of crystals of a phase present at the
start.

Pass the phases to [`ReactorModel`](@ref) with the keyword `solid_solutions`.
"""
struct SolidSolution{L<:PrecipitationLaw}
    name::String
    members::Vector{Int}                 # indices of the end members among the solids
    laws::Vector{L}                      # one per end member
    stoichiometry::Matrix{Float64}       # end members x components (dissolution)
    mixing::MixingModel
    omega_critical::Float64
end

function SolidSolution(system::ChemicalSystem, solids::Vector{SolidPhase},
    name::AbstractString, members::AbstractVector{<:AbstractString}, T::Real;
    k::Union{Nothing,Real} = nothing, ions::Real, order::Real = 1.0, omega_critical::Real = 1.0,
    induction_time::Real = 0.0, induction_width::Real = 0.0, activation_energy::Real = 0.0,
    reference_temperature::Real = 298.15, mixing::MixingModel = IdealMixing(),
    logk_source::Symbol = :polynomial,
    minerals::AbstractVector{<:AbstractString} = members,
    growth::Union{Nothing,Real} = nothing, crystal_options...)
    (k === nothing) == (growth === nothing) && throw(ArgumentError(
        "solid solution \"$name\": give `k` (threshold and delay) or `growth` (nucleation and growth)"))
    growth === nothing || return crystal_solution(system, solids, name, members, T; minerals, ions,
        order, reference_temperature, mixing, logk_source, growth, omega_critical, induction_time,
        induction_width, activation_energy, crystal_options...)
    isempty(crystal_options) || throw(ArgumentError(
        "solid solution \"$name\": unknown options $(join(keys(crystal_options), ", "))"))
    length(minerals) == length(members) || throw(ArgumentError(
        "solid solution \"$name\": one mineral per end member is needed"))
    length(members) >= 2 || throw(ArgumentError(
        "solid solution \"$name\": at least two end members are needed"))
    allunique(members) || throw(ArgumentError(
        "solid solution \"$name\": duplicate end members"))
    indices = [solid_index(solids, member) for member in members]
    laws = PrecipitationRate[]
    stoichiometry = zeros(length(members), length(system.components))
    for (e, member) in enumerate(members)
        is_geometric(solids[indices[e]].surface) && throw(ArgumentError(
            "solid solution \"$name\": end member \"$member\" cannot have a geometric surface"))
        nu, ln_k = mineral_constants(system, minerals[e], T; logk_source)
        stoichiometry[e, :] .= nu
        # The threshold belongs to the phase: the laws of the end members have none.
        push!(laws, PrecipitationRate(k, nu, ln_k; ions, order, induction_time,
            induction_width, activation_energy, reference_temperature))
    end
    omega_critical >= 1 || throw(ArgumentError("omega_critical must be at least 1"))
    return SolidSolution(String(name), indices, laws, stoichiometry, mixing,
        Float64(omega_critical))
end

# Solid solution that nucleates and grows: one law per end member, with its constant and
# its molar volume; the number of crystals of the phase is held by the first one.
function crystal_solution(system::ChemicalSystem, solids::Vector{SolidPhase},
    name::AbstractString, members::AbstractVector{<:AbstractString}, T::Real;
    minerals, ions, order, reference_temperature, mixing, logk_source, growth, omega_critical,
    induction_time, induction_width, activation_energy, crystals::Real = 0.0, options...)
    context = "solid solution \"$name\""
    (omega_critical == 1 && induction_time == 0 && induction_width == 0 && activation_energy == 0) ||
        throw(ArgumentError("$context: a threshold, a delay and `activation_energy` belong to the other law"))
    length(minerals) == length(members) || throw(ArgumentError(
        "$context: one mineral per end member is needed"))
    length(members) >= 2 || throw(ArgumentError("$context: at least two end members are needed"))
    allunique(members) || throw(ArgumentError("$context: duplicate end members"))
    indices = [solid_index(solids, member) for member in members]
    present = sum(solids[s].initial for s in indices)
    (present > 0) == (crystals > 0) || throw(ArgumentError(
        "$context: a phase present at the start needs a number of crystals, and an absent one has none"))
    laws = NucleationGrowthRate[]
    stoichiometry = zeros(length(members), length(system.components))
    for (e, member) in enumerate(members)
        solids[indices[e]].surface isa NoSurface || throw(ArgumentError(
            "$context: end member \"$member\" cannot have a surface model"))
        nu, ln_k = mineral_constants(system, minerals[e], T; logk_source)
        stoichiometry[e, :] .= nu
        push!(laws, NucleationGrowthRate(nu, ln_k; ions, order, reference_temperature, growth,
            molar_volume = solids[indices[e]].molar_volume, crystals = e == 1 ? crystals : 0.0,
            options...))
    end
    return SolidSolution(String(name), indices, laws, stoichiometry, mixing, 1.0)
end

# Reactions of the end members of phase number `p`.
function member_reactions(system::ChemicalSystem, solids::Vector{SolidPhase},
    phase::SolidSolution, p::Int)
    reactions = KineticReaction[]
    for (e, s) in enumerate(phase.members)
        name = "precipitation of $(solids[s].name)"
        components = -phase.stoichiometry[e, :]
        changes = Pair{Int,Float64}[s => 1.0]
        imbalance = reaction_imbalance(system, solids, components, changes, name)
        maximum(abs, imbalance) < 1e-8 || throw(ArgumentError(
            "reaction \"$name\" does not conserve the elements"))
        push!(reactions, KineticReaction(name, phase.laws[e], components, changes, 0,
            zeros(length(system.elements)), true, nothing, p, e))
    end
    return reactions
end

"""
    Feed(composition, rate; solids = [])
    Feed(composition, times, rates; solids = [])

Continuous addition of a reagent, of a solution or of a pulp. `composition` is the amount
of each component per unit of feed: per mole of a reagent (see
[`formula_components`](@ref)), per kg of water of a solution. The rate, in units of feed
per unit of time, is constant, or piecewise constant: `rates[i]` applies from `times[i]`
to `times[i+1]`, and the rate is zero before `times[1]`.

`solids` lists the solids that the feed brings, `index of the solid => mol per unit of
feed` (see [`feed_solids`](@ref)). The particles brought are intact and join those of
the solid in the reactor: the solid stays one population of particles, all of the size
that their mean volume gives (see the page on feeds and events of the documentation for
what this approximation costs), unless the model gives it age classes
([`AgeClasses`](@ref)). A solid that a feed brings and that is absent at the start needs
a `reference` amount (see [`mineral_solid`](@ref)).

[`cumulative_feed`](@ref) builds a feed from a measured cumulative amount.
"""
struct Feed
    composition::Vector{Float64}
    times::Vector{Float64}
    rates::Vector{Float64}
    solids::Vector{Pair{Int,Float64}}
    function Feed(composition::AbstractVector{<:Real}, times::AbstractVector{<:Real},
        rates::AbstractVector{<:Real}; solids = Pair{Int,Float64}[])
        length(times) == length(rates) && issorted(times) || throw(ArgumentError(
            "a feed needs one rate per time, with increasing times"))
        return new(Float64.(composition), Float64.(times), Float64.(rates),
            Pair{Int,Float64}[Int(s) => Float64(n) for (s, n) in solids])
    end
end

Feed(composition::AbstractVector{<:Real}, rate::Real; solids = Pair{Int,Float64}[]) =
    Feed(composition, [-Inf], [rate]; solids)

"""
    feed_solids(solids, amounts) -> Vector{Pair{Int,Float64}}

Solids brought by a [`Feed`](@ref) or an [`Addition`](@ref), from `name of the solid =>
mol` pairs: the names are replaced by the indices of the solids in `solids`.
"""
feed_solids(solids::Vector{SolidPhase}, amounts) =
    Pair{Int,Float64}[solid_index(solids, string(name)) => Float64(amount) for (name, amount) in amounts]

"""
    cumulative_feed(composition, times, amounts)

[`Feed`](@ref) that reproduces a cumulative amount of reagent given at some times
(a measured acid consumption, for example), interpolated linearly: the rate is constant
between two points and zero outside.
"""
function cumulative_feed(composition::AbstractVector{<:Real}, times::AbstractVector{<:Real},
    amounts::AbstractVector{<:Real})
    length(times) == length(amounts) >= 2 || throw(ArgumentError(
        "a cumulative feed needs at least two points"))
    rates = [diff(amounts) ./ diff(times); 0.0]
    return Feed(composition, times, rates)
end

"""
    Outflow(rate)
    Outflow(times, rates)

Continuous withdrawal of the homogeneous suspension: `rate` is the fraction of the
content of the reactor withdrawn per unit of time (the inverse of the residence time).
All extensive quantities, solids included, leave in the same proportion. Piecewise
constant rates describe a change of operating mode (batch, then continuous).
"""
struct Outflow
    times::Vector{Float64}
    rates::Vector{Float64}
end

Outflow(rate::Real) = Outflow([-Inf], [Float64(rate)])

function piecewise_rate(times::Vector{Float64}, rates::Vector{Float64}, t)
    i = searchsortedlast(times, ForwardDiff.value(t))
    return i == 0 ? 0.0 : rates[i]
end

"Supertype of the discontinuous actions on a reactor: additions, withdrawals, controllers."
abstract type ReactorEvent end

"""
    Addition(time, composition, amount; name = "addition", solids = [])

Addition of `amount` units of a reagent, of a solution or of a pulp at a given time.
`composition` is the amount of each component per unit (per mole of a reagent), and
`solids` lists the solids brought, `index of the solid => mol per unit` (see
[`feed_solids`](@ref)): a dose of solid has a `composition` of zeros. The particles
brought are intact and join those of the solid in the reactor, or the age class of the
solid that receives at that time, as for a [`Feed`](@ref).
"""
struct Addition <: ReactorEvent
    name::String
    time::Float64
    components::Vector{Float64}
    solids::Vector{Pair{Int,Float64}}
end

Addition(name::AbstractString, time::Real, components::AbstractVector{<:Real}) =
    Addition(String(name), Float64(time), Float64.(components), Pair{Int,Float64}[])

Addition(time::Real, composition::AbstractVector{<:Real}, amount::Real;
    name::AbstractString = "addition", solids = Pair{Int,Float64}[]) =
    Addition(String(name), Float64(time), amount .* composition,
        Pair{Int,Float64}[Int(s) => Float64(amount * n) for (s, n) in solids])

"""
    Withdrawal(time, fraction; name = "withdrawal")

Withdrawal of a `fraction` of the homogeneous suspension at a given time: solution and
solids are reduced in the same proportion (sampling).
"""
struct Withdrawal <: ReactorEvent
    name::String
    time::Float64
    fraction::Float64
    function Withdrawal(time::Real, fraction::Real; name::AbstractString = "withdrawal")
        0 <= fraction < 1 || throw(ArgumentError("the fraction withdrawn must be in [0, 1)"))
        return new(String(name), time, fraction)
    end
end

"""
    Controller(composition; threshold, target, rising = true, name = "pH control")

On-off regulation of the pH by a neutral reagent. When the pH crosses `threshold`
(upwards if `rising`, downwards otherwise), the amount of reagent that brings it to
`target` is added at once. An acid controller has `rising = true` and
`target < threshold`; a base controller the opposite.
"""
struct Controller <: ReactorEvent
    name::String
    components::Vector{Float64}
    threshold::Float64
    target::Float64
    rising::Bool
    function Controller(composition::AbstractVector{<:Real}; threshold::Real, target::Real,
        rising::Bool = true, name::AbstractString = "pH control")
        (rising ? target < threshold : target > threshold) || throw(ArgumentError(
            "controller \"$name\": the target must be on the other side of the threshold"))
        return new(String(name), Float64.(composition), threshold, target, rising)
    end
end

"""
    AgeClasses(count, window)

Age classes of a solid that a feed or an addition brings (keyword `cohorts` of
[`ReactorModel`](@ref)): `count` classes, two at least, each of which receives what is
brought during one `window` of time.

The classes form a ring. The particles brought go to one class during a window; at the
end of the window the oldest class of the ring leaves it and receives in its turn. What
it held, particles aged between `count - 1` and `count` windows, joins the particles of
the solid itself, which also holds those present at the start. Each class is one
population of particles, all of the size that their mean volume gives: the approximation
of the single population of a [`Feed`](@ref) then bears on ages that differ by one window
at most, and on the particles that have left the ring.

A window short compared with the time a particle takes to be consumed, and a ring
(`count * window`) that covers this time or a few residence times, bring the result close
to that of particles that each have their own age ([`tail_share`](@ref) tells how much of
the solid has left the ring). Each class adds a solid to the model, with the reactions that
consume it.
"""
struct AgeClasses
    count::Int
    window::Float64
    function AgeClasses(count::Integer, window::Real)
        count >= 2 || throw(ArgumentError(
            "age classes: two classes at least (one population per solid takes no age class)"))
        window > 0 && isfinite(window) || throw(ArgumentError(
            "age classes: the window must be positive and finite"))
        return new(count, window)
    end
end

# Age classes of a solid in a model: the solid itself, which holds the particles present
# at the start and those that have left the ring, the solids of the ring, the window, and
# the position in the state of the relative number of the particles consumed (they stay
# counted in what the solid would hold had it not reacted).
struct ClassRing
    solid::Int
    classes::Vector{Int}
    window::Float64
    consumed::Int
end

# Positions of the variables in the state vector.
struct StateLayout
    nc::Int
    solid_amount::Vector{Int}      # amount of each solid, mol
    solid_count::Vector{Int}       # relative number of particles (geometric solids)
    extents::UnitRange{Int}
    inputs::UnitRange{Int}
    solutes::UnitRange{Int}
    water::Int
    differential::Int
end

"Molality (mol/kg) given to a component that is absent at the start but can be produced."
const TRACE_MOLALITY = 1e-12

"""
    ReactorModel(system, model, initial; solids = [], reactions = [], feeds = [],
                 outflow = nothing, events = [], cohorts = [])

Stirred reactor: an aqueous solution at equilibrium, solids, kinetic reactions, feeds and
withdrawals. `initial` is the [`AqueousState`](@ref) of the solution at the start, which
also sets the temperature.

`cohorts` gives age classes to solids that a feed or an addition brings, as `name of the
solid => AgeClasses(count, window)` pairs ([`AgeClasses`](@ref)). The model then holds
one more solid per class, named `"<solid>, age class <k>"` and made of the same mineral,
and a copy of each reaction that consumes the solid, named in the same way, with the
same law and the same parameters. Without it, a solid is one population of particles.

# State
    [ b | solids | extents | inputs | particles consumed | ln m | ln W ]

- `b`: mol of each component in solution.
- solids: the amount of each solid in mol, and its relative number of particles (which
  only changes with a withdrawal or a feed of solid). For a geometric surface model, the
  thickness consumed is deduced from the amount, then gives the reactive surface.
- extents: cumulative extent of each reaction, mol.
- inputs: net amount of each element brought into the reactor since the start, used by
  the conservation check.
- particles consumed: for each solid that has age classes, the relative number of its
  particles that are consumed and still counted in what it would hold had it not reacted.
- `ln m`, `ln W`: algebraic unknowns of the speciation.

# Components absent at the start
A component that is absent from the initial solution but takes part in a reaction, a
feed or an event receives a trace total of `1e-12` mol per kg of water and starts
*frozen* (see [`simulate`](@ref)). It is released when something produces it. A component
that nothing can produce is left out of the equations.
"""
struct ReactorModel{E<:SpeciationEquations}
    system::ChemicalSystem
    equations::E
    temperature::Float64
    logk_source::Symbol
    solids::Vector{SolidPhase}
    reactions::Vector{KineticReaction}
    parameters::Vector{Float64}             # nominal values of the parameters
    parameter_names::Vector{String}
    phases::Vector{SolidSolution}
    phase_reactions::Vector{Vector{Int}}    # reactions of the end members of each phase
    feeds::Vector{Feed}
    outflow::Outflow
    events::Vector{ReactorEvent}
    layout::StateLayout
    initial::Vector{Float64}
    scale::Vector{Float64}
    component_elements::Matrix{Float64}     # elements x components
    initially_frozen::Vector{Bool}
    aqueous_position::Vector{Int}           # position of each aqueous species among the solutes
    rings::Vector{ClassRing}                # age classes of the solids that have some
    ring_of::Vector{Int}                    # ring of each solid, the solid itself or a class (0: none)
    copies::Vector{Vector{Int}}             # copies of each reaction for the age classes of its solid
end

function ReactorModel(system::ChemicalSystem, model::ActivityModel, initial::AqueousState;
    solids::Vector{SolidPhase} = SolidPhase[],
    reactions::Vector{KineticReaction} = KineticReaction[],
    solid_solutions::AbstractVector{<:SolidSolution} = SolidSolution[],
    feeds::Vector{Feed} = Feed[], outflow::Union{Nothing,Outflow} = nothing,
    events::AbstractVector{<:ReactorEvent} = ReactorEvent[],
    cohorts::AbstractVector{<:Pair{<:AbstractString,AgeClasses}} = Pair{String,AgeClasses}[])

    nc = length(system.components)
    allunique(s.name for s in solids) || throw(ArgumentError("duplicate solid names"))
    allunique(p.name for p in solid_solutions) || throw(ArgumentError(
        "duplicate solid solution names"))
    allunique(s for p in solid_solutions for s in p.members) || throw(ArgumentError(
        "a solid can only be an end member of one solid solution"))
    # Parameters of the stoichiometry: each term gets its index.
    parameters = Float64[]
    parameter_names = String[]
    reactions = map(reactions) do r
        terms = map(r.terms) do term
            push!(parameters, term.nominal)
            push!(parameter_names, term.name)
            StoichiometryTerm(term.name, term.nominal, length(parameters), term.components, term.solids)
        end
        KineticReaction(r.name, r.law, r.components, r.solids, r.carrier, r.open_elements,
            r.reversible, r.reverse_law, r.phase, r.member, terms)
    end
    phase_reactions = Vector{Int}[]
    for (p, phase) in enumerate(solid_solutions)
        added = member_reactions(system, solids, phase, p)
        push!(phase_reactions, collect(length(reactions)+1:length(reactions)+length(added)))
        append!(reactions, added)
    end
    allunique(r.name for r in reactions) || throw(ArgumentError("duplicate reaction names"))
    touched = falses(nc)
    for r in reactions
        touched .|= r.components .!= 0
    end
    for f in feeds
        touched .|= f.composition .!= 0
    end
    for e in events
        e isa Withdrawal || (touched .|= e.components .!= 0)
    end
    for r in reactions, (s, coefficient) in r.solids
        is_geometric(solids[s].surface) && coefficient < 0 && r.carrier != s &&
            throw(ArgumentError("reaction \"$(r.name)\": a solid with a geometric surface " *
                                "can only be consumed by the reaction carried by its surface"))
    end
    check_fed_solids(solids, reactions, solid_solutions, feeds, events)
    # Age classes: one more solid per class, with a copy of the reactions that consume the
    # solid. They come after the solids and the reactions given: no index changes.
    solids, reactions, classes, copies = age_class_solids(solids, reactions, cohorts, feeds, events)

    # Components absent at the start: a trace if something can produce them.
    totals = copy(initial.totals)
    frozen = falses(nc)
    for c in 1:nc
        (c == system.solvent || totals[c] != 0 || !touched[c] ||
         any(<(0), view(system.nu_secondary, :, c))) && continue
        totals[c] = TRACE_MOLALITY * initial.water_mass
        frozen[c] = true
    end
    # Same rule as the speciation: a component without any amount is still present if a
    # species can produce it (negative coefficient, like OH- for H+).
    present = [c == system.solvent || totals[c] != 0 || any(<(0), view(system.nu_secondary, :, c))
               for c in 1:nc]
    start = any(frozen) ? speciate(SpeciationProblem(system, model, totals;
        temperature = initial.temperature, logk_source = initial.logk_source)) : initial

    equations = SpeciationEquations(system, model, initial.temperature, present;
        logk_source = initial.logk_source)
    ns = length(equations.solutes)
    nsolid = length(solids)
    ne = length(system.elements)
    position = nc
    solid_amount = collect(position+1:position+nsolid)
    solid_count = collect(position+nsolid+1:position+2nsolid)
    position += 2nsolid
    extents = position+1:position+length(reactions)
    position += length(reactions)
    inputs = position+1:position+ne
    position += ne
    # Relative number of the particles consumed, for each solid that has age classes.
    rings = ClassRing[ClassRing(solid, members, window, position + k)
                      for (k, (solid, members, window)) in enumerate(classes)]
    position += length(rings)
    ring_of = zeros(Int, nsolid)
    for (k, ring) in enumerate(rings)
        ring_of[ring.solid] = k
        ring_of[ring.classes] .= k
    end
    layout = StateLayout(nc, solid_amount, solid_count, extents, inputs,
        position+1:position+ns, position + ns + 1, position)

    u0 = zeros(position + ns + 1)
    u0[1:nc] .= start.totals
    for (s, solid) in enumerate(solids)
        u0[solid_amount[s]] = solid.initial
        # One for a solid present at the start, zero for a solid that a feed will bring.
        u0[solid_count[s]] = solid.reference > 0 ? solid.initial / solid.reference : 1.0
    end
    # A solid that nucleates and grows counts its crystals in place of a relative number
    # of particles.
    crystalline = falses(nsolid)
    for r in reactions
        r.law isa NucleationGrowthRate || continue
        s = first(only(r.solids))
        crystalline[s] && throw(ArgumentError(
            "solid \"$(solids[s].name)\": two nucleation and growth laws"))
        crystalline[s] = true
        u0[solid_count[s]] = r.law.crystals
    end
    ln_m = log.(start.molalities[equations.solutes])
    u0[layout.solutes] .= ln_m
    u0[layout.water] = log(start.water_mass)
    scale = balance_scale(equations, ln_m, start.water_mass, start.totals)
    # A component that starts as a trace and is produced later would keep a tiny scale:
    # the residual of its balance would be compared with an amount it no longer has. The
    # floor is the one of the absolute tolerances of the amounts.
    for n in 1:length(scale)-1
        scale[n] = max(scale[n], 1e-4 * start.water_mass)
    end
    aqueous_position = zeros(Int, size(equations.stoichiometry, 1))
    for (j, a) in enumerate(equations.solutes)
        aqueous_position[a] = j
    end

    return ReactorModel(system, equations, initial.temperature, initial.logk_source, solids,
        reactions, parameters, parameter_names, SolidSolution[p for p in solid_solutions], phase_reactions, feeds,
        outflow === nothing ? Outflow(0.0) : outflow,
        ReactorEvent[e for e in events], layout, u0, scale,
        Matrix(element_matrix(system.components, system.elements)'), collect(frozen),
        aqueous_position, rings, ring_of, copies)
end

# The same list of `solid => coefficient` with a solid replaced by another.
replaced(changes::Vector{Pair{Int,Float64}}, from::Int, to::Int) =
    Pair{Int,Float64}[(first(p) == from ? to : first(p)) => last(p) for p in changes]

# Solids and reactions of the age classes. For each solid of `cohorts`: one solid per
# class, of the same mineral, the same surface model and the same reference amount, absent
# at the start; and, for each reaction that consumes the solid, one copy per class, with
# the same law and the same parameters. Returns the solids and the reactions completed,
# the classes as `(solid, solids of its classes, window)`, and the copies of each reaction.
function age_class_solids(solids::Vector{SolidPhase}, reactions::Vector{KineticReaction}, cohorts, feeds, events)
    copies = [Int[] for _ in reactions]
    classes = Tuple{Int,Vector{Int},Float64}[]
    isempty(cohorts) && return solids, reactions, classes, copies
    solids, reactions = copy(solids), copy(reactions)
    fed = fed_solids(length(solids), feeds, events)
    allunique(first(cohort) for cohort in cohorts) || throw(ArgumentError(
        "age classes are given twice for the same solid"))
    for (name, ages) in cohorts
        s = solid_index(solids, name)
        solid = solids[s]
        context = "solid \"$(solid.name)\", age classes"
        fed[s] || throw(ArgumentError("$context: no feed and no addition brings this solid"))
        is_geometric(solid.surface) || throw(ArgumentError(
            "$context: they follow the size of the particles, and need a geometric surface model"))
        consumers = [j for (j, r) in enumerate(reactions) if any(p -> first(p) == s && last(p) < 0, r.solids)]
        for j in consumers
            law = reactions[j].law
            law isa BiomassSolidRate && law.solid == s && throw(ArgumentError(
                "$context: the law of reaction \"$(reactions[j].name)\" takes the amount of the solid as a whole"))
        end
        members = Int[]
        for k in 1:ages.count
            push!(solids, checked_solid("$(solid.name), age class $k", solid.elements, solid.molar_volume,
                solid.surface, 0.0; mineral = solid.mineral, reference = solid.reference))
            c = length(solids)
            push!(members, c)
            for j in consumers
                r = reactions[j]
                terms = [StoichiometryTerm(term.name, term.nominal, term.parameter, term.components,
                             replaced(term.solids, s, c)) for term in r.terms]
                push!(reactions, KineticReaction("$(r.name), age class $k", r.law, r.components,
                    replaced(r.solids, s, c), c, r.open_elements, r.reversible, r.reverse_law, r.phase, r.member, terms))
                push!(copies, Int[])
                push!(copies[j], length(reactions))
            end
        end
        push!(classes, (s, members, ages.window))
    end
    allunique(solid.name for solid in solids) || throw(ArgumentError(
        "a solid has the name of an age class (\"<solid>, age class <k>\")"))
    allunique(r.name for r in reactions) || throw(ArgumentError(
        "a reaction has the name of the copy of a reaction for an age class (\"<reaction>, age class <k>\")"))
    return solids, reactions, classes, copies
end

# Solids that hold the particles of solid `s`: the solid itself and, when it has age
# classes, its classes.
function solid_parts(model::ReactorModel, s::Int)
    k = model.ring_of[s]
    return k != 0 && model.rings[k].solid == s ? vcat(s, model.rings[k].classes) : [s]
end

# Amount (mol) of solid `s` in the state `u`, its age classes included.
solid_total(model::ReactorModel, u::AbstractVector, s::Int) =
    sum(u[model.layout.solid_amount[c]] for c in solid_parts(model, s))

# Solid that receives what a feed or an addition brings to solid `s`: the solid itself,
# or the class of its ring that receives at this time of the simulation.
function receiving_solid(model::ReactorModel, runtime, s::Int)
    k = model.ring_of[s]
    return k == 0 ? s : model.rings[k].classes[runtime.receiver[k]]
end

# Solids brought by the feeds and by the additions of solid.
function fed_solids(nsolid::Integer, feeds, events)
    fed = falses(nsolid)
    for feed in feeds, (s, _) in feed.solids
        fed[s] = true
    end
    for event in events
        event isa Addition || continue
        for (s, _) in event.solids
            fed[s] = true
        end
    end
    return fed
end

function check_fed_solids(solids::Vector{SolidPhase}, reactions, solid_solutions, feeds, events)
    brought = vcat([f.solids for f in feeds]..., [e.solids for e in events if e isa Addition]...)
    for (s, amount) in brought
        1 <= s <= length(solids) || throw(ArgumentError("a feed brings a solid of index $s, which does not exist"))
        amount >= 0 || throw(ArgumentError(
            "solid \"$(solids[s].name)\": a feed brings a solid, it does not take it"))
    end
    for (s, solid) in enumerate(solids)
        any(p -> first(p) == s, brought) || continue
        context = "solid \"$(solid.name)\", brought by a feed"
        solid.reference > 0 || throw(ArgumentError(
            "$context and absent at the start: give it a `reference` amount"))
        solid.surface isa ConstantSurface && throw(ArgumentError(
            "$context: a constant surface is that of the solid present at the start"))
        any(phase -> s in phase.members, solid_solutions) && throw(ArgumentError(
            "$context: the end member of a solid solution cannot be fed"))
        any(r -> r.reversible && any(p -> first(p) == s, r.solids), reactions) && throw(ArgumentError(
            "$context: a solid that precipitates cannot be fed"))
    end
    return nothing
end

function Base.show(io::IO, model::ReactorModel)
    print(io, "ReactorModel(", length(model.initial), " unknowns: ", model.layout.nc,
        " components, ", length(model.solids), " solids, ", length(model.reactions),
        " reactions, ", length(model.equations.solutes), " solutes)")
end

"""
    consumed_thickness(solid, amount, count)

Thickness consumed (m) at the surface of the particles of a geometric solid, deduced
from its `amount` (mol) and its relative number of particles.
"""
function consumed_thickness(solid::SolidPhase, amount, count)
    volume = max(amount, zero(amount)) / (count * solid.reference)
    return thickness(solid.surface, volume)
end

# Reactive surface (m2) of a solid. Negative amounts within the accuracy of the
# integration count as zero. A solid that no feed has brought yet holds no particle.
solid_area(solid::SolidPhase, amount, count) = _area(solid.surface, solid, amount, count)
function _area(surface::SurfaceModel, solid, amount, count)
    ForwardDiff.value(count) > 0 || return zero(amount) * zero(count)
    return count * solid.reference * solid.molar_volume *
           relative_area(surface, consumed_thickness(solid, amount, count))
end
_area(surface::ConstantSurface, solid, amount, count) = surface.specific_area * solid.initial + zero(amount)
_area(::NoSurface, solid, amount, count) = zero(amount)

# Mutable data of one simulation. `T` is the number type of the state: Float64, or a dual
# number when the simulation is differentiated.
mutable struct Runtime{T}
    active::Vector{Bool}          # reactions switched on
    onset::Vector{Float64}        # time at which each reaction started
    onset_ln_omega::Vector{Float64}   # ln of the saturation ratio of its solid at that time
    peak::Vector{Float64}         # largest amount reached by each solid
    frozen::Vector{Bool}          # components frozen
    masked::Vector{Bool}          # aqueous species that hold a frozen component
    held::Vector{T}               # ln m of each solute when it was frozen
    seed::Vector{Float64}         # seed amount of each solid solution
    phase_peak::Vector{Float64}   # largest total amount reached by each solid solution
    log::Vector{Any}
    receiver::Vector{Int}         # position, in each ring of age classes, of the class that receives
    filled::Vector{Bool}          # the class that receives holds particles
    spent::Vector{Bool}           # all the particles of the solid of the ring are consumed
    feed_rates::Vector{Float64}   # rate in force of each feed
    outflow_rate::Float64         # rate in force of the withdrawal
    repairs::Int                  # steps after which the species of a trace component were recomputed
end

"""
    set_rates!(runtime, model, t)

Set the rates in force of the feeds and of the withdrawal to those of the period that
starts at `t` or holds it.

The right-hand side of the reactor reads these rates, not the time. During a simulation
they are changed by an event at the date of each change: the step that ends at that date
is computed with the rates of the period that ends. Read from the time, the last
evaluations of that step, at its end, would see the rates of the next period, and the
error estimate of the solver would refuse every step that ends at the date until it is
short enough.
"""
function set_rates!(runtime::Runtime, model, t::Real)
    for (k, feed) in enumerate(model.feeds)
        runtime.feed_rates[k] = piecewise_rate(feed.times, feed.rates, t)
    end
    runtime.outflow_rate = piecewise_rate(model.outflow.times, model.outflow.rates, t)
    return runtime
end

struct Simulator{E,T,P<:AbstractVector}
    model::ReactorModel{E}
    runtime::Runtime{T}
    parameters::P                 # values of the parameters of the model
end

Simulator(model::ReactorModel, runtime::Runtime) = Simulator(model, runtime, model.parameters)

# Add `progress` moles of a reaction to a state or to its time derivative, with the
# stoichiometry at the values `parameters`.
function add_reaction!(du, model::ReactorModel, reaction::KineticReaction, parameters, progress)
    L = model.layout
    for c in 1:L.nc
        reaction.components[c] == 0 || (du[c] += reaction.components[c] * progress)
    end
    for (s, coefficient) in reaction.solids
        du[L.solid_amount[s]] += coefficient * progress
    end
    for (e, i) in enumerate(L.inputs)
        reaction.open_elements[e] == 0 || (du[i] += reaction.open_elements[e] * progress)
    end
    for term in reaction.terms
        shift = (parameters[term.parameter] - term.nominal) * progress
        for c in 1:L.nc
            term.components[c] == 0 || (du[c] += term.components[c] * shift)
        end
        for (s, coefficient) in term.solids
            du[L.solid_amount[s]] += coefficient * shift
        end
    end
    return du
end

# Flag the aqueous species that hold a frozen component.
function update_mask!(runtime::Runtime, model::ReactorModel)
    stoichiometry = model.equations.stoichiometry
    for a in axes(stoichiometry, 1)
        runtime.masked[a] = any(runtime.frozen[c] && stoichiometry[a, c] != 0
                                for c in axes(stoichiometry, 2))
    end
    return runtime
end

# Elements held by the reactor (solution and solids), in mol.
function reactor_elements(model::ReactorModel, u::AbstractVector)
    L = model.layout
    elements = model.component_elements * u[1:L.nc]
    for (s, solid) in enumerate(model.solids)
        elements = elements .+ u[L.solid_amount[s]] .* solid.elements
    end
    return elements
end

# A reaction that consumes a frozen component is stopped. A reversible reaction is only
# stopped in that direction: backwards it produces the component (a solid that
# redissolves in a solution where one of its components is absent).
blocked(reaction::KineticReaction, frozen::Vector{Bool}) =
    any(frozen[c] && reaction.components[c] < 0 for c in eachindex(frozen))
stopped(reaction::KineticReaction, frozen::Vector{Bool}, total) =
    blocked(reaction, frozen) && (!reaction.reversible || total > 0)

# Total rate (mol/time) of reaction `j` and its rate per unit of surface.
function reaction_rate(model::ReactorModel, runtime::Runtime, j::Int, u, ln_a, m, water, t)
    reaction = model.reactions[j]
    L = model.layout
    context = RateContext(ln_a, m, water, model.temperature, t, runtime.onset[j],
        view(u, L.solid_amount), view(u, 1:L.nc), runtime.onset_ln_omega[j])
    reaction.phase == 0 || return member_rate(model, runtime, reaction, context, u, ln_a)
    law = reaction.law
    value = law isa NucleationGrowthRate ? first(crystal_rates(law, context, crystal_state(L, reaction, u)...)) :
            rate(law, context)
    if reaction.reverse_law !== nothing
        law = reaction.law::PrecipitationLaw
        if ln_saturation(law.nu, law.ln_k, ln_a) < 0
            value = -rate(reaction.reverse_law, context)
        end
    end
    if reaction.carrier != 0
        s = reaction.carrier
        value *= solid_area(model.solids[s], u[L.solid_amount[s]], u[L.solid_count[s]])
    end
    return value
end

# Amount and number of crystals of the solid formed by a nucleation and growth reaction.
function crystal_state(L::StateLayout, reaction::KineticReaction, u)
    s = first(only(reaction.solids))
    return u[L.solid_amount[s]], u[L.solid_count[s]]
end

# Rate of formation of the crystals (number/time) of a nucleation and growth reaction.
function birth_rate(model::ReactorModel, runtime::Runtime, j::Int, u, ln_a, m, water, t)
    reaction = model.reactions[j]
    L = model.layout
    context = RateContext(ln_a, m, water, model.temperature, t, runtime.onset[j],
        view(u, L.solid_amount), view(u, 1:L.nc), runtime.onset_ln_omega[j])
    return last(crystal_rates(reaction.law::NucleationGrowthRate, context, crystal_state(L, reaction, u)...))
end

# Saturation ratios IAP_e / K_e of the pure end members of a phase.
phase_ratios(phase::SolidSolution, ln_a::AbstractVector) =
    [exp(ln_saturation(law.nu, law.ln_k, ln_a)) for law in phase.laws]

# Composition of phase `p` used by the rates (smoothed by the seed amount).
function phase_fractions(model::ReactorModel, runtime::Runtime, p::Int, u, ln_a)
    phase = model.phases[p]
    amounts = [u[model.layout.solid_amount[s]] for s in phase.members]
    return smoothed_composition(amounts, phase_ratios(phase, ln_a), runtime.seed[p])
end

# Rate (mol/time) of the reaction of an end member of a solid solution: the law of the
# end member weighted by its mole fraction, `x_e * r_e`. The solid grows with the
# composition of the nucleus when it appears and dissolves congruently, and the rate is
# smooth through the equilibrium. In growth the fraction is the smoothed one, so that an
# end member that is absent can start; in dissolution it is the fraction actually
# present, so that an exhausted end member stops instead of becoming negative.
function member_rate(model::ReactorModel, runtime::Runtime, reaction::KineticReaction,
    context::RateContext, u, ln_a)
    p, e = reaction.phase, reaction.member
    phase = model.phases[p]
    x = phase_fractions(model, runtime, p, u, ln_a)
    ln_activity = log(x[e]) + ln_activity_coefficient(phase.mixing, x, e, model.temperature)
    law = reaction.law
    law isa NucleationGrowthRate &&
        return crystal_member_rate(model, runtime, phase, law, context, u, ln_a, x[e], ln_activity, p, e)
    value = rate(law::PrecipitationRate, context, ln_activity)
    value < 0 || return x[e] * value
    total = runtime.seed[p] + zero(value)
    for s in phase.members
        total += max(u[model.layout.solid_amount[s]], zero(value))
    end
    return value * max(u[model.layout.solid_amount[phase.members[e]]], zero(value)) / total
end

# Number of crystals of a solid solution that nucleates and grows, and the volume (m3) of
# its end members.
function phase_crystals(model::ReactorModel, phase::SolidSolution, u)
    L = model.layout
    count = u[L.solid_count[first(phase.members)]]
    volume = zero(count)
    for s in phase.members
        volume += max(u[L.solid_amount[s]], zero(volume)) * model.solids[s].molar_volume
    end
    return count, volume
end

# Rate of formation of the crystals of a solid solution (number/time) on its total
# saturation, with the composition of the nuclei and the amount (mol) of one of them.
function phase_births(model::ReactorModel, phase::SolidSolution, ln_a, water)
    law = first(phase.laws)::NucleationGrowthRate
    ratios = phase_ratios(phase, ln_a)
    total = sum(ratios)
    births = nucleation_rate(law, log(total), model.temperature) * water
    fractions = ratios ./ total
    volume = sum(fractions[e] * model.solids[s].molar_volume for (e, s) in enumerate(phase.members))
    return births, fractions, π / 6 * law.nucleus_size^3 / volume
end

# Rate (mol/time) of an end member of a solid solution that nucleates and grows: its
# growth on the surface of the crystals of the phase, weighted by its mole fraction as
# with the other law, and its share of the nuclei.
function crystal_member_rate(model::ReactorModel, runtime::Runtime, phase::SolidSolution,
    law::NucleationGrowthRate, context::RateContext, u, ln_a, fraction, ln_activity, p::Int, e::Int)
    count, volume = phase_crystals(model, phase, u)
    drive = exp((ln_saturation(law.nu, law.ln_k, ln_a) - ln_activity) / law.ions) - 1
    k = arrhenius(law.growth, law.growth_energy, law.reference_temperature, context.temperature)
    births, fractions, nucleus = phase_births(model, phase, ln_a, context.water_mass)
    floor = count * π / 6 * law.nucleus_size^3
    held = ForwardDiff.value(drive) > 0 && ForwardDiff.value(volume) < ForwardDiff.value(floor) ? floor : volume
    # `crystal_surface` of one mole of a solid of molar volume `held`: the surface of the
    # crystals from their total volume.
    growth = ForwardDiff.value(held) > 0 ?
             k * crystal_surface(held, one(held), count) * signed_power(drive, law.order) : zero(held) * zero(drive)
    if ForwardDiff.value(growth) < 0
        total = runtime.seed[p] + zero(growth)
        for s in phase.members
            total += max(u[model.layout.solid_amount[s]], zero(growth))
        end
        return growth * max(u[model.layout.solid_amount[phase.members[e]]], zero(growth)) / total
    end
    return fraction * growth + fractions[e] * nucleus * births
end

"""
    production_rate(model, runtime, u, t, component) -> Float64

Rate (mol/time) at which the reactions and the feeds produce a component, counting only
the terms that produce it. Used to decide when a frozen component is released.
"""
function production_rate(model::ReactorModel, runtime::Runtime, u::AbstractVector{<:Real},
    t::Real, component::Int)
    L = model.layout
    m, ln_a = solution_state(model.equations, view(u, L.solutes), runtime.masked)
    water = exp(u[L.water])
    total = 0.0
    for (j, reaction) in enumerate(model.reactions)
        (runtime.active[j] && reaction.components[component] != 0) || continue
        (blocked(reaction, runtime.frozen) && !reaction.reversible) && continue
        value = reaction_rate(model, runtime, j, u, ln_a, m, water, t)
        stopped(reaction, runtime.frozen, value) && continue
        total += max(reaction.components[component] * value, 0.0)
    end
    for (k, feed) in enumerate(model.feeds)
        total += max(runtime.feed_rates[k] * feed.composition[component], 0.0)
    end
    return total
end

# A trial step of the solver can send the logarithm of a molality far outside any physical
# value, mostly just after a component present as a trace is released: exponentials
# overflow, the rates are not finite, and the solver stops ("Unstable") instead of
# rejecting the step, because a non-finite error estimate breaks its step control. Two
# guards keep the right-hand side finite there: the logarithms are clamped beyond this
# bound (exp(30) = 1e13 mol/kg), and what is still not finite is replaced by a large
# number, as is everything when a rate law refuses its arguments (`DomainError`). The
# error estimate is then finite and huge, and the step is rejected.
const LOG_BOUND = 30.0
const REJECTED_VALUE = 1e30
bounded_logarithms(ln_m::AbstractVector) =
    all(x -> x <= LOG_BOUND, ln_m) ? ln_m : [min(x, LOG_BOUND) for x in ln_m]

"""
    reactor_rhs!(du, u, simulator, t)

Right-hand side of the reactor model, `M * du/dt = f(u, t)`: differential equations of
the totals, the solids, the extents and the inputs, then the residual of the speciation
equations (rows of the mass matrix equal to zero). The rates of the feeds and of the
withdrawal are those that the runtime of the simulator holds, not those of the time `t`. At a state where it is not finite, or
where a rate law refuses its arguments, it returns large finite values, so that the
solver rejects the step.
"""
function reactor_rhs!(du, u, simulator::Simulator, t)
    try
        reactor_equations!(du, u, simulator, t)
    catch failure
        # A fractional power of a negative total, at a state no accepted step can reach.
        failure isa DomainError || rethrow()
        fill!(du, convert(eltype(du), REJECTED_VALUE))
    end
    for i in eachindex(du)
        isfinite(du[i]) || (du[i] = convert(eltype(du), REJECTED_VALUE))
    end
    return du
end

"""
    equation_weights(model) -> Vector{Float64}

Weight of each differential equation of the reactor in the system given to the solver:
one, except for the equations that are not written in moles. The two equations written
in the unit of a biomass that is a state of the model (its growth and the extent of its
growth) are weighted by the inverse of its yield. The equation of the number of crystals
of a solid that nucleates and grows ([`NucleationGrowthRate`](@ref)) is weighted by the
amount of a crystal of the reference size of its law: it is then in mol of such crystals. A biomass counted in cells gives these two rows entries 1e11 times those of the
balances in moles: the linear systems of the solver then take their pivots on them, and
the element balances drift by rounding (1e-10 mol on an element held at 5e-3 mol, for
1e-17 with the biomass counted in units of 1e11 cells). Divided by the yield, the two
equations are in moles of substrate, like the others. The weights are the diagonal of the
mass matrix and multiply the right-hand side: the solution of the system is unchanged.
"""
function equation_weights(model::ReactorModel)
    L = model.layout
    weights = ones(L.differential)
    for (j, reaction) in enumerate(model.reactions)
        law = reaction.law
        if law isa NucleationGrowthRate && reaction.member <= 1
            weights[L.solid_count[first(only(reaction.solids))]] = crystal_amount(law, law.reference_size)
        end
        law isa BiomassGrowthRate || continue
        weights[L.solid_amount[law.biomass]] = weights[L.extents[j]] = 1 / law.kinetics.yield
    end
    return weights
end

# Right-hand side of the reactor with its differential equations weighted.
struct WeightedEquations
    weights::Vector{Float64}
end

function (equations::WeightedEquations)(du, u, simulator::Simulator, t)
    reactor_rhs!(du, u, simulator, t)
    for (i, weight) in enumerate(equations.weights)
        weight == 1 || (du[i] *= weight)
    end
    return du
end

function reactor_equations!(du, u, simulator::Simulator, t)
    model = simulator.model
    runtime = simulator.runtime
    L = model.layout
    nc = L.nc
    ln_m = bounded_logarithms(view(u, L.solutes))
    water = exp(clamp(u[L.water], -LOG_BOUND, LOG_BOUND))
    frozen = runtime.frozen
    any_frozen = any(frozen)
    m, ln_a = solution_state(model.equations, ln_m, any_frozen ? runtime.masked : nothing)
    for i in 1:L.differential
        du[i] = zero(eltype(du))
    end

    for (j, reaction) in enumerate(model.reactions)
        runtime.active[j] || continue
        (any_frozen && blocked(reaction, frozen) && !reaction.reversible) && continue
        total = reaction_rate(model, runtime, j, u, ln_a, m, water, t)
        (any_frozen && stopped(reaction, frozen, total)) && continue
        add_reaction!(du, model, reaction, simulator.parameters, total)
        du[L.extents[j]] = total
        if reaction.law isa NucleationGrowthRate
            if reaction.phase == 0
                du[L.solid_count[first(only(reaction.solids))]] += birth_rate(model, runtime, j, u, ln_a, m, water, t)
            elseif reaction.member == 1
                phase = model.phases[reaction.phase]
                du[L.solid_count[first(phase.members)]] += first(phase_births(model, phase, ln_a, water))
            end
        end
    end

    for (k, feed) in enumerate(model.feeds)
        flow = runtime.feed_rates[k]
        flow == 0 && continue
        for c in 1:nc
            du[c] += flow * feed.composition[c]
        end
        brought = model.component_elements * feed.composition
        for (e, i) in enumerate(L.inputs)
            du[i] += flow * brought[e]
        end
        # Intact particles: the amount and the number of particles rise together.
        for (s, amount) in feed.solids
            solid = model.solids[s]
            # The solid itself, or the age class that receives.
            r = receiving_solid(model, runtime, s)
            du[L.solid_amount[r]] += flow * amount
            du[L.solid_count[r]] += flow * amount / solid.reference
            for (e, i) in enumerate(L.inputs)
                du[i] += flow * amount * solid.elements[e]
            end
        end
    end

    out = runtime.outflow_rate
    if out != 0
        for c in 1:nc
            frozen[c] && continue                # the trace of a frozen component stays
            du[c] -= out * u[c]
            for (e, i) in enumerate(L.inputs)
                du[i] -= out * model.component_elements[e, c] * u[c]
            end
        end
        for (s, solid) in enumerate(model.solids)
            du[L.solid_amount[s]] -= out * u[L.solid_amount[s]]
            du[L.solid_count[s]] -= out * u[L.solid_count[s]]
            for (e, i) in enumerate(L.inputs)
                du[i] -= out * solid.elements[e] * u[L.solid_amount[s]]
            end
        end
        # The particles consumed are counted as if they left with the suspension.
        for ring in model.rings
            du[ring.consumed] -= out * u[ring.consumed]
        end
    end

    # A frozen component keeps its total, except for what produces it: nothing is lost
    # between the moment a reaction starts to produce it and its release.
    for c in 1:nc
        frozen[c] && (du[c] = max(du[c], zero(eltype(du))))
    end

    residual = any_frozen ?
               speciation_residual(model.equations, ln_m, water, view(u, 1:nc), model.scale;
        masked = runtime.masked, held = runtime.held) :
               speciation_residual(model.equations, ln_m, water, view(u, 1:nc), model.scale)
    for (k, i) in enumerate(L.differential+1:length(u))
        du[i] = residual[k]
    end
    return du
end
