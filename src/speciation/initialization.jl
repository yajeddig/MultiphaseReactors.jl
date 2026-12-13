# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Definition of an initial solution: reagents given by their formula, totals per
# component, electroneutrality, pH adjustment.

"""
    parse_formula(formula) -> Vector{Pair{String,Float64}}

Elemental composition of a neutral chemical formula such as `"H2SO4"`, `"Fe2(SO4)3"`,
`"Fe0.985Co0.015S2"` or `"CaSO4:2H2O"`. Supports parentheses, decimal coefficients and
hydrates written with `:`. Charged formulas are refused.
"""
function parse_formula(formula::AbstractString)
    text = replace(strip(formula), " " => "")
    isempty(text) && throw(ArgumentError("empty chemical formula"))
    any(c -> c in "+-", text) && throw(ArgumentError(
        "\"$formula\": charged formulas are not supported, give a neutral reagent"))
    composition = Dict{String,Float64}()
    for part in split(text, ':')
        isempty(part) && throw(ArgumentError("invalid chemical formula \"$formula\""))
        # Leading multiplier of a hydrate part, as in ":2H2O".
        match_result = match(r"^(\d+\.?\d*)(.*)$", part)
        multiplier = 1.0
        body = String(part)
        if match_result !== nothing
            multiplier = parse(Float64, match_result.captures[1])
            body = String(match_result.captures[2])
        end
        group, position = parse_group(body, 1, formula)
        position > lastindex(body) || throw(ArgumentError(
            "invalid chemical formula \"$formula\""))
        for (element, count) in group
            composition[element] = get(composition, element, 0.0) + multiplier * count
        end
    end
    return sort!(collect(composition))
end

function parse_number(text::String, position::Int)
    stop = position
    while stop <= lastindex(text) && (isdigit(text[stop]) || text[stop] == '.')
        stop += 1
    end
    stop == position && return 1.0, position
    return parse(Float64, text[position:stop-1]), stop
end

# Parse up to the closing parenthesis (or the end): returns the composition and the
# position after the group.
function parse_group(text::String, position::Int, formula)
    composition = Dict{String,Float64}()
    while position <= lastindex(text)
        character = text[position]
        if character == '('
            inner, position = parse_group(text, position + 1, formula)
            (position <= lastindex(text) && text[position] == ')') || throw(ArgumentError(
                "unbalanced parentheses in \"$formula\""))
            count, position = parse_number(text, position + 1)
            for (element, n) in inner
                composition[element] = get(composition, element, 0.0) + count * n
            end
        elseif character == ')'
            return composition, position
        elseif isuppercase(character)
            stop = position + 1
            while stop <= lastindex(text) && islowercase(text[stop])
                stop += 1
            end
            element = text[position:stop-1]
            count, position = parse_number(text, stop)
            composition[element] = get(composition, element, 0.0) + count
        else
            throw(ArgumentError("invalid character '$character' in \"$formula\""))
        end
    end
    return composition, position
end

"""
    formula_components(system, formula) -> Vector{Float64}

Amount of each component of `system` brought by one mole of a neutral compound given by
its formula. The decomposition conserves the elements and the charge:
`formula_components(system, "FeSO4")` is one `Fe+2` and one `SO4-2`.

Throws an error when the formula cannot be formed from the components, or when the
decomposition is not unique.
"""
function formula_components(system::ChemicalSystem, formula::AbstractString)
    composition = parse_formula(formula)
    for (element, _) in composition
        element in system.elements || throw(ArgumentError(
            "\"$formula\": element \"$element\" is not in the chemical system"))
    end
    target = zeros(length(system.elements))
    for (element, count) in composition
        target[findfirst(==(element), system.elements)] = count
    end
    return components_from_elements(system, target; label = "\"$formula\"")
end

"""
    components_from_elements(system, elements; label = "the compound") -> Vector{Float64}

Amount of each component that holds the given amount of each element (order of
`system.elements`) with a zero net charge. This is the decomposition used for neutral
compounds and for the stoichiometry of kinetic reactions. Throws an error when it does
not exist or is not unique.
"""
function components_from_elements(system::ChemicalSystem, elements::AbstractVector{<:Real};
    label::AbstractString = "the compound", unique_hint::AbstractString = "give totals per component instead")
    balance = [element_matrix(system.components, system.elements)'; charges(system.components)']
    target = [Float64.(elements); 0.0]
    rank(balance) == length(system.components) || throw(ArgumentError(
        "$label: the decomposition into components is not unique for this " *
        "chemical system, $unique_hint"))
    amounts = balance \ target
    maximum(abs, balance * amounts - target) < 1e-8 || throw(ArgumentError(
        "$label cannot be formed from the components of the system"))
    return clean_stoichiometry!(reshape(amounts, :, 1))[:, 1]
end

"""
    total_charge(system, totals)

Electric charge carried by the totals of the components, in mol of charge. Reactions
conserve the charge, so this is the charge of the solution.
"""
total_charge(system::ChemicalSystem, totals::AbstractVector{<:Real}) =
    sum(charges(system.components) .* totals)

"""
    SolutionRecipe

Definition of an initial solution, read from the `solution` section of a configuration
file (see [`load_config`](@ref)) or built by [`solution_recipe`](@ref).

- `water_mass`: kg of solvent.
- `totals`: mol of each component per kg of solvent (the solvent entry is unused).
- `target_pH`: pH to reach (`NaN` for none).
- `reagent_name`, `reagent`: formula of the reagent used to reach the pH and its
  decomposition into components.
"""
struct SolutionRecipe
    water_mass::Float64
    totals::Vector{Float64}
    target_pH::Float64
    reagent_name::String
    reagent::Vector{Float64}
end

"""
    solution_recipe(system; water_mass = 1.0, totals = Dict(), recipe = Dict(),
                    charge_balance = nothing, pH = nothing, adjust_with = nothing)

Build a [`SolutionRecipe`](@ref).

- `totals`: `component name => mol/kg of water`.
- `recipe`: `formula of a neutral compound => mol/kg of water`, decomposed into
  components by [`formula_components`](@ref). Both forms can be combined.
- The totals must be electrically neutral. If they are not, an error is thrown, unless
  `charge_balance` names a charged component whose total is adjusted to restore
  neutrality.
- `pH` and `adjust_with`: target pH and formula of the neutral reagent (an acid or a
  base) added to reach it.
"""
function solution_recipe(system::ChemicalSystem; water_mass::Real = 1.0,
    totals::AbstractDict = Dict{String,Float64}(),
    recipe::AbstractDict = Dict{String,Float64}(),
    charge_balance::Union{Nothing,AbstractString} = nothing,
    pH::Union{Nothing,Real} = nothing,
    adjust_with::Union{Nothing,AbstractString} = nothing)

    water_mass > 0 || throw(ArgumentError("the mass of water must be positive"))
    names = species_names(system.components)
    amounts = zeros(length(names))
    for (name, value) in totals
        i = findfirst(==(string(name)), names)
        i === nothing && throw(ArgumentError(
            "solution totals: \"$name\" is not a component of the system"))
        system.solvent == i && throw(ArgumentError(
            "solution totals: the solvent is set by `water_mass`, not by a total"))
        amounts[i] += Float64(value)
    end
    for (formula, value) in recipe
        amounts .+= Float64(value) .* formula_components(system, string(formula))
    end
    system.solvent == 0 || (amounts[system.solvent] = 0.0)

    z = charges(system.components)
    charge = sum(z .* amounts)
    magnitude = sum(abs.(z .* amounts))
    if abs(charge) > 1e-9 * max(magnitude, 1e-30)
        charge_balance === nothing && throw(ArgumentError(
            "the solution is not electrically neutral: charge $(charge) mol/kg of water. " *
            "Correct the totals or name a component with `charge_balance`"))
        i = findfirst(==(charge_balance), names)
        (i === nothing || z[i] == 0) && throw(ArgumentError(
            "charge_balance: \"$charge_balance\" must be a charged component"))
        amounts[i] -= charge / z[i]
    elseif charge_balance !== nothing && charge_balance ∉ names
        throw(ArgumentError("charge_balance: \"$charge_balance\" is not a component"))
    end

    (pH === nothing) == (adjust_with === nothing) || throw(ArgumentError(
        "`pH` needs a neutral reagent (`adjust_with`), and conversely"))
    reagent = adjust_with === nothing ? zeros(length(names)) :
              formula_components(system, adjust_with)
    return SolutionRecipe(Float64(water_mass), amounts, pH === nothing ? NaN : Float64(pH),
        adjust_with === nothing ? "" : String(adjust_with), reagent)
end

"""
    SpeciationProblem(system, model, recipe::SolutionRecipe; temperature = 298.15,
                      logk_source = :polynomial)

Speciation problem of an initial solution defined by a [`SolutionRecipe`](@ref).
"""
function SpeciationProblem(system::ChemicalSystem, model::ActivityModel,
    recipe::SolutionRecipe; temperature::Real = 298.15, logk_source::Symbol = :polynomial)
    has_target = !isnan(recipe.target_pH)
    return SpeciationProblem(system, model, recipe.totals .* recipe.water_mass;
        temperature, logk_source, water_mass = recipe.water_mass,
        pH = has_target ? recipe.target_pH : nothing,
        reagent = has_target ? recipe.reagent : nothing)
end
