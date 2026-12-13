# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    LogKOverride

Record of an equilibrium constant replaced by the user.

- `name`, `kind`: species and its kind (`:secondary`, `:mineral` or `:gas`).
- `value`: `log10 K` imposed at `temperature` (kelvin), for the dissociation reaction
  written with the components of the system.
- `database_value`: value of the database at the same temperature, kept for sensitivity
  analyses.
- `source`: where the value comes from. Free text: a reference, or the description of a
  derived value (for example "anchored on Jarosite(K) Thermoddem + offset from ...").
- `mode`: `:shift`, `:relative_to` or `:value` (see [`override_logk`](@ref)).
- `reference`: name of the reference species in mode `:relative_to`, `""` otherwise.
"""
struct LogKOverride
    name::String
    kind::Symbol
    value::Float64
    temperature::Float64
    database_value::Float64
    source::String
    mode::Symbol
    reference::String
end

shift(k::LogK, offset::Real) = LogK(
    LogKPolynomial(k.polynomial.a + offset, k.polynomial.b, k.polynomial.c,
        k.polynomial.d, k.polynomial.e),
    LogKTable(k.table.temperatures, k.table.values .+ offset))

const LN10 = log(10)

# log K(T) of a constant given at one temperature with an enthalpy of reaction
# (van 't Hoff equation), as a polynomial in the form of the database: a + c / T.
function van_t_hoff(value::Real, temperature::Real, delta_h::Real)
    slope = -delta_h / (GAS_CONSTANT * LN10)
    return LogKPolynomial(value - slope / temperature, 0.0, slope, 0.0, 0.0)
end

# Tabulated values of a polynomial on the temperature grid of another constant.
tabulate(polynomial::LogKPolynomial, like::LogKTable) =
    LogKTable(like.temperatures, [logk(polynomial, T) for T in like.temperatures])

function find_constant(system::ChemicalSystem, name::AbstractString,
    kind::Union{Nothing,Symbol}, label::AbstractString)
    blocks = (secondary = (system.secondary, system.logk_secondary),
        mineral = (system.minerals, system.logk_minerals),
        gas = (system.gases, system.logk_gases))
    found = [k for k in keys(blocks) if any(s -> s.name == name, blocks[k][1])]
    kind === nothing || kind in keys(blocks) || throw(ArgumentError(
        "log K override: kind must be :secondary, :mineral or :gas"))
    kind === nothing || (found = filter(==(kind), found))
    isempty(found) && throw(ArgumentError(
        "log K override: $label \"$name\" is not a secondary species, mineral or gas of the system"))
    length(found) > 1 && throw(ArgumentError(
        "log K override: \"$name\" is ambiguous ($(found)), give its kind"))
    selected = only(found)
    return selected, findfirst(s -> s.name == name, blocks[selected][1]), blocks
end

"""
    override_logk(system, name, value; source, temperature = 298.15, kind = nothing,
                  relative_to = nothing, delta_h = nothing, absolute = false)
        -> (system, override)

Replace the equilibrium constant of a secondary species, a mineral or a gas of the
system. Returns the new [`ChemicalSystem`](@ref) and a [`LogKOverride`](@ref).
`value` is `log10 K` at `temperature` for the reaction as the system writes it
(dissociation into the current components).

| Mode | Call | `log K(T)` |
|---|---|---|
| `shift` (default) | `override_logk(system, name, value; source)` | curve of the database shifted by a constant, so that it takes `value` at `temperature` |
| `relative_to` | `...; relative_to = "Reference"` | curve of the reference shifted by a constant: both share the same temperature dependence |
| `value` | `...; absolute = true, delta_h = ΔH` | `value` at `temperature`, with the van 't Hoff equation if an enthalpy of reaction `delta_h` (J/mol) is given, constant otherwise |

`shift` trusts the temperature dependence of the database for that species.
`relative_to` is meant for the end members of a solid solution anchored on one of them:
the differences between end members then stay constant with temperature. The reference
must be of the same kind and must not itself be defined relative to `name`.

`source` is required. `kind` is needed only when the name designates both an aqueous
species and a mineral.

`value` is the constant of the dissociation as the system stores it; use
[`reaction_constant`](@ref) to convert a constant given for an explicit reaction.
"""
function override_logk(system::ChemicalSystem, name::AbstractString, value::Real;
    source::AbstractString, temperature::Real = 298.15,
    kind::Union{Nothing,Symbol} = nothing,
    relative_to::Union{Nothing,AbstractString} = nothing,
    delta_h::Union{Nothing,Real} = nothing, absolute::Bool = false)
    isempty(strip(source)) && throw(ArgumentError(
        "log K override of \"$name\": a source is required"))
    relative_to === nothing || !absolute || throw(ArgumentError(
        "log K override of \"$name\": `relative_to` and `absolute` are exclusive"))
    delta_h === nothing || absolute || throw(ArgumentError(
        "log K override of \"$name\": `delta_h` goes with `absolute = true`"))
    selected, i, blocks = find_constant(system, name, kind, "")
    species, logks = blocks[selected]
    database_value = logk(logks[i], temperature)
    replaced = copy(logks)
    mode = :shift
    if relative_to !== nothing
        relative_to == name && throw(ArgumentError(
            "log K override of \"$name\": circular reference to itself"))
        _, r, _ = find_constant(system, relative_to, selected, "the reference")
        replaced[i] = shift(logks[r], value - logk(logks[r], temperature))
        mode = :relative_to
    elseif absolute
        polynomial = delta_h === nothing ? LogKPolynomial(value, 0.0, 0.0, 0.0, 0.0) :
                     van_t_hoff(value, temperature, delta_h)
        replaced[i] = LogK(polynomial, tabulate(polynomial, logks[i].table))
        mode = :value
    else
        replaced[i] = shift(logks[i], value - database_value)
    end
    pick(k) = k == selected ? replaced : blocks[k][2]
    new_system = ChemicalSystem(system.components, system.secondary, system.minerals,
        system.gases, system.elements, system.nu_secondary, system.nu_minerals,
        system.nu_gases, pick(:secondary), pick(:mineral), pick(:gas), system.solvent)
    return new_system, LogKOverride(String(name), selected, Float64(value),
        Float64(temperature), database_value, String(strip(source)), mode,
        relative_to === nothing ? "" : String(relative_to))
end

"""
    apply_overrides(system, entries) -> (system, overrides)

Apply several overrides given as named tuples or dictionaries of keyword arguments of
[`override_logk`](@ref) plus `name` and `value`. References are resolved first: an
override `relative_to` a species that is itself overridden uses the overridden curve.
Circular references are refused.
"""
function apply_overrides(system::ChemicalSystem, entries::AbstractVector)
    names = [String(e.name) for e in entries]
    allunique(names) || throw(ArgumentError("log K override: a species is listed twice"))
    reference(e) = get(e, :relative_to, nothing)
    remaining = collect(eachindex(entries))
    done = String[]
    records = Vector{LogKOverride}(undef, length(entries))
    while !isempty(remaining)
        ready = [i for i in remaining
                 if reference(entries[i]) === nothing || reference(entries[i]) ∉ names ||
                    reference(entries[i]) in done]
        isempty(ready) && throw(ArgumentError("log K override: circular references between " *
                                              join(names[remaining], ", ")))
        for i in ready
            entry = entries[i]
            options = (; (k => v for (k, v) in pairs(entry) if k ∉ (:name, :value))...)
            system, records[i] = override_logk(system, names[i], entry.value; options...)
            push!(done, names[i])
        end
        setdiff!(remaining, ready)
    end
    return system, records
end


"""
    parse_equation(text) -> Vector{Pair{String,Float64}}

Terms of a reaction written as `"Fe+3 + 2 SO4-2 = Fe(SO4)2-"`: species names with their
coefficients, negative on the left of ` = ` and positive on the right. Terms are
separated by ` + ` and a coefficient is separated from its species by a space; names
contain no space.
"""
function parse_equation(text::AbstractString)
    sides = split(text, " = ")
    length(sides) == 2 || throw(ArgumentError(
        "reaction \"$text\": expected one \" = \" between reactants and products"))
    terms = Dict{String,Float64}()
    order = String[]
    for (sign, side) in ((-1.0, sides[1]), (1.0, sides[2]))
        for term in split(strip(side), " + ")
            parts = split(strip(term))
            coefficient, name = if length(parts) == 1
                1.0, String(parts[1])
            elseif length(parts) == 2
                value = tryparse(Float64, parts[1])
                value === nothing && throw(ArgumentError(
                    "reaction \"$text\": \"$(parts[1])\" is not a coefficient"))
                value, String(parts[2])
            else
                throw(ArgumentError("reaction \"$text\": cannot read the term \"$term\""))
            end
            haskey(terms, name) || push!(order, name)
            terms[name] = get(terms, name, 0.0) + sign * coefficient
        end
    end
    return [name => terms[name] for name in order if terms[name] != 0]
end

# Enthalpy (J/mol) of the reaction whose constant is stored, from the slope of log K(T).
reaction_enthalpy(k::LogK, T::Real; source::Symbol = :polynomial) =
    GAS_CONSTANT * T^2 * LN10 * (logk(k, T + 0.5; source) - logk(k, T - 0.5; source))

"""
    reaction_constant(system, name, equation, log_k; temperature = 298.15,
                      delta_h = nothing, logk_source = :polynomial)
        -> (nu, value, enthalpy)

Convert a constant given for an explicit reaction to the convention of the system. The
`equation` contains the species `name` (an aqueous species, or a mineral or gas of the
system), components, and possibly secondary species of the system, which are replaced
by their own reactions with the constants of the system at `temperature`. Returns the
stoichiometry of `name` in components, the `log10 K` of its dissociation as the system
stores it, and the corresponding enthalpy (`nothing` if `delta_h`, in J/mol for the
equation as written, is not given).
"""
function reaction_constant(system::ChemicalSystem, name::AbstractString, equation::AbstractString,
    log_k::Real; temperature::Real = 298.15, delta_h::Union{Nothing,Real} = nothing,
    logk_source::Symbol = :polynomial)
    terms = parse_equation(equation)
    components = species_names(system.components)
    secondary = species_names(system.secondary)
    position = findfirst(t -> first(t) == name, terms)
    position === nothing && throw(ArgumentError(
        "reaction \"$equation\": the species \"$name\" does not appear in it"))
    target = last(terms[position])
    mu = zeros(length(components))
    value = Float64(log_k)
    enthalpy = delta_h === nothing ? nothing : Float64(delta_h)
    for (species, coefficient) in terms
        species == name && continue
        c = findfirst(==(species), components)
        if c !== nothing
            mu[c] += coefficient
            continue
        end
        j = findfirst(==(species), secondary)
        j === nothing && throw(ArgumentError(
            "reaction \"$equation\": \"$species\" is neither a component nor a secondary species of the system"))
        mu .+= coefficient .* system.nu_secondary[j, :]
        value += coefficient * logk(system.logk_secondary[j], temperature; source = logk_source)
        enthalpy === nothing || (enthalpy += coefficient *
                                             reaction_enthalpy(system.logk_secondary[j], temperature; source = logk_source))
    end
    nu = -mu ./ target
    return nu, -value / target, enthalpy === nothing ? nothing : -enthalpy / target
end

# Stoichiometry in components stored by the system for an existing species.
function stored_stoichiometry(system::ChemicalSystem, name::AbstractString, kind::Union{Nothing,Symbol})
    selected, i, _ = find_constant(system, name, kind, "")
    matrix = selected == :secondary ? system.nu_secondary : selected == :mineral ? system.nu_minerals : system.nu_gases
    return matrix[i, :]
end


"""
    add_species(system, name, reaction, log_k; source, delta_h = 0.0, temperature = 298.15,
                ion_size = 4.0) -> ChemicalSystem

System with one more aqueous species, absent from the database. `reaction` is its
formation reaction from the components of the system (`component => coefficient`) and
`log_k` the constant of that formation at `temperature` (kelvin), as in the PHREEQC
databases: `add_species(system, "Fe(SO4)2-", ["Fe+3" => 1, "SO4-2" => 2], 5.38; ...)`.
`delta_h` is the enthalpy of the formation reaction in J/mol (van 't Hoff equation;
zero means a constant independent of the temperature). The charge, the elements and the
molar mass follow from the reaction. `ion_size` (angstrom) is the parameter of the
activity model. `source` is required.
"""
function add_species(system::ChemicalSystem, name::AbstractString, equation::AbstractString, log_k::Real;
    source::AbstractString, delta_h::Real = 0.0, temperature::Real = 298.15, ion_size::Real = 4.0,
    logk_source::Symbol = :polynomial)
    isempty(strip(source)) && throw(ArgumentError("extra species \"$name\": a source is required"))
    any(s -> s.name == name, aqueous_species(system)) && throw(ArgumentError(
        "extra species \"$name\" is already in the chemical system: use a log K override"))
    nu, value, enthalpy = reaction_constant(system, name, equation, log_k; temperature, delta_h, logk_source)
    return insert_species(system, name, nu, value, enthalpy, temperature, ion_size)
end

function add_species(system::ChemicalSystem, name::AbstractString, reaction, log_k::Real;
    source::AbstractString, delta_h::Real = 0.0, temperature::Real = 298.15, ion_size::Real = 4.0)
    isempty(strip(source)) && throw(ArgumentError("extra species \"$name\": a source is required"))
    names = species_names(system.components)
    any(s -> s.name == name, aqueous_species(system)) && throw(ArgumentError(
        "extra species \"$name\" is already in the chemical system: use a log K override"))
    @warn "extra species \"$name\": a reaction given as a list of components is read as its formation; write it explicitly, \"A + 2 B = $name\""
    nu = zeros(length(names))
    for (component, coefficient) in reaction
        c = findfirst(==(string(component)), names)
        c === nothing && throw(ArgumentError(
            "extra species \"$name\": \"$component\" is not a component of the system"))
        nu[c] = coefficient
    end
    any(!=(0), nu) || throw(ArgumentError("extra species \"$name\": empty reaction"))
    return insert_species(system, name, nu, -Float64(log_k), -Float64(delta_h), temperature, ion_size)
end

# Add an aqueous species given by its stoichiometry in components and the constant and
# enthalpy of its dissociation, as the system stores them.
function insert_species(system::ChemicalSystem, name::AbstractString, nu::Vector{Float64}, value::Real,
    enthalpy::Real, temperature::Real, ion_size::Real)
    components = system.components
    charge = sum(nu .* charges(components))
    isinteger(round(charge; digits = 9)) || throw(ArgumentError(
        "extra species \"$name\": its charge ($charge) is not an integer"))
    amounts = element_matrix(components, system.elements)' * nu
    elements = [element => amount for (element, amount) in zip(system.elements, amounts) if abs(amount) > 1e-12]
    mass = sum(nu[c] * components[c].molar_mass for c in eachindex(nu))
    species = Species(String(name), String(name), round(Int, charge), mass, NaN, Float64(ion_size), elements)
    polynomial = van_t_hoff(value, temperature, enthalpy)
    like = isempty(system.logk_secondary) ? LogKTable([Float64(temperature)], [-Float64(log_k)]) :
           tabulate(polynomial, first(system.logk_secondary).table)
    return ChemicalSystem(system.components, vcat(system.secondary, species), system.minerals,
        system.gases, system.elements, vcat(system.nu_secondary, nu'), system.nu_minerals,
        system.nu_gases, vcat(system.logk_secondary, LogK(polynomial, like)), system.logk_minerals,
        system.logk_gases, system.solvent)
end
