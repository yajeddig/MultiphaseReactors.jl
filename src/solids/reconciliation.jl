# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Reconciliation of a mineralogy (masses of minerals, as an automated mineralogy gives
# them) with a chemical analysis of the same material, by weighted least squares with
# positive masses.

"""
    MineralReconciliation

Result of [`reconcile_mineralogy`](@ref).

- `minerals`, `prior`, `mass`: names, masses given (`NaN` for a mineral without prior)
  and reconciled masses, in the unit of the analysis per unit of material.
- `deviation`: `mass / prior - 1`.
- `elements`, `measured`, `sd`, `computed`: analysed quantities, their standard
  deviations and what the reconciled masses give.
- `residual`: `(computed - measured) / sd`.
- `prior_computed`: what the masses given, as they are, give for each analysed quantity.
- `prior_sd`: relative standard deviation of the masses given.
"""
struct MineralReconciliation
    minerals::Vector{String}
    prior::Vector{Float64}
    mass::Vector{Float64}
    deviation::Vector{Float64}
    elements::Vector{String}
    measured::Vector{Float64}
    sd::Vector{Float64}
    computed::Vector{Float64}
    residual::Vector{Float64}
    prior_computed::Vector{Float64}
    prior_sd::Float64
end

# Least squares with non-negative unknowns (Lawson and Hanson, 1974, Solving Least Squares
# Problems; reprinted by SIAM in 1995, doi 10.1137/1.9781611971217): min |A x - b|, x >= 0.
function nonnegative_least_squares(A::AbstractMatrix{<:Real}, b::AbstractVector{<:Real}; maxiters::Integer = 30 * size(A, 2))
    n = size(A, 2)
    x = zeros(n)
    passive = falses(n)
    gradient = A' * (b - A * x)
    tolerance = 1e-10 * max(maximum(abs, gradient; init = 0.0), 1.0)
    for _ in 1:maxiters
        candidates = [j for j in 1:n if !passive[j] && gradient[j] > tolerance]
        isempty(candidates) && break
        passive[candidates[argmax(gradient[candidates])]] = true
        while true
            set = findall(passive)
            trial = zeros(n)
            trial[set] = A[:, set] \ b
            if all(>(0), trial[set])
                x = trial
                break
            end
            # Step towards the trial as far as the unknowns stay positive.
            alpha = minimum(x[j] / (x[j] - trial[j]) for j in set if trial[j] <= 0)
            x .+= alpha .* (trial .- x)
            for j in set
                x[j] <= 1e-14 && (x[j] = 0.0; passive[j] = false)
            end
        end
        gradient = A' * (b - A * x)
    end
    return x
end

"""
    reconcile_mineralogy(minerals, composition, prior, elements, measured, sd;
                         prior_sd = 0.3) -> MineralReconciliation

Masses of the `minerals` that best agree with the masses `prior` (an automated
mineralogy) and with a chemical analysis: `measured[e]`, with standard deviation
`sd[e]`, is the content of the analysed quantity `elements[e]`, and
`composition[e, i]` its mass fraction in mineral `i`. The masses minimise

    sum_i ((m_i - prior_i) / (prior_sd * prior_i))^2 + sum_e ((sum_i composition[e, i] m_i - measured_e) / sd_e)^2

and are positive. A mineral whose prior is `NaN` is free: only the analysis sets its mass
(a phase that the mineralogy does not report).
"""
function reconcile_mineralogy(minerals::AbstractVector{<:AbstractString}, composition::AbstractMatrix{<:Real},
    prior::AbstractVector{<:Real}, elements::AbstractVector{<:AbstractString},
    measured::AbstractVector{<:Real}, sd::AbstractVector{<:Real}; prior_sd::Real = 0.3)
    size(composition) == (length(elements), length(minerals)) || throw(DimensionMismatch(
        "the composition has one row per analysed quantity and one column per mineral"))
    length(prior) == length(minerals) && length(measured) == length(sd) == length(elements) ||
        throw(DimensionMismatch("one prior per mineral, one value and one standard deviation per analysed quantity"))
    all(>(0), sd) || throw(ArgumentError("the standard deviations of the analysis must be positive"))
    prior_sd > 0 || throw(ArgumentError("`prior_sd` must be positive"))
    known = findall(!isnan, prior)
    all(>(0), prior[known]) || throw(ArgumentError("the masses given must be positive (NaN for a free mineral)"))
    rows = zeros(length(known), length(minerals))
    for (r, i) in enumerate(known)
        rows[r, i] = 1 / (prior_sd * prior[i])
    end
    system = vcat(rows, composition ./ sd)
    target = vcat(fill(1 / prior_sd, length(known)), measured ./ sd)
    mass = nonnegative_least_squares(system, target)
    computed = composition * mass
    start = [isnan(p) ? 0.0 : p for p in prior]
    return MineralReconciliation(String.(minerals), Float64.(prior), mass, mass ./ prior .- 1,
        String.(elements), Float64.(measured), Float64.(sd), computed, (computed .- measured) ./ sd,
        composition * start, Float64(prior_sd))
end

const RECONCILIATION_KEYS = ("database", "prior_relative_sd", "composition_relative_sd", "analysis", "minerals")
const RECONCILED_MINERAL_KEYS = ("name", "prior", "formula", "composition", "rename")

"""
    reconcile_mineralogy(file; exclude = String[]) -> MineralReconciliation

Reconciliation described by a file:

```yaml
database: ../../thermoddem/xml_thermoddem_lvl2_no-org_10jul26.xml    # for the atomic masses
prior_relative_sd: 0.3
composition_relative_sd: 0.05   # floor on the uncertainty of each equation, default 0
analysis:                       # content per unit of material, with its uncertainty
  Fe: {value: 75.3, sd_relative: 0.005}
  S_sulfide: {value: 26.1, sd: 3.7}
minerals:
  - name: Pyrite
    prior: 24.5                 # same unit as the analysis; without it the mineral is free
    formula: {Fe: 1, S: 2}      # ideal composition
    rename: {S: S_sulfide}      # analysed quantity that an element of the formula belongs to
  - name: Altered sulfides
    prior: 119.7
    composition: {Fe: 0.47, S_sulfate: 0.0335}      # measured mass fractions
```

`composition_relative_sd` accounts for the minerals not having exactly the compositions
of the file: the standard deviation of each analysed quantity becomes
`sqrt(sd^2 + (composition_relative_sd * value)^2)`. Without it, an element analysed to a
fraction of a percent is matched exactly, at the expense of the masses given.

The elements of a mineral that are not analysed are ignored. The database path is
relative to the file; it is only needed when a mineral is given by its `formula`.
`exclude` leaves out minerals of the file by name (free phases, to compare with the
mineralogy alone).
"""
function reconcile_mineralogy(file::AbstractString; exclude = String[])
    raw = YAML.load_file(file)
    raw isa AbstractDict || throw(ArgumentError("mineralogy: the file must be a mapping"))
    known_keys(raw, RECONCILIATION_KEYS, "mineralogy")
    analysis = required(raw, "analysis", "mineralogy")
    elements = sort!(String[string(k) for k in keys(analysis)])
    measured, sd = Float64[], Float64[]
    for element in elements
        entry = analysis[element]
        context = "mineralogy, analysis of $element"
        known_keys(entry, ("value", "sd", "sd_relative"), context)
        value = Float64(required(entry, "value", context))
        haskey(entry, "sd") == haskey(entry, "sd_relative") && throw(ArgumentError(
            "$context: give `sd` or `sd_relative`"))
        push!(measured, value)
        analytical = haskey(entry, "sd") ? Float64(entry["sd"]) : Float64(entry["sd_relative"]) * value
        push!(sd, hypot(analytical, Float64(option(raw, "composition_relative_sd", 0.0)) * value))
    end
    entries = required(raw, "minerals", "mineralogy")
    unknown_names = setdiff(String.(exclude), [string(get(e, "name", "")) for e in entries])
    isempty(unknown_names) || throw(ArgumentError("mineralogy: no mineral " * join(unknown_names, ", ") * " to exclude"))
    entries = [e for e in entries if string(get(e, "name", "")) ∉ exclude]
    masses = nothing
    names, prior = String[], Float64[]
    composition = zeros(length(elements), length(entries))
    for (i, entry) in enumerate(entries)
        name = string(required(entry, "name", "mineralogy, mineral"))
        context = "mineralogy, mineral \"$name\""
        known_keys(entry, RECONCILED_MINERAL_KEYS, context)
        push!(names, name)
        push!(prior, haskey(entry, "prior") ? Float64(entry["prior"]) : NaN)
        haskey(entry, "formula") == haskey(entry, "composition") && throw(ArgumentError(
            "$context: give `formula` or `composition`"))
        fractions = Dict{String,Float64}()
        if haskey(entry, "formula")
            if masses === nothing
                path = normpath(joinpath(dirname(abspath(file)), string(required(raw, "database", "mineralogy"))))
                masses = atomic_masses(load_thermoddem(path))
            end
            formula = Dict(string(k) => Float64(v) for (k, v) in entry["formula"])
            unknown = setdiff(keys(formula), keys(masses))
            isempty(unknown) || throw(ArgumentError("$context: unknown elements " * join(sort!(collect(unknown)), ", ")))
            total = sum(n * masses[e] for (e, n) in formula)
            rename = Dict(string(k) => string(v) for (k, v) in option(entry, "rename", Dict()))
            for (e, n) in formula
                key = get(rename, e, e)
                fractions[key] = get(fractions, key, 0.0) + n * masses[e] / total
            end
        else
            haskey(entry, "rename") && throw(ArgumentError("$context: `rename` goes with `formula`"))
            for (k, v) in entry["composition"]
                fractions[string(k)] = Float64(v)
            end
            sum(values(fractions)) <= 1 + 1e-9 || throw(ArgumentError("$context: mass fractions above one"))
        end
        for (e, element) in enumerate(elements)
            composition[e, i] = get(fractions, element, 0.0)
        end
    end
    allunique(names) || throw(ArgumentError("mineralogy: duplicate minerals"))
    return reconcile_mineralogy(names, composition, prior, elements, measured, sd;
        prior_sd = Float64(option(raw, "prior_relative_sd", 0.3)))
end

function Base.show(io::IO, ::MIME"text/plain", result::MineralReconciliation)
    println(io, "MineralReconciliation (relative standard deviation of the masses given: ", result.prior_sd, ")")
    println(io, "  ", rpad("mineral", 28), lpad("given", 10), lpad("reconciled", 12), lpad("deviation", 11))
    for (name, prior, mass, deviation) in zip(result.minerals, result.prior, result.mass, result.deviation)
        println(io, "  ", rpad(name, 28), lpad(isnan(prior) ? "free" : string(round(prior; sigdigits = 4)), 10),
            lpad(round(mass; sigdigits = 4), 12), lpad(isnan(prior) ? "" : string(round(100 * deviation; digits = 1), " %"), 11))
    end
    println(io, "  ", rpad("analysed", 14), lpad("measured", 10), lpad("sd", 9), lpad("given", 10),
        lpad("reconciled", 12), lpad("residual/sd", 13))
    for e in eachindex(result.elements)
        println(io, "  ", rpad(result.elements[e], 14), lpad(round(result.measured[e]; sigdigits = 4), 10),
            lpad(round(result.sd[e]; sigdigits = 2), 9), lpad(round(result.prior_computed[e]; sigdigits = 4), 10),
            lpad(round(result.computed[e]; sigdigits = 4), 12), lpad(round(result.residual[e]; digits = 2), 13))
    end
end
