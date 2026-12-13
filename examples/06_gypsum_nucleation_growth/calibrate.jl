# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 6: calibrations of the precipitation of gypsum on the measurements of Ossorio et
# al. (2017). Each calibration is a campaign file of this directory, read as it is or in
# a copy where a few replacements are made (another order of growth, another activity
# model, parameters held fixed).
#
#     julia --project=. -t 4 examples/06_gypsum_nucleation_growth/calibrate.jl fit <name>
#     julia --project=. -t 4 examples/06_gypsum_nucleation_growth/calibrate.jl profile <name> <parameter> [points] [low,high]
#     julia --project=. -t 4 examples/06_gypsum_nucleation_growth/calibrate.jl induction
#
# `fit` writes `calibration/fit_<name>.toml` and `profile`, which needs it,
# `calibration/profile_<name>_<parameter>.toml`; the names are those of `FITS` below.
# `induction` calibrates the law on the induction times alone, with its sensitivities, and
# writes `calibration/induction.toml`. The tables are written by `run.jl`. The measured
# data are read as in example 3.

using MultiphaseReactors
using Printf
using TOML

const HERE = @__DIR__
const OUTPUT = joinpath(HERE, "calibration")
const SOLID = "Gypsum"
number(x) = isfinite(x) ? x : string(x)

# Replacements that free the growth constant and its activation energy, which the main
# campaign holds at the values of the configurations: the curves see them through
# A_n k_g^3 and Ea_n + 3 Ea_g only.
const FREE_GROWTH = ["{name: k_g, calibrate: false, bounds" => "{name: k_g, bounds",
    "{name: Ea_g, calibrate: false, bounds" => "{name: Ea_g, bounds"]
order(value) = "order: 2                #" => "order: $value                #"
# The three curves that last 10 min, simulated from `shift` seconds: the mixing taken 15 s
# earlier or later than the zero of the times read.
shifted(shift) = ["config_$(c)mM_21C.yaml, tspan: [0.0, 600.0]" => "config_$(c)mM_21C.yaml, tspan: [$shift, 600.0]" for c in (75, 100, 150)]
# Delay of the classical form for the empirical law: its barrier and its activation energy
# are calibrated, and the delay at infinite supersaturation is on a logarithmic scale.
const CLASSICAL = [
    "{name: B_induction, calibrate: false, bounds" => "{name: B_induction, value: 7.0, bounds",
    "{name: Ea_induction, calibrate: false, bounds" => "{name: Ea_induction, value: 3.0e4, bounds",
    "{name: t_induction, bounds: [0.0, 5000.0], scale: linear" => "{name: t_induction, value: 8.0, bounds: [1.0e-3, 5000.0]",
    "{name: induction_width, bounds: [1.0, 5000.0]" => "{name: induction_width, value: 2.0, bounds: [1.0e-3, 5000.0]"]
# One uncertainty for the eight curves instead of one per curve.
const COMMON = "COMMON" => ""

# name => campaign file, what it is, replacements, points drawn and starts of the search
const FITS = Dict(
    "curves" => ("campaign_curves.yaml", "eight curves, nucleation and growth of order 2: the main calibration",
        Pair{String,String}[], 60, 3),
    "curves_davies" => ("campaign_curves.yaml", "eight curves, Davies equation", ["activity_model: bdot" => "activity_model: davies"], 60, 3),
    "curves_early" => ("campaign_curves.yaml", "eight curves, mixing 15 s earlier for the three curves of 10 min", shifted(-15.0), 60, 3),
    "curves_late" => ("campaign_curves.yaml", "eight curves, mixing 15 s later for the three curves of 10 min", shifted(15.0), 60, 3),
    "curves_common" => ("campaign_curves.yaml", "eight curves, one uncertainty for all", [COMMON], 60, 3),
    # Beside the main calibration: a growth of order 1.
    "curves_order_1" => ("campaign_curves.yaml", "eight curves, growth of order 1", [order(1)], 60, 3),
    "curves_order_1_free" => ("campaign_curves.yaml", "eight curves, growth of order 1, the five constants of the law free",
        vcat(order(1), FREE_GROWTH), 120, 5),
    "curves_order_1_early" => ("campaign_curves.yaml", "eight curves, growth of order 1, mixing 15 s earlier for the three curves of 10 min",
        vcat(order(1), shifted(-15.0)), 60, 3),
    "curves_order_1_late" => ("campaign_curves.yaml", "eight curves, growth of order 1, mixing 15 s later for the three curves of 10 min",
        vcat(order(1), shifted(15.0)), 60, 3),
    # Orders that are not retained: the fit improves with the order, up to its calibrated value.
    "curves_order_3" => ("campaign_curves.yaml", "eight curves, growth of order 3", [order(3)], 60, 3),
    "curves_order_free" => ("campaign_curves.yaml", "eight curves, order of the growth calibrated",
        ["name: order, bounds: [1.0, 3.0], scale: linear, calibrate: false" => "name: order, bounds: [1.0, 6.0], scale: linear"], 80, 3),
    # The limit towards which the profiles of the free calibration point: a growth so slow
    # that the solid is made of its nuclei alone.
    "curves_no_growth" => ("campaign_curves.yaml", "eight curves, no growth: the solid is the mass of its nuclei",
        ["calibrate: false, bounds: [1.0e-8, 1.0e-1]" => "calibrate: false, bounds: [1.0e-16, 1.0e-1]",
            "k_g: 1.0e-4 " => "k_g: 1.0e-14 ", "A_n: 8.6e10 " => "A_n: 1.0e22 "], 60, 3),
    "empirical" => ("campaign_empirical.yaml", "eight curves, law of the empirical delay", Pair{String,String}[], 120, 5),
    "empirical_common" => ("campaign_empirical.yaml", "eight curves, empirical delay, one uncertainty for all", [COMMON], 120, 5),
    "empirical_classical" => ("campaign_empirical.yaml", "eight curves, empirical law with a delay of the classical form",
        CLASSICAL, 160, 5),
    "empirical_classical_common" => ("campaign_empirical.yaml",
        "eight curves, empirical law with a delay of the classical form, one uncertainty for all", vcat(CLASSICAL, COMMON), 160, 5),
)

# Campaign read in a copy of the YAML files of the example where `replacements` are made.
function campaign(file, replacements = Pair{String,String}[])
    isempty(replacements) && return load_campaign(joinpath(HERE, file))
    directory = mktempdir()
    made = Set{String}()
    for name in filter(endswith(".yaml"), readdir(HERE))
        text = read(joinpath(HERE, name), String)
        for (old, new) in replacements
            if old == first(COMMON)
                # The groups of uncertainty of a campaign merged into one.
                block = match(r"uncertainty_groups:\n((?:  [^\n]+\n)+)", text)
                block === nothing && continue
                series = [m.match for m in eachmatch(r"\"[^\"]+\"", block.captures[1])]
                text = replace(text, block.match => "uncertainty_groups:\n  alpha: [" * join(series, ", ") * "]\n")
                push!(made, old)
                continue
            end
            occursin(old, text) || continue
            text = replace(text, old => new)
            push!(made, old)
        end
        write(joinpath(directory, name), text)
    end
    length(made) == length(replacements) || error("a replacement was not made: $(setdiff(first.(replacements), made))")
    return load_campaign(joinpath(directory, file))
end
problem_of(name) = campaign(FITS[name][1], FITS[name][3])

function fitted(name)
    entry = TOML.parsefile(joinpath(OUTPUT, "fit_$name.toml"))
    return [parameter => Float64(value) for (parameter, value) in zip(entry["parameters"], entry["values"])]
end

# Check after a calibration on the curves: the induction time of the model, read at 2 %
# of the gypsum that can form, against that of the tables of the article (reflection
# (020)), with the uncertainties of the campaign of the induction times.
function induction_check(simulations)
    reference = campaign("campaign_induction.yaml")
    operator = InductionTime(SOLID; threshold = 0.02)
    measured = [10^only(only(t.problem.observations).series.values) for t in reference.trials]
    sigma = [only(only(t.problem.observations).sigma) for t in reference.trials]
    modelled = [observe(operator, simulation, 0.0) for simulation in simulations]
    return Dict{String,Any}("conditions" => [t.name for t in reference.trials], "measured" => measured,
        "modelled" => modelled, "residuals" => log10.(modelled ./ measured) ./ sigma)
end

# What the amount of gypsum formed depends on, when the law is that of nucleation and
# growth: the product A_n k_g^3 (decimal logarithm) and the sum Ea_n + 3 Ea_g (kJ/mol).
function combinations(all)
    haskey(all, "A_n") || return Dict{String,Any}()
    return Dict{String,Any}("log10_A_n_k_g3" => log10(all["A_n"]) + 3 * log10(all["k_g"]),
        "Ea_n_plus_3_Ea_g" => (all["Ea_n"] + 3 * all["Ea_g"]) / 1000)
end

# Calibration from several starts. A start drawn where the simulations fail around it
# stops the whole search: the points are then drawn again with another seed.
function search_from(problem; options...)
    for seed in 1:5
        try
            return multistart(problem; seed, quiet = true, options...), seed
        catch error
            error isa InterruptException && rethrow()
            seed == 5 && rethrow()
        end
    end
end

function describe(problem, search)
    best = search.best
    values = [p.name => v for (p, v) in zip(best.parameters, best.values)]
    fixed = Dict(p.name => p.value for p in problem.parameters if !p.calibrate)
    output = Dict{String,Any}(
        "parameters" => first.(values), "values" => last.(values), "fixed" => fixed,
        "lower" => [p.lower for p in best.parameters], "upper" => [p.upper for p in best.parameters],
        "interval_low" => number.(first.(best.intervals)), "interval_high" => number.(last.(best.intervals)),
        "at_bound" => best.at_bound, "correlation" => [number.(row) for row in eachrow(best.correlation)],
        "objective" => best.objective, "points" => best.points, "aic" => best.aic, "bic" => best.bic,
        "converged" => best.converged, "candidates" => length(search.candidate_objectives),
        "objective_of_each_start" => [r.objective for r in search.results],
        "values_of_each_start" => [r.values for r in search.results],
        "series" => first.(best.series), "rms" => [d.rms for (_, d) in best.series],
        "count" => [d.count for (_, d) in best.series],
        "groups" => first.(best.scales), "scale_factors" => last.(best.scales))
    merge!(output, combinations(merge(fixed, Dict(values))))
    return values, output
end

function fit(name)
    file, description, replacements, candidates, starts = FITS[name]
    problem = campaign(file, replacements)
    search, seed = search_from(problem; candidates, starts, maxiters = 80)
    values, output = describe(problem, search)
    output["description"], output["seed"], output["failed_starts"] = description, seed, search.failed
    output["induction_times"] = induction_check(simulate(problem, values))
    show(stdout, MIME"text/plain"(), search.best)
    println()
    mkpath(OUTPUT)
    open(io -> TOML.print(io, output; sorted = true), joinpath(OUTPUT, "fit_$name.toml"), "w")
end

# Starting values of a point of a profile. The amount formed is unchanged when A_n is
# multiplied by x^3 and k_g divided by x, or when Ea_g rises by d and Ea_n falls by 3 d:
# the partner of the profiled parameter starts where that keeps the fit, within its
# bounds.
function profile_start(problem, best::Dict, parameter, value)
    start = copy(best)
    bounds = Dict(p.name => (p.lower, p.upper) for p in problem.parameters)
    # `target` is a function: it is evaluated only when the partner is calibrated too.
    move(name, target) = haskey(start, name) && (start[name] = clamp(target(), bounds[name]...))
    parameter == "k_g" && move("A_n", () -> best["A_n"] * (best["k_g"] / value)^3)
    parameter == "A_n" && move("k_g", () -> best["k_g"] * cbrt(best["A_n"] / value))
    parameter == "Ea_g" && move("Ea_n", () -> best["Ea_n"] - 3 * (value - best["Ea_g"]))
    parameter == "Ea_n" && move("Ea_g", () -> best["Ea_g"] - (value - best["Ea_n"]) / 3)
    delete!(start, parameter)
    return collect(start)
end

# Likelihood profile: the parameter is fixed at `points` values across its bounds, or
# between `low` and `high`, and the others are calibrated again. The 95 % interval is where the objective stays below its
# minimum plus 3.84; it is bounded on a side when it stops before the bound.
function profile(name, parameter; points = 13, between = nothing)
    problem = problem_of(name)
    best = Dict(fitted(name))
    p = only(q for q in problem.parameters if q.name == parameter)
    scale, back = p.log ? (log, exp) : (identity, identity)
    low, high = between === nothing ? (p.lower, p.upper) : between
    grid = sort!(vcat(back.(range(scale(low), scale(high); length = points)), best[parameter]))
    objective, converged = fill(NaN, length(grid)), fill(false, length(grid))
    estimates = [Dict{String,Any}() for _ in grid]
    Threads.@threads for i in eachindex(grid)
        try
            inner = calibrate(problem; start = profile_start(problem, best, parameter, grid[i]),
                fixed = [parameter => grid[i]], maxiters = 60, quiet = true)
            objective[i], converged[i] = inner.objective, inner.converged
            estimates[i] = Dict{String,Any}(q.name => v for (q, v) in zip(inner.parameters, inner.values))
            estimates[i][parameter] = grid[i]
        catch
        end
    end
    any(isfinite, objective) || error("no point of the profile could be calibrated")
    lowest = minimum(filter(isfinite, objective))
    threshold = lowest + 3.84
    inside = [value for (value, found) in zip(grid, objective) if found <= threshold]
    bounded = [minimum(inside) > first(grid), maximum(inside) < last(grid)]
    for (value, found, done) in zip(grid, objective, converged)
        @printf("%s = %-12.5g objective %10.3f%s%s\n", parameter, value, found,
            found <= threshold ? "" : "   above the 95 % threshold", done ? "" : "   not converged")
    end
    @printf("95 %% interval within [%.4g, %.4g]; bounded below %s, above %s\n", extrema(inside)..., bounded...)
    output = Dict{String,Any}("parameter" => parameter, "values" => grid, "objective" => number.(objective),
        "converged" => converged, "threshold" => threshold, "lowest" => lowest, "interval" => collect(extrema(inside)),
        "bounded" => bounded, "estimates" => estimates)
    open(io -> TOML.print(io, output; sorted = true), joinpath(OUTPUT, "profile_$(name)_$parameter.toml"), "w")
end

# Calibration on the eight induction times alone: prefactor of the nucleation, barrier and
# activation energy, the growth being fixed. Then the same with another threshold, order
# of growth, growth constant, activation energy of the growth or activity model: name,
# what changes, replacements.
const INDUCTION = [
    ("base", "B-dot, threshold 2 %, growth of order 2, k_g and Ea_g of the configurations", Pair{String,String}[]),
    ("threshold_1", "threshold 1 %", ["threshold: 0.02" => "threshold: 0.01"]),
    ("threshold_5", "threshold 5 %", ["threshold: 0.02" => "threshold: 0.05"]),
    ("order_1", "growth of order 1", [order(1)]),
    ("growth_x10", "k_g ten times larger", ["k_g: 1.0e-4 " => "k_g: 1.0e-3 "]),
    ("growth_energy_40", "Ea_g = 40 kJ/mol", ["Ea_g: 0.0 " => "Ea_g: 4.0e4 "]),
    ("davies", "Davies equation", ["activity_model: bdot" => "activity_model: davies"]),
]

function induction()
    output = Dict{String,Any}("order" => first.(INDUCTION))
    for (name, description, replacements) in INDUCTION
        problem = campaign("campaign_induction.yaml", replacements)
        search, seed = search_from(problem; candidates = 60, starts = 3, maxiters = 60)
        values, entry = describe(problem, search)
        entry["description"], entry["seed"] = description, seed
        check = induction_check(simulate(problem, values))
        entry["conditions"], entry["measured"], entry["modelled"] = check["conditions"], check["measured"], check["modelled"]
        # With the threshold of the variant, not the 2 % of the check.
        simulations = simulate(problem, values)
        entry["modelled"] = [10^observe(only(t.problem.observations).operator, s, 0.0) for (t, s) in zip(problem.trials, simulations)]
        entry["residuals"] = log10.(entry["modelled"] ./ entry["measured"]) ./
                             [only(only(t.problem.observations).sigma) for t in problem.trials]
        output[name] = entry
        @printf("%-17s objective %6.3f  A_n %.3g  B_n %.2f  Ea_n %.1f kJ/mol  | log10(A_n k_g^3) %.2f, Ea_n + 3 Ea_g %.1f kJ/mol\n",
            name, entry["objective"], entry["values"][1], entry["values"][2], entry["values"][3] / 1000,
            entry["log10_A_n_k_g3"], entry["Ea_n_plus_3_Ea_g"])
    end
    mkpath(OUTPUT)
    open(io -> TOML.print(io, output; sorted = true), joinpath(OUTPUT, "induction.toml"), "w")
    println("calibration/induction.toml written")
end

function main(arguments)
    command = isempty(arguments) ? "" : arguments[1]
    if command == "fit" && length(arguments) == 2 && haskey(FITS, arguments[2])
        fit(arguments[2])
    elseif command == "profile" && length(arguments) in (3, 4, 5) && haskey(FITS, arguments[2])
        between = length(arguments) == 5 ? Tuple(parse.(Float64, split(arguments[5], ','))) : nothing
        profile(arguments[2], arguments[3]; points = length(arguments) >= 4 ? parse(Int, arguments[4]) : 13, between)
    elseif command == "induction" && length(arguments) == 1
        induction()
    else
        error("usage: calibrate.jl fit <name> | profile <name> <parameter> [points] [low,high] | induction, " *
              "with <name> among $(join(sort!(collect(keys(FITS))), ", "))")
    end
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
