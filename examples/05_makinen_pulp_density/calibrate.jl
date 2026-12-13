# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 5: calibration of the test at 50 g/L of Mäkinen et al. (2020), described by a
# campaign file (one test, its parameters, its groups of uncertainty).
#
#     julia --project=. -t 4 examples/05_makinen_pulp_density/calibrate.jl fit <campaign> [starts=<n>] [candidates=<n>] [from=<campaign>] [iterations=<n>] [decades=<d>] [nopolish]
#     julia --project=. -t 4 examples/05_makinen_pulp_density/calibrate.jl starts <campaign> [starts=<n>] [candidates=<n>] [decades=<d>] [from=<campaign>] [iterations=<n>] [rounds=<n>] [seed=<n>] [resume] [recheck]
#     julia --project=. -t 4 examples/05_makinen_pulp_density/calibrate.jl profile <campaign> <parameter> [points] [between=<low>,<high>] [iterations=<n>] [continuation] [extend]
#
# `<campaign>` is the name of a file `campaign_<name>.yaml` of this directory. `fit` writes
# `calibration/fit_<name>.toml`; `profile` needs it. The tables are written by `run.jl`.
# The measured data are read as in example 3.

using MultiphaseReactors
using Printf
using Random
using TOML

const HERE = @__DIR__
const OUTPUT = joinpath(HERE, "calibration")
number(x) = isfinite(x) ? x : string(x)

campaign(name) = load_campaign(joinpath(HERE, "campaign_$name.yaml"))

function fitted(name)
    entry = TOML.parsefile(joinpath(OUTPUT, "fit_$name.toml"))
    return [parameter => Float64(value) for (parameter, value) in zip(entry["parameters"], entry["values"])]
end

# Several starts: the values of the files (or of another calibrated campaign, for the
# parameters they share), then the best of points drawn within the bounds; each start is
# followed by a pattern search when `polish`. With `decades`, the bounds of the parameters
# on a logarithmic scale are narrowed to that many decades on each side of the starting
# values: the points drawn in the full bounds give simulations too stiff to be run.
# `candidates` is the number of points drawn (four per start and per parameter by default).
function fit(name; starts = 2, candidates = nothing, from = String[], iterations = 25, polish = true, decades = nothing)
    problem = campaign(name)
    names = [p.name for p in problem.parameters if p.calibrate]
    start = Dict{String,Float64}()
    for other in from, (parameter, value) in fitted(other)
        parameter in names && (start[parameter] = value)
    end
    if decades !== nothing
        for (i, p) in enumerate(problem.parameters)
            p.calibrate && p.log || continue
            center = get(start, p.name, p.value)
            problem.parameters[i] = CalibrationParameter(p.name, p.path, max(p.lower, center / 10^decades),
                min(p.upper, center * 10^decades), p.log, center, p.calibrate, p.prior, p.targets)
        end
    end
    # Without other starts, no point is drawn: one calibration from the values given.
    search = starts == 0 ? (results = [calibrate(problem; start = collect(start), maxiters = iterations, polish)],) :
             multistart(problem; candidates = something(candidates, max(40, 4 * starts * length(names))), starts, maxiters = iterations,
        polish, start = collect(start))
    result = search.results[argmin([r.objective for r in search.results])]
    values = [p.name => v for (p, v) in zip(result.parameters, result.values)]
    output = Dict{String,Any}(
        "parameters" => first.(values), "values" => last.(values), "start" => result.initial,
        "lower" => [p.lower for p in result.parameters], "upper" => [p.upper for p in result.parameters],
        "interval_low" => number.(first.(result.intervals)), "interval_high" => number.(last.(result.intervals)),
        "at_bound" => result.at_bound, "objective" => result.objective, "initial_objective" => result.initial_objective,
        "points" => result.points, "aic" => result.aic, "bic" => result.bic,
        "evaluations" => sum(r.evaluations for r in search.results), "converged" => result.converged,
        "objective_of_each_start" => [r.objective for r in search.results],
        "values_of_each_start" => [r.values for r in search.results],
        "series" => first.(result.series), "rms" => [d.rms for (_, d) in result.series],
        "count" => [d.count for (_, d) in result.series],
        "groups" => first.(result.scales), "scale_factors" => last.(result.scales))
    decades === nothing || (output["decades_around_the_start"] = decades)
    starts == 0 || (output["candidates"] = length(search.candidate_objectives))
    show(stdout, MIME"text/plain"(), result)
    println()
    mkpath(OUTPUT)
    open(io -> TOML.print(io, output), joinpath(OUTPUT, "fit_$name.toml"), "w")
end

# Several starts run by rounds of `iterations` iterations, each round from the result of
# the one before, the state of every start being saved in `calibration/fit_<name>.toml`.
# A start ends when two rounds in a row gain less than `gain` ("converged"), after
# `rounds` rounds ("rounds") or when a round cannot be run ("failed"); it keeps the values
# of its last round. The starts are the values of the files (or of the campaigns `from`)
# and the best of `candidates` points drawn around them: within `decades` for the
# parameters on a logarithmic scale, within their bounds for the others. The calibrations
# run within the full bounds. With `resume`, the starts of the stored file that have not
# converged are continued from the values they reached; with `recheck`, all of them.
function attempt(problem, start, iterations)
    try
        return calibrate(problem; start, maxiters = iterations, quiet = true)
    catch failure
        failure isa InterruptException && rethrow()
        return nothing
    end
end

function robust_rounds(problem, start, objective; label = "", iterations = 4, rounds = 10, gain = 0.05)
    values, small, status = start, 0, "rounds"
    for round in 1:rounds
        result = attempt(problem, values, iterations)
        if result === nothing
            status = "failed"
            break
        end
        small = objective - result.objective < gain ? small + 1 : 0
        values, objective = [p.name => v for (p, v) in zip(result.parameters, result.values)], result.objective
        @printf("%s round %d: objective %.2f\n", label, round, objective)
        flush(stdout)
        if small >= 2
            status = "converged"
            break
        end
    end
    return values, objective, status
end

function robust_starts(name; starts = 4, candidates = 100, decades = 1.0, from = String[], iterations = 4, rounds = 10, seed = 1,
    resume = false, recheck = false)
    problem = campaign(name)
    set = [p for p in problem.parameters if p.calibrate]
    path = joinpath(OUTPUT, "fit_$name.toml")
    point(values) = [p.name => Float64(v) for (p, v) in zip(set, values)]
    if resume || recheck
        stored = TOML.parsefile(path)
        stored["parameters"] == [p.name for p in set] || error("the stored starts are not those of the campaign")
        initial = point.(stored["start_of_each_start"])
        current = [isempty(reached) ? origin : point(reached) for (origin, reached) in zip(initial, stored["values_of_each_start"])]
        objectives = Float64[o isa Real ? o : Inf for o in stored["objective_of_each_start"]]
        status = String.(get(stored, "status_of_each_start", fill("rounds", length(initial))))
        status = [recheck || state != "converged" ? "rounds" : state for state in status]
        decades, candidates, simulated, seed = stored["decades_around_the_start"], stored["candidates"],
            stored["candidates_simulated"], stored["seed"]
    else
        centre = Dict(p.name => p.value for p in set)
        for other in from, (parameter, value) in fitted(other)
            haskey(centre, parameter) && (centre[parameter] = value)
        end
        generator = Random.MersenneTwister(seed)
        draw(p) = p.log ? clamp(centre[p.name] * 10.0^(decades * (2 * rand(generator) - 1)), p.lower, p.upper) :
                  p.lower + (p.upper - p.lower) * rand(generator)
        points = [[p.name => draw(p) for p in set] for _ in 1:candidates]
        drawn = fill(Inf, candidates)
        Threads.@threads for i in 1:candidates
            objective = try
                calibration_objective(problem, points[i])
            catch failure
                failure isa InterruptException && rethrow()
                Inf
            end
            drawn[i] = isnan(objective) ? Inf : objective
        end
        order = sortperm(drawn)[1:starts]
        initial = vcat([[p.name => centre[p.name] for p in set]], points[order])
        current, objectives, status = copy(initial), fill(Inf, length(initial)), fill("rounds", length(initial))
        simulated = count(isfinite, drawn)
        @printf("%d of %d points drawn could be simulated; objectives of the starts kept: %s\n", simulated, candidates,
            join((@sprintf("%.1f", o) for o in drawn[order]), ", "))
    end
    tasks = [i => Threads.@spawn robust_rounds(problem, current[i], objectives[i]; label = "start $i", iterations, rounds)
             for i in eachindex(initial) if status[i] == "rounds"]
    for (i, task) in tasks
        current[i], objectives[i], status[i] = fetch(task)
    end
    any(isfinite, objectives) || error("no start could be calibrated")
    best = argmin(objectives)
    # Deviations and intervals at the best point, without any iteration.
    result = attempt(problem, current[best], 0)
    result === nothing && error("the simulation fails at the best point")
    output = Dict{String,Any}(
        "parameters" => first.(current[best]), "values" => last.(current[best]), "start" => last.(initial[best]),
        "lower" => [p.lower for p in result.parameters], "upper" => [p.upper for p in result.parameters],
        "interval_low" => number.(first.(result.intervals)), "interval_high" => number.(last.(result.intervals)),
        "at_bound" => result.at_bound, "objective" => result.objective,
        "points" => result.points, "aic" => result.aic, "bic" => result.bic, "converged" => status[best] == "converged",
        "objective_of_each_start" => [isfinite(o) ? o : "failed" for o in objectives],
        "values_of_each_start" => [isfinite(o) ? last.(values) : Float64[] for (o, values) in zip(objectives, current)],
        "status_of_each_start" => status,
        "start_of_each_start" => [last.(values) for values in initial],
        "series" => first.(result.series), "rms" => [d.rms for (_, d) in result.series],
        "count" => [d.count for (_, d) in result.series],
        "groups" => first.(result.scales), "scale_factors" => last.(result.scales),
        "decades_around_the_start" => decades, "candidates" => candidates, "candidates_simulated" => simulated,
        "seed" => seed)
    show(stdout, MIME"text/plain"(), result)
    println("\nstarts: ", join((@sprintf("%.2f (%s)", o, s) for (o, s) in zip(objectives, status)), ", "))
    mkpath(OUTPUT)
    open(io -> TOML.print(io, output), path, "w")
end

# Likelihood profile of one parameter, the others calibrated again at each point. The
# points span the bounds of the parameter, or the interval `between`. With `continuation`,
# each point starts from its neighbour, outwards from the calibrated value then back from
# each end, and the best of the two is kept.
function profile(name, parameter; points = 8, iterations = 10, between = nothing, continuation = false)
    problem = campaign(name)
    result = calibrate(problem; start = fitted(name), maxiters = 1, quiet = true)
    found = likelihood_profile(problem, result, parameter; points, within = between, continuation, maxiters = iterations)
    for (value, objective) in zip(found.values, found.objective)
        @printf("%s = %-10.4g objective %.2f%s\n", parameter, value, objective, objective <= found.threshold ? "" : "   above the 95 % threshold")
    end
    @printf("95 %% interval within [%.4g, %.4g]; bounded below %s, above %s\n", found.interval..., found.bounded...)
    output = Dict{String,Any}("parameter" => parameter, "values" => found.values, "objective" => number.(found.objective),
        "threshold" => found.threshold, "interval" => collect(found.interval), "bounded" => collect(found.bounded),
        "iterations" => iterations, "continuation" => continuation,
        "estimates" => [Dict{String,Any}(k => v for (k, v) in point) for point in found.estimates])
    open(io -> TOML.print(io, output), joinpath(OUTPUT, "profile_$(name)_$parameter.toml"), "w")
end

# Continuation of a stored profile beyond one of its ends: `between` goes from a stored
# value to the new end, with `points` new values. Each point starts from its neighbour,
# outwards from the stored one then back, the best of the two being kept, as in a profile
# by continuation. The new points are merged into the stored file, with whether each
# converged within `iterations`.
function extend_profile(name, parameter; points = 8, iterations = 10, between)
    problem = campaign(name)
    path = joinpath(OUTPUT, "profile_$(name)_$parameter.toml")
    stored = TOML.parsefile(path)
    values = Float64.(stored["values"])
    anchor = findfirst(v -> isapprox(v, between[1]; rtol = 1e-6), values)
    anchor === nothing && error("the profile is continued from one of its stored values: $(values)")
    grid = exp.(range(log(values[anchor]), log(between[2]); length = points + 1))[2:end]
    objective, converged = fill(NaN, points), fill(false, points)
    estimates = [Dict{String,Float64}() for _ in grid]
    function fit(i, start)
        try
            inner = calibrate(problem; start = collect(start), fixed = [parameter => grid[i]], quiet = true, maxiters = iterations)
            found = Dict{String,Float64}(p.name => v for (p, v) in zip(inner.parameters, inner.values))
            found[parameter] = grid[i]
            return inner.objective, found, inner.converged
        catch
            return NaN, Dict{String,Float64}(), false
        end
    end
    previous = Dict{String,Float64}(k => Float64(v) for (k, v) in stored["estimates"][anchor])
    for i in 1:points                                   # outwards
        objective[i], estimates[i], converged[i] = fit(i, previous)
        isfinite(objective[i]) && (previous = estimates[i])
        @printf("%s = %-10.4g objective %.2f%s\n", parameter, grid[i], objective[i], converged[i] ? "" : "   not converged")
    end
    for i in points-1:-1:1                              # back from the end
        value, found, done = fit(i, previous)
        if isfinite(value) && !(value >= objective[i])
            objective[i], estimates[i], converged[i] = value, found, done
        end
        isfinite(objective[i]) && (previous = estimates[i])
        @printf("%s = %-10.4g objective %.2f%s   (back)\n", parameter, grid[i], objective[i], converged[i] ? "" : "   not converged")
    end
    # Merged profile; the threshold keeps its distance to the lowest objective.
    margin = stored["threshold"] - minimum(v for v in stored["objective"] if v isa Real)
    merged = sort!(collect(zip(vcat(values, grid), vcat(stored["objective"], number.(objective)), vcat(stored["estimates"], estimates))); by = first)
    threshold = minimum(v for (_, v, _) in merged if v isa Real) + margin
    inside = [value for (value, v, _) in merged if v isa Real && v <= threshold]
    stored["values"], stored["objective"], stored["estimates"] = getindex.(merged, 1), getindex.(merged, 2), getindex.(merged, 3)
    stored["threshold"], stored["interval"] = threshold, [minimum(inside), maximum(inside)]
    stored["bounded"] = [minimum(inside) > first(merged)[1], maximum(inside) < last(merged)[1]]
    push!(get!(stored, "extensions", Any[]), Dict{String,Any}("from" => values[anchor], "values" => grid,
        "converged" => converged, "iterations" => iterations))
    @printf("95 %% interval within [%.4g, %.4g]; bounded below %s, above %s\n", stored["interval"]..., stored["bounded"]...)
    open(io -> TOML.print(io, stored), path, "w")
end

if abspath(PROGRAM_FILE) == @__FILE__
    task = get(ARGS, 1, "fit")
    option(prefix) = (i = findfirst(a -> startswith(a, prefix), ARGS); i === nothing ? nothing : ARGS[i][length(prefix)+1:end])
    if task == "fit"
        decades = option("decades=")
        candidates = option("candidates=")
        fit(ARGS[2]; starts = parse(Int, something(option("starts="), "2")),
            candidates = candidates === nothing ? nothing : parse(Int, candidates),
            from = String.(split(something(option("from="), ""), ','; keepempty = false)),
            iterations = parse(Int, something(option("iterations="), "25")), polish = !("nopolish" in ARGS),
            decades = decades === nothing ? nothing : parse(Float64, decades))
    elseif task == "starts"
        robust_starts(ARGS[2]; starts = parse(Int, something(option("starts="), "4")),
            candidates = parse(Int, something(option("candidates="), "100")),
            decades = parse(Float64, something(option("decades="), "1")),
            from = String.(split(something(option("from="), ""), ','; keepempty = false)),
            iterations = parse(Int, something(option("iterations="), "4")),
            rounds = parse(Int, something(option("rounds="), "10")), seed = parse(Int, something(option("seed="), "1")),
            resume = "resume" in ARGS, recheck = "recheck" in ARGS)
    elseif task == "profile"
        between = option("between=")
        between = between === nothing ? nothing : Tuple(parse.(Float64, split(between, ',')))
        points = something(tryparse(Int, get(ARGS, 4, "")), 8)
        iterations = parse(Int, something(option("iterations="), "10"))
        if "extend" in ARGS
            extend_profile(ARGS[2], ARGS[3]; points, iterations, between)
        else
            profile(ARGS[2], ARGS[3]; points, iterations, between, continuation = "continuation" in ARGS)
        end
    else
        error("unknown task \"$task\"")
    end
end
