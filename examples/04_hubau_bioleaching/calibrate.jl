# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 4: joint calibration of several tests of Hubau et al. (2020), described by a
# campaign file (tests, shared and per-test parameters, groups of uncertainty).
#
#     julia --project=. -t 4 examples/04_hubau_bioleaching/calibrate.jl fit <campaign> [starts=<n>] [candidates=<n>] [from=<campaign>] [iterations=<n>] [decades=<d>] [nopolish]
#     julia --project=. -t 4 examples/04_hubau_bioleaching/calibrate.jl profile <campaign> <parameter> [points] [between=<low>,<high>] [iterations=<n>] [continuation] [extend]
#     julia --project=. examples/04_hubau_bioleaching/calibrate.jl report <campaign>
#     julia --project=. examples/04_hubau_bioleaching/calibrate.jl checks <campaign>
#
# `<campaign>` is the name of a file `campaign_<name>.yaml` of this directory. `fit` writes
# `calibration/fit_<name>.toml`; `profile` and `report` need it. The measured data are
# read as in example 3.

using MultiphaseReactors
using Printf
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

# Tables of a calibrated campaign, and state of each test at its calibrated values.
function report(name)
    problem = campaign(name)
    fit_file = TOML.parsefile(joinpath(OUTPUT, "fit_$name.toml"))
    values = fitted(name)
    @printf("Campaign %s: objective %.1f, AIC %.1f, %d points, %d parameters; objectives of the starts %s\n\n", name,
        fit_file["objective"], fit_file["aic"], fit_file["points"], length(values),
        join((@sprintf("%.1f", o) for o in fit_file["objective_of_each_start"]), ", "))
    println("| Parameter | Bounds | Value | 95 % interval, linearised |")
    println("|---|---|---|---|")
    for (i, (parameter, value)) in enumerate(values)
        low, high = fit_file["interval_low"][i], fit_file["interval_high"][i]
        bounds = problem.parameters[findfirst(p -> p.name == parameter, problem.parameters)]
        @printf("| %s | %.3g to %.3g | %.4g%s | %s |\n", parameter, bounds.lower, bounds.upper, value,
            fit_file["at_bound"][i] ? " (on a bound)" : "", low isa AbstractString ? "-" : @sprintf("%.3g to %.3g", low, high))
    end
    println("\n| Series | Points | Root mean square deviation |")
    println("|---|---|---|")
    for (series, count, rms) in zip(fit_file["series"], fit_file["count"], fit_file["rms"])
        @printf("| %s | %d | %.3g |\n", series, count, rms)
    end
    println("\nUncertainty groups (scale factor on the given uncertainties): ",
        join((@sprintf("%s x%.1f", g, s) for (g, s) in zip(fit_file["groups"], fit_file["scale_factors"])), ", "))
    # Quantities derived from the parameters.
    value = Dict(values)
    if haskey(value, "growth_rate")
        @printf("\nGrowth rate at saturation %.3g per day (doubling time %.1f hours); yield %.3g copies and %.3g cells per mol of Fe(II)\n",
            value["growth_rate"], 24 * log(2) / value["growth_rate"], value["growth_rate"] / value["activity"],
            value["growth_rate"] / value["activity_cell"])
    end
    for trial in problem.trials
        haskey(value, "ferric_iron[$(trial.name)]") || continue
        # Iron in solution at the start, mol per kg of water: the soluble iron of the ore
        # (0.1498141 per unit fraction) and the ferric iron of the 200 mL added.
        ferric = 0.1498141 * value["ferric_iron[$(trial.name)]"] + 2 * 0.000930831
        total = 0.1498141 * value["soluble_iron[$(trial.name)]"] + 2 * 0.000930831
        @printf("%s: %.0f %% of the iron in solution at the start is ferric (%.1f of %.1f mmol/kg)\n", trial.name,
            100 * ferric / total, 1e3 * ferric, 1e3 * total)
    end
    for (trial, simulation) in zip(problem.trials, simulate(problem, values))
        model, last_day = simulation.model, trial.problem.tspan[2]
        done(reaction) = any(r -> r.name == reaction, model.reactions) ? extent(simulation, reaction, last_day) : 0.0
        amount(solid) = solid_amount(simulation, solid, last_day)
        initial(solid) = first(q.initial for q in model.solids if q.name == solid)
        # Biomass per mL: gene copies in the pulp (2000 mL), or cells in the liquid (1923.66 mL).
        cells = any(o -> o.name == "cells", trial.problem.observations)
        unit, volume = cells ? ("cells/mL", 1923.66) : ("copies/mL", 2000.0)
        biomass(t) = solid_amount(simulation, "Biomass", t) / volume
        @printf("\n%s, day %g: pyrite dissolved %.0f %%, reduced pool %.0f %%, elemental sulfur %.1f mmol (%.1f at the start, %.1f oxidised by the biomass), H2S exported %.1f mmol\n",
            trial.name, last_day, 100 * (1 - amount("Pyrite") / initial("Pyrite")), 100 * (1 - amount("FeS-alt") / initial("FeS-alt")),
            1e3 * amount("S(alpha)"), 1e3 * initial("S(alpha)"), 1e3 * done("sulfur oxidation"), 1e3 * amount("H2S exported"))
        @printf("  ferrous iron oxidised %.0f mmol by the biomass, %.0f by oxygen; biomass %.2e %s at the start, %.2e at day 14, %.2e at the end\n",
            1e3 * done("biological oxidation"), 1e3 * done("oxidation by oxygen"), biomass(0.0), unit,
            biomass(min(14.0, last_day)), biomass(last_day))
        if cells
            # Net growth of the counted cells (Fig. S2), over the first count interval and
            # over the test, against the counts (observed in log10).
            counts = only(o for o in trial.problem.observations if o.name == "cells").series
            first_day, final_day = counts.times[2], counts.times[end]
            @printf("  net growth of the cells: %.2f per day over the first %.2f day (%.2f measured), factor %.1f in %.2f days (%.1f measured)\n",
                log(biomass(first_day) / biomass(0.0)) / first_day, first_day,
                log(10) * (counts.values[2] - counts.values[1]) / first_day, biomass(final_day) / biomass(0.0), final_day,
                10^(counts.values[end] - counts.values[1]))
        end
    end
end

# Checks after the calibration, on quantities that are not calibrated: the yields of
# Fig. 5 at 14 days (measured on the residues, relative to the ore) and the potassium and
# the phosphorus removed from the liquid (Fig. 7), for the tests of Fig. 3 (their series
# end with the name of the test in these figures). The minerals of the model do not hold
# all the iron nor all the sulfide sulfur of the ore (the sulfides of zinc, nickel and
# copper are outside it): the simulated yield is given with what is outside the model
# counted as intact, then as dissolved.
const ORE_IRON = 0.288193          # mol of iron in the ore of the reactor (75.3 g/kg, 0.21374 kg)
const ORE_COBALT = 0.000634697     # mol of cobalt (175 mg/kg)
const ORE_SULFIDE = 0.173973       # mol of sulfide sulfur (26.1 g/kg)

function checks(name)
    problem = campaign(name)
    directory = observations_path(first(problem.trials).problem.config)
    rows(file) = [split(line, ',') for line in readlines(joinpath(directory, file))[2:end]]
    yields = Dict((row[3], row[2]) => parse(Float64, row[4]) for row in rows("fig5_rendements_avant_inoculation_et_14j.csv") if row[1] == "apres_14_jours")
    removed = Dict((row[4], row[3]) => parse(Float64, row[5]) for row in rows("fig7_fig11_retraits_et_rendements.csv") if row[2] == "retrait_phase_liquide_pct")
    found = NamedTuple[]
    println("| Test | Quantity at day 14 | Measured | Simulated |")
    println("|---|---|---|---|")
    for (trial, simulation) in zip(problem.trials, simulate(problem, fitted(name)))
        test = replace(only(o for o in trial.problem.observations if o.name == "Eh").series.name, "Eh_" => "")
        haskey(yields, (test, "Fe")) || continue
        model = simulation.model
        elements = [e for e in model.system.elements]
        content(solid, element) = (i = findfirst(==(element), elements); i === nothing ? 0.0 : solid.elements[i])
        held(element, t) = sum(solid_amount(simulation, s.name, t) * content(s, element) for s in model.solids)
        components = species_names(trial.problem.config.system.components)
        dissolved(component, t) = aqueous_state(simulation, t).totals[findfirst(==(component), components)]
        iron(t) = dissolved("Fe+2", t) + dissolved("Fe+3", t)
        sulfide(t) = sum(solid_amount(simulation, s.name, t) * content(s, "S") for s in model.solids if s.name in ("Pyrite", "FeS-alt"))
        sulfur(t) = solid_amount(simulation, "S(alpha)", t)
        outside_iron = 1 - (held("Fe", 0.0) + iron(0.0)) / ORE_IRON
        outside_sulfide = 1 - sulfide(0.0) / ORE_SULFIDE
        for (quantity, measured, simulated, outside) in (
            ("Iron dissolved, % of that of the ore", yields[(test, "Fe")], 100 * iron(14.0) / ORE_IRON, 100 * outside_iron),
            ("Cobalt dissolved, %", yields[(test, "Co")], 100 * dissolved("Co+2", 14.0) / ORE_COBALT, 0.0),
            ("Sulfide dissolved, % of the sulfide sulfur of the ore", yields[(test, "S2-")],
                100 * (sulfide(0.0) - sulfide(14.0)) / ORE_SULFIDE, 100 * outside_sulfide),
            ("Elemental sulfur oxidised, %", yields[(test, "S0")], 100 * (1 - sulfur(14.0) / sulfur(0.0)), 0.0),
            ("Potassium removed from the liquid, %", removed[(test, "K")], 100 * (1 - dissolved("K+", 14.0) / dissolved("K+", 0.0)), 0.0),
            ("Phosphorus removed from the liquid, %", removed[(test, "P")], 100 * (1 - dissolved("H2PO4-", 14.0) / dissolved("H2PO4-", 0.0)), 0.0))
            push!(found, (; trial = trial.name, quantity, measured, simulated, outside))
            @printf("| %s | %s | %.1f | %s |
", trial.name, quantity, measured,
                outside > 0.05 ? @sprintf("%.1f to %.1f", simulated, simulated + outside) : @sprintf("%.1f", simulated))
        end
    end
    return found
end

if abspath(PROGRAM_FILE) == @__FILE__
    task = get(ARGS, 1, "report")
    option(prefix) = (i = findfirst(a -> startswith(a, prefix), ARGS); i === nothing ? nothing : ARGS[i][length(prefix)+1:end])
    if task == "fit"
        decades = option("decades=")
        candidates = option("candidates=")
        fit(ARGS[2]; starts = parse(Int, something(option("starts="), "2")),
            candidates = candidates === nothing ? nothing : parse(Int, candidates),
            from = String.(split(something(option("from="), ""), ','; keepempty = false)),
            iterations = parse(Int, something(option("iterations="), "25")), polish = !("nopolish" in ARGS),
            decades = decades === nothing ? nothing : parse(Float64, decades))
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
    elseif task == "report"
        report(ARGS[2])
    elseif task == "checks"
        checks(ARGS[2])
    else
        error("unknown task \"$task\"")
    end
end
