# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 3: calibration and sensitivity analysis of the four variants of the model.
#
#     julia --project=. examples/03_hubau_abiotic_leaching/calibrate.jl fit <variant>
#     julia --project=. -t 4 examples/03_hubau_abiotic_leaching/calibrate.jl profiles <variant> [points iterations grid]
#     julia --project=. -t 4 examples/03_hubau_abiotic_leaching/calibrate.jl sensitivity <variant>
#     julia --project=. examples/03_hubau_abiotic_leaching/calibrate.jl check <variant>
#     julia --project=. examples/03_hubau_abiotic_leaching/calibrate.jl iron <variant>
#     julia --project=. -t 4 examples/03_hubau_abiotic_leaching/calibrate.jl profile <variant> <parameter> [points]
#     julia --project=. -t 4 examples/03_hubau_abiotic_leaching/calibrate.jl fit <variant> [from=<variant>[,<variant>]] [starts=<n>]
#
# The variants are J, G, J_bio and G_bio. `fit` writes `calibration/fit_<variant>.toml`;
# `profiles` and `sensitivity` need it and write `profiles_<variant>.toml` and
# `sensitivity_<variant>.toml`. `report` prints the tables of README.md from these files.
# The measured data are read as in run.jl.

using MultiphaseReactors
using Printf
using TOML

const HERE = @__DIR__
const OUTPUT = joinpath(HERE, "calibration")
const DURATION = 24.0
const VARIANTS = ["J" => "config_J.yaml", "G" => "config.yaml",
    "J_r10" => "config_J_r10.yaml", "J_r100" => "config_J_r100.yaml",
    "J_bio" => "config_J_bio.yaml", "G_bio" => "config_G_bio.yaml",
    "J_bio_constant" => "config_J_bio_constant.yaml", "G_bio_constant" => "config_G_bio_constant.yaml",
    "G_bio_corrected" => "config_G_bio_corrected.yaml",
    "G_bio_corrected_dh0" => "config_G_bio_corrected_dh0.yaml",
    "J_bio_constant_corrected" => "config_J_bio_constant_corrected.yaml",
    "J_bio_constant_dh45" => "config_J_bio_constant_dh45.yaml",
    "J_bio_constant_dh131" => "config_J_bio_constant_dh131.yaml",
    "G_cu" => "config_G_cu.yaml", "J_cu" => "config_J_cu.yaml",
    "G_cu_n028" => "config_G_cu_n028.yaml", "J_cu_n028" => "config_J_cu_n028.yaml",
    "G_bio_carriers" => "config_G_bio_carriers.yaml",
    "G_bio_constant_carriers" => "config_G_bio_constant_carriers.yaml",
    "G_two_pools" => "config_G_two_pools.yaml", "G_bio_two_pools" => "config_G_bio_two_pools.yaml",
    "G_bio_two_pools_n05" => "config_G_bio_two_pools_n05.yaml",
    "G_bio_two_pools_low" => "config_G_bio_two_pools_low.yaml",
    "G_bio_two_pools_high" => "config_G_bio_two_pools_high.yaml",
    "G_bio_reconciled" => "config_G_bio_reconciled.yaml",
    "G_bio_carriers_reconciled" => "config_G_bio_carriers_reconciled.yaml"]
const RATE_DAYS = [1.0, 5.0, 10.0, 15.0, 20.0]
# A simulation that needs more steps than this is counted as failed.
const OPTIONS = (maxiters = 50_000,)
# The calibrations, the likelihood profiles and the Morris and Sobol analyses simulate
# hundreds to thousands of times across the bounds: they run with a solver tolerance of
# 1e-4 instead of the 1e-6 of the configuration, three to six times faster on average and
# fifty times on the slowest parameter sets. The curves at 1e-4 and at 1e-6 differ by far
# less than the estimated uncertainties of the data; run.jl simulates at 1e-6.
const FAST = (reltol = 1.0e-4,)
problem(variant; fast = false) = CalibrationProblem(load_config(joinpath(HERE, Dict(VARIANTS)[variant])),
    (0.0, DURATION); OPTIONS..., (fast ? FAST : (;))...)
number(x) = isfinite(x) ? x : string(x)

# Rates of oxidation and of reduction of the iron at time `t`, in mg of Fe per litre and
# per hour (one litre of solution taken as one kg of water): chemical oxidation by oxygen,
# biological oxidation, ferric iron consumed by the pyrite and by the ferric pathway of the
# altered sulfides, and their balance.
function iron_rates(simulation, t)
    model = simulation.model
    water = aqueous_state(simulation, t).water_mass
    per_hour(reaction) = any(r -> r.name == reaction, model.reactions) ?
                         (extent(simulation, reaction, t + 0.01) - extent(simulation, reaction, t - 0.01)) /
                         0.02 / water * 55847 / 24 : 0.0
    ferric = findfirst(==("Fe+3"), species_names(model.system.components))
    consumed(reaction) = any(r -> r.name == reaction, model.reactions) ?
                         -only(r for r in model.reactions if r.name == reaction).components[ferric] * per_hour(reaction) : 0.0
    pyrite, altered = consumed("dissolution of Pyrite"), consumed("dissolution of FeS-alt: ferric")
    chemical, biological = per_hour("oxidation by oxygen"), per_hour("biological oxidation")
    catalysed = per_hour("oxidation catalysed by copper")
    # Ferric iron released by the dissolution of the oxidised pool of the altered sulfides.
    released = -consumed("dissolution of Oxidised FeS-alt: acid")
    return (; chemical, biological, catalysed, pyrite, altered, released,
        net = chemical + biological + catalysed + released - pyrite - altered)
end

# `quick` is a check of the script in a minute: one start, two iterations.
# `from`: names of calibrated variants whose values start the calibration, for the
# parameters they share (a variant that extends another, whose optimum the multistart may
# not find from the values of its file); a later name takes precedence. `starts`: number
# of other starts, the best of 4 points per start and per calibrated parameter drawn within
# the bounds. The calibrations of the starts run on the available threads.
function fit(variant; quick = false, from = String[], starts = 2)
    p = problem(variant; fast = true)
    before = series_deviations(p, simulate(p))
    names = [q.name for q in p.parameters if q.calibrate]
    start = Dict{String,Float64}()
    for other in from, (name, value) in fitted(other)
        name in names && (start[name] = value)
    end
    # Several starts, each followed by a pattern search.
    search = quick ? multistart(p; candidates = 2, starts = 0, maxiters = 2) :
             multistart(p; candidates = max(40, 4 * starts * length(names)), starts, maxiters = 25, polish = true,
        start = collect(start))
    result = search.best
    final = simulate(p, [q.name => v for (q, v) in zip(result.parameters, result.values)])
    names = species_names(p.config.system.components)
    state = aqueous_state(final, DURATION)
    rates = [iron_rates(final, t) for t in RATE_DAYS]
    domain = only(d for d in law_domains(final) if d.reaction == "dissolution of Pyrite")
    amount(name) = any(s -> s.name == name, final.model.solids) ? solid_amount(final, name, DURATION) : 0.0
    initial(name) = first(s.initial for s in final.model.solids if s.name == name)
    by(path) = extent(final, "dissolution of FeS-alt: $path", DURATION)
    # Estimated uncertainty of each curve, in its unit: scale factor times the root mean
    # square of the reading errors of its points.
    reading = [sqrt(sum(abs2, o.sigma) / length(o.sigma)) for o in p.observations]
    output = Dict{String,Any}(
        "potassium_mmol_per_kg" => 1e3 * state.totals[findfirst(==("K+"), names)] / state.water_mass,
        "rate_days" => RATE_DAYS,
        "oxidation_chemical_mg_L_h" => [r.chemical for r in rates],
        "oxidation_biological_mg_L_h" => [r.biological for r in rates],
        "oxidation_catalysed_mg_L_h" => [r.catalysed for r in rates],
        "ferric_released_by_oxidised_pool_mg_L_h" => [r.released for r in rates],
        "oxidised_pool_dissolved_percent" => any(q -> q.name == "Oxidised FeS-alt", final.model.solids) ?
            100 * (1 - amount("Oxidised FeS-alt") / initial("Oxidised FeS-alt")) : 0.0,
        "ferric_consumed_by_pyrite_mg_L_h" => [r.pyrite for r in rates],
        "ferric_consumed_by_altered_sulfides_mg_L_h" => [r.altered for r in rates],
        "altered_sulfides_dissolved_percent" => 100 * (1 - amount("FeS-alt") / initial("FeS-alt")),
        "altered_sulfides_by_acid_mmol" => 1e3 * by("acid"),
        "altered_sulfides_by_ferric_mmol" => 1e3 * by("ferric"),
        "sulfide_dissolved_percent" => 100 * (2 * (initial("Pyrite") - amount("Pyrite")) + initial("FeS-alt") - amount("FeS-alt")) / 0.17397,
        "oxidation_net_mg_L_h" => [r.net for r in rates],
        "log10_ratio_range" => collect(log10.(domain.ratio)),
        "time_outside_law_domain" => domain.outside,
        "pyrite_conversion_percent" => 100 * (1 - amount("Pyrite") / initial("Pyrite")),
        "elemental_sulfur_mol" => amount("S(alpha)"),
        "hydrogen_sulfide_exported_mol" => amount("H2S exported"),
        "parameters" => [q.name for q in result.parameters],
        "start" => result.initial, "values" => result.values,
        "lower" => [q.lower for q in result.parameters], "upper" => [q.upper for q in result.parameters],
        "interval_low" => number.(first.(result.intervals)), "interval_high" => number.(last.(result.intervals)),
        "at_bound" => result.at_bound, "objective" => result.objective,
        "initial_objective" => result.initial_objective, "points" => result.points,
        "aic" => result.aic, "bic" => result.bic, "evaluations" => sum(r.evaluations for r in search.results),
        "converged" => result.converged, "gradient" => string(result.gradient),
        "weighting" => string(result.weighting),
        "scale_factors" => last.(result.scales), "reading_error" => reading,
        "estimated_uncertainty" => last.(result.scales) .* reading,
        "objective_of_each_start" => [r.objective for r in search.results],
        "values_of_each_start" => [r.values for r in search.results],
        "correlation" => [number.(result.correlation[i, :]) for i in axes(result.correlation, 1)],
        "series" => [name for (name, _) in result.series],
        "rms_before" => [d.rms for (_, d) in before], "rms_after" => [d.rms for (_, d) in result.series],
        "weighted_before" => [d.weighted for (_, d) in before],
        "weighted_after" => [d.weighted for (_, d) in result.series])
    for q in result.parameters
        q.prior === nothing && continue
        output["prior_" * q.name] = Dict{String,Any}("center" => q.prior[1], "sd" => q.prior[2])
    end
    show(stdout, MIME"text/plain"(), result)
    println()
    mkpath(OUTPUT)
    open(io -> TOML.print(io, output), joinpath(OUTPUT, "fit_$variant.toml"), "w")
end

# Calibrated values of a variant, read from the file written by `fit`.
function fitted(variant)
    entry = TOML.parsefile(joinpath(OUTPUT, "fit_$variant.toml"))
    return [name => Float64(value) for (name, value) in zip(entry["parameters"], entry["values"])]
end

# `points` values per parameter, `iterations` of each calibration, `grid` values per axis of
# the crossed profile. The calibrations of the profiles start from the optimum and have no
# pattern search (it would cost about 300 simulations per point).
function profiles(variant; points = 5, iterations = 10, grid = 3)
    p = problem(variant; fast = true)
    result = calibrate(p; start = fitted(variant), maxiters = 3, polish = true)
    output = Dict{String,Any}("objective" => result.objective)
    for parameter in result.parameters
        profile = likelihood_profile(p, result, parameter.name; points, maxiters = iterations)
        output[parameter.name] = Dict{String,Any}("values" => profile.values,
            "objective" => number.(profile.objective), "threshold" => profile.threshold,
            "estimates" => [Dict{String,Any}(name => value for (name, value) in point) for point in profile.estimates],
            "interval" => collect(profile.interval), "bounded" => collect(profile.bounded))
        @printf("%-10s interval [%.3g, %.3g], bounded below %s, above %s\n", parameter.name,
            profile.interval..., profile.bounded...)
    end
    # Crossed profile of the sulfur coproduct (sulfate yield) and of the acidity factor:
    # the other parameters are calibrated again at each point of the grid.
    sulfur = only(q for q in p.parameters if q.name == "sulfur")
    crossed = problem(variant; fast = true)
    acidity = only(q for q in crossed.parameters if q.name == "acidity")
    first_axis = collect(range(sulfur.lower, sulfur.upper; length = grid))
    second_axis = exp.(range(log(acidity.lower), log(acidity.upper); length = grid))
    objectives = fill(NaN, length(first_axis), length(second_axis))
    best = Dict(q.name => v for (q, v) in zip(result.parameters, result.values))
    Threads.@threads for index in collect(CartesianIndices(objectives))
        i, j = Tuple(index)
        objectives[i, j] = try
            crossed = with_values(p.config, [sulfur.path => first_axis[i]])
            inner = CalibrationProblem(crossed, p.tspan; OPTIONS..., FAST...)
            calibrate(inner; start = best, fixed = ["acidity" => second_axis[j]], quiet = true,
                maxiters = iterations).objective
        catch
            NaN
        end
    end
    output["crossed"] = Dict{String,Any}("sulfur" => first_axis, "acidity" => second_axis,
        "objective" => [number.(objectives[i, :]) for i in axes(objectives, 1)])
    open(io -> TOML.print(io, output), joinpath(OUTPUT, "profiles_$variant.toml"), "w")
end

# Likelihood profile of one parameter of a calibrated variant, on `points` values across its
# bounds; written to `profile_<variant>_<parameter>.toml`.
function profile(variant, name; points = 8, iterations = 10)
    p = problem(variant; fast = true)
    result = calibrate(p; start = fitted(variant), maxiters = 1, quiet = true)
    found = likelihood_profile(p, result, name; points, maxiters = iterations)
    for (value, objective) in zip(found.values, found.objective)
        @printf("%s = %-8.4g objective %.2f%s\n", name, value, objective, objective <= found.threshold ? "" : "   above the 95 % threshold")
    end
    @printf("95 %% interval within [%.4g, %.4g]; bounded below %s, above %s\n", found.interval..., found.bounded...)
    output = Dict{String,Any}("parameter" => name, "values" => found.values, "objective" => number.(found.objective),
        "threshold" => found.threshold, "interval" => collect(found.interval), "bounded" => collect(found.bounded),
        "estimates" => [Dict{String,Any}(k => v for (k, v) in point) for point in found.estimates])
    open(io -> TOML.print(io, output), joinpath(OUTPUT, "profile_$(variant)_$name.toml"), "w")
end

# The calibrations run at a tolerance of 1e-4: the calibrated set and the two ends of each
# likelihood profile are evaluated again at 1e-6. A difference of more than one unit of
# objective would call for a calibration at the tighter tolerance.
function check(variant)
    loose, tight = problem(variant; fast = true), problem(variant)
    rows = Dict{String,Any}[]
    evaluate(label, values) = push!(rows, Dict{String,Any}("point" => label,
        "objective_1e-4" => number(calibration_objective(loose, values)),
        "objective_1e-6" => number(calibration_objective(tight, values))))
    evaluate("calibrated", fitted(variant))
    file = joinpath(OUTPUT, "profiles_$variant.toml")
    if isfile(file)
        for (name, profile) in sort!(collect(TOML.parsefile(file)); by = first)
            profile isa AbstractDict && haskey(profile, "estimates") || continue
            for i in (firstindex(profile["values"]), lastindex(profile["values"]))
                isempty(profile["estimates"][i]) && continue
                evaluate(@sprintf("%s = %.3g", name, profile["values"][i]),
                    [k => Float64(v) for (k, v) in profile["estimates"][i]])
            end
        end
    end
    for row in rows
        @printf("%-26s %-22s 1e-4: %8.2f   1e-6: %8.2f\n", variant, row["point"], row["objective_1e-4"], row["objective_1e-6"])
    end
    open(io -> TOML.print(io, Dict("points" => rows)), joinpath(OUTPUT, "tolerance_$variant.toml"), "w")
end

# Balance of the dissolved iron of a calibrated variant over the test, in mmol: what each
# reaction brings to the solution (negative: removes), and the mean deviation of the
# potential per week. A source and a sink that both move much more iron than what stays
# dissolved form a cycle that the dissolved iron alone does not identify.
function iron(variant)
    p = problem(variant; fast = true)
    simulation = simulate(p, fitted(variant))
    model = simulation.model
    names = species_names(model.system.components)
    ferrous, ferric = findfirst(==("Fe+2"), names), findfirst(==("Fe+3"), names)
    dissolved(t) = (state = aqueous_state(simulation, t); 1e3 * (state.totals[ferrous] + state.totals[ferric]))
    @printf("%s: dissolved iron %.1f mmol at the start, %.1f at day %g\n", variant, dissolved(0.0), dissolved(DURATION), DURATION)
    total = 0.0
    for reaction in model.reactions
        net = reaction.components[ferrous] + reaction.components[ferric]
        net == 0 && continue
        moved = 1e3 * net * extent(simulation, reaction.name, DURATION)
        total += moved
        abs(moved) > 0.05 && @printf("  %-45s %+8.1f mmol\n", reaction.name, moved)
    end
    @printf("  %-45s %+8.1f mmol (dissolved: %+.1f)\n", "sum", total, dissolved(DURATION) - dissolved(0.0))
    potential = only(o for o in p.observations if o.name == "Eh")
    for (first_day, last_day) in ((0.0, 7.5), (7.5, 16.5), (16.5, 24.0))
        deviations = [observe(potential.operator, simulation, t) - value
                      for (t, value) in zip(potential.series.times, potential.series.values) if first_day <= t < last_day]
        @printf("  Eh, days %g to %g: mean deviation %+.0f mV\n", first_day, last_day, sum(deviations) / length(deviations))
    end
    # Checks after the calibration, on quantities that are not calibrated: elemental sulfur
    # and its origin, sulfide sulfur dissolved (Fig. 11 gives 80.9 %, on the residue), and
    # the ferric iron that the pyrite consumes against the ferrous iron oxidised.
    values = Dict(fitted(variant))
    amount(name) = solid_amount(simulation, name, DURATION)
    initial(name) = first(q.initial for q in model.solids if q.name == name)
    done(name) = any(r -> r.name == name, model.reactions) ? extent(simulation, name, DURATION) : 0.0
    pyrite = initial("Pyrite") - amount("Pyrite")
    altered = initial("FeS-alt") - amount("FeS-alt")
    from_altered = get(values, "sulfur_acid", 1.0) * done("dissolution of FeS-alt: acid") + done("dissolution of FeS-alt: ferric")
    @printf("  Elemental sulfur formed %.1f mmol (11.3 measured): %.1f from the pyrite, %.1f from the altered sulfides; H2S exported %.1f mmol\n",
        1e3 * amount("S(alpha)"), 1e3 * (amount("S(alpha)") - from_altered), 1e3 * from_altered, 1e3 * amount("H2S exported"))
    sulfide, modelled = 2 * pyrite + altered, 2 * initial("Pyrite") + initial("FeS-alt")
    @printf("  Pyrite dissolved %.1f mmol (%.0f %%), altered sulfides %.1f mmol (%.0f %%)\n", 1e3 * pyrite,
        100 * pyrite / initial("Pyrite"), 1e3 * altered, 100 * altered / initial("FeS-alt"))
    @printf("  Sulfide sulfur dissolved %.1f mmol: %.0f %% of the %.1f mmol modelled, %.0f %% of the 174.0 mmol of the ore (Fig. 11: 80.9 %%)\n",
        1e3 * sulfide, 100 * sulfide / modelled, 1e3 * modelled, 100 * sulfide / 0.1740)
    pyrite_reaction = only(r for r in model.reactions if r.name == "dissolution of Pyrite")
    consumed = -pyrite_reaction.components[ferric] * done("dissolution of Pyrite")
    oxidised = done("oxidation by oxygen") + done("biological oxidation") + done("oxidation catalysed by copper")
    @printf("  Ferric iron consumed by the pyrite %.1f mmol, of %.1f mmol of ferrous iron oxidised (%.1f by oxygen, %.1f by the supplementary term)\n",
        1e3 * consumed, 1e3 * oxidised, 1e3 * done("oxidation by oxygen"), 1e3 * (oxidised - done("oxidation by oxygen")))
end

function sensitivity(variant)
    # Every parameter is varied across its bounds: the calibrated values are not used.
    p = problem(variant; fast = true)
    screening = morris(p; trajectories = 10)
    indices = sobol(p; samples = 256, bootstrap = 500)
    matrix(m) = [number.(m[i, :]) for i in axes(m, 1)]
    output = Dict{String,Any}("parameters" => screening.names, "outputs" => screening.outputs,
        "morris_mu_star" => matrix(screening.mu_star), "morris_sigma" => matrix(screening.sigma),
        "morris_simulations" => screening.simulations, "morris_failed" => screening.failed,
        "sobol_first" => matrix(indices.first_order), "sobol_total" => matrix(indices.total),
        "sobol_first_low" => matrix(first.(indices.first_order_interval)),
        "sobol_first_high" => matrix(last.(indices.first_order_interval)),
        "sobol_total_low" => matrix(first.(indices.total_interval)),
        "sobol_total_high" => matrix(last.(indices.total_interval)),
        "sobol_simulations" => indices.simulations, "sobol_failed" => indices.failed)
    open(io -> TOML.print(io, output), joinpath(OUTPUT, "sensitivity_$variant.toml"), "w")
    total = length(screening.outputs)
    println("Parameter    Morris mu*   Sobol first [95 %]        Sobol total [95 %]      (output: total)")
    for (i, name) in enumerate(screening.names)
        @printf("%-12s %10.3g   %6.3f [%6.3f, %6.3f]   %6.3f [%6.3f, %6.3f]\n", name,
            screening.mu_star[i, total], indices.first_order[i, total],
            indices.first_order_interval[i, total]..., indices.total[i, total],
            indices.total_interval[i, total]...)
    end
end

# Tables of the results, in Markdown, from the files written by the other tasks.
function report()
    fits = [variant => TOML.parsefile(joinpath(OUTPUT, "fit_$variant.toml")) for (variant, _) in VARIANTS
            if isfile(joinpath(OUTPUT, "fit_$variant.toml"))]
    short(x) = x isa AbstractString ? "-" : @sprintf("%.3g", x)
    println("| Variant | Free parameters | Objective | AIC | BIC | Eh (mV) | H (mmol) | Co (%) | Fe (mg/L) | S0 (mmol) | Acidity factor | Co in FeS-alt (mg/kg) | S0 fraction of the acid pathway | Co in other carriers (mg/kg) | Co in the oxidised pool (mg/kg) |")
    println("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    interval(fit, name, scale = 1.0) = begin
        i = findfirst(==(name), fit["parameters"])
        i === nothing && return "-"
        low, high = fit["interval_low"][i], fit["interval_high"][i]
        string(@sprintf("%.3g", fit["values"][i] / scale), fit["at_bound"][i] ? " (bound)" :
               low isa AbstractString ? "" : @sprintf(" (%.3g to %.3g)", low / scale, high / scale))
    end
    for (variant, fit) in sort(fits; by = f -> last(f)["aic"])
        @printf("| %s | %d | %.1f | %.1f | %.1f | %s | %s | %s | %s | %s | %s |\n", variant, length(fit["parameters"]),
            fit["objective"], fit["aic"], fit["bic"],
            join((@sprintf("%.3g -> %.3g", b, a) for (b, a) in zip(fit["rms_before"], fit["rms_after"])), " | "),
            interval(fit, "acidity", 0.325235),
            interval(fit, "cobalt_altered" in fit["parameters"] ? "cobalt_altered" : "cobalt"), interval(fit, "sulfur_acid"),
            interval(fit, "carriers"), interval(fit, "cobalt_oxidised"))
    end
    println("\nSolids at day 24:\n")
    println("| Variant | Pyrite dissolved (%) | FeS-alt dissolved (%) | by the acid (mmol) | by ferric iron (mmol) | Sulfide dissolved (%) | S0 formed (mmol) | H2S exported (mmol) | K (mmol/kg) | Oxidised pool dissolved (%) |")
    println("|---|---|---|---|---|---|---|---|---|---|")
    for (variant, fit) in sort(fits; by = f -> last(f)["aic"])
        @printf("| %s | %.0f | %.0f | %.1f | %.1f | %.0f | %.1f | %.1f | %.3g | %.0f |\n", variant, fit["pyrite_conversion_percent"],
            fit["altered_sulfides_dissolved_percent"], fit["altered_sulfides_by_acid_mmol"],
            fit["altered_sulfides_by_ferric_mmol"], fit["sulfide_dissolved_percent"],
            1e3 * fit["elemental_sulfur_mol"], 1e3 * get(fit, "hydrogen_sulfide_exported_mol", 0.0),
            fit["potassium_mmol_per_kg"], get(fit, "oxidised_pool_dissolved_percent", 0.0))
    end
    println("\nEstimated uncertainty of each curve (reading error times its scale factor):\n")
    println("| Variant | Eh (mV) | H (mmol) | Co (%) | Fe (mg/L) | S0 (mmol) |")
    println("|---|---|---|---|---|---|")
    for (variant, fit) in sort(fits; by = f -> last(f)["aic"])
        println("| ", variant, " | ", join((@sprintf("%.3g (x%.1f)", u, f) for (u, f) in
                                           zip(fit["estimated_uncertainty"], fit["scale_factors"])), " | "), " |")
    end
    println("\nOxidation of ferrous iron and consumption of ferric iron by the sulfides, mg/L/h, at days ",
        join((@sprintf("%.0f", d) for d in RATE_DAYS), ", "), ":\n")
    println("| Variant | Oxidation by oxygen | Biological oxidation | Oxidation catalysed by copper | Ferric iron released by the oxidised pool | Ferric iron consumed by the pyrite | by the altered sulfides | Net | log10 Fe(III)/Fe(II) |")
    println("|---|---|---|---|---|---|---|---|---|")
    for (variant, fit) in sort(fits; by = f -> last(f)["aic"])
        row(key) = join((@sprintf("%.2g", x) for x in get(fit, key, zeros(length(RATE_DAYS)))), ", ")
        @printf("| %s | %s | %s | %s | %s | %s | %s | %s | %.2f to %.2f |\n", variant, row("oxidation_chemical_mg_L_h"),
            row("oxidation_biological_mg_L_h"), row("oxidation_catalysed_mg_L_h"),
            row("ferric_released_by_oxidised_pool_mg_L_h"), row("ferric_consumed_by_pyrite_mg_L_h"),
            row("ferric_consumed_by_altered_sulfides_mg_L_h"), row("oxidation_net_mg_L_h"), fit["log10_ratio_range"]...)
    end
    for (variant, fit) in fits
        profile_file = joinpath(OUTPUT, "profiles_$variant.toml")
        profiles = isfile(profile_file) ? TOML.parsefile(profile_file) : Dict{String,Any}()
        println("\n", variant, ": objectives of the starts ",
            join((@sprintf("%.0f", o) for o in fit["objective_of_each_start"]), ", "))
        # The profile has few points: the interval is between the nearest points of the
        # grid that are above the threshold on each side (or the bound of the parameter).
        bracket(profile, lower, upper) = begin
            inside = findall(x -> x isa Real && x <= profile["threshold"], profile["objective"])
            low = first(inside) == 1 ? lower : profile["values"][first(inside)-1]
            high = last(inside) == length(profile["values"]) ? upper : profile["values"][last(inside)+1]
            @sprintf("%.3g to %.3g", low, high)
        end
        println("\n| Parameter | Bounds | Value | 95 % interval, linearised | 95 % interval, profile: within | Bounded by the data (below, above) |")
        println("|---|---|---|---|---|---|")
        for (i, name) in enumerate(fit["parameters"])
            profile = get(profiles, name, nothing)
            @printf("| %s | %.3g to %.3g | %.3g%s | %s to %s | %s | %s |\n", name, fit["lower"][i], fit["upper"][i],
                fit["values"][i], fit["at_bound"][i] ? " (on a bound)" : "", short(fit["interval_low"][i]),
                short(fit["interval_high"][i]),
                profile === nothing ? "-" : bracket(profile, fit["lower"][i], fit["upper"][i]),
                profile === nothing ? "-" : join((b ? "yes" : "no" for b in profile["bounded"]), ", "))
        end
        if haskey(profiles, "crossed")
            crossed = profiles["crossed"]
            println("\nObjective, sulfur coproduct (rows) against acidity factor of the oxidation (columns):\n")
            println("| S0 per pyrite (sulfate yield) | ", join((@sprintf("%.2f", a / first(crossed["acidity"])) for a in crossed["acidity"]), " | "), " |")
            println("|---", "|---"^length(crossed["acidity"]), "|")
            for (value, row) in zip(crossed["sulfur"], crossed["objective"])
                println("| ", @sprintf("%.2f (%.2f)", value, 1 - value / 2), " | ", join((short(x) for x in row), " | "), " |")
            end
        end
        sensitivity_file = joinpath(OUTPUT, "sensitivity_$variant.toml")
        isfile(sensitivity_file) || continue
        sens = TOML.parsefile(sensitivity_file)
        for (q, output) in enumerate(sens["outputs"])
            println("\nSensitivity of the weighted deviation, output ", output, " (", sens["sobol_simulations"],
                " simulations, ", sens["sobol_failed"], " base samples lost):\n")
            println("| Parameter | Morris mu* | Morris sigma | Sobol first order [95 %] | Sobol total [95 %] |")
            println("|---|---|---|---|---|")
            for (i, name) in enumerate(sens["parameters"])
                @printf("| %s | %.3g | %.3g | %.2f [%.2f, %.2f] | %.2f [%.2f, %.2f] |\n", name,
                    sens["morris_mu_star"][i][q], sens["morris_sigma"][i][q], sens["sobol_first"][i][q],
                    sens["sobol_first_low"][i][q], sens["sobol_first_high"][i][q], sens["sobol_total"][i][q],
                    sens["sobol_total_low"][i][q], sens["sobol_total_high"][i][q])
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    task = get(ARGS, 1, "fit")
    task == "fit" ? fit(ARGS[2]; quick = "quick" in ARGS,
        from = String[v for a in ARGS if startswith(a, "from=") for v in split(a[6:end], ',')],
        starts = something(findfirst(a -> startswith(a, "starts="), ARGS) === nothing ? nothing :
                           parse(Int, ARGS[findfirst(a -> startswith(a, "starts="), ARGS)][8:end]), 2)) :
    task == "profiles" ? (length(ARGS) > 2 ? profiles(ARGS[2]; points = parse(Int, ARGS[3]),
        iterations = parse(Int, ARGS[4]), grid = parse(Int, ARGS[5])) : profiles(ARGS[2])) :
    task == "check" ? check(ARGS[2]) : task == "iron" ? iron(ARGS[2]) :
    task == "profile" ? profile(ARGS[2], ARGS[3]; points = length(ARGS) > 3 ? parse(Int, ARGS[4]) : 8) : task == "sensitivity" ? sensitivity(ARGS[2]) : task == "report" ? report() : error("unknown task \"$task\"")
end
