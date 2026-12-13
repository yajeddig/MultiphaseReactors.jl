# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 4, step B: the decisive test. The test in acidified water of example 3 is
# calibrated again with the biology of the tests of step A (calibration/fit_55.toml), for
# three forms of its biomass, with or without an oxidation catalysed by dissolved copper.
#
#     julia --project=. -t 4 examples/04_hubau_bioleaching/decisive.jl fit <form> <biology> [variant=<name>] [starts=<n>] [from=<form>_<biology>] [set=<parameter>:<value>,...]
#     julia --project=. examples/04_hubau_bioleaching/decisive.jl diagnose
#     julia --project=. examples/04_hubau_bioleaching/decisive.jl report
#     julia --project=. examples/04_hubau_bioleaching/decisive.jl saturation <form> <biology>
#
# `<form>` of the imposed biomass: `exponential`, `constant` or `linear` (config_B*.yaml).
# `<biology>`:
# - `free`: activity per gene copy calibrated, half-saturation of step A;
# - `fixed`: activity per gene copy and half-saturation of step A;
# - `copper`: as `fixed`, plus the oxidation catalysed by copper, its constant calibrated.
# `<variant>`, with the exponential biomass and `copper` (config_B_cu_<variant>.yaml):
# - `sink`: schwertmannite with a calibrated constant as the sink of ferric iron;
# - `sink_free`: the same without the prior on that constant;
# - `sulfur`: the hydrogen sulfide of the acid pathway reduces ferric iron;
# - `sink_sulfur`: both.
# `fit` writes `calibration/fit_B_<form>_<biology>[_<variant>].toml`. The other parameters
# start from the optimum of example 3 (reconciled masses and other carriers of cobalt), or
# from the calibration named by `from` (a free activity then starts from the activity of
# that calibration); `set` gives other starting values. `diagnose` simulates the stored calibrations again and writes their
# balances into their files, without calibrating. `saturation` gives the saturation index
# of schwertmannite when ferric sulfate is added to the solution of a calibration. The
# measured data are read as in example 3.

using MultiphaseReactors
using Printf
using TOML

const HERE = @__DIR__
const OUTPUT = joinpath(HERE, "calibration")
const EXAMPLE_3 = joinpath(HERE, "..", "03_hubau_abiotic_leaching", "calibration", "fit_G_bio_carriers_reconciled.toml")
const DURATION = 24.0
const FORMS = ("exponential", "constant", "linear")
const BIOLOGIES = ("free", "fixed", "copper")
const VARIANTS = ("", "sink", "sink_free", "sulfur", "sink_sulfur")
const WEEKS = [(0.0, 7.0), (7.0, 14.0), (14.0, 21.0), (21.0, 24.1)]
const DAYS = [1.0, 3.0, 7.0, 10.0, 14.0, 17.0, 21.0, 24.0]        # days of the saturation indices
const MINERALS = ("Schwertmannite", "Jarosite(K)", "Goethite")
number(x) = isfinite(x) ? x : string(x)

stored(file) = (entry = TOML.parsefile(file); Dict{String,Float64}(zip(entry["parameters"], Float64.(entry["values"]))))
output_file(form, biology, variant = "") = joinpath(OUTPUT, "fit_B_$(form)_$biology" * (isempty(variant) ? "" : "_" * variant) * ".toml")

# Calibration problem of a form of the biomass: the half-saturation, and the activity per
# copy unless it is `free`, take the values of step A and are not calibrated.
function problem(form, biology, variant = "")
    form in FORMS && biology in BIOLOGIES || error("unknown form \"$form\" or biology \"$biology\"")
    variant in VARIANTS || error("unknown variant \"$variant\"")
    isempty(variant) || (form == "exponential" && biology == "copper") || error("the variants go with `exponential copper`")
    file = "config_B" * (form == "exponential" ? "" : "_" * form) * (biology == "copper" ? "_cu" : "") *
           (isempty(variant) ? "" : "_" * variant) * ".yaml"
    step_a = stored(joinpath(OUTPUT, "fit_55.toml"))
    values = ["biology/Ks" => step_a["half_saturation"]]
    biology == "free" || push!(values, "biology/mu_max" => step_a["activity"])
    result = CalibrationProblem(with_values(load_config(joinpath(HERE, file)), values), (0.0, DURATION);
        maxiters = 50_000, reltol = 1.0e-4)
    biology == "free" || filter!(p -> p.name != "biology", result.parameters)
    return result
end

# Mean rate of a reaction between two days, in mg of iron per litre and per hour (one
# litre of solution taken as one kg of water).
function rate(simulation, reaction, from, to)
    any(r -> r.name == reaction, simulation.model.reactions) || return 0.0
    water = aqueous_state(simulation, (from + to) / 2).water_mass
    return (extent(simulation, reaction, to) - extent(simulation, reaction, from)) / (to - from) / water * 55847 / 24
end

# Mean residual of a measured series (simulated less measured), week by week.
function weekly(p, simulation, name)
    series = only(o for o in p.observations if o.name == name)
    residual = [observe(series.operator, simulation, t) - v for (t, v) in zip(series.series.times, series.series.values)]
    parts = [[r for (t, r) in zip(series.series.times, residual) if low <= t < high] for (low, high) in WEEKS]
    return [isempty(w) ? 0.0 : sum(w) / length(w) for w in parts], [isempty(w) ? 0.0 : sqrt(sum(abs2, w) / length(w)) for w in parts]
end

# Balances of a simulation: sulfur, cobalt and iron of each solid, saturation indices.
function balances(p, simulation)
    model = simulation.model
    elements = [e for e in model.system.elements]
    content(solid, element) = (i = findfirst(==(element), elements); i === nothing ? 0.0 : solid.elements[i])
    amount(name, t) = solid_amount(simulation, name, t)
    start = aqueous_state(simulation, 0.0)
    components = [c.name for c in start.system.components]
    total(state, component) = state.totals[findfirst(==(component), components)]
    # Cobalt of the reactor at the start: in solution, and in each solid that carries some.
    carriers = [s for s in model.solids if content(s, "Co") > 0]
    cobalt = total(start, "Co+2") + sum(amount(s.name, 0.0) * content(s, "Co") for s in carriers)
    states = [aqueous_state(simulation, t) for t in DAYS]
    return Dict{String,Any}(
        "iron_mean_residual" => weekly(p, simulation, "Fe")[1],
        "elemental_sulfur_mmol" => 1e3 * amount("S(alpha)", DURATION),
        "hydrogen_sulfide_exported_mmol" => 1e3 * amount("H2S exported", DURATION),
        "pyrite_dissolved_percent" => 100 * (1 - amount("Pyrite", DURATION) / amount("Pyrite", 0.0)),
        "cobalt_soluble_at_the_start_percent" => 100 * total(start, "Co+2") / cobalt,
        "cobalt_carriers" => [s.name for s in carriers],
        "cobalt_share_percent" => [100 * amount(s.name, 0.0) * content(s, "Co") / cobalt for s in carriers],
        "cobalt_dissolved_percent" => [100 * (amount(s.name, 0.0) - amount(s.name, DURATION)) * content(s, "Co") / cobalt for s in carriers],
        # Iron taken from the solution by each solid over the test (negative: released), mmol.
        "iron_solids" => [s.name for s in model.solids if content(s, "Fe") > 0],
        "iron_taken_mmol" => [1e3 * (amount(s.name, DURATION) - amount(s.name, 0.0)) * content(s, "Fe") for s in model.solids if content(s, "Fe") > 0],
        "saturation_days" => DAYS,
        "saturation_index" => Dict{String,Any}(mineral => [saturation_index(state, mineral) for state in states] for mineral in MINERALS),
        "ferric_iron_mmol_kg" => [1e3 * total(state, "Fe+3") / state.water_mass for state in states],
        "ferrous_iron_mmol_kg" => [1e3 * total(state, "Fe+2") / state.water_mass for state in states])
end

# Stored calibrations simulated again, their balances written into their files.
function diagnose()
    for form in FORMS, biology in BIOLOGIES, variant in VARIANTS
        file = output_file(form, biology, variant)
        isfile(file) || continue
        entry = TOML.parsefile(file)
        p = problem(form, biology, variant)
        simulation = simulate(p, entry["parameters"] .=> Float64.(entry["values"]))
        merge!(entry, balances(p, simulation))
        open(io -> TOML.print(io, entry), file, "w")
        println("balances written: ", basename(file))
    end
end

# Saturation index of schwertmannite when ferric sulfate is added to the solution of a
# stored calibration at a given day, the pH being brought back to its value with sulfuric
# acid: the concentration of ferric iron at which it would saturate, if there is one.
function saturation(form, biology; day = DURATION, added = [0.0, 0.01, 0.03, 0.1, 0.3, 1.0, 2.0, 4.0])
    p = problem(form, biology)
    entry = TOML.parsefile(output_file(form, biology))
    state = aqueous_state(simulate(p, entry["parameters"] .=> Float64.(entry["values"])), day)
    components = [c.name for c in state.system.components]
    index(component) = findfirst(==(component), components)
    reagent = zeros(length(components))
    reagent[index("H+")], reagent[index("SO4-2")] = 2.0, 1.0
    target = -state.ln_activities[index("H+")] / log(10)
    @printf("%s, %s, day %g: pH %.2f, %.0f mmol/kg of sulfate\n\n", form, biology, day, target, 1e3 * state.totals[index("SO4-2")] / state.water_mass)
    println("| Fe(III) added as sulfate (mol/kg) | Fe(III) (mmol/kg) | Ionic strength (mol/kg) | Activity of Fe+3 over Fe(III) | Saturation index: schwertmannite | goethite |")
    println("|---|---|---|---|---|---|")
    for x in added
        totals = copy(state.totals)
        totals[index("Fe+3")] += x * state.water_mass
        totals[index("SO4-2")] += 1.5 * x * state.water_mass
        found = speciate(SpeciationProblem(state.system, p.config.model, totals; temperature = state.temperature,
            water_mass = state.water_mass, logk_source = state.logk_source, pH = target, reagent))
        ferric = found.totals[index("Fe+3")] / found.water_mass
        @printf("| %g | %.1f | %.2f | %.1e | %.2f | %.2f |\n", x, 1e3 * ferric, ionic_strength(found),
            exp(found.ln_activities[index("Fe+3")]) / ferric, saturation_index(found, "Schwertmannite"), saturation_index(found, "Goethite"))
    end
end

function fit(form, biology; variant = "", starts = 2, from = nothing, set = Pair{String,Float64}[])
    p = problem(form, biology, variant)
    names = [q.name for q in p.parameters if q.calibrate]
    values = from === nothing ? stored(EXAMPLE_3) : stored(joinpath(OUTPUT, "fit_B_$from.toml"))
    # From a calibration with the activity of step A, a free activity starts from it.
    from === nothing || get!(values, "biology", TOML.parsefile(joinpath(OUTPUT, "fit_B_$from.toml"))["activity_per_copy"])
    merge!(values, Dict(set))                           # starting values given on the command line
    start = [name => values[name] for name in names if haskey(values, name)]
    search = multistart(p; candidates = max(40, 4 * starts * length(names)), starts, maxiters = 25, polish = true, start)
    result = search.best
    final = simulate(p, [q.name => v for (q, v) in zip(result.parameters, result.values)])
    # Residuals of the potential (simulated less measured, mV), week by week.
    mean_residual, rms_residual = weekly(p, final, "Eh")
    periods = [(7.5, 16.5), (13.5, 14.5), (23.0, 24.0)]
    output = Dict{String,Any}(
        "form" => form, "biology" => biology, "variant" => variant,
        "activity_per_copy" => biology == "free" ? result.values[findfirst(==("biology"), [q.name for q in result.parameters])] :
                               stored(joinpath(OUTPUT, "fit_55.toml"))["activity"],
        "half_saturation" => stored(joinpath(OUTPUT, "fit_55.toml"))["half_saturation"],
        "parameters" => [q.name for q in result.parameters], "values" => result.values, "start" => result.initial,
        "lower" => [q.lower for q in result.parameters], "upper" => [q.upper for q in result.parameters],
        "interval_low" => number.(first.(result.intervals)), "interval_high" => number.(last.(result.intervals)),
        "at_bound" => result.at_bound, "objective" => result.objective, "points" => result.points,
        "aic" => result.aic, "bic" => result.bic, "converged" => result.converged,
        "evaluations" => sum(r.evaluations for r in search.results),
        "objective_of_each_start" => [r.objective for r in search.results],
        "series" => first.(result.series), "rms" => [d.rms for (_, d) in result.series],
        "scale_factors" => last.(result.scales),
        "potential_weeks" => [collect(week) for week in WEEKS],
        "potential_mean_residual" => mean_residual,
        "potential_rms_residual" => rms_residual,
        "rate_periods" => [collect(period) for period in periods],
        "oxidation_biological_mg_L_h" => [rate(final, "biological oxidation", period...) for period in periods],
        "oxidation_by_oxygen_mg_L_h" => [rate(final, "oxidation by oxygen", period...) for period in periods],
        "oxidation_by_copper_mg_L_h" => [rate(final, "oxidation catalysed by copper", period...) for period in periods],
        "biological_oxidation_mmol" => 1e3 * extent(final, "biological oxidation", DURATION))
    merge!(output, balances(p, final))
    for q in result.parameters
        q.prior === nothing || (output["prior_" * q.name] = Dict{String,Any}("center" => q.prior[1], "sd" => q.prior[2]))
    end
    show(stdout, MIME"text/plain"(), result)
    println()
    mkpath(OUTPUT)
    open(io -> TOML.print(io, output), output_file(form, biology, variant), "w")
end

# Tables of the calibrations that have been run.
function report()
    reference = TOML.parsefile(EXAMPLE_3)
    @printf("Example 3, exponential biomass, activity free, half-saturation 1e-4 mol/kg: objective %.1f, AIC %.1f\n\n",
        reference["objective"], reference["aic"])
    entries = [(form, isempty(variant) ? biology : biology * ", " * variant, TOML.parsefile(output_file(form, biology, variant)))
               for form in FORMS for biology in BIOLOGIES for variant in VARIANTS if isfile(output_file(form, biology, variant))]
    println("| Biomass | Biology | Activity per copy | Objective | AIC | Above the free activity | Potential (mV) | Acid (mmol) | Cobalt (%) | Iron (mg/L) |")
    println("|---|---|---|---|---|---|---|---|---|---|")
    for (form, label, entry) in entries
        free = isfile(output_file(form, "free")) ? TOML.parsefile(output_file(form, "free"))["objective"] : NaN
        rms = Dict(zip(entry["series"], entry["rms"]))
        @printf("| %s | %s | %.3g | %.1f | %.1f | %s | %.1f | %.1f | %.2f | %.0f |\n", form, label, entry["activity_per_copy"],
            entry["objective"], entry["aic"], label == "free" ? "-" : @sprintf("%.1f", entry["objective"] - free),
            rms["Eh"], rms["H"], rms["Co"], rms["Fe"])
    end
    println("\n| Biomass | Biology | Mean residual of the potential by week (mV): 1, 2, 3, 4 | Oxidation of Fe(II), days 7.5 to 16.5 (mg/L/h): biomass, oxygen, copper | Biomass at day 14, at day 24 | Copper constant (kg/mol/day) |")
    println("|---|---|---|---|---|---|")
    for (form, label, entry) in entries
        value = Dict(zip(entry["parameters"], entry["values"]))
        copper = haskey(value, "copper") ? @sprintf("%.3g (%.2f times Huffman and Davidson)", value["copper"], value["copper"] / entry["prior_copper"]["center"]) : "-"
        @printf("| %s | %s | %s | %.2f, %.2f, %.2f | %.2f, %.2f | %s |\n", form, label,
            join((@sprintf("%+.0f", r) for r in entry["potential_mean_residual"]), ", "),
            entry["oxidation_biological_mg_L_h"][1], entry["oxidation_by_oxygen_mg_L_h"][1], entry["oxidation_by_copper_mg_L_h"][1],
            entry["oxidation_biological_mg_L_h"][2], entry["oxidation_biological_mg_L_h"][3], copper)
    end
    # Balances (written by `fit` and `diagnose`).
    println("\n| Biomass | Biology | Mean residual of the iron by week (mg/L): 1, 2, 3, 4 | Fraction of the sulfur of the acid pathway kept as S0 | S0 formed (mmol) | H2S exported (mmol) | Pyrite dissolved (%) | Cobalt of the ore, share then dissolved (%): pyrite; altered sulfides; other carriers | Iron taken from the solution (mmol): goethite; schwertmannite; jarosite of the ore |")
    println("|---|---|---|---|---|---|---|---|---|")
    for (form, label, entry) in entries
        haskey(entry, "iron_mean_residual") || continue
        value = Dict(zip(entry["parameters"], entry["values"]))
        share = Dict(zip(entry["cobalt_carriers"], zip(entry["cobalt_share_percent"], entry["cobalt_dissolved_percent"])))
        cobalt(solid) = @sprintf("%.1f, %.1f", get(share, solid, (0.0, 0.0))...)
        iron = Dict(zip(entry["iron_solids"], entry["iron_taken_mmol"]))
        @printf("| %s | %s | %s | %.2f | %.1f | %.1f | %.0f | %s; %s; %s | %.1f; %.1f; %.1f |\n", form, label,
            join((@sprintf("%+.0f", r) for r in entry["iron_mean_residual"]), ", "),
            get(value, "sulfur_acid", get(value, "sulfur_ferric", NaN)), entry["elemental_sulfur_mmol"],
            entry["hydrogen_sulfide_exported_mmol"], entry["pyrite_dissolved_percent"],
            cobalt("Pyrite"), cobalt("FeS-alt"), cobalt("Other Co carriers"),
            get(iron, "Goethite", 0.0), get(iron, "Schwertmannite", 0.0), iron["Ore jarosite (K)"] + iron["Ore jarosite (H3O)"])
    end
    println("\nSaturation indices along the simulations, at days ", join((@sprintf("%g", d) for d in DAYS), ", "), ":\n")
    println("| Biomass | Biology | Fe(III) (mmol/kg) | Schwertmannite | Jarosite(K) | Goethite |")
    println("|---|---|---|---|---|---|")
    for (form, label, entry) in entries
        haskey(entry, "saturation_index") || continue
        row(values, format) = join((Printf.format(Printf.Format(format), v) for v in values), ", ")
        @printf("| %s | %s | %s | %s | %s | %s |\n", form, label, row(entry["ferric_iron_mmol_kg"], "%.1f"),
            (row(entry["saturation_index"][mineral], "%.2f") for mineral in MINERALS)...)
    end
    for (form, label, entry) in entries
        @printf("\n%s, %s: %s; objectives of the starts %s; on a bound: %s\n  %s\n", form, label,
            entry["converged"] ? "converged" : "not converged",
            join((@sprintf("%.1f", o) for o in entry["objective_of_each_start"]), ", "),
            join([p for (p, b) in zip(entry["parameters"], entry["at_bound"]) if b], ", "),
            join((@sprintf("%s = %.4g", p, v) for (p, v) in zip(entry["parameters"], entry["values"])), ", "))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    task = get(ARGS, 1, "report")
    option(prefix) = (i = findfirst(a -> startswith(a, prefix), ARGS); i === nothing ? nothing : ARGS[i][length(prefix)+1:end])
    if task == "fit"
        set = [String(name) => parse(Float64, value) for (name, value) in split.(split(something(option("set="), ""), ','; keepempty = false), ':')]
        fit(ARGS[2], ARGS[3]; variant = something(option("variant="), ""), starts = parse(Int, something(option("starts="), "2")),
            from = option("from="), set)
    elseif task == "diagnose"
        diagnose()
    elseif task == "saturation"
        saturation(ARGS[2], ARGS[3])
    elseif task == "report"
        report()
    else
        error("unknown task \"$task\"")
    end
end
