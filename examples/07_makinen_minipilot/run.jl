# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 7: mini-pilot of Mäkinen et al. (2020, Fig. 4), run continuously then in batch,
# simulated with the parameters calibrated on the 1 L reactors of example 5, without any
# change. The result is read against a criterion written in README.md before it was
# computed.
#
# Run from the repository root:
#     julia --project=. examples/07_makinen_minipilot/run.jl
#
# Simulates the five trials of campaign.yaml (the base case and four sensitivities) with
# three sets of parameters of example 5, prints the tables of README.md and writes
# results.csv: the simulated quantities of every trial, every quarter of a day from five
# days before day 0. The measured data are read as in example 3.

using MultiphaseReactors
using Printf
using TOML

const HERE = @__DIR__
# Directory of the outputs: this one, or MULTIPHASEREACTORS_OUTPUT (the test suite uses a
# temporary directory so as not to rewrite the versioned results).
const OUTPUT = get(ENV, "MULTIPHASEREACTORS_OUTPUT", HERE)
const CALIBRATIONS = joinpath(HERE, "..", "05_makinen_pulp_density", "calibration")
# Sets of parameters of example 5: the two pulp densities calibrated together (the main
# set), the test at 50 g/L alone, the test at 100 g/L alone.
const FITS = ("joint_capacity", "50", "100alone")
const MAIN = "joint_capacity"
const BASE = "steady"
const RESIDENCE_TIME = 79 / 24                                 # days
const TAILINGS = 0.100                                         # kg per kg of water of the feed
const PYRITE = 5.7895                                          # mol of pyrite per kg of tailings
const SULFURIC_ACID = 98.079 / 0.95                            # g of acid at 95 % per mol
const SODIUM_HYDROXIDE = 39.997 / 0.50                         # g of base at 50 % per mol
const METALS = ("Co", "Ni", "Zn")
# Limits of the criterion (README.md): points of yield, mV.
const YIELD_LIMIT, POTENTIAL_LIMIT = 10.0, 30.0

const CAMPAIGN = load_campaign(joinpath(HERE, "campaign.yaml"))
const TRIALS = [trial.name for trial in CAMPAIGN.trials]

function stored_values(fit)
    stored = TOML.parsefile(joinpath(CALIBRATIONS, "fit_$fit.toml"))
    return Pair{String,Float64}[name => Float64(value) for (name, value) in zip(stored["parameters"], stored["values"])]
end

const VALUES = Dict(fit => stored_values(fit) for fit in FITS)
const SIMULATIONS = Dict((fit, name) => simulation for fit in FITS
                         for (name, simulation) in zip(TRIALS, simulate(CAMPAIGN, VALUES[fit])))

trial(name) = only(t for t in CAMPAIGN.trials if t.name == name)
observation(name, quantity) = only(o for o in trial(name).problem.observations if o.name == quantity)
slurry(name) = only(f for f in trial(name).problem.config.raw["reactor"]["feeds"] if f["name"] == "slurry")["trigger"]
# Dates of a trial: start of the continuous feed, end of it, end of the test (the batch
# phase lasts 171 h when the continuous one lasts 160 h).
start_of_feed(name) = Float64(slurry(name)["from"])
switch(name) = Float64(slurry(name)["until"])
end_of_test(name) = name == "160h" ? switch(name) + 171 / 24 : 14.0

mean(values) = sum(values) / length(values)
rms(values) = sqrt(sum(abs2, values) / length(values))

# Measured yields of Fig. 4 (from the leachate). The dates are read on the figure to a
# hundredth of a day: the samples are taken as daily. Days 0 to 7 are the continuous
# phase, the following ones the batch phase.
function measured(quantity)
    series = observation(BASE, quantity).series
    return [(round(t) + 0.0, y) for (t, y) in zip(series.times, series.values)]
end
plateau(quantity) = [(t, y) for (t, y) in measured(quantity) if t <= 7]
rise(quantity) = [(t, y) for (t, y) in measured(quantity) if t > 7]

# Values quoted in the text of the article.
function quoted(series)
    file = joinpath(observations_path(trial(BASE).problem.config), "texte_mini_pilote.csv")
    rows = [split(line, ',') for line in readlines(file)[2:end]]
    return parse(Float64, last(row for row in rows if row[1] == series)[3])
end
final_leachate(element) = quoted("$(element)_rendement_lixiviat_final")
final_residue(element) = quoted("$(element)_rendement_residu_final")

# Yield from the leachate (%): the operator of the configuration.
leachate_yield(fit, name, quantity, t) = observe(observation(name, quantity).operator, SIMULATIONS[(fit, name)], t)

# Metal analysed per kg of tailings (mol), from the scale of the yield from the leachate.
analysed(quantity) = 100 / observation(BASE, quantity).operator.scale / TAILINGS

# Yield from the residue (%), on the same basis as the yield from the leachate: what the
# solids have lost of an element, over the element analysed in the tailings that they
# would be had they not reacted. The pyrite that the reactor would hold unreacted counts
# these tailings.
function residue_yield(fit, name, element, t)
    simulation = SIMULATIONS[(fit, name)]
    model = simulation.model
    e = findfirst(==(element), model.system.elements)
    intact = sum(solid.elements[e] * unreacted_amount(simulation, solid.mineral, t)
                 for solid in model.solids if solid.elements[e] != 0 && solid.reference > 0)
    lost = observe(ResidueYield(model.system, element), simulation, t) * intact
    return 100 * lost / (analysed(element) * unreacted_amount(simulation, "Pyrite", t) / PYRITE)
end

# Distance of a simulated yield to the band between a yield from the leachate and that
# yield brought to the residue by the final ratio of the two for the element.
function band_distance(element, simulated, yield)
    low = yield * min(final_residue(element) / final_leachate(element), 1.0)
    return max(low - simulated, simulated - yield, 0.0)
end

# Lines of the criterion for a set of parameters and a trial: quantity, measured value,
# simulated value, deviation, limit, and deviation from the band between the leachate and
# the residue (that of the line itself where the band does not apply).
function criterion(fit, name)
    value(quantity, t) = leachate_yield(fit, name, quantity, t)
    lines = NamedTuple[]
    for element in METALS
        target = mean(last.(plateau(element)))
        simulated = mean([value(element, t) for (t, _) in plateau(element)])
        push!(lines, (label = "Plateau of days 0 to 7, $element (%)", measured = target, simulated,
            deviation = abs(simulated - target), limit = YIELD_LIMIT, band = band_distance(element, simulated, target)))
    end
    potential = mean([value("Eh", t) for (t, _) in plateau("Co")])
    push!(lines, (label = "Potential of the plateau (mV)", measured = quoted("Eh_continu"), simulated = potential,
        deviation = abs(potential - quoted("Eh_continu")), limit = POTENTIAL_LIMIT, band = abs(potential - quoted("Eh_continu"))))
    for element in ("Co", "Ni")
        points = rise(element)
        simulated = [value(element, t) for (t, _) in points]
        push!(lines, (label = "Rise in batch, $element, root mean square deviation (points)", measured = NaN, simulated = NaN,
            deviation = rms(simulated .- last.(points)), limit = YIELD_LIMIT,
            band = rms([band_distance(element, s, y) for (s, (_, y)) in zip(simulated, points)])))
    end
    for element in METALS
        simulated = value(element, end_of_test(name))
        low, high = minmax(final_leachate(element), final_residue(element))
        outside = max(low - simulated, simulated - high, 0.0)
        push!(lines, (label = "End of the test, $element (%), between $(round(Int, low)) and $(round(Int, high))", measured = NaN, simulated,
            deviation = outside, limit = YIELD_LIMIT, band = outside))
    end
    return lines
end

function verdict(lines)
    all(line -> line.deviation <= line.limit, lines) && return "held"
    all(line -> line.band <= line.limit, lines) && return "compatible with the experimental uncertainty"
    return "failed"
end

const CRITERION = Dict(key => criterion(key...) for key in keys(SIMULATIONS))
const VERDICTS = Dict(key => verdict(lines) for (key, lines) in CRITERION)

# State of a trial at a date.
function state(fit, name, t)
    simulation = SIMULATIONS[(fit, name)]
    config = trial(name).problem.config
    solution = aqueous_state(simulation, t)
    value(quantity) = leachate_yield(fit, name, quantity, t)
    ferrous = solution.totals[findfirst(==("Fe+2"), species_names(config.system.components))] / solution.water_mass
    return (; t, Eh = value("Eh"), pH = pH(solution), Co = value("Co"), Ni = value("Ni"), Zn = value("Zn"), Fe = value("Fe"),
        Co_residue = residue_yield(fit, name, "Co", t), Ni_residue = residue_yield(fit, name, "Ni", t),
        Zn_residue = residue_yield(fit, name, "Zn", t), Fe_residue = residue_yield(fit, name, "Fe", t),
        acid = extent(simulation, "acid", t), base = extent(simulation, "base", t),
        pyrite = 100 * (1 - solid_amount(simulation, "Pyrite", t) / unreacted_amount(simulation, "Pyrite", t)),
        tailings = 1000 * unreacted_amount(simulation, "Pyrite", t) / PYRITE / solution.water_mass,
        cells = solid_amount(simulation, "Biomass", t) / 1000, ferrous,
        jarosite = sum(solid_amount(simulation, "Jarosite ($member)", t) for member in ("K", "Na", "NH4", "H3O")),
        ionic_strength = MultiphaseReactors.ionic_strength(solution))
end

# Specific growth rate of the biomass at a date (1/day): Monod law on the nominal ferrous iron.
function growth_rate(fit, name, t)
    values = Dict(VALUES[fit])
    ferrous = state(fit, name, t).ferrous
    return values["growth_rate"] * ferrous / (values["half_saturation"] + ferrous)
end

# Decay rate of the biomass (1/day). The biology of example 5 declares none, nor a
# maintenance, an inhibition or a limit by oxygen: the growth is the Monod law alone.
const DECAY = Float64(get(trial(BASE).problem.config.raw["biology"], "decay", 0.0))

# Ferrous iron (mol/kg) of a steady state of a reactor without retention of the cells:
# that at which the biomass grows as fast as it leaves and decays,
# Ks (D + kd) / (mu_max - D - kd). None when the growth rate at saturation is below
# D + kd: the biomass is washed out.
function steady_ferrous(fit)
    values = Dict(VALUES[fit])
    loss = 1 / RESIDENCE_TIME + DECAY
    return values["growth_rate"] > loss ? values["half_saturation"] * loss / (values["growth_rate"] - loss) : NaN
end

# Acid of the continuous phase per kg of tailings fed from day 0 on, and base of the batch
# phase per kg of tailings in the reactor, as the article gives them.
function reagents(fit, name)
    simulation = SIMULATIONS[(fit, name)]
    fed = TAILINGS * switch(name) / RESIDENCE_TIME
    acid = (extent(simulation, "acid", switch(name)) - extent(simulation, "acid", 0.0)) * SULFURIC_ACID / fed
    base = (extent(simulation, "base", end_of_test(name)) - extent(simulation, "base", switch(name))) * SODIUM_HYDROXIDE / TAILINGS
    return (; acid, base)
end

const DATES = Dict(name => collect(-5.0:0.25:14.0) for name in TRIALS)
const RESULTS = Dict(key => [state(key..., t) for t in DATES[key[2]] if t >= trial(key[2]).problem.tspan[1]] for key in keys(SIMULATIONS))

open(joinpath(OUTPUT, "results.csv"), "w") do io
    println(io, "parameters,trial,t_day,Eh_mV,pH,Co_pct,Ni_pct,Zn_pct,Fe_pct,Co_residue_pct,Ni_residue_pct,Zn_residue_pct,Fe_residue_pct,",
        "acid_mol,base_mol,pyrite_dissolved_pct,tailings_g_L,cells_per_mL,Fe2_mol_per_kg,jarosite_mol,ionic_strength")
    for fit in FITS, name in TRIALS, row in RESULTS[(fit, name)]
        @printf(io, "%s,%s,%.2f,%.1f,%.3f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.5f,%.5f,%.2f,%.2f,%.4g,%.4g,%.5f,%.3f\n", fit, name, row.t,
            row.Eh, row.pH, row.Co, row.Ni, row.Zn, row.Fe, row.Co_residue, row.Ni_residue, row.Zn_residue, row.Fe_residue,
            row.acid, row.base, row.pyrite, row.tailings, row.cells, row.ferrous, row.jarosite, row.ionic_strength)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    number(x) = isnan(x) ? "" : @sprintf("%.1f", x)
    println("| Parameters | Trial | Verdict |")
    println("|---|---|---|")
    for fit in FITS, name in TRIALS
        println("| ", fit, " | ", name, " | ", VERDICTS[(fit, name)], " |")
    end
    println("\n| Parameters | Trial | Plateau: Co (%) | Ni (%) | Zn (%) | Potential (mV) | Rise: Co (points) | Ni (points) | End: Co (%) | Ni (%) | Zn (%) | Lines met | Verdict |")
    println("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for fit in FITS, name in TRIALS
        lines = CRITERION[(fit, name)]
        shown = [lines[1].simulated, lines[2].simulated, lines[3].simulated, lines[4].simulated, lines[5].deviation, lines[6].deviation,
            lines[7].simulated, lines[8].simulated, lines[9].simulated]
        println("| ", fit, " | ", name, " | ", join((@sprintf("%.1f", x) for x in shown), " | "), " | ",
            count(line -> line.deviation <= line.limit, lines), " of ", length(lines), " | ", VERDICTS[(fit, name)], " |")
    end
    for fit in FITS, name in [BASE]
        println("\n| Criterion: ", fit, ", ", name, " | Measured | Simulated | Deviation | Limit | Met | From the leachate/residue band |")
        println("|---|---|---|---|---|---|---|")
        for line in CRITERION[(fit, name)]
            println("| ", line.label, " | ", number(line.measured), " | ", number(line.simulated), " | ", number(line.deviation), " | ",
                @sprintf("%.0f", line.limit), " | ", line.deviation <= line.limit ? "yes" : "no", " | ", number(line.band), " |")
        end
    end
    println("\n| Parameters | Trial | Growth rate at saturation (1/day) | Dilution rate (1/day) | Cells/mL at the start of the feed | day 0 | day 7 | end |")
    println("|---|---|---|---|---|---|---|---|")
    for fit in FITS, name in TRIALS
        cells(t) = solid_amount(SIMULATIONS[(fit, name)], "Biomass", t) / 1000
        @printf("| %s | %s | %.3f | %.3f | %.2e | %.2e | %.2e | %.2e |\n", fit, name, Dict(VALUES[fit])["growth_rate"], 1 / RESIDENCE_TIME,
            cells(start_of_feed(name)), cells(0.0), cells(switch(name)), cells(end_of_test(name)))
    end
    println("\n| Parameters | Trial | Day | Eh (mV) | pH | Co (%) | Ni (%) | Zn (%) | Fe (%) | Co, residue | Ni, residue | Zn, residue | Fe, residue | Pyrite dissolved (%) | Tailings (g/L) | Fe(II) (mol/kg) | Growth (1/day) |")
    println("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for fit in FITS, name in (fit == MAIN ? TRIALS : [BASE])
        dates = (start_of_feed(name), -RESIDENCE_TIME, 0.0, 3.0, switch(name), 8.0, 10.0, end_of_test(name))
        for t in unique(t -> round(t; digits = 3), filter(>=(start_of_feed(name)), collect(dates)))
            row = state(fit, name, t)
            @printf("| %s | %s | %.2f | %.0f | %.2f | %.1f | %.1f | %.1f | %.1f | %.1f | %.1f | %.1f | %.1f | %.1f | %.1f | %.2e | %.3f |\n", fit, name, t, row.Eh, row.pH,
                row.Co, row.Ni, row.Zn, row.Fe, row.Co_residue, row.Ni_residue, row.Zn_residue, row.Fe_residue, row.pyrite, row.tailings, row.ferrous, growth_rate(fit, name, t))
        end
    end
    println("\n| Parameters | Growth rate at saturation (1/day) | Half-saturation (mol/kg) | Activity per cell (mol/cell/day) | Ferrous iron of a steady state (mol/kg) | Simulated at day 7 (mol/kg) | Growth at day 7 (1/day) | Potential at day 7 (mV) |")
    println("|---|---|---|---|---|---|---|---|")
    for fit in FITS
        values = Dict(VALUES[fit])
        row = state(fit, BASE, 7.0)
        @printf("| %s | %.3f | %.2e | %.2e | %s | %.2e | %.3f | %.0f |\n", fit, values["growth_rate"], values["half_saturation"], values["activity_cell"],
            isnan(steady_ferrous(fit)) ? "none: washout" : @sprintf("%.2e", steady_ferrous(fit)), row.ferrous, growth_rate(fit, BASE, 7.0), row.Eh)
    end
    println("\n| Without a criterion | Measured | ", join(("$fit, $BASE" for fit in FITS), " | "), " |")
    println("|---|---|", join(("---" for _ in FITS), "|"), "|")
    report(label, target, f) = println("| ", label, " | ", target, " | ", join((f(fit) for fit in FITS), " | "), " |")
    report("Acid of the continuous phase (g of H2SO4 at 95 % per kg)", @sprintf("%.0f", quoted("acide_continu")), fit -> @sprintf("%.0f", reagents(fit, BASE).acid))
    report("Base of the batch phase (g of NaOH at 50 % per kg)", @sprintf("%.0f", quoted("base_batch")), fit -> @sprintf("%.0f", reagents(fit, BASE).base))
    report("Potential at the end (mV)", @sprintf("%.0f", quoted("Eh_batch_final")), fit -> @sprintf("%.0f", state(fit, BASE, 14.0).Eh))
    report("Cobalt yield, day 7 less day 0 (points)", @sprintf("%.1f", last(plateau("Co"))[2] - first(plateau("Co"))[2]),
        fit -> @sprintf("%.1f", state(fit, BASE, 7.0).Co - state(fit, BASE, 0.0).Co))
    report("Cobalt yield, day 0 less one residence time before (points)", "", fit -> @sprintf("%.2f", state(fit, BASE, 0.0).Co - state(fit, BASE, -RESIDENCE_TIME).Co))
    report("Iron yield from the leachate, root mean square deviation (points)", "", fit -> @sprintf("%.1f", rms([leachate_yield(fit, BASE, "Fe", t) - y for (t, y) in measured("Fe")])))
    report("Iron yield at the end, from the leachate (%)", @sprintf("%.0f", final_leachate("Fe")), fit -> @sprintf("%.0f", state(fit, BASE, 14.0).Fe))
    report("Iron yield at the end, from the residue (%)", @sprintf("%.0f", final_residue("Fe")), fit -> @sprintf("%.0f", state(fit, BASE, 14.0).Fe_residue))
    for element in METALS
        report("$element yield at the end, from the leachate / from the residue (%)", @sprintf("%.0f / %.0f", final_leachate(element), final_residue(element)),
            fit -> @sprintf("%.1f / %.1f", leachate_yield(fit, BASE, element, 14.0), residue_yield(fit, BASE, element, 14.0)))
    end
    report("Largest gap between the two yields of Co, Ni and Zn, days 0 to 14 (points)", "", fit -> @sprintf("%.2f",
        maximum(abs(leachate_yield(fit, BASE, element, t) - residue_yield(fit, BASE, element, t)) for element in METALS for t in 0.0:0.5:14.0)))
    report("Balance of the elements, relative", "", fit -> @sprintf("%.1e", SIMULATIONS[(fit, BASE)].element_error))
end
