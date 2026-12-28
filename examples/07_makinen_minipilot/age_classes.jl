# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 7 with age classes: what the prediction of run.jl becomes when the particles
# that the pulp brings are followed by the window of feeding in which they came, instead
# of joining one population per solid. The verdicts of README.md are those of the model
# with one population, written before it was computed: they are not computed again here.
#
# Run from the repository root:
#     julia --project=. examples/07_makinen_minipilot/age_classes.jl
#
# Simulates the four trials of campaign_age_classes.yaml (the base case and the trial fed
# during one residence time before day 0, each with one population and with age classes)
# with two sets of parameters of example 5, prints the tables of README.md and writes
# results_age_classes.csv. The longest trial takes a minute and a half, the eight
# simulations three to four minutes.

using MultiphaseReactors
using Printf
using TOML

const HERE = @__DIR__
# Directory of the outputs: this one, or MULTIPHASEREACTORS_OUTPUT.
const OUTPUT = get(ENV, "MULTIPHASEREACTORS_OUTPUT", HERE)
const CALIBRATIONS = joinpath(HERE, "..", "05_makinen_pulp_density", "calibration")
# Sets of parameters of example 5: the test at 50 g/L alone, whose plateau is near the
# measured one, and the two pulp densities calibrated together (the main set of run.jl).
const FITS = ("50", "joint_capacity")
# Trials compared: one population, age classes.
const PAIRS = (("steady", "steady_classes"), ("1tau", "1tau_classes"))
# Solids that take age classes, and the metals of the criterion of README.md.
const MINERALS = ("Sphalerite", "Pyrrhotite", "Pentlandites", "Pyrite")
const METALS = ("Co", "Ni", "Zn")

const CAMPAIGN = load_campaign(joinpath(HERE, "campaign_age_classes.yaml"))
const TRIALS = [trial.name for trial in CAMPAIGN.trials]

function stored_values(fit)
    stored = TOML.parsefile(joinpath(CALIBRATIONS, "fit_$fit.toml"))
    return Pair{String,Float64}[name => Float64(value) for (name, value) in zip(stored["parameters"], stored["values"])]
end

const SIMULATIONS = Dict((fit, name) => simulation for fit in FITS
                         for (name, simulation) in zip(TRIALS, simulate(CAMPAIGN, stored_values(fit))))

trial(name) = only(t for t in CAMPAIGN.trials if t.name == name)
observation(name, quantity) = only(o for o in trial(name).problem.observations if o.name == quantity)
slurry(name) = only(f for f in trial(name).problem.config.raw["reactor"]["feeds"] if f["name"] == "slurry")

mean(values) = sum(values) / length(values)

# Yield from the leachate (%) or potential (mV): the operator of the configuration.
leachate(fit, name, quantity, t) = observe(observation(name, quantity).operator, SIMULATIONS[(fit, name)], t)

# Conversion of a mineral (%): what its particles have lost, over what they would hold
# had they not reacted. The particles withdrawn are counted in neither.
function conversion(fit, name, mineral, t)
    simulation = SIMULATIONS[(fit, name)]
    return 100 * (1 - mineral_amount(simulation, mineral, t) / unreacted_amount(simulation, mineral, t))
end

# Share of a mineral that is outside its age classes (the charge of the start, and the
# particles that left the classes before they were consumed).
tail(fit, name, mineral, t) = tail_share(SIMULATIONS[(fit, name)], mineral, t)

# Plateau of Fig. 4: the daily samples of the continuous phase, days 0 to 7.
plateau(f) = mean([f(t) for t in 0.0:1.0:7.0])
# Mean of the measured values of the plateau.
function measured_plateau(quantity)
    series = observation("steady", quantity).series
    return mean([y for (t, y) in zip(series.times, series.values) if round(t) <= 7])
end

# Number of dates at which age classes turn in a trial: the ends of the windows of its
# solids, from the start of the feed to the end of the window in which the feed stops.
function rotation_dates(name)
    feed = slurry(name)
    cohorts = get(feed, "cohorts", Dict())
    windows = [Float64(entry["window"]) for entry in (cohorts, Base.values(get(cohorts, "solids", Dict()))...)
               if get(entry, "count", 1) > 1]
    from, until = Float64(feed["trigger"]["from"]), Float64(feed["trigger"]["until"])
    dates = [round(from + k * window; digits = 6) for window in windows
             for k in 1:ceil(Int, (until - from) / window) if from + k * window < until + window]
    return length(unique(dates))
end

const DATES = collect(-5.0:0.25:14.0)

open(joinpath(OUTPUT, "results_age_classes.csv"), "w") do io
    println(io, "parameters,trial,t_day,Eh_mV,Co_pct,Ni_pct,Zn_pct,sphalerite_dissolved_pct,pyrrhotite_dissolved_pct,",
        "pentlandites_dissolved_pct,pyrite_dissolved_pct,sphalerite_tail,pyrrhotite_tail,pentlandites_tail,pyrite_tail")
    for fit in FITS, name in TRIALS, t in DATES
        classes = endswith(name, "_classes")
        @printf(io, "%s,%s,%.2f,%.1f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%s\n", fit, name, t, leachate(fit, name, "Eh", t),
            leachate(fit, name, "Co", t), leachate(fit, name, "Ni", t), leachate(fit, name, "Zn", t),
            (conversion(fit, name, mineral, t) for mineral in MINERALS)...,
            join((classes ? @sprintf("%.3f", tail(fit, name, mineral, t)) : "" for mineral in MINERALS), ","))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    println("| Parameters | Trial | Unknowns | Dates at which classes turn | Steps accepted | Steps rejected | Events recorded |")
    println("|---|---|---|---|---|---|---|")
    for fit in FITS, name in TRIALS
        simulation = SIMULATIONS[(fit, name)]
        stats = simulation.solution.stats
        println("| ", fit, " | ", name, " | ", length(simulation.model.initial), " | ", rotation_dates(name), " | ", stats.naccept, " | ",
            stats.nreject, " | ", length(simulation.events), " |")
    end
    println("\n| Parameters | Trial | Mineral | Plateau, one population (%) | Age classes (%) | Bias (points) | Day 14, one population (%) | Age classes (%) | Bias (points) | Largest bias, days 0 to 14 (points) |")
    println("|---|---|---|---|---|---|---|---|---|---|")
    for fit in FITS, (single, classes) in PAIRS, mineral in MINERALS
        bias(t) = conversion(fit, single, mineral, t) - conversion(fit, classes, mineral, t)
        values = [plateau(t -> conversion(fit, name, mineral, t)) for name in (single, classes)]
        final = [conversion(fit, name, mineral, 14.0) for name in (single, classes)]
        @printf("| %s | %s | %s | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f |\n", fit, single, mineral, values[1], values[2],
            values[1] - values[2], final[1], final[2], final[1] - final[2], maximum(abs(bias(t)) for t in 0.0:0.25:14.0))
    end
    println("\n| Parameters | Trial | Quantity | Measured plateau | Plateau, one population | Age classes | Difference | Day 14, one population | Age classes | Difference |")
    println("|---|---|---|---|---|---|---|---|---|---|")
    for fit in FITS, (single, classes) in PAIRS, quantity in (METALS..., "Eh")
        values = [plateau(t -> leachate(fit, name, quantity, t)) for name in (single, classes)]
        final = [leachate(fit, name, quantity, 14.0) for name in (single, classes)]
        @printf("| %s | %s | %s | %.1f | %.2f | %.2f | %.2f | %.2f | %.2f | %.2f |\n", fit, single,
            quantity == "Eh" ? "Potential (mV)" : "$quantity (%)", measured_plateau(quantity), values[1], values[2],
            values[2] - values[1], final[1], final[2], final[2] - final[1])
    end
    println("\n| Parameters | Trial | Mineral | Outside the classes at day 0 | Day 7 | Day 14 |")
    println("|---|---|---|---|---|---|")
    for fit in FITS, (_, classes) in PAIRS, mineral in MINERALS
        @printf("| %s | %s | %s | %.3f | %.3f | %.3f |\n", fit, classes, mineral, tail(fit, classes, mineral, 0.0),
            tail(fit, classes, mineral, 7.0), tail(fit, classes, mineral, 14.0))
    end
    println("\nBalance of the elements, relative, largest over the trials: ",
        @sprintf("%.1e", maximum(simulation.element_error for simulation in Base.values(SIMULATIONS))))
end
