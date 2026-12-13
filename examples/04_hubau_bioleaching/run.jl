# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 4, step A: the four tests at 55 degC of Hubau et al. (2020) in which a biomass
# developed (medium 0Km without inoculum on the original and the autoclaved ore, the test
# inoculated with the consortium N55 compared with them, and the bioleaching test with
# N55 of Fig. 3), simulated with the parameters calibrated on the four tests together
# (calibration/fit_55.toml, written by calibrate.jl) or, without that file, with the
# starting values of the campaign.
#
# Step 4: the bioleaching tests at 42 and 48 degC (consortia BRGM-KCC and TW48, Fig. 3),
# simulated in the same way with the parameters calibrated on the two together
# (calibration/fit_T.toml).
#
# Run from the repository root:
#     julia --project=. -t 4 examples/04_hubau_bioleaching/run.jl
#
# Writes results_55.csv and results_T.csv: the observed quantities of each test, every
# quarter of a day. The measured data are read as in example 3.

using MultiphaseReactors
using Printf
using TOML

const HERE = @__DIR__
# Directory of the outputs: this one, or MULTIPHASEREACTORS_OUTPUT (the test suite uses a
# temporary directory so as not to rewrite the versioned results).
const OUTPUT = get(ENV, "MULTIPHASEREACTORS_OUTPUT", HERE)
const PULP = 2000.0                         # mL: the gene copies are counted per mL of pulp
const LIQUID = 1923.66                      # mL: the cells are counted per mL of liquid
const ORE = 0.21374                         # kg of ore in the reactor
const COBALT = 0.000634697                  # mol of cobalt in the ore

const CAMPAIGN = load_campaign(joinpath(HERE, "campaign_55.yaml"))
const FIT = (file = joinpath(HERE, "calibration", "fit_55.toml"); isfile(file) ? TOML.parsefile(file) : nothing)
const VALUES = FIT === nothing ? Pair{String,Float64}[] :
               [name => Float64(value) for (name, value) in zip(FIT["parameters"], FIT["values"])]
const SIMULATIONS = simulate(CAMPAIGN, VALUES)
const OBJECTIVE = calibration_objective(CAMPAIGN, VALUES)

# Observed quantities of a test at time t (days), in the same units for the four tests:
# acid in mmol of H+, cobalt as a yield in %, biomass per mL (gene copies in the pulp, or
# cells in the liquid for the test of Fig. 3, whose acid and cobalt are measured in mol
# per kg of ore and in mg/L).
function observed(trial, simulation, t)
    series = Dict(o.name => o.operator for o in trial.problem.observations)
    cells = haskey(series, "cells")
    return (; Eh = observe(series["Eh"], simulation, t),
        H = observe(series["H"], simulation, t) * (cells ? 1000 * ORE : 1.0),
        Co = cells ? observe(TotalConcentration(trial.problem.config.system, ["Co+2"]; scale = 100 / COBALT, extensive = true), simulation, t) :
             observe(series["Co"], simulation, t),
        Fe = observe(series["Fe"], simulation, t),
        biomass = solid_amount(simulation, "Biomass", t) / (cells ? LIQUID : PULP),
        pyrite = 100 * (1 - solid_amount(simulation, "Pyrite", t) / solid_amount(simulation, "Pyrite", 0.0)))
end

const RESULTS = Dict(trial.name => [(; t, observed(trial, simulation, t)...) for t in 0.0:0.25:trial.problem.tspan[2]]
                     for (trial, simulation) in zip(CAMPAIGN.trials, SIMULATIONS))

mkpath(OUTPUT)
open(joinpath(OUTPUT, "results_55.csv"), "w") do io
    println(io, "trial,t_day,Eh_mV,H_mmol,Co_yield_pct,Fe_mg_L,biomass_per_mL,pyrite_dissolved_pct")
    for trial in CAMPAIGN.trials, row in RESULTS[trial.name]
        @printf(io, "%s,%.2f,%.1f,%.2f,%.2f,%.1f,%.4g,%.2f\n", trial.name, row.t, row.Eh, row.H, row.Co, row.Fe, row.biomass, row.pyrite)
    end
end

@printf("Objective %.1f%s\n\n", OBJECTIVE, FIT === nothing ? " (starting values of the campaign)" : "")
println("| Test | Day | Eh (mV) | Acid (mmol) | Cobalt (%) | Iron (mg/L) | Copies or cells per mL | Pyrite dissolved (%) |")
println("|---|---|---|---|---|---|---|---|")
for trial in CAMPAIGN.trials, row in RESULTS[trial.name]
    row.t in (0.0, 3.0, 7.0, 14.0, trial.problem.tspan[2]) || continue
    @printf("| %s | %g | %.0f | %.0f | %.1f | %.0f | %.1e | %.0f |\n", trial.name, row.t, row.Eh, row.H, row.Co, row.Fe, row.biomass, row.pyrite)
end

# Step 4: the tests at 42 and 48 degC, in the units of their measurements (acid in mol of
# H+ per kg of ore, cobalt in mg/L, cells per mL of liquid). The potential is that of the
# Nernst equation on activities, as in the calibration; the correlation of Yue et al.
# (2016) is written for information.
const CAMPAIGN_T = load_campaign(joinpath(HERE, "campaign_T.yaml"))
const FIT_T = (file = joinpath(HERE, "calibration", "fit_T.toml"); isfile(file) ? TOML.parsefile(file) : nothing)
const VALUES_T = FIT_T === nothing ? Pair{String,Float64}[] :
                 [name => Float64(value) for (name, value) in zip(FIT_T["parameters"], FIT_T["values"])]
const SIMULATIONS_T = simulate(CAMPAIGN_T, VALUES_T)
const OBJECTIVE_T = calibration_objective(CAMPAIGN_T, VALUES_T)

function observed_T(trial, simulation, t)
    series = Dict(o.name => o.operator for o in trial.problem.observations)
    yue = YuePotential(trial.problem.config.system, ["Fe+3"], ["Fe+2"])
    return (; Eh = observe(series["Eh"], simulation, t), Eh_yue = observe(yue, aqueous_state(simulation, t)),
        H = observe(series["H"], simulation, t), Co = observe(series["Co"], simulation, t),
        Fe = observe(series["Fe"], simulation, t), biomass = solid_amount(simulation, "Biomass", t) / LIQUID,
        pyrite = 100 * (1 - solid_amount(simulation, "Pyrite", t) / solid_amount(simulation, "Pyrite", 0.0)))
end

const RESULTS_T = Dict(trial.name => [(; t, observed_T(trial, simulation, t)...) for t in 0.0:0.25:trial.problem.tspan[2]]
                       for (trial, simulation) in zip(CAMPAIGN_T.trials, SIMULATIONS_T))

open(joinpath(OUTPUT, "results_T.csv"), "w") do io
    println(io, "trial,temperature_C,t_day,Eh_mV,Eh_yue_mV,H_mol_per_kg,Co_mg_L,Fe_mg_L,cells_per_mL,pyrite_dissolved_pct")
    for trial in CAMPAIGN_T.trials, row in RESULTS_T[trial.name]
        @printf(io, "%s,%.0f,%.2f,%.1f,%.1f,%.4f,%.3f,%.1f,%.4g,%.2f\n", trial.name, trial.problem.config.temperature - 273.15,
            row.t, row.Eh, row.Eh_yue, row.H, row.Co, row.Fe, row.biomass, row.pyrite)
    end
end

@printf("\nStep 4: objective %.1f%s\n\n", OBJECTIVE_T, FIT_T === nothing ? " (values of the configurations)" : "")
println("| Test | Day | Eh (mV) | Eh, Yue et al. (mV) | Acid (mol/kg of ore) | Cobalt (mg/L) | Iron (mg/L) | Cells per mL | Pyrite dissolved (%) |")
println("|---|---|---|---|---|---|---|---|---|")
for trial in CAMPAIGN_T.trials, row in RESULTS_T[trial.name]
    row.t in (0.0, 3.0, 7.0, 14.0) || continue
    @printf("| %s | %g | %.0f | %.0f | %.2f | %.1f | %.0f | %.1e | %.0f |\n", trial.name, row.t, row.Eh, row.Eh_yue, row.H, row.Co, row.Fe, row.biomass, row.pyrite)
end
