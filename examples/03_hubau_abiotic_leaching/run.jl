# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 3: leaching of a polymetallic sulfide ore at 55 degC without inoculum, compared
# with the test in acidified water of Hubau et al. (2020): redox potential, acid
# consumed, cobalt yield and dissolved iron over 24 days, elemental sulfur at the end.
#
# Three variants of the model with the masses of the minerals reconciled with the chemical
# analysis of the ore, the other carriers of cobalt and the exponential biomass, each
# entirely described by its configuration file:
#     copper   the reference: activity per gene copy and half-saturation of the tests with
#              nutrients (example 4, step A), plus an oxidation of ferrous iron catalysed
#              by the dissolved copper
#     fixed    the same biology, without the copper term
#     free     activity per gene copy calibrated on this test (config_G_bio_carriers_reconciled.yaml)
# The first two are those of step B of example 4 (its script decisive.jl builds them and
# its directory holds their calibrated values). Each is simulated with its calibrated
# parameters, at the tolerance of the calibrations: the deviations are those of the
# stored calibrations. The earlier variants of this example (calibrate.jl) are in
# README.md and calibration/REPORT.md. The hypotheses are listed in README.md.
#
# Run from the repository root:
#     julia --project=. examples/03_hubau_abiotic_leaching/run.jl
#
# The measured data are read from the directory given by the key `observations` of the
# configuration, or by the environment variable MULTIPHASEREACTORS_DATA.

using MultiphaseReactors
using Printf
using TOML

const HERE = @__DIR__
# Directory of the outputs: this one, or MULTIPHASEREACTORS_OUTPUT (the test suite uses a
# temporary directory so as not to rewrite the versioned results).
const OUTPUT = get(ENV, "MULTIPHASEREACTORS_OUTPUT", HERE)
const DURATION = 24.0                       # days
const VARIANTS = ["free", "fixed", "copper"]
const REFERENCE = "copper"
const LABELS = Dict("free" => "free activity", "fixed" => "activity of the tests with nutrients (q*)",
    "copper" => "q* and copper catalysis (reference)")

# Step B of example 4: the problems with the biology of the tests with nutrients.
module Decisive
include(joinpath(@__DIR__, "..", "04_hubau_bioleaching", "decisive.jl"))
end

function run_variant(variant)
    if variant == "free"
        problem = CalibrationProblem(load_config(joinpath(HERE, "config_G_bio_carriers_reconciled.yaml")), (0.0, DURATION);
            maxiters = 50_000, reltol = 1.0e-4)
        file = joinpath(HERE, "calibration", "fit_G_bio_carriers_reconciled.toml")
    else
        problem = Decisive.problem("exponential", variant)
        file = Decisive.output_file("exponential", variant)
    end
    fit = TOML.parsefile(file)
    values = [name => Float64(value) for (name, value) in zip(fit["parameters"], fit["values"])]
    return (; problem, values, fit, simulation = simulate(problem, values))
end

const RUNS = Dict(variant => run_variant(variant) for variant in VARIANTS)
simulation = RUNS[REFERENCE].simulation

total(run, component, t) = (state = aqueous_state(run.simulation, t);
    names = species_names(run.problem.config.system.components);
    position = findfirst(==(component), names);
    position === nothing ? 0.0 : state.totals[position] / state.water_mass)

println("== Deviations from the measurements: root mean square, in the unit of each curve ==")
println("(objective: concentrated likelihood with the priors; AIC of the stored calibrations)")
@printf("%-7s %9s %9s %9s %9s %9s %11s %8s  %s\n", "Variant", "Eh (mV)", "H (mmol)", "Co (%)", "Fe (mg/L)", "S0 (mmol)",
    "objective", "AIC", "")
const DEVIATIONS = Dict{String,Dict{String,Float64}}()
for variant in VARIANTS
    run = RUNS[variant]
    DEVIATIONS[variant] = Dict(name => d.rms for (name, d) in series_deviations(run.problem, run.simulation))
    @printf("%-7s %9.1f %9.1f %9.2f %9.0f %9.1f %11.1f %8.1f  %s\n", variant,
        (DEVIATIONS[variant][k] for k in ("Eh", "H", "Co", "Fe", "S0"))...,
        calibration_objective(run.problem, run.values), run.fit["aic"], LABELS[variant])
end

# Mean residual by week, simulated less measured: the defect of each variant.
const WEEKLY = Dict(variant => Dict(name => Decisive.weekly(RUNS[variant].problem, RUNS[variant].simulation, name)[1]
                                    for name in ("Eh", "Fe")) for variant in VARIANTS)
println("\n== Mean residual by week (days 0-7, 7-14, 14-21, 21-24), simulated less measured ==")
for variant in VARIANTS
    @printf("%-7s potential (mV): %s; iron (mg/L): %s\n", variant,
        join((@sprintf("%+.0f", r) for r in WEEKLY[variant]["Eh"]), ", "),
        join((@sprintf("%+.0f", r) for r in WEEKLY[variant]["Fe"]), ", "))
end

println("\n== Parameters ==")
for variant in VARIANTS
    run = RUNS[variant]
    values = Dict(run.values)
    println(variant, ": ", join((@sprintf("%s = %.4g%s", q.name, get(values, q.name, q.value),
            q.calibrate ? "" : " (fixed)") for q in run.problem.parameters), ", "))
    biology = run.problem.config.raw["biology"]
    @printf("  activity per gene copy %.3g mol Fe(II)/copy/day, half-saturation %.3g mol/kg\n",
        get(values, "biology", biology["mu_max"]), biology["Ks"])
end

final = aqueous_state(simulation, DURATION)
println("\n== Variant ", REFERENCE, " after ", DURATION, " days ==")
println(simulation)
@printf("pH %.3f, ionic strength %.3f mol/kg, %.1f mmol of sulfuric acid added by the regulation\n", pH(final),
    ionic_strength(final), 1e3 * extent(simulation, "pH_control", DURATION))
for entry in law_domains(simulation)
    @printf("%s: log10 of the ferric to ferrous ratio from %.2f to %.2f, %.1f days out of %.0f outside the domain of the law\n",
        entry.reaction, log10.(entry.ratio)..., entry.outside, DURATION)
end
for solid in simulation.model.solids
    @printf("  %-22s %10.3e mol (initial %10.3e)\n", solid.name,
        solid_amount(simulation, solid.name, DURATION), solid.initial)
end
@printf("Element balance %.1e, charge balance %.1e\n", simulation.element_error, simulation.charge_error)

# Time series for the figure.
open(joinpath(OUTPUT, "results.csv"), "w") do io
    println(io, "variant,t_day,Eh_nernst_mV,Eh_yue_mV,H_mmol,Co_yield_pct,Fe_mg_L,pH,K_mmol_kg," *
                "ore_jarosite_mol,goethite_mol,pyrite_mol,gangue_mol,altered_sulfides_mol,S0_formed_mmol,H2S_exported_mmol")
    for variant in VARIANTS
        run = RUNS[variant]
        operators = Dict(o.name => o.operator for o in run.problem.observations)
        yue = YuePotential(run.problem.config.system, ["Fe+3"], ["Fe+2"])
        for t in range(0.0, DURATION; length = 121)
            state = aqueous_state(run.simulation, t)
            values = [observe(operators["Eh"], run.simulation, t), observe(yue, state),
                (observe(operators[k], run.simulation, t) for k in ("H", "Co", "Fe"))..., pH(state),
                1e3 * total(run, "K+", t), phase_amount(run.simulation, "Ore jarosite", t),
                solid_amount(run.simulation, "Goethite", t), solid_amount(run.simulation, "Pyrite", t),
                solid_amount(run.simulation, "Gangue", t), solid_amount(run.simulation, "FeS-alt", t),
                observe(operators["S0"], run.simulation, t), 1e3 * solid_amount(run.simulation, "H2S exported", t)]
            println(io, variant, ",", @sprintf("%.4g", t), ",", join((@sprintf("%.6g", v) for v in values), ","))
        end
    end
end
println("Results written to ", joinpath(OUTPUT, "results.csv"))
