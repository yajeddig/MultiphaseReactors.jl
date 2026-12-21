# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 6: precipitation of gypsum from equimolar mixtures of CaCl2 and Na2SO4 (Ossorio
# et al., 2017), eight conditions. The script reports first what does not depend on the
# kinetic constants, then the calibrations stored by calibrate.jl.
#
# - The saturation index of gypsum at the mixing, per condition, as the package computes
#   it, as the authors give it and as PHREEQC computes it with two databases
#   (phreeqc_saturation.toml, written by reference.py).
# - The constants of gypsum and of its ion pairs against temperature, and what those of
#   the database of the authors change.
# - The orders of magnitude that follow for the rate of nucleation.
# - The calibrations on the eight curves of crystallisation: the law of nucleation and
#   growth with several orders of growth, and the law of the empirical delay; their
#   objectives, the curves they give, the induction times they give against those of the
#   article, and the likelihood profiles.
# - The calibration on the induction times alone.
#
# Run from the repository root:
#     julia --project=. examples/06_gypsum_nucleation_growth/run.jl
#
# The script prints the tables and writes `saturation_indices.csv`,
# `temperature_dependence.csv` and `results.csv` next to it.

using MultiphaseReactors
using Printf
using TOML

# The campaigns and their variants are those of the calibration script, which also sets
# `HERE`, `SOLID` and `OUTPUT`, the directory of the stored calibrations.
Base.include(@__MODULE__, joinpath(@__DIR__, "calibrate.jl"))
# Directory of the tables written here: this one, or MULTIPHASEREACTORS_OUTPUT (the test
# suite uses a temporary directory so as not to rewrite the versioned results).
const RESULTS = get(ENV, "MULTIPHASEREACTORS_OUTPUT", HERE)

# Conditions of table 1 of the article: concentration of CaSO4 after mixing (mmol/L),
# temperature (degC) and saturation index of gypsum computed by the authors (PHREEQC,
# database minteq.v4).
const CONDITIONS = [(50, 4, 0.59), (50, 12, 0.56), (50, 21, 0.53), (50, 30, 0.49), (50, 40, 0.46),
    (75, 21, 0.75), (100, 21, 0.90), (150, 21, 1.13)]
label(concentration, temperature) = "$(concentration)mM_$(temperature)C"

# PHREEQC on the same solutions: with its Pitzer database, the reference for the activity
# model, and with minteq.v4, the database of the authors.
const REFERENCE = TOML.parsefile(joinpath(HERE, "phreeqc_saturation.toml"))
phreeqc(concentration, temperature) = only(c for c in REFERENCE["condition"]
                                           if (c["concentration"], c["temperature"]) == (concentration, temperature))
configuration(concentration, temperature) = load_config(joinpath(HERE, "config_" * label(concentration, temperature) * ".yaml"))
# Saturation index of gypsum in the solution of a configuration, with the Davies equation
# and the constants of another chemical system.
function davies_index(config, system = config.system)
    state = speciate(SpeciationProblem(system, activity_model(:davies, config.database, system),
        initial_state(config).totals; temperature = config.temperature))
    return saturation_index(state, SOLID)
end

# Per condition: the solution at the mixing with the activity model of the configuration
# (B-dot) and with the Davies equation, and the share of the calcium that the gypsum
# holds at equilibrium.
const INDICES = map(CONDITIONS) do (concentration, temperature, authors)
    config = configuration(concentration, temperature)
    mixed = initial_state(config)
    reference = phreeqc(concentration, temperature)
    # The amount at equilibrium does not depend on the kinetics: one second is simulated.
    formed = equilibrium_amount(simulate(config, (0.0, 1.0)), SOLID)
    calcium = mixed.totals[findfirst(==("Ca+2"), species_names(config.system.components))]
    (; concentration, temperature, authors, ionic_strength = ionic_strength(mixed),
        bdot = saturation_index(mixed, SOLID), davies = davies_index(config),
        pitzer = reference["pitzer_saturation_index"], minteq = reference["minteq_saturation_index"],
        minteq_molar = reference["minteq_saturation_index_molar"], precipitable = formed / calcium)
end

println("== Saturation index of gypsum at the mixing ==")
@printf("%7s %5s %10s %8s %9s | %7s %7s | %8s %14s %13s\n", "mmol/L", "degC", "I, mol/kg", "authors",
    "minteq.v4", "B-dot", "Davies", "Pitzer", "B-dot - Pitzer", "precipitable")
open(joinpath(RESULTS, "saturation_indices.csv"), "w") do io
    println(io, "CaSO4_mmol_L,T_C,ionic_strength_mol_kg,SI_gyp_authors,SI_gyp_phreeqc_minteq_v4,",
        "SI_gyp_phreeqc_minteq_v4_molar,SI_gyp_bdot,SI_gyp_davies,SI_gyp_phreeqc_pitzer,precipitable_fraction")
    for row in INDICES
        @printf("%7d %5d %10.3f %8.2f %9.3f | %7.3f %7.3f | %8.3f %14.3f %12.1f%%\n", row.concentration,
            row.temperature, row.ionic_strength, row.authors, row.minteq, row.bdot, row.davies, row.pitzer,
            row.bdot - row.pitzer, 100 * row.precipitable)
        @printf(io, "%d,%d,%.4f,%.2f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n", row.concentration, row.temperature,
            row.ionic_strength, row.authors, row.minteq, row.minteq_molar, row.bdot, row.davies, row.pitzer,
            row.precipitable)
    end
end

# Temperature, at 50 mmol/L. The constant of the dissolution of gypsum and that of the
# formation of the pair CaSO4 in Thermoddem (polynomials in temperature), in minteq.v4 (a
# value at 25 degC and a constant enthalpy) and in pitzer.dat (gypsum only: this model has
# no such pair). Then the index of the package with the Davies equation when the
# constants of minteq.v4 replace those of Thermoddem one after the other: gypsum, the
# pair CaSO4, the pair NaSO4-.
const MINTEQ = REFERENCE["minteq_v4"]
# name in the system, log K of its dissociation at 25 degC and enthalpy of it, J/mol
const SWAPS = [("Gypsum", MINTEQ["gypsum_log_k"], 1000 * MINTEQ["gypsum_delta_h"]),
    ("CaSO4", -MINTEQ["CaSO4_log_k"], -1000 * MINTEQ["CaSO4_delta_h"]),
    ("NaSO4-", -MINTEQ["NaSO4_log_k"], -1000 * MINTEQ["NaSO4_delta_h"])]
const TEMPERATURE = map(filter(c -> first(c) == 50, CONDITIONS)) do (concentration, temperature, authors)
    config = configuration(concentration, temperature)
    system = config.system
    reference = phreeqc(concentration, temperature)
    gypsum = logk(system.logk_minerals[findfirst(m -> m.name == SOLID, system.minerals)], config.temperature)
    pair = -logk(system.logk_secondary[findfirst(==("CaSO4"), species_names(system.secondary))], config.temperature)
    swapped = Float64[davies_index(config)]
    for (name, value, enthalpy) in SWAPS
        system, _ = override_logk(system, name, value; source = "minteq.v4", absolute = true, delta_h = enthalpy)
        push!(swapped, davies_index(config, system))
    end
    (; temperature, authors, gypsum, gypsum_minteq = reference["minteq_log_k_gypsum"],
        gypsum_pitzer = reference["pitzer_log_k_gypsum"], pair, pair_minteq = reference["minteq_log_k_CaSO4"],
        swapped, minteq = reference["minteq_saturation_index"])
end
println("\n== Temperature, 50 mmol/L: constants, and the index with those of minteq.v4 ==")
@printf("%5s | %10s %10s %10s | %10s %10s | %7s %8s %7s %8s | %9s\n", "degC", "gypsum", "minteq.v4", "pitzer.dat",
    "CaSO4", "minteq.v4", "Davies", "+ gypsum", "+ CaSO4", "+ NaSO4-", "minteq.v4")
open(joinpath(RESULTS, "temperature_dependence.csv"), "w") do io
    println(io, "T_C,log_k_gypsum_thermoddem,log_k_gypsum_minteq_v4,log_k_gypsum_pitzer,log_k_CaSO4_thermoddem,",
        "log_k_CaSO4_minteq_v4,SI_davies,SI_davies_gypsum_swapped,SI_davies_gypsum_CaSO4_swapped,",
        "SI_davies_gypsum_CaSO4_NaSO4_swapped,SI_phreeqc_minteq_v4")
    for row in TEMPERATURE
        @printf("%5d | %10.4f %10.4f %10.4f | %10.4f %10.4f | %7.3f %8.3f %7.3f %8.3f | %9.3f\n", row.temperature,
            row.gypsum, row.gypsum_minteq, row.gypsum_pitzer, row.pair, row.pair_minteq, row.swapped..., row.minteq)
        @printf(io, "%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n", row.temperature, row.gypsum,
            row.gypsum_minteq, row.gypsum_pitzer, row.pair, row.pair_minteq, row.swapped..., row.minteq)
    end
end
# Fall of the index from 4 to 40 degC, and the share of each constant in the gap between
# the package and the database of the authors.
fall(values) = first(values) - last(values)
const FALL = (; authors = fall([row.authors for row in TEMPERATURE]), minteq = fall([row.minteq for row in TEMPERATURE]),
    pitzer = fall([row.pitzer for row in INDICES if row.concentration == 50]),
    bdot = fall([row.bdot for row in INDICES if row.concentration == 50]),
    swapped = [fall([row.swapped[k] for row in TEMPERATURE]) for k in 1:4])
@printf("  fall of the index from 4 to 40 degC: authors %.3f, PHREEQC minteq.v4 %.3f, PHREEQC Pitzer %.3f, package B-dot %.3f, package Davies %.3f\n",
    FALL.authors, FALL.minteq, FALL.pitzer, FALL.bdot, FALL.swapped[1])
@printf("  with the constants of minteq.v4: gypsum %+.3f, pair CaSO4 %+.3f, pair NaSO4- %+.3f, in all %.3f\n",
    (FALL.swapped[k+1] - FALL.swapped[k] for k in 1:3)..., FALL.swapped[4])

# Orders of magnitude of the nucleation, J = A_n exp(-B_n / ln(Omega)^2), at 21 degC, for
# the two barriers that the induction times suggest (README.md): the ratio of J between
# 150 and 50 mmol/L, and the sensitivity d ln J / d ln Omega = 2 B_n / ln(Omega)^3, without
# dimension. An error `e` on the saturation index multiplies J by exp(ln(10) e times it).
ln_omega(row) = log(10) * row.bdot
at(concentration) = only(row for row in INDICES if row.concentration == concentration && row.temperature == 21)
const BARRIERS = (6.7, 27.0)
const NUCLEATION_RATIO = [exp(B * (1 / ln_omega(at(50))^2 - 1 / ln_omega(at(150))^2)) for B in BARRIERS]
const SENSITIVITY = [(B, concentration, 2 * B / ln_omega(at(concentration))^3)
                     for B in BARRIERS for concentration in (50, 150)]
println("\n== Nucleation: orders of magnitude at 21 degC, saturation indices of the package ==")
for (B, ratio) in zip(BARRIERS, NUCLEATION_RATIO)
    @printf("  B_n = %4.1f: J(150 mmol/L) / J(50 mmol/L) = %.2g\n", B, ratio)
end
for (B, concentration, value) in SENSITIVITY
    gap = at(concentration).bdot - at(concentration).davies
    @printf("  B_n = %4.1f, %3d mmol/L: d ln J / d ln Omega = %4.1f; from Davies to B-dot (%.3f on the index) J is multiplied by %.2g\n",
        B, concentration, value, gap, exp(log(10) * gap * value))
end

# Calibrations on the eight curves (calibrate.jl): the stored values, simulated again.
stored(name) = TOML.parsefile(joinpath(OUTPUT, "fit_$name.toml"))
const CURVES = ["curves", "curves_davies", "curves_early", "curves_late", "curves_order_1", "curves_order_1_free",
    "curves_order_1_early", "curves_order_1_late", "curves_order_3", "curves_order_free", "curves_no_growth",
    "empirical", "empirical_classical"]
const PROBLEMS = Dict(name => problem_of(name) for name in CURVES)
const OBJECTIVES = Dict(name => calibration_objective(PROBLEMS[name], fitted(name)) for name in CURVES)
# With one uncertainty for the eight curves, at the same values: the objective is then
# N ln(SSR / N), SSR being the sum of the squared deviations of alpha over the N points.
# With one uncertainty per curve, a curve that is missed costs the logarithm of its own
# deviation only.
pooled(entry) = sqrt(sum(entry["count"] .* entry["rms"] .^ 2) / sum(entry["count"]))
common(entry) = sum(entry["count"]) * log(pooled(entry)^2)
const COMMON_OBJECTIVES = Dict(name => common(stored(name)) for name in CURVES)
println("\n== Calibrations on the eight curves: 249 points ==")
@printf("%-21s %5s %10s %8s %11s %11s   %s\n", "calibration", "par.", "objective", "AIC", "pooled rms", "one uncert.",
    "root mean square deviation of alpha per curve")
for name in CURVES
    entry = stored(name)
    @printf("%-21s %5d %10.1f %8.1f %11.3f %11.1f   %s\n", name, length(entry["parameters"]), entry["objective"],
        entry["aic"], pooled(entry), COMMON_OBJECTIVES[name], join((@sprintf("%.3f", value) for value in entry["rms"]), " "))
end
for name in CURVES
    entry = stored(name)
    values = join(("$parameter = " * @sprintf("%.4g", value) for (parameter, value) in zip(entry["parameters"], entry["values"])), ", ")
    fixed = join(("$parameter = " * @sprintf("%.4g", value) for (parameter, value) in sort!(collect(entry["fixed"]))), ", ")
    println("  ", name, ": ", values, isempty(fixed) ? "" : "; fixed: " * fixed)
    haskey(entry, "log10_A_n_k_g3") && @printf("    log10(A_n k_g^3) = %.2f, Ea_n + 3 Ea_g = %.1f kJ/mol\n",
        entry["log10_A_n_k_g3"], entry["Ea_n_plus_3_Ea_g"])
end
# Calibrated again with one uncertainty for all the curves.
const RECALIBRATED = ["curves_common", "empirical_common", "empirical_classical_common"]
println("\n  calibrated with one uncertainty for the eight curves:")
for name in RECALIBRATED
    entry = stored(name)
    @printf("  %-27s objective %9.1f, pooled rms %.3f, per curve %s\n", name, entry["objective"], pooled(entry),
        join((@sprintf("%.3f", value) for value in entry["rms"]), " "))
end

# The curves of the model, each divided by its value at the time of the last point of the
# measured curve, as the observation is; and, for the law of nucleation and growth, the
# share of the gypsum that is the mass of its nuclei at the end of each curve.
const DRAWN = ["curves", "curves_order_1", "empirical", "empirical_classical"]
const SIMULATIONS = Dict(name => simulate(PROBLEMS[name], fitted(name)) for name in vcat(DRAWN, "curves_order_1_free", "curves_no_growth"))
open(joinpath(RESULTS, "results.csv"), "w") do io
    println(io, "calibration,condition,t_min,alpha")
    for name in DRAWN
        for (trial, simulation) in zip(PROBLEMS[name].trials, SIMULATIONS[name])
            operator = only(trial.problem.observations).operator
            times = collect(range(0.0, trial.problem.tspan[2]; length = 201))
            for (t, alpha) in zip(times, observe(operator, simulation, times))
                @printf(io, "%s,%s,%.4f,%.5f\n", name, trial.name, t / 60, alpha)
            end
        end
    end
end
const NUCLEI = Dict(name => [nuclei_fraction(simulation, SOLID, trial.problem.tspan[2])
                             for (trial, simulation) in zip(PROBLEMS[name].trials, SIMULATIONS[name])]
                    for name in ("curves", "curves_order_1", "curves_order_1_free", "curves_no_growth"))
println("\n== Share of the gypsum that is the mass of its nuclei at the end of each curve ==")
for name in ("curves", "curves_order_1", "curves_order_1_free", "curves_no_growth")
    @printf("  %-20s %s\n", name, join((@sprintf("%.1e", share) for share in NUCLEI[name]), " "))
end

# Check: the induction time that each calibration on the curves gives, read at 2 % of the
# gypsum that can form, against that of the tables of the article. The induction times and
# the start of the curves come from the same measurements: this is a check of coherence,
# not an independent validation.
println("\n== Induction times given by the calibrations on the curves, s (deviation in standard deviations) ==")
@printf("%-12s %9s", "condition", "measured")
foreach(name -> @printf(" %22s", name), DRAWN)
println()
for (k, condition) in enumerate(stored(first(DRAWN))["induction_times"]["conditions"])
    @printf("%-12s %9.0f", condition, stored(first(DRAWN))["induction_times"]["measured"][k])
    for name in DRAWN
        check = stored(name)["induction_times"]
        @printf(" %13.0f (%+5.1f)", check["modelled"][k], check["residuals"][k])
    end
    println()
end

# Test of the empirical law with a delay of the classical form, against the criterion
# written before its calibration: a root mean square deviation of alpha of 0.08 at most
# at 100 and 150 mmol/L; on each of the five curves at 50 mmol/L, at most that of the
# empirical law with a constant delay plus 0.02; induction times within 2 standard
# deviations.
const CRITERION = let classical = stored("empirical_classical"), constant = stored("empirical")
    (; concentrated = maximum(classical["rms"][7:8]) <= 0.08,
        dilute = all(classical["rms"][1:5] .<= constant["rms"][1:5] .+ 0.02),
        induction = maximum(abs, classical["induction_times"]["residuals"]) <= 2)
end
println("\n== Empirical law with a delay of the classical form: criterion written beforehand ==")
@printf("  deviation at 100 and 150 mmol/L at most 0.08: %s (%.3f, %.3f)\n", CRITERION.concentrated, stored("empirical_classical")["rms"][7:8]...)
@printf("  deviation at 50 mmol/L at most that of the constant delay + 0.02: %s (%s against %s)\n", CRITERION.dilute,
    join((@sprintf("%.3f", v) for v in stored("empirical_classical")["rms"][1:5]), " "),
    join((@sprintf("%.3f", v) for v in stored("empirical")["rms"][1:5]), " "))
@printf("  induction times within 2 standard deviations: %s (largest %.1f)\n", CRITERION.induction,
    maximum(abs, stored("empirical_classical")["induction_times"]["residuals"]))

# Likelihood profiles. Main calibration and the same at order 1: A_n, B_n and Ea_n, the
# growth being fixed, on 13 points of a window around the calibrated value. Free
# calibration, at order 1: the five constants, across their bounds. An interval that
# reaches an end of its grid is not bounded on that side.
const PROFILED = (("curves", ("A_n", "B_n", "Ea_n")), ("curves_order_1", ("A_n", "B_n", "Ea_n")),
    ("curves_order_1_free", ("A_n", "B_n", "k_g", "Ea_n", "Ea_g")))
const PROFILES = Dict((name, parameter) => TOML.parsefile(joinpath(OUTPUT, "profile_$(name)_$parameter.toml"))
                      for (name, parameters) in PROFILED for parameter in parameters)
println("\n== Likelihood profiles: 95 % interval ==")
for (name, parameters) in PROFILED, parameter in parameters
    stored_profile = PROFILES[(name, parameter)]
    @printf("  %-20s %-5s [%.4g, %.4g] within bounds [%.4g, %.4g]: bounded below %s, above %s\n", name, parameter,
        stored_profile["interval"]..., extrema(stored_profile["values"])..., stored_profile["bounded"]...)
end

# Calibration on the induction times alone and its sensitivities.
const INDUCTION_FITS = TOML.parsefile(joinpath(OUTPUT, "induction.toml"))
println("\n== Calibration on the eight induction times alone ==")
@printf("%-17s %9s %10s %7s %12s %17s %17s\n", "variant", "objective", "A_n", "B_n", "Ea_n, kJ/mol", "log10(A_n k_g^3)", "Ea_n + 3 Ea_g")
for name in INDUCTION_FITS["order"]
    entry = INDUCTION_FITS[name]
    @printf("%-17s %9.3f %10.3g %7.2f %12.1f %17.2f %17.1f\n", name, entry["objective"], entry["values"][1],
        entry["values"][2], entry["values"][3] / 1000, entry["log10_A_n_k_g3"], entry["Ea_n_plus_3_Ea_g"])
end

# The observations of the campaign: one induction time per condition, in log10.
const CAMPAIGN = load_campaign(joinpath(HERE, "campaign_induction.yaml"))
println("\n== Observations: induction time of the reflection (020), from the mixing ==")
@printf("%-12s %10s %12s %22s\n", "condition", "t_ind, s", "sd, decades", "interval at one sd, s")
for trial in CAMPAIGN.trials
    observation = only(trial.problem.observations)
    value, sd = only(observation.series.values), only(observation.sigma)
    @printf("%-12s %10.0f %12.3f %12.0f to %-6.0f\n", trial.name, 10^value, sd, 10^(value - sd), 10^(value + sd))
end
