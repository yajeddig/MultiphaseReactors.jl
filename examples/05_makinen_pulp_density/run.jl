# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 5: bioleaching of cobalt-bearing pyrite tailings in 1 L reactors at 50 and
# 100 g/L of solid (Mäkinen et al., 2020, Fig. 2 and 3). The test at 50 g/L is simulated
# with the parameters calibrated on it (calibration/fit_50.toml, written by calibrate.jl)
# or, without that file, with the starting values of the campaign. The test at 100 g/L is
# simulated with the same values, without any change: a prediction, read against a
# criterion written in README.md before the computation.
#
# Run from the repository root:
#     julia --project=. examples/05_makinen_pulp_density/run.jl [variant] [fit=<name>]
#
# `variant` names a sensitivity: the campaigns `campaign_50_<variant>.yaml` and
# `campaign_100_<variant>.yaml`, with `calibration/fit_50_<variant>.toml` if it exists
# and the values of the base case otherwise. `fit=<name>` takes the values of another
# calibration, `calibration/fit_<name>.toml` (`joint`, `joint_capacity`: the two tests
# calibrated together; `100alone`, `100alone_capacity`: the test at 100 g/L alone, the test
# at 50 g/L being then predicted); the deviations of both tests are those of these values.
#
# Writes results.csv (results_<variant>.csv, results_<name>.csv): the simulated quantities
# of both tests every tenth of a day. The measured data are read as in example 3.

using MultiphaseReactors
using Printf
using TOML

const HERE = @__DIR__
# Directory of the outputs: this one, or MULTIPHASEREACTORS_OUTPUT (the test suite uses a
# temporary directory so as not to rewrite the versioned results).
const OUTPUT = get(ENV, "MULTIPHASEREACTORS_OUTPUT", HERE)
# The arguments are only read when the file is run as a script (the test suite includes it).
const ARGUMENTS = (abspath(PROGRAM_FILE) == @__FILE__) ? ARGS : String[]
const VARIANT = (i = findfirst(a -> !startswith(a, "fit="), ARGUMENTS); i === nothing ? "" : "_" * ARGUMENTS[i])
const FIT_NAME = (i = findfirst(startswith("fit="), ARGUMENTS); i === nothing ? nothing : ARGUMENTS[i][5:end])
const PYRITE = 5.7895                                          # mol of pyrite per kg of tailings
const TAILINGS = Dict("50" => 0.050, "100" => 0.100)          # kg in the reactor
# Sulfuric acid needed to oxidise the 0.14388 mol of ferrous iron before the tailings are
# added (half a mole per mole of iron): counted or not in the published total.
const PREOXIDATION_ACID = 0.14388 / 2
const SULFURIC_ACID = 98.079 / 0.95                            # g of acid at 95 % per mol
const SODIUM_HYDROXIDE = 39.997 / 0.50                         # g of base at 50 % per mol
const END_MEMBERS = ("K", "Na", "NH4", "H3O")

const CAMPAIGNS = Dict(name => load_campaign(joinpath(HERE, "campaign_$(name)$(VARIANT).yaml")) for name in ("50", "100"))
const FIT = begin
    files = FIT_NAME === nothing ? [joinpath(HERE, "calibration", "fit_50$(suffix).toml") for suffix in unique((VARIANT, ""))] :
            [joinpath(HERE, "calibration", "fit_$(FIT_NAME).toml")]
    found = findfirst(isfile, files)
    found === nothing ? nothing : TOML.parsefile(files[found])
end
const VALUES = FIT === nothing ? Pair{String,Float64}[] :
               [name => Float64(value) for (name, value) in zip(FIT["parameters"], FIT["values"])]
const SIMULATIONS = Dict(name => only(simulate(CAMPAIGNS[name], VALUES)) for name in ("50", "100"))
const OBJECTIVE = calibration_objective(CAMPAIGNS["50"], VALUES)

trial(name) = only(CAMPAIGNS[name].trials)
observation(name, quantity) = only(o for o in trial(name).problem.observations if o.name == quantity)
jarosite(simulation, t) = [solid_amount(simulation, "Jarosite ($member)", t) for member in END_MEMBERS]

function state(name, t)
    simulation, config = SIMULATIONS[name], trial(name).problem.config
    solution = aqueous_state(simulation, t)
    value(quantity) = observe(observation(name, quantity).operator, simulation, t)
    return (; t, Eh = value("Eh"), pH = pH(solution), Co = value("Co"), Ni = value("Ni"), Zn = value("Zn"), Fe = value("Fe"),
        acid = extent(simulation, "acid", t), base = extent(simulation, "base", t),
        pyrite = 100 * (1 - solid_amount(simulation, "Pyrite", t) / first(s.initial for s in simulation.model.solids if s.name == "Pyrite")),
        cells = solid_amount(simulation, "Biomass", t) / 1000, oxidised = extent(simulation, "biological oxidation", t),
        ionic_strength = MultiphaseReactors.ionic_strength(solution), jarosite = sum(jarosite(simulation, t)),
        ferrous = solution.totals[findfirst(==("Fe+2"), species_names(config.system.components))] / solution.water_mass)
end

const RESULTS = Dict(name => [state(name, t) for t in vcat(trial(name).problem.tspan[1], 0.0:0.1:floor(trial(name).problem.tspan[2]))]
                     for name in ("50", "100"))

open(joinpath(OUTPUT, "results$(VARIANT)$(FIT_NAME === nothing ? "" : "_" * FIT_NAME).csv"), "w") do io
    println(io, "trial,t_day,Eh_mV,pH,Co_pct,Ni_pct,Zn_pct,Fe_g_L,acid_mol,base_mol,pyrite_dissolved_pct,cells_per_mL,Fe2_oxidised_mol,ionic_strength,jarosite_mol,Fe2_mol_per_kg")
    for name in ("50", "100"), row in RESULTS[name]
        @printf(io, "%s,%.2f,%.1f,%.3f,%.2f,%.2f,%.2f,%.3f,%.5f,%.5f,%.2f,%.4g,%.5f,%.3f,%.5f,%.4g\n", name, row.t, row.Eh, row.pH,
            row.Co, row.Ni, row.Zn, row.Fe, row.acid, row.base, row.pyrite, row.cells, row.oxidised, row.ionic_strength, row.jarosite, row.ferrous)
    end
end

# Root mean square deviation of a series, simulated less measured, over the measured dates.
# With `from`, over the dates from that day on.
function deviation(name, quantity; from = -Inf)
    measured = observation(name, quantity)
    residuals = [observe(measured.operator, SIMULATIONS[name], t) - y for (t, y) in zip(measured.series.times, measured.series.values) if t >= from]
    return sqrt(sum(abs2, residuals) / length(residuals))
end

# Measured pH (Fig. 2): outside the objective.
function measured_pH(name)
    file = joinpath(observations_path(trial(name).problem.config), "fig2_reacteurs_batch_pH.csv")
    rows = [split(line, ',') for line in readlines(file)[2:end]]
    return [(parse(Float64, row[2]), parse(Float64, row[3])) for row in rows if row[1] == "pH_SL_$(name)gL"]
end

# Totals quoted in the text of the article, per kg of tailings.
function quoted(name, quantity)
    file = joinpath(observations_path(trial(name).problem.config), "texte_valeurs_finales.csv")
    rows = [split(line, ',') for line in readlines(file)[2:end]]
    return parse(Float64, only(row for row in rows if row[1] == "$(quantity)_SL_$(name)gL")[3])
end

final(name) = last(RESULTS[name])
final_iron(name) = (simulated = final(name).Fe, measured = only(observation(name, "Fe").series.values))
base_total(name) = (simulated = final(name).base * SODIUM_HYDROXIDE / TAILINGS[name], measured = quoted(name, "base"))
# Acid of the regulation after the tailings are added, against the published total and
# against that total less the acid of the oxidation of the ferrous iron before it.
acid_total(name) = (simulated = final(name).acid * SULFURIC_ACID / TAILINGS[name], measured = quoted(name, "acide"),
    measured_less_preoxidation = quoted(name, "acide") - PREOXIDATION_ACID * SULFURIC_ACID / TAILINGS[name])

# Oxygen taken up per litre between the measured dates of the cobalt, in mg/L/h. From the
# measurements: the pyrite dissolved with the cobalt and oxidised to sulfate (3.75 mol of
# oxygen per mole). In the model: a quarter of a mole per mole of ferrous iron oxidised.
function oxygen_demand(name)
    cobalt = observation(name, "Co").series
    rows = RESULTS[name]
    oxidised(t) = rows[argmin([abs(row.t - t) for row in rows])].oxidised
    return [(a, b, 32000 * 3.75 * PYRITE * TAILINGS[name] * (y - x) / 100 / (24 * (b - a)), 32000 / 4 * (oxidised(b) - oxidised(a)) / (24 * (b - a)))
            for ((a, x), (b, y)) in zip(zip(cobalt.times, cobalt.values), zip(cobalt.times[2:end], cobalt.values[2:end]))]
end

# Regime of the biological oxidation at a date: ferrous iron over the half-saturation, and
# the rate of oxidation over what the biomass would oxidise at saturation.
function regime(name, t)
    values = Dict(VALUES)
    half_saturation = get(values, "half_saturation", trial(name).problem.config.raw["biology"]["Ks"])
    activity = get(values, "activity_cell", trial(name).problem.config.raw["biology"]["activity"])
    simulation = SIMULATIONS[name]
    row = RESULTS[name][argmin([abs(r.t - t) for r in RESULTS[name]])]
    rate = (extent(simulation, "biological oxidation", t + 0.05) - extent(simulation, "biological oxidation", t - 0.05)) / 0.1
    return (; ratio = row.ferrous / half_saturation, rate, capacity = activity * 1000 * row.cells)
end

# Criterion of the prediction at 100 g/L (README.md): each line is (quantity, deviation at
# 100 g/L, limit, deviation of the calibration at 50 g/L).
relative(pair) = abs(pair.simulated / pair.measured - 1)
const CRITERION = [
    ("Cobalt yield, root mean square deviation (points)", deviation("100", "Co"), 10.0, deviation("50", "Co")),
    ("Nickel yield, root mean square deviation (points)", deviation("100", "Ni"), 10.0, deviation("50", "Ni")),
    ("Potential, root mean square deviation (mV)", deviation("100", "Eh"), 30.0, deviation("50", "Eh")),
    ("Final iron, relative deviation (%)", 100 * relative(final_iron("100")), 20.0, 100 * relative(final_iron("50"))),
    ("Total of base, relative deviation (%)", 100 * relative(base_total("100")), 30.0, 100 * relative(base_total("50")))]

# The same limits read on the test at 50 g/L (criterion of the joint calibration).
const LIMITS_50 = [
    ("Cobalt yield, root mean square deviation (points)", deviation("50", "Co"), 10.0),
    ("Nickel yield, root mean square deviation (points)", deviation("50", "Ni"), 10.0),
    ("Potential, root mean square deviation (mV)", deviation("50", "Eh"), 30.0),
    ("Final iron, relative deviation (%)", 100 * relative(final_iron("50")), 20.0),
    ("Total of base, relative deviation (%)", 100 * relative(base_total("50")), 30.0)]

if abspath(PROGRAM_FILE) == @__FILE__
    @printf("Objective of the test at 50 g/L: %.2f%s\n", OBJECTIVE, FIT === nothing ? " (starting values of the campaign)" : "")
    println("\n| Limits on the test at 50 g/L | Deviation | Limit | Met |")
    println("|---|---|---|---|")
    for (label, value, limit) in LIMITS_50
        @printf("| %s | %.1f | %.0f | %s |\n", label, value, limit, value <= limit ? "yes" : "no")
    end
    println("\n| Criterion at 100 g/L | Deviation | Limit | Met | At 50 g/L | Ratio (at most 2) |")
    println("|---|---|---|---|---|---|")
    for (label, value, limit, reference) in CRITERION
        @printf("| %s | %.1f | %.0f | %s | %.1f | %.1f |\n", label, value, limit, value <= limit ? "yes" : "no", reference, value / reference)
    end
    println("\n| Quantity | 50 g/L: measured | simulated | 100 g/L: measured | simulated |")
    println("|---|---|---|---|---|")
    @printf("| Zinc yield, root mean square deviation (points) | - | %.1f | - | %.1f |\n", deviation("50", "Zn"), deviation("100", "Zn"))
    @printf("| Potential from day 3, root mean square deviation (mV) | - | %.1f | - | %.1f |\n", deviation("50", "Eh"; from = 2.5), deviation("100", "Eh"; from = 2.5))
    @printf("| pH, root mean square deviation, outside the objective | - | %.2f | - | %.2f |\n",
        (sqrt(sum(abs2(pH(aqueous_state(SIMULATIONS[n], t)) - y) for (t, y) in measured_pH(n)) / length(measured_pH(n))) for n in ("50", "100"))...)
    @printf("| Final iron (g/L) | %.1f | %.1f | %.1f | %.1f |\n", final_iron("50").measured, final_iron("50").simulated, final_iron("100").measured, final_iron("100").simulated)
    @printf("| Base (g of NaOH at 50 %% per kg) | %.0f | %.0f | %.0f | %.0f |\n", base_total("50").measured, base_total("50").simulated, base_total("100").measured, base_total("100").simulated)
    @printf("| Base (mol) | %.3f | %.3f | %.3f | %.3f |\n", (x * TAILINGS[n] / SODIUM_HYDROXIDE for n in ("50", "100") for x in (base_total(n).measured, base_total(n).simulated))...)
    @printf("| Acid (g of H2SO4 at 95 %% per kg), published total | %.0f | %.0f | %.0f | %.0f |\n", acid_total("50").measured, acid_total("50").simulated, acid_total("100").measured, acid_total("100").simulated)
    @printf("| Acid, published total less the oxidation of the ferrous iron before the tailings | %.0f | %.0f | %.0f | %.0f |\n",
        acid_total("50").measured_less_preoxidation, acid_total("50").simulated, acid_total("100").measured_less_preoxidation, acid_total("100").simulated)
    for name in ("50", "100")
        simulation, rows = SIMULATIONS[name], RESULTS[name]
        formed = jarosite(simulation, last(rows).t)
        above = count(row -> row.ionic_strength > 1.0, rows[2:end]) / 10
        @printf("\n%s g/L, day %g: pyrite dissolved %.0f %%; jarosite %.1f mmol (%s), %.1f mmol of iron; ionic strength %.2f to %.2f mol/kg, above 1 mol/kg during %.1f days; %.2e cells/mL\n",
            name, last(rows).t, last(rows).pyrite, 1e3 * sum(formed),
            join((@sprintf("%s %.0f %%", member, 100 * amount / sum(formed)) for (member, amount) in zip(END_MEMBERS, formed)), ", "),
            3e3 * sum(formed), minimum(row.ionic_strength for row in rows), maximum(row.ionic_strength for row in rows), above, last(rows).cells)
        # Oxygen taken up by the oxidation of the ferrous iron (a quarter of a mole per mole), by period.
        periods = [0.0, 3.0, 6.0, 10.0, 14.0, 17.0, 20.0]
        at(t) = rows[findfirst(row -> row.t >= t - 1e-9 && row.t >= 0, rows)]
        uptake = [(b, 32000 / 4 * (at(b).oxidised - at(a).oxidised) / (24 * (b - a))) for (a, b) in zip(periods, periods[2:end]) if b <= last(rows).t + 1e-9]
        println("  oxygen uptake by period (mg/L/h, up to day): ", join((@sprintf("%g: %.0f", b, rate) for (b, rate) in uptake), "; "))
        println("  oxygen per litre between the dates of the cobalt (mg/L/h), from the measurements / simulated: ",
            join((@sprintf("%.0f-%.0f: %.0f / %.0f", a, b, measured, simulated) for (a, b, measured, simulated) in oxygen_demand(name)), "; "))
        println("  regime (day: ferrous iron over the half-saturation, rate over the capacity of the biomass): ",
            join((@sprintf("%g: %.2f, %.2f", t, regime(name, t).ratio, regime(name, t).rate / regime(name, t).capacity) for t in (3.0, 6.0, 10.0, 14.0)), "; "))
        println("  | Day | Eh (mV) | pH | Co (%) | Ni (%) | Zn (%) | Fe (g/L) | Acid (mol) | Base (mol) | Pyrite dissolved (%) |")
        println("  |---|---|---|---|---|---|---|---|---|---|")
        for row in rows
            row.t in (trial(name).problem.tspan[1], 0.0, 1.0, 3.0, 6.0, 10.0, 14.0, 17.0, 20.0) || continue
            @printf("  | %g | %.0f | %.2f | %.1f | %.1f | %.1f | %.1f | %.3f | %.3f | %.0f |\n", row.t, row.Eh, row.pH, row.Co, row.Ni, row.Zn, row.Fe, row.acid, row.base, row.pyrite)
        end
    end
end
