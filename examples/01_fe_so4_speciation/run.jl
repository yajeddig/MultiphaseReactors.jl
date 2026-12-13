# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 1: speciation of the Fe-SO4-H2O system and saturation of jarosites and gypsum,
# from 25 to 60 degC, compared with PHREEQC.
#
# Run from the repository root:
#     julia --project=. examples/01_fe_so4_speciation/run.jl
#
# The script prints the results and writes `results.csv` next to it.

using MultiphaseReactors
using Printf
using TOML

const HERE = @__DIR__
# Directory of the outputs: this one, or MULTIPHASEREACTORS_OUTPUT (the test suite uses a
# temporary directory so as not to rewrite the versioned results).
const OUTPUT = get(ENV, "MULTIPHASEREACTORS_OUTPUT", HERE)
const FIXTURES = joinpath(pkgdir(MultiphaseReactors), "test", "fixtures", "phreeqc")
const TEMPERATURES = (298.15, 315.15, 333.15)

config = load_config(joinpath(HERE, "config.yaml"))
system = config.system
minerals = species_names(system.minerals)

println("== Chemical system ==")
show(stdout, MIME"text/plain"(), system)
println("\n")

# 1. Solution of the configuration file at three temperatures.
println("== Solution of config.yaml (pH 1.5 reached with H2SO4) ==")
@printf("%-8s %8s %8s %8s %10s", "T (degC)", "pH", "I", "Eh (V)", "H2SO4")
foreach(m -> @printf(" %14s", m), minerals)
println()
for T in TEMPERATURES
    problem = SpeciationProblem(system, config.model, config.solution; temperature = T)
    state = speciate(problem)
    @printf("%-8.0f %8.3f %8.4f %8.4f %10.5f", T - 273.15, pH(state),
        ionic_strength(state), Eh(state, config.redox_couple), state.reagent_added)
    foreach(si -> @printf(" %14.3f", si), saturation_indices(state))
    println()
end

# 2. Comparison with PHREEQC on the reference solutions (test/fixtures/phreeqc).
#    The totals of each PHREEQC solution are given to the native engine.
reference = TOML.parsefile(joinpath(FIXTURES, "fe_so4.toml"))
names = species_names(aqueous_species(system))
nc = length(system.components)
stoichiometry = [MultiphaseReactors.I(nc); system.nu_secondary]

function compare(interpolation)
    model = activity_model(:bdot, config.database, system; interpolation)
    rows = []
    for expected in reference["state"]
        molalities = [get(expected["molality"], n, 0.0) for n in names]
        totals = [sum(stoichiometry[:, c] .* molalities) for c in 1:nc]
        state = speciate(SpeciationProblem(system, model, totals;
            water_mass = expected["water_mass"], temperature = expected["temperature"]))
        log_m = maximum(abs(log10(state.molalities[i]) - log10(molalities[i]))
                        for i in eachindex(names) if i != system.solvent && molalities[i] > 1e-30)
        indices = saturation_indices(state)
        si = maximum(abs(indices[i] - expected["saturation_index"][m])
                     for (i, m) in enumerate(minerals))
        push!(rows, (; label = expected["label"], temperature = expected["temperature"],
            state, expected, log_m, si))
    end
    return rows
end

linear = compare(:linear)
spline = compare(:spline)

println("\n== Deviation from PHREEQC (largest over 5 solutions, I up to 1 mol/kg) ==")
@printf("%-8s %-28s %14s %14s\n", "T (degC)", "Debye-Hueckel interpolation", "max |dlog m|", "max |dSI|")
for T in TEMPERATURES, (title, rows) in (("linear (as PHREEQC)", linear), ("cubic spline (default)", spline))
    selected = filter(r -> r.temperature == T, rows)
    @printf("%-8.0f %-28s %14.1e %14.1e\n", T - 273.15, title,
        maximum(r.log_m for r in selected), maximum(r.si for r in selected))
end

# 3. Table of results for the figure.
open(joinpath(OUTPUT, "results.csv"), "w") do io
    println(io, "label,temperature_C,ionic_strength,pH,Eh_V,", join("SI_" .* minerals, ","),
        ",", join("SI_phreeqc_" .* minerals, ","))
    for r in linear
        values = [r.temperature - 273.15, ionic_strength(r.state), pH(r.state),
            Eh(r.state, config.redox_couple), saturation_indices(r.state)...,
            (r.expected["saturation_index"][m] for m in minerals)...]
        println(io, r.label, ",", join((@sprintf("%.8g", v) for v in values), ","))
    end
end
println("\nResults written to ", joinpath(OUTPUT, "results.csv"))
