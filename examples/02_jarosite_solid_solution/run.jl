# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Example 2: precipitation of a jarosite with four end members (K, Na, NH4, H3O) as an
# ideal solid solution, at 42 degC. An acid ferric sulfate solution is partly neutralised
# with sodium hydroxide; the jarosite appears, grows and reaches equilibrium. The final
# state is compared with the equilibrium computed by PHREEQC.
#
# Run from the repository root:
#     julia --project=. examples/02_jarosite_solid_solution/run.jl
#
# The script prints the results and writes `results.csv` next to it.

using MultiphaseReactors
using Printf
using TOML

const HERE = @__DIR__
# Directory of the outputs: this one, or MULTIPHASEREACTORS_OUTPUT (the test suite uses a
# temporary directory so as not to rewrite the versioned results).
const OUTPUT = get(ENV, "MULTIPHASEREACTORS_OUTPUT", HERE)
const DAY = 1440.0                      # minutes
const DURATION = 5 * DAY
const PHASE = "Jarosite"

config = load_config(joinpath(HERE, "config.yaml"))
system = config.system
reactor = ReactorModel(config)
members = [reactor.solids[s].name for s in only(reactor.phases).members]
reference = TOML.parsefile(joinpath(HERE, "phreeqc_equilibrium.toml"))

println("== Constants of the end members at ", config.temperature - 273.15, " degC ==")
@printf("%-15s %12s %12s   %s\n", "End member", "log K", "raw, 25 degC", "PHREEQC input")
for (i, mineral) in enumerate(system.minerals)
    record = findfirst(r -> r.name == mineral.name, config.overrides)
    raw = record === nothing ? "" : @sprintf("%.3f", config.overrides[record].database_value)
    value = logk(system.logk_minerals[i], config.temperature)
    @printf("%-15s %12.4f %12s   %.4f\n", mineral.name, value, raw,
        reference["log_k"][findfirst(==(mineral.name), reference["members"])])
end
ammonia = findfirst(==("NH3"), species_names(system.secondary))
@printf("NH4+ = NH3 + H+: log K = %.4f (PHREEQC input %.4f)\n\n",
    -logk(system.logk_secondary[ammonia], config.temperature), reference["ammonia_log_k"])

simulation = simulate(config, (0.0, DURATION))
println("== Simulation ==")
println(simulation)
for event in simulation.events
    @printf("  %-12s %-10s at %7.1f min\n", event.kind, event.name, event.time)
end
appearance = only(e for e in simulation.events if e.kind == :appearance)
@printf("  total saturation at the appearance: %.3f\n\n",
    total_saturation(aqueous_state(simulation, appearance.time), members))

# Time series for the figure.
times = sort!(unique!(vcat(collect(range(0.0, 2 * DAY; length = 289)),
    collect(range(2 * DAY, DURATION; length = 37)), appearance.time)))
open(joinpath(OUTPUT, "results.csv"), "w") do io
    println(io, "time_min,pH,ionic_strength,total_saturation,phase_mol,",
        join("x_" .* members, ","), ",", join("n_" .* members, ","), ",",
        join("m_" .* ["Fe+3", "K+", "Na+", "NH4+"], ","))
    for t in times
        state = aqueous_state(simulation, t)
        fractions = last.(phase_composition(simulation, PHASE, t))
        values = [t, pH(state), ionic_strength(state), total_saturation(state, members),
            phase_amount(simulation, PHASE, t), fractions...,
            (solid_amount(simulation, m, t) for m in members)...,
            (state.totals[findfirst(==(c), species_names(system.components))] / state.water_mass
             for c in ("Fe+3", "K+", "Na+", "NH4+"))...]
        println(io, join((@sprintf("%.8g", v) for v in values), ","))
    end
end

# Final state against the equilibrium of PHREEQC.
final = aqueous_state(simulation, DURATION)
component_total(name) = final.totals[findfirst(==(name), species_names(system.components))] /
                        final.water_mass
deviation(value, expected) = abs(value - expected) / abs(expected)
println("== Final state (", DURATION / DAY, " days) against the equilibrium of PHREEQC ==")
@printf("%-22s %14s %14s %10s\n", "Quantity", "model", "PHREEQC", "deviation")
deviations = Float64[]
for (name, expected) in zip(reference["members"], reference["amounts"])
    value = solid_amount(simulation, name, DURATION)
    push!(deviations, deviation(value, expected))
    @printf("%-22s %14.6e %14.6e %9.3f %%\n", name * " (mol)", value, expected, 100 * deviations[end])
end
for (name, expected) in sort!(collect(reference["totals"]))
    value = component_total(name)
    push!(deviations, deviation(value, expected))
    @printf("%-22s %14.6e %14.6e %9.3f %%\n", name * " (mol/kg)", value, expected, 100 * deviations[end])
end
@printf("%-22s %14.4f %14.4f %10.4f\n", "pH", pH(final), reference["pH"], pH(final) - reference["pH"])
@printf("%-22s %14.6f %14.6f\n", "water (kg)", final.water_mass, reference["water_mass"])
const WORST_DEVIATION = maximum(deviations)
@printf("\nLargest deviation: %.3f %% (criterion 1 %%); element balance %.1e; total saturation %.6f\n",
    100 * WORST_DEVIATION, simulation.element_error, total_saturation(final, members))
println("Results written to ", joinpath(OUTPUT, "results.csv"))
