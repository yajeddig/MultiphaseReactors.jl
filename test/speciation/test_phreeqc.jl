# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Verification against PHREEQC, run with a database rebuilt from the same XML export
# (tools/phreeqc/). The reference results are in test/fixtures/phreeqc/.
#
# PHREEQC interpolates the Debye-Hueckel parameters linearly in temperature. With the
# default `interpolation = :linear` the package uses the same parameters at every
# temperature and the comparison is strict. With the optional cubic spline the
# parameters are the same at 25 and 60 degC (temperatures of the database table) and
# differ slightly at 42 degC: the deviation is bounded with a documented tolerance.
#
# Gases: the constants of the database refer to 1 bar, PHREEQC works in atm. The
# converter shifts the gas constants, so a PHREEQC saturation index of a gas is
# log10 of its fugacity in atm.

const FIXTURES = joinpath(@__DIR__, "..", "fixtures", "phreeqc")
const STRICT = 1e-6            # on log10 m, pH, SI
const MINIMUM_MOLALITY = 1e-30
const LOG_ATM_IN_BAR = log10(1.01325)

# Lists of names read from TOML: an empty list has no element type, and the type the
# parser gives it depends on the Julia version.
name_list(values) = String[string(v) for v in values]

function compare_with_phreeqc(case, reference, interpolation)
    system = ChemicalSystem(DB, name_list(case["components"]);
        minerals = name_list(case["minerals"]), gases = name_list(case["gases"]),
        solvent = "H2O")
    model = activity_model(:bdot, DB, system; interpolation)
    names = species_names(aqueous_species(system))
    nc = length(system.components)
    stoichiometry = [MultiphaseReactors.I(nc); system.nu_secondary]
    worst = Dict(:log_m => 0.0, :pH => 0.0, :si => 0.0, :strength => 0.0, :water => 0.0)
    worst_by_temperature = Dict{Float64,Float64}()

    for expected in reference["state"]
        T = expected["temperature"]
        molalities = [get(expected["molality"], n, 0.0) for n in names]
        totals = [sum(stoichiometry[:, c] .* molalities) for c in 1:nc]
        state = speciate(SpeciationProblem(system, model, totals;
            water_mass = expected["water_mass"], temperature = T))

        deviation = 0.0
        for (i, name) in enumerate(names)
            i == system.solvent && continue
            molalities[i] > MINIMUM_MOLALITY || continue
            deviation = max(deviation, abs(log10(state.molalities[i]) - log10(molalities[i])))
            log_activity = state.ln_activities[i] / log(10)
            deviation = max(deviation, abs(log_activity - expected["log_activity"][name]))
        end
        worst[:log_m] = max(worst[:log_m], deviation)
        worst_by_temperature[T] = max(get(worst_by_temperature, T, 0.0), deviation)
        worst[:pH] = max(worst[:pH], abs(pH(state) - expected["pH"]))
        worst[:strength] = max(worst[:strength],
            abs(ionic_strength(state) / expected["ionic_strength"] - 1))
        worst[:water] = max(worst[:water],
            abs(log10(water_activity(state)) - expected["log_water_activity"]))
        indices = [saturation_indices(state); log_fugacities(state) .- LOG_ATM_IN_BAR]
        phases = [name_list(case["minerals"]); name_list(case["gases"])]
        for (value, phase) in zip(indices, phases)
            # A phase with an absent component: -Inf here, -999.999 in PHREEQC.
            if value == -Inf
                @test expected["saturation_index"][phase] < -999
                continue
            end
            difference = abs(value - expected["saturation_index"][phase])
            worst[:si] = max(worst[:si], difference)
            worst_by_temperature[T] = max(worst_by_temperature[T], difference)
        end
        # PHREEQC solutions are neutral: so is ours, without imposing it. The bound is
        # the convergence tolerance of PHREEQC, which sets the accuracy of the totals.
        @test abs(charge_imbalance(state)) < 1e-7
    end
    return worst, worst_by_temperature
end

@testset "Verification against PHREEQC" begin
    cases = TOML.parsefile(joinpath(FIXTURES, "cases.toml"))
    @test issetequal(keys(cases), ["sulfuric_acid", "carbonates", "fe_so4"])

    for (name, case) in sort!(collect(cases); by = first)
        @testset "$name" begin
            reference = TOML.parsefile(joinpath(FIXTURES, name * ".toml"))
            @test length(reference["state"]) ==
                  length(case["solutions"]) * length(case["temperatures"])

            # The fixture holds exactly the species of the system.
            system = ChemicalSystem(DB, name_list(case["components"]); solvent = "H2O")
            @test issetequal(species_names(system.secondary), case["species"])
            @test maximum(s["ionic_strength"] for s in reference["state"]) > 0.4

            @testset "default parameters (linear interpolation)" begin
                worst, _ = compare_with_phreeqc(case, reference, :linear)
                @test worst[:log_m] < STRICT
                @test worst[:pH] < STRICT
                @test worst[:si] < STRICT
                @test worst[:strength] < STRICT
                @test worst[:water] < STRICT
            end

            @testset "optional cubic spline" begin
                _, by_temperature = compare_with_phreeqc(case, reference, :spline)
                # Strict at the temperatures of the database table.
                @test by_temperature[298.15] < STRICT
                @test by_temperature[333.15] < STRICT
                # Documented tolerance at 42 degC, where the interpolations differ.
                @test STRICT < by_temperature[315.15] < 0.01
            end
        end
    end
end
