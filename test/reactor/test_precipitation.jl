# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset verbose = true "Precipitation" begin
    system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Ca+2", "Na+"];
        minerals = ["Gypsum"], solvent = "H2O")
    model = activity_model(:bdot, DB, system)
    start(totals, T) = speciate(SpeciationProblem(system, model,
        solution_recipe(system; totals); temperature = T))

    @testset "up to equilibrium, against PHREEQC" begin
        reference = TOML.parsefile(joinpath(@__DIR__, "..", "fixtures", "phreeqc", "gypsum_equilibrium.toml"))
        @test length(reference["state"]) == 2
        for expected in reference["state"]
            T = expected["temperature"]
            initial = start(Dict("Ca+2" => expected["initial_calcium"],
                    "Na+" => expected["initial_sodium"], "SO4-2" => expected["initial_sulfate"]), T)
            @test saturation_index(initial, "Gypsum") > 0.3            # supersaturated
            solids = [mineral_solid(system, "Gypsum")]
            nu, ln_k = mineral_constants(system, "Gypsum", T)
            reactor = ReactorModel(system, model, initial; solids,
                reactions = [precipitation(system, solids, "Gypsum", fast_equilibrium(nu, ln_k; ions = 2, k = 1e-2))])
            duration = 5e4
            simulation = simulate(reactor, (0.0, duration))
            final = aqueous_state(simulation, duration)
            calcium = findfirst(==("Ca+2"), species_names(system.components))
            # Saturation ratio back to one, and the amount precipitated of PHREEQC to 1 %.
            @test abs(saturation_index(final, "Gypsum")) < 1e-3
            @test solid_amount(simulation, "Gypsum", duration) ≈ expected["gypsum"] rtol = 0.01
            @test final.totals[calcium] / final.water_mass ≈ expected["calcium"] rtol = 0.01
            @test final.water_mass ≈ expected["water_mass"] rtol = 1e-4   # water of hydration
            @test pH(final) ≈ expected["pH"] atol = 0.01
            @test simulation.element_error < 1e-8
            @test simulation.charge_error < 1e-8
            @test [(e.kind, e.name, e.time) for e in simulation.events] == [(:appearance, "Gypsum", 0.0)]
        end
    end

    @testset "nucleation threshold and induction time" begin
        T = 298.15
        nu, ln_k = mineral_constants(system, "Gypsum", T)
        law = PrecipitationRate(5e-4, nu, ln_k; ions = 2, omega_critical = 1.5,
            induction_time = 200.0, induction_width = 20.0)
        # Induction factor of the law: 1/2 at the induction time, 0 before, 1 after.
        factor = MultiphaseReactors.induction_factor
        @test factor(law, 200.0) == 0.5
        @test factor(law, 0.0) < 1e-8
        @test factor(law, 400.0) > 1 - 1e-8
        @test_throws ArgumentError PrecipitationRate(1.0, nu, ln_k; ions = 2, omega_critical = 0.9)
        @test_throws ArgumentError PrecipitationRate(1.0, nu, ln_k; ions = 2, induction_time = 10.0)

        # Undersaturated solution fed with calcium sulfate at constant rate.
        initial = start(Dict("Ca+2" => 0.005, "Na+" => 0.02, "SO4-2" => 0.015), T)
        @test saturation_index(initial, "Gypsum") < 0
        solids = [mineral_solid(system, "Gypsum")]
        reactor = ReactorModel(system, model, initial; solids,
            reactions = [precipitation(system, solids, "Gypsum", law)],
            feeds = [Feed(formula_components(system, "CaSO4"), 5e-5)])
        simulation = simulate(reactor, (0.0, 3000.0))
        onset = only(e for e in simulation.events if e.kind == :appearance)
        @test onset.name == "Gypsum"
        @test 100 < onset.time < 2000
        # The reaction starts when the saturation ratio reaches the threshold.
        @test saturation_index(aqueous_state(simulation, onset.time), "Gypsum") ≈ log10(1.5) atol = 1e-3
        # Nothing before the onset, almost nothing during the induction, then growth.
        @test solid_amount(simulation, "Gypsum", onset.time - 1) == 0.0
        early = solid_amount(simulation, "Gypsum", onset.time + 100.0)
        late = solid_amount(simulation, "Gypsum", onset.time + 500.0)
        @test 0 <= early < 1e-4 * late
        @test late > 1e-4
        # The rate follows the law: k W (Ω^(1/ν) - 1)^n f_ind, checked on the extent.
        t = onset.time + 200.0
        state = aqueous_state(simulation, t)
        drive = 10^(saturation_index(state, "Gypsum") / 2) - 1
        expected = 5e-4 * state.water_mass * drive * 0.5
        measured = (extent(simulation, "precipitation of Gypsum", t + 0.5) -
                    extent(simulation, "precipitation of Gypsum", t - 0.5))
        @test measured ≈ expected rtol = 0.02
        @test simulation.element_error < 1e-8

        # Below the threshold nothing happens, even above saturation.
        quiet = ReactorModel(system, model, start(Dict("Ca+2" => 0.018, "Na+" => 0.02, "SO4-2" => 0.028), T);
            solids, reactions = [precipitation(system, solids, "Gypsum", law)])
        @test 0 < saturation_index(start(Dict("Ca+2" => 0.018, "Na+" => 0.02, "SO4-2" => 0.028), T), "Gypsum") < log10(1.5)
        idle = simulate(quiet, (0.0, 3000.0))
        @test isempty(idle.events)
        @test solid_amount(idle, "Gypsum", 3000.0) == 0.0
    end

    @testset "delay that depends on the supersaturation and on temperature" begin
        T = 298.15
        nu, ln_k = mineral_constants(system, "Gypsum", T)
        R = MultiphaseReactors.GAS_CONSTANT
        delayed(; options...) = PrecipitationRate(1e-2, nu, ln_k; ions = 2, induction_time = 50.0,
            induction_width = 5.0, options...)
        law = delayed(induction_barrier = 4.0, induction_energy = 3.0e4)
        stretch, factor = MultiphaseReactors.induction_stretch, MultiphaseReactors.induction_factor
        # Delay and width multiplied by exp(B / ln(Ω)²) exp(E / R (1 / T - 1 / T_ref)).
        expected = exp(4.0 / 1.2^2) * exp(3.0e4 / R * (1 / 310.0 - 1 / T))
        @test stretch(law, 1.2, 310.0) ≈ expected
        @test factor(law, 50.0 * expected, 1.2, 310.0) ≈ 0.5
        @test factor(law, 55.0 * expected, 1.2, 310.0) ≈ (1 + tanh(1.0)) / 2
        @test stretch(law, 2.4, T) < stretch(law, 1.2, T) && stretch(law, 1.2, 310.0) < stretch(law, 1.2, T)
        # At saturation the delay is infinite: nothing forms.
        @test stretch(law, 0.0, T) == Inf && factor(law, 1e9, 0.0, T) == 0
        # Without barrier nor energy: the constant delay, as before.
        @test stretch(delayed(), 1.2, 310.0) == 1 && factor(delayed(), 50.0, 1.2, 310.0) == 0.5
        @test factor(delayed(), 37.0) == (1 + tanh((37.0 - 50.0) / 5.0)) / 2
        @test_throws ArgumentError delayed(induction_barrier = -1.0)
        @test_throws ArgumentError PrecipitationRate(1e-2, nu, ln_k; ions = 2, induction_barrier = 4.0)
        @test_throws ArgumentError PrecipitationRate(1e-2, nu, ln_k; ions = 2, induction_energy = 3.0e4)

        # Solutions supersaturated at once: the gypsum forms after the delay of its
        # supersaturation at the start, read where half of it has formed (the rate
        # constant is large: the solid forms within the switch).
        function half_time(calcium; temperature = T, options...)
            initial = start(Dict("Ca+2" => calcium, "Na+" => 0.02, "SO4-2" => calcium + 0.01), temperature)
            constants = mineral_constants(system, "Gypsum", temperature)
            rule = PrecipitationRate(1e-1, constants...; ions = 2, induction_time = 50.0, induction_width = 2.0, options...)
            solids = [mineral_solid(system, "Gypsum")]
            simulation = simulate(ReactorModel(system, model, initial; solids,
                    reactions = [precipitation(system, solids, "Gypsum", rule)]), (0.0, 2e4))
            final = solid_amount(simulation, "Gypsum", 2e4)
            low, high = 0.0, 2e4
            for _ in 1:60
                middle = (low + high) / 2
                solid_amount(simulation, "Gypsum", middle) < final / 2 ? (low = middle) : (high = middle)
            end
            return high, log(10) * saturation_index(initial, "Gypsum")
        end
        constant, _ = half_time(0.05)
        @test constant ≈ 50.0 rtol = 0.1
        slow, weak = half_time(0.05; induction_barrier = 3.0)
        fast, strong = half_time(0.1; induction_barrier = 3.0)
        @test strong > weak > 0
        @test slow ≈ 50.0 * exp(3.0 / weak^2) rtol = 0.1
        @test fast ≈ 50.0 * exp(3.0 / strong^2) rtol = 0.1
        @test slow > 2 * fast
        warm, _ = half_time(0.05; temperature = 313.15, induction_energy = 4.0e4, reference_temperature = T)
        @test warm ≈ 50.0 * exp(4.0e4 / R * (1 / 313.15 - 1 / T)) rtol = 0.1
    end

    @testset "solid in a solution without its component" begin
        # Calcium is absent from the solution: the component starts frozen, and the
        # dissolution of the solid releases it at once.
        T = 298.15
        initial = start(Dict("Na+" => 0.02, "SO4-2" => 0.01), T)
        solids = [mineral_solid(system, "Gypsum"; amount = 1.0)]
        nu, ln_k = mineral_constants(system, "Gypsum", T)
        reactor = ReactorModel(system, model, initial; solids,
            reactions = [precipitation(system, solids, "Gypsum", fast_equilibrium(nu, ln_k; ions = 2, k = 1e-2))])
        @test any(reactor.initially_frozen)
        simulation = simulate(reactor, (0.0, 5e4))
        @test [(e.kind, e.name, e.time) for e in simulation.events] == [(:release, "Ca+2", 0.0)]
        @test abs(saturation_index(aqueous_state(simulation, 5e4), "Gypsum")) < 1e-3
        @test 0.9 < solid_amount(simulation, "Gypsum", 5e4) < 1.0
        @test simulation.element_error < 1e-8
    end

    @testset "distinct dissolution law" begin
        # Gypsum present in an undersaturated solution: it redissolves with its own law.
        T = 298.15
        nu, ln_k = mineral_constants(system, "Gypsum", T)
        initial = start(Dict("Ca+2" => 0.002, "Na+" => 0.02, "SO4-2" => 0.012), T)
        solids = [mineral_solid(system, "Gypsum"; amount = 0.05)]
        same = ReactorModel(system, model, initial; solids,
            reactions = [precipitation(system, solids, "Gypsum", PrecipitationRate(1e-4, nu, ln_k; ions = 2))])
        slow = ReactorModel(system, model, initial; solids,
            reactions = [precipitation(system, solids, "Gypsum", PrecipitationRate(1e-4, nu, ln_k; ions = 2);
                dissolution = ConstantRate(1e-6))])
        a = simulate(same, (0.0, 500.0))
        b = simulate(slow, (0.0, 500.0))
        @test 0.05 - solid_amount(b, "Gypsum", 500.0) ≈ 1e-6 * 500 rtol = 1e-6
        @test solid_amount(a, "Gypsum", 500.0) < solid_amount(b, "Gypsum", 500.0) < 0.05
        @test b.element_error < 1e-8
    end

    @testset "threshold passed by an addition" begin
        # A reagent added at once takes the solution beyond the threshold without any
        # crossing in time: the solid appears at the date of the addition.
        T = 298.15
        nu, ln_k = mineral_constants(system, "Gypsum", T)
        initial = start(Dict("Ca+2" => 0.005, "Na+" => 0.02, "SO4-2" => 0.015), T)
        @test saturation_index(initial, "Gypsum") < 0
        solids = [mineral_solid(system, "Gypsum")]
        reactor = ReactorModel(system, model, initial; solids,
            reactions = [precipitation(system, solids, "Gypsum", PrecipitationRate(5e-4, nu, ln_k; ions = 2, omega_critical = 1.5))],
            events = [Addition(1000.0, formula_components(system, "CaSO4"), 0.05; name = "salt")])
        simulation = simulate(reactor, (0.0, 20000.0))
        @test [(e.kind, e.name, e.time) for e in simulation.events] == [(:addition, "salt", 1000.0), (:appearance, "Gypsum", 1000.0)]
        @test saturation_index(aqueous_state(simulation, 1000.0 + 1e-6), "Gypsum") > log10(1.5)
        @test solid_amount(simulation, "Gypsum", 999.0) == 0
        @test solid_amount(simulation, "Gypsum", 20000.0) > 0.01
        @test simulation.element_error < 1e-8
        # An addition that stays below the threshold switches nothing on.
        low = ReactorModel(system, model, initial; solids,
            reactions = [precipitation(system, solids, "Gypsum", PrecipitationRate(5e-4, nu, ln_k; ions = 2, omega_critical = 1.5))],
            events = [Addition(1000.0, formula_components(system, "CaSO4"), 0.002; name = "salt")])
        @test [e.kind for e in simulate(low, (0.0, 5000.0)).events] == [:addition]
    end
end
