# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset verbose = true "Observation operators" begin
    T = 315.15
    system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "Na+"];
        minerals = ["Jarosite(K)"], solvent = "H2O")
    model = activity_model(:bdot, DB, system)
    solution(recipe; temperature = T) = speciate(SpeciationProblem(system, model,
        solution_recipe(system; recipe, pH = 1.8, adjust_with = "H2SO4"); temperature))
    base = Dict("FeSO4" => 0.01, "Fe2(SO4)3" => 0.02, "K2SO4" => 0.02, "Na2SO4" => 0.01)
    state = solution(base)
    couple = RedoxCouple(DB, system, "Fe+3", "Fe+2")

    @testset "operators on a solution" begin
        iron = TotalConcentration(system, ["Fe+2", "Fe+3"])
        @test observe(iron, state) ≈ 0.05 / state.water_mass
        @test observe(TotalConcentration(system, ["Fe+2", "Fe+3"]; scale = 55.847e3), state) ≈
              55.847e3 * 0.05 / state.water_mass
        @test observe(TotalConcentration(system, ["K+"]), state) ≈ 0.04 / state.water_mass
        # With an offset: the percentage of an initial concentration that has left the solution.
        @test observe(TotalConcentration(system, ["K+"]; scale = -100 / 0.05, offset = 100.0), state) ≈
              100 * (1 - 0.04 / state.water_mass / 0.05)
        @test_throws ArgumentError TotalConcentration(system, ["Co+2"])
        @test observe(NernstPotential(couple), state) == Eh(state, couple)
        @test observe(NernstPotential(couple; scale = 1000), state) ≈ 1000 * Eh(state, couple)
    end

    @testset "correlation of Yue et al. (2016)" begin
        yue = YuePotential(system, ["Fe+3"], ["Fe+2"])
        # 679.5 mV at 42 degC for equal nominal concentrations.
        equal = solution(Dict("FeSO4" => 0.02, "Fe2(SO4)3" => 0.01))
        @test observe(yue, equal) ≈ 679.5 atol = 0.05
        @test observe(yue, equal) ≈ -1e-3 * T^2 + 0.91 * T + 492
        # Nernst slope on the nominal ratio: Fe(III) / Fe(II) = 4 in the base solution.
        slope = 1000 * 8.31446261815324 * T * log(10) / 96485.33212
        @test observe(yue, state) ≈ observe(yue, equal) + slope * log10(4)
        # Temperature term: 25 degC.
        @test observe(yue, solution(Dict("FeSO4" => 0.02, "Fe2(SO4)3" => 0.01); temperature = 298.15)) ≈
              -1e-3 * 298.15^2 + 0.91 * 298.15 + 492
        # The correlation is on nominal concentrations, the Nernst equation on activities:
        # they are two different observations of the same solution.
        nernst = observe(NernstPotential(couple; scale = 1000), state)
        @test abs(observe(yue, state) - nernst) > 1
        @test abs(observe(yue, state) - nernst) < 150
        general = NominalPotential(system, ["Fe+3"], ["Fe+2"]; quadratic = 0.0, linear = 0.0, constant = 700.0)
        @test observe(general, equal) ≈ 700
    end

    @testset "measured series" begin
        file = joinpath(@__DIR__, "..", "fixtures", "observations", "series.csv")
        series = load_series(file)
        @test sort!(collect(keys(series))) == ["conversion", "other"]
        conversion = series["conversion"]
        @test conversion.times == [0.0, 0.1, 0.2, 5.0]
        @test conversion.values == [0.0, 27.0, 49.0, 99.0]
        @test conversion.unit == "%"
        @test conversion.status[3] == "lecture_visuelle"
        @test_throws ArgumentError load_series(joinpath(@__DIR__, "missing.csv"))
        @test_throws ArgumentError load_series(file; value = "value")
    end

    @testset "directory of the data" begin
        fixtures = abspath(joinpath(@__DIR__, "..", "fixtures", "observations"))
        text(extra) = "components: [H2O, H+, SO4-2, Ca+2]\n" * extra
        load(extra) = mktempdir() do directory
            path = joinpath(directory, "config.yaml")
            write(path, text(extra))
            load_config(path)
        end
        withenv("MULTIPHASEREACTORS_DATA" => nothing) do
            # Relative to the package, or absolute: the data can be outside the repository.
            @test observations_path(load("observations: test/fixtures/observations\n")) == fixtures
            @test observations_path(load("observations: $fixtures\n")) == fixtures
            @test_throws ArgumentError observations_path(load(""))
            @test_throws ArgumentError observations_path(load("observations: no/such/directory\n"))
        end
        # The environment variable takes precedence over the file.
        withenv("MULTIPHASEREACTORS_DATA" => fixtures) do
            @test observations_path(load("observations: no/such/directory\n")) == fixtures
            @test observations_path(load("")) == fixtures
        end
    end

    @testset "operators on a simulation" begin
        # Shrinking spheres at constant rate: conversion 1 - (1 - t / t_end)^3.
        rate_value, diameter, molar_volume, amount = 2e-9, 10e-6, 23.94e-6, 0.001
        solids = [formula_solid(system, "Pyrite", "FeS2"; amount, molar_volume, surface = MonoSize(diameter))]
        reactor = ReactorModel(system, model, state; solids,
            reactions = [dissolution(system, solids, "Pyrite", ConstantRate(rate_value))])
        exhaustion = diameter / 2 / (molar_volume * rate_value)
        simulation = simulate(reactor, (0.0, 0.6 * exhaustion))
        conversion = SolidConversion("Pyrite"; scale = 100)
        @test observe(conversion, simulation, 0.3 * exhaustion) ≈ 100 * (1 - 0.7^3) rtol = 1e-5
        @test observe(conversion, simulation, [0.0, 0.3 * exhaustion]) ≈ [0.0, 100 * (1 - 0.7^3)] atol = 1e-3
        @test_throws ArgumentError observe(SolidConversion("Gypsum"), simulation, 0.0)
        # Amount of a solid, as a final analysis of the residue gives it.
        @test observe(SolidAmount("Pyrite"; scale = 1000, offset = 2.0), simulation, 0.3 * exhaustion) ≈
              2.0 + 1000 * solid_amount(simulation, "Pyrite", 0.3 * exhaustion)
        # Iron released by the pyrite adds to the iron of the solution.
        iron = TotalConcentration(system, ["Fe+2", "Fe+3"])
        final = aqueous_state(simulation, 0.6 * exhaustion)
        @test observe(iron, simulation, 0.6 * exhaustion) ≈
              (0.05 + amount * (1 - 0.4^3)) / final.water_mass rtol = 1e-5

        # Deviation from a series whose times are in other units; the point after the end
        # of the simulation is ignored.
        series = load_series(joinpath(@__DIR__, "..", "fixtures", "observations", "series.csv"))["conversion"]
        factor = exhaustion                          # series time 0.1 is 10 % of the exhaustion time
        result = deviation(conversion, simulation, series; time_factor = factor)
        expected = [0.0, 100 * (1 - 0.9^3) - 27.0, 100 * (1 - 0.8^3) - 49.0]
        @test result.count == 3
        @test result.bias ≈ sum(expected) / 3 atol = 1e-3
        @test result.rms ≈ sqrt(sum(abs2, expected) / 3) atol = 1e-3
        @test result.largest ≈ maximum(abs, expected) atol = 1e-3
        # No point of the series in the simulated interval.
        late = load_series(joinpath(@__DIR__, "..", "fixtures", "observations", "series.csv"))["other"]
        @test_throws ArgumentError deviation(conversion, simulation, late; time_factor = 1e9)

        # Reagent added by a controller: sum of the amounts of its events up to the time.
        events = [EventRecord(10.0, :control, "pH_control", 0.002), EventRecord(20.0, :control, "pH_control", 0.003),
            EventRecord(30.0, :control, "other", 0.5), EventRecord(40.0, :addition, "pH_control", NaN)]
        controlled = Simulation(simulation.model, simulation.solution, events, 0.0, 0.0, 0.0, 0.0)
        acid = ReagentAdded("pH_control"; scale = 2000)        # mmol of H+ for sulfuric acid
        @test observe(acid, controlled, 5.0) == 0
        @test observe(acid, controlled, 15.0) ≈ 4.0
        @test observe(acid, controlled, 100.0) ≈ 10.0
        @test observe(ReagentAdded("pH_control"; scale = 2000, offset = 94.5), controlled, 15.0) ≈ 98.5
    end

    @testset "observations of a configuration file" begin
        directory = mktempdir()
        mkdir(joinpath(directory, "data"))
        write(joinpath(directory, "data", "points.csv"), """
            serie,t_jour,valeur,unite,statut
            Eh_test_a,0.0,600.0,mV,ok
            Eh_test_a,1.0,650.0,mV,marqueur_pale
            Fe_test_a,0.0,1300.0,mg/L,ok
            Fe_test_a,1.0,1500.0,mg/L,marqueur_pale
            Fe_test_a,2.0,1600.0,mg/L,inconnu
            Co_test_a,1.0,40.0,%,ok
            H_test_a,1.0,120.0,mmol,ok
            """)
        write(joinpath(directory, "metadata.yaml"), """
            observation_uncertainty:
              pixels: {default: 2, ok: 2, marqueur_pale: 4}
              series:
                Eh_test: {resolution: 1.3, minimum: 10.0}
                Fe: {resolution: 10.0}
                Fe_test: {resolution: 11.6}
            """)
        yaml(series) = """
            temperature: 328.15
            components: [H2O, H+, SO4-2, Fe+2, Fe+3, Co+2]
            redox_couple: [Fe+3, Fe+2]
            observations:
              directory: data
              metadata: ../metadata.yaml
              time_factor: 24.0
              series:
            $series
            """
        entries = """
                - {name: Eh, file: points.csv, series: Eh_test_a, operator: {type: nernst, scale: 1000}}
                - {name: Fe, file: points.csv, series: Fe_test_a, operator: {type: total_concentration, components: [Fe+2, Fe+3], scale: 55847.0}}
                - {name: Co, file: points.csv, series: Co_test_a, uncertainty: 1.5, operator: {type: total_concentration, components: [Co+2], per: reactor, scale: 100, offset: 3.0}}
                - {name: H, file: points.csv, series: H_test_a, uncertainty: {resolution: 2.2}, operator: {type: reagent_added, controller: pH_control, scale: 2000, offset: 94.5}}
                - {name: Yue, file: points.csv, series: Eh_test_a, operator: {type: yue}}
            """
        load(text) = (write(joinpath(directory, "config.yaml"), text); load_observations(load_config(joinpath(directory, "config.yaml"))))
        observations = load(yaml(entries))
        @test [o.name for o in observations] == ["Eh", "Fe", "Co", "H", "Yue"]
        @test all(o -> o.time_factor == 24.0, observations)
        # Uncertainty: pixels of the status times the resolution of the axis, with a floor;
        # the rule is the one of the longest prefix of the name of the series.
        @test observations[1].sigma == [10.0, 10.0]                # 2.6 and 5.2 mV, floor of 10 mV
        @test observations[2].sigma ≈ [23.2, 46.4, 23.2]           # unknown status: default pixels
        @test observations[3].sigma == [1.5]
        @test observations[4].sigma ≈ [4.4]
        eh, fe, co, h, yue = [o.operator for o in observations]
        @test eh isa NernstPotential && eh.scale == 1000
        @test fe isa TotalConcentration && !fe.extensive && fe.scale == 55847.0 && fe.offset == 0
        @test co isa TotalConcentration && co.extensive && co.offset == 3.0
        @test h isa ReagentAdded && h.offset == 94.5 && h.scale == 2000
        @test yue isa NominalPotential
        @test observations[2].series.values == [1300.0, 1500.0, 1600.0]
        # Extensive total: amount in the reactor, not per kg of water.
        @test observe(TotalConcentration(system, ["K+"]; extensive = true), state) ≈ 0.04

        line(operator; extra = "") = "    - {name: X, file: points.csv, series: Co_test_a, operator: $operator$extra}\n"
        @test_throws ArgumentError load(yaml(line("{type: nernst}")))                    # no uncertainty
        @test_throws ArgumentError load(yaml(line("{type: magic}"; extra = ", uncertainty: 1.0")))
        @test_throws ArgumentError load(yaml(line("{type: nernst}"; extra = ", uncertainty: 1.0, unit: mV")))
        @test_throws ArgumentError load(yaml(replace(line("{type: nernst}"; extra = ", uncertainty: 1.0"), "Co_test_a" => "absent")))
        @test_throws ArgumentError load(replace(yaml(entries), "metadata: ../metadata.yaml" => "metadata: nothing.yaml"))
        @test_throws ArgumentError load(replace(yaml(entries), "redox_couple: [Fe+3, Fe+2]\n" => ""))
    end

    @testset "crystallised fraction and induction time" begin
        # Gypsum that nucleates and grows in an equimolar mixture of calcium chloride and
        # sodium sulfate, one kilogram of water, times in seconds.
        gypsum_system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Ca+2", "Na+", "Cl-"];
            minerals = ["Gypsum"], solvent = "H2O")
        bdot = activity_model(:bdot, DB, gypsum_system)
        mixture(concentration) = speciate(SpeciationProblem(gypsum_system, bdot,
            solution_recipe(gypsum_system; totals = Dict("Ca+2" => concentration, "SO4-2" => concentration,
                "Na+" => 2 * concentration, "Cl-" => 2 * concentration)); temperature = 298.15))
        nu, ln_k = mineral_constants(gypsum_system, "Gypsum", 298.15)
        volume = mineral_solid(gypsum_system, "Gypsum").molar_volume
        function run(concentration, duration; amount = 0.0, crystals = 0.0)
            solids = [mineral_solid(gypsum_system, "Gypsum"; amount)]
            law = NucleationGrowthRate(nu, ln_k; ions = 2, molar_volume = volume, nucleation = 1e12,
                barrier = 27.0, growth = 1e-4, crystals)
            return simulate(ReactorModel(gypsum_system, bdot, mixture(concentration); solids,
                reactions = [precipitation(gypsum_system, solids, "Gypsum", law)]), (0.0, duration))
        end
        amount(simulation, t) = solid_amount(simulation, "Gypsum", t)
        function crossing(f, level, low, high)
            for _ in 1:200
                middle = (low + high) / 2
                f(middle) < level ? (low = middle) : (high = middle)
            end
            return (low + high) / 2
        end
        duration = 2e5
        complete = run(0.05, duration)
        formed = amount(complete, duration)

        @testset "amount at equilibrium" begin
            # At the end of a long simulation the solid holds it; a simulation stopped
            # early, or before anything has formed, gives the same amount.
            at_equilibrium = equilibrium_amount(complete, "Gypsum")
            @test at_equilibrium ≈ formed rtol = 1e-3
            early = run(0.05, 4000.0)
            @test 0.01 < amount(early, 4000.0) / at_equilibrium < 0.9
            @test equilibrium_amount(early, "Gypsum") ≈ at_equilibrium rtol = 1e-6
            @test equilibrium_amount(run(0.05, 1.0), "Gypsum") ≈ at_equilibrium rtol = 1e-6
            # The solution that has deposited this amount is saturated.
            calcium, sulfate, water = (findfirst(==(name), species_names(gypsum_system.components))
                                       for name in ("Ca+2", "SO4-2", "H2O"))
            function index_after(concentration, deposited)
                totals = copy(mixture(concentration).totals)
                totals[[calcium, sulfate]] .-= deposited
                totals[water] -= 2 * deposited
                return saturation_index(speciate(SpeciationProblem(gypsum_system, bdot, totals; temperature = 298.15)), "Gypsum")
            end
            @test abs(index_after(0.05, at_equilibrium)) < 1e-9
            # Seeds in a solution that is not saturated: they dissolve down to the
            # equilibrium, or entirely.
            seeded = run(0.005, 1.0; amount = 0.02, crystals = 1e9)
            @test 0 < equilibrium_amount(seeded, "Gypsum") < 0.02
            @test abs(index_after(0.005, equilibrium_amount(seeded, "Gypsum") - 0.02)) < 1e-9
            @test equilibrium_amount(run(0.005, 1.0; amount = 0.002, crystals = 1e9), "Gypsum") == 0
            # Neither saturated nor present: nothing.
            @test equilibrium_amount(run(0.005, 1.0), "Gypsum") == 0
            @test_throws ArgumentError equilibrium_amount(complete, "Anhydrite")
            # A solid without a precipitation law has no solubility in the model.
            inert = [mineral_solid(gypsum_system, "Gypsum"; amount = 0.01)]
            still = simulate(ReactorModel(gypsum_system, bdot, mixture(0.05); solids = inert), (0.0, 1.0))
            @test_throws ArgumentError equilibrium_amount(still, "Gypsum")
        end

        @testset "crystallised fraction" begin
            at_equilibrium = equilibrium_amount(complete, "Gypsum")
            fraction = CrystallisedFraction("Gypsum")
            @test fraction.normalisation === :equilibrium
            times = [0.0, 3000.0, 5000.0, 2e4, duration]
            @test observe(fraction, complete, times) ≈ [amount(complete, t) for t in times] ./ at_equilibrium
            @test observe(fraction, complete, 5000.0) == observe(fraction, complete, times)[3]
            @test observe(fraction, complete, 0.0) == 0
            @test observe(fraction, complete, duration) ≈ 1 atol = 1e-3
            @test observe(CrystallisedFraction("Gypsum"; scale = 100), complete, 5000.0) ≈
                  100 * observe(fraction, complete, 5000.0)
            # By the equilibrium, the fraction does not depend on the simulated duration.
            early = run(0.05, 4000.0)
            @test observe(fraction, early, 3000.0) ≈ observe(fraction, complete, 3000.0) rtol = 1e-4
            # By the end of the simulation it does: one at the end, whatever has formed.
            final = CrystallisedFraction("Gypsum"; normalisation = :final)
            @test observe(final, early, 4000.0) == 1
            @test observe(final, early, 3000.0) ≈ amount(early, 3000.0) / amount(early, 4000.0)
            @test observe(final, early, 3000.0) > 1.1 * observe(fraction, early, 3000.0)
            @test observe(final, complete, 5000.0) ≈ observe(fraction, complete, 5000.0) rtol = 2e-3
            # By the amount at a given time.
            dated = CrystallisedFraction("Gypsum"; normalisation = 4000)
            @test dated.normalisation === 4000.0
            @test observe(dated, complete, [3000.0, 4000.0]) ≈ [observe(final, early, 3000.0), 1.0] rtol = 1e-4
            @test_throws ArgumentError observe(dated, run(0.05, 1000.0), 500.0)
            @test_throws ArgumentError CrystallisedFraction("Gypsum"; normalisation = :start)
            # Seeds are not counted: the fraction is that of what forms on them.
            seeded = run(0.05, duration; amount = 0.01, crystals = 1e9)
            @test observe(fraction, seeded, 0.0) == 0
            @test observe(fraction, seeded, duration) ≈ 1 atol = 1e-3
            @test amount(seeded, duration) - 0.01 ≈ formed rtol = 1e-3
            # Nothing forms in a solution that is not saturated.
            @test_throws ArgumentError observe(fraction, run(0.005, 100.0), 50.0)
            @test_throws ArgumentError observe(final, run(0.005, 100.0), 50.0)
        end

        @testset "induction time" begin
            at_equilibrium = equilibrium_amount(complete, "Gypsum")
            induction = InductionTime("Gypsum"; threshold = 0.02)
            reference = crossing(t -> amount(complete, t), 0.02 * at_equilibrium, 0.0, duration)
            @test 100 < reference < 1e4
            @test observe(induction, complete, 0.0) ≈ reference rtol = 1e-6
            # The time of the point is not used; in minutes with a scale.
            @test observe(induction, complete, [0.0, 7.0]) == fill(observe(induction, complete, 0.0), 2)
            @test observe(InductionTime("Gypsum"; threshold = 0.02, scale = 1 / 60), complete, 0.0) ≈ reference / 60 rtol = 1e-6
            @test observe(Log10Of(induction), complete, 0.0) ≈ log10(reference) atol = 1e-6
            @test observe(Log10Of(induction), complete, [0.0]) ≈ [log10(reference)] atol = 1e-6
            # A higher threshold is reached later; by the end of a complete simulation the
            # time is nearly the same as by the equilibrium.
            @test observe(InductionTime("Gypsum"; threshold = 0.1), complete, 0.0) > 1.2 * reference
            @test observe(InductionTime("Gypsum"; threshold = 0.02, normalisation = :final), complete, 0.0) ≈ reference rtol = 1e-3
            # The same time whether the simulation is stopped just after the crossing or far
            # beyond it.
            @test observe(induction, run(0.05, 1.01 * reference), 0.0) ≈ reference rtol = 1e-4
            # Threshold not reached at the end: continuation in t^4. It joins the crossing
            # when the simulation stops at the threshold, and stays close to it when the
            # simulation stops while a quarter of the threshold has formed.
            for (fraction_of_time, tolerance) in ((0.9999, 1e-4), (0.95, 0.01), (0.25^(1 / 4), 0.05))
                short = run(0.05, fraction_of_time * reference)
                reached = amount(short, fraction_of_time * reference) / at_equilibrium
                @test reached < 0.02
                @test observe(induction, short, 0.0) ≈ fraction_of_time * reference * (0.02 / reached)^(1 / 4) rtol = 1e-6
                @test observe(induction, short, 0.0) ≈ reference rtol = tolerance
            end
            # Nothing has formed: no induction time.
            @test_throws ArgumentError observe(induction, run(0.005, 100.0), 0.0)
            @test_throws ArgumentError InductionTime("Gypsum"; threshold = 0.0)
            @test_throws ArgumentError InductionTime("Gypsum"; threshold = 1.0)
            @test_throws ArgumentError InductionTime("Gypsum"; threshold = 0.02, normalisation = :start)
            @test_throws UndefKeywordError InductionTime("Gypsum")
        end

        @testset "in a configuration file" begin
            directory = mktempdir()
            write(joinpath(directory, "points.csv"), """
                serie,t_jour,valeur,unite,statut
                t_ind,0.0,1250.0,s,ok
                alpha,600.0,0.1,-,ok
                alpha,1200.0,0.5,-,ok
                """)
            yaml(series) = """
                temperature: 298.15
                components: [H2O, H+, SO4-2, Ca+2, Na+, Cl-]
                solution:
                  recipe: {CaCl2: 0.05, Na2SO4: 0.05}
                solids:
                  - name: Gypsum
                    precipitation: {law: nucleation_growth, A_n: 1.0e12, B_n: 27.0, k_g: 1.0e-4}
                observations:
                  directory: .
                  series:
                $series
                """
            load(text) = (write(joinpath(directory, "config.yaml"), text); load_config(joinpath(directory, "config.yaml")))
            entries = """
                    - {name: t_ind, file: points.csv, series: t_ind, uncertainty: 0.1, operator: {type: induction_time, solid: Gypsum, threshold: 0.03, log10: true}}
                    - {name: alpha, file: points.csv, series: alpha, uncertainty: 0.05, operator: {type: crystallised_fraction, solid: Gypsum}}
                    - {name: final, file: points.csv, series: alpha, uncertainty: 0.05, operator: {type: crystallised_fraction, solid: Gypsum, normalisation: final, scale: 100}}
                    - {name: dated, file: points.csv, series: alpha, uncertainty: 0.05, operator: {type: induction_time, solid: Gypsum, threshold: 0.5, normalisation: 3600}}
                """
            config = load(yaml(entries))
            observations = load_observations(config)
            time, fraction, final, dated = [o.operator for o in observations]
            @test time isa Log10Of && time.operator == InductionTime("Gypsum"; threshold = 0.03)
            @test observations[1].series.values ≈ [log10(1250.0)] && observations[1].sigma == [0.1]
            @test fraction == CrystallisedFraction("Gypsum")
            @test final == CrystallisedFraction("Gypsum"; normalisation = :final, scale = 100)
            @test dated == InductionTime("Gypsum"; threshold = 0.5, normalisation = 3600.0)
            @test MultiphaseReactors.observation_operators(config) == [time, fraction, final, dated]
            # The configuration gives the same simulation and the same observations.
            simulation = simulate(config, (0.0, 4000.0))
            @test observe(fraction, simulation, [600.0, 1200.0]) ≈ observe(fraction, run(0.05, 4000.0), [600.0, 1200.0]) rtol = 1e-3
            @test observe(time, simulation, 0.0) ≈ log10(observe(InductionTime("Gypsum"; threshold = 0.03), simulation, 0.0))
            line(operator) = "    - {name: X, file: points.csv, series: alpha, uncertainty: 0.05, operator: $operator}\n"
            @test_throws ArgumentError load_observations(load(yaml(line("{type: induction_time, solid: Gypsum}"))))
            @test_throws ArgumentError load_observations(load(yaml(line("{type: induction_time, solid: Gypsum, threshold: 1.5}"))))
            @test_throws ArgumentError load_observations(load(yaml(line("{type: induction_time, threshold: 0.02}"))))
            @test_throws ArgumentError load_observations(load(yaml(line("{type: crystallised_fraction, solid: Gypsum, normalisation: start}"))))
            @test_throws ArgumentError load_observations(load(yaml(line("{type: crystallised_fraction}"))))
        end
    end
end
