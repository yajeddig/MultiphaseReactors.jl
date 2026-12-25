# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Pulps and doses of solid of a configuration file. Times are in minutes. Needs the helper
# `load_text` of io/test_config.jl.

@testset verbose = true "Solid feeds from a configuration file" begin
    # Two litres at 50 g/L: 60 g of pyrite (0.5 mol) and 40 g of an inert solid.
    head = """
        temperature: 315.15
        components: [H2O, H+, SO4-2, Fe+2, Fe+3, K+]
        redox_couple: [Fe+3, Fe+2]
        solution:
          water_mass: 2.0
          recipe: {FeSO4: 0.01, Fe2(SO4)3: 0.02, K2SO4: 0.02}
          pH: {target: 1.8, adjust_with: H2SO4}
        solver: {rtol: 1.0e-9}
        solids:
          - name: Pyrite_ore
            formula: {Fe: 1, S: 2}
            molar_volume: 23.94e-6
            initial: {mass_fraction: 0.6}
            surface: {model: monosize, d0: 10.0e-6}
            dissolution: {law: constant, rate: 2.0e-7}
          - name: Gangue
            formula: {Fe: 1, S: 2}
            molar_volume: 23.94e-6
            initial: {mass_fraction: 0.4}
        reactor:
          volume: 2.0
          solid_load: 50
        """
    # A third solid, absent at the start.
    third_solid = """
          - name: Concentrate
            formula: {Fe: 1, S: 2}
            molar_volume: 23.94e-6
            surface: {model: monosize, d0: 20.0e-6}
            dissolution: {law: constant, rate: 2.0e-7}
        reactor:
        """
    with_concentrate(text) = replace(text, "reactor:\n" => third_solid)
    liquor = """
                solution:
                  recipe: {FeSO4: 0.01, Fe2(SO4)3: 0.02, K2SO4: 0.02}
                  pH: {target: 1.8, adjust_with: H2SO4}
        """
    pulp(solids, trigger; rest = "") = head * """
          feeds:
            - name: pulp
              stream:
        $liquor        solids: $solids
              trigger: $trigger
        $rest"""
    model(text) = ReactorModel(load_text(text))

    @testset "pulp at a residence time, outflow that follows it" begin
        text = pulp("{load: 100}", "{type: continuous, residence_time: 500.0, until: 1500.0}";
            rest = "      cohorts: {count: 1}\n  outflow: {follows: pulp}\n")
        reactor = model(text)
        charge = [solid.initial for solid in reactor.solids]
        @test charge[1] ≈ 60 / 119.98 rtol = 1e-3
        feed = only(reactor.feeds)
        # Two kg of water per residence time; 100 g/L of the solids of the charge, which
        # holds 100 g: per kg of water, the amounts of the charge.
        @test (feed.times, feed.rates) == ([-Inf, 1500.0], [2.0 / 500.0, 0.0])
        @test first.(feed.solids) == [1, 2]
        @test last.(feed.solids) ≈ charge[1:2] rtol = 1e-12
        @test (reactor.outflow.times, reactor.outflow.rates) == ([-Inf, 1500.0], [1 / 500.0, 0.0])
        # The solution of the pulp is that of the reactor, per kg of water.
        initial = initial_state(load_text(text))
        @test feed.composition ≈ initial.totals ./ 2.0 rtol = 1e-10

        simulation = simulate(load_text(text), (0.0, 3000.0))
        @test simulation.element_error < 1e-8 && simulation.charge_error < 1e-8
        # The reactor goes from 50 to 100 g/L, then is closed.
        for t in (500.0, 1500.0)
            expected = charge[2] * (2 - exp(-t / 500.0))
            @test solid_amount(simulation, "Gangue", t) ≈ expected rtol = 1e-6
            @test unreacted_amount(simulation, "Pyrite_ore", t) ≈ charge[1] * (2 - exp(-t / 500.0)) rtol = 1e-6
        end
        @test solid_amount(simulation, "Gangue", 3000.0) ≈ solid_amount(simulation, "Gangue", 1500.0) rtol = 1e-9
        @test solid_amount(simulation, "Pyrite_ore", 3000.0) < solid_amount(simulation, "Pyrite_ore", 1500.0)
        @test aqueous_state(simulation, 1500.0).water_mass ≈ 2.0 rtol = 1e-3
    end

    @testset "solids named with their amounts" begin
        # A solid absent at the start: its reference amount is what the reactor would hold
        # once filled with the pulp, 0.3 mol per kg of water in 2 kg.
        text = with_concentrate(pulp("{amounts: {Concentrate: 0.3}}", "{type: continuous, rate: 0.004, from: 100.0}";
            rest = "  outflow: {times: [0.0, 100.0], rates: [0.0, 0.002]}\n"))
        reactor = model(text)
        fed = reactor.solids[3]
        @test (fed.initial, fed.reference) == (0.0, 0.6)
        @test reactor.initial[reactor.layout.solid_count[3]] == 0.0
        feed = only(reactor.feeds)
        @test (feed.times, feed.rates, feed.solids) == ([100.0], [0.004], [3 => 0.3])
        @test (reactor.outflow.times, reactor.outflow.rates) == ([0.0, 100.0], [0.0, 0.002])
        simulation = simulate(load_text(text), (0.0, 1100.0))
        @test solid_amount(simulation, "Concentrate", 99.0) == 0.0
        @test solid_amount(simulation, "Concentrate", 100.0) ≈ 0.0 atol = 1e-9
        @test unreacted_amount(simulation, "Concentrate", 1100.0) ≈ 0.6 * (1 - exp(-2)) rtol = 1e-6
        @test 0 < solid_amount(simulation, "Concentrate", 1100.0) < unreacted_amount(simulation, "Concentrate", 1100.0)
        @test simulation.element_error < 1e-8
    end

    @testset "doses of solid" begin
        dose(solids, trigger) = head * """
              feeds:
                - name: dose
                  solids: $solids
                  trigger: $trigger
            """
        # 50 g of the solids of the charge, which holds 100 g, twice.
        reactor = model(dose("{mass: 50}", "{type: dated, times: [100.0, 200.0]}"))
        charge = [solid.initial for solid in reactor.solids]
        @test [typeof(e) for e in reactor.events] == [Addition, Addition]
        first_dose = reactor.events[1]
        @test (first_dose.time, first_dose.name) == (100.0, "dose")
        @test all(iszero, first_dose.components)
        @test first.(first_dose.solids) == [1, 2] && last.(first_dose.solids) ≈ charge[1:2] ./ 2
        # A named solid absent at the start: the reference amount is the dose.
        reactor = model(with_concentrate(dose("{amounts: {Concentrate: 0.05}}", "{type: dated, times: [100.0], amount: 2}")))
        @test only(reactor.events).solids == [3 => 0.1]
        @test reactor.solids[3].reference == 0.1
        simulation = simulate(reactor, (0.0, 300.0))
        @test solid_amount(simulation, "Concentrate", 99.0) == 0.0
        @test 0.09 < solid_amount(simulation, "Concentrate", 300.0) < 0.1
        @test unreacted_amount(simulation, "Concentrate", 300.0) ≈ 0.1
        @test simulation.element_error < 1e-8
    end

    @testset "pulp added at once" begin
        # Half a kg of water with its solids, at a date.
        reactor = model(pulp("{load: 100}", "{type: dated, times: [100.0], amount: 0.5}"))
        addition = only(reactor.events)
        water = findfirst(==("H2O"), species_names(reactor.system.components))
        @test addition.components[water] ≈ 0.5 / 0.0180153 rtol = 1e-3
        @test last.(addition.solids) ≈ [reactor.solids[1].initial, reactor.solids[2].initial] ./ 2
    end

    @testset "what the file refuses" begin
        continuous = "{type: continuous, residence_time: 500.0}"
        # Age classes are not available yet.
        for cohorts in ("{count: 2}", "{window: 100.0}", "{count: 1, window: 100.0}")
            @test_throws "age classes are not available yet" model(pulp("{load: 100}", continuous;
                rest = "      cohorts: $cohorts\n"))
        end
        @test_throws ArgumentError model(pulp("{load: 100}", continuous; rest = "      cohorts: {size: 3}\n"))
        @test model(pulp("{load: 100}", continuous; rest = "      cohorts: {count: 1}\n")) isa ReactorModel
        # One content per feed, with the trigger that suits it.
        @test_throws ArgumentError model(pulp("{load: 100}", continuous; rest = "      reagent: H2SO4\n"))
        @test_throws ArgumentError model(pulp("{load: 100}", continuous; rest = "      flow: 1.0\n"))
        @test_throws ArgumentError model(pulp("{load: 100}", "{type: controller, variable: pH, range: [1.2, 2.2]}"))
        @test_throws ArgumentError model(pulp("{load: 100}", "{type: continuous, residence_time: 500.0, rate: 0.004}"))
        @test_throws ArgumentError model(pulp("{load: 100}", "{type: continuous}"))
        @test_throws ArgumentError model(pulp("{load: 100}", "{type: continuous, residence_time: 0.0}"))
        @test_throws ArgumentError model(pulp("{load: 100}", "{type: continuous, rate: 0.004, from: 10.0, until: 5.0}"))
        @test_throws ArgumentError model(pulp("{load: 100}", "{type: continuous, rate: 0.004, start: 10.0}"))
        @test_throws ArgumentError model(pulp("{load: 100, amounts: {Gangue: 0.1}}", continuous))
        @test_throws ArgumentError model(pulp("{mass: 100}", continuous))
        @test_throws ArgumentError model(pulp("{amounts: {Galena: 0.1}}", continuous))
        reagent(trigger; rest = "") = head * "  feeds:\n    - name: acid\n      reagent: H2SO4\n      trigger: $trigger\n$rest"
        @test model(reagent("{type: continuous, rate: 1.0e-6, until: 100.0}")) isa ReactorModel
        @test_throws ArgumentError model(reagent(continuous))
        @test_throws ArgumentError model(reagent("{type: continuous, rate: 1.0e-6}"; rest = "      cohorts: {count: 1}\n"))
        @test_throws ArgumentError model(head * "  feeds:\n    - name: dose\n      solids: {mass: 50}\n      trigger: {type: continuous, rate: 1.0}\n")
        # The charge is not known in grams without the pulp density and the volume.
        @test_throws ArgumentError model(replace(pulp("{load: 100}", continuous), "  solid_load: 50\n" => "",
            "initial: {mass_fraction: 0.6}" => "initial: {amount: 0.5}", "initial: {mass_fraction: 0.4}" => "initial: {amount: 0.3}"))
        # The outflow.
        @test_throws ArgumentError model(pulp("{load: 100}", continuous; rest = "  outflow: {follows: acid}\n"))
        @test_throws ArgumentError model(pulp("{load: 100}", continuous; rest = "  outflow: {follows: pulp, rate: 0.002}\n"))
        @test_throws ArgumentError model(pulp("{load: 100}", continuous; rest = "  outflow: {times: [0.0, 100.0], rates: [0.002]}\n"))
        @test_throws ArgumentError model(pulp("{load: 100}", continuous; rest = "  outflow: {flow: 0.002}\n"))
        @test model(pulp("{load: 100}", continuous; rest = "  outflow: {rate: 0.002}\n")).outflow.rates == [0.002]
        # What the model refuses: a solid that precipitates.
        precipitate = replace(pulp("{amounts: {Jarosite(K): 0.01}}", continuous),
            "reactor:\n" => "  - name: Jarosite(K)\n    initial: {amount: 0.01}\n    precipitation: {law: nucleation, k: 2.0e-5, omega_crit: 1.0}\nreactor:\n")
        @test occursin("- name: Jarosite(K)\n", precipitate)
        @test_throws "precipitates" model(precipitate)
        # A solid with a geometric surface, absent at the start and that no feed brings.
        @test_throws ArgumentError model(with_concentrate(pulp("{load: 100}", continuous)))
    end

    @testset "observations of the solids" begin
        observed = pulp("{load: 100}", "{type: continuous, residence_time: 500.0}"; rest = "  outflow: {follows: pulp}\n")
        config = load_text(observed)
        simulation = simulate(config, (0.0, 2000.0))
        entry(text) = MultiphaseReactors.parse_operator(config, MultiphaseReactors.YAML.load(text), "test")
        amount = entry("{type: mineral_amount, mineral: Pyrite_ore, scale: 1000, offset: 1}")
        @test amount == MineralAmount("Pyrite_ore"; scale = 1000, offset = 1)
        @test observe(amount, simulation, 2000.0) ≈ 1 + 1000 * solid_amount(simulation, "Pyrite_ore", 2000.0)
        # Sulfur is held by the pyrite and by the inert solid: the yield on all the solids
        # is the share of the pyrite times its own yield.
        whole = entry("{type: residue_yield, element: S, scale: 100}")
        alone = entry("{type: residue_yield, element: S, scale: 100, solids: [Pyrite_ore]}")
        @test alone.solids == ["Pyrite_ore"] && isempty(whole.solids)
        conversion = 1 - solid_amount(simulation, "Pyrite_ore", 2000.0) / unreacted_amount(simulation, "Pyrite_ore", 2000.0)
        @test 1e-3 < conversion < 1e-2
        @test observe(alone, simulation, 2000.0) ≈ 100 * conversion rtol = 1e-12
        @test observe(whole, simulation, 2000.0) ≈ 60 * conversion rtol = 1e-6
        @test_throws ArgumentError entry("{type: residue_yield, element: Cu}")
        @test_throws ArgumentError entry("{type: mineral_amount}")
    end
end
