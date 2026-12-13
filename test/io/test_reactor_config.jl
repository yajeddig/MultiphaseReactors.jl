# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset verbose = true "Reactor from a configuration file" begin
    text = """
        temperature: 315.15
        components: [H2O, H+, SO4-2, Fe+2, Fe+3, K+, Ca+2]
        redox_couple: [Fe+3, Fe+2]
        solution:
          recipe: {FeSO4: 0.01, Fe2(SO4)3: 0.02, K2SO4: 0.02, CaSO4: 0.005}
          pH: {target: 1.8, adjust_with: H2SO4}
        solids:
          - name: Pyrite_ore
            formula: {Fe: 1, S: 2}
            molar_volume: 23.94e-6
            initial: {mass_fraction: 0.6}
            surface: {model: monosize, d0: 10.0e-6}
            dissolution:
              law: electrochemical
              k_ref: 1.5e-6          # mol/m2/min
              order: 0.57
              coproducts: {S(alpha): 0.72}
          - name: Jarosite(K)
            precipitation:
              law: nucleation
              k: 2.0e-5
              omega_crit: 1.0
              dissolution: {law: constant, rate: 1.0e-7}
          - name: Gypsum
            precipitation: {law: fast_equilibrium, k: 1.0e-3}
        reactor:
          volume: 1.0
          solid_load: 100
          feeds:
            - name: pH_control
              reagent: H2SO4
              trigger: {type: controller, variable: pH, range: [1.2, 2.2]}
            - name: base
              reagent: KOH
              trigger: {type: dated, times: [1440.0], amount: 0.01}
          withdrawals:
            - {time: 2880.0, fraction: 0.05}
        solver: {formulation: mass_matrix, method: Rodas5P, rtol: 1.0e-6}
        """
    config = load_text(text)
    reactor = ReactorModel(config)

    @testset "model built from the file" begin
        # The coefficient of the coproduct of the file is a parameter of the model.
        @test reactor.parameter_names == ["dissolution of Pyrite_ore / S(alpha)"]
        @test reactor.parameters == [0.72]
        @test [s.name for s in reactor.solids] == ["Pyrite_ore", "Jarosite(K)", "Gypsum", "S(alpha)"]
        pyrite = reactor.solids[1]
        @test pyrite.surface == MonoSize(10e-6)
        @test pyrite.initial ≈ 0.6 * 100 / 119.98 rtol = 1e-3          # 60 g of FeS2
        @test [r.name for r in reactor.reactions] == ["dissolution of Pyrite_ore",
            "precipitation of Jarosite(K)", "precipitation of Gypsum"]
        dissolve = reactor.reactions[1]
        @test dissolve.law isa ElectrochemicalRate
        @test dissolve.solids == [1 => -1.0, 4 => 0.72]                  # sulfate yield 0.64
        @test dissolve.components[2] ≈ 16 * 0.64                         # 16 β H+
        jarosite = reactor.reactions[2]
        @test jarosite.reversible && jarosite.reverse_law == ConstantRate(1e-7)
        @test jarosite.law.ions == 12.0                                  # K + 3 Fe + 2 SO4 + 6 OH
        @test reactor.reactions[3].law.ions == 2.0
        kinds = [typeof(e) for e in reactor.events]
        @test kinds == [Controller, Addition, Withdrawal]
        controller = reactor.events[1]
        @test controller.rising && controller.threshold == 2.2 && controller.target == 1.2
    end

    @testset "simulation from the file" begin
        simulation = simulate(config, (0.0, 3 * 1440.0))
        @test simulation.element_error < 1e-8
        @test simulation.charge_error < 1e-8
        kinds = [(e.kind, e.name) for e in simulation.events]
        @test (:addition, "base") in kinds
        @test (:withdrawal, "withdrawal") in kinds
        @test solid_amount(simulation, "Pyrite_ore", 4000.0) < reactor.solids[1].initial
        @test solid_amount(simulation, "S(alpha)", 4000.0) > 0
        @test solid_amount(simulation, "S(alpha)", 1000.0) ≈
              0.72 * extent(simulation, "dissolution of Pyrite_ore", 1000.0) rtol = 1e-8
        @test 1.0 < pH(aqueous_state(simulation, 4000.0)) < 2.3
    end

    @testset "proportional regulation of the pH" begin
        # Continuous regulation instead of the on-off controller: no event, the reagent is
        # an input and the extent of the regulation is the amount added. Times in minutes.
        # This reactor acidifies by itself (from pH 1.8 to 1.4 in three days): a base holds it.
        continuous = replace(text, "trigger: {type: controller, variable: pH, range: [1.2, 2.2]}" =>
            "trigger: {type: proportional, variable: pH, setpoint: 1.8, time_constant: 5.0}",
            "reagent: H2SO4" => "reagent: KOH")
        @test continuous != text
        regulated = ReactorModel(load_text(continuous))
        control = regulated.reactions[end]
        @test control.name == "pH_control" && control.law isa ProportionalControlRate
        @test !control.law.acid && control.law.setpoint ≈ 10^-1.8 && control.law.time_constant == 5.0
        @test !any(e -> e isa Controller, regulated.events)
        potassium = findfirst(==("K"), config.system.elements)
        @test control.open_elements[potassium] ≈ 1              # one KOH from outside
        simulation = simulate(load_text(continuous), (0.0, 3 * 1440.0))
        @test simulation.element_error < 1e-8 && simulation.charge_error < 1e-8
        @test !any(e -> e.kind == :control, simulation.events)
        added = extent(simulation, "pH_control", 3 * 1440.0)
        @test added > 0
        # The pH stays at the setpoint, below it by a small offset.
        for t in (200.0, 600.0, 1000.0, 1400.0)
            @test 1.8 - 0.03 < pH(aqueous_state(simulation, t)) < 1.8 + 1e-3
        end
        # The dated addition of base of the file (at 1440) lifts the pH above the setpoint:
        # the regulation stops.
        @test pH(aqueous_state(simulation, 2000.0)) > 1.8
        @test extent(simulation, "pH_control", 4000.0) ≈ extent(simulation, "pH_control", 2000.0) atol = 1e-9
        @test observe(ReagentAdded("pH_control"; scale = 2000, offset = 5.0), simulation, 3 * 1440.0) ≈
              5.0 + 2000 * added
        # A base acts on the other side; the law is zero when the pH is on the right side.
        state = aqueous_state(simulation, 0.0)
        context(law) = rate(law, RateContext(state.ln_activities, state.molalities, state.water_mass, 315.15, 0.0, 0.0))
        proton = control.law.proton
        @test context(ProportionalControlRate(proton, 1.0, 5.0)) > 0             # pH 1.8 above 1.0: acid
        @test context(ProportionalControlRate(proton, 3.0, 5.0)) == 0
        @test context(ProportionalControlRate(proton, 3.0, 5.0; acid = false)) > 0
        @test context(ProportionalControlRate(proton, 1.0, 10.0)) ≈ context(ProportionalControlRate(proton, 1.0, 5.0)) / 2
        @test_throws ArgumentError ProportionalControlRate(proton, 1.8, 0.0)
        @test_throws ArgumentError ReactorModel(load_text(replace(continuous, "setpoint: 1.8, " => "")))
    end

    @testset "regulation of the pH between two bounds" begin
        # An acid and a base with the same range, each a proportional regulation that acts
        # on one side only: the acid above the upper bound, the base below the lower one.
        # No event, and nothing is added while the pH is between the bounds.
        trigger = "trigger: {type: proportional, variable: pH, range: [1.5, 1.7], time_constant: 5.0}"
        two = replace(text, "trigger: {type: controller, variable: pH, range: [1.2, 2.2]}" => trigger,
            "trigger: {type: dated, times: [1440.0], amount: 0.01}" => trigger)
        @test count("type: proportional", two) == 2
        regulated = ReactorModel(load_text(two))
        control(name) = only(r for r in regulated.reactions if r.name == name)
        @test control("pH_control").law.acid && control("pH_control").law.setpoint ≈ 10^-1.7
        @test !control("base").law.acid && control("base").law.setpoint ≈ 10^-1.5
        @test !any(e -> e isa Controller, regulated.events)
        simulation = simulate(load_text(two), (0.0, 3 * 1440.0))
        @test simulation.element_error < 1e-8 && simulation.charge_error < 1e-8
        @test !any(e -> e.kind == :control, simulation.events)
        acidity(t) = pH(aqueous_state(simulation, t))
        acid(t) = extent(simulation, "pH_control", t)
        base(t) = extent(simulation, "base", t)
        # The solution starts at pH 1.8, above the range: the acid brings it to 1.7 and stops.
        @test acidity(0.0) ≈ 1.8 atol = 1e-6
        @test acidity(10.0) < 1.72 && acid(50.0) > 0
        @test acid(4000.0) ≈ acid(50.0) atol = 1e-9
        # The reactor then acidifies by itself: between the bounds neither reagent is added.
        @test 1.5 < acidity(200.0) < 1.7
        @test base(200.0) ≈ 0 atol = 1e-10
        # At the lower bound the base holds the pH, below it by a small offset.
        for t in (600.0, 1000.0, 1440.0, 2000.0)
            @test 1.5 - 0.01 < acidity(t) < 1.5 + 1e-3
        end
        @test base(2000.0) > base(600.0) > 0
        @test observe(ReagentAdded("base"; scale = 1000), simulation, 2000.0) ≈ 1000 * base(2000.0)
        # A base whose cation is absent from the solution at the start (sodium): the
        # component is released when the regulation starts to add it, and none is lost.
        sodium = replace(two, "reagent: KOH" => "reagent: NaOH",
            "components: [H2O, H+, SO4-2, Fe+2, Fe+3, K+, Ca+2]" => "components: [H2O, H+, SO4-2, Fe+2, Fe+3, K+, Ca+2, Na+]")
        @test occursin("Na+]", sodium) && occursin("reagent: NaOH", sodium)
        with_sodium = simulate(load_text(sodium), (0.0, 2000.0))
        @test with_sodium.element_error < 1e-8 && with_sodium.charge_error < 1e-8
        release = only(e for e in with_sodium.events if e.kind == :release)
        @test release.name == "Na+" && 200.0 < release.time < 260.0
        position = findfirst(==("Na+"), species_names(with_sodium.model.system.components))
        @test aqueous_state(with_sodium, 2000.0).totals[position] ≈ extent(with_sodium, "base", 2000.0) rtol = 1e-8
        @test extent(with_sodium, "base", 2000.0) > 0.02
        # A regulation takes a setpoint or a range, not both, and the range is ordered.
        @test_throws ArgumentError ReactorModel(load_text(replace(two, "range: [1.5, 1.7], time" => "range: [1.5, 1.7], setpoint: 1.6, time"; count = 1)))
        @test_throws ArgumentError ReactorModel(load_text(replace(two, "range: [1.5, 1.7]" => "range: [1.7, 1.5]"; count = 1)))
    end

    @testset "invalid reactor configurations" begin
        broken(old, new) = ReactorModel(load_text(replace(text, old => new)))
        @test_throws ArgumentError broken("model: monosize, d0: 10.0e-6", "model: cubes, d0: 1.0e-5")
        @test_throws ArgumentError broken("law: electrochemical", "law: magic")
        @test_throws ArgumentError broken("coproducts: {S(alpha): 0.72}", "coproducts: {Unobtainium: 0.72}")
        @test_throws ArgumentError broken("solid_load: 100", "solid_loading: 100")
        @test_throws ArgumentError broken("type: controller, variable: pH", "type: controller, variable: Eh")
        @test_throws ArgumentError broken("law: nucleation", "law: slow")
        @test_throws ArgumentError simulate(load_text(replace(text, "method: Rodas5P" => "method: Euler")), (0.0, 1.0))
        @test_throws ArgumentError simulate(load_text(replace(text, "formulation: mass_matrix" => "formulation: ida")), (0.0, 1.0))
    end

    @testset "biology from the file" begin
        section(biomass; extra = "") = text * """
            biology:
              model: monod_pirt
              reaction: {Fe+2: -1, H+: -1, Fe+3: 1, H2O: 0.5}
              mu_max: 1.0e-3
              Ks: 1.0e-3
              Ki: 0.05
              yield: 1.0e12
              maintenance: 1.0e-16
              decay: 1.0e-5
              oxygen: {gas: O2(g), partial_pressure: 0.2123, half_saturation: 1.0e-5}
              biomass: $biomass
            """ * extra
        reactor = ReactorModel(load_text(section("{initial: 1.0e9}")))
        @test reactor.solids[end].name == "Biomass" && reactor.solids[end].initial == 1e9
        @test [r.name for r in reactor.reactions[end-1:end]] ==
              ["biological oxidation", "biological oxidation: growth"]
        law = reactor.reactions[end-1].law
        @test law isa BioOxidationRate
        kinetics = law.kinetics
        names = species_names(config.system.components)
        # Substrate and inhibitor default to the redox couple of the file.
        @test names[kinetics.substrate] == ["Fe+2"] && names[kinetics.inhibitor] == ["Fe+3"]
        @test (kinetics.mu_max, kinetics.half_saturation, kinetics.inhibition, kinetics.yield) ==
              (1e-3, 1e-3, 0.05, 1e12)
        @test (kinetics.maintenance, kinetics.decay, kinetics.oxygen_half_saturation) == (1e-16, 1e-5, 1e-5)
        # Dissolved oxygen: saturation at the temperature of the file, from the database.
        @test kinetics.oxygen ≈ gas_solubility(DB, "O2(g)", 315.15; partial_pressure = 0.2123)
        # The oxygen consumed comes from outside the reactor.
        oxygen = findfirst(==("O"), config.system.elements)
        @test reactor.reactions[end-1].open_elements[oxygen] ≈ 0.5
        imposed = ReactorModel(load_text(section("{profile: {times: [0.0, 1440.0], values: [1.0e9, 5.0e9]}}")))
        @test imposed.reactions[end].law.biomass isa BiomassProfile
        @test !any(s -> s.name == "Biomass", imposed.solids)
        @test_throws ArgumentError ReactorModel(load_text(section("{initial: 1.0, profile: {times: [0.0], values: [1.0]}}")))
        @test_throws ArgumentError ReactorModel(load_text(section("{}")))
        @test_throws ArgumentError ReactorModel(load_text(replace(section("{initial: 1.0}"), "model: monod_pirt" => "model: contois")))
        @test_throws ArgumentError ReactorModel(load_text(replace(section("{initial: 1.0}"), "gas: O2(g)" => "gas: Air(g)")))
        @test_throws ArgumentError ReactorModel(load_text(replace(section("{initial: 1.0}"), "Ks: 1.0e-3" => "Kss: 1.0e-3")))
    end

    @testset "biomass counted in cells: element balances" begin
        # A solid that carries a trace of nickel, dissolved until it is exhausted, next to
        # a pyrite that holds some too and to a biomass counted in cells, saturated in
        # ferrous iron. Without the weights of the two equations written in cells, the
        # balance of the nickel drifts to 5e-10 by rounding in the linear systems of the
        # solver; with them it holds to rounding errors.
        cells = load_text("""
            temperature: 303.15
            components: [H2O, H+, SO4-2, Fe+2, Fe+3, Ni+2]
            redox_couple: [Fe+3, Fe+2]
            solution:
              water_mass: 1.0
              recipe: {Fe2(SO4)3: 0.07, FeSO4: 0.001}
              pH: {target: 1.8, adjust_with: H2SO4}
            solids:
              - name: Carrier
                formula: {Ni: 0.75, Fe: 8.25, S: 8}
                molar_volume: 157.6e-6
                initial: {amount: 0.001}
                surface: {model: monosize, d0: 10.0e-6}
                dissolution:
                  law: generic
                  k_ref: 0.3
                  nominal: [{components: [Fe+3], order: 1}]
                  stoichiometry: {Carrier: -1, Fe+3: -18, Ni+2: 0.75, Fe+2: 26.25, S(alpha): 8}
              - name: Pyrite
                formula: {Fe: 0.993, Ni: 0.007, S: 2}
                molar_volume: 23.94e-6
                initial: {amount: 0.58}
                surface: {model: monosize, d0: 10.0e-6}
                dissolution: {law: nominal_ratio, k_ref: 3.6e-4, order: 0.57}
              - name: S(alpha)
                formula: {S: 1}
                molar_volume: 15.5e-6
                initial: {amount: 0.0}
            biology:
              model: monod_pirt
              reaction: {Fe+2: -1, H+: -1, Fe+3: 1, H2O: 0.5}
              mu_max: 0.1
              activity: 9.0e-13
              Ks: 1.0e-5
              biomass: {initial: 1.0e+11}
            """)
        model = ReactorModel(cells)
        weights = MultiphaseReactors.equation_weights(model)
        growth = findfirst(r -> r.name == "biological oxidation: growth", model.reactions)
        biomass = findfirst(s -> s.name == "Biomass", model.solids)
        weighted = [model.layout.solid_amount[biomass], model.layout.extents[growth]]
        @test weights[weighted] ≈ fill(9.0e-13 / 0.1, 2)
        @test all(==(1.0), weights[setdiff(eachindex(weights), weighted)])
        simulation = simulate(cells, (0.0, 4.0); reltol = 1e-4)
        @test any(e -> e.kind == :exhaustion && e.name == "Carrier", simulation.events)
        @test simulation.element_error < 1e-12
        # The biomass grows at the rate of the file: the weights do not change the solution.
        @test solid_amount(simulation, "Biomass", 4.0) ≈ 1.0e11 * exp(0.1 * 4.0) rtol = 1e-2
    end

    @testset "activity per unit of biomass and oxidation of a solid" begin
        section(rate_keys, extra = "") = text * """
            biology:
              model: monod_pirt
              reaction: {Fe+2: -1, H+: -1, Fe+3: 1, H2O: 0.5}
              $rate_keys
              Ks: 1.0e-3
              yield: 1.0e12
              biomass: {initial: 1.0e9}
            """ * extra
        # The activity is the growth rate over the yield.
        @test ReactorModel(load_text(section("activity: 1.0e-16"))).reactions[end-1].law.kinetics.mu_max ≈ 1.0e-4
        @test_throws ArgumentError ReactorModel(load_text(section("mu_max: 1.0e-4\n  activity: 1.0e-16")))
        # The growth rate and the activity given: the yield is their ratio.
        derived = ReactorModel(load_text(replace(section("mu_max: 1.0e-4\n  activity: 1.0e-16"), "  yield: 1.0e12\n" => "")))
        @test derived.reactions[end-1].law.kinetics.mu_max == 1.0e-4
        @test derived.reactions[end-1].law.kinetics.yield ≈ 1.0e12
        @test_throws r"give two of" ReactorModel(load_text(replace(section("mu_max: 1.0e-4"), "  yield: 1.0e12\n" => "")))
        @test_throws ArgumentError ReactorModel(load_text(section("Ki: 0.05")))
        # Elemental sulfur oxidised by the biomass: rate * X * (n / n0)^(2/3). The sulfur
        # present at the start is declared by its formula (the redox is decoupled: the
        # mineral of the database cannot be written with the components).
        sulfur = """
              solid_oxidation:
                - name: sulfur oxidation
                  solid: S(alpha)
                  reaction: {S(alpha): -1, H2O: -1, SO4-2: 1, H+: 2}
                  rate: 1.0e-15
            """
        declared = replace(section("mu_max: 1.0e-9", sulfur), "solids:\n" => "solids:\n  - name: S(alpha)\n    formula: {S: 1}\n    molar_volume: 15.5e-6\n    initial: {amount: 0.01}\n"; count = 1)
        reactor = ReactorModel(load_text(declared))
        law = reactor.reactions[end].law
        @test reactor.reactions[end].name == "sulfur oxidation" && law isa BiomassSolidRate{Int}
        @test (law.rate, law.initial, law.order) == (1.0e-15, 0.01, 2 / 3)
        simulation = simulate(load_text(declared), (0.0, 1440.0))
        @test simulation.element_error < 1e-8 && simulation.charge_error < 1e-8
        # The sulfur left is what was there, plus what the pyrite forms, less what the
        # biomass oxidises; the rate is rate * X * (n / n0)^(2/3).
        oxidised = extent(simulation, "sulfur oxidation", 1440.0)
        sulfur_index = findfirst(q -> q.name == "S(alpha)", reactor.solids)
        formed = sum(last(only(c for c in r.solids if first(c) == sulfur_index)) * extent(simulation, r.name, 1440.0)
                     for r in reactor.reactions if r.name != "sulfur oxidation" && any(c -> first(c) == sulfur_index, r.solids))
        @test formed > 0
        @test oxidised > 1e-3
        @test solid_amount(simulation, "S(alpha)", 1440.0) ≈ 0.01 + formed - oxidised rtol = 1e-6
        direct = BiomassSolidRate(2.0, 1, 2, 4.0)
        context = RateContext(Float64[], Float64[], 1.0, 300.0, 0.0, 0.0, [3.0, 0.5], Float64[])
        @test rate(direct, context) ≈ 2.0 * 3.0 * (0.5 / 4.0)^(2 / 3)
        @test rate(BiomassSolidRate(2.0, BiomassProfile([0.0, 1.0], [1.0, 5.0]), 2, 4.0; order = 1), context) ≈ 2.0 * 0.125
        @test_throws ArgumentError BiomassSolidRate(2.0, 1, 2, 0.0)
        # The solid needs an initial amount, and the reaction must consume it.
        @test_throws ArgumentError ReactorModel(load_text(section("mu_max: 1.0e-9", sulfur)))
        @test_throws ArgumentError ReactorModel(load_text(replace(declared, "S(alpha): -1, H2O" => "S(alpha): 1, H2O")))
    end

    @testset "observed biomass" begin
        section(biomass) = text * """
            biology:
              model: monod_pirt
              reaction: {Fe+2: -1, H+: -1, Fe+3: 1, H2O: 0.5}
              mu_max: 1.0e-4
              Ks: 1.0e-3
              yield: 1.0e12
              biomass: $biomass
            """
        # A biomass that is a state of the model, and an imposed one.
        grown = simulate(load_text(section("{initial: 1.0e9}")), (0.0, 600.0))
        @test observe(BiomassAmount(; scale = 1e-3), grown, 0.0) ≈ 1e6
        @test observe(BiomassAmount(; scale = 1e-3), grown, 600.0) ≈ 1e-3 * solid_amount(grown, "Biomass", 600.0)
        imposed = simulate(load_text(section("{profile: {times: [0.0, 1440.0], values: [1.0e9, 5.0e9]}}")), (0.0, 720.0))
        @test observe(BiomassAmount(), imposed, 720.0) ≈ 3e9
        @test observe(Log10Of(BiomassAmount()), imposed, 0.0) ≈ 9
        @test_throws ArgumentError observe(BiomassAmount("Bacteria"), simulate(load_text(text), (0.0, 1.0)), 1.0)
        # Measured counts observed in log10, with an uncertainty in decades.
        directory = mktempdir()
        write(joinpath(directory, "counts.csv"), "serie,t_jour,valeur,unite,statut\n" *
                                                 "cells,0.0,1.0e6,cells_per_mL,ok\ncells,0.25,2.0e6,cells_per_mL,ok\n")
        series(entry) = """
            observations:
              directory: $directory
              time_factor: 1440.0
              series:
                - name: cells
                  file: counts.csv
                  series: cells
                  $entry
            """
        observed = load_text(section("{profile: {times: [0.0, 1440.0], values: [1.0e9, 5.0e9]}}") *
                             series("operator: {type: biomass, scale: 1.0e-3, log10: true}\n      uncertainty: 0.3"))
        observation = only(load_observations(observed))
        @test observation.operator isa Log10Of{BiomassAmount}
        @test observation.series.values ≈ [6.0, log10(2e6)] && observation.series.unit == "log10(cells_per_mL)"
        @test observation.sigma == [0.3, 0.3]
        @test observe(observation.operator, imposed, 360.0) ≈ log10(1e-3 * 2e9)
        @test_throws ArgumentError load_observations(load_text(section("{initial: 1.0e9}") *
            series("operator: {type: biomass, log10: true}")))         # no uncertainty in decades
    end

    @testset "solid solution from the file" begin
        gypsum = "  - name: Gypsum\n    precipitation: {law: fast_equilibrium, k: 1.0e-3}"
        pure = "  - name: Jarosite(K)\n    precipitation:\n      law: nucleation\n      k: 2.0e-5\n" *
               "      omega_crit: 1.0\n      dissolution: {law: constant, rate: 1.0e-7}\n"
        @test occursin(pure, text) && occursin(gypsum, text)
        # The pure jarosite of the file is replaced by a solid solution with two end members.
        phase(options) = replace(text, pure => "", gypsum => "  - name: Jarosites\n" *
            "    solid_solution: {end_members: [Jarosite(K), Jarosite(H)], mixing: ideal}\n" * options)
        reactor = ReactorModel(load_text(phase(
            "    initial: {Jarosite(K): 1.0e-3}\n" *
            "    precipitation: {law: nucleation, k: 2.0e-5, omega_crit: 1.5, t_induction: 60}")))
        jarosites = only(reactor.phases)
        @test jarosites.name == "Jarosites"
        @test [reactor.solids[s].name for s in jarosites.members] == ["Jarosite(K)", "Jarosite(H)"]
        @test [reactor.solids[s].initial for s in jarosites.members] == [1e-3, 0.0]
        @test jarosites.omega_critical == 1.5
        @test all(law -> law.k == 2e-5 && law.induction_time == 60 && law.induction_width == 6,
            jarosites.laws)
        @test count(r -> r.phase == 1, reactor.reactions) == 2
        @test only(ReactorModel(load_text(phase("    precipitation: {law: fast_equilibrium}"))).phases).laws[1].k == 1
        # Without kinetic options the end members only give saturation indices.
        @test isempty(ReactorModel(load_text(replace(phase(""), "mixing: ideal}\n" => "mixing: ideal}"))).phases)
        @test_throws ArgumentError ReactorModel(load_text(phase("    precipitation: {law: slow}")))
        @test_throws ArgumentError ReactorModel(load_text(phase("    precipitation: {law: nucleation}")))
        @test_throws ArgumentError ReactorModel(load_text(phase("    initial: 1.0e-3\n    precipitation: {law: fast_equilibrium}")))
        @test_throws ArgumentError ReactorModel(load_text(phase("    initial: {Gypsum: 1.0e-3}\n    precipitation: {law: fast_equilibrium}")))
        @test_throws ArgumentError ReactorModel(load_text(phase("    surface: {model: monosize, d0: 1.0e-5}\n    precipitation: {law: fast_equilibrium}")))
        @test_throws ArgumentError ReactorModel(load_text(replace(
            phase("    precipitation: {law: fast_equilibrium}"), "mixing: ideal" => "mixing: margules")))
        # An end member cannot also be declared as a pure solid.
        @test_throws ArgumentError ReactorModel(load_text(replace(text, gypsum => "  - name: Jarosites\n" *
            "    solid_solution: {end_members: [Jarosite(K), Jarosite(H)]}\n    precipitation: {law: fast_equilibrium}")))
    end

    @testset "reactions in solution and nominal laws from the file" begin
        yaml = """
            temperature: 328.15
            components: [H2O, H+, SO4-2, Fe+2, Fe+3, K+]
            redox_couple: [Fe+3, Fe+2]
            solution:
              recipe: {FeSO4: 0.02, Fe2(SO4)3: 0.005, K2SO4: 0.01}
              pH: {target: 1.7, adjust_with: H2SO4}
            solids:
              - name: Pyrite
                formula: {Fe: 1, S: 2}
                molar_volume: 23.94e-6
                initial: {amount: 0.05}
                surface: {model: monosize, d0: 50.0e-6}
                dissolution:
                  law: nominal_ratio
                  k_ref: 0.03
                  order: 0.57
                  Ea: 50000.0
                  T_ref: 328.15
                  coproducts: {S(alpha): 0.16}
            reactions:
              - name: oxidation by oxygen
                stoichiometry: {Fe+2: -1, H+: -1, Fe+3: 1, H2O: 0.5}
                open: true
                law:
                  type: nominal_mass_action
                  k_ref: 2.0
                  Ea: 62100.0
                  T_ref: 328.15
                  orders: [{components: [Fe+2], order: 2}]
              - name: reduction
                stoichiometry: {Fe+3: -1, Fe+2: 1, H+: 1, H2O: -0.5}
                open: true
                law: {type: mass_action, k: 1.0e-3, orders: {Fe+3: 1}}
            reactor: {volume: 1.0}
            """
        config = load_text(yaml)
        reactor = ReactorModel(config)
        system = config.system
        @test [r.name for r in reactor.reactions] == ["dissolution of Pyrite", "oxidation by oxygen", "reduction"]
        names = species_names(system.components)
        ferrous, ferric = findfirst(==("Fe+2"), names), findfirst(==("Fe+3"), names)
        law = reactor.reactions[1].law
        @test law isa NominalRatioRate
        @test (law.k_ref, law.order, law.activation_energy, law.reference_temperature) == (0.03, 0.57, 5e4, 328.15)
        @test law.oxidized == [ferric] && law.reduced == [ferrous]      # the redox couple of the file
        oxidation = reactor.reactions[2]
        @test oxidation.law isa NominalMassActionRate
        @test oxidation.law.orders == [[ferrous] => 2.0] && oxidation.law.k_ref == 2.0
        @test oxidation.open_elements[findfirst(==("O"), system.elements)] ≈ 0.5
        @test reactor.reactions[3].law isa MassActionRate

        # Same model built in Julia: same simulation.
        solids = [formula_solid(system, "Pyrite", "FeS2"; amount = 0.05, molar_volume = 23.94e-6,
                surface = MonoSize(50e-6)), mineral_solid(system, config.database.minerals["S(alpha)"])]
        aqueous = species_names(aqueous_species(system))
        reactions = [
            dissolution(system, solids, "Pyrite", NominalRatioRate(0.03, [ferric], [ferrous]; order = 0.57,
                    activation_energy = 5e4, reference_temperature = 328.15); coproducts = ["S(alpha)" => 0.16]),
            aqueous_reaction(system, "oxidation by oxygen", Dict("Fe+2" => -1.0, "H+" => -1.0, "Fe+3" => 1.0,
                    "H2O" => 0.5), NominalMassActionRate(2.0, [[ferrous] => 2.0]; activation_energy = 62100.0,
                    reference_temperature = 328.15); open = true),
            aqueous_reaction(system, "reduction", Dict("Fe+3" => -1.0, "Fe+2" => 1.0, "H+" => 1.0, "H2O" => -0.5),
                MassActionRate(1e-3, [findfirst(==("Fe+3"), aqueous) => 1.0]); open = true)]
        built = ReactorModel(system, config.model, initial_state(config); solids, reactions)
        from_file = simulate(config, (0.0, 5.0))
        from_julia = simulate(built, (0.0, 5.0))
        @test from_file.solution.u[end] ≈ from_julia.solution.u[end] rtol = 1e-8
        @test extent(from_file, "oxidation by oxygen", 5.0) > 0

        # Validity domain of the law of the pyrite: here the ratio stays below one, outside
        # the domain declared, and the simulation says so.
        @test law.domain == ValidityDomain() && isempty(filter(e -> e.outside > 0, law_domains(from_file)))
        limited = load_text(replace(yaml, "order: 0.57\n" =>
            "order: 0.57\n      domain: {ratio: [10, 300], temperature: [318.15, 348.15]}\n"))
        domain = ReactorModel(limited).reactions[1].law.domain
        @test domain.ratio == (10.0, 300.0) && domain.temperature == (318.15, 348.15)
        warned = @test_logs (:warn, r"ratio went from .* outside the domain of its rate law \(10.0 to 300.0\) during 5.0 time units") match_mode = :any simulate(limited, (0.0, 5.0))
        report = only(law_domains(warned))
        @test report.reaction == "dissolution of Pyrite" && report.outside ≈ 5.0 && report.temperature_inside
        @test 0 < report.ratio[1] <= report.ratio[2] < 10
        cold = load_text(replace(yaml, "order: 0.57\n" => "order: 0.57\n      domain: {temperature: [340.0, 348.15]}\n"))
        @test_logs (:warn, r"temperature \(328.15 K\) is outside the domain") match_mode = :any simulate(cold, (0.0, 1.0))
        @test_throws ArgumentError ReactorModel(load_text(replace(yaml, "order: 0.57\n" =>
            "order: 0.57\n      domain: {ratio: [300, 10]}\n")))

        broken(old, new) = ReactorModel(load_text(replace(yaml, old => new)))
        @test_throws ArgumentError broken("type: nominal_mass_action", "type: unknown")
        @test_throws ArgumentError broken("orders: [{components: [Fe+2], order: 2}]", "orders: [{components: [Cu+2], order: 2}]")
        @test_throws ArgumentError broken("open: true\n    law:", "opened: true\n    law:")
    end

    @testset "the same mineral in two solids" begin
        # Two phases with the same end members: the jarosite of the ore and the one that
        # forms. The solids are named apart from their mineral of the database.
        yaml = """
            temperature: 328.15
            components: [H2O, H+, SO4-2, Fe+2, Fe+3, K+]
            solution:
              recipe: {FeSO4: 0.02, Fe2(SO4)3: 0.02, K2SO4: 0.02}
              pH: {target: 1.7, adjust_with: H2SO4}
            solids:
              - {name: Ore (K), mineral: Jarosite(K), initial: {amount: 0.03}}
              - {name: Ore (H3O), mineral: Jarosite(H), initial: {amount: 0.02}}
              - name: Ore jarosite
                solid_solution: {members: [Ore (K), Ore (H3O)], mixing: ideal}
                precipitation: {law: nucleation, k: 1.0e-3, ions: 6}
              - {name: New (K), mineral: Jarosite(K)}
              - {name: New (H3O), mineral: Jarosite(H)}
              - name: New jarosite
                solid_solution: {members: [New (K), New (H3O)], mixing: ideal}
                precipitation: {law: nucleation, k: 1.0e-3, ions: 6, omega_crit: 2.0}
            reactor: {volume: 1.0}
            """
        reactor = ReactorModel(load_text(yaml))
        @test [s.name for s in reactor.solids] == ["Ore (K)", "Ore (H3O)", "New (K)", "New (H3O)"]
        @test [s.initial for s in reactor.solids] == [0.03, 0.02, 0.0, 0.0]
        @test reactor.solids[1].elements == reactor.solids[3].elements
        @test [p.name for p in reactor.phases] == ["Ore jarosite", "New jarosite"]
        @test [p.members for p in reactor.phases] == [[1, 2], [3, 4]]
        @test reactor.phases[1].laws[1].ln_k == reactor.phases[2].laws[1].ln_k      # same mineral
        @test reactor.phases[2].omega_critical == 2.0
        simulation = simulate(load_text(yaml), (0.0, 2.0))
        @test simulation.element_error < 1e-8
        # An affinity law limited to the dissolution: zero above saturation, unchanged below.
        state = aqueous_state(simulation, 0.0)
        law = reactor.phases[1].laws[1]
        context = RateContext(state.ln_activities, state.molalities, state.water_mass, 328.15, 0.0, 0.0)
        both_ways = TransitionStateRate(1.0, law.nu, law.ln_k)
        one_way = TransitionStateRate(1.0, law.nu, law.ln_k; dissolution_only = true)
        @test rate(both_ways, context) < 0 && rate(one_way, context) == 0         # supersaturated jarosite
        soluble = TransitionStateRate(1.0, law.nu, law.ln_k + 60.0)
        @test rate(soluble, context) > 0
        @test rate(TransitionStateRate(1.0, law.nu, law.ln_k + 60.0; dissolution_only = true), context) == rate(soluble, context)

        broken(old, new) = ReactorModel(load_text(replace(yaml, old => new)))
        @test_throws ArgumentError broken("members: [New (K), New (H3O)]", "members: [New (K), Absent]")
        @test_throws ArgumentError broken("mineral: Jarosite(H)}", "mineral: Unknownite}")
    end

    @testset "nucleation and growth" begin
        base(precipitation; initial = "") = """
            temperature: 294.15
            components: [H2O, H+, SO4-2, Ca+2, Na+, Cl-]
            solution:
              recipe: {CaCl2: 0.05, Na2SO4: 0.05}
            solids:
              - name: Gypsum
                $initial
                precipitation: $precipitation
            """
        keys = "law: nucleation_growth, A_n: 1.0e9, B_n: 27.0, k_g: 1.0e-6"
        built = ReactorModel(load_text(base("{$keys, order: 2, Ea_n: 4.0e4, Ea_g: 6.0e4, T_ref: 294.15, nucleus_size: 2.0e-9, reference_size: 5.0e-6}")))
        law = only(built.reactions).law
        @test law isa NucleationGrowthRate
        @test (law.nucleation, law.barrier, law.growth, law.order) == (1.0e9, 27.0, 1.0e-6, 2.0)
        @test (law.nucleation_energy, law.growth_energy, law.reference_temperature) == (4.0e4, 6.0e4, 294.15)
        @test (law.nucleus_size, law.reference_size, law.ions, law.crystals) == (2.0e-9, 5.0e-6, 2.0, 0.0)
        @test law.molar_volume ≈ 74.69e-6
        @test built.initial[only(built.layout.solid_count)] == 0
        # Defaults: order 1, nucleus of 1 nm, no activation energy.
        law = only(ReactorModel(load_text(base("{$keys}"))).reactions).law
        @test (law.order, law.nucleus_size, law.nucleation_energy, law.growth_energy) == (1.0, 1.0e-9, 0.0, 0.0)
        # Seeds: a size of crystal or a number of crystals.
        seeded = ReactorModel(load_text(base("{$keys}"; initial = "initial: {amount: 1.0e-3, crystal_size: 2.0e-6}")))
        @test seeded.initial[only(seeded.layout.solid_count)] ≈ 1.0e-3 * 74.69e-6 / (π / 6 * 2.0e-6^3)
        counted = ReactorModel(load_text(base("{$keys}"; initial = "initial: {amount: 1.0e-3, count: 4.0e7}")))
        @test counted.initial[only(counted.layout.solid_count)] == 4.0e7
        @test_throws ArgumentError ReactorModel(load_text(base("{$keys}"; initial = "initial: {amount: 1.0e-3}")))
        @test_throws ArgumentError ReactorModel(load_text(base("{$keys}"; initial = "initial: {amount: 1.0e-3, crystal_size: 2.0e-6, count: 4.0e7}")))
        @test_throws ArgumentError ReactorModel(load_text(base("{$keys}"; initial = "initial: {amount: 0, crystal_size: 2.0e-6}")))
        @test_throws ArgumentError ReactorModel(load_text(base("{$keys}"; initial = "surface: {model: constant, specific_area: 1.0}")))
        # The keys of the two laws are not mixed, and each activation energy has its key.
        for key in ("k: 1.0e-3", "omega_crit: 2.0", "t_induction: 10.0", "induction_width: 1.0", "Ea: 5.0e4", "unknown: 1")
            @test_throws ArgumentError ReactorModel(load_text(base("{$keys, $key}")))
        end
        for key in ("A_n: 1.0e9", "B_n: 27.0", "k_g: 1.0e-6", "Ea_n: 4.0e4", "Ea_g: 6.0e4", "nucleus_size: 1.0e-9")
            @test_throws ArgumentError ReactorModel(load_text(base("{law: nucleation, k: 1.0e-3, $key}")))
            @test_throws ArgumentError ReactorModel(load_text(base("{law: fast_equilibrium, $key}")))
        end
        @test_throws ArgumentError ReactorModel(load_text(base("{law: nucleation_growth, A_n: 1.0e9, B_n: 27.0}")))
        @test_throws ArgumentError ReactorModel(load_text(base("{$keys, order: 0.5}")))
        # The law with a threshold and a delay is read as before.
        delay = only(ReactorModel(load_text(base("{law: nucleation, k: 1.0e-3, omega_crit: 2.0, t_induction: 10.0}"))).reactions).law
        @test delay isa PrecipitationRate && delay.omega_critical == 2.0 && delay.induction_time == 10.0
        @test delay.induction_barrier == 0 && delay.induction_energy == 0
        # Its delay can depend on the supersaturation and on temperature.
        scaled = only(ReactorModel(load_text(base("{law: nucleation, k: 1.0e-3, t_induction: 10.0, B_induction: 5.0, Ea_induction: 3.0e4, T_ref: 294.15}"))).reactions).law
        @test (scaled.induction_barrier, scaled.induction_energy, scaled.reference_temperature) == (5.0, 3.0e4, 294.15)
        @test_throws ArgumentError ReactorModel(load_text(base("{law: nucleation, k: 1.0e-3, B_induction: 5.0}")))
        @test_throws ArgumentError ReactorModel(load_text(base("{$keys, B_induction: 5.0}")))
        # Solid solution: one number of crystals for the phase; its seeds are described
        # beside the amounts of the end members.
        phase(precipitation; initial = "0") = """
            temperature: 298.15
            components: [H2O, H+, SO4-2, Ba+2, Sr+2, Na+, Cl-]
            solution:
              recipe: {BaCl2: 1.0e-4, SrCl2: 5.0e-3, Na2SO4: 5.0e-3}
            solids:
              - name: (Ba,Sr)SO4
                solid_solution: {end_members: [Barite, Celestite], mixing: ideal}
                initial: $initial
                precipitation: $precipitation
            """
        mixed = ReactorModel(load_text(phase("{$keys, Ea_n: 4.0e4}")))
        laws = only(mixed.phases).laws
        @test all(law -> law isa NucleationGrowthRate && law.nucleation_energy == 4.0e4, laws)
        @test [law.crystals for law in laws] == [0.0, 0.0]
        seeded = ReactorModel(load_text(phase("{$keys}"; initial = "{Barite: 2.0e-7, Celestite: 2.0e-5, crystal_size: 5.0e-6}")))
        volume = sum(solid.initial * solid.molar_volume for solid in seeded.solids)
        @test seeded.initial[seeded.layout.solid_count[1]] ≈ volume / (π / 6 * 5.0e-6^3)
        @test [solid.initial for solid in seeded.solids] == [2.0e-7, 2.0e-5]
        @test_throws ArgumentError ReactorModel(load_text(phase("{$keys}"; initial = "{Barite: 2.0e-7, Celestite: 2.0e-5}")))
        @test_throws ArgumentError ReactorModel(load_text(phase("{$keys}"; initial = "{crystal_size: 5.0e-6}")))
        @test_throws ArgumentError ReactorModel(load_text(phase("{$keys, Ea: 5.0e4}")))
        @test_throws ArgumentError ReactorModel(load_text(phase("{$keys, omega_crit: 3.0}")))
        @test_throws ArgumentError ReactorModel(load_text(phase("{law: nucleation, k: 1.0e-2, B_n: 27.0}")))
        @test only(ReactorModel(load_text(phase("{law: nucleation, k: 1.0e-2, omega_crit: 3.0}"))).phases).omega_critical == 3.0
        # A short simulation from the file: crystals are formed and the balances close.
        simulation = simulate(ReactorModel(load_text(base("{law: nucleation_growth, A_n: 1.0e12, B_n: 27.0, k_g: 1.0e-5, T_ref: 294.15}"))), (0.0, 3.0e4))
        @test crystal_count(simulation, "Gypsum", 3.0e4) > 0
        @test 1e-3 < solid_amount(simulation, "Gypsum", 3.0e4) < 0.05
        @test simulation.element_error < 1e-12
    end
end
