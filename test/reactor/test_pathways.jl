# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# A rate law written in Julia, registered for the configuration files.
struct HalfOrderRate <: RateLaw
    k::Float64
    species::Int
end
MultiphaseReactors.rate(law::HalfOrderRate, context::RateContext) = law.k * sqrt(context.molalities[law.species])

@testset verbose = true "Rate laws and dissolution pathways" begin
    T = 328.15
    base = """
        temperature: $T
        components: [H2O, H+, SO4-2, Fe+2, Fe+3, K+]
        redox_couple: [Fe+3, Fe+2]
        solution:
          recipe: {FeSO4: 0.01, Fe2(SO4)3: 0.01, K2SO4: 0.005}
          pH: {target: 1.5, adjust_with: H2SO4}
        """
    # A sulfide soluble in acid, with two pathways on the same surface: by the acid, the
    # hydrogen sulfide being taken as oxidised at once by oxygen (FeS + 2 H+ + 1/2 O2 ->
    # Fe+2 + S0 + H2O), and by ferric iron (FeS + 2 Fe+3 -> 3 Fe+2 + S0).
    pyrrhotite = base * """
        solids:
          - name: Pyrrhotite
            formula: {Fe: 1, S: 1}
            molar_volume: 18.2e-6
            initial: {amount: 0.002}
            surface: {model: monosize, d0: 50.0e-6}
            dissolution:
              - name: acid
                law: generic
                k_ref: 2.0
                activities: {H+: 1.0}
                stoichiometry: "Pyrrhotite + 2 H+ = Fe+2 + S(alpha) + H2O"
                open: true
              - name: ferric
                law: electrochemical
                k_ref: 0.02
                order: 0.5
                coproducts: {S(alpha): 1.0}
        reactor: {volume: 1.0}
        """
    config = load_text(pyrrhotite)
    system = config.system
    components = species_names(system.components)
    aqueous = species_names(aqueous_species(system))
    position(name) = findfirst(==(name), aqueous)
    state = initial_state(config)
    context = RateContext(state.ln_activities, state.molalities, state.water_mass, T, 0.0, 0.0,
        Float64[], state.totals)

    @testset "the generic law reproduces the other laws" begin
        ferric, ferrous, proton = position("Fe+3"), position("Fe+2"), position("H+")
        nu, ln_k = mineral_constants(ChemicalSystem(DB, components; minerals = ["Jarosite(K)"], solvent = "H2O"),
            "Jarosite(K)", T)
        same(law, generic) = isapprox(rate(law, context), rate(generic, context); rtol = 1e-12)
        @test same(ConstantRate(0.3), GenericRate(0.3))
        @test same(MassActionRate(2e-3, [ferrous => 1.0, proton => 0.5]),
            GenericRate(2e-3; molalities = [ferrous => 1.0, proton => 0.5], per_water = true))
        @test same(NominalMassActionRate(3.0, [[4] => 2.0, [4, 5] => 0.5]; activation_energy = 6e4, reference_temperature = 300.0),
            GenericRate(3.0; nominal = [[4] => 2.0, [4, 5] => 0.5], per_water = true, activation_energy = 6e4,
                reference_temperature = 300.0))
        @test same(ElectrochemicalRate(1.5e-6, ferric, ferrous; order = 0.57),
            GenericRate(1.5e-6; activities = [ferric => 0.57, ferrous => -0.57]))
        @test same(NominalRatioRate(0.03, [5], [4]; order = 0.57, activation_energy = 5e4),
            GenericRate(0.03; nominal = [[5] => 0.57, [4] => -0.57], activation_energy = 5e4))
        @test same(TransitionStateRate(1e-3, nu, ln_k; orders = [proton => 0.5], theta = 0.5, eta = 2.0),
            GenericRate(1e-3; activities = [proton => 0.5], affinity = (nu, ln_k), theta = 0.5, eta = 2.0))
        @test same(PrecipitationRate(2e-5, nu, ln_k; ions = 6, order = 2.0),
            GenericRate(2e-5; affinity = (nu, ln_k), theta = 1 / 6, eta = 2.0, sign = -1, per_water = true))
        @test rate(GenericRate(1.0; affinity = (nu, ln_k)), context) != rate(GenericRate(1.0), context)
        # The same laws read from a file.
        text = base * """
            solids:
              - name: Jarosite(K)
                initial: {amount: 0.01}
                surface: {model: monosize, d0: 1.0e-5}
                dissolution:
                  law: generic
                  k_ref: 1.0e-3
                  Ea: 40000.0
                  T_ref: 298.15
                  activities: {H+: 0.5}
                  nominal: [{components: [Fe+3], order: 0.2}]
                  affinity: {theta: 0.5, eta: 2.0}
            reactions:
              - name: oxidation
                stoichiometry: "Fe+2 + H+ = Fe+3 + 0.5 H2O"
                open: true
                law: {type: generic, k_ref: 2.0, molalities: {Fe+2: 2.0}}
            reactor: {volume: 1.0}
            """
        reactor = ReactorModel(load_text(text))
        law = reactor.reactions[1].law
        @test law isa GenericRate && !law.per_water && law.activities == [proton => 0.5]
        @test law.nominal == [[5] => 0.2] && (law.theta, law.eta) == (0.5, 2.0) && law.activation_energy == 4e4
        @test law.nu == nu && law.ln_k ≈ ln_k
        oxidation = reactor.reactions[2]
        @test oxidation.law.per_water && oxidation.law.molalities == [ferrous => 2.0]
        @test oxidation.components[4] == -1 && oxidation.components[1] == 0.5
        @test_throws ArgumentError ReactorModel(load_text(replace(text, "Ea: 40000.0" => "activation: 40000.0")))
        @test_throws ArgumentError ReactorModel(load_text(replace(text, "affinity: {theta: 0.5, eta: 2.0}" => "affinity: {mineral: Gypsum}")))
    end

    @testset "law written in Julia" begin
        register_rate_law("half_order", (config, entry; mineral = nothing) -> HalfOrderRate(Float64(entry["k"]),
            findfirst(==(string(entry["species"])), species_names(aqueous_species(config.system)))))
        text = base * """
            solids:
              - name: Pyrrhotite
                formula: {Fe: 1, S: 1}
                molar_volume: 18.2e-6
                initial: {amount: 0.002}
                surface: {model: monosize, d0: 50.0e-6}
                dissolution: {law: half_order, k: 0.05, species: Fe+3, coproducts: {S(alpha): 1.0}}
            reactions:
              - name: oxidation
                stoichiometry: {Fe+2: -1, H+: -1, Fe+3: 1, H2O: 0.5}
                open: true
                law: {type: half_order, k: 1.0e-3, species: Fe+2}
            reactor: {volume: 1.0}
            """
        reactor = ReactorModel(load_text(text))
        @test reactor.reactions[1].law == HalfOrderRate(0.05, position("Fe+3"))
        @test reactor.reactions[2].law == HalfOrderRate(1e-3, position("Fe+2"))
        simulation = simulate(load_text(text), (0.0, 1.0))
        @test simulation.element_error < 1e-8 && extent(simulation, "oxidation", 1.0) > 0
        @test_throws ArgumentError register_rate_law("tst", (config, entry; mineral = nothing) -> ConstantRate(1.0))
        @test_throws ArgumentError ReactorModel(load_text(replace(text, "law: half_order" => "law: third_order")))
    end

    @testset "concentration imposed in time" begin
        copper = ImposedConcentration("Cu", [0.0, 1.0, 3.0], [1e-3, 2e-3, 2e-3]; order = 0.5, domain = (0.0, 1.5e-3))
        @test copper(-1.0) == 1e-3 && copper(0.5) ≈ 1.5e-3 && copper(2.0) == 2e-3 && copper(9.0) == 2e-3
        @test_throws ArgumentError ImposedConcentration("Cu", [0.0, 0.0], [1.0, 1.0])
        @test_throws ArgumentError ImposedConcentration("Cu", [0.0, 1.0], [1.0, -1.0])
        law = GenericRate(3.0; imposed = [copper], per_water = true)
        at(t) = RateContext(state.ln_activities, state.molalities, state.water_mass, T, t, 0.0, Float64[], state.totals)
        @test rate(law, at(0.5)) ≈ 3.0 * state.water_mass * sqrt(1.5e-3)
        # From a file: a reaction of order zero in the solutes, catalysed by a substance
        # that is not in the model. Its extent is the integral of k W c(t).
        text = base * """
            reactions:
              - name: catalysed oxidation
                stoichiometry: {Fe+2: -1, H+: -1, Fe+3: 1, H2O: 0.5}
                open: true
                law:
                  type: generic
                  k_ref: 0.5
                  imposed:
                    - {name: Cu, order: 1.0, profile: {times: [0.0, 1.0, 3.0], values: [1.0e-3, 2.0e-3, 2.0e-3]}, domain: [0.0, 1.5e-3]}
            reactor: {volume: 1.0}
            """
        model = ReactorModel(load_text(text))
        @test only(model.reactions).law.imposed[1].domain == (0.0, 1.5e-3)
        simulation = @test_logs (:warn, r"imposed concentration of Cu goes from 0.001 to 0.002, outside the domain") match_mode = :any simulate(load_text(text), (0.0, 2.0))
        water = aqueous_state(simulation, 0.0).water_mass
        @test extent(simulation, "catalysed oxidation", 2.0) ≈ 0.5 * water * (1.5e-3 + 2e-3) rtol = 1e-3
        @test simulation.element_error < 1e-8
        report = only(imposed_domains(simulation))
        @test report.name == "Cu" && report.range == (1e-3, 2e-3) && !report.inside
        @test only(imposed_domains(simulate(load_text(text), (0.0, 0.4)))).inside
        @test_throws ArgumentError load_text(replace(text, "order: 1.0, profile" => "ordre: 1.0, profile")) |> ReactorModel
    end

    @testset "two pathways on one solid" begin
        reactor = ReactorModel(config)
        acid, ferric = reactor.reactions
        @test [r.name for r in reactor.reactions] == ["dissolution of Pyrrhotite: acid", "dissolution of Pyrrhotite: ferric"]
        @test [s.name for s in reactor.solids] == ["Pyrrhotite", "S(alpha)"]
        # Acid pathway: written in the file, the oxygen comes from outside.
        @test acid.components == [1.0, -2.0, 0.0, 1.0, 0.0, 0.0]
        @test acid.solids == [1 => -1.0, 2 => 1.0] && acid.carrier == 1
        oxygen = findfirst(==("O"), system.elements)
        @test acid.open_elements[oxygen] ≈ 1 && sum(abs, acid.open_elements) ≈ 1
        @test acid.law isa GenericRate && isempty(acid.terms)
        # Ferric pathway: stoichiometry from the balance of the elements and of the charge.
        @test ferric.components == [0.0, 0.0, 0.0, 3.0, -2.0, 0.0]
        @test ferric.solids == [1 => -1.0, 2 => 1.0] && ferric.carrier == 1
        @test all(==(0), ferric.open_elements) && ferric.law isa ElectrochemicalRate
        @test reactor.parameter_names == ["dissolution of Pyrrhotite: ferric / S(alpha)"]

        simulation = simulate(config, (0.0, 2.0))
        @test simulation.element_error < 1e-8 && simulation.charge_error < 1e-8
        by_acid = extent(simulation, "dissolution of Pyrrhotite: acid", 2.0)
        by_ferric = extent(simulation, "dissolution of Pyrrhotite: ferric", 2.0)
        @test by_acid > 1e-5 && by_ferric > 1e-5
        dissolved = 0.002 - solid_amount(simulation, "Pyrrhotite", 2.0)
        @test by_acid + by_ferric ≈ dissolved rtol = 1e-6
        @test solid_amount(simulation, "S(alpha)", 2.0) ≈ dissolved rtol = 1e-6
        # The two rates add up on the common surface: at the start, each is its law times the area.
        area = MultiphaseReactors.solid_area(reactor.solids[1], 0.002, 1.0)
        early = 1e-6
        @test extent(simulation, "dissolution of Pyrrhotite: acid", early) / early ≈ area * rate(acid.law, context) rtol = 1e-3
        @test extent(simulation, "dissolution of Pyrrhotite: ferric", early) / early ≈ area * rate(ferric.law, context) rtol = 1e-3
        # Exhaustion stops both pathways; all the sulfur is then elemental.
        long = simulate(config, (0.0, 400.0))
        @test any(e -> e.kind == :exhaustion && e.name == "Pyrrhotite", long.events)
        @test solid_amount(long, "Pyrrhotite", 400.0) == 0
        @test solid_amount(long, "S(alpha)", 400.0) ≈ 0.002 rtol = 1e-8
        finished = extent(long, "dissolution of Pyrrhotite: acid", 400.0) + extent(long, "dissolution of Pyrrhotite: ferric", 400.0)
        @test finished ≈ 0.002 rtol = 1e-6
        @test long.element_error < 1e-8
        # Only one pathway: the other does not act.
        alone = simulate(load_text(replace(pyrrhotite, "k_ref: 0.02" => "k_ref: 0.0")), (0.0, 2.0))
        @test extent(alone, "dissolution of Pyrrhotite: ferric", 2.0) == 0
        @test extent(alone, "dissolution of Pyrrhotite: acid", 2.0) > by_acid          # the surface lasts longer
    end

    @testset "rule of the stoichiometry" begin
        broken(old, new) = ReactorModel(load_text(replace(pyrrhotite, old => new)))
        @test_throws ArgumentError broken("open: true", "open: false")                             # oxygen missing
        @test_throws ArgumentError broken("Pyrrhotite + 2 H+ = Fe+2 + S(alpha) + H2O", "Fe+2 + S(alpha) + H2O = Pyrrhotite + 2 H+")
        @test_throws ArgumentError broken("Pyrrhotite + 2 H+ = Fe+2 + S(alpha) + H2O", "Pyrrhotite + H+ = Fe+2 + S(alpha) + H2O")   # charge
        @test_throws ArgumentError broken("Pyrrhotite + 2 H+ = Fe+2 + S(alpha) + H2O", "Pyrrhotite + 2 H+ = Cu+2 + S(alpha) + H2O")
        @test_throws ArgumentError broken("open: true", "open: true\n        coproducts: {S(alpha): 1.0}")
        @test_throws ArgumentError broken("name: ferric", "name: acid")
        @test_throws ArgumentError broken("order: 0.5", "open: true")                              # `open` without equation
        # The equation can be written for any number of moles of the solid.
        doubled = broken("Pyrrhotite + 2 H+ = Fe+2 + S(alpha) + H2O", "2 Pyrrhotite + 4 H+ = 2 Fe+2 + 2 S(alpha) + 2 H2O")
        @test doubled.reactions[1].components == [1.0, -2.0, 0.0, 1.0, 0.0, 0.0]
        # A mineral of the database without coproduct takes the reaction of the database.
        text = base * """
            solids:
              - name: Jarosite(K)
                initial: {amount: 0.01}
                surface: {model: monosize, d0: 1.0e-5}
                dissolution: {law: tst, k_ref: 1.0e-4}
            reactor: {volume: 1.0}
            """
        reactor = ReactorModel(load_text(text))
        member = findfirst(m -> m.name == "Jarosite(K)", reactor.system.minerals)
        @test reactor.reactions[1].components == reactor.system.nu_minerals[member, :]
        # With two redox states of the sulfur among the components the balance has no single
        # solution: the stoichiometry must be written.
        mixed = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "HS-"]; solvent = "H2O")
        sulfide = [formula_solid(mixed, "Pyrrhotite", "FeS"; amount = 0.002, molar_volume = 18.2e-6,
            surface = MonoSize(50e-6))]
        failure = try
            dissolution(mixed, sulfide, "Pyrrhotite", ConstantRate(1.0))
        catch error
            error
        end
        @test failure isa ArgumentError && occursin("stoichiometry", failure.msg)
        written = dissolution(mixed, sulfide, "Pyrrhotite", ConstantRate(1.0);
            stoichiometry = Dict("H+" => -1.0, "Fe+2" => 1.0, "HS-" => 1.0), solid_terms = ["Pyrrhotite" => -1.0])
        @test written.components == [0.0, -1.0, 0.0, 1.0, 0.0, 1.0] && all(==(0), written.open_elements)
    end

    @testset "solids formed or consumed by a reaction in solution" begin
        text = base * """
            solids:
              - name: Pyrrhotite
                formula: {Fe: 1, S: 1}
                molar_volume: 18.2e-6
                initial: {amount: 0.002}
                surface: {model: monosize, d0: 50.0e-6}
                dissolution: {law: constant, rate: 0.5, coproducts: {S(alpha): 1.0}}
              - name: Goethite
            reactions:
              - name: sulfur oxidation
                stoichiometry: "S(alpha) + 6 Fe+3 + 4 H2O = SO4-2 + 6 Fe+2 + 8 H+"
                law: {type: mass_action, k: 5.0e-3, orders: {Fe+3: 1}}
              - name: hydrolysis
                stoichiometry: {Fe+3: -1, H2O: -2, H+: 3}
                coproducts: {Goethite: 1.0}
                law: {type: constant, rate: 1.0e-4}
            reactor: {volume: 1.0}
            """
        reactor = ReactorModel(load_text(text))
        sulfur = findfirst(s -> s.name == "S(alpha)", reactor.solids)
        goethite = findfirst(s -> s.name == "Goethite", reactor.solids)
        oxidation, hydrolysis = reactor.reactions[2], reactor.reactions[3]
        @test oxidation.solids == [sulfur => -1.0] && oxidation.carrier == 0
        @test hydrolysis.solids == [goethite => 1.0]
        @test all(==(0), oxidation.open_elements) && all(==(0), hydrolysis.open_elements)
        simulation = simulate(load_text(text), (0.0, 3.0))
        @test simulation.element_error < 1e-8 && simulation.charge_error < 1e-8
        @test solid_amount(simulation, "Goethite", 3.0) ≈ extent(simulation, "hydrolysis", 3.0) rtol = 1e-8
        @test solid_amount(simulation, "Goethite", 3.0) ≈ 3e-4 rtol = 1e-6
        formed = extent(simulation, "dissolution of Pyrrhotite", 3.0)
        @test solid_amount(simulation, "S(alpha)", 3.0) ≈ formed - extent(simulation, "sulfur oxidation", 3.0) rtol = 1e-6
        @test extent(simulation, "sulfur oxidation", 3.0) > 0
        @test_throws ArgumentError ReactorModel(load_text(replace(text, "coproducts: {Goethite: 1.0}" => "coproducts: {Unknownite: 1.0}")))
        @test_throws ArgumentError ReactorModel(load_text(replace(text, "S(alpha) + 6 Fe+3" => "Pyrrhotite + 6 Fe+3")))
        @test_throws ArgumentError ReactorModel(load_text(replace(text, "H+: 3}" => "H+: 2}")))
    end
end
