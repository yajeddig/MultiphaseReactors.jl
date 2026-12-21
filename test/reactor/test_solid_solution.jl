# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset verbose = true "Solid solutions" begin
    T = 298.15
    reference = TOML.parsefile(joinpath(@__DIR__, "..", "fixtures", "phreeqc", "solid_solutions.toml"))
    cases(phase) = [c for c in reference["case"] if c["phase"] == phase]
    component_of = Dict("Ba" => "Ba+2", "Sr" => "Sr+2", "Na" => "Na+", "Cl" => "Cl-",
        "S" => "SO4-2", "Fe" => "Fe+3", "K" => "K+", "N" => "NH4+")
    # Solution of a reference case: totals per element, pH from the charge balance.
    start(system, model, case) = speciate(SpeciationProblem(system, model,
        solution_recipe(system; charge_balance = "H+", totals = Dict(component_of[e] => v
            for (e, v) in zip(case["elements"], case["initial"]))); temperature = T))
    total(state, element) = state.totals[findfirst(==(component_of[element]),
        species_names(state.system.components))] / state.water_mass

    sulfates = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Ba+2", "Sr+2", "Na+", "Cl-"];
        minerals = ["Barite", "Celestite"], solvent = "H2O")
    sulfate_model = activity_model(:bdot, DB, sulfates)
    members = ["Barite", "Celestite"]
    function sulfate_reactor(initial; k = 1e-2, amounts = (0.0, 0.0), options...)
        solids = [mineral_solid(sulfates, "Barite"; amount = amounts[1]),
            mineral_solid(sulfates, "Celestite"; amount = amounts[2])]
        phase = SolidSolution(sulfates, solids, "(Ba,Sr)SO4", members, T; k, ions = 2, options...)
        return ReactorModel(sulfates, sulfate_model, initial; solids, solid_solutions = [phase])
    end

    @testset "smoothed composition" begin
        # Absent phase: composition of the nucleus. Abundant phase: actual composition.
        @test smoothed_composition([0.0, 0.0], [3.0, 1.0], 1e-12) ≈ [0.75, 0.25]
        @test smoothed_composition([2e-3, 6e-3], [3.0, 1.0], 1e-12) ≈ [0.25, 0.75] rtol = 1e-9
        @test smoothed_composition([1e-12, 0.0], [1.0, 1.0], 1e-12) ≈ [0.75, 0.25]
        @test sum(smoothed_composition([1e-9, 3e-10, 0.0], [0.2, 5.0, 1e-8], 1e-12)) ≈ 1
        # Amounts slightly negative within the accuracy of the integration count as zero,
        # and the fractions stay positive.
        @test all(>(0), smoothed_composition([-1e-15, 1e-3], [1e-6, 1.0], 1e-12))
        # No saturation ratio at all (species absent): equal fractions, no division by zero.
        @test smoothed_composition([0.0, 0.0], [0.0, 0.0], 1e-12) ≈ [0.5, 0.5]
        @test ln_activity_coefficient(IdealMixing(), [0.3, 0.7], 1, T) == 0
    end

    @testset "construction" begin
        solids = [mineral_solid(sulfates, "Barite"), mineral_solid(sulfates, "Celestite")]
        phase = SolidSolution(sulfates, solids, "(Ba,Sr)SO4", members, T; k = 1e-2, ions = 2,
            omega_critical = 2)
        @test phase.members == [1, 2]
        @test phase.omega_critical == 2
        @test all(law -> law.omega_critical == 1, phase.laws)
        initial = start(sulfates, sulfate_model, cases("(Ba,Sr)SO4")[1])
        reactor = ReactorModel(sulfates, sulfate_model, initial; solids, solid_solutions = [phase])
        @test [r.name for r in reactor.reactions] == ["precipitation of Barite", "precipitation of Celestite"]
        @test [(r.phase, r.member) for r in reactor.reactions] == [(1, 1), (1, 2)]
        @test reactor.phase_reactions == [[1, 2]]
        @test_throws ArgumentError SolidSolution(sulfates, solids, "one", ["Barite"], T; k = 1, ions = 2)
        @test_throws ArgumentError SolidSolution(sulfates, solids, "twice", ["Barite", "Barite"], T; k = 1, ions = 2)
        @test_throws ArgumentError SolidSolution(sulfates, solids, "unknown", ["Barite", "Gypsum"], T; k = 1, ions = 2)
        @test_throws ArgumentError SolidSolution(sulfates, solids, "low", members, T; k = 1, ions = 2, omega_critical = 0.5)
        @test_throws ArgumentError ReactorModel(sulfates, sulfate_model, initial; solids,
            solid_solutions = [phase, phase])
    end

    @testset "Lippmann diagram of an ideal binary solid solution" begin
        # At equilibrium between (B,C)A and the solution, with ΣΠ = a_A * (a_B + a_C):
        #   solidus  ΣΠ = K_B x_B + K_C x_C
        #   solutus  1 / ΣΠ = X_B / K_B + X_C / K_C     X_B = a_B / (a_B + a_C)
        for case in cases("(Ba,Sr)SO4")
            initial = start(sulfates, sulfate_model, case)
            @test total_saturation(initial, members) > 1
            duration = 1e5
            simulation = simulate(sulfate_reactor(initial), (0.0, duration))
            final = aqueous_state(simulation, duration)
            x = last.(phase_composition(simulation, "(Ba,Sr)SO4", duration))
            a_B, a_C, a_A = (activity(final, name) for name in ("Ba+2", "Sr+2", "SO4-2"))
            K_B, K_C = (10^logk(sulfates.logk_minerals[i], T) for i in 1:2)
            ΣΠ = a_A * (a_B + a_C)
            @test ΣΠ ≈ K_B * x[1] + K_C * x[2] rtol = 1e-4
            @test 1 / ΣΠ ≈ a_B / (a_B + a_C) / K_B + a_C / (a_B + a_C) / K_C rtol = 1e-4
            @test total_saturation(final, members) ≈ 1 rtol = 1e-4
            @test sum(x) ≈ 1
            @test simulation.element_error < 1e-8
            @test simulation.charge_error < 1e-8
            @test [(e.kind, e.name, e.time) for e in simulation.events] == [(:appearance, "(Ba,Sr)SO4", 0.0)]
        end
    end

    @testset "appearance above the threshold, redissolution" begin
        # Undersaturated solution fed with sodium sulfate: the phase appears when the
        # total saturation reaches the threshold, with the composition of the nucleus.
        recipe = Dict("BaCl2" => 2e-7, "SrCl2" => 1e-3, "Na2SO4" => 2e-5)
        initial = speciate(SpeciationProblem(sulfates, sulfate_model,
            solution_recipe(sulfates; recipe); temperature = T))
        @test total_saturation(initial, members) < 1
        solids = [mineral_solid(sulfates, "Barite"), mineral_solid(sulfates, "Celestite")]
        phase = SolidSolution(sulfates, solids, "(Ba,Sr)SO4", members, T; k = 1e-4, ions = 2,
            omega_critical = 3)
        reactor = ReactorModel(sulfates, sulfate_model, initial; solids, solid_solutions = [phase],
            feeds = [Feed(formula_components(sulfates, "Na2SO4"), 1e-5)])
        duration = 2000.0
        simulation = simulate(reactor, (0.0, duration))
        appearance = only(e for e in simulation.events if e.kind == :appearance)
        @test appearance.name == "(Ba,Sr)SO4"
        @test 0 < appearance.time < duration
        @test total_saturation(aqueous_state(simulation, appearance.time), members) ≈ 3 rtol = 1e-4
        @test phase_amount(simulation, "(Ba,Sr)SO4", appearance.time) == 0
        @test all(isnan, last.(phase_composition(simulation, "(Ba,Sr)SO4", appearance.time / 2)))
        @test phase_amount(simulation, "(Ba,Sr)SO4", duration) > 1e-6
        @test all(>=(0), solid_amounts(simulation, duration))
        @test simulation.element_error < 1e-8
        @test simulation.charge_error < 1e-8

        # A small amount of solid in a dilute solution dissolves completely: the phase
        # disappears as a whole and the balance stays exact.
        dilute = speciate(SpeciationProblem(sulfates, sulfate_model,
            solution_recipe(sulfates; recipe = Dict("NaCl" => 1e-3)); temperature = T))
        reactor = ReactorModel(sulfates, sulfate_model, dilute;
            solids = [mineral_solid(sulfates, "Barite"; amount = 1e-8),
                mineral_solid(sulfates, "Celestite"; amount = 1e-5)],
            solid_solutions = [SolidSolution(sulfates, solids, "(Ba,Sr)SO4", members, T; k = 1e-4, ions = 2)])
        simulation = simulate(reactor, (0.0, 1e5))
        # Sulfate, barium and strontium are absent from the solution at the start: they
        # are released at once by the dissolution.
        @test [(e.kind, e.name) for e in simulation.events] == [(:release, "SO4-2"),
            (:release, "Ba+2"), (:release, "Sr+2"), (:exhaustion, "(Ba,Sr)SO4")]
        @test solid_amounts(simulation, 1e5) == [0.0, 0.0]
        final = aqueous_state(simulation, 1e5)
        # Plus the trace given to a component that is absent at the start (1e-12 mol/kg).
        @test total(final, "Ba") ≈ 1e-8 + 1e-12 rtol = 1e-6
        @test total(final, "Sr") ≈ 1e-5 + 1e-12 rtol = 1e-6
        @test total_saturation(final, members) < 1
        @test simulation.element_error < 1e-8
    end

    @testset "known limit: a new end member in an existing phase depends on the seed" begin
        # A potassium jarosite is present; the solution holds no potassium and is
        # supersaturated with respect to the hydronium end member. This end member is
        # absent from the solid: its fraction starts at about n* / n_tot, and its growth
        # rate, weighted by that fraction, depends on the numerical value of the seed
        # amount n* (100 times the absolute tolerance of the solids). The result is not
        # physical: declare an inherited solid and a new precipitate as two phases.
        jarosites = ["Jarosite(K)", "Jarosite(H)"]
        raw = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+3", "K+"]; minerals = jarosites, solvent = "H2O")
        system, _ = apply_overrides(raw, [(; name = "Jarosite(H)", value = -7.16,
            source = "Gaboreau and Vieillard (2004), anchored on Jarosite(K)", relative_to = "Jarosite(K)")])
        model = activity_model(:bdot, DB, system)
        initial = speciate(SpeciationProblem(system, model,
            solution_recipe(system; recipe = Dict("Fe2(SO4)3" => 0.1, "H2SO4" => 0.005)); temperature = T))
        @test saturation_index(initial, "Jarosite(H)") > 0.5
        function hydronium(abstol)
            solids = [mineral_solid(system, "Jarosite(K)"; amount = 1e-3), mineral_solid(system, "Jarosite(H)")]
            phase = SolidSolution(system, solids, "Jarosite", jarosites, T; k = 1e-5, ions = 6)
            reactor = ReactorModel(system, model, initial; solids, solid_solutions = [phase])
            simulation = simulate(reactor, (0.0, 10.0); abstol, checks = :none)
            return solid_amount(simulation, "Jarosite(H)", 10.0)
        end
        coarse, fine = hydronium(1e-10), hydronium(1e-12)      # n* = 1e-12 and 1e-14 mol
        println(REPORT, "\nHydronium end member formed in an existing potassium jarosite after 10 time units: ",
            round(coarse; sigdigits = 3), " mol with n* = 1e-12 mol, ", round(fine; sigdigits = 3),
            " mol with n* = 1e-14 mol")
        @test coarse > 0 && fine > 0
        # A physical law would give the same amount: the tolerance of the solver is far
        # below these amounts. The ratio is the signature of the limit.
        @test coarse > 1.5 * fine
    end

    @testset "equilibrium of (Ba,Sr)SO4 against PHREEQC" begin
        for case in cases("(Ba,Sr)SO4")
            # Same constants in both codes: those written in the PHREEQC input.
            @test [logk(k, T) for k in sulfates.logk_minerals] ≈ case["log_k"] atol = 1e-9
            initial = start(sulfates, sulfate_model, case)
            duration = 1e5
            simulation = simulate(sulfate_reactor(initial), (0.0, duration))
            final = aqueous_state(simulation, duration)
            @test solid_amounts(simulation, duration) ≈ case["amounts"] rtol = 0.01
            @test phase_amount(simulation, "(Ba,Sr)SO4", duration) ≈ sum(case["amounts"]) rtol = 0.01
            for (element, expected) in zip(case["elements"], case["final"])
                @test total(final, element) ≈ expected rtol = 0.01
            end
            @test [saturation_index(final, m) for m in members] ≈ case["saturation_indices"] atol = 0.005
            @test pH(final) ≈ case["pH"] atol = 0.01
        end
    end

    @testset "equilibrium of a four end member jarosite against PHREEQC" begin
        jarosites = ["Jarosite(K)", "Jarosite(Na)", "Jarosite(H)", "Jarosite(NH4)"]
        raw = ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "Fe+3", "K+", "Na+", "NH4+"];
            minerals = jarosites, solvent = "H2O")
        @test length(cases("Jarosite")) == 2
        anchor = "Gaboreau and Vieillard (2004), anchored on Jarosite(K) of Thermoddem"
        log_k = cases("Jarosite")[1]["log_k"]
        system, _ = apply_overrides(raw, [(; name, value, source = anchor, relative_to = "Jarosite(K)")
                                          for (name, value) in zip(jarosites[2:end], log_k[2:end])])
        model = activity_model(:bdot, DB, system)
        for case in cases("Jarosite")
            @test case["members"] == jarosites
            @test [logk(k, T) for k in system.logk_minerals] ≈ case["log_k"] atol = 1e-9
            initial = start(system, model, case)
            solids = [mineral_solid(system, name) for name in jarosites]
            phase = SolidSolution(system, solids, "Jarosite", jarosites, T; k = 1e-3, ions = 6)
            reactor = ReactorModel(system, model, initial; solids, solid_solutions = [phase])
            duration = 1e7
            simulation = simulate(reactor, (0.0, duration))
            final = aqueous_state(simulation, duration)
            @test solid_amounts(simulation, duration) ≈ case["amounts"] rtol = 0.01
            for (element, expected) in zip(case["elements"], case["final"])
                @test total(final, element) ≈ expected rtol = 0.01
            end
            @test final.water_mass ≈ case["water_mass"] rtol = 1e-4
            @test [saturation_index(final, m) for m in jarosites] ≈ case["saturation_indices"] atol = 0.005
            @test pH(final) ≈ case["pH"] atol = 0.01
            @test total_saturation(final, jarosites) ≈ 1 rtol = 1e-4
            x = last.(phase_composition(simulation, "Jarosite", duration))
            @test x ≈ case["amounts"] ./ sum(case["amounts"]) rtol = 0.01
            @test simulation.element_error < 1e-8
            @test simulation.charge_error < 1e-8
        end
    end
end
