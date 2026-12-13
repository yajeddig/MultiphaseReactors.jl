# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset "Initial solution" begin
    components = ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "NH4+", "Ca+2"]
    system = ChemicalSystem(DB, components; solvent = "H2O")
    model = activity_model(:bdot, DB, system)

    @testset "formula parser" begin
        @test parse_formula("H2SO4") == ["H" => 2.0, "O" => 4.0, "S" => 1.0]
        @test parse_formula("Fe2(SO4)3") == ["Fe" => 2.0, "O" => 12.0, "S" => 3.0]
        @test parse_formula("(NH4)2SO4") == ["H" => 8.0, "N" => 2.0, "O" => 4.0, "S" => 1.0]
        @test parse_formula("CaSO4:2H2O") == ["Ca" => 1.0, "H" => 4.0, "O" => 6.0, "S" => 1.0]
        @test parse_formula("Fe0.985Co0.015S2") == ["Co" => 0.015, "Fe" => 0.985, "S" => 2.0]
        @test parse_formula("KFe3(SO4)2(OH)6") ==
              ["Fe" => 3.0, "H" => 6.0, "K" => 1.0, "O" => 14.0, "S" => 2.0]
        @test_throws ArgumentError parse_formula("")
        @test_throws ArgumentError parse_formula("SO4-2")
        @test_throws ArgumentError parse_formula("Fe2(SO4")
        @test_throws ArgumentError parse_formula("fe")
    end

    @testset "decomposition of a compound into components" begin
        #                                      H2O  H+   SO4  Fe2  Fe3  K    NH4  Ca
        @test formula_components(system, "H2SO4") == [0.0, 2.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        # The charge balance tells ferrous from ferric iron.
        @test formula_components(system, "FeSO4") == [0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0]
        @test formula_components(system, "Fe2(SO4)3") == [0.0, 0.0, 3.0, 0.0, 2.0, 0.0, 0.0, 0.0]
        @test formula_components(system, "(NH4)2SO4") == [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 2.0, 0.0]
        @test formula_components(system, "KOH") == [1.0, -1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0]
        @test formula_components(system, "CaSO4:2H2O") == [2.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0]
        @test formula_components(system, "NH3") == [0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0]
        @test_throws ArgumentError formula_components(system, "NaCl")      # elements absent
        # With two oxidation states of iron as components, a sulfide decomposes through
        # a redox reaction: FeS2 + 14 Fe+3 + 8 H2O -> 15 Fe+2 + 2 SO4-2 + 16 H+.
        @test formula_components(system, "FeS2") == [-8.0, 16.0, 2.0, 15.0, -14.0, 0.0, 0.0, 0.0]
        # Every decomposition is neutral.
        for formula in ("H2SO4", "FeSO4", "Fe2(SO4)3", "KOH", "(NH4)2SO4")
            @test abs(total_charge(system, formula_components(system, formula))) < 1e-12
        end
    end

    @testset "totals and electroneutrality" begin
        neutral = solution_recipe(system; totals = Dict("H+" => 0.2, "SO4-2" => 0.15,
            "Fe+2" => 0.05))
        @test neutral.totals == [0.0, 0.2, 0.15, 0.05, 0.0, 0.0, 0.0, 0.0]
        @test neutral.water_mass == 1.0
        @test isnan(neutral.target_pH)
        # Charged totals are refused...
        @test_throws ArgumentError solution_recipe(system;
            totals = Dict("H+" => 0.2, "SO4-2" => 0.15, "Fe+2" => 0.06))
        # ...unless a component is named to restore neutrality.
        balanced = solution_recipe(system; charge_balance = "SO4-2",
            totals = Dict("H+" => 0.2, "SO4-2" => 0.15, "Fe+2" => 0.06))
        @test balanced.totals[3] ≈ 0.16
        @test abs(total_charge(system, balanced.totals)) < 1e-12
        @test_throws ArgumentError solution_recipe(system; charge_balance = "H2O",
            totals = Dict("H+" => 0.2, "SO4-2" => 0.15, "Fe+2" => 0.06))
        @test_throws ArgumentError solution_recipe(system; totals = Dict("Cl-" => 0.1))
        @test_throws ArgumentError solution_recipe(system; totals = Dict("H2O" => 55.5))
        @test_throws ArgumentError solution_recipe(system; water_mass = 0.0)
    end

    @testset "recipe of compounds" begin
        recipe = solution_recipe(system; water_mass = 2.0,
            recipe = Dict("H2SO4" => 0.1, "FeSO4" => 0.05, "Fe2(SO4)3" => 0.01))
        @test recipe.totals ≈ [0.0, 0.2, 0.18, 0.05, 0.02, 0.0, 0.0, 0.0]
        state = speciate(SpeciationProblem(system, model, recipe))
        @test state.water_mass == 2.0
        @test state.totals[2:end] ≈ 2.0 .* recipe.totals[2:end]
        @test abs(charge_imbalance(state)) < 1e-10
        # Same solution from totals per component.
        same = speciate(SpeciationProblem(system, model, solution_recipe(system; water_mass = 2.0,
            totals = Dict("H+" => 0.2, "SO4-2" => 0.18, "Fe+2" => 0.05, "Fe+3" => 0.02))))
        @test same.molalities ≈ state.molalities rtol = 1e-10
    end

    @testset "pH reached with a neutral reagent" begin
        base = Dict("FeSO4" => 0.05, "Fe2(SO4)3" => 0.01)
        acid = solution_recipe(system; recipe = base, pH = 1.5, adjust_with = "H2SO4")
        @test acid.reagent == formula_components(system, "H2SO4")
        @test acid.reagent_name == "H2SO4"
        for T in (298.15, 315.15)
            state = speciate(SpeciationProblem(system, model, acid; temperature = T))
            @test pH(state) ≈ 1.5 atol = 1e-9
            @test state.reagent_added > 0
            # The reagent is neutral: the solution stays neutral and the balances close.
            @test abs(charge_imbalance(state)) < 1e-10
            @test state.totals[3] ≈ 0.08 + state.reagent_added rtol = 1e-10
            @test state.totals[2] ≈ 2 * state.reagent_added rtol = 1e-10
            # Speciation of the resulting totals gives the same pH.
            check = speciate(SpeciationProblem(system, model, state.totals; temperature = T))
            @test pH(check) ≈ 1.5 atol = 1e-8
        end
        # A base raises the pH of an acid solution.
        raised = speciate(SpeciationProblem(system, model, solution_recipe(system;
            recipe = Dict("H2SO4" => 0.05), pH = 3.0, adjust_with = "KOH")))
        @test pH(raised) ≈ 3.0 atol = 1e-9
        @test 0.09 < raised.reagent_added < 0.1
        @test molality(raised, "K+") > 0.08
        # An acid cannot raise the pH.
        @test_throws ArgumentError speciate(SpeciationProblem(system, model, solution_recipe(
            system; recipe = Dict("H2SO4" => 0.05), pH = 3.0, adjust_with = "H2SO4")))
        # A reagent is required, and it must be a neutral compound.
        @test_throws ArgumentError solution_recipe(system; recipe = base, pH = 1.5)
        @test_throws ArgumentError solution_recipe(system; recipe = base, adjust_with = "H2SO4")
        @test_throws ArgumentError solution_recipe(system; recipe = base, pH = 1.5,
            adjust_with = "SO4-2")
    end
end
