# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset "Redox potential" begin
    components = ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3"]
    system = ChemicalSystem(DB, components; solvent = "H2O")
    model = activity_model(:bdot, DB, system)
    couple = RedoxCouple(DB, system, "Fe+3", "Fe+2")
    slope(T) = 8.31446261815324 * T * log(10) / 96485.33212

    @testset "half reaction from the database" begin
        # Fe+3 + e- <=> Fe+2: one electron, no proton and no water.
        @test couple.electrons == 1.0
        names = species_names(aqueous_species(system))
        @test couple.coefficients[findfirst(==("Fe+2"), names)] == 1.0
        @test count(!iszero, couple.coefficients) == 1
        # Standard potential of the couple, about 0.77 V at 25 degC.
        @test standard_potential(couple, 298.15) ≈ 0.770 atol = 0.002
        # log K = log K(Fe+3 dissociation) + log K(O2 dissociation) / 4.
        expected = logk(DB.aqueous["Fe+3"].logk, 298.15) + logk(DB.aqueous["O2"].logk, 298.15) / 4
        @test logk(couple.logk, 298.15) ≈ expected atol = 1e-10
        @test slope(298.15) ≈ 0.05916 atol = 1e-5
        # E0 decreases... or increases with temperature, but stays continuous and close.
        @test abs(standard_potential(couple, 333.15) - standard_potential(couple, 298.15)) < 0.1
    end

    @testset "Nernst equation on activities" begin
        for (ferrous, ferric) in ((0.05, 0.02), (0.001, 0.07), (0.07, 0.0005))
            totals = [0.0, 0.2, 0.1 + ferrous + 1.5 * ferric, ferrous, ferric]
            for T in (298.15, 315.15)
                state = speciate(SpeciationProblem(system, model, totals; water_mass = 1.0,
                    temperature = T))
                ratio = activity(state, "Fe+3") / activity(state, "Fe+2")
                @test Eh(state, couple) ≈ standard_potential(couple, T) + slope(T) * log10(ratio) atol = 1e-12
                @test pe(state, couple) ≈ Eh(state, couple) / slope(T)
            end
        end
        # More ferric iron, higher potential.
        low = speciate(SpeciationProblem(system, model, [0.0, 0.2, 0.2, 0.07, 0.0005]; water_mass = 1.0))
        high = speciate(SpeciationProblem(system, model, [0.0, 0.2, 0.2, 0.001, 0.07]; water_mass = 1.0))
        @test 0.5 < Eh(low, couple) < Eh(high, couple) < 0.9
    end

    @testset "the couple is independent of dissolved oxygen being a component" begin
        with_oxygen = ChemicalSystem(DB, [components; "O2"]; solvent = "H2O")
        other = RedoxCouple(DB, with_oxygen, "Fe+3", "Fe+2")
        @test other.electrons == 1.0
        @test standard_potential(other, 298.15) ≈ standard_potential(couple, 298.15)
    end

    @testset "invalid couples" begin
        @test_throws ArgumentError RedoxCouple(DB, system, "Fe+3", "Cu+")
        @test_throws ArgumentError RedoxCouple(DB, system, "Fe+2", "Fe+3")     # reversed
        @test_throws ArgumentError RedoxCouple(DB, system, "SO4-2", "Fe+2")
    end
end
