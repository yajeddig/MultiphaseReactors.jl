# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset "ChemicalSystem" begin
    components = ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "K+", "Ca+2"]
    system = ChemicalSystem(DB, components;
        minerals = ["Gypsum", "Jarosite(K)"], gases = ["H2O(g)"])

    @testset "content" begin
        @test species_names(system.components) == components
        @test species_names(system.minerals) == ["Gypsum", "Jarosite(K)"]
        @test species_names(system.gases) == ["H2O(g)"]
        @test system.elements == ["Ca", "Fe", "H", "K", "O", "S"]
        @test "HSO4-" ∈ species_names(system.secondary)
        @test size(system.nu_secondary) == (length(system.secondary), 7)
        @test size(system.nu_minerals) == (2, 7)
        @test length(system.logk_secondary) == length(system.secondary)
        @test charges(system.components) == [0.0, 1.0, -2.0, 2.0, 3.0, 1.0, 2.0]
    end

    @testset "stoichiometry" begin
        row(name) = system.nu_secondary[findfirst(==(name), species_names(system.secondary)), :]
        @test row("HSO4-") == [0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0]
        @test row("OH-") == [1.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        @test row("FeSO4+") == [0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0]
        @test system.nu_minerals[1, :] == [2.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]     # gypsum
        @test system.nu_minerals[2, :] == [6.0, -6.0, 2.0, 0.0, 3.0, 1.0, 0.0]    # K-jarosite
        @test logk(system.logk_minerals[1], 298.15) ≈ -4.6046787 atol = 1e-6
    end

    @testset "element and charge conservation of every reaction" begin
        residuals = balance_residuals(system)
        @test residuals.elements < 1e-10
        @test residuals.charge < 1e-10
        @test check_balances(system) == residuals

        # Largest possible system for these components, then the whole database
        # written with its own primary species.
        everything = ChemicalSystem(DB, [components; "O2"]; minerals = :all, gases = :all)
        @test length(everything.minerals) > 50
        @test check_balances(everything; atol = 1e-8).elements < 1e-8
        primaries = [s.name for s in DB.aqueous if s.class == PRIMARY && s.name != "e-"]
        full = ChemicalSystem(DB, [primaries; "O2"]; minerals = :all, gases = :all,
            redox_reference = String[])
        @test length(full.secondary) > 800
        @test length(full.minerals) > 700
        residuals = check_balances(full; atol = 1e-6)
        @test residuals.elements < 1e-6
        @test residuals.charge < 1e-6

        # A corrupted matrix is detected.
        broken = deepcopy(system)
        broken.nu_secondary[1, 2] += 1.0
        @test_throws ErrorException check_balances(broken)
    end

    @testset "invalid input" begin
        @test_throws ArgumentError ChemicalSystem(DB, String[])
        @test_throws ArgumentError ChemicalSystem(DB, ["H2O", "H2O"])
        @test_throws ArgumentError ChemicalSystem(DB, ["H2O", "Unobtainium+"])
        @test_throws ArgumentError ChemicalSystem(DB, ["H2O", "H+"]; exclude = ["H+"])
        @test_throws ArgumentError ChemicalSystem(DB, ["H2O", "H+"]; minerals = ["Gypsum"])
        @test_throws ArgumentError ChemicalSystem(DB, ["H2O", "H+"]; minerals = ["Nope"])
        @test_throws ArgumentError ChemicalSystem(DB, ["H2O", "H+"]; minerals = :some)
        # A complex that depends only on declared components is not independent.
        @test_throws ArgumentError ChemicalSystem(DB, ["H2O", "H+", "SO4-2", "HSO4-"])
        # A complex that needs two undeclared species cannot replace both.
        @test_throws ArgumentError ChemicalSystem(DB, ["H2O", "H+", "FeSO4"])
    end

    @testset "display" begin
        text = sprint(show, MIME"text/plain"(), system)
        @test occursin("Components (7): H2O, H+", text)
        @test occursin("Minerals (2): Gypsum, Jarosite(K)", text)
        @test occursin("7 components", sprint(show, system))
    end
end
