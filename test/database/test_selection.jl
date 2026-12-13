# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset "Species selection" begin
    components = ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3"]

    @testset "aqueous species" begin
        selected = select_aqueous(DB, components)
        @test issetequal(selected, ["Fe(OH)4-", "Fe2(OH)2+4", "FeHSO4+", "FeHSO4+2",
            "FeO", "FeO+", "FeOH+", "FeOH+2", "FeSO4+", "FeSO4", "HFeO2", "HFeO2-",
            "HSO4-", "OH-"])
        @test isempty(intersect(selected, components))
        # Database order is kept.
        @test issorted([DB.aqueous.index[n] for n in selected])
        @test "HSO4-" ∉ select_aqueous(DB, components; exclude = ["HSO4-"])
        # No sulfate component: no sulfate species.
        @test "HSO4-" ∉ select_aqueous(DB, ["H2O", "H+", "Fe+2"])
    end

    @testset "redox decoupling" begin
        # Without O2, species of other oxidation states of sulfur are out of reach.
        selected = select_aqueous(DB, components)
        @test "HS-" ∉ selected
        @test "O2" ∉ selected
        # With O2 as a component they could be formed, but electron transfers are
        # left out by default.
        with_oxygen = select_aqueous(DB, [components; "O2"])
        @test DB.redox_reference == ["O2"]
        @test DB.electron == "e-"
        @test "HS-" ∉ with_oxygen
        @test "H2" ∉ with_oxygen
        @test issetequal(with_oxygen, selected)
        # They come back one by one, or all together.
        chosen = select_aqueous(DB, [components; "O2"]; redox_equilibrium = ["HS-"])
        @test "HS-" ∈ chosen
        @test "H2" ∉ chosen
        coupled_all = select_aqueous(DB, [components; "O2"]; redox_reference = String[])
        @test "HS-" ∈ coupled_all
        @test "H2" ∈ coupled_all
        # A declared redox component is never replaced by its redox reaction.
        nu, _ = rewrite_reaction(DB, DB.aqueous["FeSO4+"], [components; "O2"])
        @test nu == [0.0, 0.0, 1.0, 0.0, 1.0, 0.0]
        # Fe+3 not declared: its species are written with Fe+2 and O2.
        coupled = ["H2O", "H+", "SO4-2", "Fe+2", "O2"]
        nu, polynomial = rewrite_reaction(DB, DB.aqueous["FeSO4+"], coupled)
        @test nu ≈ [-0.5, 1.0, 1.0, 1.0, 0.25]
        expected = DB.aqueous["FeSO4+"].logk + DB.aqueous["Fe+3"].logk
        @test logk(polynomial, 298.15) ≈ logk(expected, 298.15)
        @test logk(polynomial, 298.15; source = :table) ≈ logk(expected, 298.15) atol = 1e-9
        @test "Fe+3" ∉ select_aqueous(DB, coupled)
        @test "Fe+3" ∈ select_aqueous(DB, coupled; redox_equilibrium = ["Fe+3"])
    end

    @testset "rewrite_reaction" begin
        nu, polynomial = rewrite_reaction(DB, DB.aqueous["HSO4-"], components)
        @test nu == [0.0, 1.0, 1.0, 0.0, 0.0]
        @test polynomial.polynomial == DB.aqueous["HSO4-"].logk
        @test polynomial.table.values == [p.value for p in DB.aqueous["HSO4-"].logk_points]
        @test rewrite_reaction(DB, DB.aqueous["HS-"], components) === nothing
        @test rewrite_reaction(DB, DB.aqueous["K+"], components) === nothing
        @test rewrite_reaction(DB, DB.minerals["Gypsum"], components) === nothing
    end

    @testset "minerals and gases" begin
        system = [components; "K+"; "Ca+2"]
        minerals = select_minerals(DB, system)
        @test "Gypsum" ∈ minerals
        @test "Jarosite(K)" ∈ minerals
        @test "Jarosite(Na)" ∉ minerals
        @test "Pyrite" ∉ minerals          # written with reduced sulfur species
        @test "Pyrite" ∈ select_minerals(DB, [system; "O2"])
        @test select_gases(DB, system) == ["H2O(g)"]
        @test "O2(g)" ∈ select_gases(DB, [system; "O2"])
    end

    @testset "atomic masses" begin
        masses = atomic_masses(DB)
        @test masses["H"] ≈ 1.008 atol = 1e-3
        @test masses["O"] ≈ 15.999 atol = 1e-3
        @test masses["S"] ≈ 32.066 atol = 1e-2
        @test masses["Fe"] ≈ 55.847 atol = 1e-2
        pyrite = DB.minerals["Pyrite"]
        @test sum(n * masses[e] for (e, n) in pyrite.elements) ≈ pyrite.molar_mass atol = 1e-2
    end
end
