# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

all_species(db) = [s for table in (db.aqueous, db.minerals, db.gases) for s in table]

@testset "Thermoddem loader" begin
    @testset "provenance and content" begin
        @test DB.origin == "Thermoddem_MAJ2026"
        @test DB.version == "V1.10"
        @test startswith(DB.created, "2026-07-10")
        @test length(DB.minerals) == 776
        @test length(DB.gases) == 23
        @test count(s -> s.class == REDOX, DB.aqueous) == 84
        @test count(s -> s.class == COMPLEX, DB.aqueous) == 867
        # 125 entries in the file: 39 exact duplicates and 1 pseudo-species.
        @test count(s -> s.class == PRIMARY, DB.aqueous) == 85
        @test [first(p) for p in DB.skipped] == ["Alkalinity"]
        @test allunique(names(DB.aqueous))
        @test_throws ArgumentError load_thermoddem("does/not/exist.xml")
    end

    @testset "species data" begin
        water = DB.aqueous["H2O"]
        @test water.class == PRIMARY
        @test water.charge == 0
        @test water.molar_mass ≈ 18.015
        @test Dict(water.elements) == Dict("H" => 2.0, "O" => 1.0)
        @test isempty(water.reaction)
        @test iszero(water.logk)

        gypsum = DB.minerals["Gypsum"]
        @test gypsum.class == MINERAL
        @test gypsum.formula == "CaSO4:2H2O"
        @test gypsum.molar_mass ≈ 172.172
        @test gypsum.molar_volume ≈ 74.69
        @test Dict(gypsum.reaction) == Dict("Ca+2" => 1.0, "SO4-2" => 1.0, "H2O" => 2.0)
        @test gypsum.enthalpy_formation ≈ -2022946
        @test gypsum.heat_capacity ≈ 186.2
        @test length(gypsum.logk_points) == 8

        electron = DB.aqueous["e-"]
        @test electron.charge == -1
        @test isempty(electron.elements)

        # The same name can designate an aqueous species and a mineral.
        @test DB.aqueous["FeSO4"].class == COMPLEX
        @test DB.minerals["FeSO4"].class == MINERAL
        @test_throws KeyError DB.aqueous["Gypsum"]
        @test !haskey(DB.aqueous, "Alkalinity")
    end

    @testset "dissociation convention" begin
        T = 298.15
        # Aqueous species: formation constants of the file change sign.
        @test logk(DB.aqueous["HSO4-"].logk, T) ≈ -1.98151659 atol = 1e-6
        @test Dict(DB.aqueous["HSO4-"].reaction) == Dict("SO4-2" => 1.0, "H+" => 1.0)
        @test logk(DB.aqueous["OH-"].logk, T) ≈ 14.0023 atol = 1e-3
        @test Dict(DB.aqueous["OH-"].reaction) == Dict("H2O" => 1.0, "H+" => -1.0)
        # Minerals and gases: dissolution constants are kept.
        @test logk(DB.minerals["Gypsum"].logk, T) ≈ -4.6046787 atol = 1e-6
        @test logk(DB.gases["O2(g)"].logk, T) ≈ -2.89917 atol = 1e-4
    end

    @testset "sign of log K" begin
        # Guard against a sign error in the conversion to dissociation reactions,
        # with two constants known from the literature at 25 degC.
        T = 298.15
        # Bisulfate: HSO4- -> H+ + SO4-2, log K = -1.98.
        bisulfate = DB.aqueous["HSO4-"]
        @test Dict(bisulfate.reaction) == Dict("H+" => 1.0, "SO4-2" => 1.0)
        @test logk(bisulfate.logk, T) ≈ -1.98 atol = 0.01
        # Water: H2O -> H+ + OH-, log K = -14.0. The database entry is the hydroxide
        # ion, stored as OH- -> H2O - H+, which is the reverse reaction.
        hydroxide = DB.aqueous["OH-"]
        @test Dict(hydroxide.reaction) == Dict("H2O" => 1.0, "H+" => -1.0)
        log_kw = -logk(hydroxide.logk, T)
        @test log_kw ≈ -14.0 atol = 0.01
        # Same check on a chemical system, where OH- is a secondary species.
        system = ChemicalSystem(DB, ["H2O", "H+", "SO4-2"])
        names = species_names(system.secondary)
        @test logk(system.logk_secondary[findfirst(==("HSO4-"), names)], T) ≈ -1.98 atol = 0.01
        @test -logk(system.logk_secondary[findfirst(==("OH-"), names)], T) ≈ -14.0 atol = 0.01
    end

    @testset "tabulated log K recovered" begin
        # The polynomial of the database goes exactly through at least 5 of the 8
        # tabulated points of each species, always including 0, 25 and 300 degC.
        # At the other temperatures it is a fit: the deviation is bounded here and
        # documented in docs/src/database.md.
        exact_temperatures = (273.15, 298.15, 573.15)
        max_exact = 0.0
        max_other = 0.0
        min_exact_points = 8
        n = 0
        for s in all_species(DB)
            s.class == PRIMARY && continue
            n += 1
            @assert length(s.logk_points) == 8
            exact_points = 0
            for p in s.logk_points
                deviation = abs(logk(s.logk, p.temperature) - p.value)
                exact_points += deviation < 1e-6
                if any(t -> isapprox(t, p.temperature; atol = 1e-9), exact_temperatures)
                    max_exact = max(max_exact, deviation)
                else
                    max_other = max(max_other, deviation)
                end
            end
            min_exact_points = min(min_exact_points, exact_points)
        end
        @test n == 84 + 867 + 776 + 23
        @test max_exact < 1e-6
        @test min_exact_points == 5
        @test max_other < 0.5
    end

    @testset "element and charge balance of every reaction" begin
        worst_element = 0.0
        worst_charge = 0.0
        for s in all_species(DB)
            isempty(s.reaction) && continue
            balance = Dict{String,Float64}(e => -n for (e, n) in s.elements)
            charge = -float(s.charge)
            for (name, nu) in s.reaction
                other = DB.aqueous[name]
                charge += nu * other.charge
                for (e, n) in other.elements
                    balance[e] = get(balance, e, 0.0) + nu * n
                end
            end
            worst_element = max(worst_element, maximum(abs, values(balance)))
            worst_charge = max(worst_charge, abs(charge))
        end
        @test worst_element < 1e-6
        @test worst_charge < 1e-6
    end
end
