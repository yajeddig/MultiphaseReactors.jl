# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

using Random: MersenneTwister

@testset verbose = true "Reconciliation of a mineralogy with a chemical analysis" begin
    @testset "least squares with positive unknowns" begin
        solve = MultiphaseReactors.nonnegative_least_squares
        A = [1.0 0.0; 0.0 1.0; 1.0 1.0]
        @test solve(A, [1.0, 2.0, 3.0]) ≈ [1.0, 2.0]
        # The unconstrained solution has a negative unknown: it is set to zero.
        @test A \ [1.0, -2.0, 0.0] ≈ [4 / 3, -5 / 3]
        constrained = solve(A, [1.0, -2.0, 0.0])
        @test constrained ≈ [0.5, 0.0]
        @test all(>=(0), solve(randn(MersenneTwister(1), 8, 5), randn(MersenneTwister(2), 8)))
    end

    @testset "masses from the analysis" begin
        # Three minerals of 20, 50 and 10 g/kg; the mineralogy gives them 20 % off, the
        # analysis is exact and precise: the masses come back to the truth.
        minerals = ["pyrite", "jarosite", "gypsum"]
        elements = ["Fe", "S_sulfide", "S_sulfate", "Ca"]
        composition = [0.4655 0.3345 0.0; 0.5345 0.0 0.0; 0.0 0.1281 0.1862; 0.0 0.0 0.2328]
        truth = [20.0, 50.0, 10.0]
        measured = composition * truth
        result = reconcile_mineralogy(minerals, composition, [24.0, 40.0, 12.0], elements, measured,
            1e-3 .* measured)
        @test result.mass ≈ truth rtol = 1e-3
        @test result.deviation ≈ truth ./ [24.0, 40.0, 12.0] .- 1 rtol = 1e-2
        @test maximum(abs, result.residual) < 0.5
        @test result.prior_computed ≈ composition * [24.0, 40.0, 12.0]
        # With an imprecise analysis the masses given are kept.
        loose = reconcile_mineralogy(minerals, composition, [24.0, 40.0, 12.0], elements, measured, 100 .* measured)
        @test loose.mass ≈ [24.0, 40.0, 12.0] rtol = 1e-3
        # A mineral without prior is set by the analysis alone; a mineral that the analysis
        # does not want ends at zero.
        free = reconcile_mineralogy(minerals, composition, [NaN, 40.0, 12.0], elements, measured, 0.05 .* measured)
        @test free.mass[1] ≈ 20.0 rtol = 2e-2
        @test isnan(free.deviation[1])
        absent = reconcile_mineralogy(["pyrite", "ghost"], [0.5 0.1; 0.5 0.9], [NaN, NaN],
            ["Fe", "S"], [10.0, 5.0], [0.1, 0.1])
        @test absent.mass[2] == 0 && absent.mass[1] > 0
        @test occursin("reconciled", sprint(show, MIME"text/plain"(), result))
        @test_throws DimensionMismatch reconcile_mineralogy(minerals, composition[:, 1:2], [1.0, 1.0, 1.0],
            elements, measured, measured)
        @test_throws ArgumentError reconcile_mineralogy(minerals, composition, [-1.0, 1.0, 1.0], elements, measured, measured)
        @test_throws ArgumentError reconcile_mineralogy(minerals, composition, [1.0, 1.0, 1.0], elements, measured, 0 .* measured)
    end

    @testset "from a file" begin
        directory = mktempdir()
        database = joinpath(pkgdir(MultiphaseReactors), "data", "thermoddem", "xml_thermoddem_lvl2_no-org_10jul26.xml")
        text = """
            database: $database
            prior_relative_sd: 0.3
            analysis:
              Fe: {value: 26.04, sd_relative: 0.001}
              S_sulfide: {value: 10.69, sd_relative: 0.001}
              S_sulfate: {value: 8.27, sd: 0.01}
              Ca: {value: 2.328, sd_relative: 0.001}
            minerals:
              - {name: Pyrite, prior: 24.0, formula: {Fe: 1, S: 2}, rename: {S: S_sulfide}}
              - {name: Jarosite, prior: 40.0, formula: {K: 1, Fe: 3, S: 2, O: 14, H: 6}, rename: {S: S_sulfate}}
              - {name: Gypsum, prior: 12.0, composition: {Ca: 0.2328, S_sulfate: 0.1862}}
              - {name: Elemental sulfur, formula: {S: 1}, rename: {S: S_elemental}}
            """
        file = joinpath(directory, "mineralogy.yaml")
        write(file, text)
        result = reconcile_mineralogy(file)
        @test result.minerals == ["Pyrite", "Jarosite", "Gypsum", "Elemental sulfur"]
        @test result.elements == ["Ca", "Fe", "S_sulfate", "S_sulfide"]
        @test result.mass[1:3] ≈ [20.0, 50.0, 10.0] rtol = 5e-3
        @test result.mass[4] == 0                         # nothing analysed sets it
        @test isnan(result.prior[4]) && result.prior_sd == 0.3
        # A floor on the uncertainty of the equations, combined with the analytical one.
        @test result.sd[2] ≈ 0.001 * 26.04
        write(file, replace(text, "prior_relative_sd: 0.3" => "prior_relative_sd: 0.3\ncomposition_relative_sd: 0.05"))
        floored = reconcile_mineralogy(file)
        @test floored.sd[2] ≈ hypot(0.001, 0.05) * 26.04 && floored.sd[3] ≈ hypot(0.01, 0.05 * 8.27)
        @test abs(floored.mass[1] - 20.0) > abs(result.mass[1] - 20.0)      # the prior weighs more
        write(file, text)
        strict = reconcile_mineralogy(file; exclude = ["Elemental sulfur"])
        @test strict.minerals == ["Pyrite", "Jarosite", "Gypsum"] && strict.mass ≈ result.mass[1:3]
        broken(old, new) = (write(file, replace(text, old => new)); reconcile_mineralogy(file))
        @test_throws ArgumentError reconcile_mineralogy(file; exclude = ["Quartz"])
        @test_throws ArgumentError broken("formula: {Fe: 1, S: 2}", "formula: {Fe: 1, Xx: 2}")
        @test_throws ArgumentError broken("composition: {Ca: 0.2328, S_sulfate: 0.1862}", "composition: {Ca: 0.9, S_sulfate: 0.5}")
        @test_throws ArgumentError broken("sd: 0.01", "sd: 0.01, sd_relative: 0.1")
        @test_throws ArgumentError broken("prior: 12.0, composition", "prior: 12.0, formula: {Ca: 1}, composition")
        @test_throws ArgumentError broken("prior_relative_sd", "prior_sd")
    end

    @testset "tailings of Mäkinen et al. (2020)" begin
        file = joinpath(pkgdir(MultiphaseReactors), "data", "experiments", "makinen2020", "mineralogy.yaml")
        if isfile(file)
            result = reconcile_mineralogy(file)
            mass(name) = result.mass[findfirst(==(name), result.minerals)]
            # Every analysed element closes; the pyrite hardly moves, the sphalerite is
            # raised to hold the zinc analysed, and the copper is in the free sulfide.
            @test maximum(abs, result.residual) < 1.5
            @test mass("Pyrite") ≈ 675.0 rtol = 0.05
            @test 1.2 < mass("Sphalerite") / 49.0 < 1.45
            @test mass("Unreported copper sulfide") > 4.0
            # Without the free sulfide the copper does not close.
            strict = reconcile_mineralogy(file; exclude = ["Unreported copper sulfide"])
            @test strict.residual[findfirst(==("Cu"), strict.elements)] < -5
        end
    end
end
