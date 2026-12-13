# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

using MultiphaseReactors: cubic_spline, linear_interpolation, spline_second_derivatives

@testset "Interpolation" begin
    x = [0.0, 1.0, 2.5, 4.0, 6.0]

    @testset "cubic spline" begin
        y = [1.0, -2.0, 0.5, 3.0, 2.0]
        # Goes through the nodes.
        for i in eachindex(x)
            @test cubic_spline(x, y, x[i]) ≈ y[i] atol = 1e-12
        end
        # Natural end conditions.
        second = spline_second_derivatives(x, y)
        @test second[1] == 0.0
        @test second[end] == 0.0
        # Reproduces a straight line exactly.
        line = 3.0 .- 0.7 .* x
        @test cubic_spline(x, line, 3.3) ≈ 3.0 - 0.7 * 3.3 atol = 1e-12
        # First and second derivatives are continuous at an interior node.
        h = 1e-5
        slope(t) = (cubic_spline(x, y, t + h) - cubic_spline(x, y, t - h)) / (2h)
        @test slope(2.5 - 2h) ≈ slope(2.5 + 2h) atol = 1e-3
        # Close to a smooth function on a fine grid.
        grid = collect(range(0.0, 3.0; length = 31))
        @test cubic_spline(grid, sin.(grid), 1.234) ≈ sin(1.234) atol = 1e-5
        # No extrapolation.
        @test_throws DomainError cubic_spline(x, y, -0.1)
        @test_throws DomainError cubic_spline(x, y, 6.1)
        @test_throws ArgumentError spline_second_derivatives([0.0, 1.0], [0.0, 1.0])
    end

    @testset "linear" begin
        y = [0.0, 2.0, 5.0, 5.0, 1.0]
        @test linear_interpolation(x, y, 0.5) ≈ 1.0
        @test linear_interpolation(x, y, 2.5) ≈ 5.0
        @test linear_interpolation(x, y, 5.0) ≈ 3.0
        @test_throws DomainError linear_interpolation(x, y, 7.0)
    end

    @testset "Debye-Hueckel parameters of the database" begin
        table = DB.debye_huckel
        @test table.temperatures ≈ [0, 25, 60, 100, 150, 200, 250, 300] .+ 273.15
        # Values of the database at the nodes, with both methods.
        for method in (:spline, :linear)
            a, b, bdot = debye_huckel(table, 298.15; interpolation = method)
            @test a ≈ 0.5095 atol = 1e-12
            @test b ≈ 0.3284 atol = 1e-12
            @test bdot ≈ 0.041 atol = 1e-12
            a, b, bdot = debye_huckel(table, 333.15; interpolation = method)
            @test (a, b, bdot) == (0.545, 0.3343, 0.0438) ||
                  isapprox(collect((a, b, bdot)), [0.545, 0.3343, 0.0438]; atol = 1e-12)
        end
        # Between the nodes the two methods differ slightly (42 degC).
        spline = debye_huckel(table, 315.15; interpolation = :spline)
        linear = debye_huckel(table, 315.15)
        @test linear[1] ≈ 0.5095 + (0.545 - 0.5095) * 17 / 35
        @test 0 < abs(spline[1] - linear[1]) < 2e-3
        @test abs(spline[2] - linear[2]) < 5e-4
        @test abs(spline[3] - linear[3]) < 5e-4
        @test_throws ArgumentError debye_huckel(table, 300.0; interpolation = :cubic)
        @test_throws DomainError debye_huckel(table, 600.0)
    end
end
