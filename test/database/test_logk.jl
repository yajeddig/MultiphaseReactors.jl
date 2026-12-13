# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

@testset "LogKPolynomial" begin
    p = LogKPolynomial(1.0, 2.0e-3, -300.0, 4.0, 5.0e4)
    q = LogKPolynomial(-0.5, 1.0e-3, 100.0, -1.0, 0.0)
    T = 310.0

    @test logk(p, T) ≈ 1.0 + 2.0e-3 * T - 300.0 / T + 4.0 * log10(T) + 5.0e4 / T^2
    @test logk(zero(LogKPolynomial), T) == 0.0
    @test iszero(zero(p))

    # Linear combinations of reactions are linear combinations of polynomials.
    @test logk(p + q, T) ≈ logk(p, T) + logk(q, T)
    @test logk(p - q, T) ≈ logk(p, T) - logk(q, T)
    @test logk(-p, T) ≈ -logk(p, T)
    @test logk(2.5 * p, T) ≈ 2.5 * logk(p, T)
    @test p * 2.5 == 2.5 * p

    # The evaluation keeps the number type of the temperature.
    @test logk(p, 310.0f0) isa Float64
    @test logk(p, big"310.0") isa BigFloat
    @test @inferred(logk(p, T)) isa Float64
end

@testset "LogKTable and LogK" begin
    hydroxide = DB.aqueous["OH-"]
    table = LogKTable(hydroxide.logk_points)
    constant = LogK(hydroxide)

    # The spline goes through the tabulated values, the polynomial only through some.
    for p in hydroxide.logk_points
        @test logk(table, p.temperature) ≈ p.value atol = 1e-12
        @test logk(constant, p.temperature; source = :table) ≈ p.value atol = 1e-12
    end
    T = 333.15
    @test logk(constant, T) == logk(hydroxide.logk, T)
    @test logk(constant, T; source = :polynomial) == logk(hydroxide.logk, T)
    @test abs(logk(constant, T) - logk(constant, T; source = :table)) > 1e-3
    @test_throws ArgumentError logk(constant, T; source = :other)
    @test_throws DomainError logk(table, 700.0)

    # Linear combinations, as for the polynomials.
    other = LogK(DB.aqueous["HSO4-"])
    combined = 2.0 * constant - other
    for source in (:polynomial, :table)
        @test logk(combined, T; source) ≈
              2 * logk(constant, T; source) - logk(other, T; source)
    end
    @test iszero(zero(LogK))
    @test constant + zero(LogK) == constant
    @test logk(zero(LogK), T; source = :table) == 0.0
    @test constant * 2.0 == 2.0 * constant
    @test_throws ArgumentError table + LogKTable([300.0, 310.0, 320.0], [1.0, 2.0, 3.0])
end
