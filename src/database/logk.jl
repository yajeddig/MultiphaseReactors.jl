# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    LogKPolynomial(a, b, c, d, e)

Analytic temperature dependence of an equilibrium constant, as stored in Thermoddem:

    log10 K(T) = a + b*T + c/T + d*log10(T) + e/T^2        (T in kelvin)

The expression is linear in its coefficients, so the polynomial of a linear combination
of reactions is the same linear combination of their polynomials. The operators `+`, `-`
and `*` (by a real number) are defined accordingly.
"""
struct LogKPolynomial
    a::Float64
    b::Float64
    c::Float64
    d::Float64
    e::Float64
end

Base.zero(::Type{LogKPolynomial}) = LogKPolynomial(0.0, 0.0, 0.0, 0.0, 0.0)
Base.zero(::LogKPolynomial) = zero(LogKPolynomial)
Base.iszero(p::LogKPolynomial) = p == zero(LogKPolynomial)

Base.:+(p::LogKPolynomial, q::LogKPolynomial) =
    LogKPolynomial(p.a + q.a, p.b + q.b, p.c + q.c, p.d + q.d, p.e + q.e)
Base.:-(p::LogKPolynomial) = LogKPolynomial(-p.a, -p.b, -p.c, -p.d, -p.e)
Base.:-(p::LogKPolynomial, q::LogKPolynomial) = p + (-q)
Base.:*(x::Real, p::LogKPolynomial) =
    LogKPolynomial(x * p.a, x * p.b, x * p.c, x * p.d, x * p.e)
Base.:*(p::LogKPolynomial, x::Real) = x * p

"""
    logk(k, T; source = :polynomial)

Decimal logarithm of an equilibrium constant at temperature `T` (kelvin).

`k` is a [`LogKPolynomial`](@ref), a [`LogKTable`](@ref) or a [`LogK`](@ref). For a
`LogK`, `source` selects the database polynomial (`:polynomial`, the expression used by
PHREEQC) or the cubic spline through the tabulated values (`:table`).

`T` can be any real number type, which keeps the function compatible with automatic
differentiation.
"""
logk(p::LogKPolynomial, T::Real) = p.a + p.b * T + p.c / T + p.d * log10(T) + p.e / T^2

"""
    LogKPoint

Tabulated value of `log10 K` in the database: `temperature` in kelvin, `pressure` in bar.
"""
struct LogKPoint
    temperature::Float64
    pressure::Float64
    value::Float64
end

"""
    LogKTable(temperatures, values)

Values of `log10 K` tabulated against temperature (kelvin). [`logk`](@ref) interpolates
them with a natural cubic spline, without extrapolation.

Like [`LogKPolynomial`](@ref), tables on the same temperature grid can be added and
multiplied by a number. An empty table stands for a constant equal to zero.
"""
struct LogKTable
    temperatures::Vector{Float64}
    values::Vector{Float64}
end

LogKTable(points::Vector{LogKPoint}) =
    LogKTable([p.temperature for p in points], [p.value for p in points])

Base.zero(::Type{LogKTable}) = LogKTable(Float64[], Float64[])
Base.zero(::LogKTable) = zero(LogKTable)
Base.iszero(t::LogKTable) = all(iszero, t.values)
Base.:(==)(s::LogKTable, t::LogKTable) =
    s.temperatures == t.temperatures && s.values == t.values

function Base.:+(s::LogKTable, t::LogKTable)
    isempty(s.values) && return t
    isempty(t.values) && return s
    s.temperatures == t.temperatures ||
        throw(ArgumentError("log K tables on different temperature grids"))
    return LogKTable(s.temperatures, s.values + t.values)
end
Base.:-(t::LogKTable) = LogKTable(t.temperatures, -t.values)
Base.:-(s::LogKTable, t::LogKTable) = s + (-t)
Base.:*(x::Real, t::LogKTable) = LogKTable(t.temperatures, x * t.values)
Base.:*(t::LogKTable, x::Real) = x * t

logk(t::LogKTable, T::Real) =
    isempty(t.values) ? zero(T) : cubic_spline(t.temperatures, t.values, T)

"""
    LogK(polynomial, table)

Equilibrium constant of a reaction with its two descriptions in the database: the
analytic [`LogKPolynomial`](@ref) and the tabulated values ([`LogKTable`](@ref)).
Evaluate it with [`logk`](@ref). Linear combinations (`+`, `-`, `*` by a number) follow
those of the reactions.
"""
struct LogK
    polynomial::LogKPolynomial
    table::LogKTable
end

Base.zero(::Type{LogK}) = LogK(zero(LogKPolynomial), zero(LogKTable))
Base.zero(::LogK) = zero(LogK)
Base.iszero(k::LogK) = iszero(k.polynomial) && iszero(k.table)
Base.:(==)(j::LogK, k::LogK) = j.polynomial == k.polynomial && j.table == k.table
Base.:+(j::LogK, k::LogK) = LogK(j.polynomial + k.polynomial, j.table + k.table)
Base.:-(k::LogK) = LogK(-k.polynomial, -k.table)
Base.:-(j::LogK, k::LogK) = j + (-k)
Base.:*(x::Real, k::LogK) = LogK(x * k.polynomial, x * k.table)
Base.:*(k::LogK, x::Real) = x * k

function logk(k::LogK, T::Real; source::Symbol = :polynomial)
    source === :polynomial && return logk(k.polynomial, T)
    source === :table && return logk(k.table, T)
    throw(ArgumentError("unknown log K source \"$source\", expected :polynomial or :table"))
end
