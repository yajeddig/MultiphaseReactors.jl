# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

# Interpolation of small tables against temperature.

"""
    spline_second_derivatives(x, y) -> Vector{Float64}

Second derivatives at the nodes of the natural cubic spline through the points
`(x[i], y[i])` (zero curvature at both ends). `x` must be strictly increasing.
"""
function spline_second_derivatives(x::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    n = length(x)
    n == length(y) || throw(DimensionMismatch("x and y must have the same length"))
    n >= 3 || throw(ArgumentError("a cubic spline needs at least 3 points"))
    # Tridiagonal system for the interior nodes, solved by the Thomas algorithm.
    second = zeros(n)
    upper = zeros(n)
    for i in 2:n-1
        left = x[i] - x[i-1]
        right = x[i+1] - x[i]
        ratio = left / (left + right)
        pivot = ratio * upper[i-1] + 2.0
        upper[i] = (ratio - 1.0) / pivot
        slope_change = (y[i+1] - y[i]) / right - (y[i] - y[i-1]) / left
        second[i] = (6.0 * slope_change / (left + right) - ratio * second[i-1]) / pivot
    end
    for i in n-1:-1:2
        second[i] += upper[i] * second[i+1]
    end
    second[1] = 0.0
    second[n] = 0.0
    return second
end

function bracket(x::AbstractVector{<:Real}, t::Real)
    (x[1] <= t <= x[end]) || throw(DomainError(t,
        "value outside the tabulated range [$(x[1]), $(x[end])]"))
    i = searchsortedlast(x, t)
    return min(max(i, 1), length(x) - 1)
end

"""
    cubic_spline(x, y, t[, second])

Value at `t` of the natural cubic spline through `(x[i], y[i])`. `second` can be given
when the second derivatives were computed beforehand. Throws a `DomainError` outside the
tabulated range: there is no extrapolation.
"""
function cubic_spline(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, t::Real,
    second::AbstractVector{<:Real} = spline_second_derivatives(x, y))
    i = bracket(x, t)
    h = x[i+1] - x[i]
    a = (x[i+1] - t) / h
    b = (t - x[i]) / h
    return a * y[i] + b * y[i+1] +
           ((a^3 - a) * second[i] + (b^3 - b) * second[i+1]) * h^2 / 6
end

"""
    linear_interpolation(x, y, t)

Piecewise linear interpolation of the points `(x[i], y[i])` at `t`, without
extrapolation.
"""
function linear_interpolation(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, t::Real)
    i = bracket(x, t)
    f = (t - x[i]) / (x[i+1] - x[i])
    return (1 - f) * y[i] + f * y[i+1]
end

function interpolate(x, y, t::Real, method::Symbol)
    method === :spline && return cubic_spline(x, y, t)
    method === :linear && return linear_interpolation(x, y, t)
    throw(ArgumentError("unknown interpolation \"$method\", expected :spline or :linear"))
end
