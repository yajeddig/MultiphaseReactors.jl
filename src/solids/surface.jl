# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    SurfaceModel

Supertype of the reactive surface models of a solid.

A *geometric* model describes shrinking particles by the thickness `Δl` consumed at
their surface, the same for all particles. It implements

    relative_volume(model, Δl)    volume left, per unit of initial volume
    relative_area(model, Δl)      surface, per unit of initial volume (1/m)
    max_thickness(model)          thickness at which the solid is exhausted
    thickness(model, v)           inverse of relative_volume

with `relative_area == -d(relative_volume)/dΔl` exactly. The amount of solid is the
state variable; the thickness is deduced from it, then gives the surface.
"""
abstract type SurfaceModel end

"""
    NoSurface()

Solid without reactive surface model (precipitates). Its amount is a state variable.
"""
struct NoSurface <: SurfaceModel end

"""
    ConstantSurface(specific_area)

Constant reactive surface, `specific_area` in m2 per mole of solid initially present.
Not geometric: the amount of solid is a state variable.
"""
struct ConstantSurface <: SurfaceModel
    specific_area::Float64
end

"""
    MonoSize(diameter)

Spheres of a single initial `diameter` (m). In terms of the amount of solid this is
`A = A0 * (n / n0)^(2/3)`.
"""
struct MonoSize <: SurfaceModel
    diameter::Float64
    function MonoSize(diameter::Real)
        diameter > 0 || throw(ArgumentError("the particle diameter must be positive"))
        return new(Float64(diameter))
    end
end

"""
    SizeDistribution(diameters, fractions)

Spheres of several initial `diameters` (m), with the volume `fractions` of each class
(normalised to one). All particles lose the same thickness; a class disappears when the
thickness reaches its radius.
"""
struct SizeDistribution <: SurfaceModel
    diameters::Vector{Float64}
    fractions::Vector{Float64}
    function SizeDistribution(diameters::AbstractVector{<:Real}, fractions::AbstractVector{<:Real})
        length(diameters) == length(fractions) && !isempty(diameters) || throw(ArgumentError(
            "one volume fraction per particle diameter is required"))
        all(>(0), diameters) && all(>=(0), fractions) && sum(fractions) > 0 ||
            throw(ArgumentError("diameters must be positive and fractions non-negative"))
        return new(Float64.(diameters), Float64.(fractions) ./ sum(fractions))
    end
end

is_geometric(::SurfaceModel) = false
is_geometric(::MonoSize) = true
is_geometric(::SizeDistribution) = true

# Fraction of the diameter left for a sphere of diameter `d`, zero once consumed.
remaining(d::Real, thickness::Real) = max(1 - 2 * thickness / d, zero(thickness))

"""
    relative_volume(model, thickness)

Volume of solid left, per unit of initial volume, when `thickness` (m) is consumed.
"""
relative_volume(model::MonoSize, thickness::Real) = remaining(model.diameter, thickness)^3
relative_volume(model::SizeDistribution, thickness::Real) =
    sum(f * remaining(d, thickness)^3 for (d, f) in zip(model.diameters, model.fractions))

"""
    relative_area(model, thickness)

Surface of the solid per unit of initial volume (1/m), equal to
`-d(relative_volume)/d(thickness)`.
"""
relative_area(model::MonoSize, thickness::Real) =
    6 / model.diameter * remaining(model.diameter, thickness)^2
relative_area(model::SizeDistribution, thickness::Real) =
    sum(f * 6 / d * remaining(d, thickness)^2 for (d, f) in zip(model.diameters, model.fractions))

"""
    max_thickness(model)

Consumed thickness (m) at which a geometric solid is exhausted: the largest radius.
"""
max_thickness(model::MonoSize) = model.diameter / 2
max_thickness(model::SizeDistribution) = maximum(model.diameters) / 2

"""
    thickness(model, volume)

Thickness consumed (m) for a relative `volume` left, the inverse of
[`relative_volume`](@ref): analytical for spheres of one size, by bisection for a size
distribution. Outside `(0, 1)` the result is clamped. Derivatives with respect to
`volume` follow from the implicit function theorem, `dΔl/dv = -1 / relative_area`.
"""
function thickness(model::MonoSize, volume::Real)
    volume <= 0 && return model.diameter / 2 + zero(volume)
    volume >= 1 && return zero(volume)
    return model.diameter / 2 * (1 - cbrt(volume))
end

function thickness(model::SizeDistribution, volume::Real)
    limit = max_thickness(model)
    target = ForwardDiff.value(volume)
    target <= 0 && return limit + zero(volume)
    target >= 1 && return zero(volume)
    low, high = 0.0, limit
    for _ in 1:80
        middle = (low + high) / 2
        relative_volume(model, middle) > target ? (low = middle) : (high = middle)
    end
    solution = (low + high) / 2
    # One Newton step carries the derivative information of `volume`.
    return solution + (relative_volume(model, solution) - volume) / relative_area(model, solution)
end


"""
    RoughSurface(model, roughness)

Geometric surface model whose area is multiplied by a `roughness` factor: the ratio of
the reactive (or BET) surface to the surface of smooth particles of the same size. The
particles shrink as those of `model`; only the area seen by the rate laws changes.
Dissolution rate constants are often reported per unit of BET surface, which is commonly
one to two orders of magnitude above the geometric one.
"""
struct RoughSurface{S<:SurfaceModel} <: SurfaceModel
    model::S
    roughness::Float64
    function RoughSurface(model::S, roughness::Real) where {S<:SurfaceModel}
        is_geometric(model) || throw(ArgumentError("a roughness applies to a geometric surface model"))
        roughness > 0 || throw(ArgumentError("the roughness must be positive"))
        return new{S}(model, Float64(roughness))
    end
end

is_geometric(::RoughSurface) = true
relative_volume(surface::RoughSurface, thickness::Real) = relative_volume(surface.model, thickness)
relative_area(surface::RoughSurface, thickness::Real) = surface.roughness * relative_area(surface.model, thickness)
max_thickness(surface::RoughSurface) = max_thickness(surface.model)
thickness(surface::RoughSurface, volume::Real) = thickness(surface.model, volume)
