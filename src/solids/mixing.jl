# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    MixingModel

Supertype of the mixing models of solid solutions. A model `M <: MixingModel` implements

    ln_activity_coefficient(model::M, x, e, T)

the natural logarithm of the activity coefficient `λ_e` of end member `e` in a solid of
composition `x` (mole fractions) at temperature `T`. The activity of the end member in
the solid is `a_e = x_e * λ_e`.
"""
abstract type MixingModel end

"""
    ln_activity_coefficient(model, x, e, T)

Natural logarithm of the activity coefficient of end member `e` for a
[`MixingModel`](@ref).
"""
function ln_activity_coefficient end

"""
    IdealMixing()

Ideal solid solution: the activity of an end member is its mole fraction.
"""
struct IdealMixing <: MixingModel end

ln_activity_coefficient(::IdealMixing, x::AbstractVector, e::Integer, T::Real) = zero(eltype(x))

"""
    smoothed_composition(amounts, ratios, seed) -> Vector

Composition of a solid solution used by the rate laws:

    x_e = (n_e + seed * x_e_nucleus) / (n_tot + seed)
    x_e_nucleus = (IAP_e / K_e) / sum(IAP_f / K_f)

`amounts` are the amounts of the end members (negative values count as zero), `ratios`
the saturation ratios `IAP_e / K_e` of the pure end members, and `seed` a small amount.
The composition is that of the nucleus while the phase is negligible and tends to the
actual composition once `n_tot` is much larger than `seed`: the mole fractions stay
defined when the phase is absent.
"""
function smoothed_composition(amounts::AbstractVector, ratios::AbstractVector, seed::Real)
    total_ratio = sum(ratios)
    total = seed + zero(promote_type(eltype(amounts), eltype(ratios)))
    for amount in amounts
        total += max(amount, zero(amount))
    end
    count = length(amounts)
    return [(max(amounts[e], zero(amounts[e])) +
             seed * (total_ratio > 0 ? ratios[e] / total_ratio : one(total_ratio) / count)) / total
            for e in 1:count]
end
