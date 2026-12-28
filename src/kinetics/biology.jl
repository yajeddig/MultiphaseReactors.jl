# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    MonodPirt(substrate, inhibitor; mu_max, half_saturation, yield, inhibition = Inf,
              maintenance = 0, decay = 0, oxygen = Inf, oxygen_half_saturation = 0,
              activation_energy = 0, reference_temperature = 298.15)

Growth of a biomass on a dissolved substrate (Monod, 1949,
doi 10.1146/annurev.mi.03.100149.002103), with inhibition by a product, limitation by
dissolved oxygen, and the substrate uptake of Pirt (1965, doi 10.1098/rspb.1965.0069;
growth and maintenance), the maintenance being limited by the substrate:

    μ = μ_max(T) * S / (K_s + S * (1 + P / K_i)) * C_O2 / (K_O2 + C_O2)
    q = μ / Y + m_s * S / (K_s + S)     substrate consumed per unit of biomass and of time
    dX/dt = (μ - k_d) * X

The maintenance of Pirt is a constant `m_s`: a consumption that goes on at the same rate
when no substrate is left. It is multiplied here by the saturation of the substrate, with
the half-saturation of the growth: `m_s` well above `K_s`, and nothing without substrate.

- `substrate`, `inhibitor`: indices of the components whose totals make `S` and `P`, in
  mol per kg of water (nominal concentrations: all the species of each component).
- `mu_max` (1/time), with an Arrhenius dependence if `activation_energy` is given.
- `half_saturation` `K_s` and `inhibition` `K_i` (mol/kg); `Inf` removes the inhibition.
- `yield` `Y`: biomass formed per mole of substrate; `maintenance` `m_s`: mol of substrate
  per unit of biomass and of time; `decay` `k_d` (1/time).
- `oxygen`: dissolved oxygen (mol/kg), imposed, and `oxygen_half_saturation` `K_O2`. With
  `K_O2 = 0` the oxygen does not limit the growth.

The unit of the biomass is free (cells, grams): it only has to be the same in `yield`,
`maintenance` and in the amount of biomass.
"""
struct MonodPirt
    substrate::Vector{Int}
    inhibitor::Vector{Int}
    mu_max::Float64
    activation_energy::Float64
    reference_temperature::Float64
    half_saturation::Float64
    inhibition::Float64
    yield::Float64
    maintenance::Float64
    decay::Float64
    oxygen::Float64
    oxygen_half_saturation::Float64
end

function MonodPirt(substrate::AbstractVector{<:Integer}, inhibitor::AbstractVector{<:Integer} = Int[];
    mu_max::Real, half_saturation::Real, yield::Real, inhibition::Real = Inf,
    maintenance::Real = 0.0, decay::Real = 0.0, oxygen::Real = Inf,
    oxygen_half_saturation::Real = 0.0, activation_energy::Real = 0.0,
    reference_temperature::Real = 298.15)
    (mu_max >= 0 && half_saturation > 0 && yield > 0 && inhibition > 0) || throw(ArgumentError(
        "Monod law: mu_max must not be negative; half_saturation, yield and inhibition must be positive"))
    (maintenance >= 0 && decay >= 0 && oxygen >= 0 && oxygen_half_saturation >= 0) ||
        throw(ArgumentError("Monod law: maintenance, decay and oxygen terms must not be negative"))
    isempty(substrate) && throw(ArgumentError("Monod law: no substrate"))
    isfinite(inhibition) && isempty(inhibitor) && throw(ArgumentError(
        "Monod law: an inhibition constant needs an inhibitor"))
    return MonodPirt(collect(Int, substrate), collect(Int, inhibitor), mu_max, activation_energy,
        reference_temperature, half_saturation, inhibition, yield, maintenance, decay, oxygen,
        oxygen_half_saturation)
end

# Nominal concentration (mol/kg of water) of a group of components; zero below zero.
function nominal_concentration(context::RateContext, components::Vector{Int})
    total = zero(context.water_mass)
    for c in components
        total += context.totals[c]
    end
    return max(total, zero(total)) / context.water_mass
end

"""
    specific_growth_rate(kinetics::MonodPirt, context) -> μ

Specific growth rate (1/time) of a [`MonodPirt`](@ref) kinetics in the solution described
by a [`RateContext`](@ref).
"""
function specific_growth_rate(kinetics::MonodPirt, context::RateContext)
    substrate = nominal_concentration(context, kinetics.substrate)
    crowding = isfinite(kinetics.inhibition) ?
               1 + nominal_concentration(context, kinetics.inhibitor) / kinetics.inhibition : one(substrate)
    aeration = kinetics.oxygen_half_saturation == 0 ? 1.0 :
               kinetics.oxygen / (kinetics.oxygen_half_saturation + kinetics.oxygen)
    mu_max = arrhenius(kinetics.mu_max, kinetics.activation_energy,
        kinetics.reference_temperature, context.temperature)
    return mu_max * substrate / (kinetics.half_saturation + substrate * crowding) * aeration
end

"""
    BiomassProfile(times, values)

Imposed amount of biomass in time, interpolated linearly between the points and constant
outside: the variant where the biomass is not a state of the model.
"""
struct BiomassProfile
    times::Vector{Float64}
    values::Vector{Float64}
    function BiomassProfile(times::AbstractVector{<:Real}, values::AbstractVector{<:Real})
        (length(times) == length(values) && !isempty(times) && issorted(times; lt = <=)) ||
            throw(ArgumentError("a biomass profile needs one value per time, with increasing times"))
        all(>=(0), values) || throw(ArgumentError("a biomass profile cannot be negative"))
        return new(Float64.(times), Float64.(values))
    end
end

function (profile::BiomassProfile)(t::Real)
    times, values = profile.times, profile.values
    t <= first(times) && return first(values)
    t >= last(times) && return last(values)
    i = searchsortedlast(times, t)
    return values[i] + (values[i+1] - values[i]) * (t - times[i]) / (times[i+1] - times[i])
end

biomass_amount(index::Int, context::RateContext) = max(context.solids[index], zero(context.solids[index]))
biomass_amount(profile::BiomassProfile, context::RateContext) = profile(ForwardDiff.value(context.time))

"""
    maintenance_uptake(kinetics::MonodPirt, context) -> Real

Substrate consumed for the maintenance, per unit of biomass and of time, in the solution
described by a [`RateContext`](@ref): `m_s * S / (K_s + S)`.
"""
function maintenance_uptake(kinetics::MonodPirt, context::RateContext)
    substrate = nominal_concentration(context, kinetics.substrate)
    return kinetics.maintenance * substrate / (kinetics.half_saturation + substrate)
end

"""
    BioOxidationRate(kinetics, biomass)

Rate (mol of substrate per time) of the reaction carried out by a biomass:
`(μ / Y + m_s * S / (K_s + S)) * X`. `biomass` is the index of the biomass among the
solids of the reactor, or a [`BiomassProfile`](@ref).
"""
struct BioOxidationRate{B<:Union{Int,BiomassProfile}} <: RateLaw
    kinetics::MonodPirt
    biomass::B
end

rate(law::BioOxidationRate, context::RateContext) =
    (specific_growth_rate(law.kinetics, context) / law.kinetics.yield + maintenance_uptake(law.kinetics, context)) *
    biomass_amount(law.biomass, context)

"""
    BiomassSolidRate(rate, biomass, solid, initial; order = 2 / 3)

Rate (mol of solid per time) at which a biomass oxidises a solid, such as elemental
sulfur: `rate * X * (n / n0)^order`, with `X` the biomass (index of a solid, or a
[`BiomassProfile`](@ref)), `n` the amount of the solid of index `solid` and `n0` its
`initial` amount. `rate` is in mol of solid per unit of biomass and per time when the
solid is intact; the default order is that of a surface that shrinks with the solid.
"""
struct BiomassSolidRate{B<:Union{Int,BiomassProfile}} <: RateLaw
    rate::Float64
    biomass::B
    solid::Int
    initial::Float64
    order::Float64
    function BiomassSolidRate(rate::Real, biomass::B, solid::Integer, initial::Real;
        order::Real = 2 / 3) where {B<:Union{Int,BiomassProfile}}
        initial > 0 || throw(ArgumentError("a solid oxidised by the biomass needs a positive initial amount"))
        return new{B}(Float64(rate), biomass, Int(solid), Float64(initial), Float64(order))
    end
end

function rate(law::BiomassSolidRate, context::RateContext)
    left = max(context.solids[law.solid], zero(context.solids[law.solid])) / law.initial
    return law.rate * biomass_amount(law.biomass, context) * left^law.order
end

"""
    BiomassGrowthRate(kinetics, biomass)

Net growth of a biomass that is a state of the model: `(μ - k_d) * X`, with `biomass`
its index among the solids of the reactor.
"""
struct BiomassGrowthRate <: RateLaw
    kinetics::MonodPirt
    biomass::Int
end

rate(law::BiomassGrowthRate, context::RateContext) =
    (specific_growth_rate(law.kinetics, context) - law.kinetics.decay) *
    biomass_amount(law.biomass, context)

"""
    gas_solubility(db, gas, T; partial_pressure, logk_source = :polynomial) -> Float64

Molality (mol/kg of water) of a dissolved gas at equilibrium with a partial pressure
(bar) of the gas `gas` of the database, from its dissolution constant (Henry's law,
ideal gas, activity coefficient of the dissolved gas equal to one):
`m = K(T) * partial_pressure`. The gas must dissolve as a single aqueous species.

For the oxygen of air at atmospheric pressure, `partial_pressure = 0.2095 * 1.01325`.
"""
function gas_solubility(db::ThermoDatabase, gas::AbstractString, T::Real;
    partial_pressure::Real, logk_source::Symbol = :polynomial)
    haskey(db.gases, gas) || throw(ArgumentError("\"$gas\" is not a gas of the database"))
    species = db.gases[gas]
    (length(species.reaction) == 1 && last(only(species.reaction)) == 1) || throw(ArgumentError(
        "gas \"$gas\" does not dissolve as a single aqueous species in the database"))
    partial_pressure >= 0 || throw(ArgumentError("the partial pressure must not be negative"))
    _, constant = expand_reaction(db, species, [first(only(species.reaction))])
    return 10.0^logk(constant, T; source = logk_source) * partial_pressure
end
