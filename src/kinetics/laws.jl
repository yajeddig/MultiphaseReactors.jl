# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    RateLaw

Supertype of the kinetic rate laws. A law `L <: RateLaw` implements

    rate(law::L, context::RateContext)

The value is a rate per unit of surface (mol/m2/time) for a reaction carried by the
surface of a solid, and a total rate (mol/time) otherwise. The time unit is the one of
the rate constants: the package does not impose it, it only has to be the same for all
the constants and for the simulation times.

The method must accept any real number type in the context (automatic differentiation).
"""
abstract type RateLaw end

"""
    RateContext

State of the solution given to a rate law.

- `ln_activities`, `molalities`: all aqueous species, in the order of
  [`aqueous_species`](@ref).
- `water_mass` (kg), `temperature` (kelvin), `time`.
- `onset`: time at which the reaction was activated (start of the induction period of a
  precipitation).
- `onset_ln_omega`: natural logarithm of the saturation ratio of the solid at that time,
  for a precipitation whose delay depends on it; zero when it is not known.
- `solids`: amount of each solid of the reactor (mol), in the order of the model.
- `totals`: total of each component in solution (mol).

The last two are empty when the context is built without a reactor.
"""
struct RateContext{S,V<:AbstractVector{S},W,Q,A<:AbstractVector,B<:AbstractVector}
    ln_activities::V
    molalities::V
    water_mass::W
    temperature::Float64
    time::Q
    onset::Float64
    solids::A
    totals::B
    onset_ln_omega::Float64
end

RateContext(ln_activities, molalities, water_mass, temperature, time, onset, solids, totals) =
    RateContext(ln_activities, molalities, water_mass, temperature, time, onset, solids, totals, 0.0)
RateContext(ln_activities, molalities, water_mass, temperature, time, onset) =
    RateContext(ln_activities, molalities, water_mass, temperature, time, onset, Float64[], Float64[])

"""
    rate(law, context)

Value of a [`RateLaw`](@ref) for the state described by a [`RateContext`](@ref).
"""
function rate end

"""
    arrhenius(k_ref, activation_energy, reference_temperature, T)

Rate constant at temperature `T`:
`k_ref * exp(-Ea / R * (1 / T - 1 / T_ref))`, `Ea` in J/mol.
"""
arrhenius(k_ref::Real, activation_energy::Real, reference_temperature::Real, T::Real) =
    k_ref * exp(-activation_energy / GAS_CONSTANT * (1 / T - 1 / reference_temperature))

# Natural logarithm of the saturation ratio of a phase of stoichiometry `nu` (one
# coefficient per component).
function ln_saturation(nu::Vector{Float64}, ln_k::Float64, ln_a::AbstractVector)
    value = -ln_k + zero(eltype(ln_a))
    for c in eachindex(nu)
        nu[c] == 0 || (value += nu[c] * ln_a[c])
    end
    return value
end

# x * |x|^(n - 1): the power law extended to negative arguments with its sign.
signed_power(x::Real, n::Real) = n == 1 ? x : x * abs(x)^(n - 1)

"""
    ConstantRate(value)

Constant rate, for tests and imposed rates.
"""
struct ConstantRate <: RateLaw
    value::Float64
end

rate(law::ConstantRate, context::RateContext) = law.value + zero(context.water_mass)

"""
    MassActionRate(k, orders)

Homogeneous reaction in solution: `r = k * W * prod(m_i^p_i)`, in mol/time, with `W`
the mass of water. `orders` is a list `aqueous index => order`.
"""
struct MassActionRate <: RateLaw
    k::Float64
    orders::Vector{Pair{Int,Float64}}
end

function rate(law::MassActionRate, context::RateContext)
    value = law.k * context.water_mass
    for (i, order) in law.orders
        value *= context.molalities[i]^order
    end
    return value
end

"""
    ProportionalControlRate(proton, pH, time_constant; acid = true)

Rate of addition of a reagent by a proportional regulation of the pH, in mol/time:

    r = W * max(10^-pH_setpoint - a(H+), 0) / time_constant         for an acid

and the opposite difference for a base, `W` being the mass of water and `proton` the
index of `H+` among the aqueous species. The regulation is continuous: the pH stays
above the setpoint of an acid by an offset proportional to the demand and to the time
constant.
"""
struct ProportionalControlRate <: RateLaw
    proton::Int
    setpoint::Float64            # activity of H+ at the setpoint
    time_constant::Float64
    acid::Bool
end

function ProportionalControlRate(proton::Integer, pH::Real, time_constant::Real; acid::Bool = true)
    time_constant > 0 || throw(ArgumentError("the time constant of a regulation must be positive"))
    return ProportionalControlRate(proton, 10.0^(-pH), time_constant, acid)
end

function rate(law::ProportionalControlRate, context::RateContext)
    difference = law.setpoint - exp(context.ln_activities[law.proton])
    return context.water_mass * max(law.acid ? difference : -difference, zero(difference)) / law.time_constant
end

"""
    NominalMassActionRate(k_ref, orders; activation_energy = 0, reference_temperature = 298.15)

Homogeneous reaction in solution written on *nominal* concentrations:
`r = k(T) * W * prod(C_g^p_g)`, in mol/time, where `W` is the mass of water and `C_g` the
total of a group of components per kg of water, whatever their speciation. `orders` is a
list `components => order`, each group being a vector of component indices. It is the
form of [`MassActionRate`](@ref) for rate constants of the literature fitted on total
concentrations, with an Arrhenius dependence.
"""
struct NominalMassActionRate <: RateLaw
    k_ref::Float64
    activation_energy::Float64
    reference_temperature::Float64
    orders::Vector{Pair{Vector{Int},Float64}}
end

NominalMassActionRate(k_ref::Real, orders::AbstractVector; activation_energy::Real = 0.0,
    reference_temperature::Real = 298.15) = NominalMassActionRate(k_ref, activation_energy,
    reference_temperature, [collect(Int, group) => Float64(order) for (group, order) in orders])

function rate(law::NominalMassActionRate, context::RateContext)
    value = arrhenius(law.k_ref, law.activation_energy, law.reference_temperature,
        context.temperature) * context.water_mass
    for (group, order) in law.orders
        total = sum(context.totals[c] for c in group)
        value *= (max(total, zero(total)) / context.water_mass)^order
    end
    return value
end

"""
    ValidityDomain(; ratio = (0, Inf), temperature = (0, Inf))

Range of the oxidised to reduced ratio and of the temperature (kelvin) over which a rate
law written on a redox ratio was established. The law is evaluated outside it all the
same; [`simulate`](@ref) warns with the range reached and the time spent outside, and
[`law_domains`](@ref) gives them.
"""
struct ValidityDomain
    ratio::Tuple{Float64,Float64}
    temperature::Tuple{Float64,Float64}
end

ValidityDomain(; ratio = (0.0, Inf), temperature = (0.0, Inf)) =
    ValidityDomain((Float64(ratio[1]), Float64(ratio[2])), (Float64(temperature[1]), Float64(temperature[2])))

bounded(domain::ValidityDomain) = domain != ValidityDomain()

"""
    ElectrochemicalRate(k_ref, oxidized, reduced; order, activation_energy = 0,
                        reference_temperature = 298.15, domain = ValidityDomain())

Rate per unit of surface of a sulfide oxidised by a redox couple (Bouffard et al.,
2006): `R = k(T) * (a_ox / a_red)^order`. `oxidized` and `reduced` are aqueous indices.
`domain` is the [`ValidityDomain`](@ref) of the law.
"""
struct ElectrochemicalRate <: RateLaw
    k_ref::Float64
    activation_energy::Float64
    reference_temperature::Float64
    oxidized::Int
    reduced::Int
    order::Float64
    domain::ValidityDomain
end

ElectrochemicalRate(k_ref::Real, oxidized::Integer, reduced::Integer; order::Real,
    activation_energy::Real = 0.0, reference_temperature::Real = 298.15,
    domain::ValidityDomain = ValidityDomain()) =
    ElectrochemicalRate(k_ref, activation_energy, reference_temperature, oxidized, reduced, order, domain)

function rate(law::ElectrochemicalRate, context::RateContext)
    k = arrhenius(law.k_ref, law.activation_energy, law.reference_temperature, context.temperature)
    return k * exp(law.order * (context.ln_activities[law.oxidized] -
                                context.ln_activities[law.reduced]))
end

"""
    NominalRatioRate(k_ref, oxidized, reduced; order, activation_energy = 0,
                     reference_temperature = 298.15)

Rate per unit of surface of a sulfide oxidised by a redox couple, written on the
*nominal* concentrations of the couple: `R = k(T) * (C_ox / C_red)^order`, where `C_ox`
and `C_red` are the totals of the components listed in `oxidized` and `reduced`
(indices of components), whatever their speciation. It is the form of
[`ElectrochemicalRate`](@ref) for rate constants fitted on total concentrations.
"""
struct NominalRatioRate <: RateLaw
    k_ref::Float64
    activation_energy::Float64
    reference_temperature::Float64
    oxidized::Vector{Int}
    reduced::Vector{Int}
    order::Float64
    domain::ValidityDomain
end

NominalRatioRate(k_ref::Real, oxidized::AbstractVector{<:Integer}, reduced::AbstractVector{<:Integer};
    order::Real, activation_energy::Real = 0.0, reference_temperature::Real = 298.15,
    domain::ValidityDomain = ValidityDomain()) =
    NominalRatioRate(k_ref, activation_energy, reference_temperature, collect(Int, oxidized),
        collect(Int, reduced), order, domain)

function rate(law::NominalRatioRate, context::RateContext)
    k = arrhenius(law.k_ref, law.activation_energy, law.reference_temperature, context.temperature)
    oxidized = sum(context.totals[c] for c in law.oxidized)
    reduced = sum(context.totals[c] for c in law.reduced)
    ratio = max(oxidized, zero(oxidized)) / reduced
    return k * ratio^law.order
end

"""
    TransitionStateRate(k_ref, nu, ln_k; orders = [], theta = 1, eta = 1,
                        activation_energy = 0, reference_temperature = 298.15,
                        dissolution_only = false)

Affinity law of transition state theory, per unit of surface:

    R = k(T) * prod(a_i^p_i) * (1 - Ω^theta)^eta        Ω = IAP / K

positive for a dissolution (`Ω < 1`), negative above saturation. `nu` is the
stoichiometry of the solid in components and `ln_k` the natural logarithm of its
constant; `orders` is a list `aqueous index => order`.

Above saturation the law is a precipitation whose rate grows as `Ω`, without bound: a
constant measured in dissolution says nothing of it. With `dissolution_only = true` the
rate is zero there, and the solid is not a sink.
"""
struct TransitionStateRate <: RateLaw
    k_ref::Float64
    activation_energy::Float64
    reference_temperature::Float64
    nu::Vector{Float64}
    ln_k::Float64
    orders::Vector{Pair{Int,Float64}}
    theta::Float64
    eta::Float64
    dissolution_only::Bool
end

TransitionStateRate(k_ref::Real, nu::Vector{Float64}, ln_k::Real;
    orders::Vector{Pair{Int,Float64}} = Pair{Int,Float64}[], theta::Real = 1.0,
    eta::Real = 1.0, activation_energy::Real = 0.0, reference_temperature::Real = 298.15,
    dissolution_only::Bool = false) =
    TransitionStateRate(k_ref, activation_energy, reference_temperature, nu, ln_k, orders,
        theta, eta, dissolution_only)

function rate(law::TransitionStateRate, context::RateContext)
    value = arrhenius(law.k_ref, law.activation_energy, law.reference_temperature,
        context.temperature) + zero(eltype(context.ln_activities))
    for (i, order) in law.orders
        value *= exp(order * context.ln_activities[i])
    end
    omega = exp(law.theta * ln_saturation(law.nu, law.ln_k, context.ln_activities))
    result = value * signed_power(1 - omega, law.eta)
    return law.dissolution_only ? max(result, zero(result)) : result
end

"""
    PrecipitationLaw

Supertype of the laws of a solid that forms by precipitation and can redissolve:
[`PrecipitationRate`](@ref) (threshold and empirical delay) and
[`NucleationGrowthRate`](@ref) (nucleation, then growth on the surface of the crystals).
A law has the stoichiometry `nu` and the constant `ln_k` of the solid, its number of
`ions`, and the threshold `omega_critical` above which the reaction is switched on.
"""
abstract type PrecipitationLaw <: RateLaw end

"""
    PrecipitationRate(k, nu, ln_k; ions, order = 1, omega_critical = 1,
                      induction_time = 0, induction_width = 0, activation_energy = 0,
                      reference_temperature = 298.15, induction_barrier = 0,
                      induction_energy = 0)

Precipitation of a solid, with nucleation threshold and induction time:

    r = k(T) * W * (Ω^(1/ions) - 1)^order * f_ind(t - t_onset)          Ω > 1
    f_ind(τ) = 1/2 * (1 + tanh((τ / s - induction_time) / induction_width))
    s = exp(induction_barrier / ln(Ω_onset)²) * exp(induction_energy / R * (1 / T - 1 / T_ref))

in mol/time, `W` being the mass of water and `ions` the number of ions of the formula.
The reaction starts when `Ω` exceeds `omega_critical` (an event records `t_onset`).
Below saturation the same expression is negative, without the induction factor: the
solid redissolves while it is present.

By default `s = 1`: the delay is `induction_time`, the same at every supersaturation.
With `induction_barrier` and `induction_energy` the delay and the width of its switch are
both multiplied by `s`: the delay then has the form of the classical nucleation theory,
`induction_time * exp(B / ln(Ω_onset)²)`, on the saturation ratio `Ω_onset` that the
solution has when the reaction starts, and shortens with temperature. The rate after
the delay is unchanged. A solid that starts at saturation (`omega_critical = 1`, reached
in time) then never forms: this form is for a solution supersaturated at once, or for a
threshold above 1. It is not available for the end members of a solid solution.

[`fast_equilibrium`](@ref) builds a law that keeps a solid close to equilibrium.
"""
struct PrecipitationRate <: PrecipitationLaw
    k::Float64
    activation_energy::Float64
    reference_temperature::Float64
    nu::Vector{Float64}
    ln_k::Float64
    ions::Float64
    order::Float64
    omega_critical::Float64
    induction_time::Float64
    induction_width::Float64
    induction_barrier::Float64
    induction_energy::Float64
end

function PrecipitationRate(k::Real, nu::Vector{Float64}, ln_k::Real; ions::Real,
    order::Real = 1.0, omega_critical::Real = 1.0, induction_time::Real = 0.0,
    induction_width::Real = 0.0, activation_energy::Real = 0.0,
    reference_temperature::Real = 298.15, induction_barrier::Real = 0.0, induction_energy::Real = 0.0)
    omega_critical >= 1 || throw(ArgumentError("omega_critical must be at least 1"))
    induction_time == 0 || induction_width > 0 || throw(ArgumentError(
        "an induction time needs a positive induction_width"))
    induction_barrier >= 0 || throw(ArgumentError("induction_barrier must not be negative"))
    (induction_barrier == 0 && induction_energy == 0) || induction_time > 0 || throw(ArgumentError(
        "induction_barrier and induction_energy scale an induction time: give one"))
    return PrecipitationRate(k, activation_energy, reference_temperature, nu, ln_k, ions,
        order, omega_critical, induction_time, induction_width, induction_barrier, induction_energy)
end

"""
    fast_equilibrium(nu, ln_k; ions, k = 1.0)

Precipitation law for a solid treated as "at equilibrium": no nucleation threshold, no
induction, and a rate constant large enough to keep the saturation ratio close to one.
This is a relaxation, not an exact equilibrium: check the saturation index reached.
"""
fast_equilibrium(nu::Vector{Float64}, ln_k::Real; ions::Real, k::Real = 1.0) =
    PrecipitationRate(k, nu, ln_k; ions)

# Factor by which the delay and the width of its switch are multiplied: 1 unless the
# law has a barrier or an energy of induction. Infinite at saturation with a barrier.
function induction_stretch(law::PrecipitationRate, ln_omega_onset::Real, temperature::Real)
    barrier = law.induction_barrier == 0 ? 1.0 :
              ln_omega_onset > 0 ? exp(law.induction_barrier / ln_omega_onset^2) : Inf
    return barrier * exp(law.induction_energy / GAS_CONSTANT * (1 / temperature - 1 / law.reference_temperature))
end

function induction_factor(law::PrecipitationRate, elapsed, ln_omega_onset::Real = 0.0,
    temperature::Real = law.reference_temperature)
    law.induction_width == 0 && return one(elapsed)
    stretch = induction_stretch(law, ln_omega_onset, temperature)
    isfinite(stretch) || return zero(elapsed)
    return (1 + tanh((elapsed / stretch - law.induction_time) / law.induction_width)) / 2
end

# `ln_solid_activity` is the natural logarithm of the activity of the solid: zero for a
# pure solid, `ln(x_e λ_e)` for the end member of a solid solution.
function rate(law::PrecipitationRate, context::RateContext, ln_solid_activity = false)
    k = arrhenius(law.k, law.activation_energy, law.reference_temperature, context.temperature)
    drive = exp((ln_saturation(law.nu, law.ln_k, context.ln_activities) - ln_solid_activity) /
                law.ions) - 1
    value = k * context.water_mass * signed_power(drive, law.order)
    return drive > 0 ? value * induction_factor(law, context.time - context.onset, context.onset_ln_omega,
        context.temperature) : value
end

"""
    NucleationGrowthRate(nu, ln_k; nucleation, barrier, growth, ions, molar_volume,
                         order = 1, nucleation_energy = 0, growth_energy = 0,
                         reference_temperature = 298.15, nucleus_size = 1e-9,
                         reference_size = 1e-6, crystals = 0)

Precipitation of a solid by nucleation, then growth on the surface of its crystals. The
number of crystals `N` is a state of the solid, beside its amount `n` (mol):

    Ω     = IAP / K                                  saturation ratio
    J     = A_n(T) * exp(-B_n(T) / ln(Ω)^2)          nucleation, crystals per kg of water and per time
    dN/dt = J * W
    dn/dt = k_g(T) * A_c * (Ω^(1/ions) - 1)^order + n_0 * J * W
    A_c   = (36π)^(1/3) * V_m^(2/3) * N^(1/3) * n^(2/3)

`W` is the mass of water, `V_m` the molar volume of the solid (m3/mol), `A_c` the surface
of `N` spheres of the same size holding `n` mol, and `n_0` the amount of a nucleus, a
sphere of diameter `nucleus_size` (m).

- `nucleation` is `A_n` and `growth` is `k_g` (mol/m2/time), both at
  `reference_temperature`, each with its own activation energy (J/mol); `barrier` is
  `B_n` at that temperature, and varies as `(T_ref / T)^3` (classical nucleation theory,
  constant interfacial tension).
- The nucleation is written on the logarithm of the whole ratio `IAP / K`, and the growth
  on `Ω^(1/ions)`, as in the literature. `J` vanishes at saturation with all its
  derivatives: the induction time comes out of the equations, without threshold or event.
- Below saturation the growth term is negative: the crystals shrink together, their
  number does not change, and the solid disappears with its crystals when it is exhausted.
- `order` must be at least 1 (the derivative of the rate is not bounded at saturation
  otherwise).
- `crystals` is the number of crystals at the start, for a solid that is present (seeding).
- `reference_size` (m) only scales the equation of `N` for the solver: it is written in
  mol of crystals of that size.

Spheres of the same size are a closure of the package. At constant supersaturation and
without seeds it gives `n = (9π/16) V_m^2 K^3 J W t^4`, with `K = k_g (Ω^(1/ions) - 1)^order`,
where crystals that each have the size of their age give `π/3` in place of `9π/16`: the
closure gives 27/16 as much solid. Calibrated parameters absorb that factor.
"""
struct NucleationGrowthRate <: PrecipitationLaw
    nucleation::Float64
    barrier::Float64
    nucleation_energy::Float64
    growth::Float64
    growth_energy::Float64
    reference_temperature::Float64
    nu::Vector{Float64}
    ln_k::Float64
    ions::Float64
    order::Float64
    molar_volume::Float64
    nucleus_size::Float64
    reference_size::Float64
    crystals::Float64
    omega_critical::Float64
end

function NucleationGrowthRate(nu::Vector{Float64}, ln_k::Real; nucleation::Real, barrier::Real,
    growth::Real, ions::Real, molar_volume::Real, order::Real = 1.0,
    nucleation_energy::Real = 0.0, growth_energy::Real = 0.0,
    reference_temperature::Real = 298.15, nucleus_size::Real = 1e-9,
    reference_size::Real = 1e-6, crystals::Real = 0.0)
    (nucleation >= 0 && barrier >= 0 && growth >= 0) || throw(ArgumentError(
        "nucleation and growth: A_n, B_n and k_g must not be negative"))
    order >= 1 || throw(ArgumentError("nucleation and growth: the order must be at least 1"))
    molar_volume > 0 || throw(ArgumentError(
        "nucleation and growth: the molar volume of the solid is needed"))
    (nucleus_size > 0 && reference_size > 0) || throw(ArgumentError(
        "nucleation and growth: the sizes must be positive"))
    crystals >= 0 || throw(ArgumentError(
        "nucleation and growth: the number of crystals must not be negative"))
    return NucleationGrowthRate(nucleation, barrier, nucleation_energy, growth, growth_energy,
        reference_temperature, nu, ln_k, ions, order, molar_volume, nucleus_size,
        reference_size, crystals, 1.0)
end

"""
    crystal_amount(law, size) -> mol

Amount of solid in a spherical crystal of diameter `size` (m).
"""
crystal_amount(law::NucleationGrowthRate, size::Real) = π / 6 * size^3 / law.molar_volume

"""
    crystal_surface(molar_volume, amount, count) -> m2

Surface of `count` spheres of the same size that hold `amount` mol of a solid:
`(36π)^(1/3) V_m^(2/3) N^(1/3) n^(2/3)`. Zero when there is no crystal or no solid.
"""
crystal_surface(molar_volume::Real, amount, count) =
    (ForwardDiff.value(amount) > 0 && ForwardDiff.value(count) > 0) ?
    cbrt(36π) * cbrt(molar_volume)^2 * cbrt(count) * cbrt(amount)^2 :
    zero(amount) * zero(count)

"""
    nucleation_rate(law, ln_omega, T)

Nucleation rate of a [`NucleationGrowthRate`](@ref), in crystals per kg of water and per
unit of time, for the natural logarithm of the saturation ratio: zero at and below
saturation.
"""
function nucleation_rate(law::NucleationGrowthRate, ln_omega, T::Real)
    # The tests are made on the values: a number that carries derivatives and whose value
    # is zero must not count as positive (the derivatives are zero there).
    ForwardDiff.value(ln_omega) > 0 || return zero(ln_omega)
    prefactor = arrhenius(law.nucleation, law.nucleation_energy, law.reference_temperature, T)
    return prefactor * exp(-law.barrier * (law.reference_temperature / T)^3 / ln_omega^2)
end

"""
    crystal_rates(law, context, amount, count, ln_solid_activity = false) -> (rate, births)

Rate of formation of the solid (mol/time, negative below saturation) and rate of
formation of its crystals (number/time) for a [`NucleationGrowthRate`](@ref), `amount`
and `count` being the amount of the solid and its number of crystals.
"""
function crystal_rates(law::NucleationGrowthRate, context::RateContext, amount, count,
    ln_solid_activity = false)
    ln_omega = ln_saturation(law.nu, law.ln_k, context.ln_activities) - ln_solid_activity
    births = nucleation_rate(law, ln_omega, context.temperature) * context.water_mass
    k = arrhenius(law.growth, law.growth_energy, law.reference_temperature, context.temperature)
    drive = exp(ln_omega / law.ions) - 1
    nucleus = crystal_amount(law, law.nucleus_size)
    # In growth a crystal is at least a nucleus: the surface does not vanish with an
    # amount that the accuracy of the integration leaves below that of the nuclei.
    floor = count * nucleus
    held = ForwardDiff.value(drive) > 0 && ForwardDiff.value(amount) < ForwardDiff.value(floor) ? floor : amount
    growth = k * crystal_surface(law.molar_volume, held, count) * signed_power(drive, law.order)
    return growth + nucleus * births, births
end

# Without the state of its crystals the law has no value: the reactor gives it.
rate(law::NucleationGrowthRate, context::RateContext) = throw(ArgumentError(
    "the nucleation and growth law is evaluated by the reactor, with the number of crystals"))


"""
    ImposedConcentration(name, times, values; order = 1, domain = (0, Inf))

Concentration of a substance that is not a component of the model, imposed in time from
measurements: interpolated linearly between the points and constant outside. It is a
factor `c(t)^order` of a [`GenericRate`](@ref), for instance a dissolved catalyst that the
model does not describe. `domain` is the range of concentration over which the law was
established: [`simulate`](@ref) warns when the imposed values leave it, and
[`imposed_domains`](@ref) reports it.
"""
struct ImposedConcentration
    name::String
    times::Vector{Float64}
    values::Vector{Float64}
    order::Float64
    domain::Tuple{Float64,Float64}
    function ImposedConcentration(name::AbstractString, times::AbstractVector{<:Real},
        values::AbstractVector{<:Real}; order::Real = 1.0, domain = (0.0, Inf))
        (length(times) == length(values) && !isempty(times) && issorted(times; lt = <=)) ||
            throw(ArgumentError("imposed concentration \"$name\": one value per time, with increasing times"))
        all(>=(0), values) || throw(ArgumentError("imposed concentration \"$name\": negative value"))
        return new(String(name), Float64.(times), Float64.(values), Float64(order),
            (Float64(domain[1]), Float64(domain[2])))
    end
end

function (imposed::ImposedConcentration)(t::Real)
    times, values = imposed.times, imposed.values
    t <= first(times) && return first(values)
    t >= last(times) && return last(values)
    i = searchsortedlast(times, t)
    return values[i] + (values[i+1] - values[i]) * (t - times[i]) / (times[i+1] - times[i])
end

"""
    GenericRate(k_ref; activities = [], molalities = [], nominal = [], imposed = [],
                affinity = nothing, theta = 1, eta = 1, sign = 1, per_water = false,
                activation_energy = 0, reference_temperature = 298.15)

Rate law assembled from its factors:

    r = sign * k(T) * [W] * prod(a_i^n_i) * prod(m_i^q_i) * prod(C_g^p_g) * prod(c_j(t)^s_j)
        * (1 - Ω^theta)^eta

- `activities`, `molalities`: lists `aqueous index => order`.
- `nominal`: list `component indices => order`, on the total concentration of the group
  (mol/kg of water, zero if the total is negative).
- `imposed`: list of [`ImposedConcentration`](@ref), concentrations given in time.
- `affinity`: `nothing`, or `(nu, ln_k)` of a solid: the last factor is then present, with
  `Ω = IAP / K`; it keeps the sign of `1 - Ω^theta`.
- `per_water`: the rate is multiplied by the mass of water `W` (reactions in solution, in
  mol/time); otherwise it is per unit of surface when the reaction is carried by a solid.
- `sign`: `-1` for a law written as a precipitation, positive above saturation.

It covers the other laws of the package: a constant rate (no factor), mass action on
molalities or on nominal concentrations, the electrochemical laws (opposite orders on the
oxidised and reduced species), the affinity law, and the precipitation law without
induction time (`sign = -1`, `theta = 1 / ions`, `eta = order`, `per_water = true`).
"""
struct GenericRate <: RateLaw
    k_ref::Float64
    activation_energy::Float64
    reference_temperature::Float64
    activities::Vector{Pair{Int,Float64}}
    molalities::Vector{Pair{Int,Float64}}
    nominal::Vector{Pair{Vector{Int},Float64}}
    imposed::Vector{ImposedConcentration}
    nu::Vector{Float64}             # empty without affinity term
    ln_k::Float64
    theta::Float64
    eta::Float64
    sign::Float64
    per_water::Bool
end

function GenericRate(k_ref::Real; activities = Pair{Int,Float64}[], molalities = Pair{Int,Float64}[],
    nominal = Pair{Vector{Int},Float64}[], imposed = ImposedConcentration[], affinity = nothing,
    theta::Real = 1.0, eta::Real = 1.0,
    sign::Real = 1.0, per_water::Bool = false, activation_energy::Real = 0.0,
    reference_temperature::Real = 298.15)
    nu, ln_k = affinity === nothing ? (Float64[], 0.0) : (Float64.(affinity[1]), Float64(affinity[2]))
    return GenericRate(k_ref, activation_energy, reference_temperature,
        Pair{Int,Float64}[Int(i) => Float64(n) for (i, n) in activities],
        Pair{Int,Float64}[Int(i) => Float64(n) for (i, n) in molalities],
        Pair{Vector{Int},Float64}[collect(Int, g) => Float64(n) for (g, n) in nominal],
        collect(ImposedConcentration, imposed), nu, ln_k, theta, eta, sign, per_water)
end

function rate(law::GenericRate, context::RateContext)
    value = law.sign * arrhenius(law.k_ref, law.activation_energy, law.reference_temperature,
        context.temperature) + zero(eltype(context.ln_activities))
    law.per_water && (value *= context.water_mass)
    for (i, order) in law.activities
        value *= exp(order * context.ln_activities[i])
    end
    for (i, order) in law.molalities
        value *= context.molalities[i]^order
    end
    for (group, order) in law.nominal
        total = sum(context.totals[c] for c in group)
        value *= (max(total, zero(total)) / context.water_mass)^order
    end
    for concentration in law.imposed
        value *= concentration(context.time)^concentration.order
    end
    if !isempty(law.nu)
        omega = exp(law.theta * ln_saturation(law.nu, law.ln_k, context.ln_activities))
        value *= signed_power(1 - omega, law.eta)
    end
    return value
end

const RATE_LAW_REGISTRY = Dict{String,Any}()

"""
    register_rate_law(name, constructor)

Make a rate law written in Julia available to the configuration files under `name`
(`law: name` in a solid, `type: name` in a reaction). `constructor(config, entry; mineral)`
receives the [`ModelConfig`](@ref), the mapping of the file for that law and, for a solid
of the database, the name of its mineral (`nothing` otherwise); it returns a
[`RateLaw`](@ref), a type with a method of [`rate`](@ref). The names of the laws of the
package cannot be registered again.

```julia
struct HalfOrder <: RateLaw; k::Float64; species::Int; end
MultiphaseReactors.rate(law::HalfOrder, context::RateContext) = law.k * sqrt(context.molalities[law.species])
register_rate_law("half_order", (config, entry; mineral = nothing) ->
    HalfOrder(entry["k"], findfirst(==(entry["species"]), species_names(aqueous_species(config.system)))))
```
"""
function register_rate_law(name::AbstractString, constructor)
    name in BUILT_IN_LAWS && throw(ArgumentError("\"$name\" is a rate law of the package"))
    RATE_LAW_REGISTRY[String(name)] = constructor
    return nothing
end

const BUILT_IN_LAWS = ("constant", "electrochemical", "nominal_ratio", "tst", "generic", "mass_action",
    "nominal_mass_action", "nucleation", "fast_equilibrium")
