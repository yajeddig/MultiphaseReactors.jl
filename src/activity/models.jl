# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

"""
    ActivityModel

Supertype of the activity coefficient models. A model `M <: ActivityModel` implements

    ln_gamma!(lnγ, model::M, m, z, T) -> ln_aw

which fills `lnγ` with the natural logarithm of the activity coefficient of every aqueous
species and returns the natural logarithm of the activity of water.

- `m`: molalities (mol/kg of water) of the aqueous species. The entry of the solvent
  must be zero: it is not a solute.
- `z`: electric charges, same order.
- `T`: temperature in kelvin.

The entry of `lnγ` for the solvent has no meaning. The method must accept any real
number type in `m` and `lnγ` so that automatic differentiation can go through it.
"""
abstract type ActivityModel end

"""
    ln_gamma!(lnγ, model, m, z, T) -> ln_aw

Activity coefficients and water activity for an [`ActivityModel`](@ref).
"""
function ln_gamma! end

"""
    ionic_strength(m, z)

Ionic strength `I = 1/2 * sum(z_i^2 * m_i)` in mol/kg of water.
"""
function ionic_strength(m::AbstractVector, z::AbstractVector)
    total = zero(eltype(m))
    for i in eachindex(m, z)
        total += z[i]^2 * m[i]
    end
    return total / 2
end

"""
    max_ionic_strength(model) -> Float64

Ionic strength (mol/kg of water) above which an [`ActivityModel`](@ref) is no longer
reliable: 0.5 for [`Davies`](@ref), 1.0 for [`Bdot`](@ref), `Inf` when the model declares
no limit. A new model declares its own by adding a method.

The package does not stop at this limit: [`simulate`](@ref) warns when a simulation went
beyond it and reports for how long.
"""
max_ionic_strength(::ActivityModel) = Inf

"""
Slope of the water activity against the sum of the molalities of the solutes,
`a_w = 1 - 0.017 * sum(m)`: the approximation used by PHREEQC outside its Pitzer and SIT
models (Parkhurst and Appelo, 2013, doi 10.3133/tm6A43; `AH2O_FACTOR` in the source code).
"""
const WATER_ACTIVITY_SLOPE = 0.017

# Outside the domain of the approximation (sum of molalities above 58.8 mol/kg) the
# result is NaN rather than an exception: solvers probe such states and reject them.
function ln_water_activity(m::AbstractVector)
    activity = 1 - WATER_ACTIVITY_SLOPE * sum(m)
    return activity > 0 ? log(activity) : oftype(activity, NaN)
end

"""
    Ideal()

Ideal solution: all activity coefficients and the activity of water are equal to one.
For tests.
"""
struct Ideal <: ActivityModel end

function ln_gamma!(lnγ::AbstractVector, ::Ideal, m::AbstractVector, z::AbstractVector, T::Real)
    fill!(lnγ, zero(eltype(lnγ)))
    return zero(eltype(lnγ))
end

"""
    Davies(parameters; interpolation = :linear)

Davies equation, valid up to an ionic strength of about 0.5 mol/kg. The form of the
equation is that of Davies (1938, doi 10.1039/JR9380002093); the coefficient 0.3 is that
of PHREEQC (Parkhurst and Appelo, 2013):

    log10 γ_i = -A(T) * z_i^2 * ( sqrt(I) / (1 + sqrt(I)) - 0.3 * I )      charged species
    log10 γ_i = 0.1 * I                                                    neutral species

The rule for neutral species and the water activity `a_w = 1 - 0.017 * sum(m)` are
those of PHREEQC. `A(T)` comes from the [`DebyeHuckelTable`](@ref) of the database.
"""
struct Davies <: ActivityModel
    parameters::DebyeHuckelTable
    interpolation::Symbol
end

Davies(parameters::DebyeHuckelTable; interpolation::Symbol = :linear) =
    Davies(parameters, interpolation)

"Coefficient of the ionic strength in `log10 γ` of a neutral species (Davies model)."
const NEUTRAL_SPECIES_SLOPE = 0.1

max_ionic_strength(::Davies) = 0.5

function ln_gamma!(lnγ::AbstractVector, model::Davies, m::AbstractVector,
    z::AbstractVector, T::Real)
    a, _, _ = debye_huckel(model.parameters, T; interpolation = model.interpolation)
    strength = ionic_strength(m, z)
    root = sqrt(strength)
    charged = -a * (root / (1 + root) - 0.3 * strength)
    for i in eachindex(lnγ, z)
        log10_gamma = z[i] == 0 ? NEUTRAL_SPECIES_SLOPE * strength : charged * z[i]^2
        lnγ[i] = log(10) * log10_gamma
    end
    return ln_water_activity(m)
end

"""
    Bdot(parameters, ion_size; interpolation = :linear)

Extended Debye-Hueckel equation with the B-dot term (Helgeson, 1969,
doi 10.2475/ajs.267.7.729), the model
associated with Thermoddem. It reproduces the LLNL aqueous model of PHREEQC:

    log10 γ_i = -A(T) * z_i^2 * sqrt(I) / (1 + å_i * B(T) * sqrt(I)) + Bdot(T) * I
    log10 γ_i = 0                                           neutral species
    a_w       = 1 - 0.017 * sum(m)

`ion_size` holds the ion size parameter `å_i` of each aqueous species, in angstrom.
`A`, `B` and `Bdot` come from the [`DebyeHuckelTable`](@ref) of the database, interpolated
in temperature linearly as PHREEQC does (`:linear`, default) or by a cubic spline
(`:spline`). The linear interpolation has a discontinuous derivative at the temperatures
of the table: the spline is the better choice when the temperature varies in time.

Valid up to an ionic strength of about 1 mol/kg.
"""
struct Bdot <: ActivityModel
    parameters::DebyeHuckelTable
    ion_size::Vector{Float64}
    interpolation::Symbol
end

Bdot(parameters::DebyeHuckelTable, ion_size::AbstractVector{<:Real};
    interpolation::Symbol = :linear) = Bdot(parameters, Float64.(ion_size), interpolation)

max_ionic_strength(::Bdot) = 1.0

function ln_gamma!(lnγ::AbstractVector, model::Bdot, m::AbstractVector,
    z::AbstractVector, T::Real)
    a, b, bdot = debye_huckel(model.parameters, T; interpolation = model.interpolation)
    strength = ionic_strength(m, z)
    root = sqrt(strength)
    for i in eachindex(lnγ, z)
        if z[i] == 0
            lnγ[i] = zero(eltype(lnγ))
        else
            log10_gamma = -a * z[i]^2 * root / (1 + model.ion_size[i] * b * root) +
                          bdot * strength
            lnγ[i] = log(10) * log10_gamma
        end
    end
    return ln_water_activity(m)
end

"""
    activity_model(name, db, system; interpolation = :linear) -> ActivityModel

Build the activity model `name` (`:ideal`, `:davies` or `:bdot`) for the aqueous species
of `system` (components, then secondary species), with the parameters of the database.
"""
function activity_model(name::Symbol, db::ThermoDatabase, system::ChemicalSystem;
    interpolation::Symbol = :linear)
    interpolation in (:spline, :linear) || throw(ArgumentError(
        "unknown interpolation \"$interpolation\", expected :spline or :linear"))
    name === :ideal && return Ideal()
    name === :davies && return Davies(db.debye_huckel; interpolation)
    name === :bdot || throw(ArgumentError(
        "unknown activity model \"$name\", expected :ideal, :davies or :bdot"))
    species = aqueous_species(system)
    for s in species
        s.charge != 0 && isnan(s.ion_size) && throw(ArgumentError(
            "the B-dot model needs an ion size for the charged species \"$(s.name)\""))
    end
    return Bdot(db.debye_huckel, [s.ion_size for s in species]; interpolation)
end
