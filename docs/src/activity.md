# Activity models

An activity model gives the activity coefficient of every aqueous species and the
activity of water from the molalities and the temperature.

| Model | Type | Domain | Use |
|---|---|---|---|
| Ideal | [`Ideal`](@ref) | none | Tests |
| Davies | [`Davies`](@ref) | I < 0.5 mol/kg | Dilute solutions |
| B-dot | [`Bdot`](@ref) | I < about 1 mol/kg | Default, model associated with Thermoddem |

## Interface

All models are subtypes of [`ActivityModel`](@ref) and implement one method:

```julia
ln_gamma!(lnγ, model, m, z, T) -> ln_aw
```

A new model is a new type with its own method of `ln_gamma!`. The speciation solver
calls `ln_gamma!` without knowing which model it is given: Julia selects the method from
the type of `model` (multiple dispatch). The method must accept any real number type,
because the solver differentiates through it automatically.

```julia
struct MyModel <: ActivityModel
    parameter::Float64
end

function MultiphaseReactors.ln_gamma!(lnγ, model::MyModel, m, z, T)
    strength = ionic_strength(m, z)
    for i in eachindex(lnγ)
        lnγ[i] = -model.parameter * z[i]^2 * sqrt(strength)
    end
    return zero(eltype(lnγ))        # ln of the water activity
end
```

## B-dot model

```
log10 γ_i = -A(T) z_i² √I / (1 + å_i B(T) √I) + Bdot(T) I        charged species
log10 γ_i = 0                                                    neutral species
a_w       = 1 - 0.017 Σ m_i
```

The model reproduces the LLNL aqueous model of PHREEQC used with the Thermoddem database.
Each rule was checked in the source code of PHREEQC (version 3, file `model.cpp`,
function `gammas`) and in the PHREEQC file of Thermoddem:

| Rule | Source |
|---|---|
| Charged species: equation above with the ion size `å_i` given by `-llnl_gamma` | `gammas`, case 7 (LLNL) |
| Neutral species with `-llnl_gamma`: `log10 γ = 0` | `gammas`, case 7, branch `z == 0` |
| Every aqueous species of Thermoddem has a `-llnl_gamma` line (3.4 for most neutral species); none uses `-co2_llnl_gamma` | Thermoddem PHREEQC file |
| Water activity `1 - 0.017 Σ m_i` over all solutes | residual of the `AH2O` unknown, constant `AH2O_FACTOR` |
| `A`, `B`, `Bdot` tabulated at 0, 25, 60, 100, 150, 200, 250, 300 degC | block `LLNL_AQUEOUS_MODEL_PARAMETERS` |
| Linear interpolation of `A`, `B`, `Bdot` between these temperatures | `gammas`, "LLNL temperature dependence" |

The ion sizes and the tables of `A`, `B`, `Bdot` are read from the XML export
(`RayonIonique`, `Parametres_Thermo`).

**Species without ion size.** PHREEQC falls back to the Davies equation for a charged
species without `-llnl_gamma`. The case does not occur in Thermoddem; the package refuses
to build a B-dot model for such a species instead of silently changing equation.

**Interpolation in temperature.** The package interpolates `A`, `B` and `Bdot` linearly
by default, as PHREEQC does, and with a natural cubic spline on request
(`interpolation = :spline`, or `activity_interpolation: spline` in a configuration
file). Both give the database values at the temperatures of the table. Between them
they differ: at 42 degC, `A` is 0.5267 linearly and 0.5254 with the spline. The linear
interpolation has a discontinuous derivative at the temperatures of the table; the
spline is the better choice once the temperature varies in time. See
[Verification](verification.md) for the effect on a speciation.

!!! note "Option not reproduced"
    PHREEQC can compute `A` and `B` from the dielectric constant of water
    (`-use_phreeqc_dha_dhb`) instead of the table. The XML export mentions this option.
    The PHREEQC file used as a model here does not set it, and the package uses the
    table.

## Davies model

```
log10 γ_i = -A(T) z_i² ( √I / (1 + √I) - 0.3 I )        charged species
log10 γ_i = 0.1 I                                       neutral species
```

The form of the equation is that of Davies (1938); the coefficient 0.3 is that of PHREEQC
(Parkhurst and Appelo, 2013). The neutral species rule and the water activity are those of PHREEQC for species without
activity parameters. This model is not verified against PHREEQC, only against hand
calculations.

## Accuracy against measurements

Mean activity coefficients at 25 degC, salts taken as fully dissociated, against the
values of Hamer and Wu (1972). The references are listed in [References](references.md).


| Salt | Molality | Measured | B-dot | Davies |
|---|---|---|---|---|
| NaCl | 0.1 | 0.778 | 0.770 (-1.0 %) | 0.781 (+0.4 %) |
| NaCl | 0.5 | 0.681 | 0.666 (-2.3 %) | 0.734 (+7.7 %) |
| NaCl | 1.0 | 0.657 | 0.639 (-2.7 %) | 0.791 (+20 %) |
| KCl | 0.1 | 0.770 | 0.761 (-1.2 %) | 0.781 (+1.5 %) |
| KCl | 0.5 | 0.649 | 0.643 (-0.9 %) | 0.734 (+13 %) |
| KCl | 1.0 | 0.604 | 0.609 (+0.8 %) | 0.791 (+31 %) |

These are 1:1 electrolytes. No such comparison has been made for sulfate solutions,
which are the application of the package.

## Domain of validity

Each model declares the ionic strength above which it is no longer reliable
([`max_ionic_strength`](@ref)):

| Model | Largest ionic strength (mol/kg) |
|---|---|
| [`Ideal`](@ref) | none |
| [`Davies`](@ref) | 0.5 |
| [`Bdot`](@ref) | 1.0 |

The package does not stop at this limit and gives no uncertainty on the saturation
indices. [`simulate`](@ref) warns when a simulation went beyond the limit and says for how
long; the result keeps the largest ionic strength reached (`ionic_strength`) and the time
spent above the limit (`time_outside_domain`). The time is computed from the saved
states, the ionic strength being taken as linear between two of them. The deviations
measured against a Pitzer model are in [Verification](verification.md).

## Reference

```@docs
ActivityModel
ln_gamma!
Ideal
Davies
Bdot
activity_model
ionic_strength
max_ionic_strength
DebyeHuckelTable
debye_huckel
MultiphaseReactors.WATER_ACTIVITY_SLOPE
```
