# Solids and surfaces

Part of the [Reactor model](reactor.md).

## Solids and reactive surface

| Surface model | Type | Reactive surface |
|---|---|---|
| None (precipitates) | [`NoSurface`](@ref) | none |
| Constant | [`ConstantSurface`](@ref) | `A0` |
| Spheres of one size | [`MonoSize`](@ref) | `A0 (n / n0)^(2/3)` |
| Size distribution | [`SizeDistribution`](@ref) | from the thickness consumed |

The amount `n` of each solid is the only state variable: the element balance is then a
linear combination of the state variables, which the solvers keep to rounding errors.
For a geometric model, the thickness consumed `Δl` is deduced from `n` by inverting
`V(Δl) = n V_m` (analytically for one size, numerically for a distribution), then gives
the surface `A(Δl) = -dV/dΔl`. Amounts slightly negative within the accuracy of the
integration count as zero in the surfaces. Exhaustion is detected on `(n / n0)^(1/3)`,
which decreases linearly for shrinking spheres, when `n` falls below 100 times its
absolute tolerance, the rule used for the components that vanish. The trace left then
reacts at once, so that the balance stays exact. The exhaustion is dated
`(100 abstol_n / n0)^(1/3)` too early in relative terms: 0.22 % with the default
tolerance (0.215 % expected, 0.218 % measured in the tests).

## Solid solutions

A [`SolidSolution`](@ref) is a phase with several end members, such as a jarosite with
potassium, sodium, ammonium and hydronium. Every end member keeps its own amount, one
state variable each; the phase groups them for its appearance, its disappearance and the
outputs.

```
x_e = n_e / sum(n)                      mole fraction of end member e
a_e = x_e * λ_e(x, T)                   activity in the solid (ideal mixing: λ_e = 1)
Ω_e = IAP_e / (K_e(T) * a_e)            saturation ratio of end member e
r_e = x_e * k(T) * W * (Ω_e^(1/ν) - 1)^n * f_ind
```

| Step | Rule |
|---|---|
| Appearance | When the total saturation `Ω_tot = sum(IAP_e / K_e)` exceeds `omega_critical` (event `:appearance`, named after the phase) |
| Composition of the nucleus | `x_e = (IAP_e / K_e) / Ω_tot` |
| Composition in the rate laws | `x_e = (n_e + n* x_e_nucleus) / (n_tot + n*)`, with the seed amount `n*` equal to 100 times the absolute tolerance of the solid amounts ([`smoothed_composition`](@ref)): defined when the phase is absent, equal to the actual composition once `n_tot` is much larger than `n*` |
| Growth and dissolution | Each end member at its own rate `r_e`, of either sign |
| Disappearance | When the total amount falls below the exhaustion threshold: what is left dissolves at once and the reactions stop (event `:exhaustion`) |
| Equilibrium | `IAP_e / K_e = a_e` for every end member, hence `Ω_tot = 1` for an ideal solution |

The factor `x_e` in the rate is a modelling choice. Without it every end member
dissolves at a rate that does not depend on the amount left, so a minor end member
becomes negative in an undersaturated solution (-1.7e-10 mol measured). Weighting the
dissolution only removes this defect but leaves a change of slope of the rate exactly at
the equilibrium, where the simulation stays: a test case then needed more than 20000
steps instead of 267. With the factor in both directions the rate is smooth, the solid
dissolves congruently, and it starts growing with the composition of the nucleus.

!!! warning "The path of the composition is an assumption"
    The equilibrium does not depend on the factor `x_e`; the composition of the solid
    along the path does. None of the public data sets used by the package measures the
    composition of a jarosite during its precipitation: this path cannot be verified.

!!! warning "Known limit: a new end member in an existing phase"
    In a phase that is already present, an end member that is absent starts with a
    fraction of about `n* / n_tot`. Its growth rate, weighted by that fraction, then
    depends on the numerical value of the seed amount `n*`: in the test of this limit
    (hydronium end member in an existing potassium jarosite), dividing `n*` by 100
    halves the amount formed after the same time. A new end member is therefore not
    incorporated in a physical way into an existing phase. Declare an inherited solid
    (an ore) and a new precipitate as two distinct phases, with solids of different names
    for the same mineral ([`mineral_solid`](@ref) with `name`). A rate per phase, shared
    between the end members according to the composition of the solution, is planned.

The mixing model is a subtype of [`MixingModel`](@ref): only [`IdealMixing`](@ref) is
available. The solid is homogeneous: zoned growth, where only the outer layer exchanges
with the solution, is not described. [`phase_amount`](@ref) and
[`phase_composition`](@ref) read the result, and [`total_saturation`](@ref) gives `Ω_tot`
of a solution.

## Reference

```@docs
phase_amount
phase_composition
total_saturation
MultiphaseReactors.consumed_thickness
MultiphaseReactors.thickness
SolidPhase
mineral_solid
formula_solid
SurfaceModel
NoSurface
ConstantSurface
MonoSize
SizeDistribution
RoughSurface
relative_volume
relative_area
max_thickness
SolidSolution
MixingModel
IdealMixing
ln_activity_coefficient
smoothed_composition
```
