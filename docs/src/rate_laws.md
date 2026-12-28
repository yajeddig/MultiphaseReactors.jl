# Rate laws

Part of the [Reactor model](reactor.md).

| Law | Type | Expression |
|---|---|---|
| Constant | [`ConstantRate`](@ref) | `R = value` |
| Mass action in solution | [`MassActionRate`](@ref) | `r = k W prod(m_i^p_i)` |
| Mass action, nominal | [`NominalMassActionRate`](@ref) | `r = k(T) W prod(C_g^p_g)` on total concentrations |
| Electrochemical | [`ElectrochemicalRate`](@ref) | `R = k(T) (a_ox / a_red)^n` |
| Electrochemical, nominal | [`NominalRatioRate`](@ref) | `R = k(T) (C_ox / C_red)^n` on total concentrations |
| Affinity (transition state theory) | [`TransitionStateRate`](@ref) | `R = k(T) prod(a_i^p_i) (1 - Ω^θ)^η` |
| Precipitation, threshold and empirical delay | [`PrecipitationRate`](@ref) | `r = k(T) W (Ω^(1/ν) - 1)^n f_ind` |
| Precipitation, nucleation and growth | [`NucleationGrowthRate`](@ref) | `dN/dt = J W`, `r = k_g(T) A_c (Ω^(1/ν) - 1)^g + n_0 J W`, with `J = A_n(T) exp(-B_n(T) / ln(Ω)^2)` |
| Generic | [`GenericRate`](@ref) | `r = s k(T) [W] prod(a_i^n_i) prod(m_i^q_i) prod(C_g^p_g) prod(c_j(t)^s_j) (1 - Ω^θ)^η`, the `c_j(t)` being concentrations imposed in time |

A law is a subtype of [`RateLaw`](@ref) with a method of [`rate`](@ref). A reaction
carried by the surface of a solid uses a rate per unit of surface; the others a total
rate.

The generic law is assembled from its factors in the configuration file, each optional:
orders on activities, on molalities and on nominal concentrations, an affinity term, a
sign. It gives the same rates as the other laws of the table (tested, the induction time
of the precipitation excepted) and stays a list of numbers that a calibration can reach.
A law that does not fit this form is written in Julia and registered under a name with
[`register_rate_law`](@ref); the configuration files then use it like the others.

## Precipitation: two laws

A solid that precipitates takes one of two laws ([`PrecipitationLaw`](@ref)).

| | Threshold and empirical delay | Nucleation and growth |
|---|---|---|
| Type, key of the configuration | [`PrecipitationRate`](@ref), `law: nucleation` | [`NucleationGrowthRate`](@ref), `law: nucleation_growth` |
| Start | When `Ω` exceeds `omega_critical`, then a factor `f_ind` that rises around a fixed delay | Crystals form at the rate `J`, which vanishes at saturation with all its derivatives: no threshold, no delay |
| Rate | Per kg of water, without surface | On the surface of the crystals present |
| States of the solid | Its amount | Its amount `n` and its number of crystals `N` |
| Seeding | Not described | `N` and `n` at the start |
| Induction time | A parameter: the same at every supersaturation, or of the classical form `t exp(B / ln(Ω)²)` on the saturation ratio at the start of the reaction, with an activation energy (`induction_barrier`, `induction_energy`) | A result, shorter when the supersaturation is higher |

The first law is empirical: a constant delay does not carry from one supersaturation to
another. Example 6 confronts both laws with curves of crystallisation of gypsum: the
second one gives how the induction time depends on the supersaturation and on
temperature but not the shape of the curves, the first one the reverse. The second one is written as follows, `W` being the mass of water and `V_m` the
molar volume of the solid:

```
Ω     = IAP / K
J     = A_n(T) exp(-B_n(T) / ln(Ω)²)                 crystals per kg of water and per unit of time
dN/dt = J W
dn/dt = k_g(T) A_c (Ω^(1/ν) - 1)^g + n_0 J W
A_c   = (36π)^(1/3) V_m^(2/3) N^(1/3) n^(2/3)        N spheres of the same size holding n mol
```

| Point | Choice |
|---|---|
| Saturation | The nucleation is written on the logarithm of the whole ratio `IAP / K`, and the growth on `Ω^(1/ν)`, as in the reviews of Reiss et al. (2021, eq. 1, 3 and 8) and of Bergwerff and van Paassen (2021, eq. 2, 3 and 9): published values of `B_n` compare directly |
| Temperature | `A_n` and `k_g` each have their activation energy. `B_n` varies as `(T_ref / T)^3` (classical nucleation theory, with a constant interfacial tension), without any parameter |
| Nuclei | A nucleus is a sphere of diameter `nucleus_size` (1 nm by default) that holds `n_0` mol. Without that term the solid would stay at zero, since its surface is zero with it. The classical theory makes the size of the nucleus vary with the supersaturation: here it is fixed. Its value hardly matters while it is small: on gypsum precipitating in a closed reactor (50 to 150 mmol/kg), the time at which 2 % of the solid has formed moves by less than 0.3 % from 0.3 to 10 nm, and by 6 % at most with 100 nm |
| Order | `g` is at least 1: below, the derivative of the rate is not bounded at saturation |
| Below saturation | The growth term is negative: the crystals shrink together, their number is constant, and the solid disappears with its crystals at the exhaustion threshold (event `:exhaustion`). It nucleates again, from no crystal, when the solution is supersaturated again |
| Withdrawals | The crystals leave with the solid, in the same proportion |
| Solver | The equation of `N` is weighted by the amount of a crystal of `reference_size` (1 µm by default): it is then in mol, like the others ([`MultiphaseReactors.equation_weights`](@ref)). A solid absent at the start is followed from its first nucleus: its absolute tolerance is that of one nucleus, so that the relative tolerance rules over the twenty orders of magnitude of its growth |

Spheres of the same size are a closure of the package: it is in neither review. At
constant supersaturation and without seeds, with `K = k_g (Ω^(1/ν) - 1)^g`,

```
n(t) = (9π/16) V_m² K³ J W t⁴        spheres of the same size (the package)
n(t) = (π/3)   V_m² K³ J W t⁴        each crystal with the size of its age
```

so the closure gives 27/16 as much solid as crystals that keep the size of their age,
with the same law in `t⁴`. Calibrated parameters absorb that factor (19 % on `k_g`).
The time at which a given amount is reached then varies as `(J K³)^(-1/4)`: it is not
proportional to `1 / J`, and a slope of the logarithm of an induction time against
`1 / ln(Ω)²` is `B_n / 4` in that regime, not `B_n`.

**What the amount of solid can identify.** With crystals of the same size the growth
term is `k_g N^(1/3) n^(2/3)` times a function of the solution, and `N` is proportional
to `A_n`. Multiplying `A_n` by `x³` and dividing `k_g` by `x` multiplies `N` by `x³` and
leaves `n(t)` unchanged, whatever the reactor, as long as the mass of the nuclei
themselves is negligible. Likewise at any temperature for `Ea_n + 3 Ea_g`. A measurement
of the amount of solid, or of the solution, therefore sees the nucleation and the growth
through `A_n k_g³` and `Ea_n + 3 Ea_g` only: one of each pair is to be fixed in a
calibration, and separating them takes a measurement of the number or of the size of the
crystals, or a seeded test, where the growth is observed alone.

**Mass of the nuclei.** That invariance holds while the solid is made by the growth of
its crystals. [`nuclei_fraction`](@ref) gives the share of the amount of a solid that is
the mass of its nuclei, `n_0 N / n`. When it is not small (a growth constant very low and
a nucleation very high), the solid is made of its nuclei, whose size is a convention:
[`simulate`](@ref) warns when the share exceeds 1 % at the end of a simulation.

[`crystal_count`](@ref) reads the number of crystals of a simulation. In a solid solution
the phase has one number of crystals, formed on its total saturation with the composition
of its nucleus, and every end member grows on the surface of the crystals of the phase at
its own rate, weighted by its mole fraction as with the other law: the equilibrium is the
same.

## Stoichiometry of a dissolution

[`dissolution`](@ref) takes, in this order:

| Order | Source | When |
|---|---|---|
| 1 | Equation written in the file (`stoichiometry`), checked for the elements and the charge | Always, if given |
| 2 | Reaction of the database | Mineral of the database without coproduct |
| 3 | Balance of the elements and of the charge on the components | If it has a single solution; otherwise an error asks for the equation |

With ferrous and ferric iron among the components the balance of a sulfide has a single
solution, in which ferric iron is the oxidant: `FeS2 + 14 Fe+3 + 8 H2O -> 15 Fe+2 + 2
SO4-2 + 16 H+`, or `FeS + 2 Fe+3 -> 3 Fe+2 + S0` with elemental sulfur as coproduct. Any
other pathway is written: an equation can be declared `open` when it takes elements
from outside the reactor (the oxygen of a gas), which are then counted as inputs, as for
[`aqueous_reaction`](@ref). Solid coproducts, such as elemental sulfur for a sulfide with
a sulfate yield below one, are given with `coproducts` (their coefficients are then
parameters of the model) or in the equation.

## Parallel pathways

A solid can dissolve by several reactions at once, each with its law, its stoichiometry
and its coproducts: they share the surface of the solid, their rates add up, and the
exhaustion of the solid stops them all. A reaction in solution can also form a solid, or
consume a solid without surface.

Sulfides soluble in acid (pyrrhotite, sphalerite, altered iron sulfides) release hydrogen
sulfide. The package has no reduced sulfur among its components yet, redox couples being
decoupled: the acid pathway is written with the oxidation of the hydrogen sulfide by
oxygen included, `FeS + 2 H+ + 1/2 O2 -> Fe+2 + S0 + H2O`, as if it were instantaneous.
The hydrogen sulfide that leaves with the gas, or that reduces ferric iron, is therefore
not described: this needs the gas phase and a sulfide component, planned together.

## Reference

```@docs
KineticReaction
StoichiometryTerm
dissolution
precipitation
aqueous_reaction
mineral_constants
RateLaw
RateContext
rate
arrhenius
ConstantRate
MassActionRate
NominalMassActionRate
ElectrochemicalRate
NominalRatioRate
GenericRate
ImposedConcentration
register_rate_law
ValidityDomain
law_domains
imposed_domains
ProportionalControlRate
TransitionStateRate
PrecipitationLaw
PrecipitationRate
fast_equilibrium
NucleationGrowthRate
MultiphaseReactors.nucleation_rate
MultiphaseReactors.crystal_rates
MultiphaseReactors.crystal_surface
MultiphaseReactors.crystal_amount
crystal_count
nuclei_fraction
```
