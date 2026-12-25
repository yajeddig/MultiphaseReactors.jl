# Observation operators and measured data

A measurement does not see a state variable of the model: it sees a quantity derived
from them. An [`ObservationOperator`](@ref) computes that quantity from a simulation, in
the unit of the measurement, with [`observe`](@ref).

| Measurement | Operator | Definition |
|---|---|---|
| Total dissolved metal | [`TotalConcentration`](@ref) | Sum of the totals of components per kg of water, times a scale. Compared with mg/L under the assumption of one kg of water per litre of solution |
| Redox potential, Nernst | [`NernstPotential`](@ref) | Nernst equation on the activities of a redox couple, constants of the database |
| Redox potential, correlation | [`YuePotential`](@ref), [`NominalPotential`](@ref) | Empirical expression on the nominal ferric/ferrous ratio |
| Acid consumed | [`ReagentAdded`](@ref) | Cumulative amount of reagent added by a pH controller |
| Leaching yield | [`SolidConversion`](@ref) | Fraction of a solid that has dissolved |
| Leaching yield read on the residue | [`ResidueYield`](@ref) | One less the amount of an element held by the solids over what they would hold had they not reacted; for a reactor that is fed and withdrawn |
| Amount of a mineral | [`MineralAmount`](@ref) | Sum of the solids made of a mineral |
| Crystallised fraction | [`CrystallisedFraction`](@ref) | Amount of a solid formed since the start, over a reference amount |
| Induction time | [`InductionTime`](@ref) | Time at which the crystallised fraction reaches a threshold |

## Yield from the leachate and yield from the residue

The yield of a metal is measured in two ways, which a model gives separately:

| Yield | Measured | Operator |
|---|---|---|
| From the leachate | Dissolved metal over the metal of the solid that the solution has seen | [`TotalConcentration`](@ref), with `scale = 100 /` (metal of the feed per kg of water), or per reactor in a closed reactor |
| From the residue | One less the metal left in the solid over the metal of the same solid before leaching | [`ResidueYield`](@ref) |

The two are equal in a closed reactor and in a stirred reactor whose withdrawal takes the
suspension as it is, also for an element that a solid takes back: the iron of a jarosite
is absent from the leachate and present in the residue, and lowers both. They differ:

- by what the solution held of the element at the start, or receives from the solution
  of a feed: the iron of a start-up counts in the leachate only, until it is washed out;
- by the change of the mass of water, when the yield from the leachate is computed from
  a concentration (a fraction of a point in the examples);
- whenever the solid and the solution do not leave the reactor together.

In [`ResidueYield`](@ref) the solids that nucleate and grow are held but never intact:
what they hold lowers the yield.

## Correlation of Yue et al. (2016)

```
E (mV) = -1e-3 T^2 + 0.91 T + 492 + (2.303 R T / F) * 1000 * log10(C_Fe(III),nominal / C_Fe(II),nominal)
```

with `T` in kelvin: 674.42 mV at 25 degC, 678.90 mV at 40 degC (equations 5 and 6 of the
article) and 679.5 mV at 42 degC for a ratio of one. It is
applied to nominal concentrations (the total of each oxidation state), which is its
definition, never to activities.

| Point | What the article states |
|---|---|
| System | Established for H2SO4-Fe2(SO4)3-FeSO4-H2O from 25 to 150 degC (Yue et al., 2014, as cited in the 2016 article). The ranges of iron and acid of that first article have not been read: not verified here |
| Extension | Checked at 25 and 40 degC on leaching and bioleaching solutions holding copper and other metals, nominal ratios from 0.01 to 1000 |
| Recommendation | A validation for each new solution chemistry before use |
| Reference electrode | Potentials against the standard hydrogen electrode **at 25 degC**. A potential expressed against the hydrogen electrode at the temperature of the solution differs by a thermal correction, about 10 mV at 40 degC; the article gives no value at 55 degC. The correction is not applied by the package |

Use in the examples: at 48 and 55 degC the correlation is outside the range where it was
validated, so the Nernst operator is the main one and the correlation is drawn for
information. The potentials published by Hubau et al. (2020) and Mäkinen et al. (2020)
are taken as referred to the hydrogen electrode at the temperature of the solution,
without thermal cell correction: this is deduced from section 2.3 of Yue et al. (2016)
and is not confirmed by these articles. The uncertainty of an observed potential is taken
as +/- 10 mV. A 20 % error on the nominal ratio moves the potential by about 5 mV; the
reverse, a ratio deduced from a potential, is very sensitive.

The Nernst operator and the correlation are two observations of the same solution. They
differ by the speciation of iron and by the activity coefficients, which the correlation
absorbs in its constants.

## Measured data

[`load_series`](@ref) reads the series of a CSV file with one row per point, and
[`deviation`](@ref) gives the root mean square deviation, the bias and the largest
deviation between a simulation and a series.

The data are not part of the package. Their directory is the key `observations` of the
configuration file, or the environment variable `MULTIPHASEREACTORS_DATA`, which takes
precedence ([`observations_path`](@ref)); it can be outside the repository. The digitized
data in `data/experiments` are factual values read on published figures; their notices
give the source and the licence of each article, and the licence of the code does not
apply to them.

## Observations in the configuration file

The `observations` section pairs each measured series with its operator and its
uncertainty; [`load_observations`](@ref) returns them as [`Observation`](@ref)s. This is
what a calibration compares with the model.

```yaml
observations:
  directory: data/experiments/hubau2020/donnees
  metadata: ../metadata.yaml            # relative to the directory
  time_factor: 1.0                      # time of the model per unit of time of the data
  series:
    - name: Eh
      file: fig9_abiotiques_Eh_consommation_H.csv
      series: Eh_abiotique_eau_acidifiee
      operator: {type: nernst, scale: 1000}
    - name: Co
      file: fig10CD_abiotiques_Co_Fe.csv
      series: Co_rendement_abiotique_eau_acidifiee
      operator: {type: total_concentration, components: [Co+2], per: reactor, scale: 157556}
      uncertainty: 1.0                  # optional: overrides the metadata
```

| Operator `type` | Keys |
|---|---|
| `nernst` | `scale` |
| `yue` | none (couple of the file) |
| `total_concentration` | `components`, `scale`, `offset`, `per: water` (mol/kg of water, default) or `reactor` (mol in the reactor). With `offset: 100` and `scale: -100 / c0`: percentage of an initial concentration `c0` that has left the solution |
| `reagent_added` | `controller`, `scale`, `offset` |
| `solid_conversion` | `solid`, `scale` |
| `solid_amount` | `solid`, `scale`, `offset` |
| `mineral_amount` | `mineral`, `scale`, `offset` |
| `residue_yield` | `element`, `scale`, optional list of `solids` (all of them by default) |
| `biomass` | `solid` (default `Biomass`; the imposed profile when there is no such solid), `scale` |
| `crystallised_fraction` | `solid`, `normalisation` (`equilibrium` by default, `final`, or a time), `scale` |
| `induction_time` | `solid`, `threshold`, `normalisation`, `scale` |

The uncertainty of a point is given by the series (`uncertainty`: a number, or
`{resolution, minimum}`) or by the block `observation_uncertainty` of the metadata file:

```yaml
observation_uncertainty:
  pixels: {default: 2, ok: 2, marqueur_pale: 4}      # reading error per status of the point
  series:                                            # by prefix of the name of the series
    Eh_abiotique: {resolution: 1.3, minimum: 10.0}   # unit per pixel, floor
    Fe_abiotique: {resolution: 11.6}
```

`sigma = max(minimum, pixels(status) * resolution)`. For digitized figures this is the
reading error only: the analytical error of the measurement is not in it unless a
`minimum` states it (10 mV for a potential).

A quantity measured over several orders of magnitude (cell counts, gene copies) is
observed in decades with `log10: true` on the operator: the measured values are
converted to their decimal logarithm and the residual is
`(log10(model) - log10(measured)) / uncertainty`, the `uncertainty` of the series being
required and in decades (0.3 for gene copies, for instance).

```yaml
- name: copies
  file: copies.csv
  series: copies_N55
  operator: {type: biomass, scale: 5.0e-4, log10: true}    # copies in the reactor -> per mL
  uncertainty: 0.3
```

## Crystallisation: fraction and induction time

A curve of crystallisation (the area of a diffraction peak, a turbidity) is a fraction
`alpha(t) = (n(t) - n(0)) / (n_ref - n(0))` of a solid, and what it is divided by is part
of the observation. [`CrystallisedFraction`](@ref) has three normalisations:

| `normalisation` | `n_ref` | Depends on |
|---|---|---|
| `equilibrium` (default) | Amount at equilibrium with the solution, computed by the package ([`equilibrium_amount`](@ref)) | The solubility of the model, not the simulated duration |
| `final` | Amount at the end of the simulation | The simulated duration, which must be that of the measurement: the fraction is one at the end whatever the model |
| a time | Amount at that time, in the time unit of the simulation | That time: the fraction is one there whatever the model |

A measured curve divided by its last point equals the fraction by the equilibrium only
if the crystallisation was complete at that point. Otherwise it is compared with the
model normalised at the time of that point, and it then carries no information on how
much has formed, only on the shape of the curve.

[`InductionTime`](@ref) is the time, from the start of the simulation, at which this
fraction first reaches a `threshold`, which stands for the detection limit of the
measurement. It is read on the continuous interpolation of the solution, so that it
varies smoothly with the parameters. The series holds one point per experiment: its
value is the measured time, in the time unit of the simulation times `scale`, and its
time is not used (0 by convention). Observed with `log10: true`, its residual is in
decades.

```yaml
- name: t_ind
  file: induction_times.csv
  series: t_ind_50mM_21C
  operator: {type: induction_time, solid: Gypsum, threshold: 0.02, log10: true}
  uncertainty: 0.1
```

Two points of method:

- If the threshold is not reached at the end `t_end` of the simulation, where the
  fraction is `alpha_end`, the operator returns `t_end * (threshold / alpha_end)^(1/4)`:
  the fraction starts as the fourth power of time at constant supersaturation (see
  [Reactor model](reactor.md), "Precipitation: two laws"). The value joins `t_end`
  when the threshold is just reached, which keeps the objective of a calibration
  continuous; it is an extrapolation, to be avoided by a simulation that lasts long
  enough. When nothing has formed at the end there is no induction time: the
  observation fails, and a calibration counts the simulation as failed.
- The threshold is a number of the configuration. It can be a calibration parameter,
  designated by its path, `observations/series/t_ind/operator/threshold`: the operators
  are then read again for each set of values. A calibrated threshold is correlated with
  the kinetic constants, since the time to reach a fraction varies as its fourth root:
  fix it from the detection limit of the measurement when that limit is known.

## Mineralogy against chemical analysis

An automated mineralogy (masses of minerals) and a chemical analysis of the same material
rarely agree once the minerals are given their formulas. [`reconcile_mineralogy`](@ref)
finds the positive masses of the minerals that best agree with both, by weighted least
squares: the masses of the mineralogy are a prior with a relative standard deviation
(30 % by default), and each analysed quantity (an element, or a form of an element such
as sulfide sulfur) is an equation weighted by its analytical uncertainty. A mineral
without prior is a phase that the mineralogy does not report: the analysis alone sets its
mass.

```julia
result = reconcile_mineralogy("data/experiments/hubau2020/mineralogy.yaml")
result.mass          # reconciled masses
result.deviation     # relative deviation from the masses given
result.residual      # (computed - measured) / sd of each analysed quantity
```

The result shows the masses given and reconciled, and for each analysed quantity what
the masses given and the reconciled ones amount to. A large residual after reconciliation
means that no combination of the minerals of the file holds that quantity: a phase or a
composition is missing. The format of the file is in the documentation of the function.

## Reference

```@docs
ObservationOperator
observe
TotalConcentration
NernstPotential
NominalPotential
YuePotential
ReagentAdded
SolidConversion
SolidAmount
MineralAmount
ResidueYield
CrystallisedFraction
InductionTime
equilibrium_amount
BiomassAmount
Log10Of
reconcile_mineralogy
MineralReconciliation
ObservationSeries
load_series
observations_path
deviation
Observation
load_observations
```
