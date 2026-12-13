# Calibration and sensitivity

A calibration problem is entirely described by the configuration file: the model, the
measured series with their operators and uncertainties (`observations`), and the numbers
of the file that are calibrated or varied (`calibration`). Nothing is built in Julia.

```yaml
calibration:
  parameters:
    - {name: sulfide, path: solids/Pyrite/dissolution/k_ref, bounds: [1.0e-3, 1.0], scale: log}
    - {name: sulfur, path: solids/Pyrite/dissolution/coproducts/S(alpha), bounds: [0.0, 0.72],
       scale: linear, calibrate: false}
```

| Key | Meaning |
|---|---|
| `path` | Where the number is in the file: keys separated by `/`, the entry of a list designated by its `name`. A number of an observation operator can be designated too (`observations/series/t_ind/operator/threshold`) |
| `bounds` | `[lower, upper]`; the value of the file must be inside |
| `scale` | `log` (default) or `linear`: scale on which the parameter is varied |
| `calibrate` | `false` for a parameter kept at its value in the calibration and only varied in the sensitivity analysis |
| `prior` | `{center, sd}`: Gaussian prior, see below |
| `targets`, `value` | Instead of `path`: a list of `{path, offset, factor}`. The parameter, whose starting value is `value`, sets each of these numbers to `offset + factor * value`: a quantity shared between two solids, a content that appears in a formula and in an equation. Several parameters can have a target on the same number, which then takes the sum of their contributions (a quantity shared between three solids by two parameters); with `minimum` on a target, the file is refused if that number can fall below it within the bounds |

```julia
problem = CalibrationProblem(load_config("config.yaml"), (0.0, 24.0))
result = calibrate(problem)
profile = likelihood_profile(problem, result, "sulfide")
screening = morris(problem)
indices = sobol(problem; samples = 256)
```

The model is rebuilt from the file for every set of values ([`with_values`](@ref)); the
database is read once. No optimisation or sensitivity package is needed: the algorithms
below are short and are part of the package.

## Objective and uncertainties

The residual of a point is `z = (model - measurement) / uncertainty`, with the
uncertainty given with the data. The key `weighting` of the `calibration` section says
what the calibration does with it.

| `weighting` | Objective | Use |
|---|---|---|
| `estimated` (default) | `sum_k (n_k ln(s_k^2) + SSR_k / s_k^2)`, with `SSR_k` the sum of `z^2` over the `n_k` points of group `k` and `s_k^2 = max(1, SSR_k / n_k)` | The given uncertainties are only a floor (reading error of a digitized figure): one scale factor `s_k` per group of observations is estimated from the residuals |
| `reading` | `sum z^2` | The given uncertainties are the measurement errors |

With `estimated`, the objective is the concentrated likelihood: when the model does not
fit within the given uncertainties it is `sum_k n_k ln(SSR_k / n_k)` up to a constant, so
that each measured quantity counts by its relative misfit, whatever its unit and its
reading error. A group is a series, or several series that share the key `group` (the
same quantity measured in several tests). A group of less than 10 points keeps its
given uncertainties: a variance estimated from so few points is unstable. Without this, intervals computed with
uncertainties ten times too small would be far too narrow.

A parameter can carry a Gaussian prior, which adds its residual to the objective:

```yaml
- name: acidity
  path: reactions/oxidation by oxygen/law/k_ref
  bounds: [0.325, 6.5]
  prior: {center: 2.76, sd: 0.3}     # on log10(value / center) for a logarithmic scale
```

## Calibration

[`calibrate`](@ref) is a Levenberg-Marquardt method on the transformed parameters,
projected on the bounds. A simulation that fails counts as a rejected step. With
derivatives by finite differences, a simulation that fails at a shifted point is run
again with another step (twice the step, half of it, the opposite side, three times,
twice on the opposite side, within the bounds); the calibration stops only when every
step fails for a parameter, or when the simulation fails at the point itself.

| Output | Content |
|---|---|
| `values`, `at_bound` | Calibrated values; whether each ended on a bound |
| `intervals` | 95 % intervals from the linearised model at the optimum, with the estimated uncertainties (or, with `reading`, a residual variance estimated by `objective / (n - p)`) |
| `scales` | Factor on the given uncertainties of each group |
| `correlation` | Correlation of the estimates: values close to +/- 1 mean that the data only determine a combination of the two parameters |
| `series` | Deviation per series (root mean square in the unit of the measurement, weighted sum of squares) |
| `aic`, `bic` | `objective + 2 q` and `objective + q ln(n)`, `q` being the number of parameters plus the number of scale factors above 1 (with `reading`: `n ln(objective / n) + 2 p` and `+ p ln(n)`): comparison of models that do not have the same number of parameters |

The intervals of the linearised model are optimistic when the model is far from linear
or a parameter is on a bound (no interval is given then). The likelihood profiles are
the reference.

With `polish = true` the iterations are followed by a pattern search without
derivatives, for objectives too rough for finite differences. In example 3 the
Levenberg-Marquardt iterations stop on points that a simple move of one parameter
improves by a fifth, with the on-off pH controller (whose additions make the acid
consumed a staircase) as with the continuous regulation: use the continuous regulation
in a calibration (no event, simulations twice as fast), and the pattern search as well.

The problem passes its options to `simulate`, among them the tolerance of the solver:
`CalibrationProblem(config, tspan; reltol = 1.0e-4)`. With the default of 1e-6, some
parameter sets of example 3 take 20 000 steps and 40 s, where 1e-4 takes 400 steps and
gives the same curves to three digits: when a dissolved species is held as a trace by
two fast reactions, the solver follows it to the relative tolerance asked. The
calibrations, profiles and sensitivity analyses of that example run at 1e-4.
[`calibration_objective`](@ref) evaluates the objective at given values: with a problem
built at the tighter tolerance, it checks a calibrated set, or the points of a profile
(each point keeps its `estimates`), at that tolerance.

The method is local. [`multistart`](@ref) simulates points drawn within the bounds and
runs the calibration from the values of the file and from the best of these points:
results that end on clearly different objectives reveal local minima. A start from which
the calibration cannot proceed, because the simulations fail around it, is set aside and
counted (`failed`); an error is raised only when every start fails. The points are drawn
within the bounds: a minimum that lies on a bound, at the corner of a flat valley, can be
missed, and a likelihood profile that goes below the calibrated objective shows it.

## Derivatives

| Method | When |
|---|---|
| Automatic differentiation (ForwardDiff) through the simulation | Every calibrated parameter is a coefficient of the stoichiometry (a `coproducts` entry), no pH controller, no event whose date depends on the state in the simulation at the values of the file, operators read on the state (`total_concentration`, `solid_conversion`) |
| Finite differences (forward, relative step `1e-3` on the transformed parameter) | Otherwise |

[`gradient_method`](@ref) makes the choice and logs it with its reasons; `gradient` forces
it. Rate constants are not differentiated automatically: the rate laws store plain
numbers, and a model with events whose dates move with the parameters would give a
derivative without the term of the shift of the dates (see
[Reactor model](reactor.md)). The noise of the finite differences is that of the solver
tolerance over the step: tighten `rtol` before reducing the step.

## Likelihood profiles

[`likelihood_profile`](@ref) fixes one parameter at values spread across its bounds (or
across an interval, `within = (low, high)`) and calibrates the others again each time.
The interval is where the objective stays below `minimum + 3.84` (with `reading`:
`minimum * (1 + 3.84 / (n - p))`).

By default every point starts from the calibrated values. When the calibrations depend
on their start (a narrow valley, local minima), the objectives found are only upper
limits of the profile, and they are not monotonic from a point to its neighbour: use
`continuation = true`. The points are then visited outwards from the calibrated value,
each starting from the estimates of the previous one, then back from each end, and the
best of the two passes is kept.

| Shape of the profile | Reading |
|---|---|
| Rises on both sides inside the bounds | Identifiable; the interval is the uncertainty |
| Flat on one side up to the bound | Not bounded on that side by the data: only a limit |
| Flat everywhere | Not identifiable with these data |

## Sensitivity analysis

Every parameter of the `calibration` section is varied across its bounds on its scale,
including those with `calibrate: false`. The outputs are the weighted sum of squares of
each series and the objective of the calibration without the priors (`total`).

| Method | Cost | Result |
|---|---|---|
| [`morris`](@ref) | `trajectories * (k + 1)` simulations | `mu_star`: influence; `sigma`: non-linearity or interactions. A screening: ranks the parameters, cheap |
| [`sobol`](@ref) | `samples * (k + 2)` simulations | First-order index (share of the variance due to the parameter alone) and total index (with its interactions), with bootstrap 95 % intervals |

Two indices are distinguished only if their intervals do not overlap; otherwise more
samples are needed. Both functions also accept any function of a point of the unit cube
(`sobol(f, k)`), which is how they are tested against the analytical indices of the
function of Ishigami. The simulations run on the threads of the session (`julia -t 4`).

## Several tests together

A [`JointProblem`](@ref) calibrates several tests at once: one objective over several
configurations, each with its own observations, interval and solver options. A parameter
is shared between the tests (it sets the same number, or several, in each configuration)
or proper to one test. The file of the campaign maps every series to a group of
uncertainty: with estimated uncertainties the series of a group share their scale factor
(the same quantity measured in several tests of a laboratory, for instance). A group
cannot mix units or kinds of observation operator; a group of less than 10 points keeps
its given uncertainties. The tests are simulated on the available threads and the
derivatives are taken by finite differences.

`calibrate`, `multistart`, `likelihood_profile`, `calibration_objective`, `morris` and
`sobol` accept a joint problem as they accept a single one
([`AbstractCalibrationProblem`](@ref)). The names of its series are those of the tests
followed by the names of the series (`"A: iron"`).

```yaml
trials:
  - {name: A, config: a.yaml, tspan: [0, 14]}
  - {name: B, config: b.yaml, tspan: [0, 24]}
uncertainty_groups:
  Eh: ["A: Eh", "B: Eh"]
  Co: ["A: Co", "B: Co"]
parameters:
  - name: rate                  # shared
    bounds: [1.0e-7, 1.0e-5]
    targets: [{path: solids/Pyrite/dissolution/k_ref}]
  - name: soluble               # one per test: soluble[A], soluble[B], fraction of the cobalt
    per_trial: [A, B]
    value: 0.2
    bounds: [0.0, 0.5]
    scale: linear
    targets: [{path: solution/recipe/CoSO4, factor: 0.00033}]     # mol/kg per unit of fraction
    prior: {center: {A: 0.19, B: 0.23}, sd_relative: 0.2}
```

A shared rate constant and its activation energy are two shared parameters that set
`k_ref` and `Ea` of the law in every configuration, each at its own temperature, with the
same `T_ref`.

The numbers that a parameter sets take its value in every test as soon as the campaign is
read: its `value`, or without one the number of the first test concerned. This holds for
a parameter that is not calibrated (`calibrate: false`), which is how a campaign holds a
number at another value than that of the configurations.

## Reference

```@docs
CalibrationParameter
CalibrationProblem
CalibrationResult
calibrate
multistart
gradient_method
residuals
series_deviations
with_values
likelihood_profile
calibration_objective
morris
sobol
AbstractCalibrationProblem
Trial
JointProblem
load_campaign
```
