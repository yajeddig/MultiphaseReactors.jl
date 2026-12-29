# Changelog

Changes of the package from one version to the next. While the version is below 1.0, a
change that is not compatible with the previous version raises the second number.

## 0.2.0

### Breaking changes

- **Dependencies.** The bounds are restricted to the versions that are tested:
  `SciMLBase` 3.62 and above (2 and 3 before), `OrdinaryDiffEqRosenbrock` 2.8 and above
  and `OrdinaryDiffEqBDF` 2.5 and above (1 and 2 before), `ForwardDiff` 1.4 and above
  (1 before). An older interface of the solvers raises an explicit error. Two
  dependencies are added: `PrecompileTools` (1.2.1 and above) and `LinearSolve` (5.21
  and above). The test suite passes with every dependency at its lowest version.
- **Events that occur together.** State events whose conditions cross zero at the same
  time are all applied, in the order of their declaration; only the first one was. A
  condition that crosses zero in the direction that has no effect stops the step and
  saves the state there, without modifying it. Two dated events at the same time give
  one saved state before them and one after, instead of two pairs.
- **Maintenance of the biomass.** The substrate consumed per unit of biomass is
  `μ / Y + m_s S / (K_s + S)` instead of `μ / Y + m_s`: the maintenance follows the
  saturation of the substrate. Every model that declares a `maintenance` changes; a
  model without one gives the same result.
- **Changes of rate.** The rates of the feeds and of the withdrawal are held by the state
  of the simulation and changed by an event at the date of each change. A model with
  such a change takes other steps and its result moves within the tolerance of the
  solver; the state is saved before and after each change. `reactor_rhs!` reads these
  rates from the runtime of its simulator, not from the time.
- **Models above 256 unknowns.** The linear systems of the solver are factorised by a
  routine written in Julia whatever their size: the last digits of the result of such a
  model change. Up to 256 unknowns nothing changes.

### New features

- **Solids brought by a feed or by a dose**: `feed_solids`, configuration keys `stream`
  and `solids`, triggers `continuous` and `dated`, a withdrawal that `follows` a feed.
  Outputs by mineral: `mineral_amount`, `unreacted_amount`, and the observation operators
  `MineralAmount` and `ResidueYield`.
- **Age classes** of the solids that a feed brings (`AgeClasses`, configuration key
  `cohorts`, `tail_share`): the particles are followed by the window of feeding in which
  they came, instead of joining one population per solid.
- **Example 7**: a mini-pilot fed continuously, then run in batch, predicted with the
  parameters of example 5 without any change.
- **Compilation.** The solver is compiled once for all models, and a workload is
  precompiled with the package: the first simulation of examples 2 to 6 takes 1 to 5 s
  instead of 35 to 133 s.
- **Result of a simulation**: `repairs`, the number of steps after which the species of
  a component present as a trace were recomputed from its total.
- **Tests**: two levels of the test suite (`MR_TEST_LEVEL`), `fast` by default.

### Fixes

- A simulation that starts far from the origin of times no longer stops at its first
  step.
- A step that leaves the species of a component present as a trace without relation to
  its total no longer stops the integration ("Unstable"): they are recomputed from the
  total.
- The solver no longer shortens its steps before a change of rate of a feed or of the
  withdrawal, and a solid fed from a date holds nothing at that date.
- The events of one date tell the solver once whether the state was modified: an event
  that modifies nothing no longer undoes the declaration of the one before it.
- Simulations of more than 256 unknowns run side by side no longer slow each other down
  (the threads of the MKL library are no longer used).
- Examples 3 and 4: every configuration file builds alone, and the numbers set by linked
  parameters are those of their parameters.

## 0.1.0 (2026-12-13)

First public version.
