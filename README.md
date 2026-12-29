# MultiphaseReactors.jl

[![CI](https://github.com/yajeddig/MultiphaseReactors.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/yajeddig/MultiphaseReactors.jl/actions/workflows/CI.yml)
[![License: AGPL v3](https://img.shields.io/badge/License-AGPL_v3-blue.svg)](LICENSE)

> **Status: under development (version 0.2.0).** The package is at an early stage and its
> interface is not stabilised. What is implemented but not confronted with data is listed
> in the [known limits](docs/src/limits.md); what changes from one version to the next,
> in [`CHANGELOG.md`](CHANGELOG.md).

`MultiphaseReactors.jl` is a Julia package for the dynamic simulation of reactive
multiphase stirred reactors:

![Stirred multiphase reactor](docs/src/assets/reactor_schematic.svg)

| Phase | Content | Treatment |
|---|---|---|
| Aqueous | Solvent and dissolved species (free ions, complexes) | Equilibrium speciation, activity coefficients |
| Solids | Pure phases and solid solutions | Kinetic dissolution and precipitation, nucleation, induction time |
| Gas (planned) | O2, CO2, N2, ... | Gas-liquid transfer or equilibrium |
| Biomass (optional) | Pseudo-species | Monod/Pirt kinetics as source terms |

Operating modes: batch, semi-batch, continuous, and switching between them during a
simulation.

The model is generic. The chemistry is described in YAML configuration files and the
thermodynamic data come from a database ([Thermoddem](https://thermoddem.brgm.fr), BRGM).
The code contains no hard-coded species or reaction. Bioleaching of sulfide minerals is
the first application case.

## Features

![Features](docs/src/assets/features.svg)

## Current state

| Module | Content | State |
|---|---|---|
| `database` | Thermoddem XML loader, species selection, `log K(T)` | Implemented |
| `chemistry` | Components, stoichiometric matrices, change of basis | Implemented |
| `activity` | Ideal, Davies and B-dot models | Implemented; B-dot verified against PHREEQC, reliable up to an ionic strength of about 1 mol/kg |
| `speciation` | Equilibrium speciation, initial solution, pH, Eh, saturation indices | Implemented, verified against PHREEQC |
| `solids`, `kinetics`, `reactor`, `solve` | Reactor: surface models, rate laws, solid solutions, feeds, regulations, events, balance checks | Implemented, verified on analytical cases and against PHREEQC; confronted with published tests in examples 3 to 5 |
| Solid feed | Solids brought by a feed or by a dose: one population per solid, or age classes that follow the particles by window of feeding | Implemented; verified on a reduced model and against a quadrature, confronted with a mini-pilot in example 7 |
| Precipitation | Two laws: a threshold with an empirical delay, or nucleation and growth on the surface of the crystals, whose number is a state | Implemented; the second one verified on closed forms and confronted with curves of crystallisation of gypsum (example 6): it gives their induction times, not their shape |
| Biology | One biomass with Monod-Pirt kinetics, or an imposed biomass | Implemented; no lag phase, dissolved oxygen imposed |
| Mineralogical reconciliation | Masses of the minerals reconciled with an elemental analysis | Implemented |
| `io` | YAML configuration reader | Implemented (chemistry, initial solution, reactor, biology, observations, campaigns) |
| `observe` | Observation operators, measured series and their uncertainties | Implemented |
| `calibrate` | Weighted least squares calibration of one or several tests, likelihood profiles, Morris and Sobol analyses | Implemented, applied to published tests in examples 3 to 6 |
| `gas` | Gas phase, gas-liquid transfer | Planned |

The examples are not a validation of the package: each README says what its test
establishes and what it leaves open. The known limits are in
[`docs/src/limits.md`](docs/src/limits.md).

The design specification, in French, is in [`docs/SPEC_V3.md`](docs/SPEC_V3.md).

## Installation

Julia 1.10 or later. The package is not registered. From the Julia REPL:

```julia
using Pkg
Pkg.add(url = "https://github.com/yajeddig/MultiphaseReactors.jl")
```

## Quick example

From a clone of the repository:

```julia
using MultiphaseReactors

config = load_config("examples/01_fe_so4_speciation/config.yaml")
state = initial_state(config)        # equilibrium speciation of the solution

pH(state)                            # 1.5
Eh(state, config.redox_couple)       # 0.646 V
saturation_indices(state)            # gypsum and jarosite end members
```

## Examples

| Example | Content |
|---|---|
| [`01_fe_so4_speciation`](examples/01_fe_so4_speciation) | Speciation of an iron sulfate solution, compared with PHREEQC |
| [`02_jarosite_solid_solution`](examples/02_jarosite_solid_solution) | Precipitation of a jarosite with four end members as a solid solution |
| [`03_hubau_abiotic_leaching`](examples/03_hubau_abiotic_leaching) | Calibration of a leaching model on a published test without inoculum, with likelihood profiles and a sensitivity analysis |
| [`04_hubau_bioleaching`](examples/04_hubau_bioleaching) | Joint calibration of several bioleaching tests at three temperatures, with shared and per-test parameters |
| [`05_makinen_pulp_density`](examples/05_makinen_pulp_density) | Calibration at one pulp density and prediction of another, read against a criterion written beforehand. The prediction fails in both directions |
| [`06_gypsum_nucleation_growth`](examples/06_gypsum_nucleation_growth) | Two precipitation laws calibrated on eight published curves of crystallisation of gypsum. One gives the induction times, the other the shape of the curves |
| [`07_makinen_minipilot`](examples/07_makinen_minipilot) | A reactor fed continuously with pulp, then run in batch, predicted with the parameters of example 5 without any change. The prediction fails: the biomass is washed out |

## Documentation

Published at <https://yajeddig.github.io/MultiphaseReactors.jl/> (development version).
Its sources are in [`docs/src`](docs/src); build it with
`julia --project=docs docs/make.jl`. Two pages to read before using a result:
[known limits](docs/src/limits.md) and [verification](docs/src/verification.md). The
sources cited, with their DOI and how each was read, are in
[references](docs/src/references.md).

## Data

- `data/thermoddem/`: Thermoddem database (BRGM), XML export and PHREEQC file,
  redistributed under the Licence Ouverte / Open Licence Etalab 2.0. See
  [`data/thermoddem/NOTICE`](data/thermoddem/NOTICE).
- `test/fixtures/phreeqc/`: reference results computed with PHREEQC, regenerated by
  [`tools/phreeqc`](tools/phreeqc).
- `data/experiments/`: values digitized from two published articles (Hubau et al. 2020,
  Mäkinen et al. 2020), with their metadata. **These values are not covered by the
  licence of the package**; each directory has a `NOTICE` file with its source and the
  licence of the article. See [`data/experiments/README.md`](data/experiments/README.md).

## License

Copyright (c) 2026 Younes AJEDDIG.

This program is free software, distributed under the terms of the
[GNU Affero General Public License v3.0 only](LICENSE) (`AGPL-3.0-only`).

Commercial licensing available. See [`COMMERCIAL.md`](COMMERCIAL.md). Both licenses cover
the software and exclude `data/experiments`. The calibrated parameters stored with the
examples illustrate the method on published tests: they are not guaranteed sets of
parameters.

Contributions: see [`CONTRIBUTING.md`](CONTRIBUTING.md).

## Citation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25159714.svg)](https://doi.org/10.5281/zenodo.25159714)

To cite the package, use [`CITATION.cff`](CITATION.cff) (the "Cite this repository"
button of GitHub):

> Ajeddig Y. (2026). MultiphaseReactors.jl. Zenodo.
> https://doi.org/10.5281/zenodo.25159714

This DOI designates the package whatever its version and always resolves to the latest
one. To cite a precise version, use its own DOI: for version 0.1.0,
[10.5281/zenodo.25159715](https://doi.org/10.5281/zenodo.25159715).

A work that uses the measured data of the examples must cite the articles they come
from (see [`data/experiments/README.md`](data/experiments/README.md)), and the Thermoddem
database for the thermodynamic data (see [`data/thermoddem/NOTICE`](data/thermoddem/NOTICE)).

## Development method

The mathematical modelling (definition of the system, of its hypotheses and of its
phenomena, writing of the differential-algebraic system), the definition of the
features, the architecture of the implementation and the decisions are the author's. The
implementation in Julia was assisted by an AI agent.
