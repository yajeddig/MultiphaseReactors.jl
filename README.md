# MultiphaseReactors.jl

[![CI](https://github.com/yajeddig/MultiphaseReactors.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/yajeddig/MultiphaseReactors.jl/actions/workflows/CI.yml)
[![License: AGPL v3](https://img.shields.io/badge/License-AGPL_v3-blue.svg)](LICENSE)

> **Status: under development (version 0.1.0).** The package is at an early stage and its
> interface is not stabilised. What is implemented but not confronted with data is listed
> in the [known limits](docs/src/limits.md).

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
| Precipitation | Two laws: a threshold with an empirical delay, or nucleation and growth on the surface of the crystals, whose number is a state | Implemented; the second one verified on closed forms and confronted with curves of crystallisation of gypsum (example 6): it gives their induction times, not their shape |
| Biology | One biomass with Monod-Pirt kinetics, or an imposed biomass | Implemented; no lag phase, dissolved oxygen imposed |
| Mineralogical reconciliation | Masses of the minerals reconciled with an elemental analysis | Implemented |
| `io` | YAML configuration reader | Implemented (chemistry, initial solution, reactor, biology, observations, campaigns) |
| `observe` | Observation operators, measured series and their uncertainties | Implemented |
| `calibrate` | Weighted least squares calibration of one or several tests, likelihood profiles, Morris and Sobol analyses | Implemented, applied to published tests in examples 3 to 5 |
| `gas` | Gas phase, gas-liquid transfer | Planned |
| Solid feed | Solid fed continuously, as batches of particles | Planned |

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

See [`examples/01_fe_so4_speciation`](examples/01_fe_so4_speciation) for the comparison
with PHREEQC.

See [`examples/02_jarosite_solid_solution`](examples/02_jarosite_solid_solution) for the
precipitation of a jarosite with four end members as a solid solution.

See [`examples/03_hubau_abiotic_leaching`](examples/03_hubau_abiotic_leaching) for the
calibration of a leaching model on a published test without inoculum: what the test
establishes and what it leaves open, with likelihood profiles and a sensitivity analysis.

See [`examples/04_hubau_bioleaching`](examples/04_hubau_bioleaching) for the joint
calibration of several bioleaching tests, with shared and per-test parameters, at three
temperatures.

See [`examples/05_makinen_pulp_density`](examples/05_makinen_pulp_density) for a
calibration at one pulp density and the prediction of another with the same parameters,
read against a criterion written beforehand. The prediction fails in both directions: one
pulp density does not tell a kinetics limited by the surface of the mineral from one
limited by the oxidation capacity of the biomass, and only the two calibrated together
identify the second.

See [`examples/06_gypsum_nucleation_growth`](examples/06_gypsum_nucleation_growth) for
the two precipitation laws of the package calibrated on eight published curves of
crystallisation of gypsum, with one set of constants for all. The law of nucleation and
growth gives how the induction time depends on the supersaturation and on temperature,
not the shape of the curves; the empirical law gives the shape, not the induction times.
The curves identify a product of the nucleation and growth constants, not each of them.

See [`examples/07_makinen_minipilot`](examples/07_makinen_minipilot) for a reactor fed
continuously with pulp, then run in batch, predicted with the parameters of example 5
without any change and read against a criterion written beforehand. The prediction fails:
the biomass calibrated on the batch tests grows more slowly than the reactor is withdrawn
and is washed out. A continuous run gives a lower bound on the growth rate that the batch
tests do not give.

## Documentation

The sources of the documentation are in [`docs/src`](docs/src); build it with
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
