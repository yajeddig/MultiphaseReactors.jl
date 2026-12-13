# MultiphaseReactors.jl

!!! warning "Work in progress"
    The package is at an early stage and its API is unstable. See
    [Known limits](limits.md) for what is implemented but not confronted with data.

`MultiphaseReactors.jl` simulates reactive multiphase stirred reactors: an aqueous phase
whose speciation is at equilibrium, solids that dissolve and precipitate with kinetic
laws, solid solutions, and later a gas phase.

The chemistry is described in configuration files and the thermodynamic data come from
the [Thermoddem](https://thermoddem.brgm.fr) database. The code contains no hard-coded
species or reaction.

![Stirred multiphase reactor](assets/reactor_schematic.svg)

![Features](assets/features.svg)

## Overview

```
YAML configuration ──► load_config ──► ModelConfig
                           │
        Thermoddem XML ──► load_thermoddem ──► ThermoDatabase
                           │
        components ──────► ChemicalSystem   (stoichiometric matrices, log K(T))
                           │
        ActivityModel ───► speciate ──► AqueousState   (molalities, pH, Eh, SI)
```

```julia
using MultiphaseReactors

config = load_config("examples/01_fe_so4_speciation/config.yaml")
state = initial_state(config)                       # equilibrium speciation

pH(state), ionic_strength(state)
Eh(state, config.redox_couple)                      # volts
saturation_indices(state)                           # one per mineral of the system
```

## Conventions

| Quantity | Convention |
|---|---|
| Temperature | kelvin |
| Species names | names of the database (`Fe+3`, `SO4-2`, `Jarosite(K)`) |
| Reactions | dissociation of a species into the components |
| Equilibrium constants | `log10 K` of the dissociation reaction |
| Molar mass, molar volume | g/mol, cm3/mol |

## Module

```@docs
MultiphaseReactors
```

## License

AGPL-3.0-only. Commercial licensing available, see `COMMERCIAL.md` in the repository. Both
licenses cover the software; the published data of `data/experiments` are outside them
(see the `NOTICE` file of each directory). The sources cited are listed in
[References](references.md).
