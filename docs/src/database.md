# Thermodynamic database

## Source

The package reads the XML export of Thermoddem (BRGM), distributed in
`data/thermoddem/` under the Licence Ouverte / Open Licence Etalab 2.0.

| Section of the file | Content | Class | Entries loaded |
|---|---|---|---|
| `EspecesPrimaires` | Basis species | `PRIMARY` | 85 |
| `EspecesSecondaires` | Redox species | `REDOX` | 84 |
| `EspecesAqueusesAutres` | Aqueous complexes | `COMPLEX` | 867 |
| `Mineraux` | Minerals | `MINERAL` | 776 |
| `Gaz` | Gases | `GAS` | 23 |

Particularities of the file handled by the loader:

- 39 primary species appear twice with identical data: they are loaded once.
- `Alkalinity` is a pseudo-species: it is skipped (see the `skipped` field).
- 23 names designate both an aqueous species and a mineral (for example `FeSO4`):
  aqueous species, minerals and gases are kept in separate tables.
- The electron `e-` is a primary species. Dissolved oxygen `O2` is a redox species
  defined from it.

## Reaction convention

In the file the species is implicit, aqueous species are written as formation reactions
and minerals and gases as dissolution reactions. The loader converts everything to a
single convention, the dissociation of the species:

```
species  <=>  sum_j nu_j * species_j          K = prod_j a_j^nu_j / a_species
```

| Species | Reaction stored | `log10 K` at 25 degC |
|---|---|---|
| `HSO4-` | `HSO4-  <=>  H+ + SO4-2` | -1.98 |
| `OH-` | `OH-  <=>  H2O - H+` | 14.00 |
| `Gypsum` | `Gypsum  <=>  Ca+2 + SO4-2 + 2 H2O` | -4.60 |

## Temperature dependence

Each species has `log10 K` tabulated at 0, 25, 60, 100, 150, 200, 250 and 300 degC
(1 bar up to 100 degC, saturation pressure above) and a polynomial:

```
log10 K(T) = a + b*T + c/T + d*log10(T) + e/T^2        (T in kelvin)
```

[`logk`](@ref) evaluates this polynomial. It is the expression used by PHREEQC with the
Thermoddem database.

!!! warning "The polynomial does not reproduce all the tabulated points"
    For each species the polynomial goes exactly through 5 of the 8 tabulated points,
    always including 0, 25 and 300 degC. At the other temperatures it deviates from the
    tabulated value:

    | Temperature | Median deviation | 90th percentile | Maximum |
    |---|---|---|---|
    | 0, 25, 300 degC | < 1e-10 | < 1e-10 | < 1e-10 |
    | 60 degC | 5e-3 | 2e-2 | 0.26 |
    | 100 degC | 7e-3 | 3e-2 | 0.26 |

    Examples at 60 degC: gypsum 0.017, K-jarosite 0.037, `HSO4-` 0.006 log units.
    The tabulated values are kept in the `logk_points` field of each species.

## Species selection

[`select_aqueous`](@ref), [`select_minerals`](@ref) and [`select_gases`](@ref) return
the species that can be formed from a list of components. A reaction is rewritten by
substituting, recursively, the species that are not components.

**Redox decoupling.** The substitution stops at the declared components. If two
oxidation states of an element are both declared (for example `Fe+2` and `Fe+3`), each
keeps its own species and no equilibrium links them.

Electron transfers are left out by default: a species whose reaction, written with the
components, involves the redox reference of the database is not selected. The reference
is the species defined directly from the electron (`db.redox_reference`, dissolved
oxygen in Thermoddem). `redox_equilibrium` brings chosen species back.

## Two descriptions of log K

Each constant is kept as a [`LogK`](@ref): the polynomial and the tabulated values.
`logk(k, T)` uses the polynomial, `logk(k, T; source = :table)` a natural cubic spline
through the tabulated values. Both are combined linearly when reactions are rewritten.

## Reference

```@docs
load_thermoddem
default_database_path
ThermoDatabase
SpeciesTable
DatabaseSpecies
SpeciesClass
LogKPolynomial
LogKTable
LogK
LogKPoint
logk
expand_reaction
rewrite_reaction
select_aqueous
select_minerals
select_gases
atomic_masses
```
