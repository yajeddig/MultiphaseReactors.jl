# Chemical system

A [`ChemicalSystem`](@ref) holds the components and all the species derived from them,
with one stoichiometric matrix per kind of species.

```julia
db = load_thermoddem()
system = ChemicalSystem(db, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3", "Ca+2"];
    minerals = ["Gypsum"])
```

## Stoichiometric matrices

Each row is the dissociation of a species into the components:

```
species_i  <=>  sum_k nu[i, k] * component_k        K_i = prod_k a_k^nu[i, k] / a_i
```

| Matrix | Rows | Use |
|---|---|---|
| `nu_secondary` | Secondary aqueous species | Mass action law: `ln a_i = sum_k nu[i,k] ln a_k - ln K_i` |
| `nu_minerals` | Minerals | Saturation ratio: `prod_k a_k^nu[i,k] / K_i` |
| `nu_gases` | Gases | Gas-liquid equilibrium |

## Which species can be components

| Class of the species | Effect |
|---|---|
| Primary species | Used as is |
| Redox species (`Fe+3`, `O2`) | Independent component, decoupled from its redox reaction |
| Aqueous complex (`NH4+`, `HSO4-`) | Replaces the single primary species it brings (`NH3`, `SO4-2`), which becomes a secondary species |

## Change of basis

[`change_basis`](@ref) rewrites a system with other components, chosen among its aqueous
species. The species and the equilibrium state are unchanged.

## Conservation checks

Every reaction must conserve the elements and the charge.
[`balance_residuals`](@ref) returns the largest violation and
[`check_balances`](@ref) throws an error above a tolerance.

## Reference

```@docs
override_logk
apply_overrides
add_species
reaction_constant
parse_equation
LogKOverride
ChemicalSystem
Species
species_names
aqueous_species
change_basis
element_matrix
charges
balance_residuals
check_balances
```
