# Speciation

The speciation gives the molality and the activity of every aqueous species from the
total amount of each component.

```julia
db = load_thermoddem()
system = ChemicalSystem(db, ["H2O", "H+", "SO4-2", "Fe+2", "Fe+3"]; solvent = "H2O")
model = activity_model(:bdot, db, system)

# 0.1 mol H2SO4, 0.05 mol FeSO4 and 0.01 mol Fe2(SO4)3 in 1 kg of water
recipe = solution_recipe(system; recipe = Dict("H2SO4" => 0.1, "FeSO4" => 0.05,
    "Fe2(SO4)3" => 0.01))
state = speciate(SpeciationProblem(system, model, recipe; temperature = 315.15))

pH(state), ionic_strength(state), molality(state, "FeSO4+")
```

## Equations

For each secondary species `i` and each component `k` (see the specification, 1.3):

```
ln m_i + ln γ_i = Σ_k nu[i,k] ln a_k - ln K_i(T)            mass action
W ( m_k + Σ_i nu[i,k] m_i ) = b_k                           mass balance
W ( 1/M_w + Σ_i nu[i,w] m_i ) = b_w                         solvent, when W is unknown
```

There is no electroneutrality equation: reactions conserve the charge, so the solution
is neutral if the totals are. [`charge_imbalance`](@ref) is a check, not a constraint.

| Problem | Given | Unknown |
|---|---|---|
| Initial solution | totals per kg of water, mass of water | molalities, total of the solvent |
| Reactor state | totals in mol, solvent included | molalities, mass of water |
| Target pH | as above, plus a neutral reagent | amount of reagent |

## Engines

A solver is a subtype of [`SpeciationEngine`](@ref) with a method of
[`speciate`](@ref). [`NativeEngine`](@ref) is the solver of the package: a damped Newton
method on the logarithms of the molalities of all the solutes, fully coupled with the
activity model, with a Jacobian obtained by automatic differentiation. An external code
can be plugged in with a new engine type.

A component whose total is zero is absent, with all the species that hold it, unless a
species can produce it (a negative coefficient, as `OH-` for `H+`).

## Initial solution

[`solution_recipe`](@ref) builds the totals from three forms, which can be combined:

| Form | Example | Rule |
|---|---|---|
| Totals per component | `totals = Dict("SO4-2" => 0.1, "H+" => 0.2)` | Must be electrically neutral, or `charge_balance` names the component to adjust |
| Compounds | `recipe = Dict("FeSO4" => 0.05)` | Formula decomposed into components by conservation of elements and charge |
| Target pH | `pH = 1.8, adjust_with = "H2SO4"` | A neutral reagent is added until the pH is reached |

The decomposition of a formula is unique because the charge balance separates the
oxidation states: `FeSO4` gives `Fe+2`, `Fe2(SO4)3` gives `Fe+3`. A compound whose
elements are in an oxidation state that is not a component decomposes through a redox
reaction: with `Fe+2` and `Fe+3` as components, `FeS2` gives
`15 Fe+2 - 14 Fe+3 + 2 SO4-2 + 16 H+ - 8 H2O`.

## Redox potential

Redox couples are not at equilibrium. The potential is computed from one couple, chosen
by the user, with the Nernst equation on activities:

```julia
couple = RedoxCouple(db, system, "Fe+3", "Fe+2")
standard_potential(couple, 298.15)      # 0.770 V
Eh(state, couple)                       # volts, standard hydrogen electrode
```

The half reaction and its constant come from the database, through the reaction of the
oxidized species and that of dissolved oxygen.

## Reference

```@docs
SpeciationEquations
speciation_residual
balance_scale
SpeciationEngine
NativeEngine
SpeciationProblem
speciate
AqueousState
molality
activity
activity_coefficient
water_activity
pH
charge_imbalance
saturation_indices
saturation_index
log_fugacities
proton_index
SolutionRecipe
solution_recipe
parse_formula
formula_components
total_charge
RedoxCouple
standard_potential
pe
Eh
MultiphaseReactors.GAS_CONSTANT
MultiphaseReactors.FARADAY_CONSTANT
MultiphaseReactors.NEUTRAL_SPECIES_SLOPE
```
