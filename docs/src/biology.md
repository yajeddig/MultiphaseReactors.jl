# Biology

A biomass that oxidises a dissolved substrate is described by the kinetics of Monod
(1949) with the substrate uptake of Pirt (1965) ([`MonodPirt`](@ref); see
[References](references.md)):

```
μ      = μ_max(T) * S / (K_s + S * (1 + P / K_i)) * C_O2 / (K_O2 + C_O2)
q      = μ / Y + m_s * S / (K_s + S)       substrate consumed per unit of biomass and time
r_bio  = q * X                             rate of the reaction, mol of substrate per time
dX/dt  = (μ - k_d) * X - withdrawals
```

| Item | Choice |
|---|---|
| `S`, `P` | Nominal concentrations (mol per kg of water): the total of the components named as substrate and inhibitor, whatever their speciation. Kinetic constants of the literature are fitted on total concentrations |
| Reaction | Given by the user as a stoichiometry per mole of substrate ([`biological_oxidation`](@ref)); nothing is built in. For ferrous iron: `Fe+2 + H+ + 1/4 O2 -> Fe+3 + 1/2 H2O`, written without the oxygen |
| Oxygen | Not a component: the redox is decoupled and the gas phase is not described. The oxygen consumed comes from outside the reactor and is counted as an input in the element balance (open reaction) |
| `C_O2` | Imposed: saturation with a gas at a given partial pressure, from the dissolution constant of the gas in the database ([`gas_solubility`](@ref)), ideal gas and activity coefficient of one. `K_O2 = 0` removes the limitation |
| Biomass as a state | A solid without elements ([`biomass_solid`](@ref)): one state variable, withdrawn with the suspension. Its unit is free: its equation is divided by the yield in the system given to the solver ([Reactor](reactor.md)) |
| Imposed biomass | [`BiomassProfile`](@ref): `X(t)` interpolated linearly, no state |
| Maintenance | The constant `m_s` of Pirt multiplied by the saturation of the substrate, `S / (K_s + S)`, with the half-saturation of the growth: `m_s` far above `K_s`, nothing without substrate. A maintenance that does not depend on the substrate goes on consuming when none is left: the total of the substrate is driven below zero, and the trace that a feed or a reaction brings back is emptied at once (the integration then stopped just after the release of the component) |
| Inhibition, maintenance, decay | Off by default (`K_i = Inf`, `m_s = 0`, `k_d = 0`). The inhibition by the product and the oxygen act on the growth, not on the maintenance |

Limits: the carbon, nitrogen and phosphorus taken up by the cells are not described; the
maintenance has no half-saturation of its own, and a biomass that lacks substrate for
its maintenance does not decay faster for it; a single biomass and a single substrate
reaction; no lag phase (the biomass is active from the start: in examples 4 and 5 the simulated potential
is too high at the start of the tests).

## Verification

| Test | Reference | Criterion |
|---|---|---|
| Specific growth rate, inhibition, oxygen term, Arrhenius, Pirt | Hand calculation | rounding |
| Monod growth in a batch without solid | Implicit analytical solution `μ_max t = (1 + a) ln(X/X0) - a ln(S/S0)` | 1e-6, up to 70 % of the substrate consumed |
| Decay and maintenance without growth | Exponential decay of the biomass; implicit solution for the substrate, `K_s ln(S/S0) + S - S0 = -m_s X0 (1 - exp(-k_d t)) / (k_d W)` | 1e-6, 47 % of the substrate consumed |
| Maintenance above what a feed brings | Substrate consumed to the end, frozen, then released when a feed starts: steady value of `D (S_in - S) = (m_s X / W) S / (K_s + S)` | 1e-6 |
| Steady state of a continuous reactor | `S = K_s (D + k_d) / (μ_max - D - k_d)` and `X = D (S_in - S) / ((D + k_d) / Y + m_s S / (K_s + S))`; washout rate | 1e-6; 1e-3 on the rate |
| Imposed biomass profile | Integral of the profile | 1e-4 |
| Oxygen at saturation | `K(T) * p` with the constant of the database; 2.68e-4 mol/kg in air at 25 degC | 1 % |

Beyond 70 % of consumption the comparison with the analytical solution degrades (1.6e-6
at 90 %): the logarithm of a vanishing amount amplifies the error of the integration.

## Reference

## Activity per unit of biomass, oxidation of a solid

In a configuration file the key `activity` can replace `mu_max`: the substrate oxidised
per unit of biomass and per time at saturation, `mu_max / yield`. It is the quantity to
share between tests whose biomass is counted in the same unit (gene copies), whether the
biomass grows or is imposed.

The same biomass can oxidise a solid, such as elemental sulfur, with `solid_oxidation`
([`BiomassSolidRate`](@ref)): `rate * X * (n / n0)^order` mol of solid per time. The
reaction is open to oxygen and no growth is attached to it.

```yaml
biology:
  model: monod_pirt
  reaction: {Fe+2: -1, H+: -1, Fe+3: 1, H2O: 0.5}
  activity: 2.4e-11          # mol of Fe(II) per gene copy and per day
  yield: 1.0e+11             # copies per mol of Fe(II)
  Ks: 1.0e-4
  biomass: {initial: 1.0e+6}
  solid_oxidation:
    - name: sulfur oxidation
      solid: S(alpha)
      reaction: {S(alpha): -1, H2O: -1, SO4-2: 1, H+: 2}
      rate: 3.0e-14          # mol of sulfur per copy and per day, sulfur intact
```

```@docs
MonodPirt
specific_growth_rate
BioOxidationRate
BiomassSolidRate
BiomassGrowthRate
BiomassProfile
biomass_solid
biological_oxidation
gas_solubility
```
