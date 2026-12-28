# Configuration files

A model is described in a YAML file read by [`load_config`](@ref).

```yaml
database: data/thermoddem/xml_thermoddem_lvl2_no-org_10jul26.xml
solvent: H2O
activity_model: bdot
temperature: 298.15          # K

components: [H2O, H+, SO4-2, Fe+2, Fe+3, K+, Na+, NH4+, Ca+2]
exclude_species: []

solids:
  - name: Gypsum
  - name: Jarosite
    solid_solution:
      end_members: [Jarosite(K), Jarosite(Na), Jarosite(NH4), Jarosite(H)]
      mixing: ideal

redox_couple: [Fe+3, Fe+2]

solution:
  water_mass: 1.0
  recipe: {FeSO4: 0.05, Fe2(SO4)3: 0.01}
  pH: {target: 1.5, adjust_with: H2SO4}
```

```julia
config = load_config("config.yaml")
state = initial_state(config)
pH(state), Eh(state, config.redox_couple), saturation_indices(state)
```

## Keys

| Key | Meaning | Default |
|---|---|---|
| `database` | Path of the Thermoddem XML file | File of the package |
| `solvent` | Component that is the solvent | `H2O` |
| `components` | Names of the components (required) | |
| `exclude_species` | Aqueous species to leave out | none |
| `redox_reference` | Species whose presence in a reaction marks an electron transfer | Deduced from the database (`O2`) |
| `redox_equilibrium` | Redox species kept at equilibrium | none |
| `temperature` | Kelvin | 298.15 |
| `activity_model` | `ideal`, `davies` or `bdot` | `bdot` |
| `activity_interpolation` | `linear` or `spline`, for the Debye-Hueckel parameters | `linear` |
| `logk_source` | `polynomial` or `table` | `polynomial` |
| `redox_couple` | `[oxidized, reduced]`, couple used for the potential | none |
| `solids` | List of solids, see below | none |
| `gases` | Names of database gases | none |
| `solution` | Initial solution, see below | none |
| `logk_overrides` | Equilibrium constants replaced, see below | none |
| `extra_species` | Aqueous species absent from the database, see below | none |
| `reactor`, `solver` | Reactor and solver, see below | |
| `biology` | Biomass and its reaction, see [`ReactorModel`](@ref) and [Biology](biology.md) | none |
| `reactions` | Reactions between dissolved species, see below | none |
| `observations` | Measured series and their operators, see [Observation operators and measured data](observation.md) | none |
| `calibration` | Parameters calibrated or varied, see [Calibration and sensitivity](calibration.md) | none |
| `extends` | Another configuration file that this one modifies, see below | none |

A relative path is searched from the directory of the configuration file, then from the
package directory. Unknown keys are errors.

## A file that extends another

`extends: other.yaml` (path relative to the file) loads the other file first, then
applies the content of this one. Variants of a model are written this way, each file
holding only what differs.

| Content | Rule |
|---|---|
| Mapping | Merged key by key; a key set to `null` is removed |
| List of entries with a `name` or a `species` (solids, reactions, feeds, overrides, parameters) | Merged entry by entry; a new name is appended; `{name: X, remove: true}` removes the entry |
| Anything else (numbers, lists of names such as `components`) | Replaced |

```yaml
extends: config.yaml
components: [H2O, H+, SO4-2, Fe+2, Fe+3, K+]      # replaces the list
solids:
  - {name: Goethite, remove: true}
  - name: Pyrite
    dissolution: {k_ref: 0.05}                    # the other keys of the law are kept
```

The merged content is kept in the `raw` field of [`ModelConfig`](@ref);
[`build_config`](@ref) builds a configuration from such a content.

## Redox

Redox is decoupled by default. A species whose reaction, written with the components,
involves dissolved oxygen is an electron transfer and is not selected, even when `O2` is
a component. An oxidation state that matters is declared as a component (`Fe+2` and
`Fe+3`). `redox_equilibrium` lists the species to put back at equilibrium.

The reference species is not written in the code: it is the species that the database
defines directly from the electron. `redox_reference` replaces this list; an empty list
keeps every redox species at equilibrium.

## Source of log K

`logk_source: polynomial` uses the analytic expression of the database, as PHREEQC does.
`logk_source: table` interpolates the tabulated values with a cubic spline. When the two
differ by more than 0.05 for a species of the system at the working temperature,
`load_config` prints a warning that lists these species.

## Reactor

The kinetic options of the solids and the `reactor` and `solver` sections describe a
reactor, built by `ReactorModel(config)` and run by `simulate(config, (t0, t1))`.

```yaml
solids:
  - name: Pyrite_ore
    formula: {Fe: 1, S: 2}
    molar_volume: 23.94e-6           # m3/mol
    initial: {mass_fraction: 0.6}    # of solid_load * volume
    surface: {model: monosize, d0: 10.0e-6}
    dissolution:
      law: electrochemical
      k_ref: 1.5e-6                  # mol/m2 per unit of time
      order: 0.57
      coproducts: {S(alpha): 0.72}   # 2 (1 - β) for a sulfate yield β = 0.64
  - name: Jarosite(K)
    precipitation:
      law: nucleation
      k: 2.0e-5
      omega_crit: 1.1
      t_induction: 2880
      dissolution: {law: constant, rate: 1.0e-7}
reactor:
  volume: 1.0                        # L
  solid_load: 100                    # g/L
  feeds:
    - name: pH_control
      reagent: H2SO4
      trigger: {type: controller, variable: pH, range: [1.5, 2.0]}
solver: {method: Rodas5P, rtol: 1.0e-6}
```

| Solid key | Content |
|---|---|
| `initial` | mol, or `{amount}`, `{mass}` in g, `{mass_fraction}` of `solid_load * volume` |
| `surface` | `monosize` (`d0`), `distribution` (`diameters`, `fractions`), `constant` (`specific_area`); `roughness` multiplies the area of the first two (reactive over geometric surface) |
| `molar_volume` | m3/mol, for a solid defined by its formula |
| `dissolution` | `electrochemical`, `nominal_ratio`, `tst` or `constant`, with optional `coproducts`. `tst` takes `dissolution_only: true` to give no precipitation above saturation |
| `precipitation` | `fast_equilibrium`, `nucleation` (threshold and empirical delay) or `nucleation_growth` (see below), with an optional `dissolution` law below saturation |

| Feed trigger | Keys |
|---|---|
| `controller` | `variable: pH`, `range: [low, high]`: an acid is added at `high` to come back to `low`, a base the other way round |
| `proportional` | `variable: pH`, `setpoint`, `time_constant`: continuous regulation, the reagent is added at a rate proportional to the gap between the activity of H+ and its setpoint. No event: the choice for a calibration. It acts on one side only: an acid when the pH is above the setpoint, a base when it is below. With `range: [low, high]` in place of `setpoint`, an acid holds the upper bound and a base the lower one: an acid and a base with the same range keep the pH between two bounds, and nothing is added between them |
| `dated` | `times`, `amount` (units of the feed at each date; one by default for a dose of solid) |
| `continuous` | `rate` (units of the feed per unit of time) or, for a pulp, `residence_time`: the pulp brings the water of the initial solution once per residence time. Optional `from` and `until` |
| `curve` | `times`, `amounts` (cumulative mol) |

A feed brings one of three things:

| Feed key | Content | Unit of the feed |
|---|---|---|
| `reagent` | A formula | mol |
| `stream` | A pulp. `solution`: the keys of the `solution` section, the composition being taken per kg of water. `solids`, optional: `{load}`, the solids of the charge in the same proportions at this pulp density (g/L, with `solid_load` and `volume`), or `{amounts: {solid: mol}}` per kg of water | kg of water |
| `solids` | A dose of solid: `{mass}`, the solids of the charge in the same proportions (g, with `solid_load` and `volume`), or `{amounts: {solid: mol}}` | dose |

A pulp and a dose take a `dated` trigger, a pulp also a `continuous` one. One litre of
pulp is taken as one kg of water, as for the charge.

```yaml
reactor:
  feeds:
    - name: pulp
      stream:
        solution: {recipe: {K2SO4: 0.02}}            # mol per kg of water
        solids: {amounts: {Pyrite: 0.58}}             # mol per kg of water
      cohorts: {count: 1}
      trigger: {type: continuous, residence_time: 3.3, until: 7.0}
    - name: dose
      solids: {amounts: {Pyrite: 0.2}}                # mol
      trigger: {type: dated, times: [10.0]}
  outflow: {follows: pulp}
```

The particles that a feed brings are intact and join those of the same solid: one
population per solid, at the size of the mean volume of its particles (see
[Solids brought by a feed](@ref)). `cohorts: {count: 1}` says so, and is the default. A
solid absent at the start that a feed brings by name takes its reference amount from the
feed: what the reactor would hold once filled with the pulp, or the dose.

With a `count` above one and a `window`, the solids of the feed take [Age classes](@ref):
`count` classes, each for what the feed brings during one `window`, in the unit of time
of the file.

```yaml
      cohorts:
        count: 8
        window: 0.33
        solids:
          Pyrite: {count: 8, window: 1.65}      # a slow solid: longer windows
          Carbonates: {count: 1}                 # one population
```

| Key of `cohorts` | Meaning |
|---|---|
| `count` | Number of classes; 1 (default): one population |
| `window` | Time during which a class receives; required with a `count` above one, refused with one class |
| `solids` | Other `count` and `window` for some solids of the feed, by name |

`count` and `window` apply to the solids of the feed whose particles a reaction consumes
and whose surface follows their size; the other solids of the feed stay one population,
unless `solids` names them. Two feeds that bring the same solid give it the same classes.

| `outflow` | Withdrawal of the suspension |
|---|---|
| `{rate}` | Constant fraction of the content per unit of time |
| `{times, rates}` | Piecewise constant: `rates[i]` from `times[i]` on, for a change of operating mode |
| `{follows: name}` | The rate that holds the water of the reactor under the continuous pulp `name`, over the same interval: the reactor is continuous while the pulp is fed, closed afterwards |

The reactor section also takes `withdrawals: [{time, fraction}]`.
The sulfate yield of a sulfide is written with `coproducts`: the package has no
built-in knowledge of sulfur.

The `dissolution` law `nominal_ratio` (`k_ref`, `order`, `Ea`, `T_ref`, optional
`oxidized` and `reduced` lists of components, by default the redox couple) is
[`NominalRatioRate`](@ref). Like `electrochemical`, it takes an optional
`domain: {ratio: [low, high], temperature: [low, high]}`, the range over which the law
was established: the simulation warns when it is used outside, with the range reached
and the time spent there ([`law_domains`](@ref)).

A solid can be named apart from its mineral of the database with `mineral`, so that the
same mineral appears in several solids, and a solid solution can gather solids declared
in the file with `members` instead of `end_members`:

```yaml
solids:
  - {name: Ore jarosite (K), mineral: Jarosite(K), initial: {amount: 0.03}}
  - {name: Ore jarosite (H3O), mineral: Jarosite(H), initial: {amount: 0.02}}
  - name: Ore jarosite
    solid_solution: {members: [Ore jarosite (K), Ore jarosite (H3O)], mixing: ideal}
    precipitation: {law: nucleation, k: 1.0e-3, ions: 6}
```

The law `generic` takes any of these keys, for a solid as for a reaction in solution
(`type: generic`): `k_ref`, `Ea`, `T_ref`, `activities` and `molalities` (species to
order), `nominal` (list of `{components, order}`), `imposed` (list of
`{name, order, profile: {times, values}, domain: [min, max]}`: a concentration given in
time, in mol/kg, for a substance that is not in the model, such as a dissolved catalyst;
the simulation warns when it leaves the `domain` of the law), `affinity` (`{theta, eta}`,
and `mineral` when the solid is not one of the database) and `sign`. See
[`GenericRate`](@ref) and [`ImposedConcentration`](@ref). A name registered with [`register_rate_law`](@ref) is used in the
same place.

`dissolution` is one law, or a list of pathways that share the surface of the solid:

```yaml
solids:
  - name: Pyrrhotite
    formula: {Fe: 1, S: 1}
    molar_volume: 18.2e-6
    initial: {amount: 0.002}
    surface: {model: monosize, d0: 50.0e-6}
    dissolution:
      - name: acid
        law: generic
        k_ref: 2.0
        activities: {H+: 1.0}
        stoichiometry: "Pyrrhotite + 2 H+ = Fe+2 + S(alpha) + H2O"
        open: true                      # the oxygen that oxidises H2S comes from the gas
      - name: ferric
        law: electrochemical
        k_ref: 0.02
        order: 0.5
        coproducts: {S(alpha): 1.0}     # stoichiometry from the balance: 2 Fe+3 per FeS
```

| Key of a pathway | Meaning |
|---|---|
| `name` | Required in a list; the reaction is called `dissolution of <solid>: <name>` |
| `law` and its keys | As for a single dissolution |
| `stoichiometry` | Equation (`"A + 2 B = C + D"`, names without space) or mapping from species to coefficients, with the solid on the left; it can name solids formed. Without it: the reaction of the database, or the balance of the elements and of the charge if it has a single solution |
| `coproducts` | Solids formed, when the stoichiometry comes from the balance |
| `open` | With `stoichiometry`: the elements that the equation does not balance come from outside the reactor |

Reactions between dissolved species are in the `reactions` section. Their
`stoichiometry` is a mapping or an equation; they can form a solid, or consume a solid
without surface, named in the equation or under `coproducts`. `open: true` means
that the elements that the stoichiometry does not balance come from outside the reactor
(the oxygen of a gas) and are counted as an input.

```yaml
reactions:
  - name: oxidation by oxygen
    stoichiometry: {Fe+2: -1, H+: -1, Fe+3: 1, H2O: 0.5}
    open: true
    law:
      type: nominal_mass_action          # or mass_action (k, orders: {species: order}), constant (rate)
      k_ref: 3.25
      Ea: 62100.0
      T_ref: 328.15
      orders: [{components: [Fe+2], order: 2}]
```

A solid solution takes `initial` (0, or a mapping from end members to mol) and
`precipitation: {law: nucleation, k, order, omega_crit, t_induction, induction_width, ions}`,
`{law: fast_equilibrium, k}` or `{law: nucleation_growth, ...}` with the keys below. The
law is shared by the end members and `omega_crit` applies to the total saturation of the
phase. Without `precipitation` the end members only give saturation indices. An end
member cannot also be declared as a pure solid.

### Nucleation and growth

```yaml
solids:
  - name: Gypsum
    initial: {amount: 1.0e-3, crystal_size: 2.0e-6}   # seeds; leave `initial` out for none
    precipitation:
      law: nucleation_growth
      A_n: 1.0e9          # crystals per kg of water and per unit of time, at T_ref
      B_n: 27.0           # at T_ref; varies as (T_ref / T)^3
      k_g: 1.0e-6         # mol/m2 per unit of time, at T_ref
      order: 2            # at least 1
      Ea_n: 4.0e4         # J/mol, activation energy of A_n
      Ea_g: 6.0e4         # J/mol, activation energy of k_g
      T_ref: 294.15
```

| Key | Content | Default |
|---|---|---|
| `A_n`, `B_n`, `k_g` | Prefactor and barrier of the nucleation, growth constant | required |
| `order` | Order of the growth on `Ω^(1/ions) - 1`, at least 1 | 1 |
| `Ea_n`, `Ea_g`, `T_ref` | Activation energies of `A_n` and of `k_g`, reference temperature | 0, 0, 298.15 |
| `nucleus_size` | Diameter of a nucleus, m | 1e-9 |
| `reference_size` | Size of the crystal that scales the equation of the number of crystals, m | 1e-6 |
| `ions`, `dissolution` | As for the other law | |
| `initial` | A solid present at the start gives `crystal_size` (diameter of crystals of the same size, m) or `count` beside its amount; for a solid solution, beside the amounts of its end members | |

The keys of `law: nucleation` (`k`, `omega_crit`, `t_induction`, `induction_width`, `Ea`,
`B_induction`, `Ea_induction`) are refused with this law, and its own keys are refused
with the two others: a file that mixes them is not read. The solid takes no `surface`:
its surface is that of its crystals.

### Delay that depends on the supersaturation

With `law: nucleation`, a pure solid can take `B_induction` and `Ea_induction` (J/mol)
beside `t_induction`: the delay, and the width of its switch, are then multiplied by
`exp(B_induction / ln(Ω)²) exp(Ea_induction / R (1 / T - 1 / T_ref))`, `Ω` being the
saturation ratio of the solid when its reaction starts
([`PrecipitationRate`](@ref)). `t_induction` is then the delay at an infinite
supersaturation and at `T_ref`. These keys are not read for a solid solution.

## Overrides of log K

```yaml
logk_overrides:
  - species: Jarosite(Na)
    reaction: "Jarosite(Na) + 6 H+ = Na+ + 3 Fe+3 + 2 SO4-2 + 6 H2O"
    log_k: -7.05
    relative_to: Jarosite(K)
    source: "anchored on Jarosite(K) Thermoddem + offset from Gaboreau & Vieillard 2004, Table 2"
```

| Key | Meaning |
|---|---|
| `species` | Secondary species, mineral or gas of the system |
| `reaction` | The reaction that `log_k` is the constant of, written explicitly: `"A + 2 B = C"`, terms separated by ` + `, coefficients separated from the species by a space |
| `log_k` | Value at `temperature` for the reaction as written (activities of the right side over those of the left) |
| `source` | Required, free text |
| `temperature` | Kelvin, 298.15 by default |
| `mode` | `shift` (default), `relative_to` or `value` |
| `relative_to` | Reference species of the mode `relative_to` |
| `delta_h` | Enthalpy in J/mol of the reaction as written, for the mode `value` |
| `kind` | `secondary`, `mineral` or `gas`, when the name is ambiguous |

| Mode | `log K(T)` |
|---|---|
| `shift` | Curve of the database shifted by a constant |
| `relative_to` | Curve of the reference shifted by a constant |
| `value` | Given value, with the van 't Hoff equation if `delta_h` is given |

The constant applies to the reaction as it is written: there is no implicit convention
(formation or dissociation). The reaction contains the species, in either direction and
with any coefficient, components, and possibly secondary species of the system, which
are replaced by their own reactions with the constants of the system
(`"Fe+3 + HSO4- = FeHSO4+2"`). A reaction that does not give the composition that the
system has for the species is refused. Without `reaction`, a constant is read as that of
the dissociation into the components of the system, with a warning: this former form is
kept for compatibility.

The value of the database is kept in each record (`config.overrides`). See
[`override_logk`](@ref) and [Known limits](limits.md) for the jarosite end members.

## Species absent from the database

`extra_species` adds aqueous species with the reaction that defines them and its
constant, under the same convention as the overrides ([`add_species`](@ref)). A source
is required.

```yaml
extra_species:
  - name: Fe(SO4)2-
    reaction: "Fe+3 + 2 SO4-2 = Fe(SO4)2-"
    log_k: 5.38                 # of the reaction as written, at `temperature` (298.15 K by default)
    delta_h: 19246.4            # J/mol, of the reaction as written; 0 by default
    ion_size: 4.0               # angstrom, for the activity model (default)
    source: "phreeqc.dat"
```

## Initial solution

| Key | Meaning |
|---|---|
| `water_mass` | kg of solvent (default 1) |
| `totals` | Component name to mol/kg of water |
| `recipe` | Formula of a neutral compound to mol/kg of water |
| `charge_balance` | Component adjusted to make the totals neutral |
| `pH` | `{target: value, adjust_with: formula}`: neutral reagent added to reach the pH |

Totals that are not electrically neutral are refused, unless `charge_balance` is given.

## Solids

| Form | Keys | Result |
|---|---|---|
| Database mineral | `name`, optional `mineral` when the name of the solid is not the one of the mineral | The mineral is added to the chemical system |
| Solid solution | `name`, `solid_solution: {end_members, mixing}` or `{members, mixing}` | Each end member is added to the chemical system |
| Custom solid | `name`, `formula: {element: coefficient}` | Formula and molar mass stored; no equilibrium constant |

The other keys of a solid (`initial`, `surface`, `dissolution`, `precipitation`) are
stored in `options` without interpretation.

## Reference

```@docs
load_config
build_config
initial_state
logk_discrepancies
ModelConfig
SolidConfig
```
