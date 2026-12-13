# Example 5: effect of the pulp density, a calibration and a prediction

> **What the example teaches.** One pulp density does not tell a kinetics limited by the
> surface of the mineral from a kinetics limited by the oxidation capacity of the biomass.
> Calibrated on the test at 50 g/L alone, the model reproduces it closely in the first
> regime, and its prediction of the test at 100 g/L fails for that reason. Calibrated on
> both pulp densities, the same model moves to the second regime and reproduces, at both,
> the yields of cobalt and nickel, the oxygen demand per litre and the gap of potential
> between the two tests. Calibrated on the test at 100 g/L alone, it returns to the first
> regime, and the prediction of the test at 50 g/L fails in its turn: only the two pulp
> densities together identify the regime.

> **Ionic strength.** The formal ionic strength of these leachates (all the iron as free
> ferric iron and all the sulfate as free sulfate) goes from 1 to 3 mol/kg; the ionic
> strength that the model computes, with the sulfate complexes of iron, is lower (figures
> in the results below). The B-dot model is reliable up to 1 mol/kg, and in sodium sulfate
> media of that strength it misses the solubility of gypsum by 35 to 56 % against a Pitzer
> model (`docs/src/verification.md`). The potentials, the saturation of the jarosites and
> the pH of this example are to be read with that warning.

Bioleaching of cobalt-bearing pyrite tailings (Mäkinen et al., 2020, Hydrometallurgy 196,
105418, doi 10.1016/j.hydromet.2020.105418) in 1 L stirred reactors at 30 degC, pH held
between 1.5 and 2.0 by sulfuric acid and sodium hydroxide, with 50 and 100 g/L of solid
(Fig. 2 and 3). **The test at 50 g/L is calibrated; the test at 100 g/L is predicted with
the same parameters, without any change**, and the prediction is read against a criterion
written before it was computed. The two tests are then calibrated together, and last the
test at 100 g/L alone, the test at 50 g/L being predicted in its turn.

No constant comes from the examples on the ore of Hubau et al.: another solid, another
consortium, another temperature.

| File | Content |
|---|---|
| `config_50.yaml` | The test at 50 g/L: solution, minerals, biology, regulation of the pH, observations |
| `config_100.yaml` | The test at 100 g/L: the same file with twice the tailings |
| `campaign_50.yaml` | Calibration of the test at 50 g/L: 9 parameters, groups of uncertainty |
| `campaign_100.yaml` | The test at 100 g/L with the same parameters: simulated, not calibrated |
| `calibrate.jl` | Calibration and likelihood profiles; writes `calibration/*.toml` |
| `run.jl` | Both tests simulated with the calibrated values, reading of the criterion, tables; writes `results.csv` |
| `plot.py` | `leaching.png` from `results.csv` |
| `config_*_pH13.yaml`, `campaign_*_pH13.yaml` | Sensitivity: the base acts below pH 1.3 instead of 1.5 |
| `config_*_yield064.yaml`, `campaign_*_yield064.yaml` | Sensitivity: sulfate yield of the pyrite of 0.64, the rest left as elemental sulfur; calibrated again |
| `campaign_*_delay6h.yaml` | Sensitivity: first measurement six hours after the addition of the tailings instead of one; simulated only |
| `campaign_joint.yaml`, `campaign_joint_capacity.yaml` | The two tests calibrated together, same 9 parameters; the second file only differs by its starting values |
| `results_joint_capacity.csv`, `leaching_joint_capacity.png` | Tables and figure of the joint calibration (`run.jl fit=joint_capacity`) |
| `campaign_100alone.yaml`, `campaign_100alone_capacity.yaml` | The test at 100 g/L calibrated alone, same 9 parameters and bounds; the second file only differs by its starting values |
| `results_100alone.csv`, `leaching_100alone.png` | Tables and figure of the calibration at 100 g/L alone, the test at 50 g/L predicted (`run.jl fit=100alone`) |

## Criterion of the prediction at 100 g/L, written before the computation

The prediction succeeds on a quantity if its deviation from the measurements of the test
at 100 g/L is within the limit below. Each deviation is also compared with that of the
calibration at 50 g/L: at most twice as large.

| Quantity | Deviation | Limit |
|---|---|---|
| Cobalt yield (8 points) | Root mean square | 10 points of yield |
| Nickel yield (8 points) | Root mean square | 10 points of yield |
| Potential (13 points) | Root mean square | 30 mV |
| Dissolved iron at the end | Relative | 20 % |
| Total of base | Relative | 30 % |

Reported without a criterion: the zinc yield (yields above 100 %, basis of the yield not
published), and the total of acid, under two hypotheses (the acid of the oxidation of the
ferrous iron before the tailings are added, 0.072 mol of H2SO4, counted or not in the
published total). The measured pH is outside the objective: it leaves the range of the
regulation (1.33 and 1.26 at the end of the tests).

The total of base is a control: it is not in the objective of the calibration, and no
parameter is there for it.

## Model

Times in days, 30 degC. What is assumed is marked.

| Item | Choice | Status |
|---|---|---|
| Solution at the start | 1 L taken as 1 kg of water with the composition of the medium of table 3; KCl (1.3 mmol/L) and Ca(NO3)2 (0.06 mmol/L) written as sulfates (no chloride nor nitrate component). 40 g of FeSO4.7H2O (0.14388 mol), oxidised up to +885 mV: 99.98 % ferric. pH 1.85, the first measured value | Medium of the inoculum: **assumed** that of the medium |
| Start of the test | The tailings are added to the oxidised solution, as in the article; the first measurements, read at day 0, are placed one hour after the addition (**assumed**: that delay is not published). The potential falls from 885 to 647 mV (50 g/L) and 620 mV (100 g/L) in that time: the first measured potential is an observation, not the initial state | |
| Minerals | Masses reconciled with the chemical analysis (`data/experiments/makinen2020/mineralogy.yaml`): pyrite 694.6 g/kg, sphalerite 65.0, pyrrhotite 54.7, pentlandites 8.0, carbonates 23.0. The silicates, the oxidised iron sulfide and the copper are not in the model | Reconciliation |
| Particle size | Every sulfide is a sphere of 10 micrometres at the start (only d80 < 13 micrometres is published) | **Assumed**; confounded with the rate constants |
| Pyrite | Oxidised by ferric iron, rate per unit of surface `k (Fe(III)/Fe(II))^0.57` on the nominal ratio (Bouffard et al., 2006). That law is established from 45 to 75 degC for ratios of 10 to 300: **30 degC is below its domain**, and the package warns | `k` calibrated |
| Sulfur of the pyrite | Entirely oxidised to sulfate: `FeS2 + 14 Fe+3 + 8 H2O -> 15 Fe+2 + 2 SO4-2 + 16 H+`. With the ferrous iron oxidised again, the net balance is `4 b - 3` protons per pyrite for a sulfate yield `b`: +1 at `b = 1`, -0.44 at the 0.64 of Bouffard et al. without oxidation of the elemental sulfur. At 0.64 the leaching of 80 % of the pyrite would consume 0.10 mol of protons, when the test consumes 0.27 mol of base and its pH falls to 1.33 | Fixed; sensitivity at 0.64 |
| Fast sulfides | Sphalerite, pyrrhotite (as Fe7S8) and pentlandites (one solid, nine metal sites), oxidised by ferric iron to elemental sulfur, `MS + 2 Fe+3 -> M+2 + 2 Fe+2 + S0`, with **one rate constant for the three, first order in the nominal ferric iron**: `r = k A C(Fe(III))`, `A` the surface of the mineral. A law on ferric iron rather than on the acid: the zinc dissolves more slowly at 100 g/L, where the potential of the first days is lower. Their elemental sulfur is not oxidised | `k` calibrated; form **assumed** |
| Cobalt | Shared between the pentlandites (0 to 0.40 of the cobalt of the tailings, the upper bound being the sites of the cobalt pentlandite all filled with cobalt) and the pyrite (the rest) | Share calibrated |
| Nickel | A share in the fast sulfides (carried by the pentlandites in the model, whatever its real carrier), a refractory share (in no solid of the model: silicates), the rest in the pyrite | Two shares calibrated |
| Carbonates | Calcite and dolomite as an oxide of calcium and magnesium, dissolved within about an hour | Rate fixed, **assumed** |
| Jarosite | Ideal solid solution of four end members (K, Na, NH4, H3O), constants of Thermoddem for the potassium end member and shifts of Gaboreau and Vieillard (2004) for the others, as in examples 2 and 3. The sodium comes with the base | Rate constant calibrated |
| Biology | Monod kinetics on the nominal ferrous iron; biomass as a state. **No biomass is measured**: the initial biomass is nominal (1e8 cells/mL) and the growth rate, the activity per cell and the half-saturation are effective parameters | Three parameters calibrated |
| Oxygen | Not a variable: the oxidation of the ferrous iron takes its oxygen from outside the reactor, without limit | Limit of the model |
| pH | Held between 1.5 and 2.0 by sulfuric acid above and sodium hydroxide below: two continuous regulations, each on its side, with a time constant of 14 minutes. The additions of the test, made by hand, are not published | Sensitivity with the base acting below 1.3 |
| Potential | Nernst equation on the Fe(III)/Fe(II) couple | |

Observations of the calibration at 50 g/L, 30 points: potential (11 points, 10 mV, scale
factor estimated), yields of cobalt and nickel (12 points in one group, 3 points of yield,
scale factor estimated), zinc yield (6 points, 10 points of yield, fixed), dissolved iron
at the end (2 g/L).

## Calibration at 50 g/L

![Tests at 50 and 100 g/L, model against measurements](leaching.png)

9 parameters, 30 points: objective 29.5, AIC 49.5 (`calibration/fit_50.toml`). Six starts,
the starting values and the best five of 100 points drawn within a decade of them, all
end on the same point within 25 iterations (29.50 for the six); continued within the
full bounds it does not move.

| Parameter | Bounds | Value | 95 % interval, linearised |
|---|---|---|---|
| Pyrite (mol/m2/day at a ratio of one) | 1e-6 to 1e-2 | 2.8e-4 | 2.0e-4 to 3.9e-4 |
| Fast sulfides (mol/m2/day per mol/kg) | 0.03 to 30 | 1.04 | 0.51 to 2.1 |
| Share of the cobalt in the pentlandites | 0 to 0.40 | 0.044 | 0 to 0.092 |
| Share of the nickel in the fast sulfides | 0 to 0.2 | 0.099 | 0.054 to 0.144 |
| Refractory share of the nickel | 0 to 0.6 | 0.27 | 0.18 to 0.36 |
| Growth rate at saturation (1/day) | 0.05 to 5 | 1.8 | 0.29 to 5, its upper bound: **not identified** |
| Activity per cell (mol Fe(II)/cell/day) | 1e-16 to 1e-11 | 5.5e-14 | 5.5e-16 to 5.5e-12; two decades by its profile |
| Half-saturation (mol/kg) | 1e-5 to 1e-2 | 6.6e-3 | 6.3e-4 to 1e-2 |
| Jarosite (mol/kg/day) | 1e-6 to 1 | 5.4e-4 | 6e-6 to 0.048; bounded above only by its profile |

Likelihood profiles, the eight other parameters calibrated again at each value
(`calibration/profile_50_*.toml`); the 95 % threshold is 33.3.

| Parameter | Values and objectives | Reading |
|---|---|---|
| Pyrite | 1.0e-4: 48.9; 1.4e-4: 41.9; 2.0e-4: 34.0; 2.8e-4: 29.5; 4.0e-4: 35.0; 5.7e-4: 43.3; 8.0e-4: 50.8 | Bounded on both sides, within 2.0e-4 to 4.0e-4: identified |
| Share of the cobalt in the pentlandites | 0: 34.4; 0.03: 30.0; 0.044: 29.5; 0.06: 30.0; 0.09: 33.5; 0.12: 41.8; 0.18: 55.8 | Bounded on both sides, within 0 to 0.09, and 0 is excluded: the cobalt of the first three days is not in the pyrite |
| Activity per cell | 5.0e-16: 35.4; 2.3e-15: 33.6; 1.1e-14: 30.1; 5.5e-14: 29.5; 2.3e-13: 30.6; 1.1e-12: 45.4; 5.0e-12: 66.0 | Bounded on both sides, but over two decades (2.3e-15 to 1.1e-12): weakly identified |
| Jarosite | 4.1e-5: 30.1; 1.7e-4: 29.8; 5.4e-4: 29.5; 7.1e-4: 29.6; 2.9e-3: 36.0; 1.2e-2: 47.2; 5.0e-2: 90.6 | Bounded above (below 2.9e-3), flat below: the final iron only says that little jarosite forms. The calibration at 1e-5 failed |

| At 50 g/L | Measured | Simulated |
|---|---|---|
| Potential, root mean square deviation (mV) | | 16.6 (scale factor of 1.7 on the 10 mV given) |
| Cobalt yield, deviation (points); at day 13.9 | 79.5 | 1.1; 80.4 |
| Nickel yield, deviation (points); at day 14 | 60.9 | 2.0; 60.4 |
| Zinc yield, deviation (points) | | 8.1: the simulated zinc ends at 97.7 % (the reconciled sphalerite holds that part of the zinc analysed), the measured one goes from 84 to 100 % |
| Dissolved iron at day 14 (g/L) | 21.0 | 20.7 |
| pH, outside the objective, deviation | | 0.14: the measured pH is at 1.44 from day 6 and 1.33 at day 14, the simulated one reaches 1.50 at day 9 and stays there |
| Pyrite dissolved at day 14 | | 80 % |
| Jarosite formed | | 9.9 mmol (30 mmol of iron): K 72 %, NH4 27 %, H3O 1 %, **Na 0 %** |
| Ionic strength computed | | 0.32 to 0.81 mol/kg: below the limit of the B-dot model (formal: 1 to 3) |

- **First potential.** One hour after the addition the simulated potential is 688 mV, for
  647 mV measured; it reaches 647 mV 5.8 hours after the addition, with 0.117 mol of the
  0.144 mol of ferric iron reduced. The electrons then come from the fast sulfides
  (0.082 mol of the 0.135 mol they can give when oxidised to elemental sulfur; their
  sulfur is 0.071 mol) and from the pyrite (0.005 mol). The delay of one hour is assumed:
  with these parameters the first measurement would be 6 hours after the addition at
  50 g/L and 3.5 hours at 100 g/L.
  With a delay of six hours (`campaign_*_delay6h.yaml`, simulated with the same
  parameters, not calibrated again), the first potential is 644 mV at 50 g/L (647 measured)
  and 596 mV at 100 g/L (620 measured); the objective at 50 g/L goes from 29.5 to 41.9
  (potential 12.5 mV, cobalt 2.3 points, nickel 4.1 points), and the prediction at
  100 g/L fails the same five lines of the criterion. The delay of one hour is kept.
- **Sodium jarosite.** None forms: the sodium arrives with the base after day 8, when the
  potassium and the ammonium of the medium have made the jarosite, and its end member is
  the most soluble of the four.
- **Biology.** The potential is reproduced with parameters that the data hardly
  identify one by one: the growth rate reaches its upper bound within its interval, the
  activity per cell is known within two decades. The biomass
  simulated at day 14 (1.2e11 cells/mL, for 1e8 at the start) is a consequence of the
  nominal initial biomass, not a result.

### Acid and base: a control, not met

| Total, 50 g/L | Measured | Simulated |
|---|---|---|
| Base (mol of NaOH; g at 50 % per kg) | 0.274; 439 | 0.091; 146 |
| Base with the lower bound of the regulation at pH 1.3 | | 0.010; 16 |
| Acid (mol of H2SO4; g at 95 % per kg), published total | 0.153; 316 | 0.064; 132 |
| Acid, published total less the oxidation of the ferrous iron before the tailings | 0.081; 167 | 0.064; 132 |
| Net, base less two acids (mol), same two hypotheses | -0.032; +0.112 | -0.037 |

- **The total of base is three times too low** (-67 %), and nearly zero if the base only
  acts below pH 1.3: the regulation of the model adds what the balance of protons asks
  for and no more, when the test consumed both acid and base in quantity. The dates of
  the additions are not published; a regulation by hand that overshoots on one side and
  corrects on the other consumes more of both.
- **The net balance agrees under one hypothesis.** If the published acid does not count
  the oxidation of the ferrous iron before the tailings, the test took 0.032 mol of acid
  net and the model 0.037 mol. If it counts it, the test took 0.112 mol of base net: the
  model is then 0.15 mol of protons away. The article does not say which.
- **Sulfate yield of 0.64** (`campaign_50_yield064.yaml`, calibrated again): objective
  31.0 against 29.5, same parameters within their intervals; no base is consumed, 0.117 mol
  of acid is, and the simulated pH stays at 2.0 (deviation of 0.44 against 0.14). The
  measured pH, which falls to 1.33, and the base consumed exclude that case.

## Prediction at 100 g/L: the criterion is not met

Same parameters, twice the tailings, nothing else changed.

| Criterion at 100 g/L | Deviation | Limit | Met | At 50 g/L | Ratio (at most 2) |
|---|---|---|---|---|---|
| Cobalt yield, root mean square deviation (points) | 31.4 | 10 | **no** | 1.1 | 28 |
| Nickel yield, root mean square deviation (points) | 14.0 | 10 | **no** | 2.0 | 7.2 |
| Potential, root mean square deviation (mV) | 232 (64 over the first 14 days) | 30 | **no** | 16.6 | 14 |
| Dissolved iron at the end, relative deviation (%) | 76 (40.4 g/L for 23.0) | 20 | **no** | 1.6 | 48 |
| Total of base, relative deviation (%) | 33 (0.377 mol for 0.559) | 30 | **no** | 67 | 0.5 |

Without a criterion: zinc yield, deviation of 10.2 points (8.1 at 50 g/L); acid, 0.160 mol
simulated (166 g/kg) for 0.083 mol published (86 g/kg), or 0.011 mol less the oxidation of
the ferrous iron before the tailings; pH, deviation of 0.13.

- **The first three days are predicted**: the minimum of the potential (556 mV simulated
  at day 1 for 573 mV measured, against 626 and 624 mV at 50 g/L), the cobalt and the
  nickel of the fast sulfides, the slower zinc (20.6 % simulated at day 1 for 32.5 %
  measured, 56.6 and 51.1 % at 50 g/L).
- **After day 3 the model dissolves the same fraction of the pyrite at both pulp
  densities**: 89 % of the cobalt at day 14 at 100 g/L (80 % at 50 g/L), when the test
  gives 35.8 % (79.5 % at 50 g/L). The simulated potential is 75 mV above the measured one
  on average from day 6 to day 14; the pyrite is exhausted at day 16.4, after which the
  simulated potential has no meaning (no ferrous iron left: 1374 mV).
- **What the measurements say.** In 14 days the cobalt dissolved per litre is nearly the
  same in the two tests (7.9 and 7.1 mmol): the leaching is limited per litre of reactor,
  not per unit of surface of pyrite. With the parameters calibrated at 50 g/L the model
  shows no such limit: its rate follows the surface, and its biomass grows with the iron
  it oxidises, twice as much with twice the solid.

Oxygen taken up by the oxidation, per litre (mg/L/h): from the measured cobalt, as the
pyrite dissolved and oxidised to sulfate; in the model, a quarter of a mole per mole of
ferrous iron oxidised.

| Days | 0 to 3 | 3 to 6 | 6 to 10 | 10 to 14 | 14 to 17 | 17 to 20 |
|---|---|---|---|---|---|---|
| 50 g/L, from the measured cobalt | 23 to 58 | 77 | 94 | 112 | | |
| 50 g/L, simulated | 31 | 73 | 108 | 117 | | |
| 100 g/L, from the measured cobalt | 42 to 64 | 64 | 62 | 111 | 117 | 185 |
| 100 g/L, simulated | 48 | 153 | 250 | 268 | 108 | 0 |

- **No ceiling in the measurements.** Until day 14 the two tests take up the same oxygen
  per litre, 60 to 110 mg/L/h; the test at 100 g/L then rises to 185 mg/L/h, above the
  maximum of the test at 50 g/L (112 mg/L/h). A transfer of oxygen that limits the test at
  100 g/L would have to let 185 mg/L/h through, and would then not limit the test at
  50 g/L: the hypothesis of a limiting transfer is not supported by these figures alone.
- **But a limit per litre is there**: with these parameters the model asks for 250 to
  270 mg/L/h at 100 g/L from day 6 to day 14, two to four times what the test took up.
  The joint calibration below finds that limit in the model itself: the oxidation
  capacity of the biomass. No biomass, no dissolved oxygen and no ferrous iron are
  measured to confirm it.
- **Ionic strength.** Computed, it reaches 1.59 mol/kg in the simulated test at 100 g/L
  (above 1 mol/kg during 10 days), with 40 g/L of iron; it is 0.9 mol/kg when that
  simulation holds the 23 g/L of iron measured at the end of the test.
- **Sodium jarosite** at 100 g/L: none either (13.5 mmol of jarosite: K 52 %, NH4 45 %,
  H3O 2 %). The low final iron of the test (23 g/L for 66.5 % of the cobalt) is not
  explained by a sodium jarosite in this model: it is the pyrite that dissolves less.

### Regime of the calibrated model

Read on the two simulations above, from day 3 to day 14 (half-saturation 6.6e-3 mol/kg):

| Day | 3 | 6 | 10 | 14 |
|---|---|---|---|---|
| Ferrous iron over the half-saturation, 50 g/L; 100 g/L | 0.48; 0.70 | 0.19; 0.23 | 0.10; 0.11 | 0.05; 0.05 |
| Ferrous iron oxidised (mol/day), 50 g/L; 100 g/L | 0.16; 0.32 | 0.27; 0.60 | 0.36; 0.85 | 0.32; 0.64 |
| The same if the biomass were saturated (mol/day) | 0.50; 0.78 | 1.7; 3.2 | 4.0; 8.6 | 6.5; 14.3 |
| Simulated potential at 100 g/L less that at 50 g/L (mV) | -6 | +3 | +8 | +16 |
| Measured (mV) | -45 | -55 | -46 | -97 |

- **The calibrated model is limited by the surface of the pyrite.** The ferrous iron is
  well below the half-saturation: the biological oxidation is first order in ferrous iron
  and uses 5 to 30 % of what the biomass could oxidise. With twice the solid it oxidises
  twice as much, at the same potential.
- **The measurements describe the opposite regime**: a rate per litre that hardly depends
  on the solid, and a potential 45 to 97 mV lower at 100 g/L (66 mV on average over the
  eight common dates), as when the oxidation capacity per litre is saturated and the
  pyrite waits for its ferric iron.
- One pulp density does not tell the two regimes apart: the test at 100 g/L, calibrated
  alone, ends in the regime of the surface as well (last section).

## Joint calibration of the two pulp densities: criterion written before the computation

Is the failure of the prediction a defect of the structure of the model, or a defect of
identifiability with a single pulp density? The two tests are calibrated together
(`campaign_joint.yaml`), with the same 9 parameters, shared, and the lower bound of the
growth rate lowered to 0.01 per day. No change of the package, no other structure.

At least eight starts in two families: around the calibration at 50 g/L, and around a
start built by hand in the regime where the oxidation capacity limits (half-saturation of
1e-4 mol/kg, growth rate of 0.07 per day, activity of 1.5e-12 mol per cell and per day,
constant of the pyrite five times that of the calibration at 50 g/L;
`campaign_joint_capacity.yaml`).

**Criterion**: the limits of the prediction above, on each of the two tests. Cobalt and
nickel within 10 points of root mean square deviation, potential within 30 mV, dissolved
iron at the end within 20 %, total of base within 30 %.

- **Met on both tests**: the structure is enough, and the example shows a defect of
  identifiability with a single pulp density. A cross-check follows: calibration at
  100 g/L alone, prediction of the test at 50 g/L.
- **Not met**: a limit per litre is missing in the model (transfer of oxygen, or a
  ceiling of the biomass). It is documented and left to the gas phase.

The total of base is not in the objective and is already missed at 50 g/L by the
calibration of that test alone (above): the criterion is kept as written, and that line
is read with it.

## Joint calibration: the criterion is not met, the limit per litre is in the model

![The two tests calibrated together](leaching_joint_capacity.png)

Ten starts, each run until two rounds of four iterations in a row gain less than 0.05 on
the objective (rounds of twenty iterations to finish the last two; 68 points; the
uncertainties of the potential are estimated, the others kept):

| Family | Starts | Objective reached | End |
|---|---|---|---|
| Around the start built by hand | That start and the four drawn | 128.44, 128.46, 128.51, 128.53, 128.55 | Converged, same point within the intervals below |
| Around the calibration at 50 g/L | Three of the four drawn | 210.94, 211.05, 211.19 | Converged on a second minimum |
| | The calibration at 50 g/L itself and the fourth drawn | 128.81, 129.72 | The first converged, the second still going down when stopped; both in the regime of the first family, within the intervals below |

| Parameter | Calibration at 50 g/L | Joint calibration (95 % interval, linearised) |
|---|---|---|
| Constant of the pyrite (mol/m2/s at the reference) | 2.79e-4 | 4.18e-4 (2.7e-4 to 6.4e-4) |
| Constant of the fast sulfides | 1.04 | 0.363 (0.23 to 0.56) |
| Share of the cobalt in the pentlandite | 0.044 | 0.027 (0 to 0.057) |
| Share of the nickel in the fast sulfides | 0.099 | 0.085 (0.057 to 0.113) |
| Share of the nickel that is refractory | 0.270 | 0.124 (0.053 to 0.195) |
| Growth rate (1/day) | 1.78 | **0.080** (0.066 to 0.096) |
| Activity per cell (mol/cell/day) | 5.5e-14 | **1.30e-12** (1.12e-12 to 1.52e-12) |
| Half-saturation (mol/kg) | 6.6e-3 | **1.0e-5, on its lower bound** |
| Rate of the jarosite | 5.4e-4 | 1.66e-3 (8.4e-4 to 3.3e-3) |

Read against the criterion written above, on each test:

| Limit | 50 g/L | Met | 100 g/L | Met |
|---|---|---|---|---|
| Cobalt yield, deviation within 10 points | 3.4 | yes | 2.2 | yes |
| Nickel yield, deviation within 10 points | 3.0 | yes | 2.4 | yes |
| Potential, deviation within 30 mV | 46.0 | **no** | 35.8 | **no** |
| Dissolved iron at the end within 20 % | 22 % (16.4 g/L for 21.0) | **no** | 14 % (26.2 g/L for 23.0) | yes |
| Total of base within 30 % | 39 % (0.167 mol for 0.274) | **no** | 35 % (0.361 mol for 0.559) | **no** |

Without a criterion: zinc, 7.2 and 6.2 points; pH, 0.11 and 0.14; acid of the regulation,
0.048 mol at 50 g/L (99 g/kg, for 316 published, or 167 less the oxidation of the ferrous
iron before the tailings) and 0.126 mol at 100 g/L (131 g/kg, for 86 or 12). The net
balance, base less two acids, is +0.071 mol at 50 g/L (-0.032 or +0.112 measured, under
the same two readings) and +0.109 mol at 100 g/L (+0.392 or +0.536 measured). Over its
own points the test at 50 g/L goes from an objective of 29.5 to 66.5.

**The criterion is not met, read as written**: the potential on both tests, the final
iron at 50 g/L, the base on both. **The alternative written beforehand was too sharp.**
It attached to that case the conclusion that a limit per litre is missing in the model;
the tables below show a limit per litre at work in it, and failures of another kind.

| Day | 3 | 6 | 10 | 14 |
|---|---|---|---|---|
| Ferrous iron over the half-saturation, 50 g/L; 100 g/L | 595; 4130 | 349; 1430 | 174; 890 | 54; 520 |
| Rate of oxidation over the capacity of the biomass, 50 g/L; 100 g/L | 1.00; 1.00 | 1.00; 1.00 | 0.99; 1.00 | 0.98; 1.00 |
| Simulated potential at 100 g/L less that at 50 g/L (mV) | -52 | -37 | -42 | -58 |
| Measured (mV) | -45 | -55 | -46 | -97 |

| Oxygen per litre (mg/L/h), days | 0-1 | 1-3 | 3-6 | 6-10 | 10-14 | 14-17 | 17-20 |
|---|---|---|---|---|---|---|---|
| 50 g/L, from the measured cobalt | 58 | 23 | 77 | 94 | 112 | | |
| 50 g/L, simulated | 47 | 49 | 63 | 82 | 111 | | |
| 100 g/L, from the measured cobalt | 64 | 42 | 64 | 62 | 111 | 117 | 185 |
| 100 g/L, simulated | 44 | 53 | 62 | 83 | 113 | 149 | 189 |

What the joint calibration establishes:

- **The same structure reproduces both pulp densities** on three counts: the yields of
  cobalt and nickel (2.2 to 3.4 points), the oxygen demand per litre (49 mg/L/h over the
  first three days and 112 over days 10 to 14 in both simulations, close to what the
  measured cobalt gives), and the gap of potential between the two tests (37 to 58 mV
  lower at 100 g/L, for 45 to 97 measured).
- **The limit per litre is the oxidation capacity of the biomass.** The calibration
  moves to the regime opposite to that of the calibration at 50 g/L: the biomass is
  saturated in ferrous iron from the first days, and the oxidation per litre is the
  number of cells times their activity, whatever the solid. That capacity grows at 0.08
  per day (a doubling in 8.7 days).
- **The oxygen demand per litre grows with time at both pulp densities**: from the
  measured cobalt, 58 to 112 mg/L/h in 14 days at 50 g/L, 64 to 185 in 20 days at
  100 g/L. That is the signature of a capacity that grows, not of a transfer of oxygen
  at a constant kLa, which would cap the demand. These data do not call for the
  dissolved oxygen as a state of the model; the gas phase stays planned for itself.
- **The biological parameters are effective.** They only carry the level and the slope
  of that capacity (activity 24 times that of the calibration at 50 g/L, growth 22 times
  slower, half-saturation on the lowest value allowed). No biomass is measured: they are
  not a measured biology.

What fails, and is not a limit per litre:

- **The potential of the first two days.** The simulated potential is 70 mV above the
  measured one on both tests (716, 697 and 740 mV for 647, 624 and 662 at 50 g/L): the
  biology of the model has no lag phase and oxidises at full capacity from the first
  hour (the same defect as in example 4; `docs/src/limits.md`). From day 3 the deviation
  is 29.7 mV at 50 g/L, where the simulated potential stays 30 to 40 mV below the
  measured one after day 8, and 14.4 mV at 100 g/L. The uncertainty of the potential
  estimated by the calibration is 41 mV (10 mV given, multiplied by 4.08).
- **The total of base**, 35 to 39 % too low on both tests; closer than with the
  calibration at 50 g/L alone (67 %): the pH reaches 1.5 near day 7 instead of day 9.
- **The final iron at 50 g/L, by little**: 22 % too low for a limit of 20 %, with the
  pyrite dissolved to 73 % and 29 mmol of jarosite.

Two notes on the computation:

- **Second minimum (objective 211).** Three starts end in the regime of the calibration
  at 50 g/L (growth rate 0.9 per day, half-saturation at its upper bound, rate of the
  jarosite on its lower bound): a compromise that misses the cobalt of the test at
  50 g/L by 19.5 points and consumes no base there.
- **Balance check.** In the regime where the oxidation capacity limits, the element
  balance of the simulations first lay between 0.4e-8 and 1.8e-8, around the tolerance
  of the check of the package (1e-8), and simulations rejected stopped three of the ten
  starts. The cause was the scale of the two equations written in cells (growth of the
  biomass and extent of that growth), 1e11 times that of the balances in moles; the
  package now weights them (`docs/src/reactor.md`), and the balance closes at 5e-15
  with the tolerance unchanged. The ten starts were run again with that correction:
  the figures above are theirs.

## Calibration at 100 g/L alone: criterion written before the computation

Does the test at the higher pulp density identify the regime alone? The test at 100 g/L
is calibrated alone (`campaign_100alone.yaml`: the 9 parameters and the bounds of the
joint calibration), from two families of starts as above (around the calibration at
50 g/L, and around the start built by hand where the oxidation capacity limits;
`campaign_100alone_capacity.yaml`). The test at 50 g/L is then simulated with the values
found, without any change.

**Criterion**, on the predicted test at 50 g/L: the limits of the prediction above. Cobalt
and nickel within 10 points of root mean square deviation, potential within 30 mV,
dissolved iron at the end within 20 %, total of base within 30 %. The regime found
(ferrous iron over the half-saturation, rate of oxidation over the capacity of the
biomass) is reported with the deviations.

## Calibration at 100 g/L alone: the regime is not identified, the prediction at 50 g/L fails

![The test at 100 g/L calibrated alone, the test at 50 g/L predicted](leaching_100alone.png)

Eight starts in the two families (38 points), run as for the joint calibration:

| Family | Objective reached | End |
|---|---|---|
| Around the start built by hand | 41.08, 41.09, 41.09, 41.13 | Converged |
| Around the calibration at 50 g/L | 41.02, 41.05, 41.76 | Converged |
| | 41.94 | Still going down when stopped |

All eight are in the same regime, within the intervals below.

| Parameter | Joint calibration | Calibration at 100 g/L alone (95 % interval, linearised) |
|---|---|---|
| Constant of the pyrite (mol/m2/s at the reference) | 4.18e-4 | 3.45e-4 (2.4e-4 to 4.9e-4) |
| Constant of the fast sulfides | 0.363 | 0.95 (0.47 to 1.93) |
| Share of the cobalt in the pentlandite | 0.027 | 0.038 (0.001 to 0.075) |
| Share of the nickel in the fast sulfides | 0.085 | 0.089 (0.051 to 0.127) |
| Share of the nickel that is refractory | 0.124 | 0.004 (0 to 0.122) |
| Growth rate (1/day) | 0.080 | **0.56** (0.33 to 0.95) |
| Activity per cell (mol/cell/day) | 1.30e-12 | **4.1e-13** (2.1e-13 to 7.8e-13) |
| Half-saturation (mol/kg) | 1.0e-5, on its lower bound | **1.0e-2, on its upper bound** |
| Rate of the jarosite | 1.66e-3 | 6.8e-3 (1.7e-3 to 2.7e-2) |

Read against the criterion written above, on the predicted test:

| Limit | 50 g/L, predicted | Met | 100 g/L, calibrated |
|---|---|---|---|
| Cobalt yield, deviation within 10 points | 21.8 | **no** | 1.5 |
| Nickel yield, deviation within 10 points | 10.9 | **no** | 1.4 |
| Potential, deviation within 30 mV | 57.6 | **no** | 21.7 |
| Dissolved iron at the end within 20 % | 69 % (6.4 g/L for 21.0) | **no** | 8 % (21.2 g/L for 23.0) |
| Total of base within 30 % | 51 % (0.136 mol for 0.274) | **no** | 34 % (0.369 mol for 0.559) |

Without a criterion: zinc, 7.9 and 6.4 points; pH, 0.09 and 0.11; acid of the regulation,
0.003 mol at 50 g/L (7 g/kg, for 316 published, or 167 less the oxidation of the ferrous
iron before the tailings) and 0.080 mol at 100 g/L (83 g/kg, for 86 or 12).

| Day | 3 | 6 | 10 | 14 |
|---|---|---|---|---|
| Ferrous iron over the half-saturation, 50 g/L; 100 g/L | 1.0; 8.2 | 0.46; 0.66 | 0.29; 0.39 | 0.21; 0.27 |
| Rate of oxidation over the capacity of the biomass, 50 g/L; 100 g/L | 0.50; 0.89 | 0.32; 0.40 | 0.23; 0.28 | 0.17; 0.22 |
| Simulated cobalt yield (%), 50 g/L; 100 g/L | 5.5; 4.4 | 11.5; 9.3 | 22.1; 20.5 | 35.2; 36.1 |
| Measured cobalt yield (%), 50 g/L; 100 g/L | 7.4; 5.1 | 23.0; 11.8 | 48.5; 20.4 | 79.5; 35.8 |
| Simulated potential at 100 g/L less that at 50 g/L (mV) | -60 | -3 | +3 | +9 |
| Measured (mV) | -45 | -55 | -46 | -97 |

- **The criterion is not met on any line.**
- **The test at 100 g/L does not identify the regime alone.** Both families of starts end
  at the same point, and the starts built where the oxidation capacity limits leave that
  regime: the half-saturation goes from 1e-4 mol/kg to its upper bound, 1e-2. From day 6
  the ferrous iron is 0.3 to 0.7 times the half-saturation and the biomass oxidises at
  22 to 40 % of its capacity: the oxidation is first order in ferrous iron and follows
  the surface of the pyrite, as in the calibration at 50 g/L alone.
- **Predicted at 50 g/L: the same yields with half the solid** (35.2 % of the cobalt at
  day 14 for 36.1 % at 100 g/L), when the test gives 79.5 %. It is the failure of the
  prediction from 50 to 100 g/L seen from the other side: the cobalt 31 points too high
  there, 22 points too low here (root mean square deviations), and no gap of potential
  between the two tests after day 6.
- **Each test alone is better reproduced in the regime of the surface** than by the
  joint calibration, which is why neither finds the other regime. Objective of each
  test, read alone, with the three sets of values:

| Values calibrated on | Test at 50 g/L (30 points) | Test at 100 g/L (38 points) |
|---|---|---|
| The test at 50 g/L alone | 29.5 | 262.1 |
| The test at 100 g/L alone | 160.2 | 41.0 |
| Both tests | 66.5 | 61.1 |

- **Where the gain comes from.** At 100 g/L alone the potential of the first three days
  is followed (589 mV simulated at day 1 for 573 measured): with a high
  half-saturation the biomass oxidises slowly while the ferrous iron is low, which
  stands in for the lag phase that the model does not have. The joint calibration cannot
  use that freedom: it needs the half-saturation low for the capacity to limit.
- **What tells the regimes apart is the comparison of the two pulp densities**: the same
  leaching per litre with twice the solid, and a potential 45 to 97 mV lower. Neither
  curve holds that information alone.

## What the example shows

- **One pulp density does not tell a kinetics limited by the surface of the mineral from
  one limited by the oxidation capacity.** Calibrated alone, each of the two tests is
  reproduced closely with 9 parameters, in the regime of the surface, and predicts the
  other one badly: the cobalt 31 points too high from 50 to 100 g/L, 22 points too low
  from 100 to 50 g/L.
- **Calibrated on both pulp densities, the same structure finds the other regime**, a
  saturated biomass whose oxidation capacity grows slowly, and reproduces at both
  densities the yields of cobalt and nickel, the oxygen demand per litre and the gap of
  potential between the tests. The limit per litre is in the model: it is that capacity.
  Its three biological parameters are effective: no biomass is measured.
- **The criterion written beforehand is not met by the joint calibration**, for reasons
  that are not a limit per litre: the potential of the first two days (no lag phase in
  the biology of the model), the totals of base, and the final iron at 50 g/L by little.
- **The oxygen demand per litre grows with time at both pulp densities**, unlike a
  transfer of oxygen at a constant kLa. These tests do not call for the dissolved oxygen
  as a state of the model.
- The totals of acid and base are not reproduced, even at 50 g/L; their net balance is,
  for the calibration at 50 g/L alone, under one of the two readings of the published acid.

Not done: a lag phase of the biology (noted in `docs/src/limits.md`), and the transfer of
oxygen with the dissolved oxygen as a state, which belongs to the gas phase and is planned
for itself. No other structure was tried.

## Commands

```
julia --project=. -t 4 examples/05_makinen_pulp_density/calibrate.jl fit 50 starts=5 candidates=100 decades=1 iterations=25 nopolish
julia --project=. -t 4 examples/05_makinen_pulp_density/calibrate.jl fit 50 starts=0 iterations=8 nopolish from=50
julia --project=. examples/05_makinen_pulp_density/calibrate.jl profile 50 pyrite 7 between=1.0e-4,8.0e-4 iterations=10 continuation
julia --project=. examples/05_makinen_pulp_density/calibrate.jl fit 50_yield064 starts=0 iterations=8 nopolish from=50
julia --project=. examples/05_makinen_pulp_density/run.jl
julia --project=. examples/05_makinen_pulp_density/run.jl pH13
julia --project=. examples/05_makinen_pulp_density/run.jl yield064
julia --project=. examples/05_makinen_pulp_density/run.jl delay6h
julia --project=. -t 2 examples/05_makinen_pulp_density/calibrate.jl starts joint_capacity starts=4 candidates=100 decades=1 seed=1
julia --project=. -t 2 examples/05_makinen_pulp_density/calibrate.jl starts joint starts=4 candidates=100 decades=1 from=50 seed=2
julia --project=. -t 2 examples/05_makinen_pulp_density/calibrate.jl starts joint_capacity resume rounds=4
julia --project=. -t 2 examples/05_makinen_pulp_density/calibrate.jl starts joint resume iterations=20 rounds=3
julia --project=. examples/05_makinen_pulp_density/run.jl fit=joint_capacity
python examples/05_makinen_pulp_density/plot.py fit=joint_capacity
julia --project=. -t 2 examples/05_makinen_pulp_density/calibrate.jl starts 100alone_capacity starts=3 candidates=60 decades=1 rounds=6 seed=1
julia --project=. -t 2 examples/05_makinen_pulp_density/calibrate.jl starts 100alone starts=3 candidates=60 decades=1 from=50 rounds=6 seed=1
julia --project=. -t 2 examples/05_makinen_pulp_density/calibrate.jl starts 100alone resume rounds=6
julia --project=. examples/05_makinen_pulp_density/run.jl fit=100alone
python examples/05_makinen_pulp_density/plot.py fit=100alone
python examples/05_makinen_pulp_density/plot.py
```

A simulation takes three seconds; the draw of starts twenty minutes on four cores, a
profile more than an hour on one. A family of five starts of the joint calibration takes
one to two hours on two cores, a family of four starts of the calibration at 100 g/L
alone about an hour; `resume` continues the starts that have not converged, `recheck`
all of them.
