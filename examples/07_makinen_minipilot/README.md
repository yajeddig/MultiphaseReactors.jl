# Example 7: a mini-pilot run continuously, then in batch, predicted

> **What the example teaches.** Parameters calibrated on batch tests do not carry to a
> reactor run continuously. The set that reproduces the two 1 L tests of example 5 has a
> biomass that grows at 0.08 per day; fed at a dilution rate of 0.30 per day, the reactor
> of the model loses its biomass and stops leaching. **The prediction fails**, and it is
> reported as it is. A batch test does not say whether the biomass holds against a
> withdrawal; a continuous run does, and it also reads a combination of the growth rate
> and of the half-saturation that the batch tests leave open.

Bioleaching of cobalt-bearing pyrite tailings in a 10 L stirred reactor at 30 degC and
100 g/L of solid (Mäkinen et al., 2020, Hydrometallurgy 196, 105418,
doi 10.1016/j.hydromet.2020.105418, Fig. 4): the reactor is fed continuously with pulp at
a residence time of 79 h, then the pump is stopped and the test goes on in batch.
**The model and its parameters are those of the 1 L reactors of example 5, without any
change**: nothing is calibrated on the mini-pilot. The example tests whether parameters
calibrated on batch tests predict a continuous regime and the batch that follows it.

| File | Content |
|---|---|
| `config.yaml` | The mini-pilot, base case: extends the test at 100 g/L of example 5 and adds the iron of the start-up, the pH of the regulation, the pulp fed and the withdrawal |
| `config_1tau.yaml`, `config_2tau.yaml`, `config_5tau.yaml` | Sensitivity to the state at day 0 |
| `config_160h.yaml` | Sensitivity to the durations |
| `campaign.yaml` | The five trials and the nine parameters of example 5, with their targets |
| `run.jl` | Simulates the trials with three sets of parameters of example 5, prints the tables below, writes `results.csv` |
| `plot.py` | `minipilot.png` from `results.csv` (needs matplotlib) |
| `config_age_classes.yaml`, `config_age_classes_1tau.yaml` | The base case and the trial `1tau` with age classes for the solids of the pulp |
| `campaign_age_classes.yaml`, `age_classes.jl` | These two trials with one population and with age classes, for two sets of parameters: tables of the section "With age classes", `results_age_classes.csv` |

```
julia --project=. examples/07_makinen_minipilot/run.jl
julia --project=. examples/07_makinen_minipilot/age_classes.jl      # three to four minutes
```

## Data

Fig. 4 of the article gives the yields of Co, Zn, Ni, Cu and Fe "from the leachate" at
12 dates: days 0, 1, 2, 3, 4, 6 and 7 in the continuous phase, days 8, 9, 10, 11 and 14
in the batch phase (`data/experiments/makinen2020/donnees/fig4_mini_pilote_rendements.csv`,
60 points). The text gives the potentials, the acid and the base consumed and the final
yields, from the leachate and from the solid residue (`texte_mini_pilote.csv`). The
conditions and what the article leaves out are in `metadata.yaml`.

| Quantity | Value | Source |
|---|---|---|
| Residence time | 79 h, that is a dilution rate of 0.304 per day | Section 2.4 |
| Potential of the continuous phase | +810 mV, stable; the flow was set to hold it | Section 3.3 |
| Yields of the continuous phase, mean of the 7 points | Co 31.3 %, Ni 25.8 %, Zn 95.9 % | Fig. 4 |
| Yields at the end, from the leachate | Co 87 %, Ni 67 %, Zn 100 %, Cu 43 %, Fe 100 % | Text |
| Yields at the end, from the solid residue | Co 51 %, Ni 31 %, Zn 100 %, Cu 69 %, Fe 59 % | Text |
| Acid of the continuous phase | 8 g of H2SO4 at 95 % per kg of tailings | Section 3.3 |
| Base of the batch phase | 214 g of NaOH at 50 % per kg of tailings | Section 3.3 |
| Potential at the end | +875 mV (data not shown) | Section 3.3 |

Points on which the article disagrees with itself:

| Point | Values | What the example does |
|---|---|---|
| Duration of the continuous phase | 7 days (section 2.4, axis of Fig. 4) or 160 h (section 3.3) | 7 days; 160 h as a sensitivity |
| Duration of the batch phase | 7 days (axis of Fig. 4) or 171 h (section 3.3) | 7 days; 171 h as a sensitivity |
| pH | About 1.6 (section 2.4) or 1.5 (section 3.3) | Held between 1.5 and 1.6 |
| Base | NaOH 10 M (section 2.4), consumption in NaOH at 50 % (section 3.3) | Sodium hydroxide; consumption compared in g of NaOH at 50 % |
| Final yields | From the leachate or from the residue: 36 points apart for cobalt and for nickel, 41 for iron | Both are reported; the criterion reads the end of the test against the interval between them |

**What the test can settle.** At the end of the test the two published balances of cobalt
are 36 points apart. A prediction cannot be confirmed at the end of the test to better
than that interval, whatever the model.

## Model

That of example 5 (`../05_makinen_pulp_density/README.md`): minerals, rate laws, biology,
jarosite, activity model. What the mini-pilot adds, times in days on the axis of Fig. 4,
for one litre of reactor taken as one kg of water. What is assumed is marked.

| Item | Choice | Status |
|---|---|---|
| Start-up | Medium of table 3 with 453 g of FeSO4.7H2O in 10 L (0.1629 mol/L), oxidised up to +875 mV, then 100 g/L of tailings | The tailings are added at once (**assumed**: doses of 250 g, dates not published) |
| Batch before the feed | 20 days, the duration of the test at 100 g/L of example 5 | **Assumed**: duration of the start-up not published |
| Pulp fed | Medium of table 3 without iron, 100 g/L of tailings in the proportions of the charge, residence time of 79 h | **Assumed**: no acid in the feed (its pH is not given) and no cell in the feed. The tailings were not sterilised (section 2.1): the pulp fed could carry cells, in a number that is not given, and a feed that carries cells reduces the washout (results below) |
| Withdrawal | The suspension as it is in the reactor, at the flow of the feed; none after day 7 | Outlet not described in the article; inlet and outlet flows equal (caption of Fig. 4) |
| Biomass | The law of example 5: Monod growth on the nominal ferrous iron, without decay and without maintenance. The cells leave with the suspension | As in example 5, where no biomass is measured |
| State at day 0 | The steady state of the model: the reactor is fed during ten residence times before day 0 | **Assumed**: the article does not describe the reactor at day 0. Sensitivity below |
| Solids fed | The particles fed join those of the same mineral in the reactor: one population per mineral, at the size of the mean volume of its particles | Limit of the package: at steady state the conversion is overestimated, by 0.4 point at a conversion of 30 % and by 4 to 6 points above 65 % (`docs/src/feeds.md`) |
| pH | Acid above 1.6, base below 1.5, two continuous regulations as in example 5 | The additions, made by hand, are not published |
| Oxygen | Not a variable: it does not limit the oxidation | **Assumed**. The air flow per litre is half that of the 1 L reactors (0.5 against 1 L/min per litre) |
| Carbon | Not a variable: it does not limit the growth | **Assumed**. The tailings hold 1.2 % of calcite, against the 2 % of carbonates recommended as a source of carbon (section 4) |

| Element | Carrier in the model | Status in this example |
|---|---|---|
| Co | Pyrite and pentlandites | Predicted |
| Ni | Pentlandites, pyrite, and a refractory share in no solid | Predicted |
| Zn | Sphalerite, which holds 97.7 % of the zinc analysed | Predicted |
| Fe | Sulfides; jarosite as a sink | Reported without a criterion: the basis of the published yield is not given, and the silicates and the oxidised iron sulfide are not in the model. The iron of the start-up counts in the simulated leachate until it is washed out (nothing left of it at day 0 of the base case) |
| Cu | None: no component, no solid, no data in the 1 L reactors | **Not predicted** |

Three sets of parameters of example 5 are simulated. The main one is that of the two
pulp densities calibrated together (`fit_joint_capacity.toml`), the only one that
reproduces both 1 L tests. The two others are reported: the test at 50 g/L alone
(`fit_50.toml`) and the test at 100 g/L alone (`fit_100alone.toml`).

**A risk known before the computation.** The dilution rate is 0.304 per day. The growth
rate at saturation of the main set is 0.080 per day (0.066 to 0.096): below the dilution
rate, the biomass of the model is washed out of a reactor fed continuously, whatever the
ferrous iron. The two other sets have 1.8 per day (not identified between 0.29 and 5)
and 0.56 per day (0.33 to 0.95). If the simulation confirms the washout with the main
set, the result is reported as it is, without a new calibration.

## Criterion, written before the computation

The four lines and the rule of the three verdicts below were committed together, with
the configuration, before the first computation of the mini-pilot, and have not been
changed since. Yields from the leachate, in points of yield; the sampling dates of
Fig. 4 are taken as whole days.

| Line | Measured | Limit |
|---|---|---|
| 1. Plateau: mean of the 7 points of days 0 to 7, for Co, Ni and Zn | 31.3, 25.8 and 95.9 % | Simulated mean within 10 points, each |
| 2. Potential of the plateau: mean at the same dates | +810 mV | Within 30 mV |
| 3. Rise in batch: the 5 points of days 8 to 14, for Co and Ni | Fig. 4 | Root mean square deviation of 10 points at most, each |
| 4. End of the test, for Co, Ni and Zn | Leachate and residue: 87 and 51, 67 and 31, 100 and 100 % | Simulated yield inside the interval between the two, widened by 10 points: 41 to 97, 21 to 77, 90 to 110 % |

Three verdicts:

| Verdict | Condition |
|---|---|
| Held | The four lines are met |
| Compatible with the experimental uncertainty | Not held, but lines 2 and 4 are met and the yields of lines 1 and 3 are within their limit of the band between the yield from the leachate and that yield brought to the residue. The band of an element goes from its measured yield times the final ratio of its two balances (51/87 for Co, 31/67 for Ni, 1 for Zn) to its measured yield |
| Failed | Otherwise |

The verdict is that of the main set of parameters in the base case. The other sets and
the sensitivities are reported with their own verdict; none of them replaces it.

Reported without a criterion: the iron yield from the leachate and from the residue, the
copper (data only), the acid of the continuous phase, the base of the batch phase, the
potential at the end, the pH, the drift of the cobalt yield between day 0 and day 7
(measured: from 33.9 to 28.4 %), the biomass, and the growth rate against the dilution
rate.

If the prediction departs from the measurements, it is kept as it is, with the table of
the deviations by phase, the three sets of parameters and the sensitivities below.

## Sensitivities

| Trial | What changes | Why |
|---|---|---|
| `1tau`, `2tau`, `5tau` | 1, 2 and 5 residence times of continuous feed before day 0, instead of ten | The state at day 0 is not published; 160 h are two residence times, and the measured cobalt yield still drifts over them |
| `160h` | Continuous phase of 160 h, batch phase of 171 h | The durations of section 3.3 |

No variant with a withdrawal that leaves solid behind is simulated (see the note on the
two balances in the results).

## Results

![Mini-pilot, three sets of parameters of example 5 against the measurements](minipilot.png)

### Verdict: failed

With the main set of parameters, in the base case, none of the nine lines of the
criterion is met.

| Main set, base case | Measured | Simulated | Deviation | Limit | Met |
|---|---|---|---|---|---|
| Plateau of days 0 to 7, Co (%) | 31.3 | 0.0 | 31.2 | 10 | no |
| Plateau of days 0 to 7, Ni (%) | 25.8 | 0.0 | 25.7 | 10 | no |
| Plateau of days 0 to 7, Zn (%) | 95.9 | 0.1 | 95.8 | 10 | no |
| Potential of the plateau (mV) | 810 | 390 | 420 | 30 | no |
| Rise in batch, Co, root mean square deviation (points) | | | 65.8 | 10 | no |
| Rise in batch, Ni, root mean square deviation (points) | | | 48.0 | 10 | no |
| End of the test, Co (%), between 51 and 87 | | 0.0 | 51 below | 10 | no |
| End of the test, Ni (%), between 31 and 67 | | 0.0 | 31 below | 10 | no |
| End of the test, Zn (%), 100 | | 0.0 | 100 below | 10 | no |

The biomass of the model is washed out, as feared before the computation. It grows at
0.080 per day at most and is withdrawn at 0.304 per day: its number falls as
`exp(-(0.304 - 0.080) t)`, from 4.9e8 cells/mL at the end of the start-up batch to
3.0e5 at day 0, ten residence times later, and 6.2e4 at day 7. Without biomass the
ferric iron is not regenerated and nothing is leached. The potential of 390 mV has no
other meaning than this: the model has no chemistry for such a solution. In the batch
phase the biomass grows again by a factor of 1.7 in seven days, far from enough.

No parameter is calibrated again: the result stands as the prediction of the main set.

### Sensitivities and the two other sets

Simulated values; for the rise in batch, the root mean square deviation.

| Parameters | Trial | Plateau: Co (%) | Ni (%) | Zn (%) | Potential (mV) | Rise: Co (points) | Ni (points) | End: Co (%) | Ni (%) | Zn (%) | Lines met | Verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Measured | | 31.3 | 25.8 | 95.9 | 810 | | | 51 to 87 | 31 to 67 | 100 | | |
| Main set | Base case | 0.0 | 0.0 | 0.1 | 390 | 65.8 | 48.0 | 0.0 | 0.0 | 0.0 | 0 of 9 | Failed |
| Main set | `1tau` | 20.1 | 22.3 | 72.0 | 694 | 54.9 | 33.2 | 14.0 | 17.7 | 97.1 | 2 of 9 | Failed |
| Main set | `2tau` | 10.2 | 13.6 | 52.0 | 650 | 59.9 | 37.8 | 7.3 | 12.2 | 59.6 | 0 of 9 | Failed |
| Main set | `5tau` | 1.4 | 2.5 | 6.9 | 556 | 65.1 | 46.9 | 0.9 | 1.4 | 2.4 | 0 of 9 | Failed |
| Main set | `160h` | 0.0 | 0.0 | 0.1 | 391 | 65.8 | 48.0 | 0.0 | 0.0 | 0.0 | 0 of 9 | Failed |
| 50 g/L alone | Base case | 20.3 | 20.3 | 92.6 | 787 | 21.5 | 11.3 | 71.9 | 54.4 | 97.5 | 6 of 9 | Compatible |
| 50 g/L alone | `1tau` | 39.4 | 33.0 | 95.3 | 813 | 10.3 | 3.7 | 83.8 | 62.3 | 97.5 | 8 of 9 | Compatible |
| 50 g/L alone | `2tau` | 30.7 | 27.2 | 94.6 | 802 | 14.8 | 6.7 | 79.2 | 59.3 | 97.5 | 8 of 9 | Compatible |
| 50 g/L alone | `5tau` | 22.2 | 21.6 | 93.1 | 790 | 20.1 | 10.4 | 73.4 | 55.4 | 97.5 | 7 of 9 | Compatible |
| 50 g/L alone | `160h` | 20.5 | 20.5 | 93.3 | 788 | 19.1 | 9.7 | 72.9 | 55.1 | 97.5 | 7 of 9 | Compatible |
| 100 g/L alone | Base case | 6.7 | 11.5 | 69.6 | 697 | 52.5 | 30.2 | 21.0 | 25.1 | 97.6 | 2 of 9 | Failed |
| 100 g/L alone | `1tau` | 24.6 | 28.5 | 87.7 | 750 | 42.1 | 20.4 | 34.1 | 37.5 | 97.8 | 5 of 9 | Failed |
| 100 g/L alone | `2tau` | 15.9 | 20.2 | 82.2 | 732 | 46.9 | 24.9 | 28.2 | 31.9 | 97.7 | 3 of 9 | Failed |
| 100 g/L alone | `5tau` | 8.1 | 12.8 | 72.5 | 706 | 51.6 | 29.3 | 22.2 | 26.3 | 97.7 | 2 of 9 | Failed |
| 100 g/L alone | `160h` | 6.8 | 11.6 | 70.6 | 700 | 51.8 | 29.6 | 21.4 | 25.5 | 97.6 | 2 of 9 | Failed |

"Compatible" stands for "compatible with the experimental uncertainty".

- **The failure of the main set does not depend on the state at day 0.** Fed during one
  residence time only, the reactor still holds at day 0 the leachate of its start-up
  batch (cobalt at 35.6 %, for 33.9 measured), but the washout is under way: the cobalt
  yield loses 27 points in seven days, for 5.5 measured, and the potential goes from 742
  to 643 mV, for a potential measured stable at +810 mV.
- **The durations of section 3.3 change nothing** to any verdict.
- **The set calibrated at 100 g/L alone keeps its biomass and fails all the same**: its
  potential settles at 697 mV, 113 mV below the measurement (next section).
- **The set calibrated at 50 g/L alone is the only one near the measurements** (section
  after the next).

### What the continuous regime says of the growth rate

A stirred reactor whose withdrawal takes the suspension as it is keeps its biomass only
if the cells grow as fast as they leave. For the law of the package (`MonodPirt`), with
`X` the cells, `S` the ferrous iron, `D` the dilution rate and `kd` the decay rate:

```
dX/dt = (mu - kd - D) X          mu = mu_max S / (Ks + S)

steady state with cells:   mu = D + kd   =>   Fe(II) = Ks (D + kd) / (mu_max - D - kd)   if mu_max > D + kd
```

The ferrous iron of a steady state is fixed by these numbers, whatever the activity per
cell and the amount of solid. The maintenance of the law changes the iron oxidised per
cell, hence the number of cells, and leaves this balance as it is. Both statements are
tested on a small reactor (`test/reactor/test_biology.jl`).

**Here the decay and the maintenance are zero.** The biology of example 5 gives a growth
rate, an activity per cell and a half-saturation; it declares no decay and no
maintenance, no inhibition by the ferric iron and no limit by oxygen, and no biomass is
measured in its tests to identify any of them. The parameters are taken without change,
so none is added, and the form that applies is

```
Fe(II) = Ks D / (mu_max - D)        if mu_max > D
```

A decay would raise the threshold: the biomass would hold only above `D + kd`.

| Parameters | Growth rate at saturation (1/day) | Half-saturation (mol/kg) | Fe(II) of a steady state, formula (mol/kg) | Simulated at day 7 (mol/kg) | Growth at day 7 (1/day) | Potential at day 7 (mV) |
|---|---|---|---|---|---|---|
| Main set | 0.080 | 1.0e-5 | None: washout | 9.7e-5, falling | 0.072 | 349 |
| 50 g/L alone | 1.78 | 6.6e-3 | 1.35e-3 | 1.35e-3 | 0.303 | 787 |
| 100 g/L alone | 0.56 | 1.0e-2 | 1.17e-2 | 1.16e-2 | 0.303 | 697 |

For the two sets that keep their biomass the simulated ferrous iron is that of the
formula within 1 %, and the cells grow at the dilution rate (0.303 for 0.304 per day).

What the mini-pilot adds to the batch tests of example 5:

1. **A lower bound on the growth rate.** The mini-pilot held +810 mV during 160 h at
   least, at a dilution rate of 0.304 per day. In a reactor without retention of the
   cells and without cells in its feed (the hypotheses of the model), the growth rate at
   saturation is then at least of the order of the dilution rate, 0.30 per day. The
   0.080 per day of the main set, and its whole interval (0.066 to 0.096), are below.
   A decay of the cells would put the bound higher, at `D + kd`. The bound is not
   strict: the measured cobalt yield loses 5.5 points in seven days, and a slow washout
   is not excluded.
2. **Why the batch tests did not see it.** Nothing is withdrawn from a batch. The joint
   calibration of example 5 reproduces the two pulp densities with a biomass that grows
   slowly and oxidises much per cell (1.3e-12 mol per cell and per day): an oxidation
   capacity that follows the number of cells. The continuous run refutes the slow
   growth. If the tests at 100 g/L are limited by an oxidation capacity, a biomass
   that grows at 0.08 per day cannot be its cause; the model has no other way to limit
   that capacity (no oxygen variable), and this example does not say which cause holds.
3. **A reading of the half-saturation.** The potential of the plateau reads
   `Ks D / (mu_max - D)`, a combination that the batch tests leave open: the growth rate
   is not identified in the set at 50 g/L (0.29 to 5 per day), and the half-saturation
   is at a bound in the two other sets. With the iron of the simulated plateau, +810 mV
   correspond to about 0.6 mmol/kg of ferrous iron, and to about 1 mmol/kg with the iron
   of the measured yield (estimate by hand, from the Nernst equation and the simulated
   state of the set at 50 g/L); the set at 100 g/L alone holds ten times more.

These three points rest on the hypotheses of the model: oxygen and carbon not limiting,
cells that leave with the suspension, no cell in the feed. Two of them bear on the
washout:

- **Cells in the feed.** The tailings were not sterilised (section 2.1), so the pulp fed
  could carry cells. A reactor fed with cells is not washed out to nothing: with a
  growth rate `mu` below the dilution rate, its biomass settles at `D / (D - mu)` times
  the cells of the feed (balance of the cells; 1.36 times at most with the main set,
  0.304 / (0.304 - 0.080)). The washout of the main set would be reduced, by an amount
  that depends on a number of cells that the article does not give, and the bound of
  point 1 would be weaker. Not simulated.
- **Solid held in the reactor.** If solid accumulated in the reactor, as the authors
  suggest, the cells attached to it stayed as well, and the bound is weaker too.

### The set calibrated at 50 g/L alone

Its verdict is "compatible with the experimental uncertainty" in the five trials. In the
base case the potential (787 mV for 810), the zinc and the nickel of the plateau and the
three yields at the end are within their limits; the cobalt of the plateau is 11.0 points
below the measurement, for a limit of 10, and the rise in batch starts too slowly (cobalt
at 25.8 % at day 8 for 42.7 measured, 39.2 % at day 10 for 64.1, 71.9 % at day 14 for
86.6). These deviations are within the band that goes from the yield from the leachate
to that yield brought to the residue.

This is not a validation of that set:

- it fails on the batch test at 100 g/L of example 5, the pulp density of the mini-pilot;
- in its start-up batch here all the pyrite is dissolved in 20 days and all the ferrous
  iron is oxidised (a potential of 1375 mV, without meaning). Nothing of that batch is
  left after ten residence times, so the base case does not depend on it; the trials
  `1tau` and `2tau` do, and their plateau is higher for that reason;
- its growth rate is not identified by its calibration;
- with each particle at its own age, the zinc of the plateau is 87.8 % instead of
  92.6 % (section "With age classes"; the quadrature at constant conditions of
  `docs/src/feeds.md` gave 87.2 %), still within the limit; the pyrite, dissolved at
  17 %, is hardly concerned (0.15 point).

What it shows is narrower: with a growth rate above the dilution rate and a ferrous
iron of a steady state near 1 mmol/kg, the same model holds a plateau near the measured
potential and yields.

### The two balances, from the leachate and from the residue

In the model the two yields of an element are the same number, in batch and in a
reactor whose withdrawal takes the suspension as it is: over days 0 to 14 they differ by
0.2 point at most for cobalt, nickel and zinc (the change of the mass of water, the
yield from the leachate being a concentration). No value of the parameters can give the
36 points published for cobalt.

| Element | From the leachate (%) | From the residue (%) | Ratio | Solid in the reactor that the ratio would mean (g/L) |
|---|---|---|---|---|
| Co | 87 | 51 | 1.71 | 171 |
| Fe | 100 | 59 | 1.69 | 169 |
| Ni | 67 | 31 | 2.16 | 216 |
| Zn | 100 | 100 | 1.00 | Not informative: all the zinc is leached |
| Cu | 43 | 69 | 0.62 | 62: the opposite direction |

The authors put the gap down to a possible accumulation of solid in the reactor, the
pulp density not having been followed. An accumulation multiplies the yields from the
leachate of all the elements by one factor, the solid held over the 100 g/L assumed.
Cobalt and iron agree on 1.7. Nickel asks for 2.2, and copper goes the other way: its
residue has lost more than its leachate holds, which no accumulation gives. One factor
does not explain the five ratios, and that is why no variant with a withdrawal that
leaves solid behind is simulated: it would need one factor per element.

For the reading of Fig. 4, if solid accumulated up to 170 g/L, the yields from the
leachate of the continuous phase are overestimated by the same factor: the plateau of
cobalt would be 18 % instead of 31 %. This is the lower edge of the band of the second
verdict.

### Without a criterion

| Quantity | Measured | Main set | 50 g/L alone | 100 g/L alone |
|---|---|---|---|---|
| Acid of the continuous phase (g of H2SO4 at 95 % per kg of tailings) | 8 | 62 | 186 | 172 |
| Base of the batch phase (g of NaOH at 50 % per kg of tailings) | 214 | 0 | 170 | 64 |
| Potential at the end (mV) | 875 | 374 | 841 | 754 |
| Cobalt yield, day 7 less day 0 (points) | -5.5 | 0.0 | -0.2 | -0.1 |
| Cobalt yield, day 0 less one residence time before (points) | | -0.07 | -0.17 | -0.11 |
| Iron yield of the plateau, from the leachate (%) | 42.7 | 0.0 | 22.4 | 7.5 |
| Iron yield at the end, from the leachate (%) | 100 | 0 | 68 | 15 |
| Iron yield at the end, from the residue (%) | 59 | 0 | 68 | 15 |
| pH, continuous phase and batch phase | 1.5 to 1.6 | 1.60 and 1.60 | 1.61 and 1.50 | 1.61 and 1.50 |
| Jarosite at day 14 (mmol per kg of water) | | 0 | 8 | 24 |
| Ionic strength computed, at most (mol/kg) | | 0.15 | 1.06 | 0.46 |
| Balance of the elements, relative | | below 1e-13 | below 1e-13 | below 1e-13 |

- **Acid: a deviation that is not explained.** The model consumes 8 to 23 times the
  acid measured (62, 186 and 172 g/kg for 8). These figures rest on a hypothesis: the
  pulp is fed without acid, the pH of the feed not being given. The reactor of the
  model then pays for its feed: 62 g/kg with the main set, which leaches nothing, to
  dissolve the carbonates fed (24.5 g/kg) and to bring the medium fed to pH 1.6. The
  measured 8 g/kg are below the carbonates alone. A pulp acidified before the reactor
  would take that share off the three figures and leave 124 and 110 g/kg for the two
  sets that leach (by difference, not simulated): the hypothesis does not explain the
  deviation. One candidate is not tested here: the fast sulfides of the model are
  oxidised to elemental sulfur, which consumes acid, and that sulfur is not oxidised
  further. No parameter is calibrated on the acid; the deviation is reported as it is.
- **Base.** 170 g/kg for 214 measured with the set at 50 g/L: 21 % below.
- **Iron.** The set at 50 g/L gives half the iron measured in the leachate of the
  plateau; the basis of the published yield is not given.
- **Drift.** The base case is a steady state (less than 0.2 point of cobalt per
  residence time); the measured cobalt yield still loses 5.5 points in seven days.

### With age classes

`run.jl` keeps one population per solid: the particles that the pulp brings join those
of the reactor, all at the size of their mean volume. `age_classes.jl` simulates the
base case and the trial `1tau` again with age classes (`config_age_classes.yaml`), which
follow the particles by the window of feeding in which they came, for the set at 50 g/L
and for the main set. Nothing else changes.

| Solid | Classes | Window | Why |
|---|---|---|---|
| Sphalerite, pyrrhotite, pentlandites | 8 | 0.329 day, a tenth of the residence time | Seven windows cover the time that consumes a particle of sphalerite on the plateau of the set at 50 g/L (1.4 day) |
| Pyrite | 8 | 1.646 day, half the residence time | Slow: its classes cover four residence times |
| Carbonates | One population | | Consumed in an hour |

**The verdicts above are those of the model with one population, whose criterion was
written before it was computed. They are not computed again here.**

Bias of the single population, mineral by mineral: conversion with one population less
conversion with age classes. The plateau is the mean of days 0 to 7.

| Set | Trial | Mineral | Plateau, one population (%) | Age classes (%) | Bias (points) | Largest bias, days 0 to 14 (points) |
|---|---|---|---|---|---|---|
| 50 g/L | base case | Sphalerite | 94.90 | 89.98 | 4.92 | 4.93 |
| 50 g/L | base case | Pyrrhotite | 99.62 | 98.56 | 1.06 | 1.38 |
| 50 g/L | base case | Pentlandites | 99.68 | 98.75 | 0.93 | 1.24 |
| 50 g/L | base case | Pyrite | 16.64 | 16.48 | 0.15 | 0.49 |
| 50 g/L | `1tau` | Sphalerite | 97.64 | 94.46 | 3.17 | 3.98 |
| 50 g/L | `1tau` | Pyrrhotite | 99.83 | 99.22 | 0.61 | 0.98 |
| 50 g/L | `1tau` | Pentlandites | 99.85 | 99.28 | 0.57 | 0.91 |
| 50 g/L | `1tau` | Pyrite | 35.83 | 35.75 | 0.07 | 0.60 |
| Main | base case | The four minerals | 0.03 to 0.19 | 0.03 to 0.19 | 0.01 at most | 0.02 |
| Main | `1tau` | Sphalerite | 72.69 | 69.23 | 3.47 | 4.26 |
| Main | `1tau` | Pyrrhotite | 94.36 | 90.76 | 3.60 | 5.30 |
| Main | `1tau` | Pentlandites | 95.05 | 91.62 | 3.43 | 5.29 |
| Main | `1tau` | Pyrite | 17.03 | 17.14 | -0.10 | 0.12 |

Yields from the leachate and potential:

| Set | Trial | Quantity | Measured plateau | Plateau, one population | Age classes | Difference | Difference at day 14 |
|---|---|---|---|---|---|---|---|
| 50 g/L | base case | Co (%) | 31.3 | 20.27 | 20.09 | -0.18 | -0.46 |
| 50 g/L | base case | Ni (%) | 25.8 | 20.32 | 20.14 | -0.19 | -0.30 |
| 50 g/L | base case | Zn (%) | 95.9 | 92.61 | 87.82 | -4.80 | 0.01 |
| 50 g/L | base case | Potential (mV) | 810 | 787.0 | 787.0 | -0.1 | -0.2 |
| 50 g/L | `1tau` | Co (%) | 31.3 | 38.59 | 38.49 | -0.09 | -0.56 |
| 50 g/L | `1tau` | Ni (%) | 25.8 | 32.43 | 32.33 | -0.10 | -0.37 |
| 50 g/L | `1tau` | Zn (%) | 95.9 | 95.27 | 92.18 | -3.09 | 0.01 |
| 50 g/L | `1tau` | Potential (mV) | 810 | 811.7 | 812.0 | 0.4 | -0.2 |
| Main | base case | Co, Ni, Zn (%) | | 0.03 to 0.05 | 0.03 to 0.05 | 0.00 | 0.00 |
| Main | base case | Potential (mV) | 810 | 388.1 | 388.1 | 0.0 | -0.1 |
| Main | `1tau` | Co (%) | 31.3 | 19.16 | 19.17 | 0.01 | 0.02 |
| Main | `1tau` | Ni (%) | 25.8 | 21.53 | 21.32 | -0.21 | 0.02 |
| Main | `1tau` | Zn (%) | 95.9 | 70.98 | 67.60 | -3.38 | -1.17 |
| Main | `1tau` | Potential (mV) | 810 | 690.6 | 693.4 | 2.9 | -0.2 |

What the classes change:

- **Zinc.** With the set at 50 g/L the zinc of the plateau goes from 92.6 to 87.8 %: 8.1
  points below the measured 95.9 instead of 3.3. The single population flattered that
  set on zinc, by the 4.9 points of the sphalerite. The conversion of the sphalerite with
  age classes, 89.98 %, is the one that the quadrature at constant conditions of
  `docs/src/feeds.md` gives for the conversion of one population (90.01 %, `a` = 2.3).
- **Cobalt and nickel** move by 0.2 point on the plateau and by 0.3 to 0.6 point at the
  end of the test: they are mostly in the pyrite, of which a sixth is dissolved on the
  plateau.
- **Pyrrhotite and pentlandites** lose about one point. Their particles are consumed in
  about a quarter of a day (conversion of 99.6 % with one population, `a` of 14 and 15),
  less than the window: within a class the particles of a window are again one
  population. The same quadrature gives 98.2 and 98.4 %, so about 0.4 point of their
  bias remains. Shorter windows would reduce it, with as many more dates at which
  classes turn.
- **Pyrite**: 0.15 point on the plateau, 0.5 to 0.6 point at the end of the batch phase
  with the set at 50 g/L.
- **Main set.** In the base case nothing is leached, with or without classes. In the
  trial `1tau`, where the reactor still leaches while its biomass is washed out, the
  zinc of the plateau goes from 71.0 to 67.6 %.

Share of each mineral that is outside its classes, at days 0, 7 and 14
([`tail_share`](../../docs/src/feeds.md)): the charge of the start and the particles
that left the classes before they were consumed.

| Set | Trial | Sphalerite | Pyrrhotite, pentlandites | Pyrite |
|---|---|---|---|---|
| 50 g/L | base case | 0.000 | 0.000 | 0.007, 0.012, 0.015 |
| 50 g/L | `1tau` | 0.000 | 0.000 | 0.000 |
| Main | base case | 0.449, 0.483, 0.534 | 0.447, 0.483, 0.534 | 0.018, 0.027, 0.044 |
| Main | `1tau` | 0.000, 0.168, 0.001 | 0.000 | 0.113, 0.008, 0.008 |

With the set at 50 g/L the three fast sulfides are consumed within their classes, and
about 1 % of the pyrite is outside its own. In the base case of the main set nothing is
consumed: the particles older than the eight windows of the fast sulfides, half of
them, are outside the classes, and it does not matter since they are intact.

**Cost.** One thread, Julia 1.10, compilation left out, on a 2.1 GHz processor; each
trial timed alone. The whole script takes 3 min 22 s.

| Set | Trial | Unknowns | Dates at which classes turn | Steps accepted | Steps rejected | Time (s) |
|---|---|---|---|---|---|---|
| 50 g/L | base case, one population | 158 | | 1038 | 235 | 4.4 |
| 50 g/L | base case, age classes | 258 | 123 | 6052 | 2615 | 96.0 |
| 50 g/L | `1tau`, one population | 158 | | 938 | 227 | 4.3 |
| 50 g/L | `1tau`, age classes | 258 | 33 | 2589 | 1083 | 29.9 |
| Main | base case, one population | 158 | | 822 | 196 | 3.9 |
| Main | base case, age classes | 258 | 123 | 1815 | 691 | 21.8 |
| Main | `1tau`, one population | 158 | | 768 | 196 | 4.3 |
| Main | `1tau`, age classes | 258 | 33 | 1751 | 699 | 26.3 |

A step costs two to three times more (the Jacobian is dense). Each date at which
classes turn adds about forty steps in the base case of the set at 50 g/L, where the
classes of the fast sulfides are consumed one after the other, and eight in that of the
main set, where none is. The trials with age classes are not run by the tests of the
package, which read their files and build their models.

**A reduced setting.** A mineral whose bias stays under half a point can be left as one
population. Here it is the pyrite, in the continuous phase (0.15 point at most on the
plateau; 0.5 to 0.6 point at the end of the batch phase):

```yaml
      cohorts:
        count: 8
        window: 0.32916667
        solids:
          Pyrite: {count: 1}
          Carbonates: {count: 1}
```

The base case of the set at 50 g/L then has 233 unknowns and takes 68 s instead of 96 s
(measured once; `age_classes.jl` does not run it). At day 7 the zinc is the same to 0.03
point (87.83 % against 87.79 %) and the pyrite dissolved is 16.50 % against 16.41 %. The
sphalerite, the pyrrhotite and the pentlandites are above half a point and keep their
classes.

**Tolerance of one trial.** The trial `1tau` with age classes runs at a relative
tolerance of 5e-5, the others at 1e-4. At 1e-4 its integration stops with the main set,
at day -16.7 of the start-up batch, when a component present as a trace is released;
the classes are still empty at that date. From 8e-5 to 1e-5 it goes through and the
yields are the same to a thousandth of a point.

### Limits

- The start-up (20 days of batch, the tailings charged at once) and the state at day 0
  are assumed; the sensitivity to the feed before day 0 bounds their effect.
- Oxygen and carbon do not limit the model; the air flow per litre of the mini-pilot is
  half that of the 1 L reactors, and its tailings hold less carbonate than the authors
  recommend.
- The feed of the model carries no cell and no acid. The tailings were not sterilised:
  a feed that carries cells would reduce the washout of the main set.
- One population per mineral in `run.jl`: the conversion of a mineral leached above
  65 % in the continuous phase is overestimated, by 4.9 points for the sphalerite of the
  set at 50 g/L (section "With age classes").
- The warnings of example 5 hold: rate law of the pyrite below its domain of
  temperature, ionic strength at the limit of the activity model (1.7 mol/kg at most,
  in the start-up batch of the set at 50 g/L).
- Copper is not predicted.
