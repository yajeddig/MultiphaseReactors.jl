# Example 3: leaching of a polymetallic sulfide ore at 55 degC without inoculum

Leaching of the Sotkamo secondary ore in a 2 L stirred reactor at 55 degC, 10 % w/w of
solid, pH held at 1.7 with sulfuric acid, without inoculum and without nutrients: the
test "acidified water" of Hubau et al. (2020), Fig. 9, 10C-D and 11. Five measurements
are compared with the model over 24 days: redox potential, acid consumed, cobalt yield
and dissolved iron (19 points each), and the elemental sulfur formed at the end (one
point).

Everything the model contains is in the configuration files: nothing is built in Julia.

![Three variants of the model against the measurements](leaching.png)

The example is closed in this state: the model does not explain the test. What it
establishes and what it leaves open is listed first; the sections that follow give the
reference variant, the negative tests, then the variants calibrated on this test alone,
in the order in which they were built.

## What this example shows and does not show

1. **An oxidation of ferrous iron beyond the uncatalysed oxygen is needed.** From the
   measured iron and potential alone, without any hypothesis on the minerals: at least
   39 mmol of ferrous iron oxidised over the test and 4.2 mg/L/h in the second week,
   three times what the published law gives with its acidity factor on its upper bound
   (section "Ferrous iron oxidised").
2. **The biomass measured, at the activity of the tests with nutrients, does not supply
   it for two forms of the biomass out of three.** The activity per gene copy calibrated
   on the tests at 55 degC with nutrients (example 4) is q\* = 1.47e-12 mol of Fe(II) per
   copy and per day, with a 95 % interval that ends at 3.6e-12. To supply the minimum,
   the gene copies measured in this test would have to work at 8.9e-12 (exponential
   through the two counts) or 8.6e-12 (linear from zero): outside the interval, the
   likelihood profile of q\* being there at five times its threshold. For a biomass
   constant at its final count from the first day, an upper bound that is not measured,
   the minimum is 3.1e-12, inside the interval: it is not excluded.
3. **Copper catalysis gives the amount of oxidation, not its timing.** With q\* and an
   oxidation catalysed by the dissolved copper, at 0.47 to 0.70 times the constant of
   Huffman and Davidson (1956), the information criterion is the lowest (236.1, against
   257.6 with q\* alone and 268.4 with an activity calibrated on this test). But the
   rate of the copper term falls with the ferrous iron, when the measurements ask for
   an oxidation that accelerates after day 14: the potential is 46 mV too high in the
   first week and 50 to 62 mV too low in the last two. No variant whose oxidation is tied
   to independent data reproduces this acceleration. An activity per copy calibrated on
   this test does, at 16 times q\* and on a biomass extrapolated before its first count.
4. **No calibration fits both the potential and the iron.** The activity calibrated on
   this test holds the potential (20 mV) and misses the iron (101 mg/L); q\*, with or
   without copper, holds the iron (27 to 28 mg/L) and misses the potential (47 to 54 mV).
5. **The carrier of the cobalt is not identifiable as long as the oxidant is not.** With
   a strong oxidation the pyrite dissolves (37 to 42 %) and gives 19 to 26 % of the cobalt
   of the ore; with q\* alone it hardly dissolves (6 %) and the fast acid-soluble
   carriers give 22 %. Both fit the cobalt (1.8 to 3.1 % of deviation).
6. **The release of hydrogen sulfide remains a weak indication.** The sulfur of the acid
   pathway leaves entirely as hydrogen sulfide in the reference (23.6 mmol, the fraction
   kept as elemental sulfur on its lower bound) and for 62 % with q\* alone. The
   elemental sulfur measured, 11.3 +/- 10 mmol, admits both (11.4 to 15.5 mmol
   simulated) and sets a sulfur entirely kept as elemental at 2 to 3 uncertainties only;
   no hydrogen sulfide was measured.
7. **The sink of ferric iron cycles about four times the iron left in solution, and no
   precipitate was measured.** The goethite of the model takes 76 to 84 mmol of iron,
   for 20 to 23 mmol dissolved at the end (3.3 to 4.2 times). It is an effective sink:
   the data identify neither its mineral nor its amount.

Not tested, and left as they are: a copper law of another form; a growth of the biomass
beyond the counts; the kinetics of the sink of ferric iron.

## Files

| File | Content |
|---|---|
| `run.jl` | Simulates the reference variant and the two it is compared with, at their calibrated parameters; prints the deviations and the residuals by week; writes `results.csv` |
| `plot.py` | Draws `leaching.png` (needs matplotlib and the data) |
| `config_G_bio_carriers_reconciled.yaml` | Activity per gene copy calibrated on this test: goethite as the sink, biological term, other carriers of cobalt, reconciled masses. The two other variants of `run.jl` extend it in `../04_hubau_bioleaching` (`config_B.yaml`, `config_B_cu.yaml`) |
| `config.yaml` | Variant G: goethite is the sink of ferric iron. Model, observations, parameters. The other files extend it |
| `config_J.yaml` | Variant J: growth of the jarosite of the ore, potassium from the silicates |
| `config_G_bio.yaml`, `config_J_bio.yaml` | The same with a residual biological oxidation (one more parameter), biomass growing exponentially |
| `config_*_bio_constant.yaml` | The same with a constant biomass |
| `config_J_r10.yaml`, `config_J_r100.yaml` | J with a roughness of 10 and 100 on the surface of the potassium silicates |
| `config_*_corrected.yaml` | Ferric sulfate complexes of Thermoddem corrected |
| `config_G_bio_corrected_dh0.yaml` | The same without the enthalpy that Thermoddem gives to FeHSO4+2 |
| `config_G_cu.yaml`, `config_J_cu.yaml` | G and J with an oxidation of ferrous iron catalysed by the dissolved copper instead of the biological term |
| `config_*_cu_n028.yaml` | The same with an order of 0.28 in copper |
| `config_G_bio_carriers.yaml`, `config_G_bio_constant_carriers.yaml` | Part of the cobalt of the altered sulfides moved to other acid-soluble carriers |
| `config_G_bio_reconciled.yaml` | G_bio with the masses of the minerals reconciled with the chemical analysis of the ore |
| `config_G_two_pools.yaml`, `config_G_bio_two_pools.yaml` | Altered sulfides in a reduced pool (FeS, no cobalt) and an oxidised pool (schwertmannite, carrier of the cobalt) |
| `config_G_bio_two_pools_n05.yaml`, `_low.yaml`, `_high.yaml` | The same with an order of 0.5 in H+ for the oxidised pool, and with a reduced pool of 6.6 and 14 g/kg of sulfide sulfur |
| `config_J_bio_constant_dh45.yaml`, `config_J_bio_constant_dh131.yaml` | Other enthalpies of dissolution of the potassium jarosite |
| `calibrate.jl` | Calibration, likelihood profiles, Morris and Sobol analyses of the variants of this directory; writes `calibration/*.toml` |
| `calibration/REPORT.md` | All the tables printed by `calibrate.jl report` |
| `oxidation_bound.jl` | Smallest amount of ferrous iron oxidised, from the measured iron and potential alone |

Every configuration is built alone, `simulate(load_config(file), tspan)`, and by its
calibration problem, `CalibrationProblem(load_config(file), tspan)`. The numbers that a
parameter sets together (the cobalt shared between its carriers) are written in the file
with the values that the parameters give: the file simulated alone is the starting point
of its calibration. The model of a stored calibration is obtained through its problem,
with the values of `calibration/fit_*.toml`.

```
julia --project=. examples/03_hubau_abiotic_leaching/run.jl
python examples/03_hubau_abiotic_leaching/plot.py
julia --project=. examples/03_hubau_abiotic_leaching/oxidation_bound.jl
julia --project=. examples/03_hubau_abiotic_leaching/calibrate.jl fit G          # 10 to 40 min per variant
julia --project=. examples/03_hubau_abiotic_leaching/calibrate.jl check G_bio    # optimum and profile ends at 1e-6
julia --project=. examples/03_hubau_abiotic_leaching/calibrate.jl iron G_bio     # balance of the dissolved iron
julia --project=. -t 4 examples/03_hubau_abiotic_leaching/calibrate.jl profiles G_bio
julia --project=. -t 4 examples/03_hubau_abiotic_leaching/calibrate.jl sensitivity G_bio
```

The calibrations and the sensitivity analyses are not part of the test suite: their
results are versioned in `calibration/`, and those of the reference variant in
`../04_hubau_bioleaching/calibration/` (`fit_B_*.toml`, written by its script
`decisive.jl`). The measured data are read from the key `observations` of the
configuration, or from the environment variable `MULTIPHASEREACTORS_DATA`.

## Reference variant

The variant that `run.jl` executes and details: goethite as the sink of ferric iron,
masses of the minerals reconciled with the chemical analysis of the ore, other
acid-soluble carriers of cobalt, exponential biomass through the two gene copy numbers of
the test, and for the oxidation of ferrous iron

- the uncatalysed law of oxygen with its acidity factor;
- the biological term with the activity per gene copy and the half-saturation of the
  tests with nutrients (example 4, step A: 1.47e-12 mol of Fe(II) per copy and per day,
  2.1e-4 mol/kg), not calibrated here;
- an oxidation catalysed by the dissolved copper, `k_Cu [Fe(II)] [Cu]`, its constant
  calibrated with a prior centred on the value of Huffman and Davidson (1956).

It is the reference because its oxidation is tied to data that do not come from this
test, and it has the lowest information criterion. It is not a validated model: its
defect is in the table below.

| | Reference: q\* and copper | q\* alone | Activity calibrated on this test |
|---|---|---|---|
| Calibrated parameters | 11 | 10 | 11 |
| Objective, AIC | 208.1, 236.1 | 231.6, 257.6 | 238.4, 268.4 |
| Activity per gene copy (mol Fe(II)/copy/day), half-saturation (mol/kg) | 1.47e-12, 2.1e-4 (example 4) | 1.47e-12, 2.1e-4 (example 4) | 2.4e-11 (calibrated), 1e-4 |
| Potential (mV) | 47 | 54 | 20 |
| Mean residual of the potential by week, simulated less measured (mV) | **+46, +11, -50, -62** | +28, -15, -73, -81 | +25, 0, -5, +17 |
| Acid (mmol) | 14 | 15 | 21 |
| Cobalt (%) | 2.0 | 3.1 | 1.8 |
| Iron (mg/L) | 27 | 28 | 101 |
| Mean residual of the iron by week (mg/L) | +9, +3, -1, -29 | +11, -2, +6, -31 | -121, +37, -17, -136 |
| Elemental sulfur formed (mmol; 11.3 +/- 10 measured) | 15.5 | 11.4 | 13.8 |
| Hydrogen sulfide exported (mmol) | 23.6 | 14.5 | 21.9 |
| Pyrite dissolved | 42 % | 6 % | 37 % |
| Iron taken by the goethite, dissolved at day 24 (mmol) | 83.7, 23.4 | 75.8, 23.1 | 82.3, 19.7 |

The weeks are days 0 to 7, 7 to 14, 14 to 21 and 21 to 24. The three objectives are
comparable: same points, same groups of uncertainty.

Parameters of the reference (`../04_hubau_bioleaching/calibration/fit_B_exponential_copper.toml`):

| Parameter | Bounds | Value | 95 % interval, linearised |
|---|---|---|---|
| Gangue (mol/m2/day) | 0.03 to 3 | 0.28 | 0.26 to 0.30 |
| Acidity factor of the law of oxygen | 1 to 20, prior centred on 8.5 | 15.4 | 4.5 to 20 |
| Pyrite (mol/m2/day) | 1e-3 to 1 | 0.040 | 0.030 to 0.053 |
| Sink of ferric iron, goethite (mol/kg/day) | 1e-5 to 0.1 | 3.0e-3 | 2.3e-3 to 3.8e-3 |
| Altered sulfides, acid pathway (mol/m2/day) | 0.01 to 100 | 36 | 32 to 41 |
| Altered sulfides, ferric pathway | 1e-4 to 1 | 1e-4, **on its lower bound** | - |
| Fraction phi of the sulfur of the acid pathway kept as elemental sulfur | 0 to 1 | 0, **on its lower bound** | - |
| Cobalt of the altered sulfides (mg/kg) | 0 to 35.5 | 0, **on its lower bound** | - |
| Cobalt of the other carriers (mg/kg) | 0.5 to 44 | 8.6 | 4.6 to 12.5 |
| Rate constant of the other carriers (mol/m2/day) | 1e-3 to 1e3 | 326 | bounded below only (above 14) |
| Copper constant (kg/mol/day) | 0.1 to 1e5, prior centred on 656.64 | 308 | 240 to 395 |

- **Defect: the course of the potential.** The copper term oxidises 11.4 mg/L/h between
  days 7.5 and 16.5 and 8.0 mg/L/h on the last day; the biomass at q\* 0.7 then
  1.9 mg/L/h, the oxygen 1.3 then 0.5. The simulated potential rises in three days to
  675 mV and stays there, when the measured one starts 70 mV lower and ends 70 mV
  higher.
- **The copper constant is close to the literature**: 0.47 times the value of Huffman and
  Davidson, with an interval of 0.37 to 0.60, for the three forms of the biomass (0.44 to
  0.47). The copper of the test is a hundred times above their range (see the limits of
  the copper law below).
- **The acidity factor is high** (15.4, for a prior of 8.5 and an upper bound of 20) and
  poorly bounded: the oxygen term takes what the two others do not give at the start.
- **Three parameters are on a bound**: the model takes all the cobalt after the first
  point from the pyrite and the fast carriers, and sends the whole reduced pool out as
  hydrogen sulfide.
- **Domain of the rate law of the pyrite.** In the reference the simulated ratio of
  ferric to ferrous iron stays between 0.08 and 0.9 for the whole test, below the domain
  of the law of Bouffard et al. (10 to 300).

The same calibrations with a constant and a linear biomass, their balances and the
likelihood profile of q\* are in the README of example 4 (step B).

## Two negative tests on the reference

Before closing the example, two changes of structure were tested on the reference, with
a criterion written before the computation: mean residual of the potential of the third
and of the fourth week within +/- 25 mV, iron at 40 mg/L at most, AIC not above 236.1.
Configurations and calibrations are in `../04_hubau_bioleaching` (`config_B_cu_*.yaml`,
`calibration/fit_B_exponential_copper_*.toml`); the details are in its README.

Saturation indices along the reference (log10 of the ion activity product over the
constant), which set the first test:

| Day | 1 | 3 | 7 | 10 | 14 | 17 | 21 | 24 |
|---|---|---|---|---|---|---|---|---|
| Fe(III) (mmol/kg) | 6.3 | 11.5 | 11.9 | 9.6 | 7.4 | 6.6 | 5.8 | 5.4 |
| Schwertmannite of Thermoddem, Fe8O8(OH)6SO4:8H2O | -12.3 | -10.7 | -11.2 | -12.2 | -13.3 | -13.8 | -14.4 | -14.7 |
| Jarosite(K) | -0.02 | -0.19 | -0.22 | -0.24 | -0.25 | -0.25 | -0.25 | -0.23 |
| Goethite | 0.90 | 1.09 | 1.02 | 0.89 | 0.75 | 0.68 | 0.61 | 0.57 |

- The goethite is 4 to 12 times above saturation, not more: the sink of the model is
  already limited by a solubility, of 1.1 to 1.5 mmol/kg of ferric iron at pH 1.7.
- The jarosite of the ore, a solid solution with 0.6 of potassium, is at equilibrium
  (log10 of 0.6 is -0.22) and dissolves slowly.
- The schwertmannite of Thermoddem is 11 to 15 units below saturation on its formula
  with eight iron atoms: the activity of Fe+3 is 1.4e-3 times the ferric iron of this
  solution (sulfate complexes, activity coefficient). Adding ferric sulfate at pH 1.7
  does not saturate it: the index is still -1.35 at 1 mol/kg of ferric iron.

| Test | Change | Objective | AIC | Mean residual of the potential by week (mV) | Iron (mg/L) | S0 formed (mmol) | Constant of the sink, or f | Copper constant over Huffman and Davidson |
|---|---|---|---|---|---|---|---|---|
| Reference | - | 208.1 | 236.1 | +46, +11, -50, -62 | 27 | 15.5 | - | 0.47 |
| T1 | Sink of ferric iron limited by a solubility: a schwertmannite with a calibrated constant (prior of 2 units centred on Thermoddem, 8.98) in place of the growth of the goethite | 274.5 | 306.5 | +45, +21, -36, -47 | 39 | 30.7 | -6.9 (-8.9 to -5.0) | 0.67 |
| T1 without the prior | The same, the constant free | 211.4 | 243.4 | +44, +21, -36, -47 | 38 | 31.5 | -7.0 (-9.0 to -4.9) | 0.67 |
| T2 | The hydrogen sulfide of the acid pathway reduces ferric iron (hypothesis ii of Hubau et al.), for a fraction f, instead of being oxidised by oxygen | 208.1 | 236.1 | +46, +11, -50, -62 | 27 | 15.5 | f = 0, **on its lower bound** | 0.47 |
| T1 and T2 | Both | 262.4 | 292.4 | +42, +20, -35, -46 | 28 | 38.9 | -6.9; f = 1, **on its upper bound** | 0.70 |

- **Both tests are negative.** The potential of the last two weeks stays 35 to 47 mV too
  low at best; the iron is held in all of them.
- **T1**: the measurements set the constant of the sink 8 standard deviations from the
  value of Thermoddem (63 on the objective), and without the prior the fit is not
  better than with the goethite (211.4 against 208.1, one parameter more).
- **T2**: from f = 0, 0.5 and 1 the calibration comes back to f = 0, that is, to the
  reference. The reduction acts on the first week of the potential only and adds
  ferrous iron and elemental sulfur.
- **T1 and T2 together** fit the measurements a little better than the reference once
  the term of the prior is set aside (199.4 against 208.1), with all the reduced pool as
  elemental sulfur: 38.9 mmol, 2.8 uncertainties above the 11.3 mmol measured.
- The defect of the last two weeks is neither in the sink of iron nor in the sulfur of
  the acid pathway.

## Which test is modelled

The article reports three tests without inoculum. In the two tests in nutrient medium
(0Km), a biomass developed, as the article states. Only the test in acidified water is
modelled. It is not sterile either: 2.3e5 gene copies per mL of pulp at day 14 and 5.7e5
at day 24, a hundred times less than in the inoculated test.

## Ferrous iron oxidised: lower bounds from the measurements alone

Before any model of the minerals (`oxidation_bound.jl`). Ferrous iron does not precipitate
at pH 1.7, so whatever the solids release or consume,

    Fe(II) oxidised >= Fe(II) at the start - Fe(II) at the end - Fe(II) withdrawn by sampling

every source of ferrous iron (dissolution, reduction of ferric iron by sulfides) adding
to the left-hand side.

### From the totals alone

Hypotheses: the iron dissolved at the first point is ferrous, except the 3.58 mmol of
ferric iron added; all the iron left at the end may be ferrous; 5 mL of liquid are
withdrawn at each measured point (**assumed**: the volumes are not published; 1.9 mmol of
iron withdrawn, and 0 to 10 mL moves the bound by 1.9 mmol either way).

The dissolved iron goes from 47.4 mmol at the first point to 26.1 mmol at day 23.8:

| | mmol |
|---|---|
| Fe(II) oxidised over the test, at least | 15.8 |
| Uncatalysed oxidation by oxygen (Wermink and Versteeg) if all the dissolved iron were ferrous, at most: acidity factor 1 | 6.4 |
| the same, factor 8.5 (prior of the example) | 54 |
| the same, factor 20 (upper bound) | 128 |

**The published law without acidity factor is not enough, whatever the minerals.** With an
acidity factor the totals do not decide.

### With the measured potential

One more hypothesis: the ferric to ferrous ratio R follows the Nernst slope (65.1 mV per
decade) from the first point, where it is known (0.082), with a constant formal potential
(677 mV). Then Fe(II) = Fe / (1 + R) at every measured point.

| Days | Fe(II) oxidised, at least (mmol) | Uncatalysed oxidation, factor 1 / 8.5 / 20 (mmol) |
|---|---|---|
| 0 to 7.5 | 7.9 | 2.6 / 22 / 53 |
| 7.5 to 16.5 | 31.6 (4.2 mg/L/h on average) | 0.5 / 4.6 / 10.9 |
| 16.5 to 23.8 | 1.8 | 0.0 / 0.1 / 0.3 |
| Whole test | 39.3 | 3.2 / 27 / 64 |

**The second week alone asks for three times what the law gives with its factor on the
upper bound**: the ferrous iron falls from 36 to 4 mmol between days 7.5 and 16.5, when
the second-order law has slowed down. This is the supplementary oxidation of about
4 mg/L/h that the model finds below, here without any hypothesis on the minerals. Over
the whole test a factor of 8.5 could oxidise enough (27 mmol at least for 39): it is the
timing that the law cannot follow.

Sensitivity to a drift of the formal potential of + or - 10 mV after the first point
(reference of the electrode, complexation by sulfate): the second week asks for at least
29.7 to 32.6 mmol (4.0 to 4.4 mg/L/h), for 8.0 to 14.3 mmol with the factor of 20; the
whole test for 38.4 to 40.1 mmol.

## The variants calibrated on this test alone

The sections from here to "Sensitivity" are the record of the variants built before the
reference, with the oxidation calibrated on this test (`calibrate.jl`, `calibration/`).
Unless stated, they use the QEMSCAN masses and a half-saturation of 1e-4 mol/kg.

| | Sink of ferric iron | Oxidation of ferrous iron | Calibrated parameters |
|---|---|---|---|
| J | Growth of the jarosite of the ore, K0.6(H3O)0.4, 11.2 % of the ore as seed. Potassium released by the K-feldspar and the biotite. The iron oxides of the ore can dissolve, not grow | By oxygen | `gangue`, `acidity`, `sulfide`, `acid`, `ferric`, `cobalt`, `jarosite` |
| G | Goethite, on the iron oxides of the ore: an effective sink of ferric iron, whose mineral is not identified by the data | By oxygen | `gangue`, `acidity`, `sulfide`, `acid`, `ferric`, `cobalt`, `goethite` |
| J_bio, G_bio | As J, as G | By oxygen, plus a biological term | The same plus `biology` |

A model with both sinks is not considered: goethite and jarosite remove the same ferric
iron and the test measures neither potassium nor sulfate.

| Measurement | Reaction | Law | Parameter |
|---|---|---|---|
| First point of iron and cobalt | Fast soluble fraction, put in the initial solution | none | fixed on the first measured point |
| Acid consumed | Acid-consuming gangue, as MgO equivalent; iron oxides of the ore; gypsum at equilibrium | constant rate per surface, shrinking spheres (gangue) | `gangue`, mol/m2/day |
| Redox potential | `Fe+2 + H+ + 1/4 O2 -> Fe+3 + 1/2 H2O` under air | `k [Fe(II)]^2 pO2`, Wermink and Versteeg (2017) | `acidity`: factor on the published constant, 1 to 20, prior centred on 8.5 |
| Redox potential (variants bio) | The same reaction, by the residual biomass | Monod on the nominal ferrous iron, biomass imposed | `biology`: mol of Fe(II) per gene copy and per day |
| Cobalt yield | Cobalt-bearing pyrite oxidised by ferric iron, elemental sulfur as coproduct (sulfate yield 0.64, fixed) | `k (Fe(III)/Fe(II))^0.57` on nominal concentrations, Bouffard et al. (2006) | `sulfide`, mol/m2/day |
| Cobalt yield | Altered iron sulfides (FeS-alt), acid pathway: `FeS + 2 H+ + phi/2 O2 -> Fe+2 + phi S0 + phi H2O + (1 - phi) H2S`, the hydrogen sulfide leaving with the air | `k A a(H+)`, generic law | `acid`, mol/m2/day; `sulfur_acid`: phi, 0 to 1 |
| Cobalt yield | Altered iron sulfides, ferric pathway: `FeS + 2 Fe+3 -> 3 Fe+2 + S0`, on the same surface | `k (Fe(III)/Fe(II))^0.57` | `ferric`, mol/m2/day |
| Cobalt yield | Share of the cobalt between the altered sulfides and the pyrite | sets the formulas of both solids | `cobalt`: mg of Co per kg of ore in the altered sulfides, 0 to 96; the rest of the 118.5 mg/kg not soluble at the start is in the pyrite |
| Elemental sulfur at day 24 | Sulfur left by the pyrite and by the altered sulfides | observation only | none |
| Redox potential (variants cu) | `Fe+2 + H+ + 1/4 O2 -> Fe+3 + 1/2 H2O`, catalysed by the dissolved copper, imposed from Fig. 10A | `k [Fe(II)] [Cu]^n`, generic law | `copper` |
| Cobalt yield (variants carriers) | Other acid-soluble carriers of cobalt, one pseudo-solid CoO | `k A a(H+)` | `carriers` (mg/kg, taken from the altered sulfides), `carrier_rate` |

| Dissolved iron | Goethite (G) or jarosite of the ore (J) | precipitation law of the package | `goethite` or `jarosite`, mol/kg/day |
| Potassium (J) | K-feldspar (as microcline) and biotite (as phlogopite) | TST, acid mechanism of Palandri and Kharaka (2004) | none |

The hydrogen sulfide that leaves is counted in a pseudo-solid "H2S exported", inert and
without saturation index, so that the balances close. It is provisional: the gas phase
(phase 6) will replace it by a gas-liquid transfer.

Potassium silicates, constants read in the report of Palandri and Kharaka (2004, USGS
OFR 2004-1068), acid mechanism, 25 degC and pH 0: K-feldspar (table 15) log k = -10.06
mol/m2/s, 51.7 kJ/mol, order 0.500 in H+; biotite (table 28) -9.84, 22.0 kJ/mol, 0.525.
The surface is that of spheres of 235 micrometres (d80), times a roughness of 1, 10 or
100: such constants are in general reported per unit of BET surface.

## Calibration

- Objective: concentrated likelihood. One uncertainty per measured quantity is estimated
  from the residuals; the reading error of the digitized figures (2 pixels, 4 for pale
  or hand-read markers, at least 10 mV on the potential) is its floor. Each curve then
  counts by its relative misfit. The single point of elemental sulfur keeps its own
  uncertainty (10 mmol). Information criterion: objective plus twice the number of
  parameters and of estimated uncertainties.
- Regulation of the pH: continuous, so that the simulated curves vary smoothly with the
  parameters.
- Solver tolerance: the calibrations, the profiles, the sensitivity analyses and `run.jl`
  run with a relative tolerance of 1e-4. A simulation takes 0.1 to
  1 s at 1e-4 and 1.5 to 40 s at 1e-6: the cost is proportional to the number of steps
  (400 to 22 000), which the tight tolerance spends on following a trace of ferrous iron
  held by two fast opposite reactions. `calibrate.jl check` evaluates the calibrated sets
  and the ends of the likelihood profiles again at 1e-6: for the 19 calibrated variants
  and the 18 ends of the profiles of G_bio, the objective changes by at most 0.02
  (`calibration/tolerance_*.toml`).
- Method: Levenberg-Marquardt with finite differences, then a pattern search, from the
  values of the file and from the 2 best of 40 points drawn within the bounds. The
  variants with other carriers also start from the optimum of the variant they extend
  (`fit <variant> from=<variant>`): from the values of the file, G_bio_constant_carriers
  stopped at 272.6, above the 252.9 of the variant without the carriers.

Root mean square deviation of each curve before -> after calibration, variants sorted by
their information criterion:

| Variant | Free parameters | Objective | AIC | BIC | Eh (mV) | H (mmol) | Co (%) | Fe (mg/L) | S0 (mmol) | Acidity factor | Co in FeS-alt (mg/kg) | S0 fraction of the acid pathway | Co in other carriers (mg/kg) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| G_bio_carriers | 10 | 236.2 | 264.2 | 297.0 | 41.2 -> 19.3 | 110 -> 21.1 | 11 -> 1.6 | 709 -> 90 | 8.36 -> 11.3 | 3.09 (1.01 to 9.46) | - | 0 (bound) | 9.2 (5.3 to 13.1) |
| G_bio_corrected | 9 | 240.6 | 266.6 | 297.0 | 48.3 -> 17.7 | 133 -> 20.3 | 10.3 -> 2.62 | 906 -> 74.4 | 9.22 -> 4.12 | 4.28 (1.61 to 11.4) | 96 (bound) | 0 (bound) | - |
| G_bio_constant_carriers | 10 | 245.2 | 273.2 | 306.0 | 32.7 -> 31.3 | 17.2 -> 17.6 | 6.9 -> 2.03 | 92.3 -> 89.6 | 28.6 -> 0.00695 | 4.32 (1.06 to 17.6) | - | 0.0613 (0 to 0.395) | 5.76 (1.24 to 10.3) |
| G_bio_corrected_dh0 | 9 | 251.7 | 277.7 | 308.1 | 42.8 -> 19.4 | 113 -> 21 | 10.7 -> 2.65 | 751 -> 89.2 | 8.55 -> 5.69 | 4.01 (1.41 to 11.4) | 96 (bound) | 0 (bound) | - |
| G_bio_constant | 9 | 252.9 | 278.9 | 309.4 | 47.5 -> 32.7 | 103 -> 17.2 | 10 -> 2.5 | 649 -> 92.4 | 8.65 -> 0.00829 | 6.61 (1.72 to 20) | 40.3 (23.1 to 57.6) | 0.0574 (0 to 0.389) | - |
| G_bio | 9 | 253.8 | 279.8 | 310.3 | 41.2 -> 20.2 | 110 -> 21.3 | 10.8 -> 2.61 | 709 -> 94.8 | 8.36 -> 3.68 | 4.4 (1.63 to 11.9) | 96 (bound) | 0 (bound) | - |
| G_cu | 9 | 254.9 | 280.9 | 311.3 | 46.6 -> 45.9 | 97.3 -> 15.9 | 3.18 -> 2.79 | 491 -> 70.5 | 24.7 -> 0.788 | 4.83 (1.29 to 18) | 15.8 (0.388 to 31.3) | 0 (bound) | - |
| J_bio_constant_dh131 | 9 | 289.7 | 315.7 | 346.2 | 47.1 -> 38.3 | 143 -> 21.4 | 8.98 -> 2.18 | 978 -> 162 | 10.4 -> 5.17 | 20 (bound) | 19 (12.6 to 25.4) | 0 (bound) | - |
| G_cu_n028 | 9 | 293.3 | 319.3 | 349.7 | 45.2 -> 22.4 | 102 -> 27.6 | 9.4 -> 2.8 | 616 -> 174 | 9.85 -> 27.5 | 10.6 (2.55 to 20) | 95.4 (90.1 to 96) | 0 (bound) | - |
| J_bio_constant | 9 | 312.8 | 338.8 | 369.3 | 46 -> 44.4 | 154 -> 19.9 | 8.55 -> 2.01 | 1.18e+03 -> 299 | 11.2 -> 1.48 | 17.9 (6.39 to 20) | 18.1 (12.1 to 24.2) | 0 (bound) | - |
| G | 8 | 321.3 | 345.3 | 373.5 | 61.4 -> 51 | 112 -> 28.6 | 12.4 -> 2.51 | 860 -> 181 | 4.09 -> 0.00622 | 20 (bound) | 95.4 (34.8 to 96) | 0.268 (0 to 0.795) | - |
| J_cu_n028 | 9 | 323.2 | 349.2 | 379.6 | 43.9 -> 68.8 | 151 -> 19.8 | 7.81 -> 2.53 | 1.05e+03 -> 239 | 12.8 -> 14.2 | 8.67 (2.06 to 20) | 12.8 (5.07 to 20.5) | 0 (bound) | - |
| J_cu | 9 | 324.1 | 350.1 | 380.5 | 48.2 -> 67.5 | 134 -> 19.4 | 3.02 -> 2.58 | 545 -> 243 | 25.6 -> 13.8 | 8.85 (2.1 to 20) | 13.5 (5.55 to 21.4) | 0 (bound) | - |
| J_bio | 9 | 333.6 | 359.6 | 390.1 | 41.2 -> 34.2 | 158 -> 16.6 | 9.12 -> 2.53 | 1.24e+03 -> 560 | 11 -> 1.89 | 20 (bound) | 22.2 (15.7 to 28.6) | 0 (bound) | - |
| J_bio_constant_corrected | 9 | 346.8 | 372.8 | 403.2 | 48.2 -> 37.8 | 199 -> 13.7 | 7.63 -> 2.48 | 1.69e+03 -> 984 | 13.1 -> 0.0406 | 6.32 (1.56 to 20) | 30.4 (18.3 to 42.5) | 0.027 (0 to 0.335) | - |
| J_r100 | 8 | 372.1 | 396.1 | 424.2 | 53.4 -> 42.6 | 165 -> 38 | 10.6 -> 2.51 | 1.37e+03 -> 638 | 7.3 -> 0.039 | 20 (bound) | 94.7 (32.6 to 96) | 0.26 (0 to 0.784) | - |
| J | 8 | 372.9 | 396.9 | 425.1 | 51.3 -> 42.5 | 162 -> 36.6 | 10.3 -> 2.51 | 1.51e+03 -> 681 | 7.94 -> 0.0364 | 20 (bound) | 95.7 (28.5 to 96) | 0.262 (0 to 0.796) | - |
| J_r10 | 8 | 373.1 | 397.1 | 425.2 | 51.4 -> 42.6 | 162 -> 36.8 | 10.3 -> 2.53 | 1.5e+03 -> 674 | 7.89 -> 0.46 | 20 (bound) | 96 (bound) | 0.252 (0 to 0.937) | - |
| J_bio_constant_dh45 | 9 | 376.0 | 402.0 | 432.5 | 43.5 -> 48.3 | 200 -> 13.5 | 7.12 -> 2.54 | 1.97e+03 -> 1.67e+03 | 14.1 -> 0.11 | 6.97 (1.69 to 20) | 30 (15.7 to 44.4) | 0.0285 (0 to 0.34) | - |

| Variant | Pyrite dissolved (%) | FeS-alt dissolved (%) | by the acid (mmol) | by ferric iron (mmol) | Sulfide dissolved (%) | S0 formed (mmol) | H2S exported (mmol) | K (mmol/kg) |
|---|---|---|---|---|---|---|---|---|
| G_bio_carriers | 57 | 44 | 25.8 | 4.6 | 46 | 22.6 | 25.8 | 0.029 |
| G_bio_corrected | 49 | 52 | 36.2 | 0.1 | 45 | 15.4 | 36.2 | 0.113 |
| G_bio_constant_carriers | 23 | 91 | 63.0 | 0.1 | 48 | 11.3 | 59.2 | 0.0619 |
| G_bio_corrected_dh0 | 54 | 51 | 35.2 | 0.1 | 47 | 17.0 | 35.2 | 0.0466 |
| G_bio_constant | 24 | 93 | 64.7 | 0.1 | 49 | 11.3 | 61.0 | 0.0626 |
| G_bio | 47 | 52 | 36.0 | 0.3 | 44 | 14.9 | 36.0 | 0.0359 |
| G_cu | 38 | 100 | 69.2 | 0.0 | 59 | 12.1 | 69.2 | 0.336 |
| J_bio_constant_dh131 | 40 | 100 | 65.6 | 3.9 | 60 | 16.4 | 65.6 | 0.0025 |
| G_cu_n028 | 100 | 33 | 15.6 | 7.4 | 63 | 38.8 | 15.6 | 0.249 |
| J_bio_constant | 41 | 100 | 69.5 | 0.0 | 60 | 12.8 | 69.5 | 0.00261 |
| G | 1 | 59 | 41.0 | 0.0 | 24 | 11.3 | 30.0 | 0.23 |
| J_cu_n028 | 41 | 100 | 56.7 | 12.8 | 60 | 25.5 | 56.7 | 0.0025 |
| J_cu | 41 | 100 | 57.2 | 12.3 | 60 | 25.1 | 57.2 | 0.00248 |
| J_bio | 42 | 100 | 69.5 | 0.0 | 61 | 13.2 | 69.5 | 0.00253 |
| J_bio_constant_corrected | 30 | 99 | 69.0 | 0.1 | 55 | 11.2 | 67.1 | 0.00282 |
| J_r100 | 2 | 59 | 41.2 | 0.1 | 24 | 11.2 | 30.5 | 0.00634 |
| J | 2 | 59 | 40.7 | 0.1 | 24 | 11.2 | 30.0 | 0.00416 |
| J_r10 | 2 | 58 | 39.9 | 0.3 | 24 | 10.8 | 29.8 | 0.00439 |
| J_bio_constant_dh45 | 30 | 99 | 68.6 | 0.1 | 54 | 11.4 | 66.7 | 0.00344 |

Uncertainty estimated for each curve (reading error times its scale factor):

| Variant | Eh (mV) | H (mmol) | Co (%) | Fe (mg/L) | S0 (mmol) |
|---|---|---|---|---|---|
| G_bio_carriers | 19.3 (x1.9) | 21.1 (x4.8) | 1.6 (x1.8) | 111 (x3.8) | 10 (x1.0) |
| G_bio_corrected | 17.7 (x1.8) | 20.3 (x4.6) | 2.62 (x2.9) | 91.9 (x3.1) | 10 (x1.0) |
| G_bio_constant_carriers | 31.3 (x3.1) | 17.6 (x4.0) | 2.03 (x2.3) | 88 (x3.0) | 10 (x1.0) |
| G_bio_corrected_dh0 | 19.4 (x1.9) | 21 (x4.8) | 2.65 (x2.9) | 106 (x3.6) | 10 (x1.0) |
| G_bio_constant | 32.7 (x3.3) | 17.2 (x3.9) | 2.5 (x2.8) | 87.5 (x3.0) | 10 (x1.0) |
| G_bio | 20.2 (x2.0) | 21.3 (x4.8) | 2.61 (x2.9) | 109 (x3.7) | 10 (x1.0) |
| G_cu | 45.9 (x4.6) | 15.9 (x3.6) | 2.79 (x3.1) | 62.8 (x2.1) | 10 (x1.0) |
| J_bio_constant_dh131 | 38.3 (x3.8) | 21.4 (x4.9) | 2.18 (x2.4) | 174 (x5.9) | 10 (x1.0) |
| G_cu_n028 | 22.4 (x2.2) | 27.6 (x6.3) | 2.8 (x3.1) | 169 (x5.7) | 10 (x1.0) |
| J_bio_constant | 44.4 (x4.4) | 19.9 (x4.5) | 2.01 (x2.2) | 326 (x11.0) | 10 (x1.0) |
| G | 51 (x5.1) | 28.6 (x6.5) | 2.51 (x2.8) | 196 (x6.6) | 10 (x1.0) |
| J_cu_n028 | 68.8 (x6.9) | 19.8 (x4.5) | 2.53 (x2.8) | 216 (x7.3) | 10 (x1.0) |
| J_cu | 67.5 (x6.7) | 19.4 (x4.4) | 2.58 (x2.9) | 225 (x7.6) | 10 (x1.0) |
| J_bio | 34.2 (x3.4) | 16.6 (x3.8) | 2.53 (x2.8) | 691 (x23.3) | 10 (x1.0) |
| J_bio_constant_corrected | 37.8 (x3.8) | 13.7 (x3.1) | 2.48 (x2.8) | 1.13e+03 (x38.1) | 10 (x1.0) |
| J_r100 | 42.6 (x4.3) | 38 (x8.6) | 2.51 (x2.8) | 671 (x22.6) | 10 (x1.0) |
| J | 42.5 (x4.2) | 36.6 (x8.3) | 2.51 (x2.8) | 715 (x24.1) | 10 (x1.0) |
| J_r10 | 42.6 (x4.3) | 36.8 (x8.4) | 2.53 (x2.8) | 707 (x23.9) | 10 (x1.0) |
| J_bio_constant_dh45 | 48.3 (x4.8) | 13.5 (x3.1) | 2.54 (x2.8) | 1.9e+03 (x64.0) | 10 (x1.0) |

### Oxidation of ferrous iron beyond the uncatalysed law of oxygen

Oxidation of ferrous iron and consumption of ferric iron by the sulfides, mg/L/h, at days
1, 5, 10, 15 and 20 (the other variants are in `calibration/REPORT.md`):

| Variant | Oxidation by oxygen | Biological oxidation | Oxidation catalysed by copper | Ferric iron consumed by the pyrite | by the altered sulfides | Net oxidation | log10 Fe(III)/Fe(II) |
|---|---|---|---|---|---|---|---|
| G_bio_carriers | 1.1, 0.91, 0.45, 0.085, 0.0064 | 5.5, 7.8, 12, 19, 29 | 0, 0, 0, 0, 0 | 3.4, 4.6, 6.9, 13, 23 | 0.13, 0.17, 0.24, 0.45, 0.87 | 3.1, 3.9, 5.5, 6.2, 4.9 | -1.09 to 1.26 |
| G_bio_constant | 2.1, 0.92, 0.29, 0.077, 0.021 | 11, 11, 11, 10, 10 | 0, 0, 0, 0, 0 | 1.7, 3.2, 4.6, 6.2, 7.3 | 0.0037, 0.0057, 0.0063, 0.0061, 0.005 | 11, 8.4, 6.2, 4.4, 2.9 | -1.09 to 0.78 |
| G_bio | 1.6, 1.3, 0.63, 0.1, 0.0058 | 4.6, 6.6, 10, 16, 24 | 0, 0, 0, 0, 0 | 2.5, 3.5, 5.2, 9.9, 20 | 0.0074, 0.0097, 0.014, 0.025, 0.05 | 3.8, 4.4, 5.8, 6.3, 4.3 | -1.09 to 1.30 |
| G_cu | 1.7, 0.8, 0.49, 0.3, 0.18 | 0, 0, 0, 0, 0 | 18, 18, 15, 12, 9.6 | 5.1, 9.4, 9.3, 8.4, 7.5 | 0.0033, 0.0046, 0.003, 0.0015, 0.00057 | 15, 9.1, 5.9, 4.2, 2.3 | -1.09 to -0.06 |
| G | 6.6, 4.2, 3.1, 2.6, 2.2 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 0.13, 0.18, 0.2, 0.2, 0.2 | 0.0031, 0.0041, 0.0039, 0.0035, 0.0031 | 6.5, 4, 2.9, 2.4, 2 | -1.09 to -0.33 |
| J_bio | 9.5, 9.2, 4.2, 0.72, 0.041 | 3.6, 5.2, 8.2, 13, 19 | 0, 0, 0, 0, 0 | 3.6, 4, 5, 8.1, 17 | 0.0048, 0.003, 0.0014, 0.00021, -2e-16 | 9.5, 10, 7.4, 5.5, 2.5 | -1.09 to 1.41 |
| J | 6.6, 4.2, 3.2, 2.7, 2.4 | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 | 0.22, 0.3, 0.33, 0.36, 0.38 | 0.0053, 0.0067, 0.0067, 0.0064, 0.0059 | 6.4, 3.9, 2.9, 2.3, 2 | -1.09 to 0.18 |

- **Without a supplementary oxidation the potential is not reproduced.** G: 51 mV of
  deviation, logarithm of the ferric to ferrous ratio from -1.09 to -0.33 only, with the
  acidity factor on its upper bound (20, twice the value anchored on an abiotic
  measurement). A biological term lowers the information criterion by 66 points for G
  (279.8 against 345.3) and by 37 for J (359.6 against 396.9).
- **This does not depend on the carrier of the cobalt.** The variants that fit the
  potential put the cobalt in different places (96 mg/kg in the altered sulfides for
  G_bio, 40 for G_bio_constant, 16 for G_cu, 22 for J_bio, the rest in the pyrite) and
  all need an oxidation beyond the uncatalysed oxygen of at least about 4 mg/L/h: 4.6 to
  24 (G_bio), 10 to 11 (G_bio_constant), 9.6 to 18 (G_cu).
- **No variant is separated by the information criterion**: G + biological term (279.8),
  G + constant biomass (278.9) and G + copper catalysis (280.9) are within 2 points. The
  shape of the potential separates them: copper misses the last week (mean deviation
  -62 mV over days 17 to 24), constant biomass overshoots the first week (+46 mV over
  days 0 to 7, against +22 mV with the biological term). Both say that the supplementary
  oxidation must be low at the start and higher later. The imposed biomass gives this, but
  it is an exponential through the only two measurements of gene copies (2.3e5 and 5.7e5
  copies/mL at days 14 and 24), extrapolated without measurement over days 0 to 14, which
  is where it gains. Hubau et al. describe these copies as quite stable and report that no
  active biomass developed in the tests without nutrients. Copper catalysis is not
  excluded as a contribution. Example 4 tested the biological term with the activity
  per gene copy calibrated on the tests with nutrients: points 2 and 3 at the top.
- Mean deviation of the potential, model minus measurement, in mV:

| Days | G_bio | G_bio_constant | G_cu | G |
|---|---|---|---|---|
| 0 to 7 | +22 | +46 | +42 | +31 |
| 8 to 16 | -4 | +21 | -7 | -24 |
| 17 to 24 | +10 | -8 | -62 | -75 |

  The catalysed oxidation decreases from 18 to 10 mg/L/h as the ferrous iron drops, the
  copper being almost constant (1.0 to 1.65 mmol/kg). The constant biomass oxidises 10 to
  11 mg/L/h from the start: it follows the last week but overshoots the first one. The
  copper constant, 359 kg/mol/day for G_cu, is 0.55 times the value of Huffman and
  Davidson (656.64), 2.3 times for J_cu; this ratio is indicative only (see the limits of
  the copper law). With an order of 0.28 in copper: AIC 319.3 (G) and 349.2 (J). No
  variant of this section combines copper and biology: the two terms would not be
  identifiable together on these data. The reference does, with the biology fixed by
  example 4.
- **Biomass of the first 14 days.** Exponential or constant, the information criterion is
  the same (279.8 and 278.9): the shape of the biomass is not identified. The constant
  biomass needs 10 to 11 mg/L/h of biological oxidation from the start and fits the
  potential less well (33 mV).

### Carrier of the cobalt and hydrogen sulfide

- **Elemental sulfur.** With a fraction phi of the sulfur of the acid pathway left as
  elemental sulfur and the rest leaving as hydrogen sulfide, every variant reproduces the
  11.3 mmol measured (deviation 0 to 4 mmol for the G family), against 40 to 50 mmol when
  all the sulfur was elemental.
- **But phi ends on its lower bound, 0, in every variant with a supplementary
  oxidation.** 30 to 70 mmol of sulfur would leave as hydrogen sulfide (36 for G_bio, 61
  for G_bio_constant, 69 for G_cu, 70 for J_bio): 21 to 40 % of the sulfide sulfur of the
  ore (174 mmol), 13 to 25 ppm on average in the outgoing air over 24 days. Hubau et al.
  (2020) do not measure hydrogen sulfide. They assume on the contrary that the hydrogen
  sulfide of the pyrrhotite reduces the ferric iron, which would form elemental sulfur,
  which the measurements do not admit. This is no proof of an error, but **the basin "cobalt
  in the altered sulfides" rests on a release of hydrogen sulfide that was not measured
  and that contradicts the hypothesis of the authors.**
- Reduction of ferric iron by hydrogen sulfide, assumed by Hubau et al., is not
  represented (level 1 of reduced sulfur). It would act during the dissolution of the
  acid-soluble sulfides in the first days, where the variants differ most.
- **The carrier of the cobalt is not identifiable on this test.** The calibrations end in
  two basins: cobalt in the altered sulfides, dissolved by the acid (96 mg/kg, the upper
  bound, for G_bio; 40 mg/kg with a constant biomass), or in the pyrite, dissolved by
  ferric iron (16 mg/kg in the altered sulfides for G_cu, 22 for J_bio). The upper bound
  of 96 mg/kg is the highest cobalt content measured by microprobe in these sulfides
  times their abundance: the first basin supposes every grain at the maximum. The
  likelihood profile of G_bio bounds the share below between 48 and 72 mg/kg. With the
  reconciled masses and the biology of example 4 the carrier is still not identified:
  point 5 at the top.
- **Other acid-soluble carriers** (iron oxides and carbonates, violarite), lumped into one
  pseudo-solid CoO that the acid dissolves without oxidant (a simplification, not a
  mineralogical identification), their cobalt taken from that of the altered sulfides:

| Variant | AIC without -> with | Co (%) | Cobalt moved (mg/kg) | Constant (mol/m2/day) |
|---|---|---|---|---|
| G_bio | 279.8 -> 264.2 | 2.6 -> 1.6 | 9.2 (5.3 to 13.1) | 256, bounded below only (above 45) |
| G_bio_constant | 278.9 -> 273.2 | 2.5 -> 2.0 | 5.8 (1.2 to 10.3) | 398 |

- Other acid-soluble carriers: the rate constant is bounded below only (its interval
  reaches the upper bound). They release 6 to 9 mg/kg (3 to 5 % of the cobalt) within the
  first days (AIC -16 for G + biological term), on top of the 32.3 % in solution at the
  first point of this test (day 0.08). This reads as a fast fraction that keeps dissolving
  after the first sample. It does not identify a carrier.
- **G + biological term with other carriers (264.2) is the best of the variants on the
  QEMSCAN masses without the unverified enthalpy.**

### Altered sulfides in two pools: a negative test

This test does not explain the rise of the potential: the oxidised pool releases its
ferric iron too early (-84 mV over the last week) and only adds a cycle schwertmannite ->
goethite of 207 to 240 mmol that the data do not identify. The reference and example 4
start again from one pool with the fast carriers. The test is kept for the record.

Hubau et al. (2020) describe the altered iron sulfides as a mixture of elemental sulfur,
sulfides and sulfates, and the microprobe gives them mostly as iron oxyhydroxysulfates.
The variants above only model their sulfide part (6.1 g of the 25.6 g of the QEMSCAN).
The variants `two_pools` add the rest as an oxidised pool: 19.5 g taken as the
schwertmannite of Thermoddem (Fe8O8(OH)6SO4.8H2O, 170 mmol of ferric iron; molar mass from
the formula, molar volume referenced in Thermoddem to Roberts et al., 1990, Gibbs energy
of Majzlan et al., 2004), which carries
the cobalt (at most 72.9 mg per kg of ore, 0.08 % of its mass) and that the acid
dissolves irreversibly (`k A a(H+)`, no affinity term). The reduced pool is FeS without
cobalt, 69.5 mmol.

| Variant | AIC | Eh (mV) | H (mmol) | Co (%) | Fe (mg/L) | Biological term | phi | Co in the oxidised pool (mg/kg) |
|---|---|---|---|---|---|---|---|---|
| G_bio + other carriers (one pool) | 264.2 | 19 | 21 | 1.6 | 90 | 5.5 to 29 mg/L/h | 0 (bound) | - |
| G_bio (one pool) | 279.8 | 20 | 21 | 2.6 | 95 | 4.6 to 24 mg/L/h | 0 (bound) | - |
| G_bio, two pools | 271.6 | 59 | 14 | 3.8 | 29 | none (lower bound) | 1 (bound) | 46.7 (41.0 to 52.4) |
| G, two pools | 272.5 | 56 | 15 | 3.6 | 33 | - | 1 (bound) | 47.1 (39.8 to 54.5) |
| G_bio, two pools, order 0.5 | 271.2 | 50 | 14 | 3.2 | 41 | none | 1 (bound) | 52.4 (46.8 to 57.9) |
| G_bio, two pools, 6.6 g/kg | 271.8 | 58 | 15 | 3.6 | 30 | none | 1 (bound) | 47.7 (41.9 to 53.6) |
| G_bio, two pools, 14 g/kg | 270.1 | 60 | 14 | 4.0 | 28 | none | 1 (bound) | 45.6 (40.0 to 51.2) |

Balance of the dissolved iron over 24 days, mmol (`calibrate.jl iron`):

| | G_bio | G_bio + other carriers | G_bio, two pools | G, two pools |
|---|---|---|---|---|
| Dissolved at the start | 47.4 | 47.4 | 47.4 | 47.4 |
| Pyrite | +20.4 | +24.9 | +0.4 | +0.5 |
| Reduced pool | +36.1 | +30.3 | +7.2 | +2.8 |
| Oxidised pool | - | - | +168.4 | +166.3 |
| Jarosite of the ore (dissolves) | +14.0 | +14.7 | +22.2 | +22.0 |
| Sink (goethite) | -96.9 | -94.3 | -222.5 | -215.8 |
| Dissolved at day 24 | 21.0 | 23.0 | 23.2 | 23.1 |

Mean deviation of the potential, model minus measurement, mV:

| Days | G_bio | G_bio + other carriers | G_bio, two pools | G, two pools | G |
|---|---|---|---|---|---|
| 0 to 7 | +22 | +20 | +45 | +41 | +31 |
| 8 to 16 | -4 | -7 | -18 | -18 | -24 |
| 17 to 24 | +10 | +5 | -84 | -81 | -75 |

- **The oxidised pool does not explain the rise of the potential.** With it the
  calibration drops the biological term (lower bound) and the information criterion
  improves (271.6 against 279.8), but through the acid and the iron (14 mmol and 29 mg/L
  against 21 and 95): the potential is no better than without any supplementary oxidation
  (59 mV; -84 mV over the last week). The pool releases its ferric iron early (19 mg/L/h
  at day 1, 2 at day 20), the opposite of what the potential asks for.
- **A cycle that the data do not identify.** The oxidised pool dissolves almost entirely
  (95 to 100 %) and the sink removes 207 to 240 mmol of iron, nine to ten times the iron
  that stays dissolved (23 mmol) and four times the 51.6 mmol of the yield of Fig. 11
  (17.9 % of the iron of the ore): schwertmannite turned into goethite, both solid,
  which neither the dissolved iron nor the residue sees. The one-pool variants already
  cycle 94 to 97 mmol. This reading is a degree of freedom on the acid and the iron, not
  a mechanism established by the test.
- **The iron of the model exceeds that of the ore.** The solids taken from the QEMSCAN
  with ideal formulas hold 538 mmol of iron with the oxidised pool (368 without), for
  288 mmol in the ore by chemical analysis (75.3 g/kg). As for the sulfide sulfur, the
  mineralogy and the chemical analysis do not agree; the oxidised pool alone is 59 % of
  the iron of the ore.
- **phi ends at 1 and no hydrogen sulfide leaves**, but only because the reduced pool
  hardly dissolves (4 to 14 %): the elemental sulfur comes out right with little sulfur
  moved (3 to 9 mmol formed, for 11.3 measured).
- **Cobalt.** 46 to 52 mg/kg in the oxidised pool, inside its bound (72.9), interval 40 to
  58; the other 66 to 73 mg/kg are in the pyrite, which does not dissolve (1 %): the
  cobalt curve is that of the dissolution of the oxidised pool (deviation 3.2 to 4.0
  points, against 2.6 for one pool). A second basin, reached from the optimum of G_bio
  (objective 262.3 against 243.6), keeps the biological term (3.3e-11) with the cobalt of
  the oxidised pool on its bound. The carrier of the cobalt is still not identified.
- The order in H+ of the oxidised pool (1 or 0.5) and the size of the reduced pool (6.6 to
  14 g/kg) change none of this (AIC 270.1 to 271.8).
- The optima are the same at a tolerance of 1e-6 (objective within 0.01).

### Masses of the minerals reconciled with the chemical analysis

The solids of the variants above come from the QEMSCAN with ideal formulas, and hold 1.6
times the iron of the ore (117.8 g/kg with the microprobe means, for 75.3 measured). The
masses are reconciled with table 1 by `reconcile_mineralogy`
(`data/experiments/hubau2020/mineralogy.yaml`): QEMSCAN as a prior at 30 % (assumed),
equations on Fe, S as sulfate, sulfide and elemental, K, Ca, Mg and Na with a floor of 5 %
on their uncertainty, microprobe means for the altered sulfides and the iron oxides, and
two phases that the QEMSCAN does not report (elemental sulfur, an iron sulfide FeS).

| g/kg of ore | QEMSCAN | Reconciled | | In the model (mmol) | QEMSCAN | Reconciled |
|---|---|---|---|---|---|---|
| Pyrite | 24.5 | 28.8 (+17 %) | | Pyrite | 43.6 | 51.2 |
| Altered sulfides, microprobe part | 119.7 | 34.7 (-71 %) | | not modelled | | |
| Unreported iron sulfide, FeS | - | 9.7 | | Reduced pool, FeS | 69.5 | 23.6 |
| Jarosite | 112.1 | 88.5 (-21 %) | | Jarosite of the ore | 48.6 | 38.4 |
| Iron oxides and carbonates | 26.9 | 21.6 (-20 %) | | Goethite, same iron | 64.7 | 40.9 |
| Elemental sulfur | - | 8.3 | | not modelled (inert) | | |

- **Finding of the reconciliation.** Every analysed element closes within 1.2 standard
  deviations, but the microprobe part of the altered sulfides drops by 71 %, far beyond
  the prior of 30 %: the QEMSCAN mass of this class is not compatible with the iron
  analysed. This holds for the 10 microprobe grains of table S1 and for the ideal
  compositions of the other minerals.
- **The reconciled masses are retained** for the two variants below, for the reference
  and for example 4 (same ore), because they close the iron and the sulfur analysed. The information
  criterion does not separate the two sets of masses once the other carriers are there
  (268.4 against 264.2). **The other variants of this example are on the QEMSCAN
  masses.** Gypsum (+22 %) is carried over in the tests of example 4; the silicates and the gangue
  are not (their deviations come from the ideal compositions; the gangue is a lumped
  calibrated term).
- The cobalt of the altered sulfides is then at most 0.08 % of 34.7 + 9.7 g/kg: 35.5 mg
  per kg of ore, instead of 96. In the variant with the other carriers, the cobalt not
  dissolved at the first point (118.5 mg/kg) is shared between the altered sulfides, the
  other carriers (both calibrated) and the pyrite (the rest, which the configuration checks
  to stay positive over the whole range of the bounds).

| | G_bio | G_bio + other carriers | G_bio reconciled | G_bio + other carriers, reconciled |
|---|---|---|---|---|
| Calibrated parameters | 9 | 10 | 9 | 11 |
| AIC | 279.8 | 264.2 | 270.7 | 268.4 |
| Eh (mV), H (mmol), Co (%), Fe (mg/L) | 20, 21, 2.6, 95 | 19, 21, 1.6, 90 | 25, 16, 2.1, 108 | 20, 21, 1.8, 101 |
| Biological oxidation, mg/L/h, days 1 to 20 | 4.6 to 24 | 5.5 to 29 | 4.1 to 22 | 4.1 to 22 |
| Acidity factor | 4.4 | 3.1 | 20 (bound) | 5.0 (1.9 to 13.1) |
| Cobalt in the altered sulfides, mg/kg | 96 (bound) | 87 (fixed) | 17.3 (13.5 to 21.2) | 21.4 (profile: 10 to 35.5, the bound) |
| Cobalt in the other carriers, mg/kg | - | 9.2 | - | 9.6 (3.8 to 15.4) |
| Cobalt in the pyrite, mg/kg | 22 | 22 | 101 | 87 (0.30 % of the pyrite) |
| Pyrite dissolved, reduced pool dissolved | 47 %, 52 % | 57 %, 44 % | 45 %, 100 % | 37 %, 93 % |
| phi, hydrogen sulfide exported | 0 (bound), 36 mmol | 0, 26 mmol | 0, 23.6 mmol | 0, 21.9 mmol |
| Sink / iron dissolved at day 24, mmol | 96.9 / 21.0 | 94.3 / 23.0 | 86.7 / 18.6 | 82.3 / 19.7 |
| Eh, mean deviation, days 0-7, 8-16, 17-24 (mV) | +22, -4, +10 | +20, -7, +5 | +34, 0, -3 | +24, -4, +7 |

Eleven starts of the variant with the other carriers (the optimum of the variants it
extends, and the 10 best of 440 points drawn within the bounds), each followed by a
pattern search:

| Objective | Starts | Cobalt in the altered sulfides (mg/kg) | Acidity factor | Biological term (mol Fe(II)/copy/day) |
|---|---|---|---|---|
| 238.4 to 239.2 | 5 | 17 to 34 | 3.4 to 7.2 | 2.4e-11 to 2.5e-11 |
| 240.5 to 241.5 | 4 | 0.9 to 9.5 | 20 (bound) | 2.4e-11 |
| 250.0, 252.0 | 2 | 3.2, 24.7 | 5.4, 8.4 | 2.5e-11, 2.0e-11 |

Likelihood profile of the cobalt of the altered sulfides, the other parameters calibrated
again: 250.0 at 0 mg/kg, 243.0 at 5.1, 240.5 at 10.1, 239.0 at 15.2, 238.4 at 20.3 and
21.4, 238.5 at 25.4, 239.5 at 30.4, 240.2 at 35.5. The 95 % interval (within 3.84 of
238.4) goes from between 5 and 10 mg/kg to the bound.

- **The supplementary oxidation holds, whatever the start**: the biological term stays
  between 2.4e-11 and 2.5e-11 mol of Fe(II) per gene copy and per day in the nine starts
  within 3.1 points of the best, 4 to 22 mg/L/h.
- **The carrier of the cobalt.** With the reconciled mineralogy, the cobalt of the
  abiotic test is carried mainly by the pyrite (about 0.30 % Co in the pyrite, within the
  microprobe range 0.09 to 1.27 %; 37 % of the pyrite dissolved), the altered sulfides
  21 mg/kg (10 to 35.5, not bounded above by the data), fast carriers 10 mg/kg. This rests
  on the reconciliation, and on a pyrite dissolution that Hubau et al. consider unlikely
  without microbial activity, while the S2- yield of Fig. 11 suggests more sulfide
  dissolved than the model does. Step B of example 4 revises this statement: with the
  biology of the tests with nutrients the pyrite gives 2 to 3 % of the cobalt and the
  fast carriers 22 %, for the same fit of the cobalt. The carrier depends on the
  oxidation retained and is not identifiable as long as the oxidant is not.
- **Acidity factor**: 20 (upper bound) without the other carriers, 5.0 with them (20 in
  four of the eleven starts). It is held by its prior more than by the data.
- **phi ends at 0, weakly.** All the sulfur of the reduced pool would leave as hydrogen
  sulfide: 21.9 mmol, about 10 ppm on average in the outgoing air (13 % of the sulfide
  sulfur of the ore), instead of 26 to 36 mmol. But the elemental sulfur formed is
  measured at 11.3 +/- 10 mmol (a difference between two contents of residues known to
  13 %): phi = 1 would give about 36 mmol, so phi = 0 is only preferred at about 2
  standard deviations. The release of hydrogen sulfide is a weak indication, not a
  result.
- The other carriers keep their reading: about 10 mg/kg released within the first days,
  rate constant bounded below only.
- The sink still removes 82 to 87 mmol of iron, 4.2 to 4.7 times what stays dissolved.
- The optima are the same at a tolerance of 1e-6 (244.73 and 238.37).

Checks after the calibration, on quantities that are not calibrated (`calibrate.jl iron`):

| | G_bio reconciled | G_bio + other carriers, reconciled | Reference |
|---|---|---|---|
| Elemental sulfur formed, mmol | 16.4, all from the pyrite | 13.8, all from the pyrite | 11.3 +/- 10 measured (an observation of the calibration) |
| Pyrite dissolved, mmol | 22.8 (45 %) | 19.2 (37 %) | "cannot be leached rapidly without microbial Fe-oxidizing activity" (Hubau et al.) |
| Reduced pool dissolved, mmol | 23.6 (100 %) | 21.9 (93 %) | |
| Sulfide sulfur dissolved | 69.2 mmol: 55 % of the sulfide modelled, 40 % of that of the ore | 60.3 mmol: 48 %, 35 % | 80.9 % (Fig. 11, on the residue, uncertain) |
| Ferric iron consumed by the pyrite, mmol | 221 | 186 | |
| Ferrous iron oxidised, mmol | 310: 53 by oxygen, 256 by the biological term | 269: 13 by oxygen, 256 by the biological term | at least 39 from the measurements alone |

- **In the model, the pyrite takes 70 to 85 % of the oxidized ferrous iron (186 to
  221 mmol of ferric iron); the size of the biological term follows from the choice of
  pyrite as the carrier of cobalt. The measurements alone require at least 39 mmol over
  the test, about 4 mg/L/h in the second week.** With a sulfate yield of 0.64 the pyrite
  consumes 9.7 mol of ferric iron per mole dissolved.
- The model dissolves half as much sulfide sulfur as the yield of Fig. 11 (35 to 40 % of
  that of the ore, 48 to 55 % of what it describes, for 80.9 %); pyrrhotite, sphalerite
  and chalcopyrite (17 mmol) are not modelled.

### Sink of ferric iron

- **The goethite (G) fits better than the jarosite of the ore (J)**, with a biological
  term (279.8 against 315.7 at best) and without (345.3 against 396.1). Each J variant
  stays 52 to 80 points behind the G variant with the same oxidation (J 396.9 against G
  345.3, J_bio 359.6 against 279.8, J_bio_constant 338.8 against 278.9, J_cu 350.1
  against 280.9); only the enthalpy of jarosite of wateq4f.dat brings J_bio_constant to
  315.7, 37 points behind. Goethite stands
  for an effective sink of ferric iron: the data identify a sink, not its mineral.
- **The sink is not measured.** Even with one pool, the sink removes 97 mmol of iron
  (G_bio), 4.6 times the iron left dissolved at the end, and no ferric precipitate was
  measured in the test: the amount that precipitates rests on the iron that the model
  makes the solids release, not on an observation.
- **The jarosite of the ore cannot remove the iron**, for want of potassium: dissolved
  potassium stays below 0.01 mmol/kg in J and the dissolved iron ends 160 to 1700 mg/L
  away from the measurement. The fit does not change with the roughness of the
  potassium silicates (objective 372.9, 373.1, 372.1 for 1, 10 and 100).
- Enthalpy of dissolution of the potassium jarosite (J_bio_constant, objective 312.8):
  with -45 kJ/mol (Baron and Palmer, 1996) the objective rises to 376.0; with -131 kJ/mol
  (wateq4f.dat) it falls to 289.7, without reaching G_bio (253.8).

### Thermoddem corrected

FeHSO4+2 is written by Thermoddem from Fe+3, SO4-2 and H+ with log K = 2.48, the value
that phreeqc.dat and wateq4f.dat give for Fe+3 + HSO4- (4.468 on the reaction of
Thermoddem), and Fe(SO4)2- is absent (log K 5.38, 4.60 kcal/mol in both).

| 0.02 mol/kg of Fe(III), 0.02 of Fe(II), 0.02 of K | FeSO4+ | FeHSO4+2 | Fe(SO4)2- | Fe+3 | Eh (mV) | SI of jarosite-K |
|---|---|---|---|---|---|---|
| 25 degC, pH 1.7: Thermoddem | 96.9 % | 0.1 % | - | 2.7 % | 672.6 | 3.11 |
| 25 degC, pH 1.7: corrected | 81.6 % | 5.5 % | 10.2 % | 2.3 % | 668.6 | 2.91 |
| 25 degC, pH 1.7: phreeqc.dat | 72.1 % | 8.6 % | 15.6 % | 3.2 % | 674.2 | |
| 25 degC, pH 1.0: Thermoddem | 95.9 % | 0.4 % | - | 3.6 % | 674.9 | -1.16 |
| 25 degC, pH 1.0: corrected | 64.7 % | 25.1 % | 7.6 % | 2.5 % | 664.8 | -1.68 |
| 25 degC, pH 1.0: phreeqc.dat | 52.2 % | 34.1 % | 10.5 % | 3.1 % | 673.3 | |
| 55 degC, pH 1.7: Thermoddem | 97.1 % | 0.5 % | - | 1.6 % | 681.8 | 3.81 |
| 55 degC, pH 1.7: corrected | 63.6 % | 30.7 % | 4.2 % | 1.0 % | 669.6 | 3.23 |
| 55 degC, pH 1.0: Thermoddem | 94.3 % | 2.7 % | - | 2.8 % | 689.0 | -0.37 |
| 55 degC, pH 1.0: corrected | 25.8 % | 72.2 % | 1.2 % | 0.8 % | 651.8 | -2.10 |

At 55 degC and pH 1.7 the correction lowers the potential by 12 mV and the saturation
index of the jarosite by 0.6. What is left of the difference with phreeqc.dat at 25 degC
comes from the constant of FeSO4+ and from the activity models (test
`test/speciation/test_ferric_sulfate.jl`).

The effect grows with temperature because of the enthalpy that Thermoddem gives to
FeHSO4+2 (75 kJ/mol, "internal calculation"), which is not verified and which the PHREEQC
databases do not give. Sensitivity on G_bio corrected:

| Enthalpy of FeHSO4+2 | Objective | AIC | Eh (mV) | Fe (mg/L) |
|---|---|---|---|---|
| no correction (G_bio) | 253.8 | 279.8 | 20.2 | 95 |
| corrected, 75 kJ/mol | 240.6 | 266.6 | 17.7 | 74 |
| corrected, 0 kJ/mol | 251.7 | 277.7 | 19.4 | 89 |

Of the 13 points gained by the correction, 11 come from the enthalpy alone: the gain
cannot be credited to the correction of the constants as long as this enthalpy is not
verified. The conclusions do not depend on it.

### Final state of the test (Fig. 11 of the article)

The article reports 81 % of the sulfide dissolved after 24 days and a yield of elemental
sulfur. The yield, times the elemental sulfur of the ore (8 330 mg/kg, table 1) and the
mass of ore, gives 11.3 mmol formed, used as an observation with an uncertainty of
10 mmol. The 81 % is compared, not used: the model dissolves 44 % of the sulfide sulfur it
describes in G_bio, 49 % in G_bio_constant, 59 % in G_cu and 24 % in G (pyrrhotite,
sphalerite and chalcopyrite are not modelled).

The yields of Fig. 11 are probably computed on the residues, as those of Fig. 5 at 14
days (its caption says so; Fig. 11 does not state its method). A yield on a residue
depends on the mass of the residue, on its washing at pH 1.7 (which dissolves salts and
fresh precipitates) and on the samples withdrawn. The iron yield of Fig. 11, 17.9 %
(51.6 mmol), is twice what the liquid holds at day 24 (26 mmol, 9 % of the iron of the
ore): it is not used as an observation, the iron of the liquid is. The sulfide yield of
81 % is of the same nature and is kept with the same reserve.

## Identifiability

Likelihood profiles of G_bio: one parameter fixed at 5 values across its bounds, the
others calibrated again. The interval is where the objective stays within 3.84 of its
minimum (253.7); it lies between the two points of the grid given here. The ends of the
profiles were evaluated again at a tolerance of 1e-6: the objective changes by at most
0.02.

| Parameter | Calibrated | Linearised 95 % interval | Profile: the interval lies within | Reading |
|---|---|---|---|---|
| `gangue` | 0.26 | 0.24 to 0.29 | 0.095 to 0.30 | Identifiable |
| `acidity` (factor) | 4.4 | 1.6 to 11.9 | 1 to 9.5 | Bounded on both sides, prior included: 262.2 at 1, 256.2 at 2.1, 253.7 at 4.4, 258.2 at 9.5, 273.3 at 20 |
| `sulfide` | 0.024 | 0.009 to 0.063 | 0.0056 to 0.18 | Identifiable; at its lower bound (pyrite untouched) the objective is 275.4 |
| `goethite` | 0.0035 | 0.0029 to 0.0041 | 0.001 to 0.01 | Identifiable |
| `acid` | 2.9 | 2.4 to 3.5 | 1 to 10 | Identifiable; without the pathway (0.01) the objective is 295.0 |
| `ferric` | 2.8e-4 | - | below 0.01 | Bounded above only: the ferric pathway of the altered sulfides is not needed |
| `cobalt` | 96 (bound) | - | 48 to 96 | Bounded below by the data (260.6 at 48, 257.4 at 72), above by the bound only; 289.3 at 0 |
| `sulfur_acid` (phi) | 0 (bound) | - | 0 to 0.5 | Bounded above only: 255.1 at 0.25, 258.2 at 0.5, 269.2 at 1 |
| `biology` | 2.7e-11 | 1.6e-11 to 4.6e-11 | 1.8e-12 to 5.6e-10 | Identifiable; without it (1e-13) the objective is 321.8 |

Crossed profile of the sulfate yield of the pyrite and of the acidity factor (the other
parameters calibrated again at each point):

| Sulfate yield | Factor 1 | Factor 4.5 | Factor 20 |
|---|---|---|---|
| 0.92 | 260 | 253 | 270 |
| 0.71 | 261 | 253 | 273 |
| 0.50 | 265 | 256 | 270 |

With the hydrogen sulfide exported, the sulfate yield moves the objective by less than
4 points over its range (13 before): the preference for a high yield is gone, and the
yield stays fixed at 0.64 (Bouffard et al., 2006).

## Sensitivity

Morris (10 trajectories, 110 simulations) then Sobol (256 base samples, 3072 simulations,
bootstrap intervals) on G_bio, every parameter varied across its bounds, the sulfur
coproduct of the pyrite included (sulfate yield from 0.92 to 0.50). None failed. Output:
the objective of the calibration.

| Parameter | Morris mu* | Morris sigma | Sobol total index [95 %] | Curves it drives (total index per curve) |
|---|---|---|---|---|
| `biology` | 170 | 82 | 0.72 [0.58, 0.86] | Potential (0.92), cobalt (0.93), iron (0.35) |
| `sulfide` | 41 | 39 | 0.14 [0.10, 0.20] | Iron (0.59), cobalt (0.13) |
| `goethite` | 93 | 80 | 0.11 [0.08, 0.14] | Acid (0.36), iron (0.18) |
| `ferric` | 109 | 65 | 0.09 [0.07, 0.12] | Sulfur (0.19), potential (0.11) |
| `gangue` | 56 | 33 | 0.08 [0.07, 0.10] | Acid (0.65) |
| `acid` | 41 | 62 | 0.08 [0.06, 0.11] | Iron (0.25), sulfur (0.16), cobalt (0.12), acid (0.11) |
| `acidity` | 26 | 39 | 0.02 [0.01, 0.03] | None above 0.1 |
| `cobalt` | 25 | 40 | 0.02 [0.01, 0.03] | None above 0.1 (cobalt 0.08) |
| sulfur coproduct | 36 | 26 | 0.02 [0.02, 0.03] | Sulfur (0.15) |
| `sulfur_acid` | 29 | 37 | 0.01 [0.00, 0.01] | None above 0.1 (sulfur 0.08) |

- The biology dominates because its bounds are wide (five decades) and it drives the
  potential and, through the pyrite, the cobalt. Five parameters share the second level
  (0.08 to 0.14) with overlapping intervals: 256 base samples do not order them.
- The share of the cobalt and phi weigh little across their bounds although the profiles
  bound them on one side: a global index on the objective does not say whether a
  parameter is identifiable.
- The first-order estimates are too noisy to be used; they are in
  `calibration/REPORT.md`.

## Oxidation of ferrous iron by oxygen: law and sources

| Source | Read | Law | Conditions | Rate for 1 g/L of Fe(II) under air |
|---|---|---|---|---|
| Wermink and Versteeg (2017, part 2), Ind. Eng. Chem. Res. 56, 3789-3796, doi 10.1021/acs.iecr.6b04641 | In full | `k [Fe(II)]^2 pO2 [H2SO4]^c / (1 + 0.767 [Fe(III)])`, `k = 1.61 exp(-62100/RT)` m3/kmol/Pa/s, `c = -0.6` below 1 mol/L of acid | Sulfuric acid, 50 to 90 degC | 0.24 mg/L/h at 55 degC without the acid term, with the oxygen pressure of humid air (0.177 atm; 0.29 for dry air); about 3 mg/L/h with the acid term extrapolated to pH 1.7 (not established that far) |
| Singer and Stumm (1970), Science 167, 1121-1123, doi 10.1126/science.167.3921.1121 | In full (scan) | `k [Fe(II)] pO2`, `k = 1.0e-7 /atm/min` at 25 degC | Perchlorate and carbonate media, not sulfate; no activation energy | 0.0013 mg/L/h at 25 degC |
| Lowson (1982), as cited in a MEND report | Not read | Second order in Fe(II), first order in pO2, independent of pH below 2 | Sulfate, ambient | Consistent with the first line at 25 degC |
| Huffman and Davidson (1956), J. Am. Chem. Soc. 78, 4836-4842, doi 10.1021/ja01600a004 | In full (reprint in the thesis of Huffman, Caltech, 1958) | `k_t [Fe(II)]^2 pO2 + 4 k9 [Fe(II)] [Cu(II)]`, `k9 = 1.9e-3 /M/s` | 30.5 degC, 0.11 mol/L of H+, Fe(II) 1 mmol/L, Cu at most 1.1e-5 mol/L | The copper term: see the next section. The constant `k_t` printed in the text (1.5e-5 /M/atm/s) does not match their table II (5.65e-6) |
| Mathews and Robins (1972), as cited in secondary sources | Not read | `k [Fe(II)]^1.84 [O2]^1.01 [H+]^-0.245`, 73.6 kJ/mol | 20 to 80 degC, pH 0 to 2 | **Not verified**: the 38 mg/L/h of a secondary table could not be found |

The law of Wermink and Versteeg is used: it is the only one read in full that is
written for sulfate media and whose temperature range contains 55 degC. Sulfate studies
agree on the second order in ferrous iron; the first order of Singer and Stumm belongs
to dilute non-sulfate media. The inhibition by ferric iron (below 1 % here) is left out.

- Oxygen: air saturated with water at 55 degC. The vapour pressure of water (0.157 atm)
  is subtracted: pO2 = 0.2095 (1 - 0.157) = 0.177 atm, against 0.2095 atm for dry air.
  The published constant then gives 0.325235 kg/mol/day.
- Acid term: `[H2SO4]^-0.6` was measured below 1 mol/L of acid but not as far as pH 1.7.
  It is replaced by a factor `acidity` on the constant, calibrated between 1 and 20 with
  a Gaussian prior on its log10, centred on 8.5 with a standard deviation of 0.3.
- Origin of the prior: Hubau (2019, thesis, Université Paris sciences et lettres, NNT
  2019PSLEC001, HAL tel-02862060; table 22) measured 61 mg/L/h of abiotic
  oxidation (maximum slope) in a 2 L reactor of the same laboratory: 0Km medium, 9 g/L of
  Fe(II), 40 degC, 100 L/h of air with 1 % of CO2, 400 rpm, reactor not sterilised. The
  law without acid term gives there 7.1 mg/L/h with the oxygen pressure corrected for
  water vapour (0.192 atm), 7.7 mg/L/h for dry air: a factor of 7.9 to 8.6.

## Oxidation catalysed by dissolved copper

Dissolved copper catalyses the oxidation of ferrous iron by oxygen. The variants `G_cu`
and `J_cu` replace the biological term by an oxidation catalysed by the copper measured
in the test:

    r = k_Cu [Fe(II)] [Cu]^n

- Copper is not a component of the model: its concentration is imposed in time from the
  yield of Fig. 10A of the article, times the copper of the ore (1 370 mg/kg, table 1)
  and the mass of ore, over the mass of liquid: 1.0 mmol/kg at day 1, 1.65 at day 24.
- n = 1 and the prior on `k_Cu` come from Huffman and Davidson (1956): 4 k9 = 7.6e-3 /M/s
  (656.64 kg/mol/day), log-normal prior one decade wide, no activation energy published.
- Variant n = 0.28: order reported for Mathews and Robins (1972) at 50 degC, pH 1.45 and
  1 to 10 mmol/L of copper, **as cited in** Wermink et al. (2019): the article and its
  constant were not read. `k_Cu` is calibrated without prior.
- No variant of this directory combines copper and biology: two terms of oxidation of
  ferrous iron are not identifiable together on these data. The reference combines them
  with the same law and the same prior, the activity per gene copy being fixed by the
  tests with nutrients: its copper constant is then identified (308 kg/mol/day, 240 to
  395).

| Source | Read | Law | Domain |
|---|---|---|---|
| Huffman and Davidson (1956) | In full | Additive term `4 k9 [Fe(II)] [Cu(II)]`, order 0 in oxygen | 30.5 degC, Cu at most 1.1e-5 mol/L, Fe 1 mmol/L |
| Wermink, Spinu and Versteeg (2019), Chem. Eng. Commun. 206, 454-475, doi 10.1080/00986445.2018.1499017 | In full | No rate law: the authors could not establish one (runs limited by the transfer of oxygen). Apparent orders: Fe(II) 1, Cu 0.15 to 0.24, O2 0.5 to 0.7, Fe(III) about -0.25; 31 kJ/mol | 50 to 90 degC, Cu 16 to 500 mmol/L, Fe 0.06 to 1 mol/L |
| Dreisinger and Peters (1989), Hydrometallurgy 22, 101-119, doi 10.1016/0304-386X(89)90044-3 | Abstract only | Factor `1 + 5 [Cu]^0.5` on the uncatalysed law | Runs with copper at 150 degC (secondary) |
| McKay and Halpern (1958), Trans. AIME 212, 301, as cited in the abstract of the thesis of McKay | Not read; the reference is a study of pyrite with a part on ferrous sulfate | Term in `[Cu]^0.5` | 100 degC, Cu 0 to 20 mmol/L (secondary) |
| Mathews and Robins (1972), as cited in Wermink et al. (2019) | Not read | Order 0.28 in copper | 50 degC, pH 1.45, Cu 1 to 10 mmol/L |

Limits of the law retained:

- order 0 in oxygen: the reoxidation of copper(I) is taken as always faster than its
  reaction with ferric iron;
- no inhibition by ferric iron in Huffman and Davidson, whereas Wermink et al. (2019)
  report a negative apparent order at high copper: the law is an upper bound;
- the copper constant is compared with the value of Huffman and Davidson at 30.5 degC,
  without correction for temperature or oxygen pressure: the ratio is indicative;
- the copper of the test is a hundred times above the range of Huffman and Davidson and
  10 to 300 times below that of Wermink et al.: outside every published domain. The
  configuration says so and the simulation warns at each run.

## Mass of pulp

The article says: "laboratory scale glass bioreactors with a working capacity of 2 L"
and "performed at 10% (w/w) solid". It gives no mass. The working capacity is taken as
the volume of pulp. With an ore density of 2.8 kg/L, **assumed**, 2 L of pulp at 10 % w/w
weigh 2.137 kg: 0.214 kg of ore and 1.924 kg of liquid, the 200 mL of ferric solution
included. The other reading, 200 g of ore in 1.8 kg of liquid, is 7 % lower: every
extensive quantity (the acid consumed in mmol) would be 7 % lower for the same chemistry;
concentrations and yields do not change.

## What is fixed or assumed

| Item | Value | Status |
|---|---|---|
| Aqueous speciation, B-dot model, `log K(T)` of Jarosite(K), goethite, microcline, phlogopite | Thermoddem | Not adjusted |
| Other jarosite end members | Anchored on Jarosite(K), Gaboreau and Vieillard (2004) | Not adjusted; equal enthalpies assumed |
| Ore and liquid in the reactor | 0.214 kg and 1.924 kg | **Assumed**, see above |
| Pyrite, jarosite, K-feldspar, biotite, cobalt in the ore | 2.45 %, 11.21 %, 14.79 %, 0.97 %, 175 mg/kg | Tables 1 and 2 of the article |
| Soluble iron and cobalt at the start | 1376 mg/L, 32.3 % of the cobalt | Fixed on the first measured point of this test (Fig. 10C, day 0.08). Fig. 5 gives 19 to 30 % of soluble cobalt before inoculation in the biotic tests |
| Acid consumed at the first point | 94.5 mmol | Fixed on the first measured point |
| Composition of the ore jarosite | K0.6(H3O)0.4 | **Assumed**: the potassium left by the K-feldspar allows at most about 60 % of a potassium jarosite |
| Cobalt left after the first point | 118.5 mg/kg of ore, shared between the altered sulfides (0 to 96 mg/kg, calibrated) and the pyrite (the rest, 22 to 119 mg/kg) | Bounds from the microprobe analyses of the article; pyrrhotite (at most 4 mg/kg), Fe-Ox/CO3 and violarite (about 22 mg/kg each) are not given any |
| Altered iron sulfides (FeS-alt) | 0.0695 mol as FeS: the sulfide sulfur of the ore less that of the pyrite, pyrrhotite, sphalerite, chalcopyrite and minor sulfides | **Assumed** composition and amount; molar volume of pyrrhotite |
| Acid pathway of the altered sulfides | First order in the activity of H+; a fraction phi of the sulfur as elemental sulfur, the rest leaving as hydrogen sulfide | **Assumed**; phi calibrated. The hydrogen sulfide does not react with ferric iron and leaves at once (pseudo-solid "H2S exported", until the gas phase) |
| Ferric pathway of the altered sulfides | Order 0.57 on the ferric/ferrous ratio, as for the pyrite | **Assumed** |
| Pyrrhotite, sphalerite, chalcopyrite | Not modelled | 9 % of the sulfide sulfur of the ore |
| Gangue | 1.01 mol of MgO equivalent per kg of ore | Balance on Mg and Al of **another test** (biotic, 55 degC) |
| Sulfur coproduct | 0.72 mol of S0 per mol of pyrite (sulfate yield 0.64) | Bouffard et al. (2006): 0.64 +/- 0.02, 0.50 to 0.70 expected for pyrite. The 0.92 of the balance of Fig. 11 is outside this range (the sulfate measured also comes from other phases); it is the lower end of the sensitivity analysis |
| Gypsum | 2.70 % of the ore, 0.0335 mol, at equilibrium | Table 2 of the article |
| Iron oxides and carbonates (Fe-Ox/CO3) | 2.69 % of the ore, taken as goethite: 0.0647 mol | **Assumed** composition (no carbonate in the model). Dissolution with the constant of Palandri and Kharaka (2004) for goethite (neutral mechanism, -7.94, 86.5 kJ/mol), geometric surface |
| Chlorite, tremolite | Not described as such | In the acid-consuming gangue (MgO equivalent) |
| Order on the ferric/ferrous ratio | 0.57 | Bouffard et al. (2006), established from 45 to 75 degC for Fe(III)/Fe(II) from 10 to 300, pyrite inert below 0.1. **Used outside this domain**, see below |
| Oxidation law, activation energy, oxygen | Second order, 62.1 kJ/mol, pO2 0.177 atm | Wermink and Versteeg (2017), see above |
| Particle size | 235 micrometres for all solids | d80 of the ground ore |
| Rate constant of the ore jarosite (G), nucleation threshold of the new jarosite | 1e-3 mol/kg/day; 2 | Arbitrary |
| pH regulation | Continuous, setpoint 1.70, time constant 0.01 day | The on-off controller between 1.70 and 1.75 gives the same curves within 2 % |
| Biomass (variants bio) | Exponential through 2.3e5 and 5.7e5 copies/mL at days 14 and 24, times 2000 mL; or constant at the value of day 14 | Two measured points: the two profiles bound the first 14 days |
| Half-saturation of the biological oxidation | 1e-4 mol/kg in the variants of this directory; 2.1e-4 in the reference | Arbitrary in the first case, far below the ferrous iron of the test; calibrated on the tests with nutrients in the second (example 4) |
| Activity per gene copy in the reference | 1.47e-12 mol of Fe(II) per copy and per day | Calibrated on the tests at 55 degC with nutrients (example 4, step A), applied without correction: same temperature, same strain **assumed** |

## Redox potential: convention and uncertainty

- The Nernst equation on activities is the main operator. The correlation of Yue et al.
  (2016) is drawn for information: at 55 degC it is outside the range where it was
  validated (25 and 40 degC).
- The measured potentials are taken as referred to the hydrogen electrode at the
  temperature of the solution, without the thermal cell correction. This is deduced from
  section 2.3 of Yue et al. (2016), which describes the potentials of the same
  laboratory; the article of Hubau does not state it, and Guezennec et al. (2018,
  Hydrometallurgy 180, 277-286, doi 10.1016/j.hydromet.2018.08.006), the reference of
  the experimental set-up, does not specify the electrode. **Not confirmed.**
- Uncertainty of the observation: +/- 10 mV.

