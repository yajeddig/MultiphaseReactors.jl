# Example 4: bioleaching of the Sotkamo secondary ore, several tests calibrated together

Tests of Hubau et al. (2020) on the same ore as example 3, in a 2 L stirred reactor at
10 % w/w of solid, pH held at 1.7. Several tests are calibrated together: one objective
over several configurations, with parameters shared between tests or proper to one test
(`JointProblem`, campaign files).

**State.** Step A is done: the four tests at 55 degC in which a biomass
developed; the defects of the model are listed below. Step B is done: the decisive
test, on the test in acidified water of example 3, and two last tests on it (a sink of
ferric iron limited by a solubility, a sulfur that reduces ferric iron). Step 4 is
done, at the end of the file: the tests at 42 and 48 degC give one result, the activation
energy of the growth of the jarosite, and one limit, the iron and the acid of the first
days of the tests at 60 L/h of air.

| File | Content |
|---|---|
| `config_55.yaml` | Common part of the tests at 55 degC in the nutrient medium 0Km. Extends the reconciled variant of example 3 with the other carriers |
| `config_0Km_original.yaml`, `config_0Km_autoclaved.yaml` | Tests without inoculum in the medium 0Km, original and autoclaved ore, 120 L/h of air, 24 days (Fig. 9 and 10) |
| `config_N55.yaml` | Test inoculated with the consortium N55 compared with them, 120 L/h of air, 21 days (Fig. 9 and 10) |
| `config_N55_fig3.yaml` | Bioleaching test with N55, 60 L/h of air, 14 days (Fig. 3 and 4), with its cells counted over time (Fig. S2) |
| `campaign_55.yaml` | Step A: the four tests together, shared and per-test parameters, priors, groups of uncertainty |
| `calibrate.jl` | Joint calibration, likelihood profile of a parameter, tables; writes `calibration/*.toml` |
| `run.jl`, `plot.py` | The four tests simulated with the calibrated values: `results_55.csv`, `bioleaching_55.png` |
| `config_B.yaml`, `config_B_constant.yaml`, `config_B_linear.yaml` | Step B: the test in acidified water of example 3 (reconciled masses, other carriers of cobalt) with three forms of its imposed biomass |
| `config_B_cu.yaml`, `config_B_constant_cu.yaml`, `config_B_linear_cu.yaml` | The same with the oxidation of ferrous iron catalysed by dissolved copper (variant G_cu of example 3) |
| `config_B_cu_sink.yaml`, `config_B_cu_sink_free.yaml`, `config_B_cu_sulfur.yaml`, `config_B_cu_sink_sulfur.yaml` | Last tests on the test in acidified water, exponential biomass: schwertmannite with a calibrated constant as the sink of ferric iron (with and without its prior), hydrogen sulfide that reduces ferric iron, both |
| `decisive.jl` | Step B: calibrations of the test in acidified water with the biology of step A, balances, saturation indices, tables; writes `calibration/fit_B_*.toml` |
| `config_T.yaml`, `config_KCC.yaml`, `config_TW48.yaml` | Step 4: common part of the tests at 42 and 48 degC (constants of step A at `T_ref` = 328.15 K, activation energies), and the test of each consortium (Fig. 3 and 4, cells of Fig. S2, values after 14 days of Fig. 5 and 7) |
| `campaign_T.yaml` | Step 4, stored calibration: the two tests together, activation energies of the sink of ferric iron and of the acid pathway fixed at 0 |
| `campaign_T_sink100.yaml`, `config_*_sink100.yaml`, `campaign_T_noprior.yaml`, `campaign_T_sink100_noprior.yaml` | Step 4, sensitivities of the stored calibration: sink at 100 kJ/mol; no prior on the activation energy of the jarosite |
| `campaign_T_free.yaml`, `campaign_T_KCC.yaml`, `campaign_T_TW48.yaml` | Step 4, history: the two other activation energies calibrated (they go to their bounds), the two tests together and each test alone |
| `config_KCC_origin.yaml`, `config_*_gangue0.yaml`, `config_*_gangue40.yaml`, `campaign_T_origin.yaml`, `campaign_T_gangue0.yaml`, `campaign_T_gangue40.yaml` | Step 4, sensitivities with those two energies calibrated: acid curve of the test at 42 degC read from 0; activation energy of the gangue at 0 and at 40 kJ/mol |
| `campaign_55S0.yaml`, `config_N55_fig3_S0.yaml` | Sensitivity of step A: the elemental sulfur oxidised of the test of Fig. 3 as an observation; the stored calibration of step A is not replaced |
| `plot_T.py` | Step 4: `bioleaching_T.png` from `results_T.csv`, written by `run.jl` |

How each file is built (the test suite builds every one of them this way):

| Files | Alone, `simulate(load_config(file), tspan)` | Calibration |
|---|---|---|
| The 10 `config_B*.yaml` (step B) | Yes: the model at the starting values of its calibration | By its own problem, `CalibrationProblem(load_config(file), tspan)`, as `decisive.jl` does |
| The 16 other `config_*.yaml`: the tests of steps A and 4 and their common parts (`config_55.yaml`, `config_T.yaml`) | Yes: the model with the constants written in the file | Through a campaign only; they have no calibration section, and a calibration of one of them alone is refused |
| The 12 `campaign_*.yaml` | No | `load_campaign(file)`, as `calibrate.jl` and `run.jl` do |

In a file with calibration parameters that set several numbers at once (the cobalt shared
between its carriers, the sulfur of the acid pathway), these numbers are written with the
values that the parameters give: the file simulated alone is the starting point of its
calibration. The model of a stored calibration is obtained through its problem or its
campaign, with the values of `calibration/fit_*.toml`.

```
julia --project=. -t 4 examples/04_hubau_bioleaching/calibrate.jl fit 55 starts=6 candidates=120 from=55 decades=1 iterations=10 nopolish
julia --project=. -t 4 examples/04_hubau_bioleaching/calibrate.jl profile 55 activity 7 between=1.3e-12,3.1e-12 iterations=20 continuation
julia --project=. -t 4 examples/04_hubau_bioleaching/calibrate.jl profile 55 activity 7 between=3.1e-12,8.8e-12 iterations=20 extend
julia --project=. examples/04_hubau_bioleaching/calibrate.jl report 55
julia --project=. -t 4 examples/04_hubau_bioleaching/run.jl
python examples/04_hubau_bioleaching/plot.py
julia --project=. -t 4 examples/04_hubau_bioleaching/decisive.jl fit exponential fixed
julia --project=. -t 4 examples/04_hubau_bioleaching/decisive.jl fit exponential copper variant=sulfur starts=0 from=exponential_copper
julia --project=. examples/04_hubau_bioleaching/decisive.jl diagnose
julia --project=. examples/04_hubau_bioleaching/decisive.jl saturation exponential copper
julia --project=. examples/04_hubau_bioleaching/decisive.jl report
julia --project=. -t 4 examples/04_hubau_bioleaching/calibrate.jl fit T_free starts=5 candidates=100 decades=1 iterations=25 nopolish
julia --project=. -t 4 examples/04_hubau_bioleaching/calibrate.jl fit T_free starts=0 iterations=8 nopolish from=T_free
julia --project=. -t 4 examples/04_hubau_bioleaching/calibrate.jl profile T_free jarosite_energy 7 between=30000,150000 iterations=12 continuation
julia --project=. -t 4 examples/04_hubau_bioleaching/calibrate.jl fit T starts=0 iterations=8 nopolish from=T_free
julia --project=. -t 4 examples/04_hubau_bioleaching/calibrate.jl fit T_noprior starts=0 iterations=8 nopolish from=T
julia --project=. -t 4 examples/04_hubau_bioleaching/calibrate.jl fit 55S0 starts=0 iterations=8 nopolish from=55S0
julia --project=. examples/04_hubau_bioleaching/calibrate.jl report T
julia --project=. examples/04_hubau_bioleaching/calibrate.jl checks T
python examples/04_hubau_bioleaching/plot_T.py
```

The first command takes about two hours on four cores, the second and the third three to
three and a half hours each; a calibration of step B takes a quarter of an hour
(`<form>`: `exponential`, `constant`,
`linear`; `<biology>`: `free`, `fixed`, `copper`).
For step 4, the draw of starts takes an hour and a quarter on four cores, a round of
eight iterations ten minutes (twenty for the sensitivity of step A), and the profile two
hours. A calibration with `starts=0` is repeated from its own result (`from=<campaign>`)
until the objective no longer falls.

## Model of the tests at 55 degC

The chemistry is that of example 3 with the masses of the minerals reconciled with the
chemical analysis (pyrite, reduced pool of the altered sulfides, jarosite, iron oxides)
and its other acid-soluble carriers of cobalt. What changes:

| Item | Choice | Status |
|---|---|---|
| Medium | 0Km: (NH4)2SO4 3.70 g/L, H3PO4 0.80 g/L, MgSO4.7H2O 0.52 g/L, KOH 0.48 g/L; ammonium and phosphate are components | From the article |
| Gypsum | 32.95 g/kg of ore, reconciled (QEMSCAN 27.0) | Reconciliation |
| Elemental sulfur of the ore | 55.5 mmol at the start (8 330 mg/kg, table 1), oxidised by the biomass to sulfate and acid: `rate * X * (n / n0)^(2/3)` | Rate calibrated, per gene copy and per cell; no growth attached to the sulfur (**assumed**) |
| Biomass | A state of the model, in the unit of its measurements: gene copies in the pulp (2000 mL) for the three tests of Fig. 9, cells in the liquid (1923.66 mL) for the test of Fig. 3. Monod kinetics on the nominal ferrous iron | |
| Growth rate and half-saturation | Shared by the four tests: they have no unit of biomass. Same temperature, same strain (Sb. thermosulfidooxidans B1, the only strain detected without inoculum, more than 90 % in N55 at days 1.8 and 7.8) | Calibrated |
| Activity at saturation | Proper to each unit of biomass: per gene copy (three tests), per cell (test of Fig. 3). The yield of each unit is `growth rate / activity`: it is not a parameter. No conversion between cells and copies is used | Calibrated |
| Half-saturation | It sets the plateau of the potential | Calibrated |
| Gene copies | 2.0e7 (original ore) and 3.0e7 (autoclaved) copies/mL at day 14, 3.4e7 for N55: one point per test, quoted in the text, observed in log10 with an uncertainty of 0.3 | The attribution of the two values to the two tests is **assumed** (order of the text) |
| Cells | Nine counts of the test of Fig. 3, from 4.66e8 to 3.75e9 cells/mL in 13.8 days (Thoma chamber, Fig. S2), observed in log10 with an uncertainty of 0.3 | The uncertainty is given, as for the copies: a group of less than ten points. Sensitivity to 0.15 below; it is to be estimated with the counts of the tests at 42 and 48 degC (27 points together) |
| Initial biomass, test of Fig. 3 | 4.66e8 cells/mL, the first count | Measured, not calibrated |
| Initial biomass, comparison test with N55 | Prior on its log10 centred on 4.2e6 copies/mL, within half a decade: the 3.4e7 copies/mL of day 14 over the growth factor of the cells of Fig. S2 in 14 days (8.0) | Calibrated with its prior |
| Initial biomass without inoculum | Free, from 1e-3 copy in the reactor. It stands for the date at which the biomass appears: the autoclaved ore is sterile at the start and the authors do not exclude a contamination; nothing is measured before day 14 | Calibrated; the model has no lag phase |
| Soluble iron and cobalt at the start | One fraction per test, Gaussian prior centred on the yield before inoculation of N55 (Fig. 5: Co 19.2 %, Fe 9.6 %), 20 % relative | Calibrated |
| Ferric part of the soluble iron | One fraction per test, taken from the soluble iron; it adds to the ferric iron of the 200 mL brought at the start (solution at 1 g/L, or inoculum) and sets the first potential | Calibrated |
| Acid | Continuous regulation at pH 1.7 with sulfuric acid; the proton consumption is an observation, its first point fixing the offset. In the tests the pH was adjusted by hand during the daily monitoring. The consumption has the same definition in Fig. 3 and in Fig. 9 (methods of the article: counted from the initial pH of the medium, from the additions of acid and the monitoring of the pH, water being added against the evaporation) | Approximation |
| Air flow | phi, the fraction of the hydrogen sulfide of the acid pathway oxidised to elemental sulfur in the reactor, is 0 at 120 L/h (example 3) and free for the test at 60 L/h | Calibrated for the test of Fig. 3 |
| Cobalt | Shared between the altered sulfides (0 to 35.5 mg/kg, calibrated), the fast carriers (9.6 mg/kg, example 3) and the pyrite (the rest, checked to stay positive) | |
| From example 3, not calibrated here | Acidity factor of the oxidation by oxygen (5.0), acid and ferric pathways of the reduced pool, fast carriers | Optimum of example 3 |
| Calibrated again, shared | Gangue, pyrite, sink of ferric iron (goethite), cobalt of the altered sulfides | |
| Not in the model | Ammonium jarosite, iron phosphates (potassium and phosphorus leave the solution in the tests, Fig. 7); a second sink of iron; the particle size distribution of the pyrite; nutrients do not limit the growth; no lag phase; no decay of the biomass (tested below) | Limits, left to the step of the tests at 42 and 48 degC |

Uncertainties: one scale factor per measured quantity for the three tests of Fig. 9. The
acid, the cobalt and the iron of the test of Fig. 3 have their own factors: the acid and
the cobalt are in other units (mol of H+ per kg of ore, mg/L), and this test consumes 1.8
times the acid of the comparison test with the same inoculum, for the same definition of
the consumption: a difference between two tests, which the model does not explain and
which must not set the uncertainty of the three others. The potential keeps one factor
for the four tests; the gene copies and the cells keep their given uncertainty.

## Decisive test: criterion written before the computation

Question: does the biomass measured in the test in acidified water of example 3 (2.3e5
gene copies per mL at day 14, 5.7e5 at day 24, a hundred times less than in the tests
with nutrients) explain the oxidation of ferrous iron that this test asks for beyond
the uncatalysed law of oxygen?

- **q\***: activity per copy calibrated on the tests of step A, with its likelihood
  profile interval. Same temperature, same strain: it is applied to the test in acidified
  water without correction.
- **q_model**: activity per copy calibrated on the test in acidified water itself, with
  the pyrite as the main carrier of the cobalt (example 3, reconciled masses, other
  carriers): 2.4e-11 mol of Fe(II) per copy and per day for the exponential biomass. It
  is calibrated again at step B for each form of biomass below, with the half-saturation
  fixed at its value of step A.
- **q_min**: activity per copy that just supplies the lower bound of example 3, which does
  not depend on the minerals (at least 39.3 mmol of ferrous iron oxidised over the test,
  and 31.6 mmol between days 7.5 and 16.5), if every copy worked at saturation:
  the larger of 39.3 mmol over the copy-days of the test and 31.6 mmol over the
  copy-days of days 7.5 to 16.5.

Three forms of the biomass of the test in acidified water, in copies per mL of pulp
(2000 mL): exponential through the two measurements; constant at 5.7e5 from the start;
linear from 0 at day 0 to 2.3e5 at day 14 and 5.7e5 at day 24. The constant form is an
upper bound that is not measured: 5.7e5 copies/mL from day 0, for 2.3e5 measured at
day 14 (0.4 above on the log10, for an uncertainty of 0.3).

| Form of the biomass | Copy-days, whole test | Copy-days, days 7.5 to 16.5 | q_min (mol Fe(II)/copy/day) |
|---|---|---|---|
| Exponential | 1.09e10 | 3.55e9 | 8.9e-12 |
| Constant at 5.7e5 | 2.71e10 | 1.03e10 | 3.1e-12 |
| Linear from 0 | 1.10e10 | 3.66e9 | 8.6e-12 |

Reading, for each form of the biomass:

| Result | Reading |
|---|---|
| q\* below q_min | The biomass measured does not even explain the minimum that the measurements ask for |
| q\* above q_model | It explains all the oxidation that the model asks for |
| q\* between q_min and q_model | The answer depends on the carrier of the cobalt: the biomass supplies the minimum, not what a cobalt carried by the pyrite requires |

The interval of q\* is compared, not only its best value; a reading that holds for one
form of the biomass only is reported as such.

## Step A: results

![Four tests at 55 degC, model against measurements](bioleaching_55.png)

One calibration of the four tests together, 268 points and 26 parameters: objective
1270.8, AIC 1336.8 (`calibration/fit_55.toml`).

**How the optimum was reached, and what it is worth.**

- A first calibration from values chosen by hand converged at 1315.5: a local minimum,
  with a growth rate of 0.74 per day, in which the potential of the two tests with N55
  rises at day 1 (measured: day 3, and days 3 to 7).
- A start with a smaller inoculum and a lower activity per cell reached a lower point,
  1283.8, converged (the objective then falls by less than 0.2 per round of eight
  iterations). These two values and those of the next item were obtained with the iron
  of the test of Fig. 3 in the group of the three other tests.
- Six other starts, the best of 120 points drawn within a decade on each side of that
  point (linear parameters: within their bounds): 38 of the 120 simulations fail, the
  six best start between 1832 and 2105 and end between 1297.2 and 1315.8 after ten
  iterations, not converged. None goes below 1283.8. Four head for that point (growth
  rate 0.38 to 0.43 per day, activity per copy 1.1e-12 to 1.8e-12); two stay in another
  basin near 1310, with a pyrite ten times faster and phi = 1 at 60 L/h.
- With the iron of the test of Fig. 3 in its own group, the calibration was run again
  from that point: the stored one, 1270.8, converged. The values hardly move (activity
  per copy 1.466e-12 against 1.464e-12, growth rate 0.417 against 0.407 per day). The
  two objectives are not comparable: the weights changed.
- The two other basins (the first local minimum and the basin with phi = 1) were
  calibrated again with the new groups, sixteen iterations each: 1279.9 and 1282.0, not
  converged (the last eight iterations still gain 0.7 and 4.9). Neither is below the
  stored point; no new draw of starts was made with the new groups.
- Points drawn within the full bounds are not usable: most simulations fail. A simulation
  takes about 300 steps at the stored values and is given up beyond 3000.

| Parameter | Bounds | Value | 95 % interval, linearised |
|---|---|---|---|
| Growth rate at saturation (1/day), four tests | 0.05 to 10 | 0.417 | 0.31 to 0.57 |
| Half-saturation (mol/kg), four tests | 1e-6 to 1e-2 | 2.1e-4 | 1.1e-4 to 4.2e-4 |
| Activity per copy (mol Fe(II)/copy/day) | 1e-13 to 1e-9 | 1.47e-12 | 6.3e-13 to 3.4e-12 |
| Activity per cell (mol Fe(II)/cell/day) | 1e-16 to 1e-11 | 1.08e-14 | 8.0e-15 to 1.5e-14 |
| Oxidation of the sulfur (mol S/copy/day) | 1e-17 to 1e-10 | 1.8e-13 | 6.4e-14 to 5.1e-13 |
| Oxidation of the sulfur (mol S/cell/day) | 1e-19 to 1e-12 | 1e-19, **on its lower bound** | - |
| Gangue | 0.03 to 3 | 0.26 | 0.23 to 0.30 |
| Pyrite | 1e-3 to 1 | 0.0108 | 0.0083 to 0.0140 |
| Sink of ferric iron (goethite) | 1e-5 to 0.1 | 1.6e-3 | 1.2e-3 to 2.3e-3 |
| Cobalt of the altered sulfides (mg/kg) | 0 to 35.5 | 35.5, **on its upper bound** | - |
| Initial biomass without inoculum (copies/mL): original, autoclaved | 5e-7 to 5e8 | 1.4e5, 5.2e4 | within a factor of 4.5 and 5.9 |
| Initial biomass of the comparison test with N55 (copies/mL) | 5e2 to 5e9, prior 4.2e6 | 3.9e6 | within a factor of 2.5 |
| phi at 60 L/h | 0 to 1 | 0, **on its lower bound** | - |
| Soluble cobalt at the start: original, autoclaved, N55, N55 of Fig. 3 | 0 to 0.5 | 0.28, 0.27, 0.35, 0.32 | +/- 0.03 to 0.04 |
| Soluble iron at the start, same order | 0.06 to 0.5 | 0.14, 0.14, 0.15, 0.14 | +/- 0.02 to 0.03 |
| Ferric part of it, same order (fraction of the iron of the ore) | 0 to 0.059 | 0.017, then 0 three times, **on its lower bound** | 0 to 0.051 for the original ore |

Derived: a doubling time of 40 hours at saturation; yields of 2.8e11 gene copies and
3.9e13 cells per mole of ferrous iron. A fifth of the iron in solution at the start is
ferric with the original ore (4.4 of 22.4 mmol/kg); in the three other tests the only
ferric iron is that of the 200 mL brought at the start (1.9 mmol/kg, 8 %).

| Root mean square deviation | Original | Autoclaved | N55 | N55 of Fig. 3 | Scale factor on the given uncertainty |
|---|---|---|---|---|---|
| Potential (mV) | 25 | 21 | 42 | 39 | 3.1 |
| Acid (mmol H+) | 48 | 42 | 33 | 95 (0.44 mol/kg of ore) | 7.4; 28.9 for the test of Fig. 3 |
| Cobalt yield (%) | 6.8 | 5.5 | 5.6 | 4.9 (0.95 mg/L) | 4.3; 4.0 for the test of Fig. 3 |
| Iron (mg/L) | 353 | 404 | 295 | 653 | 11.0; 27.9 for the test of Fig. 3 |
| Biomass (log10) | 0.07 | 0.33 | 0.33 | 0.27 over nine counts | 1 (given: 0.3) |

With its own factor, the iron of the test of Fig. 3 weighs less: its deviation goes from
491 to 653 mg/L, that of the three other tests from 311-449 to 295-404 mg/L.

| State at the end of the test | Original | Autoclaved | N55 | N55 of Fig. 3 |
|---|---|---|---|---|
| Last day | 24 | 24 | 21 | 14 |
| Pyrite dissolved | 94 % | 83 % | 100 % | 74 % |
| Reduced pool of the altered sulfides dissolved | 94 % | 95 % | 90 % | 72 % |
| Ferrous iron oxidised by the biomass, by oxygen (mmol) | 562, 9 | 499, 16 | 609, 2 | 460, 2 |
| Elemental sulfur left, oxidised by the biomass (mmol; 55.5 at the start) | 1.6, 88.8 | 4.4, 81.7 | 0.0, 92.9 | 82.9, 0.0 |
| Biomass per mL at the start | 1.4e5 copies | 5.2e4 copies | 3.9e6 copies | 4.66e8 cells |
| Biomass per mL at day 14 (measured) | 2.4e7 (2.0e7) | 1.4e7 (3.0e7) | 7.3e7 (3.4e7) | 9.7e9 (3.75e9) |
| Biomass per mL at the end (not measured) | 8.0e7 | 7.1e7 | 9.1e7 | - |

### Growth rate against the cells of Fig. S2

| Growth of the cells of the test of Fig. 3 | Measured | Simulated |
|---|---|---|
| Net rate over the first 0.75 day (1/day) | 0.67 (4.66e8 to 7.69e8 cells/mL) | 0.41 |
| Net rate from day 0.75 to day 2.75 | 0.22 | 0.41 |
| Net rate from day 2.75 to day 13.77 | 0.10 | 0.17 |
| Factor over 13.77 days | 8.0 | 20.3 |

The growth rate at saturation, 0.42 per day (0.31 to 0.57), lies between the rate of
the first count interval and that of the two following days: the nine counts alone
would give 0.67 then 0.22 per day. The simulated cells grow at the maximum rate as long
as the ferrous iron is far above the half-saturation (three days), then at the rate at
which the pyrite supplies it; they end 2.5 times above the last count (0.40 on the
log10, for a given uncertainty of 0.3). The growth rate is not set by the cells alone:
the rise of the potential in the four tests weighs more (64 points of potential against
nine counts).

**Sensitivity to the uncertainty of the counts.** The campaign was calibrated again with
0.15 instead of 0.3 on the log10 of the nine counts, from the stored point, to
convergence (the variant is not versioned; the objectives are not comparable, the
weights differ):

| | Uncertainty of 0.3 (stored) | Uncertainty of 0.15 |
|---|---|---|
| Activity per copy q\* (mol Fe(II)/copy/day), linearised interval | 1.47e-12 (6.3e-13 to 3.4e-12) | 1.54e-12 (6.7e-13 to 3.5e-12) |
| Growth rate at saturation (1/day), linearised interval | 0.42 (0.31 to 0.57) | 0.40 (0.30 to 0.52) |
| Half-saturation (mol/kg) | 2.1e-4 | 2.6e-4 |
| Activity per cell (mol Fe(II)/cell/day) | 1.1e-14 | 1.9e-14 |
| Cells of Fig. S2, root mean square deviation (log10) | 0.27 | 0.13 |
| Potential of the test of Fig. 3, root mean square deviation (mV) | 39 | 49 |

The activity per copy moves by 5 % and the growth rate by 5 %, far inside their
intervals: neither depends on the weight given to the counts. The counts are followed
twice as closely through the activity per cell (fewer cells for the same oxidation), at
the price of 10 mV on the potential of the same test.

### Decay of the biomass: tested, not kept

A decay rate shared by the four tests (net growth `(mu - k_d) * X`) was calibrated with
bounds of 1e-4 to 1 per day, from the point at 1283.8 (before the iron of the test of
Fig. 3 had its own group; the comparison is within that weighting):

| | Without decay | With a shared decay |
|---|---|---|
| Objective, AIC | 1283.8, 1347.8 | 1214.0, 1280.0 (14 iterations, not converged) |
| Decay rate (1/day) | - | 1.0, **on its upper bound** |
| Growth rate at saturation (1/day) | 0.41 | 1.55 |
| Half-saturation (mol/kg) | 2.0e-4 | 4.9e-5 |
| Activity per copy (mol Fe(II)/copy/day) | 1.46e-12 (6.3e-13 to 3.4e-12) | 8.7e-13 (4.3e-13 to 1.8e-12) |
| Potential, root mean square deviation (mV): original, autoclaved, N55, N55 of Fig. 3 | 23, 21, 43, 33 | 17, 14, 24, 30 |
| Cells of Fig. S2 (log10) | 0.26 | 0.22 |

The objective falls by 70 for one parameter, but the gain is in the potential, not in
the cells: the counts of the test of Fig. 3 rise until the last day, they show no
plateau followed by a decline, and their deviation hardly changes. A decay of one per
day or more (a half-life of 17 hours) against a growth rate of 1.55 per day is not a
mortality: it gives the Monod law a threshold of ferrous iron below which the biomass
decreases, which holds the potential at a level instead of letting it rise slowly (see
the defects below). The decay is therefore left out of the model. Its gain of about 70
on the objective, all of it in the potential, is the signature of a defect of structure:
the model has no level of the potential (see the defects below). It is to be treated as
such at the step of the tests at 42 and 48 degC, not absorbed by a decay rate.

### Defects

What the model reproduces: the day at which the potential rises without inoculum (day 9
to 10 with the original ore, day 12 to 13 with the autoclaved ore), with one growth
rate and one half-saturation for the four tests; the cobalt of the four tests (5 to 7 %
of yield); the gene copy number of the test with the original ore.

What it does not:

| Defect | Measured | Simulated | Probable cause |
|---|---|---|---|
| Potential with N55 | Fig. 3: 686 mV at day 2.8, 750 mV at day 6.0, 810 to 876 mV from day 6.8. Comparison test: 645 mV at day 1.9, 736 mV at day 3.0, 821 mV at day 7 | Fig. 3: 719 mV at day 2.75, 762 mV at day 4, 774 mV at day 6, then 778 to 830 mV. Comparison test: 676, 760 and 784 mV | The simulated potential rises in one step, at day 3 to 4, to a level too low by 40 to 60 mV; the measured rise is spread over days 2 to 7. With the inoculum measured or held by its prior, nothing in the model delays the rise (no lag phase), and the level after it is set by the half-saturation shared with the tests without inoculum. Documented here; left to the step of the tests at 42 and 48 degC |
| Potential at the start | 659 mV (original), 630 mV (N55), 614 mV (Fig. 3), 577 mV (autoclaved) | 618, 585, 587 and 586 mV | The ferric part of the soluble iron is on its lower bound in three tests: the potential of the first two days, already too high with N55, pulls it down |
| Acid of the test of Fig. 3 | 422 mmol at day 3, then a plateau of 395 to 405 mmol | 226 mmol at day 3, 442 mmol at day 14 | A difference between tests, not of definition: the consumption is defined in the same way in Fig. 3 and in Fig. 9, and the comparison test with the same inoculum consumes 225 to 240 mmol (Fig. 9), 1.8 times less. The constants of the gangue and of the altered sulfides are shared: the model follows the three tests of Fig. 9. Scale factor of 29 on the given uncertainty, in a group proper to this test |
| Acid consumed, other tests | Plateau of 310 to 330 mmol (original) and 335 to 350 mmol (autoclaved) from day 9 to 14; 225 to 240 mmol from day 7 with N55 | 365 to 383 mmol (original), 330 to 378 mmol (autoclaved); with N55, 193 mmol at day 7 and 268 mmol at day 21 | The elemental sulfur is oxidised to the end in the model, which makes acid; nothing measured on the sulfur of these tests constrains it |
| Dissolved iron | Without inoculum, 1850 to 2080 mg/L before the rise of the potential, 1300 to 1400 mg/L after. With N55, 1010 to 1150 mg/L from day 7 (comparison test) | 1420 and 1610 mg/L before the rise, a trough of 670 to 770 mg/L after it; 600 mg/L at day 6 with N55 | One sink of ferric iron (goethite) with one constant; ammonium jarosite and iron phosphates are not in the model. Scale factors of 11 and 28 |
| Potential at the end | Level between 800 and 820 mV without inoculum, 840 mV with N55 | A slow rise, 845 to 860 mV at day 24 without inoculum; 961 mV from day 19 with N55, when the pyrite is exhausted | The Monod law has no brake at high potential and the biomass does not decay; the pyrite dissolves at a rate that does not slow down: a single particle size |
| Cobalt at the end, without inoculum | 83 % and 80 % at day 24 | 96 % and 91 % | Same cause: a single particle size of the pyrite, which carries the cobalt |
| Biomass at day 14 | 3.0e7 copies/mL (autoclaved), 3.4e7 (N55), 3.75e9 cells/mL (Fig. 3) | 1.4e7, 7.3e7, 9.7e9 | Within 1.1 to 1.4 times the given uncertainty; no decay, one yield per unit of biomass |
| Elemental sulfur of the test of Fig. 3 | 45.6 % oxidised after 14 days (Fig. 5); not among the observations of step A | Not oxidised: rate per cell on its lower bound, 83 mmol left | The acid of this test, already too low, leaves no room for the acid of the oxidation of the sulfur. Sensitivity with that measurement as an observation: in the section of step 4 |

The scale factors of 3 to 30 on the given uncertainties say that the model misses these
measurements by more than their reading error: defects of structure. Those left to the
step of the tests at 42 and 48 degC: a second sink of iron, the particle size
distribution of the pyrite, ammonium jarosite, iron phosphates, the lag of the tests
with N55 and the level of the potential (the brake at high potential).

Compared with the calibration of the three tests of Fig. 9 alone (215 points, 17
parameters, a free yield and free initial biomasses), the deviation of the iron grows
(212 to 259 mg/L then, 295 to 404 mg/L now) and that of the potential of the comparison test with N55 goes
from 28 to 42 mV: with the inoculum held near its prior and the growth rate shared with
the counted cells, the model can no longer place the rise of the potential by the
initial biomass.

### Activity per copy and its interval

q\* = 1.47e-12 mol of Fe(II) per copy and per day. Two likelihood profiles:

- **Converged profile** (`calibration/profile_55_activity.toml`), with the groups of
  uncertainty of the stored calibration, from 1.3e-12 to 8.8e-12: seven points up to
  3.1e-12 and the stored point, then seven points beyond (`extend`). The 25 other
  parameters are calibrated again at each point for up to 20 iterations, by continuation
  (outwards, each point starting from its neighbour, then back from the end, the best of
  the two passes kept). The seven points beyond 3.1e-12 are recorded as converged.
- **Wide profile** (`calibration/profile_55_activity_wide.toml`), computed before the
  measurements of the test of Fig. 3 had their own groups (minimum 1283.8): nine points
  from 3.85e-13 to 2.5e-11, six iterations per point. Its points are not converged; it is
  kept for the values outside the converged profile.

| Activity fixed (mol Fe(II)/copy/day) | Objective | Above the minimum | Growth rate (1/day) | Half-saturation (mol/kg) | Initial biomass (copies/mL): original, autoclaved, N55 | Yield (copies/mol) |
|---|---|---|---|---|---|---|
| 1.30e-12 | 1270.91 | 0.16 | 0.42 | 2.1e-4 | 1.5e5, 5.4e4, 4.2e6 | 3.2e11 |
| 1.47e-12, stored | 1270.76 | 0 | 0.42 | 2.1e-4 | 1.4e5, 5.2e4, 3.9e6 | 2.8e11 |
| 1.50e-12 | 1270.78 | 0.02 | 0.42 | 2.1e-4 | 1.3e5, 4.7e4, 3.8e6 | 2.8e11 |
| 1.74e-12 | 1270.98 | 0.22 | 0.42 | 2.1e-4 | 1.2e5, 4.4e4, 3.2e6 | 2.4e11 |
| 2.01e-12 | 1270.99 | 0.23 | 0.41 | 2.1e-4 | 1.1e5, 4.2e4, 3.1e6 | 2.0e11 |
| 2.32e-12 | 1271.47 | 0.71 | 0.43 | 2.2e-4 | 8.1e4, 3.0e4, 2.3e6 | 1.8e11 |
| 2.68e-12 | 1272.26 | 1.51 | 0.42 | 2.2e-4 | 7.4e4, 2.8e4, 2.1e6 | 1.6e11 |
| 3.10e-12 (q_min, constant biomass) | 1273.70 | 2.94 | 0.42 | 2.2e-4 | 6.9e4, 2.7e4, 2.0e6 | 1.3e11 |
| 3.60e-12 | 1274.60 | 3.85 | 0.48 | 2.8e-4 | 3.3e4, 1.1e4, 1.5e6 | 1.3e11 |
| 4.18e-12 | 1276.40 | 5.64 | 0.48 | 2.9e-4 | 3.0e4, 1.0e4, 1.4e6 | 1.2e11 |
| 4.85e-12 | 1278.09 | 7.33 | 0.48 | 2.9e-4 | 2.6e4, 9.2e3, 1.2e6 | 9.9e10 |
| 5.63e-12 | 1280.45 | 9.69 | 0.48 | 2.9e-4 | 2.4e4, 8.5e3, 1.1e6 | 8.5e10 |
| 6.53e-12 | 1282.93 | 12.17 | 0.47 | 2.9e-4 | 2.2e4, 7.9e3, 9.4e5 | 7.2e10 |
| 7.58e-12 | 1285.59 | 14.83 | 0.48 | 2.9e-4 | 1.8e4, 6.5e3, 8.1e5 | 6.3e10 |
| 8.80e-12 (q_min, exponential and linear biomass) | 1290.04 | 19.29 | 0.47 | 2.9e-4 | 1.7e4, 6.3e3, 7.5e5 | 5.3e10 |

- **Interval at 95 %** (objective below its minimum plus 3.84): its upper end is
  3.6e-12, where the objective is 3.85 above the minimum. Its lower end is below 1.3e-12
  and is not computed (linearised interval: 6.3e-13 to 3.4e-12).
- **What moves along the profile**: the yield in copies and the initial biomasses, in
  inverse proportion to the activity (the same oxidation with fewer copies). The activity
  per copy is held only by what counts the copies: three gene copy numbers at day 14,
  with a given uncertainty of 0.3 on their log10 (a factor of two), and the prior of the
  inoculum of the comparison test. An interval of a factor of 2.4 above the best value
  is what these can give.
- **Two branches.** Up to 3.1e-12 the growth rate stays at 0.42 per day; beyond, the
  points are on a branch with a growth rate of 0.48, a half-saturation of 2.9e-4 mol/kg
  and initial biomasses halved. Continued back from 3.6e-12, that branch gives 1273.50
  at 3.1e-12 (0.2 below the stored point, 2.75 above the minimum) and 1272.86 at 2.68e-12
  (0.6 above the stored point): the two cross near 3e-12, and the reading does not
  depend on the branch.
- **Against q_min, constant biomass** (3.1e-12): **inside the interval**, 2.9 above the
  minimum for a threshold of 3.84. The wide profile gave 8.2 at that point, with six
  iterations: it was not converged, and the reading drawn from it (q_min outside the
  interval for the three forms) does not hold for this form. The best value q\* is 2.1
  times below this q_min; the upper end of the interval is 1.16 times above it.
- **Against q_min, exponential and linear biomass** (8.9e-12 and 8.6e-12): **outside the
  interval**, 2.4 times above its upper end. At 8.8e-12 the objective is 19.3 above the
  minimum, five times the threshold, on a converged point (the wide profile gave 34.6).
- **Against q_model** (step B: 2.5e-11, 1.07e-11 and 2.9e-11 for the exponential, the
  constant and the linear biomass): 3 to 8 times above the upper end of the interval,
  beyond the converged profile, whose objective still rises by 4.5 per point at 8.8e-12.

Wide profile, before the regrouping (objectives not comparable with those above):

| Activity fixed (mol Fe(II)/copy/day) | Objective | Above the minimum | Growth rate (1/day) | Half-saturation (mol/kg) | Initial biomass (copies/mL): original, autoclaved, N55 |
|---|---|---|---|---|---|
| 3.85e-13 | 1309.8 | 26.0 | 0.35 | 1.3e-4 | 7.3e5, 3.2e5, 1.3e7 |
| 6.5e-13 | 1292.9 | 9.1 | 0.37 | 1.5e-4 | 4.3e5, 1.9e5, 9.2e6 |
| 1.09e-12 | 1285.5 | 1.7 | 0.42 | 2.0e-4 | 1.8e5, 7.1e4, 5.1e6 |
| 1.46e-12, minimum then | 1283.8 | 0 | 0.41 | 2.0e-4 | 1.5e5, 6.0e4, 4.2e6 |
| 1.84e-12 | 1284.5 | 0.7 | 0.42 | 2.1e-4 | 1.1e5, 4.5e4, 3.3e6 |
| 3.1e-12 | 1292.0 | 8.2 | 0.45 | 2.5e-4 | 5.2e4, 2.0e4, 2.1e6 |
| 5.2e-12 | 1295.8 | 12.0 | 0.52 | 3.6e-4 | 2.0e4, 6.9e3, 1.2e6 |
| 8.8e-12 (q_min, exponential and linear biomass) | 1318.4 | 34.6 | 0.51 | 5.2e-4 | 1.5e4, 5.4e3, 1.3e6 |
| 1.48e-11 | 1327.0 | 43.2 | 3.2 | 7.3e-3 | 4.6e-3, 6.7e-6, 1.2e7 |
| 2.5e-11 | 1341.4 | 57.6 | 2.4 | 7.5e-3 | 0.66, 0.011, 7.9e6 |

Its points are upper limits of the profile. The two above 1e-11 belong to the regime of
the three tests of Fig. 9 alone (growth rate above 2 per day, less than one copy per mL
at the start without inoculum).

Reservations:

- The points up to 3.1e-12 do not record whether they converged within their 20
  iterations; like those of the other branch they are upper limits of the profile, and a
  better convergence can only lower them, that is, widen the interval. The lower end of
  the interval is not computed.
- The interval is conditional on the model, whose defects are of structure (scale
  factors of 3 to 30). With a shared decay of the biomass the activity per copy goes
  down (8.7e-13, linearised interval 4.3e-13 to 1.8e-12, before the regrouping); with
  an uncertainty of 0.15 on the counted cells it hardly moves (1.54e-12). In the other
  direction, the potential of the tests with N55 levels off 40 to 60 mV too low: the
  oxidation per copy could be underestimated.
- q\* is a rate at saturation, with a half-saturation of 2.1e-4 mol/kg: at the 10 to
  28 mmol/kg of ferrous iron of the test in acidified water, a copy works at 0.98 to
  0.99 of it. q_min supposes every copy at saturation: the two are comparable.
- What the activity per copy rests on: the growth rate, set by the rise of the potential
  of the four tests and by the nine counts of cells, and the yield in copies, set by
  three gene copy numbers at day 14 (one per test, the attribution of two of them
  assumed) and by the prior of the inoculum of the comparison test. A prior centred
  elsewhere moves the yield, hence the activity.

## Step B: the decisive test on the test in acidified water

The test in acidified water of example 3 (77 points, reconciled masses, other carriers
of cobalt) is calibrated again with the biology of step A: half-saturation 2.1e-4 mol/kg
and, unless it is left free, activity per copy q\* = 1.47e-12 mol of Fe(II) per copy and
per day. The growth rate of step A plays no part: the biomass of this test is imposed.
The other parameters of example 3 are calibrated again (ten parameters; eleven with a
free activity or with the copper constant). Files `calibration/fit_B_<form>_<biology>.toml`.
The calibrations of the exponential biomass with q\* and with q\* and copper are those
that `run.jl` of example 3 simulates; the second is its reference variant.

How the calibrations were run: each from the optimum of example 3 and from two drawn
points, 25 iterations; then again from the optimum of the other forms of the biomass and
of the other variants, the lowest objective being kept (`from=`), and from itself until
converged. The nine stored calibrations are converged. The objectives of the three
variants are comparable: same points, same groups of uncertainty.

### (1) Biology of step A

| Biomass | Activity free: q_model (95 %, linearised) | Objective, AIC | Activity fixed at q\*: objective, AIC | Above the free activity |
|---|---|---|---|---|
| Exponential | 2.5e-11 (2.1e-11 to 3.1e-11) in the basin of example 3; not identified in the lowest basin (2.4e-13 to 8.7e-12) | 235.7, 265.7; lowest 231.5, 259.5 | 231.6, 257.6 | 0.1 (4.1 below the basin of example 3) |
| Constant at 5.7e5 | 1.07e-11 (9.6e-12 to 1.18e-11) | 217.2, 247.2 | 229.8, 255.8 | 12.6 |
| Linear from 0 | 2.9e-11 (1.9e-11 to 4.3e-11) | 221.2, 251.2 | 231.0, 257.0 | 9.8 |

Reference of example 3 (exponential biomass, half-saturation 1e-4 mol/kg, activity
2.4e-11): objective 238.4, AIC 268.4.

| Calibration | Potential (mV) | Acid (mmol) | Cobalt (%) | Iron (mg/L) | Mean residual of the potential by week, simulated less measured (mV) | Pyrite dissolved | Oxidation of Fe(II), days 7.5 to 16.5 (mg/L/h): biomass, oxygen |
|---|---|---|---|---|---|---|---|
| Exponential, free, basin of example 3 | 19 | 21 | 1.7 | 100 | +26, +2, -4, +15 | 37 % | 11.8, 0.4 |
| Constant, free | 38 | 15 | 1.5 | 58 | +52, +31, -18, -26 | 44 % | 14.2, 0.5 |
| Linear, free | 15 | 21 | 1.7 | 81 | +15, -1, -3, +15 | 46 % | 13.7, 0.4 |
| Exponential, q\* | 54 | 15 | 3.1 | 28 | +28, -15, -73, -81 | 6 % | 0.7, 2.8 |
| Constant, q\* | 58 | 15 | 3.0 | 24 | +22, -22, -77, -88 | 8 % | 2.0, 2.0 |
| Linear, q\* | 54 | 15 | 3.0 | 27 | +28, -15, -73, -81 | 7 % | 0.7, 2.9 |

- **By the criterion written before the computation**, the best value q\* is below q_min
  for the three forms of the biomass (2.1 times for the constant one, 6 times for the
  two others) and 7 to 20 times below q_model. Its interval (above) lies below q_min for
  the exponential and the linear biomass, and below q_model for the three forms; it
  **contains q_min for the biomass constant at 5.7e5 copies/mL from the start**. The
  reading "the biology does not explain the minimum" therefore holds for the exponential
  and the linear form, not for the constant one, which is kept as an upper bound that is
  not measured: with a biomass at its final level from the first day (above the count of
  day 14) and an activity at the upper end of its interval, the minimum is just
  supplied. For no form does the biomass explain the oxidation that a cobalt carried by
  the pyrite asks for. At the best value, the calibrations agree: the biomass and oxygen
  together oxidise 3.4 to 4.0 mg/L/h between days 7.5 and 16.5, below the 4.2 mg/L/h of
  the lower bound of example 3, although the acidity factor of the law of oxygen rises
  to 12 to 19, for a prior of 8.5 and an upper bound of 20 (4 to 14 with a free
  activity).
- **What the model does at q\***: it gives up the potential, 73 to 88 mV too low on
  average in the third and fourth weeks (15 to 38 mV of deviation with a free activity,
  54 to 58 mV at q\*), and the pyrite as the carrier of the cobalt: 6 to 8 % of it
  dissolves instead of 37 to 46 %, and the cobalt comes from the other carriers, **on
  their upper bound** (44 mg/kg). It is the regime of the variant without biology of
  example 3. The simulated ratio of ferric to ferrous iron stays between 0.04 and 0.09,
  far below the domain of the rate law of the pyrite (10 to 300).
- **The objective says little of it**: 0.1 to 12.6 above the best free activity. With one
  scale factor per measured quantity, a potential that is given up costs the logarithm
  of its scale factor (5.4 to 5.8 times the given uncertainty, against 1.5 to 3.8), and
  the iron, the acid and the elemental sulfur gain as much (iron: 24 to 28 mg/L against
  58 to 100). For the constant and the linear biomass the difference is beyond the
  threshold of a likelihood ratio with one parameter (3.84); for the exponential biomass
  it is not, and the lowest free calibration is itself in that regime, its activity not
  identified. The residuals by week, not the objective, carry the reading.
- **Order of magnitude.** At q\*, the biomass measured in this test supplies about
  0.8 mg/L/h at day 14 and 2 mg/L/h at day 24, against at least 4.2 mg/L/h required in
  the second week. The conclusion is conditional on the model of step A, whose potential
  with N55 levels off 40 to 60 mV too low: q\* could be underestimated.

### (2) Biology of step A and oxidation catalysed by dissolved copper

The law of example 3 (variant G_cu: first order in ferrous iron, in dissolved copper and
in oxygen, n = 1), its constant calibrated with a prior of one decade centred on the
value of Huffman and Davidson (1956) carried to 55 degC, 656.64 kg/mol/day.

| Biomass | Objective, AIC | Copper constant (kg/mol/day), 95 % linearised | Over Huffman and Davidson | Potential (mV) | Acid (mmol) | Cobalt (%) | Iron (mg/L) | Mean residual of the potential by week (mV) | Oxidation of Fe(II), days 7.5 to 16.5 (mg/L/h): biomass, oxygen, copper |
|---|---|---|---|---|---|---|---|---|---|
| Exponential | 208.1, 236.1 | 308 (240 to 395) | 0.47 | 47 | 14 | 2.0 | 27 | +46, +11, -50, -62 | 0.7, 1.3, 11.4 |
| Constant at 5.7e5 | 208.2, 236.2 | 288 (220 to 377) | 0.44 | 47 | 14 | 2.0 | 27 | +46, +11, -50, -64 | 2.0, 1.0, 10.6 |
| Linear from 0 | 208.2, 236.2 | 304 (237 to 390) | 0.46 | 47 | 14 | 2.0 | 27 | +46, +11, -50, -63 | 0.7, 1.3, 11.3 |

| AIC | Exponential | Constant | Linear |
|---|---|---|---|
| (2) q\* and copper, 11 parameters | 236.1 | 236.2 | 236.2 |
| (1) q\*, 10 parameters | 257.6 | 255.8 | 257.0 |
| Free activity, 11 parameters | 259.5 (265.7 in the basin of example 3) | 247.2 | 251.2 |
| Example 3, G_bio with the other carriers, reconciled, 11 parameters | 268.4 | | |

- **The copper constant is identified and close to the literature**: 288 to 308
  kg/mol/day, 0.44 to 0.47 times the value of Huffman and Davidson, the same for the
  three forms of the biomass (the biomass at q\* weighs little). With the biology fixed
  by the tests with nutrients, copper and biology are no longer confounded.
- **By the AIC the copper term is the best variant**: 20 to 22 below (1), 11 to 23 below
  the free activity, 32 below the reference of example 3. It supplies 10.6 to 11.4
  mg/L/h between days 7.5 and 16.5, the pyrite dissolves again (42 %) and carries the
  cobalt (the cobalt of the altered sulfides goes to zero, **on its lower bound**).
- **It does not reproduce the course of the potential**: 46 mV too high in the first
  week, 50 and 63 mV too low in the third and fourth. Its rate falls with the ferrous
  iron (11.4 mg/L/h in the second week, 8.0 on the last day), when the measurements ask
  for a rate that grows: the free activity on a growing biomass goes from 14 to 30
  mg/L/h (linear form) and holds the potential within 15 mV. The gain of the copper
  variant is in the iron (27 mg/L against 58 to 100) and the acid, not in the potential
  (47 mV against 15 to 38).
- **Reading.** Neither variant explains the test: the measured biomass at q\* with
  copper gives the amount of oxidation with a constant from the literature, not its
  acceleration after day 14; a biomass 7 to 20 times more active than in the tests with
  nutrients gives the acceleration. What is not tested here: a copper term with a free
  activity, an activity per copy that differs between the two media, a biomass attached
  to the solid that the gene copies of the pulp would count differently.

### Balances of the calibrations

Written into the files of the calibrations by `decisive.jl diagnose`, without a new
calibration. The cobalt is in % of the cobalt of the ore, 32.3 % of which is in solution
at the first point; S0 measured: 11.3 +/- 10 mmol; reduced pool of the altered sulfides:
23.6 mmol.

| Calibration | Mean residual of the iron by week, simulated less measured (mg/L) | Fraction phi of the sulfur of the acid pathway kept as S0 | S0 formed (mmol) | H2S exported (mmol) | Pyrite dissolved (%) | Cobalt, share then dissolved (%): pyrite | altered sulfides | other carriers | Iron taken by the goethite (mmol) | Iron released by the jarosite of the ore (mmol) |
|---|---|---|---|---|---|---|---|---|---|---|
| Exponential, free, basin of example 3 | -118, +37, -20, -137 | 0 | 13.8 | 22.1 | 37 | 50.5, 18.9 | 11.5, 10.8 | 5.7, 5.7 | 82.2 | 13.4 |
| Exponential, free, lowest basin | +10, -3, +7, -29 | 0.38 | 11.4 | 14.5 | 6 | 38.0, 2.4 | 4.5, 4.5 | 25.1, 21.5 | 75.8 | 24.9 |
| Constant, free | +2, +39, -32, -101 | 0 | 16.2 | 23.6 | 44 | 61.7, 27.0 | 0, 0 | 6.0, 6.0 | 80.5 | 8.0 |
| Linear, free | -107, +34, -22, -89 | 0 | 16.9 | 11.6 | 46 | 39.9, 18.2 | 20.3, 10.1 | 7.6, 7.6 | 75.2 | 14.5 |
| Exponential, q\* | +11, -2, +6, -31 | 0.38 | 11.4 | 14.5 | 6 | 38.0, 2.4 | 4.5, 4.5 | 25.1, 21.6 | 75.8 | 24.8 |
| Constant, q\* | +10, -3, +4, -15 | 0.36 | 11.4 | 15.0 | 8 | 38.2, 2.9 | 4.3, 4.3 | 25.1, 21.5 | 79.0 | 28.1 |
| Linear, q\* | +10, -4, +7, -29 | 0.37 | 11.3 | 14.8 | 7 | 38.2, 2.6 | 4.3, 4.3 | 25.1, 21.6 | 75.9 | 24.7 |
| Exponential, q\* and copper | +9, +3, -1, -29 | 0 | 15.5 | 23.6 | 42 | 62.8, 26.3 | 0, 0 | 4.9, 4.9 | 83.7 | 14.8 |
| Constant, q\* and copper | +10, +4, -3, -27 | 0 | 15.6 | 23.6 | 42 | 63.0, 26.7 | 0, 0 | 4.7, 4.7 | 83.9 | 14.9 |
| Linear, q\* and copper | +9, +4, -1, -30 | 0 | 15.5 | 23.6 | 42 | 62.7, 26.3 | 0, 0 | 5.0, 5.0 | 83.9 | 15.0 |

- **No calibration fits both the potential and the iron.** The calibrations with a
  strong, growing oxidation hold the potential (15 to 19 mV; 20 mV for the variant of
  example 3, with its half-saturation of 1e-4 mol/kg) and miss the iron (81 to 100 mg/L;
  101): about 110 to 120 mg/L too low in the first week and 90 to 140 mg/L too low in the
  last days. Those at q\*, with or without copper, hold the iron (24 to 28 mg/L, within
  11 mg/L until the last days, 15 to 31 mg/L too low then) and miss the potential (47 to
  58 mV). The constant biomass with a free activity is in between (38 mV, 58 mg/L). In
  all of them the iron is too low at the end: the goethite takes 75 to 84 mmol of iron,
  of which 8 to 28 mmol come from the jarosite of the ore, which dissolves.
- **The carrier of the cobalt depends on the oxidation retained.** With a strong
  oxidation (free activity in the basin of example 3, or copper), 37 to 46 % of the
  pyrite dissolves and gives 18 to 27 % of the cobalt of the ore, the other carriers 5
  to 8 %. With the biology of step A alone, 6 to 8 % of the pyrite dissolves and gives 2
  to 3 %, the other carriers 22 % (on their upper bound, 44 mg/kg). The two sets fit the
  cobalt alike (1.5 to 3.1 % of deviation). The carrier of the cobalt is therefore not
  identifiable on this test as long as the oxidant is not: the statement of example 3,
  "carried mainly by the pyrite", holds only with the oxidation of its variant.
- **Sulfur.** The elemental sulfur stays within one uncertainty of the measurement in
  all the calibrations (11.3 to 16.9 mmol for 11.3 +/- 10). With a strong oxidation it
  comes from the pyrite alone (phi = 0, **on its lower bound**: the whole reduced pool
  leaves as hydrogen sulfide, 23.6 mmol); at q\* the pyrite gives little and phi rises to
  0.36 to 0.38.

### Saturation of the iron phases along the simulations

Saturation indices (log10 of the ion activity product over the constant) at days 1, 3,
7, 10, 14, 17, 21 and 24; the schwertmannite is that of Thermoddem, Fe8O8(OH)6SO4:8H2O,
log K = 8.98 at all temperatures (no enthalpy), its index is for the formula with eight
iron atoms.

| Calibration | Fe(III) (mmol/kg) | Schwertmannite | Jarosite(K) | Goethite |
|---|---|---|---|---|
| Constant, free | 7.6, 13.0, 15.3, 13.9, 11.6, 10.2, 8.8, 8.1 | -11.6, -10.3, -10.3, -10.9, -11.7, -12.3, -12.9, -13.3 | 0.03, -0.20, -0.22, -0.22, -0.23, -0.23, -0.22, -0.22 | 0.98, 1.14, 1.13, 1.06, 0.94, 0.87, 0.79, 0.75 |
| Linear, free | 2.3, 3.3, 5.8, 8.2, 10.8, 11.7, 10.9, 10.4 | -15.7, -15.0, -13.6, -12.7, -12.0, -11.8, -12.2, -12.5 | -0.95, -0.35, 0.08, -0.06, -0.17, -0.18, -0.18, -0.18 | 0.48, 0.55, 0.71, 0.82, 0.91, 0.93, 0.88, 0.84 |
| Exponential, q\* and copper | 6.3, 11.5, 11.9, 9.6, 7.4, 6.6, 5.8, 5.4 | -12.3, -10.7, -11.2, -12.2, -13.3, -13.8, -14.4, -14.7 | -0.02, -0.19, -0.22, -0.24, -0.25, -0.25, -0.25, -0.23 | 0.90, 1.09, 1.02, 0.89, 0.75, 0.68, 0.61, 0.57 |

- **Schwertmannite is far below saturation**: 10 to 16 units on the formula, 1.3 to 2
  per iron atom. At pH 1.7 its saturation asks for an activity of Fe+3 of 5e-4, and the
  activity of Fe+3 is 1.4e-3 times the ferric iron of this solution (sulfate complexes,
  activity coefficient of a trivalent ion).
- **Ferric iron at the saturation of the schwertmannite, pH 1.7, 55 degC**
  (`decisive.jl saturation exponential copper`: ferric sulfate added to the solution of
  day 24, the pH brought back with sulfuric acid):

  | Fe(III) (mmol/kg) | 5.4 | 15.4 | 35 | 105 | 305 | 1005 | 2005 | 4005 |
  |---|---|---|---|---|---|---|---|---|
  | Saturation index of the schwertmannite | -14.7 | -11.2 | -8.5 | -5.5 | -3.1 | -1.35 | -0.66 | -0.32 |
  | Activity of Fe+3 over Fe(III) | 1.4e-3 | 1.3e-3 | 1.2e-3 | 9.6e-4 | 6.2e-4 | 3.1e-4 | 1.9e-4 | 1.1e-4 |
  | Ionic strength (mol/kg) | 0.29 | 0.30 | 0.33 | 0.41 | 0.65 | 1.6 | 2.9 | 5.7 |

  The saturation is not reached: the index is still -1.35 at 1 mol/kg of ferric iron,
  and beyond the activity model is out of its domain. The sulfate brought with the iron
  complexes it, and the activity of Fe+3 grows more slowly than the ferric iron. An
  estimate of about 8 mmol/kg, made by hand, is too low by more than two orders of
  magnitude: at 8 mmol/kg the index is -13.3. For a saturation at 8 mmol/kg the constant
  would have to be -4.3 instead of 8.98, 6.7 standard deviations of the prior of the
  test T1 below.
- **Jarosite(K)** stays at -0.22: the jarosite of the ore, a solid solution with 0.6 of
  potassium, is at equilibrium with the solution (log10 of 0.6) and dissolves slowly.
- **Goethite is 2.5 to 14 times above saturation**, not more (index 0.4 to 1.1): the sink
  of the model is already limited by a solubility, of about 1.1 to 1.5 mmol/kg of ferric
  iron at pH 1.7 (60 to 80 mg/L), and its rate, in `Omega^(1/4) - 1`, halves between the
  indices 1.0 and 0.6. It does not take the ferric iron without limit; its level of
  saturation is below the iron measured at the end of the test (760 mg/L with the
  ferrous iron).

## Last tests on the test in acidified water

Base: the biology of step A with the copper term, exponential biomass (objective 208.1,
AIC 236.1, 11 parameters; residuals of the potential +46, +11, -50, -62 mV by week; iron
27 mg/L; copper constant 308 kg/mol/day, 0.47 times Huffman and Davidson).

**Criterion, written before the computation.** A test succeeds if the three hold:

- mean residual of the potential of the third and of the fourth week within +/- 25 mV;
- root mean square deviation of the iron of 40 mg/L at most;
- AIC not above that of the base (236.1).

| Test | Change | Parameters |
|---|---|---|
| T1 (`sink`) | The goethite no longer grows; a schwertmannite precipitates above its saturation and dissolves below it, `r = k W (Omega^(1/9) - 1)` | Its rate constant; its constant, effective, with a prior centred on 8.98 (Thermoddem) and a standard deviation of 2 on the formula with eight iron atoms. 12 parameters |
| T1 without the prior (`sink_free`) | The same, the constant free between -15 and 20 | Added to the test asked for, since the saturation indices above put the prior 6 to 7 standard deviations from a sink active at the iron measured: what solubility the measurements ask for, whatever the phase |
| T2 (`sulfur`) | The hydrogen sulfide of the acid pathway reduces ferric iron (hypothesis ii of Hubau et al.) instead of being oxidised by oxygen: `FeS + (2 - 2f) H+ + 2f Fe+3 -> (1 + 2f) Fe+2 + f S0 + (1 - f) H2S` | f between 0 and 1 in place of phi. 11 parameters. With f = 0 it is the base |
| T1 and T2 (`sink_sulfur`) | Both, if one of the two improves the potential | 12 parameters |

The elemental sulfur formed is checked against 11.3 +/- 10 mmol (it is in the
objective), and the copper constant against Huffman and Davidson.

### Results

Each test starts from the base; T2 from f = 0, 0.5 and 1; T1 from constants of -6 to 9;
then from itself until converged (`from=`, `set=`). Files
`calibration/fit_B_exponential_copper_<variant>.toml`.

| Test | Objective | AIC | Potential (mV) | Mean residual of the potential by week (mV) | Iron (mg/L) | Mean residual of the iron by week (mg/L) | S0 formed (mmol) | Constant of the sink, or f | Copper constant (kg/mol/day), over Huffman and Davidson |
|---|---|---|---|---|---|---|---|---|---|
| Base | 208.1 | 236.1 | 47 | +46, +11, -50, -62 | 27 | +9, +3, -1, -29 | 15.5 | - | 308 (240 to 394), 0.47 |
| T1 | 274.5 | 306.5 | 40 | +45, +21, -36, -47 | 39 | -2, -16, +26, +53 | 30.7 | -6.9 (-8.9 to -5.0) | 439 (308 to 626), 0.67 |
| T1 without the prior | 211.4 | 243.4 | 40 | +44, +21, -36, -47 | 38 | -2, -16, +23, +50 | 31.5 | -7.0 (-9.0 to -4.9) | 443 (313 to 627), 0.67 |
| T2 | 208.1 | 236.1 | 47 | +46, +11, -50, -62 | 27 | +9, +4, 0, -29 | 15.5 | f = 0, **on its lower bound** | 308 (240 to 394), 0.47 |
| T1 and T2 | 262.4 | 292.4 | 39 | +42, +20, -35, -46 | 28 | +6, -9, +17, +36 | 38.9 | -6.9 (-8.2 to -5.6); f = 1, **on its upper bound** | 458 (328 to 639), 0.70 |

| Criterion | T1 | T1 without the prior | T2 | T1 and T2 |
|---|---|---|---|---|
| Potential of weeks 3 and 4 within +/- 25 mV | No (-36, -47) | No (-36, -47) | No (-50, -62) | No (-35, -46) |
| Iron at 40 mg/L at most | Yes (39) | Yes (38) | Yes (27) | Yes (28) |
| AIC not above 236.1 | No (306.5) | No (243.4) | Equal: it is the base | No (292.4) |

**No test succeeds.** The potential of the third and fourth weeks gains about 15 mV with
the sink and nothing with the sulfur; it stays 35 to 47 mV too low.

- **T1.** The measurements set the constant of the sink, -6.9, whatever the prior: 8
  standard deviations from the value of Thermoddem, which costs 63 on the objective. It
  is not the schwertmannite of Thermoddem, far below saturation in this solution (see
  above), but an effective phase that would saturate at 3 to 4 mmol/kg of ferric iron
  (goethite: 1.1 to 1.5), and it takes as much iron as the goethite did (77 mmol against
  84). Without the prior the fit is not better than with the goethite: 211.4 against
  208.1, with one parameter more. The iron of the last days goes from 29 mg/L too low to
  50 too high; the potential gains 15 mV in the last two weeks and loses 10 in the
  second. A sink limited by a higher solubility is not what the measurements lack.
- **Side effect of T1 on the sulfur.** With more ferric iron left in solution, the
  altered sulfides dissolve by their ferric pathway (constant 0.6 instead of 1e-4, its
  lower bound in the base): 31 mmol of elemental sulfur, 2 uncertainties above the
  measurement, and 8 mmol of hydrogen sulfide instead of 23.6.
- **T2.** From f = 0, 0.5 and 1 the calibration comes back to f = 0: the test reduces to
  the base. At the values of the base, without calibrating again:

  | f | Objective | S0 formed (mmol) | Mean residual of the potential by week (mV) | Mean residual of the iron by week (mg/L) |
  |---|---|---|---|---|
  | 0 | 208.1 | 15.5 | +46, +11, -50, -62 | +9, +3, -1, -29 |
  | 0.25 | 222.5 | 21.2 | +42, +11, -49, -62 | +29, +30, +11, -23 |
  | 0.5 | 241.9 | 27.0 | +39, +11, -49, -62 | +52, +59, +24, -16 |
  | 1 | 276.7 | 38.6 | +31, +12, -49, -62 | +103, +121, +52, -2 |

  The reduction of ferric iron by the hydrogen sulfide acts on the first week of the
  potential only, adds ferrous iron (up to 120 mg/L) and elemental sulfur (2.7
  uncertainties above the measurement at f = 1). It does nothing to the last two weeks.
- **T1 and T2 together.** f goes to 1, **on its upper bound**, and the constant of the
  sink stays at -6.9. Without the term of the prior (63.1 at the calibrated point) the
  objective is 199.4, 8.7 below the base, and the AIC would be 229.4: it is the one
  combination that fits the measurements better than the base, the iron as well (28
  mg/L) and the potential a little better (39 mV). With the prior asked for, the AIC is
  292.4. The whole reduced pool then ends as elemental sulfur: 38.9 mmol, 2.8
  uncertainties above the 11.3 mmol measured. The potential of the last two weeks is
  that of T1.
- **Copper constant.** 0.47 times Huffman and Davidson in the base and in T2, 0.67 in T1,
  0.70 in T1 and T2 together; the intervals (240 to 394, 308 to 627, 328 to 639
  kg/mol/day) overlap and stay within a factor of 2.2 of the literature. The copper term
  does not depend on the sink nor on the sulfur.
- **What remains.** The defect of the potential in the last two weeks is neither in the
  sink of iron nor in the sulfur of the acid pathway. In all the tests the rate of the
  copper term falls with the ferrous iron (13.2 mg/L/h in the second week, 9.7 on the
  last day, in T1), when the measurements ask for a rate that grows after day 14.

### History: the three tests of Fig. 9 alone

Before the test of Fig. 3 was added, the three tests of Fig. 9 were calibrated with a
free yield and free initial biomasses (215 points, 17 parameters, objective 947.3). The
activity per copy was not identified within 2.4e-12 to 9.0e-12 at least: along a valley
the growth rate doubled and the initial biomass fell below one gene copy in the reactor,
the model having no lag phase, and the profile was irregular (a point computed from two
starts differed by 70). That range contained the three values of q_min: the decisive
test could not conclude. The counted cells of Fig. S2, the prior on the inoculum and the
shared growth rate were added to settle it.

## Step 4: the tests at 42 and 48 degC

![Tests at 42 and 48 degC, model against measurements](bioleaching_T.png)

The two other bioleaching tests of Fig. 3 and 4 of the article: consortium BRGM-KCC at
42 degC and consortium TW48 at 48 degC, medium 0Km, 60 L/h of air, 14 days, cells counted
in the liquid (Fig. S2). They are calibrated together (`campaign_T.yaml`). The test at
55 degC of the same figures (N55) belongs to step A.

**What the step establishes, and what it does not.**

- **Result: the activation energy of the growth of the jarosite**, 87 to 104 kJ/mol
  according to what is assumed for the sink of ferric iron (stored calibration: 87 kJ/mol,
  69 to 105). It is what separates the potassium removed from the liquid at 42, 48 and
  55 degC. Two reserves: a prior centred on 87 kJ/mol is in the calibration (it does not
  set the value: 87 and 105 kJ/mol without it); the centre of that prior, Dutrizac (2010),
  was read in the abstract only and holds from 70 to 100 degC, above the tests.
- **Limit: the three tests of Fig. 3, at 60 L/h of air, release more iron and consume more
  acid in their first days than the model calibrated on the tests of Fig. 9 and 10, at
  120 L/h.** The two tests with N55, same inoculum and same temperature, already differ by
  a factor of 1.8 on the acid. A model with shared parameters cannot fit both series.
  Calibrated, the activation energies of the sink of ferric iron and of the acid pathway
  went to their bounds. That of the sink is not interpretable: the measurements prefer
  100 kJ/mol in this model (13.7 on the objective), but that value makes up for the
  deficit of iron of the first days. Both are fixed at 0.
- **Decay of the biomass:** the measurements ask for 0.2 per day at least, the upper bound.
  That bound took a net rate for a gross one. The simulated cells still grow after day 8,
  when the counts fall.
- **Gangue:** 22 kJ/mol from the yields of magnesium and aluminium, when the acid would
  prefer 0: another sign of the deficit of acid of the first days.

### Model

| Item | Choice | Status |
|---|---|---|
| Chemistry | That of the tests at 55 degC (`config_55.yaml`), every rate constant given at `T_ref` = 328.15 K: brought back to 55 degC with the values of step A, the configuration gives the simulation of step A (checked by the test suite) | |
| Parameters shared at step A | Gangue, pyrite, sink of ferric iron (goethite), cobalt of the altered sulfides, phi at 60 L/h: fixed at the values calibrated at step A | **Not calibrated again; the uncertainties of step A are not propagated** to the parameters and intervals below |
| Pyrite | Activation energy of 83 kJ/mol (Bouffard et al., 2006; law established from 45 to 75 degC) | Fixed |
| Gangue | Activation energy of 22 kJ/mol, from the yields of magnesium and aluminium after 14 days at 42, 48 and 55 degC (Fig. 7: 18.8, 24.4, 28.3 % and 22.0, 26.5, 28.5 %): regression of the logarithm of the yield on 1/T, 26.9 +/- 5.2 kJ/mol for magnesium and 17.0 +/- 4.9 for aluminium (30.8 and 19.7 with a first-order conversion, `ln(-ln(1 - X))`); their mean | Fixed; sensitivity at 0 and 40 kJ/mol |
| Growth of the jarosite | Jarosite of the ore and new phase, constant of the tests at 55 degC (fixed since example 3), one activation energy for both between 0 and 150 kJ/mol, with a Gaussian prior centred on 87 kJ/mol, standard deviation 20 kJ/mol. Source of the centre: Dutrizac (2010), Can. Metall. Q. 49, 121-130, doi 10.1179/cmq.2010.49.2.121, apparent activation energy of the precipitation of ammonium and sodium jarosites with 25 g/L of potassium jarosite seed, 70 to 100 degC. **The value is read in the abstract; the text was not accessed.** The tests are below that range | Calibrated, shared; sensitivity without the prior |
| Sink of ferric iron, acid pathway of the altered sulfides | Activation energies **fixed at 0**. Calibrated between 0 and 100 kJ/mol, they went to their bounds (100 and 0) in every calibration. **That of the sink is not interpretable**: the measurements prefer 100 kJ/mol in this model (13.7 on the objective), but that value makes up for the deficit of iron of the first days, and it jumped from one bound to the other along the profile of the jarosite (below). That of the acid pathway stays on its lower bound, where it is fixed | Fixed; sensitivity with the sink at 100 kJ/mol |
| Oxidation of ferrous iron by oxygen | Law and activation energy of 62.1 kJ/mol of Wermink and Versteeg (2017, Ind. Eng. Chem. Res. 56, 3789-3796, doi 10.1021/acs.iecr.6b04641; eq 5 and 8, tables 4 and 5), established from 50 to 90 degC and 0.13 to 1.0 mol/L of ferrous iron; oxygen pressure of humid air at each temperature | Fixed. Its weight is negligible: 1 mmol of ferrous iron at most oxidised by oxygen, 380 to 460 mmol by the biomass |
| Biology | Each consortium has its growth rate, its half-saturation (within a decade of that of step A, 2.1e-4 mol/kg), its activity per cell, its rate on the elemental sulfur and a decay rate between 0 and 0.2 per day. No activation energy of the biology: with one test per consortium it could not be told from the change of consortium | Calibrated, per test |
| Initial biomass | The count at t = 0: 5.07e8 (KCC) and 4.84e8 (TW48) cells/mL | Measured, not calibrated |
| Soluble cobalt and iron at the start | One fraction per test, Gaussian prior centred on the yield before inoculation of the test (Fig. 5: cobalt 29.9 and 23.5 %, iron 9.9 and 8.4 %), 10 % relative; ferric part of the soluble iron as at step A | Calibrated, per test |
| Acid of the test at 42 degC | The first point read on its curve of Fig. 3, at 0, is a marker at the origin of the axes, probably the common start of the three series before the solid was added; the first point of the test is hidden in the cluster of the three series at 0.45 to 0.5 mol/kg. The curve starts at 0.47 mol/kg (status `attribution_incertaine`, note in the metadata of the data set; the data file keeps the value read) | Base case 0.47; 0 in sensitivity |
| Potential | Nernst equation on the Fe(III)/Fe(II) couple, as in the other steps. The empirical correlation of Yue et al. (2016) is drawn beside it, for information: it is not calibrated | |
| Potassium removed from the liquid after 14 days | 70.4 % (42 degC) and 95.0 % (48 degC) of the potassium of the medium (Fig. 7); 97.4 % at 55 degC. One value per test, uncertainty fixed at 5 points: reading and analysis give 0.3 to 2 points, the rest covers the assumption that the potassium at the start is that of the medium | Observation |
| Elemental sulfur oxidised after 14 days | 41.0 % and 45.0 % of that of the ore (Fig. 5, on the residue); 45.6 % at 55 degC. Uncertainty fixed at 11 points: 13 % on each analysis of the elemental sulfur (table 1), as in example 3 | Observation |

Uncertainties: one scale factor per measured quantity for the two tests (potential, acid,
cobalt, iron); the cells (0.3 in log10) and the two quantities measured once keep their
given uncertainties. 108 points, 17 parameters.

### History of the calibrations

Three calibrations of the two tests together followed one another. Their objectives are
comparable between the second and the third only (same observations).

| Calibration | Points, parameters | Objective | Growth of the jarosite (kJ/mol) | Gangue | Sink of ferric iron | Acid pathway |
|---|---|---|---|---|---|---|
| First | 104, 19 | 522.0 | no activation energy | 0, on its bound | 100, on its bound | 0, on its bound |
| Revision (`campaign_T_free.yaml`) | 108, 19 | 502.0 | 104.4, 87 to 121 | 22, fixed | 100, on its bound | 0, on its bound |
| Stored (`campaign_T.yaml`) | 108, 17 | 515.6 | 86.9, 69 to 105 | 22, fixed | 0, fixed | 0, fixed |

**First calibration.** The activation energy of the gangue was calibrated between 0 and
100 kJ/mol, the jarosite had none, the only observations were the series, and the acid of
the test at 42 degC started at 0. Three energies on their bounds, in each test alone
(objectives 240.9 and 264.9) as in both: not results, and no likelihood profile was
computed on them. Outside its objective that calibration removed 99.4 % of the potassium
from the liquid in both tests (70.4 and 95.0 % measured: the jarosite grew as fast at
42 degC as at 55 degC), and formed elemental sulfur (-42 and -43 %) when 41 and 45 % of it
are oxidised.

**Revision, one only.** The potassium removed and the elemental sulfur oxidised after 14
days became observations; the growth of the jarosite received an activation energy,
calibrated with its prior; the activation energy of the gangue was fixed from the yields
of magnesium and aluminium; the acid of the test at 42 degC starts at 0.47 mol/kg. How its
optimum was reached:

- Six starts, the values of the first calibration and the best five of 100 points drawn
  around them: after 25 iterations they end between 559.4 and 563.2, not converged, all
  with an activation energy of the jarosite of 101.7 to 103.4 kJ/mol, the sink at
  100 kJ/mol and the acid pathway at 0. In that draw the parameters on a logarithmic scale
  were confined within a decade of their values of the first calibration: the rates on
  the elemental sulfur end on the upper limit of that window in the six starts (1e-18 mol
  per cell and per day at 42 degC, 2.9e-16 at 48 degC).
- Continued within the full bounds, the best start converged at 542.6 with the rate of the
  test at 42 degC on its upper bound, 1e-12: the elemental sulfur entirely oxidised (41 %
  measured). **A local minimum.** A scan of that rate alone, the other parameters held,
  gives 509.6 at 1e-15: the optimiser had stepped over the minimum. Started again from
  8e-16, the calibration converged at 502.0 (the objective then falls by less than 0.05
  per round of eight iterations).
- The calibration of the test at 42 degC alone fell into the same trap (259.4) and was
  started again from the joint values (220.1).
- No new draw of starts was made around that point: a lower minimum elsewhere is not
  excluded.

**Stored calibration.** The sink and the acid pathway still on their bounds after the
revision, their activation energies are fixed at 0 and the calibration is run again from
the optimum of the revision: 515.6, converged. That is 13.7 above the same calibration
with the sink at 100 kJ/mol (501.9; AIC 557.6 against 543.9): within this model the
measurements prefer the sink at 100 kJ/mol, through the iron (deviations of 816 and
853 mg/L against 993 and 935 mg/L). That value is not kept as a result: it is not
interpretable, since it makes up for the deficit of iron of the first days described
below, which is not an effect of temperature.

### Result: the activation energy of the growth of the jarosite

| Calibration | Objective | Activation energy (kJ/mol) | 95 % interval, linearised | Potassium removed, simulated (%) |
|---|---|---|---|---|
| **Stored: sink and acid pathway at 0** | 515.6 | 86.9 | 69 to 105 | 67.7 and 89.7 |
| The same without the prior | 515.5 | 87.0 | 67 to 107 | 67.7 and 89.7 |
| Sink at 100 kJ/mol | 501.9 | 103.2 | 87 to 120 | 67.5 and 92.6 |
| Sink at 100 kJ/mol, without the prior | 501.1 | 105.5 | 87 to 124 | 66.3 and 92.1 |
| Sink and acid pathway calibrated (revision) | 502.0 | 104.4 | 87 to 121 | 66.6 and 92.1 |
| The same, test at 42 degC alone (11 parameters, 54 points) | 220.1 | 105.2 | 87 to 123 | 66.3 |
| The same, test at 48 degC alone (11 parameters, 54 points) | 269.8 | 98.2 | 63 to 134 | 92.7 |
| The same, gangue at 0 kJ/mol | 487.8 | 103.2 | 86 to 120 | 66.9 and 92.0 |
| The same, gangue at 40 kJ/mol | 512.0 | 104.5 | 88 to 121 | 67.0 and 92.2 |
| The same, acid at 42 degC read from 0 | 519.6 | 103.9 | 87 to 121 | 67.0 and 92.7 |

Measured: 70.4 % at 42 degC and 95.0 % at 48 degC.

- **The value depends on the sink of ferric iron, and on nothing else that was tested:**
  87 kJ/mol with the sink at 0, 103 to 105 kJ/mol with the sink at 100 kJ/mol. The two
  intervals overlap (69 to 105, 87 to 120). The sink competes with the jarosite for the
  ferric iron: slowed down at low temperature, it leaves more of it to the jarosite, which
  then has to be slowed down more to remove the same potassium. The energy of the sink
  not being interpretable, the result is the range, 87 to 104 kJ/mol, not one of its ends.
- **The prior does not set it.** Without it the energy moves by 0.2 kJ/mol (sink at 0) and
  by 2.3 kJ/mol (sink at 100): the centre of the prior, 87 kJ/mol, is inside both
  intervals.
- Each test alone gives it (105 and 98 kJ/mol, sink and acid pathway calibrated), and it
  depends neither on the energy of the gangue nor on the reading of the acid curve. With
  one test, the temperature dependence is not seen: the energy then stands for the rate
  of the jarosite of that test against the constant fixed at 55 degC.
- Likelihood profile, computed at the revision with the sink and the acid pathway
  calibrated, the 18 other parameters calibrated again at each value
  (`calibration/profile_T_free_jarosite_energy.toml`; the prior is in the objective):

  | Energy (kJ/mol) | 30 | 50 | 70 | 90 | 104.3 | 110 | 130 | 150 |
  |---|---|---|---|---|---|---|---|---|
  | Objective | 546.6 | 530.1 | 515.6 | 504.5 | 502.0 | 502.7 | 513.1 | 537.4 |

  The 95 % threshold (505.9) is crossed between 70 and 90 kJ/mol and between 110 and
  130 kJ/mol: the energy is bounded on both sides, and the linearised interval (87 to
  121 kJ/mol) agrees with it. The prior alone does not make that shape: between 30 and
  104 kJ/mol it accounts for about 7 of the 45 points of objective. Along the profile the
  energy of the sink jumps from one bound to the other (0 below 50 kJ/mol, 100 kJ/mol
  above 70 kJ/mol). No profile was computed with the sink fixed.
- Control at 55 degC, on the test with N55 of Fig. 3 at the values of step A (the
  activation energies have no effect at the reference temperature): 99.7 % of the
  potassium removed for 97.4 % measured.
- With 87 kJ/mol the jarosite grows 3.7 times slower at 42 degC and 2.0 times slower at
  48 degC than at 55 degC; with 103 kJ/mol, 4.8 and 2.3 times (gangue, 22 kJ/mol: 1.4 and
  1.2 times; pyrite, 83 kJ/mol: 3.5 and 1.9 times).

**Reserves.**

- The value is that of this model between 42 and 55 degC, with the constant fixed at
  55 degC and the same law for the jarosite of the ore and for the new phase: not a
  measurement of the growth of the jarosite.
- It rests on one measurement of potassium per test, and on the dissolved iron, which the
  model misses (below).
- The prior is in the stored calibration. Its centre, the 87 kJ/mol of Dutrizac (2010),
  was read in the abstract; it was measured from 70 to 100 degC, on ammonium and sodium
  jarosites: the tests are below that range, with a potassium jarosite.

### Stored calibration

Two tests together, 108 points and 17 parameters: objective 515.6, AIC 557.6
(`calibration/fit_T.toml`), from the optimum of the revision.

| Parameter | Bounds | 42 degC (KCC) | 48 degC (TW48) | 95 % interval, linearised |
|---|---|---|---|---|
| Activation energy, growth of the jarosite (kJ/mol), shared | 0 to 150, prior 87 +/- 20 | 86.9 | | 69 to 105 |
| Growth rate at saturation (1/day) | 0.05 to 10 | 0.53 | 0.54 | 0.14 to 2.1; 0.15 to 1.9 |
| Half-saturation (mol/kg) | 2.1e-5 to 2.1e-3 | 2.1e-5, **on its lower bound** | 2.1e-5, **on its lower bound** | - |
| Activity per cell (mol Fe(II)/cell/day) | 1e-16 to 1e-11 | 7.9e-15 | 7.3e-15 | 5.0e-15 to 1.25e-14; 4.8e-15 to 1.1e-14 |
| Oxidation of the sulfur (mol S/cell/day) | 1e-19 to 1e-12 | 5.9e-16 | 5.6e-16 | 3.3e-16 to 1.1e-15; 3.2e-16 to 9.8e-16 |
| Decay (1/day) | 0 to 0.2 | 0.189, **at its upper bound** | 0.199, **at its upper bound** | 0 to 0.2: not identified by the linearisation |
| Soluble cobalt at the start | 0 to 0.5, prior 0.299 and 0.235 | 0.338 | 0.308 | +/- 0.035 |
| Soluble iron at the start | 0.06 to 0.5, prior 0.099 and 0.084 | 0.109 | 0.095 | +/- 0.02 |
| Ferric part of it (fraction of the iron of the ore) | 0 to 0.059 | 0.013 | 0.001 | 0 to 0.043; 0 to 0.022 |

Derived: doubling times of 31 hours at saturation in both tests, before the decay; yields
of 6.7e13 and 7.4e13 cells per mole of ferrous iron (step A: 3.9e13).

| Root mean square deviation | 42 degC (KCC) | 48 degC (TW48) | Scale factor on the given uncertainty |
|---|---|---|---|
| Potential (mV) | 16.4 | 32.0 | 2.5 |
| Acid (mol H+ per kg of ore) | 0.40 | 0.53 | 31.1 |
| Cobalt (mg/L) | 0.72 | 1.17 | 4.1 |
| Iron (mg/L) | 993 | 935 | 41.3 |
| Cells (log10) | 0.16 | 0.28 | 1 (given: 0.3) |
| Potassium removed after 14 days (%): measured, simulated | 70.4, 67.7 | 95.0, 89.7 | 1 (given: 5) |
| Elemental sulfur oxidised after 14 days (%): measured, simulated | 41.0, 36.7 | 45.0, 39.0 | 1 (given: 11) |

| State after 14 days | 42 degC (KCC) | 48 degC (TW48) |
|---|---|---|
| Pyrite dissolved | 61 % | 75 % |
| Reduced pool of the altered sulfides dissolved | 73 % | 72 % |
| Ferrous iron oxidised by the biomass, by oxygen (mmol) | 381, less than 1 | 455, 1 |
| Elemental sulfur left, oxidised by the biomass (mmol; 55.5 at the start) | 35.2, 43.3 | 33.9, 49.6 |
| Iron taken by the jarosite, by the goethite (mmol) | 30.9, 15.8 | 38.8, 15.8 |
| Iron released by the pyrite and the altered sulfides (mmol) | 48.4 | 55.3 |
| Cells per mL at the start, at day 14 (measured) | 5.07e8, 5.6e9 (3.4e9) | 4.84e8, 7.4e9 (2.3e9) |

What the revision corrected, and the stored calibration keeps:

- The potassium removed from the liquid: 67.7 and 89.7 % simulated for 70.4 and 95.0 %
  measured (the second 5.3 points away, for an uncertainty of 5), when the first
  calibration removed 99.4 % in both tests.
- The elemental sulfur: 36.7 and 39.0 % oxidised for 41.0 and 45.0 % measured, when it was
  formed (-42 and -43 %) in the first calibration. The rates per cell of the two consortia,
  5.9e-16 and 5.6e-16 mol/cell/day, are the same within their intervals. They are
  identified by one measurement each.

### Limit: the tests at 60 L/h against the constants of the tests at 120 L/h

The dissolved iron and the acid are not reproduced, in the three tests of Fig. 3:

- **Iron.** Deviations of 993 and 935 mg/L (653 mg/L for the test at 55 degC, step A). The
  simulated iron is below the measured one at every date after the start, by 920 to
  930 mg/L on average. The gap opens in the first three days: at 42 degC the measured iron
  goes from 1070 to 2033 mg/L in 2.8 days, the simulated one stays at 1020 mg/L. The
  jarosite is not its main cause: slowed down, it still takes 64 to 70 % of the iron
  released by the sulfides, and the iron of the first days is released before that.
- **Acid.** Deviations of 0.40 and 0.53 mol/kg (0.44 mol/kg at 55 degC). The measured
  consumption rises to 1.69 and 1.93 mol/kg in six days and stays there; the simulated
  one is 1.15 and 1.21 mol/kg at day 6 and 1.35 and 1.39 mol/kg at day 14.
- **Between the two series.** The shared constants (gangue, pyrite, altered sulfides,
  sink) were set at step A by the three tests of Fig. 9 and 10, at 120 L/h of air. The test
  with N55 of Fig. 3, at 60 L/h, consumes 1.8 times the acid of the test with N55 of
  Fig. 9, same inoculum and same temperature, for the same definition of the consumption:
  at step A it already had its own scale factors (28 on the iron, 29 on the acid). A model
  whose parameters are shared between the two series cannot fit both.
- **What the two activation energies did.** Calibrated, both went to the bound that gives
  more iron and more acid at the start: a sink 4.5 and 2.2 times slower than at 55 degC,
  an acid pathway as fast as at 55 degC. They took up what they could of a defect that is
  not one of temperature. This is a reading, not a demonstration: it rests on the same
  deficit being there at 55 degC, where no activation energy acts.

Iron and acid missing in the first days, measured less simulated, as the change of the gap
since the first point (stored calibrations; liquid of 1.924 kg, 0.21374 kg of ore):

| Test | Days | Iron missing (mmol) | Acid missing (mmol H+) | H+ per Fe |
|---|---|---|---|---|
| 42 degC (KCC) | 0 to 2.8 | 33 | 106 | 3.2 |
| | 0 to 6.0 | 44 | 115 | 2.6 |
| 48 degC (TW48) | 0 to 2.8 | 36 | 160 | 4.5 |
| | 0 to 6.0 | 42 | 161 | 3.8 |
| 55 degC (N55, step A) | 0 to 2.8 | 40 | 203 | 5.1 |
| | 0 to 6.0 | 32 | 124 | 3.8 |

- The three tests miss the same iron, 33 to 40 mmol in three days (11 to 14 % of the iron
  of the ore, 288 mmol), and 106 to 203 mmol of acid.
- **Lead, not tested.** The dissolution of a ferric oxyhydroxysulfate in the first days
  would give iron and take acid, 2.75 H+ per Fe for a schwertmannite, 3 for a ferric
  oxyhydroxide. The ratios are 2.6 to 5.1, and above 3 in five cases of six: such a phase
  could give the missing iron but not all the missing acid, whose rest would need a
  consumer of acid without iron.
- Limits of these figures: they are differences between a measurement and a model that
  has other defects; the iron at days 1.8 and 2.8 is read on superposed markers
  (48 and 55 degC); the iron of the test at 48 degC at day 0 is of uncertain attribution;
  the acid of the test at 42 degC starts from an assumed 0.47 mol/kg.

### Decay of the biomass

| | 42 degC (KCC) | 48 degC (TW48) | Step A, 55 degC (N55) |
|---|---|---|---|
| Growth rate at saturation (1/day) | 0.53 | 0.54 | 0.42 |
| Half-saturation (mol/kg) | 2.1e-5, on its lower bound | 2.1e-5, on its lower bound | 2.1e-4 |
| Activity per cell (mol Fe(II)/cell/day) | 7.9e-15 | 7.3e-15 | 1.08e-14 |
| Oxidation of the sulfur (mol S/cell/day) | 5.9e-16 | 5.6e-16 | 1e-19, on its lower bound |
| Decay (1/day) | 0.189, at its upper bound | 0.199, at its upper bound | none |

- **The measurements ask for a decay of 0.2 per day at least.** At the optimum of the
  revision, the other parameters held, a decay of 0 raises the objective by 66 (42 degC)
  and 94 (48 degC), a decay of 0.1 by 19 and 28. Its interval was not computed by a
  profile.
- **The bound took a net rate for a gross one.** It was set from the fall of the counts
  after day 8, 0.06 to 0.09 per day: that fall is the decay less the growth, not the
  decay. The bound is kept; the defect is documented.
- **The simulated cells still grow after day 8.** The counts reach 3.9e9 (42 degC) and
  3.3e9 cells/mL (48 degC) at days 7 to 8, then 2.1e9 to 3.4e9; the simulation gives 5.6e9
  and 7.4e9 at day 14 (factors of 10.9 and 15.2 since the start, 6.7 and 4.8 measured).
- The half-saturation is on its lower bound, a decade below that of step A: the model
  needs it to approach the potentials measured after the rise (815 to 887 mV). At step A,
  with 2.1e-4 mol/kg, the simulated level was 40 to 60 mV too low for the tests with N55.

### Activation energy of the gangue

Fixed at 22 kJ/mol from the yields of magnesium and aluminium (17 and 27 kJ/mol). With
the sink and the acid pathway calibrated, the objective falls with it: 487.8 at 0, 502.0
at 22, 512.0 at 40 kJ/mol, through the acid alone (deviations of 0.19 and 0.37 mol/kg at
0, of 0.47 and 0.57 at 40). **The acid measured would prefer 0**, a gangue as fast at 42
and 48 degC as at 55 degC: another sign of the deficit of acid of the first days, not a
measurement of the gangue. The other parameters do not move (jarosite: 103.2 to
104.5 kJ/mol).

The acid curve of the test at 42 degC read from 0 instead of 0.47 mol/kg, same
conditions: the deviation of that acid goes from 0.33 to 0.77 mol/kg; no other deviation
and no parameter moves (objective 519.6, the scale factor of the acid going from 27 to
42).

### Sensitivity of step A to the elemental sulfur of the test of Fig. 3

The stored calibration of step A leaves the elemental sulfur of the test with N55 of
Fig. 3 unoxidised (rate per cell on its lower bound; -49 % simulated, formed), when
45.6 % of it is oxidised (Fig. 5). Step A is run again with that value as an observation
(uncertainty of 11 points; `campaign_55S0.yaml`, `calibration/fit_55S0.toml`), to see
what moves. **The stored calibration of step A is not replaced.**

On its lower bound the rate has no effect on the objective, and a calibration started
there does not move it. A scan of that rate alone, the other parameters held at the
stored optimum, has its minimum near 6e-16 mol per cell and per day; the calibration
starts from the stored optimum with that value and converges in three rounds of eight
iterations.

| | Stored step A | With the elemental sulfur oxidised |
|---|---|---|
| Points, objective | 268, 1270.8 | 269, 1274.1 |
| Activity per gene copy (mol Fe(II)/copy/day) | 1.47e-12, 6.3e-13 to 3.4e-12 | 1.47e-12, 6.5e-13 to 3.4e-12 |
| Half-saturation (mol/kg) | 2.11e-4 | 2.13e-4, 1.1e-4 to 4.1e-4 |
| Gangue | 0.263 | 0.266, 0.235 to 0.302 |
| Oxidation of the sulfur (mol S/cell/day) | 1e-19, on its lower bound | 5.0e-16, 2.9e-16 to 8.8e-16 |
| Elemental sulfur oxidised, test of Fig. 3 (45.6 % measured) | -49 % | 41.1 % |
| Acid of the test of Fig. 3: deviation (mol/kg), scale factor | 0.44, 28.9 | 0.51, 33.3 |

- **The activity per gene copy does not move**, and stays within the interval of the
  decisive test (9e-13 to 3.6e-12): nothing is changed in step A nor in step B. The other
  parameters move by about 1 % or less (gangue: 1.1 %), except the rate on the sulfur per
  gene copy (1.80e-13 to 1.88e-13) and the ferric part of the soluble iron of the test with
  the original ore (0.017 to 0.018).
- The rate per cell is that of the two other consortia (5.9e-16 and 5.6e-16 at 42 and
  48 degC), within the intervals.
- What it costs: the oxidation of the sulfur makes acid, and the acid of the test of
  Fig. 3, already too low, goes from 0.44 to 0.51 mol/kg of deviation (1.61 mol/kg
  simulated at day 14 for 1.88 measured). That is why the stored calibration, which did
  not see the sulfur, had put the rate on its lower bound.

### Checks after the calibration

Quantities measured once, after 14 days, on the residue or the liquid (Fig. 5 and 7). The
potassium removed and the elemental sulfur oxidised are in the objective; the others are
not. The model does not hold all the iron nor all the sulfide sulfur of the ore (8.6 %
and 27.6 % are in phases outside it): the simulated yield is given as a range, from none
to all of that part dissolved.

| Quantity after 14 days | 42 degC: measured | simulated | 48 degC: measured | simulated |
|---|---|---|---|---|
| Iron dissolved, % of that of the ore | 23.0 | 12.7 to 20.6 | 24.6 | 11.0 to 20.3 |
| Cobalt dissolved, % | 74.4 | 78.9 | 79.4 | 83.6 |
| Sulfide dissolved, % of the sulfide sulfur of the ore | 80.9 | 46.0 to 73.6 | 77.8 | 54.1 to 81.7 |
| Elemental sulfur oxidised, % | 41.0 | 36.7 | 45.0 | 39.0 |
| Potassium removed from the liquid, % | 70.4 | 67.7 | 95.0 | 89.7 |
| Phosphorus removed from the liquid, % | -1.7 | 0 | 10.7 | 0 |

At 55 degC, on the test with N55 of Fig. 3 at the values of step A: phosphorus removed 0
for 29.2 % measured.

### Defects

| Defect | Measured | Simulated | Probable cause |
|---|---|---|---|
| Dissolved iron | 42 degC: 1660 mg/L at day 0.8, 2030 at day 2.8, 2290 at day 6, 1830 at day 14. 48 degC: 1700, 1980, 2000, 1600 | 42 degC: 1060, 1020, 960, 1060. 48 degC: 960, 900, 730, 910 | The limit above: an iron released in the first three days, at low potential, that the model does not have. Then a single sink, and jarosites that take two thirds of the iron released. Scale factor of 41 |
| Acid | A rise to 1.69 (42 degC) and 1.93 mol/kg (48 degC) in six days, then a plateau | 1.15 and 1.21 mol/kg at day 6, 1.35 and 1.39 at day 14 | Same early deficit. Scale factor of 31 |
| Rise of the potential at 48 degC | 649 mV at day 2.8, 815 mV at day 6 | 706 mV at day 2.8 | No lag phase: the simulated rise is about a day early |
| Potential at the end | 879 to 887 mV at days 12.8 and 13.8 in both tests | 849 to 856 mV | The level is set by the half-saturation, on its lower bound; no brake at high potential |
| Cells after day 8 | A maximum at days 7 to 8, then a fall | Still growing at day 14 | A decay rate on its upper bound; nothing in the model stops the growth (no limitation by a nutrient, no attachment to the solid) |
| Cobalt at the end | 13.8 and 13.9 mg/L at day 13.8, below the 14.65 mg/L of day 12.8 | 15.2 and 16.1 mg/L, rising | A pyrite that dissolves at a rate that does not slow down: a single particle size |
| Phosphorus | 10.7 % removed at 48 degC, 29.2 % at 55 degC | 0 | No iron phosphate in the model |
| Elemental sulfur at 55 degC | 45.6 % oxidised | Formed (-49 %) | Step A: its rate per cell is on its lower bound (sensitivity above) |
| Sink of ferric iron | - | - | A single sink (goethite), whose activation energy is not interpretable |

Not propagated: the uncertainties of the parameters of step A, fixed here. No new series
of tests of structure was made on this step.
