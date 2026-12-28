# Example 6: precipitation of gypsum, two laws against eight curves

> **What the example shows.** A result in two parts. A nucleation of the classical form
> gives how the induction time depends on the supersaturation and on the temperature: the
> law of nucleation and growth, calibrated on the curves, gives the eight induction times
> of the article within about one standard deviation. A growth proportional to the surface
> of crystals born as nuclei does not give the shape of the curves after their start: it
> simulates a sigmoid, where the measured signal starts abruptly and then slows down. The
> empirical law, a delay followed by a rate without surface, gives that shape; in the
> two forms tested it does not give the induction times.

> **What the measurements identify.** The amount of solid sees the nucleation and the
> growth through the product `A_n k_g³` and the sum `Ea_n + 3 Ea_g` only. `A_n`, `B_n` and
> `Ea_n` are calibrated; `k_g` and `Ea_g` are fixed, their values are arbitrary, and the
> results are read as the two combinations. The order of the growth is fixed beforehand,
> at the value of the literature, not chosen on the fit.

Precipitation of gypsum from equimolar mixtures of CaCl2 and Na2SO4, stirred at 350 rpm
and followed by diffraction (Ossorio et al., 2017, Minerals 7(8), 140,
doi 10.3390/min7080140): 50 mmol/L at 4, 12, 21, 30 and 40 degC, then 75, 100 and
150 mmol/L at 21 degC. No seeds, no gas, no regulation of the pH. One law, with the same
constants, for the eight conditions.

| File | Content |
|---|---|
| `config_<c>mM_<T>C.yaml` | A condition observed by its curve; the one at 50 mmol/L and 21 degC holds the solution and the law, the seven others extend it |
| `induction_<c>mM_<T>C.yaml` | The same condition observed by its induction time |
| `empirical_<c>mM_<T>C.yaml` | The same condition with the empirical law |
| `campaign_curves.yaml` | The eight curves, law of nucleation and growth, growth fixed: the main calibration |
| `campaign_empirical.yaml` | The eight curves, empirical law with a constant delay |
| `campaign_induction.yaml` | The eight induction times alone |
| `calibrate.jl` | Calibrations, their variants and likelihood profiles; writes `calibration/*.toml` |
| `run.jl` | Saturation indices, tables of the calibrations, curves of the models; writes `saturation_indices.csv`, `temperature_dependence.csv` and `results.csv` |
| `reference.py` | Saturation indices by PHREEQC with `pitzer.dat` and `minteq.v4.dat`; writes `phreeqc_saturation.toml` |
| `plot.py` | `crystallisation.png` from `results.csv` |

Data: `data/experiments/ossorio2017` (curves digitized from figure 3 of the article,
induction times transcribed from the supplementary tables S3 to S6, with their `NOTICE`).

![Curves of crystallisation](crystallisation.png)

## Solutions

40 mL of a CaCl2 solution and 40 mL of a Na2SO4 solution of the same molarity are mixed.
The concentration `c` of the article is that of CaSO4 after mixing; Na+ and Cl- are at
`2c`, and the formal ionic strength is `6c`. With the ion pairs of the database the
package computes less: 0.22 mol/kg at 50 mmol/L, 0.62 mol/kg at 150 mmol/L, within the
domain of the B-dot model (1 mol/kg). One litre of solution is taken as one kg of water
(ASSUMED). PHREEQC with the database of the authors gives their indices to 0.005 when the
concentrations are entered per kg of water, and 0.007 to 0.02 more when they are entered
per litre.

## Saturation index of gypsum at the mixing

| mmol/L | degC | I, mol/kg | Authors | PHREEQC, minteq.v4 | Package, B-dot | Package, Davies | PHREEQC, Pitzer | B-dot - Pitzer | Precipitable |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | 4 | 0.222 | 0.59 | 0.587 | 0.553 | 0.579 | 0.578 | -0.024 | 58 % |
| 50 | 12 | 0.223 | 0.56 | 0.558 | 0.522 | 0.549 | 0.542 | -0.020 | 56 % |
| 50 | 21 | 0.223 | 0.53 | 0.525 | 0.502 | 0.528 | 0.513 | -0.011 | 55 % |
| 50 | 30 | 0.222 | 0.49 | 0.493 | 0.493 | 0.518 | 0.493 | 0.000 | 55 % |
| 50 | 40 | 0.221 | 0.46 | 0.458 | 0.494 | 0.518 | 0.480 | +0.014 | 55 % |
| 75 | 21 | 0.326 | 0.75 | 0.745 | 0.698 | 0.753 | 0.701 | -0.003 | 67 % |
| 100 | 21 | 0.426 | 0.90 | 0.904 | 0.835 | 0.917 | 0.829 | +0.006 | 73 % |
| 150 | 21 | 0.620 | 1.13 | 1.131 | 1.026 | 1.156 | 1.003 | +0.023 | 79 % |

"Precipitable" is the share of the calcium that the gypsum holds once at equilibrium.

- **Authors.** Their indices (PHREEQC, `minteq.v4`) are reproduced by PHREEQC with that
  database, and by the package at 21 degC when it uses the Davies equation (within 0.03).
- **Reference.** Against the Pitzer model of PHREEQC, the B-dot model of the package is
  within 0.025 at the eight conditions. The Davies equation, and the indices of the
  authors, are 0.05 to 0.15 above it from 75 to 150 mmol/L. The calibrations use the
  B-dot model.
- **Temperature.** From 4 to 40 degC the index falls by 0.130 for the authors, 0.098
  with the Pitzer model and 0.059 with the package. The gap between the package and the
  authors is that of three constants, which `minteq.v4` extrapolates with a constant
  enthalpy: with the Davies equation and the constants of `minteq.v4` in place of those of
  Thermoddem, the fall of the package goes from 0.062 to 0.083 (gypsum), 0.119 (pair
  CaSO4) and 0.130 (pair NaSO4-), that of PHREEQC with `minteq.v4` (0.129).

| degC | log K gypsum, Thermoddem | minteq.v4 | pitzer.dat | log K pair CaSO4, Thermoddem | minteq.v4 |
|---:|---:|---:|---:|---:|---:|
| 4 | -4.639 | -4.623 | -4.616 | 2.282 | 2.266 |
| 12 | -4.611 | -4.618 | -4.602 | 2.283 | 2.303 |
| 21 | -4.602 | -4.612 | -4.598 | 2.299 | 2.343 |
| 30 | -4.612 | -4.607 | -4.607 | 2.326 | 2.381 |
| 40 | -4.640 | -4.602 | -4.629 | 2.364 | 2.420 |

Gypsum is most soluble near 20 degC in Thermoddem and in `pitzer.dat`, within 0.025 of
each other; in `minteq.v4` its solubility rises steadily with temperature.

## Observations

**Curves.** Normalised area of the diffraction peak (020) against time, 21 to 49 points
per condition, 249 in all, at the times of the sampling grid counted from the mixing.
The authors divide the area by its final value, and the plateau is not reached
everywhere: the model is divided by its value at the time of the last point of each
curve (`crystallised_fraction`, `normalisation`). The curves then carry the shape and
the position in time, not the amount formed. The uncertainty of the reading (0.002) is a
floor; the scatter of the measurement is estimated per curve by the calibration (one
group of uncertainty per curve). The zero of time is known to about 15 s, the duration of
the injection: this is not in the uncertainty of the curves, and it weighs on the three
curves at 21 degC that last 10 min.

**Induction times.** Table of the article, reflection (020), in log10. They come from
the same measurements as the curves and are not observations of the main calibration:
they serve a calibration of their own and a check.

| Condition | `t_ind` (020), s | Uncertainty, decades |
|---|---:|---:|
| 50 mmol/L, 4 degC | 2400 | 0.166 |
| 50 mmol/L, 12 degC | 1800 | 0.050 |
| 50 mmol/L, 21 degC | 1250 | 0.073 |
| 50 mmol/L, 30 degC | 700 | 0.051 |
| 50 mmol/L, 40 degC | 700 | 0.316 |
| 75 mmol/L, 21 degC | 125 | 0.072 |
| 100 mmol/L, 21 degC | 60 | 0.120 |
| 150 mmol/L, 21 degC | 40 | 0.170 |

Uncertainty: `sqrt(max(s, 0.05)^2 + (15 / (t_ind ln 10))^2)`, `s` being the standard
deviation of `log10(t_ind)` between the reflections (020), (041) and (021). The model
reads the induction time as the time at which 2 % of the gypsum that can form has formed
(`induction_time`); the 2 % are ASSUMED, the detection limit is not published.

## What the measurements can identify

With crystals of the same size, the growth is `k_g N^(1/3) n^(2/3)` times a function of
the solution, and the number of crystals `N` is proportional to `A_n`. Eight times more
nuclei that grow half as fast give the same amount of solid at every time. The amount
formed, hence the induction times and the curves, depends on `A_n k_g³` and on
`Ea_n + 3 Ea_g` only (`docs/src/rate_laws.md`): the relation of Kolmogorov, Johnson, Mehl
and Avrami between a rate of transformation, a rate of nucleation and a rate of growth.
Checked on the eight curves: `A_n` multiplied by `x³` and `k_g` divided by `x`, over four
decades of `k_g`, move the model by less than 3e-5 on `alpha`. Separating them takes a
seeded test or a measurement of the number or of the size of the crystals.

The invariance holds while the mass of the nuclei is negligible. `k_g` is fixed at
1e-4 mol/m2/s, with which the nuclei are 3e-15 to 1e-11 of the gypsum at the end of the
eight curves (`nuclei_fraction`). In the calibration where the five constants are free
(order 1), the best point found has a growth constant 1500 times smaller and nuclei that
are 11 % of the gypsum at 150 mmol/L: there the result depends on the size of the
nucleus, 1 nm, a convention.

## Order of the growth

The order `g` of the growth on `Omega^(1/2) - 1` is fixed before the calibration. On these
curves the fit improves steadily as the order rises, up to a calibrated value of 4.6:
choosing it on the fit has no stopping point.

The review of Reiss et al. (2021, section 3.2.3) writes the growth of gypsum as the
package does (its equation 8, `Rate = SA k (Omega^(1/2) - 1)^n`) and reports that most of the
studies of growth from solution find `n = 2`, over salinities from dilute CaSO4 solutions to
the Dead Sea and up to 90 degC; it cites fourteen of them, the earliest being Liu and
Nancollas (1970). **The main calibration takes an order of 2**; the order of 1 is given
beside it. The same review sets the limits of that value:

- It also reports an order of 3 from seawater and of 4 from calcium nitrate and sodium
  sulfate solutions (Packter, 1974), and orders that rise far from equilibrium: 2 close to
  it, up to 10 far from it, in brines whose saturation ratio is 1.2 to 1.7. Here the
  saturation ratio at the mixing is 3 to 11.
- It notes that an order of 2 does not agree with what microscopy shows on the (010) face,
  and that such rate equations are to be taken as empirical.

The review was read; the studies it cites were not.

## Calibrations on the eight curves

249 points, several starts. The objective uses one uncertainty estimated per curve; the
last column gives it with one uncertainty for the eight curves, at the same values
(`N ln(SSR / N)`). With one uncertainty per curve, a curve that is missed costs the
logarithm of its own deviation only, which hides it in part.

| Calibration | Parameters | Objective | AIC | Pooled deviation of `alpha` | One uncertainty |
|---|---:|---:|---:|---:|---:|
| **Nucleation and growth, order 2 (main)** | 3 | 2037.0 | 2059.0 | 0.091 | -1193.3 |
| Order 2, Davies equation | 3 | 2040.9 | 2062.9 | 0.090 | -1201.0 |
| Order 1 | 3 | 2272.1 | 2294.1 | 0.131 | -1011.8 |
| Order 1, the five constants free | 5 | 2252.0 | 2278.0 | 0.131 | -1013.3 |
| Order 3: not retained | 3 | 1927.4 | 1949.4 | 0.089 | -1204.1 |
| Order calibrated (4.58): not retained | 4 | 1883.3 | 1907.3 | 0.082 | -1244.6 |
| No growth: the solid is the mass of its nuclei | 3 | 2138.3 | 2160.3 | 0.117 | -1069.9 |
| Empirical law, constant delay | 5 | 2027.2 | 2053.2 | 0.165 | -896.3 |
| Empirical law, delay of the classical form | 7 | 1779.6 | 1809.6 | 0.076 | -1282.3 |

Root mean square deviation of `alpha` per curve (mmol/L, degC):

| Calibration | 50, 4 | 50, 12 | 50, 21 | 50, 30 | 50, 40 | 75, 21 | 100, 21 | 150, 21 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Order 2 (main) | 0.091 | 0.067 | 0.088 | 0.052 | 0.217 | 0.082 | 0.054 | 0.055 |
| Order 1 | 0.129 | 0.111 | 0.113 | 0.105 | 0.234 | 0.050 | 0.153 | 0.139 |
| Order 3 | 0.081 | 0.053 | 0.079 | 0.035 | 0.209 | 0.123 | 0.073 | 0.016 |
| Order calibrated | 0.076 | 0.044 | 0.072 | 0.025 | 0.208 | 0.076 | 0.024 | 0.084 |
| No growth | 0.096 | 0.051 | 0.078 | 0.066 | 0.225 | 0.210 | 0.082 | 0.090 |
| Empirical, constant delay | 0.083 | 0.018 | 0.072 | 0.023 | 0.187 | 0.100 | 0.246 | 0.355 |
| Empirical, classical delay | 0.098 | 0.035 | 0.068 | 0.026 | 0.208 | 0.036 | 0.020 | 0.039 |

The curve at 40 degC is the most scattered: no model is below 0.18.

**Main calibration and the order of 1 beside it** (`k_g` = 1e-4 mol/m2/s and `Ea_g` = 0,
arbitrary). The first interval is the 95 % interval of the likelihood profile, computed on
13 points of a window around the calibrated value, where it is bounded on both sides. The
second one is the range of the calibrated value when the mixing is taken 15 s earlier or
later for the three curves that last 10 min: the injection lasts about 15 s.

| Quantity | Order 2 (main) | Profile | Zero of time ± 15 s | Order 1 | Profile | Zero of time ± 15 s |
|---|---:|---|---|---:|---|---|
| `B_n` | 18.3 | 17.6 to 19.0 | 16.4 to 20.5 | 25.9 | 25.0 to 26.2 | 23.0 to 26.4 |
| `Ea_n + 3 Ea_g`, kJ/mol | 136 | 129 to 143 | 133 to 139 | 102 | 91 to 114 | 102 to 106 |
| `log10(A_n k_g³)` | -1.07 | -1.28 to -0.87 | -1.68 to -0.38 | 0.72 | 0.44 to 0.79 | -0.22 to 0.89 |

- **Zero of time.** It moves the barrier and the prefactor by more than their statistical
  intervals: the uncertainty of `B_n` is that of the zero of time, not that of the profile.
  The sum of the activation energies, carried by the five long curves, hardly moves.
- **Shape.** At order 1 the model is a sigmoid that ends too early: it is late at the
  start of every curve and early afterwards. At order 2 the end of the curves is slower
  and the deviation falls from 0.131 to 0.091, but the start stays that of a sigmoid. The
  measured curves have the shape that the authors fit, a start at the induction time
  followed by an exponential approach.
- **Orders above 2.** The objective falls by 235 from order 1 to order 2 and by 110 more
  to order 3; calibrated, the order is 4.58 (3.7 to 5.5) and `B_n` falls to 7. These
  orders describe the slow end of the curves; they are reported, not retained.
- **Activity model.** With the Davies equation in place of the B-dot model, `B_n` moves
  from 18.3 to 18.2, `Ea_n + 3 Ea_g` from 136 to 138 kJ/mol and `A_n` by a factor of 0.18.

### The five constants free (order 1)

Criterion written before the computation: the likelihood profiles of `A_n` and of `k_g`
must be bounded on both sides, or the separation of nucleation and growth is not acquired.
It is not met, and could not be: see above. These profiles cross the whole range of
each parameter on 13 points.

| Parameter | Bounds | Profile |
|---|---|---|
| `k_g` | 1e-8 to 0.1 | Flat (2270.8 to 2275.2) from 5.6e-7 to 0.1, then falls to 2172.3 at the lower bound: **not bounded below** |
| `A_n` | 1e2 to 1e26 | Flat (2271.8 to 2272.4) from 1e4 to 1e18, lowest (2251.4) at 1e22, where `k_g` is near its lower bound |
| `Ea_n` | 0 to 600 kJ/mol | Flat from 0 to 100 kJ/mol: **not bounded below** |
| `Ea_g` | 0 to 200 kJ/mol | Flat from 0 to 34 kJ/mol: **not bounded below** |
| `B_n` | 0.5 to 300 | Irregular, lowest (2191.4) at 20.9 |

The plateau is the invariance. Below it, the objective falls as `k_g` goes to its lower
bound, towards the limit where the crystals do not grow and the solid is the mass of its
nuclei. The search from several starts did not reach that corner (its best objective is
2252.0; points of the profiles are lower). That limit has no induction: the calibration
without growth fails at 75 mmol/L and gives induction times four to eight times too short
from 75 to 150 mmol/L.

### Check on the induction times

Induction time of the model at 2 %, in seconds, with its deviation from the table of the
article in standard deviations. The induction times and the start of the curves come
from the same diffraction measurements: this is a check of coherence, **not an
independent validation**.

| Condition | Measured | Order 2 (main) | Order 1 | Empirical, constant delay | Empirical, classical delay |
|---|---:|---:|---:|---:|---:|
| 50 mmol/L, 4 degC | 2400 | 2385 (0.0) | 2538 (+0.1) | 2258 (-0.2) | 380 (-4.8) |
| 50 mmol/L, 12 degC | 1800 | 1943 (+0.7) | 2255 (+2.0) | 1347 (-2.5) | 475 (-11.6) |
| 50 mmol/L, 21 degC | 1250 | 1280 (+0.1) | 1561 (+1.3) | 654 (-3.9) | 500 (-5.4) |
| 50 mmol/L, 30 degC | 700 | 729 (+0.3) | 898 (+2.1) | 250 (-8.8) | 410 (-4.5) |
| 50 mmol/L, 40 degC | 700 | 347 (-1.0) | 420 (-0.7) | 69 (-3.2) | 234 (-1.5) |
| 75 mmol/L, 21 degC | 125 | 143 (+0.8) | 125 (0.0) | 262 (+4.5) | 90 (-2.0) |
| 100 mmol/L, 21 degC | 60 | 61 (+0.1) | 52 (-0.5) | 142 (+3.1) | 40 (-1.4) |
| 150 mmol/L, 21 degC | 40 | 28 (-1.0) | 25 (-1.2) | 64 (+1.2) | 18 (-2.0) |

The law of nucleation and growth gives the induction times within about 1 standard
deviation at order 2 and within 2.2 at order 1. The empirical law does not.

## The empirical law

`law: nucleation`: after a delay, a rate `k (Omega^(1/2) - 1)^order` per kg of water, without
surface. Five parameters with a constant delay.

- **Constant delay.** Delay of 1660 s, switch width of 1250 s, order at its upper bound
  of 4. It is the closest model at 12, 30 and 40 degC, and it fails at 100 and
  150 mmol/L, where its delay is longer than the measurement (10 min). Its objective
  with one uncertainty per curve (2027) is below that of the main calibration (2037);
  with one uncertainty for all, at the same values, it is the last of the table.
  Calibrated again with one uncertainty for all, it stays behind the main calibration
  (2297 against 2128), with a switch width at its upper bound.
- **Delay of the classical form** (`B_induction`, `Ea_induction`): the delay and the width
  of its switch are multiplied by `exp(B / ln(Omega)²) exp(E / R (1 / T - 1 / T_ref))`,
  `Omega` being the saturation ratio at the mixing; the rate is unchanged. Seven
  parameters: delay of 10.9 s at infinite supersaturation, width of 6.3 s, barrier of
  7.8, activation energy of 98 kJ/mol.

This second form was a test with a criterion written before its calibration, run once
and reported as it stands:

| Criterion | Outcome |
|---|---|
| Deviation of `alpha` of 0.08 at most at 100 and 150 mmol/L | Met: 0.020 and 0.039 |
| At 50 mmol/L, at most the deviation of the constant delay plus 0.02, on each of the five curves | **Not met**: exceeded by 0.001 at 40 degC (0.208 against 0.187); met on the four others |
| Induction times within 2 standard deviations | **Not met**: -1.4 to -11.6, the model starts too early (380 s against 2400 s at 4 degC) |

**The criterion is not met.** The calibration did not converge (it stopped at its limit
of iterations), the order is on its upper bound of 4 and the rate has no activation energy
left. The shape of the curves is followed, with the lowest pooled deviation of the table
(0.076) and the best objective with one uncertainty per curve or one for all (2029 when
calibrated so). The induction times are not: the 2 % of the check are reached two to six
times too early at 50 mmol/L. Probable cause: the width of the switch is proportional to
the delay, a choice of the law, and the calibrated width is more than half the delay, so
that the fraction rises well before the delay. The barrier, 7.8, is that of a delay taken
as inversely proportional to the rate of nucleation, coherent with the slope of
`ln t_ind` against `1 / ln(Omega)²` (6.7).

## Calibration on the induction times alone

Eight points, three parameters (`A_n`, `B_n`, `Ea_n`), the growth being fixed.

| Variant | Objective | `B_n` | `Ea_n + 3 Ea_g`, kJ/mol | `log10(A_n k_g³)` |
|---|---:|---:|---:|---:|
| B-dot, threshold 2 %, order 2 | 2.45 | 18.1 | 128.3 | -1.07 |
| Threshold 1 % | 2.45 | 18.1 | 128.3 | -1.38 |
| Threshold 5 % | 2.45 | 18.0 | 128.4 | -0.66 |
| Order 1 | 1.53 | 22.6 | 110.5 | 0.05 |
| `k_g` ten times larger | 2.45 | 18.1 | 128.3 | -1.07 |
| `Ea_g` = 40 kJ/mol | 2.45 | 18.1 | 128.3 (`Ea_n` = 8.3) | -1.07 |
| Davies equation | 2.68 | 17.9 | 131.3 | -1.83 |

- The eight induction times are reproduced within their uncertainties (objective of 1.5
  to 2.5 for 8 points and 3 parameters): the uncertainties, drawn from the spread between
  reflections, are wide.
- `k_g` ten times larger gives `A_n` a thousand times smaller and the same fit; 40 kJ/mol
  given to the growth are taken three times from the nucleation: the limit of
  identifiability, here on the induction times.
- The threshold moves `A_n` only (a factor of 5 from 1 to 5 %), not the barrier.
- At order 2 the barrier is the same on the induction times and on the curves, 18.1 and
  18.3; at order 1 it is 22.6 and 25.9. Its value goes with the order of the growth.
- A quarter of `Ea_n + 3 Ea_g`, which is the activation energy of the time to reach a
  fraction when the supersaturation does not change with temperature, is 26 to 28 kJ/mol
  at order 1 and 32 to 34 kJ/mol at order 2, against 27 kJ/mol for the apparent activation
  energy of `1 / t_ind`.

## Nucleation: orders of magnitude

`J = A_n exp(-B_n / ln(Omega)²)`. With the indices of the package at 21 degC:

| | `B_n` = 6.7 | `B_n` = 27 |
|---|---:|---:|
| `J` at 150 mmol/L over `J` at 50 mmol/L | 45 | 4.7e6 |
| `d ln J / d ln Omega` at 50 mmol/L | 8.7 | 35 |
| `d ln J / d ln Omega` at 150 mmol/L | 1.0 | 4.1 |
| `J` with B-dot over `J` with Davies, 50 mmol/L (index lower by 0.026) | 0.60 | 0.13 |
| `J` with B-dot over `J` with Davies, 150 mmol/L (index lower by 0.130) | 0.74 | 0.29 |

The sensitivity `d ln J / d ln Omega = 2 B_n / ln(Omega)³` has no dimension. `A_n` and
`B_n` are tied to the activity model they were calibrated with.

## Cost

One condition takes about 300 steps and 20 to 60 ms according to its duration; one
evaluation of the objective of the eight curves takes about 0.5 s; a calibration of three
parameters from four starts, 2 to 3 min on four threads.

## Conclusions

1. A nucleation of the classical form gives how the induction time depends on the
   supersaturation and on the temperature: calibrated on the curves, the law gives the
   eight induction times within about one standard deviation, and its barrier is the same
   whether it is calibrated on the curves or on the induction times (18.3 and 18.1).
2. A growth proportional to the surface of crystals born as nuclei does not give the
   shape of the curves: it simulates a sigmoid, the measured curves start abruptly.
3. A law with a delay gives the shape and, in the two forms tested, not the induction
   times.
4. A measurement of an amount identifies `A_n k_g³` and `Ea_n + 3 Ea_g`, not the
   nucleation and the growth separately.
5. The B-dot model stays within 0.025 of the Pitzer model of PHREEQC on the saturation
   index of gypsum in these solutions, up to an ionic strength of 0.62 mol/kg.

Physical reading, kept as a hypothesis: the authors describe a precipitation in several
steps, with precursor particles present from the mixing and gypsum formed from existing
aggregates. A diffraction signal that starts abruptly, once a solid already there becomes
crystalline, would have the measured shape. The calibrations above are coherent with
that pathway; they do not establish it.

## Limits

- The measured fraction is normalised: the amount of gypsum formed is not measured, and
  the model is normalised at the last point of each curve.
- Four supersaturations at 21 degC and one concentration in temperature.
- No seeded test and no measurement of the number or of the size of the crystals:
  nucleation and growth are not separated.
- The zero of time is known to about 15 s, which moves `B_n` by up to 2 at order 2.
- The order of 2 is that of studies made closer to equilibrium than these solutions.
- The residuals of a curve are not independent (the model is on one side of the points
  over long stretches): the objectives and the AIC rank the calibrations, they do not
  measure by how much one is better.
- The induction times and the curves come from the same measurements: the check on the
  induction times is not an independent validation.

## References

Ossorio M., Stawski T., Rodríguez-Blanco J., Sleutel M., García-Ruiz J., Benning L.,
Van Driessche A. (2017). Physicochemical and additive controls on the multistep
precipitation pathway of gypsum. *Minerals* 7(8), 140.
https://doi.org/10.3390/min7080140

Reiss A.G., Gavrieli I., Rosenberg Y.O., Reznik I.J., Luttge A., Emmanuel S., Ganor J.
(2021). Gypsum precipitation under saline conditions: thermodynamics, kinetics,
morphology, and size distribution. *Minerals* 11, 141.
https://doi.org/10.3390/min11020141

Liu S.-T., Nancollas G.H. (1970). The kinetics of crystal growth of calcium sulfate
dihydrate. *Journal of Crystal Growth* 6, 281-289 (as cited in Reiss et al., 2021).

Packter A. (1974). The precipitation of calcium sulphate dihydrate from aqueous solution.
Induction periods, crystal numbers and final size. *Journal of Crystal Growth* 21, 191-194
(as cited in Reiss et al., 2021).
