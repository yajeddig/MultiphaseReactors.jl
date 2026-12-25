# Verification

## Method

The speciation is verified against PHREEQC version 3 (through `phreeqpython`), run with a
database **rebuilt from the same XML export** as the one read by the package
(`tools/phreeqc/xml_to_phreeqc.py`). Both codes therefore use the same `log K(T)`
polynomials, the same ion sizes and the same Debye-Hueckel tables.

```
Thermoddem XML ──► package (Julia) ───────────────► molalities, pH, SI ──┐
      │                                                                  ├─► comparison
      └─► xml_to_phreeqc.py ──► PHREEQC database ──► PHREEQC ────────────┘
```

- Cases: `test/fixtures/phreeqc/cases.toml`. Reference results:
  `test/fixtures/phreeqc/*.toml`. Regeneration: `python tools/phreeqc/generate_fixtures.py`.
- Elements with several oxidation states are given to PHREEQC by valence state
  (`Fe(2)`, `Fe(3)`, `S(6)`, `N(-3)`), so that it does not redistribute them.
- The totals of each PHREEQC solution are given to the native engine, and all the
  molalities, activities, pH, ionic strength, water activity and saturation indices are
  compared.

## Results

45 solutions: 3 systems, 5 solutions, 3 temperatures.

| System | Ionic strength | 25 degC | 42 degC, linear | 42 degC, spline | 60 degC |
|---|---|---|---|---|---|
| Sulfuric acid, 0.001 to 1 mol/kg | up to 1.1 | 8e-10 | 3e-10 | 2e-3 | 7e-11 |
| Sodium and calcium carbonates | up to 0.45 | 2e-10 | 2e-10 | 1e-3 | 2e-11 |
| Fe-SO4 with K, Na, NH4, Ca, pH 1.5 | up to 1.0 | 2e-10 | 5e-10 | 5e-3 | 3e-11 |

Values: largest deviation on `log10 m` over all species. Saturation indices and pH
deviate by the same order of magnitude or less (4e-3 on SI and 5e-4 on pH at 42 degC with
the spline).

- With the default parameters (linear interpolation of the Debye-Hueckel table, as
  PHREEQC), the two codes agree to 1e-9 at every temperature. The tests require 1e-6.
- With the optional cubic spline, they agree at 25 and 60 degC, which are temperatures
  of the table, and differ at 42 degC by up to 5e-3 on `log10 m`. The tests bound this
  deviation by 0.01.
- Gases: the constants of the XML export refer to 1 bar and PHREEQC works in atm. The
  converter shifts the gas constants by `log10(1.01325)`, and the comparison converts
  the fugacities.

!!! warning "What this verification does not cover"
    PHREEQC and the package share the data and the model. The agreement shows that the
    solver and the implementation of the B-dot model are correct. It says nothing about
    the accuracy of the B-dot model or of the database constants in concentrated
    sulfate solutions.

## Precipitation up to equilibrium

A supersaturated calcium, sodium and sulfate solution is left to precipitate gypsum with
a fast rate law, and the final state is compared with the equilibrium computed by
PHREEQC (`EQUILIBRIUM_PHASES`) with the same data, at 25 and 42 degC
(`test/fixtures/phreeqc/gypsum_equilibrium.toml`). The amount precipitated, the calcium
left in solution and the pH agree within the 1 % criterion, and the mass of water
(gypsum takes two molecules of water) to 1e-4.

## Solid solutions

Two verifications, both at 25 degC (`test/reactor/test_solid_solution.jl`).

| Verification | Reference | Criterion | Result |
|---|---|---|---|
| Lippmann diagram of (Ba,Sr)SO4, three compositions | Analytical: solidus `ΣΠ = K_B x_B + K_C x_C` and solutus `1/ΣΠ = X_B/K_B + X_C/K_C`, with `ΣΠ = a_A (a_B + a_C)` | 1e-4 | below 1e-10 |
| Precipitation to equilibrium of (Ba,Sr)SO4 (three solutions) and of a jarosite with four end members K, Na, H3O, NH4 (two solutions) | PHREEQC, `SOLID_SOLUTIONS`, ideal | 1 % on the amount of each end member and on the totals left in solution | within the criterion; pH within 0.01 |

The constants of the end members are written explicitly in the PHREEQC input and stored
in the reference file (`test/fixtures/phreeqc/solid_solutions.toml`), so that both codes
use the same values. For the jarosite they are the value of Thermoddem for the potassium
end member and the anchored values of the others (see [Thermodynamic database](database.md)).

In a reaction step PHREEQC brings the whole solution to redox equilibrium: ferric iron
would be reduced by ammonium, and no jarosite would form. The package keeps redox
couples decoupled. The PHREEQC input therefore declares ammonium as an element without
redox, as the databases distributed with PHREEQC do (`Amm`), with the constant and the
ion size of `NH4+` in Thermoddem.

## Comparison with published leaching data

`examples/03_hubau_abiotic_leaching` compares the model with the leaching test in
acidified water of Hubau et al. (2020) at 55 degC, without inoculum, and
`examples/04_hubau_bioleaching` with four tests of the same article in which a biomass
developed, calibrated together. These are calibrations, not verifications, and the model
does not explain the first test. With an oxidation of ferrous iron tied to independent
data (activity per gene copy of the tests with nutrients, copper catalysis within a
factor of 2.2 of the literature), the acid consumed, the cobalt yield and the dissolved
iron are reproduced (root mean square deviations of 14 mmol, 2.0 % and 27 mg/L) and the
redox potential is not (47 mV; 50 to 62 mV too low in the last two weeks). Two tests of
the same article at 42 and 48 degC, calibrated with the constants of the tests at
55 degC, give one result, the activation energy of the growth of the jarosite (87 to
104 kJ/mol according to what is assumed for the sink of ferric iron), and one limit: the
iron and the acid of the first days of these tests are not reproduced.
`examples/05_makinen_pulp_density` calibrates the bioleaching of pyrite tailings of
Mäkinen et al. (2020) at 50 g/L of solid and predicts the test at 100 g/L with the same
parameters: the calibration is close (cobalt yield within 1.1 points), the prediction is
not (31 points). The calibration sits in a regime limited by the surface of the pyrite,
when the measured rate of leaching per litre is the same at both pulp densities.
Calibrated together, the two tests move the same model to a regime limited by the
oxidation capacity of a biomass that grows slowly: their yields (2 to 3.4 points), their
oxygen demand per litre and the gap of potential between them are reproduced. The
criterion written beforehand is still not met: the potential (36 and 46 mV for a limit of
30, the deviation coming from the first two days, where the model has no lag phase), the
totals of base and, by little, the final iron at 50 g/L. Calibrated alone, the test at
100 g/L returns to the first regime and misses the test at 50 g/L (22 points of cobalt):
one pulp density does not identify the regime.
`examples/07_makinen_minipilot` predicts the mini-pilot of the same article (10 L, fed
continuously with pulp at a residence time of 79 h, then run in batch) with the
parameters of example 5, without any change, against a criterion written before the
computation. The prediction fails with the set calibrated on the two pulp densities: its
biomass grows at 0.08 per day at most, the reactor is withdrawn at 0.30 per day, and the
biomass of the model is washed out (no line of the criterion met, whatever the state
assumed at day 0). The set calibrated at 100 g/L alone keeps its biomass and misses the
potential by 113 mV. The set calibrated at 50 g/L alone, which fails on the batch test
at 100 g/L, is the only one near the measurements (potential within 23 mV, cobalt of the
plateau at 20 % for 31 measured). A reactor run continuously holds its potential only
with a growth rate of the order of its dilution rate or above, and its residual ferrous
iron reads a combination of the growth rate and of the half-saturation: two constraints
that the batch tests do not give. The article gives two balances at the end of the test,
from the leachate and from the residue, 36 points apart for cobalt: no prediction can be
confirmed at the end of that test to better than this interval. What each example shows
and does not show is in its README.

## B-dot model against a Pitzer model in sulfate solutions

Solubility of gypsum at 25 degC, in mol of calcium per kg of water: the package with the
B-dot model and the Thermoddem constants, against PHREEQC with its Pitzer database
(`pitzer.dat`). The two use different models and different constants: this is a measure
of the drift of the B-dot model, not a verification.

| Medium | mol/kg | Ionic strength | Pitzer | B-dot | Deviation |
|---|---|---|---|---|---|
| Water | 0 | 0.04 | 0.01505 | 0.01520 | +1.0 % |
| Na2SO4 | 0.05 | 0.15 | 0.01050 | 0.01017 | -3.1 % |
| Na2SO4 | 0.1 | 0.26 | 0.01040 | 0.00945 | -9.1 % |
| Na2SO4 | 0.25 | 0.57 | 0.01123 | 0.00877 | -22.0 % |
| Na2SO4 | 0.5 | 1.03 | 0.01286 | 0.00837 | -34.9 % |
| Na2SO4 | 1.0 | 1.83 | 0.01555 | 0.00810 | -47.9 % |
| Na2SO4 | 1.5 | 2.54 | 0.01732 | 0.00805 | -53.5 % |
| Na2SO4 | 2.0 | 3.18 | 0.01818 | 0.00809 | -55.5 % |
| H2SO4 | 0.05 | 0.11 | 0.01488 | 0.01468 | -1.3 % |
| H2SO4 | 0.1 | 0.17 | 0.01553 | 0.01526 | -1.7 % |
| H2SO4 | 0.25 | 0.34 | 0.01707 | 0.01691 | -1.0 % |
| H2SO4 | 0.5 | 0.61 | 0.01856 | 0.01889 | +1.8 % |
| H2SO4 | 1.0 | 1.14 | 0.01933 | 0.02148 | +11.1 % |
| H2SO4 | 1.5 | 1.66 | 0.01824 | 0.02323 | +27.4 % |
| H2SO4 | 2.0 | 2.16 | 0.01618 | 0.02456 | +51.8 % |

The ionic strength is the one computed by the package. In sodium sulfate the B-dot model
misses the rise of the solubility with the salt content and is 22 % low at an ionic
strength of 0.6 mol/kg. In sulfuric acid it stays within 2 % up to 0.6 mol/kg, then
overestimates. Bioleaching solutions (0.5 to 2 mol/kg) are in the range where the
deviation is large: saturation indices of sulfate minerals computed there carry this
uncertainty.

This comparison cannot be extended to the iron-bearing solutions of the application:
`pitzer.dat` has Pitzer parameters for `Fe+2` but none for `Fe+3`.

## PHREEQC file of 2020 against the XML export of 2026

The only PHREEQC file of Thermoddem available is older than the XML export. The table
below compares their `log K` for all the species of the three test systems, including
all the minerals and gases that can be formed
(`julia --project=. tools/phreeqc/crosscheck_dat.jl`).

### Summary

| System | Species | Compared | Above 0.001 | Max 25 degC | Max 42 degC | Max 60 degC | Absent from the PHREEQC file |
|---|---|---|---|---|---|---|---|
| Sulfuric acid | 3 | 3 | 1 | 5.7e-03 | 5.7e-03 | 5.7e-03 | none |
| Carbonates | 28 | 26 | 12 | 2.0e-01 | 2.0e-01 | 2.0e-01 | Ikaite (mineral), CaCO3(am) (mineral) |
| Fe-SO4 | 78 | 78 | 2 | 5.7e-03 | 5.7e-03 | 5.7e-03 | none |

### Species above the threshold

| System | Species | Kind | log K XML 25 degC | Dev. 25 degC | Dev. 42 degC | Dev. 60 degC |
|---|---|---|---|---|---|---|
| Sulfuric acid | H2O(g) | gas | 1.500 | +0.0057 | +0.0057 | +0.0057 |
| Carbonates | Ca(HCO3)+ | aqueous | 1.008 | +0.0954 | -0.0251 | -0.1126 |
| Carbonates | CaCO3 | aqueous | -7.140 | +0.0334 | +0.0130 | -0.0269 |
| Carbonates | CO2 | aqueous | 6.367 | -0.0127 | -0.0176 | -0.0218 |
| Carbonates | CO3-2 | aqueous | -10.340 | +0.0133 | +0.0021 | +0.0050 |
| Carbonates | NaCO3- | aqueous | -9.260 | +0.2030 | +0.1971 | +0.1986 |
| Carbonates | NaHCO3 | aqueous | -0.270 | +0.0230 | +0.0218 | +0.0098 |
| Carbonates | Aragonite | mineral | 1.988 | +0.0264 | +0.0314 | +0.0359 |
| Carbonates | Calcite | mineral | 1.842 | +0.0050 | +0.0254 | +0.0712 |
| Carbonates | Monohydrocalcite | mineral | 2.606 | +0.1220 | +0.1185 | +0.1152 |
| Carbonates | Vaterite | mineral | 2.385 | +0.0416 | +0.0601 | +0.1178 |
| Carbonates | CO2(g) | gas | -7.826 | +0.0057 | +0.0057 | +0.0057 |
| Carbonates | H2O(g) | gas | 1.500 | +0.0057 | +0.0057 | +0.0057 |
| Fe-SO4 | H2O(g) | gas | 1.500 | +0.0057 | +0.0057 | +0.0057 |
| Fe-SO4 | NH3(g) | gas | 1.804 | +0.0057 | +0.0057 | +0.0057 |

- Sulfuric acid and Fe-SO4 systems: the two files are identical, gases excepted.
- All gases are shifted by 0.0057, which is `log10(1.01325)`: the reference pressure of
  the gases changed from 1 atm to 1 bar between the two exports.
- Carbonate system: 10 aqueous species and minerals were revised, by up to 0.2 log unit
  (`NaCO3-`), and two minerals are new.

This is why the reference results are computed with a database rebuilt from the XML
export, and not with the file of 2020.
