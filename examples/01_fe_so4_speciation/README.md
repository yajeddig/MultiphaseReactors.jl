# Example 1: Fe-SO4-H2O speciation

Speciation of an acid ferrous and ferric sulfate solution with K, Na, NH4 and Ca, and
saturation indices of gypsum and of the jarosite end members, at 25, 42 and 60 degC.
The results are compared with PHREEQC run with the same thermodynamic data.

| File | Content |
|---|---|
| `config.yaml` | Chemical system, activity model, initial solution |
| `run.jl` | Runs the example, prints the tables, writes `results.csv` |
| `plot.py` | Draws `saturation_indices.png` from `results.csv` (needs matplotlib) |

```
julia --project=. examples/01_fe_so4_speciation/run.jl
python examples/01_fe_so4_speciation/plot.py
```

![Saturation indices](saturation_indices.png)

## Result

Deviation from PHREEQC over 5 solutions per temperature, ionic strength 0.06 to
1 mol/kg (criterion of the specification: 1e-3 on `log m`, 0.01 on SI):

| Temperature | Debye-Hueckel parameters | max deviation on `log m` | max deviation on SI |
|---|---|---|---|
| 25 degC | linear or spline | 2e-10 | 3e-10 |
| 42 degC | linear, as PHREEQC | 5e-10 | 1e-9 |
| 42 degC | cubic spline (default) | 5e-3 | 4e-3 |
| 60 degC | linear or spline | 3e-11 | 5e-11 |

At 42 degC the default spline does not meet the criterion on `log m`: PHREEQC
interpolates the Debye-Hueckel parameters linearly between 25 and 60 degC. This is a
difference of parameters, not of method: with `activity_interpolation: linear` the two
codes agree to 1e-9.

## What is fixed, fitted, not verified

- Nothing is fitted: all constants come from the Thermoddem database.
- The comparison verifies the solver and the implementation of the B-dot model. It does
  not validate the B-dot model itself, which is used here up to the limit of its domain
  (about 1 mol/kg). No comparison with solubility measurements has been made yet.
- The database gives `log K = +6.74` for Na-jarosite against `-10.99` for K-jarosite
  (dissolution with 6 H+). Na-jarosite is therefore always far from saturation here
  (SI about -16). The value is the one of the database, in both its XML and PHREEQC
  files; it deserves a check against the literature before example 2.
