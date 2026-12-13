# Example 2: jarosite as a solid solution

Precipitation of a jarosite with four end members (K, Na, NH4, H3O), described as an ideal
solid solution, at 42 degC. An acid ferric sulfate solution, undersaturated at the start,
is partly neutralised with sodium hydroxide over 12 hours. The jarosite appears when its
total saturation reaches the nucleation threshold, grows after an induction time and
reaches equilibrium. The final state is compared with the equilibrium computed by
PHREEQC (`SOLID_SOLUTIONS`) with the same data.

| File | Content |
|---|---|
| `config.yaml` | Chemical system, constants of the end members, solid solution, feed |
| `run.jl` | Runs the example, prints the tables, writes `results.csv` |
| `reference.py` | PHREEQC equilibrium, writes `phreeqc_equilibrium.toml` (needs phreeqpython) |
| `plot.py` | Draws `jarosite_precipitation.png` (needs matplotlib) |

```
julia --project=. examples/02_jarosite_solid_solution/run.jl
python examples/02_jarosite_solid_solution/plot.py
```

![Precipitation of the jarosite](jarosite_precipitation.png)

## Result

| Event | Value |
|---|---|
| Appearance of the phase | 278 min, at a total saturation of 10.000 (the threshold) |
| Nucleus | 98.7 % K, 0.9 % NH4, 0.2 % Na, 0.2 % H3O |
| Final solid (5 days) | 71.0 % K, 19.4 % NH4, 8.0 % Na, 1.7 % H3O; 13.6 mmol |
| Element balance | 5e-14 |

Final state against PHREEQC (criterion of the specification: 1 %):

| Quantity | Largest deviation |
|---|---|
| Amount of each end member | 0.005 % |
| Fe, K, Na, NH4 and sulfate left in solution | 0.004 % |
| pH | below 1e-4 |

The solid first formed is almost pure potassium jarosite, the least soluble end member.
It takes up sodium and ammonium as potassium is exhausted in the solution (0.34 mmol/kg
left out of 10): part of the potassium jarosite then redissolves.

## Reproducibility of `results.csv`

The table is reproducible to the tolerance of the solver (`rtol: 1.0e-6`), not to the
last digit. Run again on another processor, the script gives a table that differs from
the versioned one in its fifth significant digit at most, and the difference depends on
the kernel of the linear algebra library that the processor selects. With the same code
and the same versions of the dependencies, only the kernel of OpenBLAS being forced
(`OPENBLAS_CORETYPE`):

| Kernel of OpenBLAS | Largest relative difference with the versioned table |
|---|---|
| Prescott (selected on a processor that OpenBLAS does not recognise) | none: the same table, digit for digit |
| Haswell, Zen (the same table for both) | 1.7e-5 |
| Sandy Bridge | 2.4e-5 |
| Skylake-X | 4.5e-5 |

The number of threads of OpenBLAS changes nothing. With the Skylake-X kernel the
appearance of the phase moves from 277.66621 to 277.6662 min and the final pH from
1.5035393 to 1.503537. The stored objectives of the calibrations of examples 3 to 5 move
in the same way: identical to 13 digits on the same kernel, different in their sixth
digit from one kernel to another. The rounding of the linear solves differs between
kernels, the step control of the solver then takes slightly different steps, and the
results stay within what its tolerance allows. The versioned table is therefore not
regenerated when a run differs at that level, and the test suite compares the run with
the PHREEQC equilibrium and with tolerances, not with the table digit for digit. The
versions of the dependencies may add differences of the same order; their share has not
been separated from that of the processor.

## What is fixed, arbitrary, not verified

| Item | Status |
|---|---|
| Aqueous speciation, B-dot model | Thermoddem, not adjusted |
| `log K(T)` of Jarosite(K) | Thermoddem, not adjusted (-10.99 at 25 degC, -12.04 at 42 degC) |
| `log K` of the Na, H3O and NH4 end members | Anchored on Jarosite(K) with the differences of Gaboreau and Vieillard (2004): +3.94, +3.83, +2.74. The raw values of Thermoddem (+6.74, -5.14, -9.78 at 25 degC) are not used |
| Temperature dependence of these three end members | That of Jarosite(K) (mode `relative_to`): their enthalpies of reaction are assumed equal. An assumption, not a measurement |
| Ideal mixing | Assumption. No Margules parameter is available for these end members |
| Rate constant, order, nucleation threshold, induction time and width | Arbitrary. They set the path and the duration, not the final state |
| Rate of an end member weighted by its mole fraction | Modelling choice, see the documentation of the reactor model. It sets the composition of the solid along the path, which no public data allows to verify |
| Initial solution, amount and duration of the neutralisation | Synthetic |

- The comparison with PHREEQC verifies the equilibrium reached and the balances. Both
  codes use the same constants, written explicitly in the PHREEQC input: it says nothing
  about the accuracy of these constants.
- In a reaction step PHREEQC equilibrates the redox state of the solution, and ferric
  iron would be reduced by ammonium. The package keeps redox decoupled; the reference
  declares ammonium as an element without redox.
- The path (appearance, induction, enrichment in sodium and ammonium) is not compared
  with any measurement.
- The ionic strength stays between 0.35 and 0.49 mol/kg, within the limit of the B-dot
  model (1 mol/kg).
