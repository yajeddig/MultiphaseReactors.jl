# PHREEQC tools

Tools used to verify the package against PHREEQC with the same thermodynamic data.

| File | Purpose |
|---|---|
| `xml_to_phreeqc.py` | Rebuilds a PHREEQC database file from the Thermoddem XML export |
| `generate_fixtures.py` | Runs the verification cases with PHREEQC and writes `test/fixtures/phreeqc/*.toml` |
| `generate_solid_fixtures.py` | Equilibrium with gypsum (same data) and gypsum solubility with the Pitzer database of PHREEQC |
| `crosscheck_dat.jl` | Compares the `log K` of a PHREEQC file with those of the XML export |

## Regenerating the reference results

```
pip install phreeqpython
python tools/phreeqc/generate_fixtures.py
python tools/phreeqc/generate_solid_fixtures.py
```

The cases are defined in `test/fixtures/phreeqc/cases.toml`. The PHREEQC database is
rebuilt in a temporary directory at each run and is not versioned.

## Why a rebuilt database

The PHREEQC file distributed by Thermoddem that is available
(`data/thermoddem/phreeqc/ThermoddemV1.10_SansRedoxN.dat`, export of 2020-12-15) is older
than the XML export (2026-07-10) and some constants differ. The converter writes the
constants of the XML export with all their digits, in the layout of the 2020 file, and
copies from it the `LLNL_AQUEOUS_MODEL_PARAMETERS` and `NAMED_EXPRESSIONS` blocks.

```
julia --project=. tools/phreeqc/crosscheck_dat.jl
```
