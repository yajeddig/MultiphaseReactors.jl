# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Figure of example 5: the tests at 50 g/L (calibrated) and 100 g/L (predicted) against
Mäkinen et al. (2020).

Usage, after run.jl:  python examples/05_makinen_pulp_density/plot.py [data directory] [fit=<name>]
The data directory defaults to data/experiments/makinen2020/donnees. With `fit=<name>`, the
figure is that of `run.jl fit=<name>` (results_<name>.csv), written to leaching_<name>.png:
the two tests calibrated together, or the test at 100 g/L calibrated alone and the test at
50 g/L predicted (names starting with `100alone`). Requires matplotlib.
"""

import csv
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
ARGUMENTS = [argument for argument in sys.argv[1:] if not argument.startswith("fit=")]
FIT = next((argument[4:] for argument in sys.argv[1:] if argument.startswith("fit=")), None)
SUFFIX = "" if FIT is None else "_" + FIT
DATA = pathlib.Path(ARGUMENTS[0]) if ARGUMENTS else HERE.parents[1] / "data" / "experiments" / "makinen2020" / "donnees"
# The test calibrated alone, if any: the other one is predicted.
ALONE = "50" if FIT is None else "100" if FIT.startswith("100alone") else None
STATUS = {name: "calibrated" if ALONE in (None, name) else "predicted" for name in ("50", "100")}
# Test: colour, marker, label.
TRIALS = {"50": ("#257de0", "o", "50 g/L, " + STATUS["50"]), "100": ("#f47230", "s", "100 g/L, " + STATUS["100"])}
TITLE = {"50": "calibration at 50 g/L, prediction at 100 g/L with the same parameters",
         "100": "calibration at 100 g/L, prediction at 50 g/L with the same parameters",
         None: "the two pulp densities calibrated together, with the same parameters"}[ALONE]
# Panel: prefix of the measured series, column of results.csv, title, upper limit of the axis.
PANELS = [("Eh_SL_", "Eh_mV", "Redox potential (mV, SHE)", 920.0), ("pH_SL_", "pH", "pH (outside the objective)", None),
          ("Co_SL_", "Co_pct", "Cobalt yield (%)", None), ("Ni_SL_", "Ni_pct", "Nickel yield (%)", None),
          ("Zn_SL_", "Zn_pct", "Zinc yield (%)", None), ("Fe_", "Fe_g_L", "Dissolved iron (g/L): first and last values quoted", None)]
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"

series = {}
for name in ("fig2_reacteurs_batch_Eh.csv", "fig2_reacteurs_batch_pH.csv", "fig3_reacteurs_batch_rendements.csv", "texte_valeurs_finales.csv"):
    with open(DATA / name, newline="") as stream:
        for row in csv.DictReader(stream):
            series.setdefault(row["serie"], []).append((float(row["t_jour"]), float(row["valeur"])))
model = {}
with open(HERE / f"results{SUFFIX}.csv", newline="") as stream:
    for row in csv.DictReader(stream):
        model.setdefault(row.pop("trial"), []).append({key: float(value) for key, value in row.items()})

plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "text.color": INK})
figure, axes = plt.subplots(2, 3, figsize=(12.5, 7.4))
for axis, (prefix, column, label, upper) in zip(axes.flat, PANELS):
    for trial, (color, marker, _) in TRIALS.items():
        rows = model[trial]
        axis.plot([row["t_day"] for row in rows], [row[column] for row in rows], color=color, linewidth=2.0)
        if prefix == "Fe_":
            points = series[f"Fe_initial_SL_{trial}gL"] + series[f"Fe_final_SL_{trial}gL"]
        else:
            points = series[f"{prefix}{trial}gL"]
        axis.plot(*zip(*points), marker, color=color, markerfacecolor="white", markersize=5.5, markeredgewidth=1.1,
                  linestyle="none", zorder=3)
    axis.set_title(label, fontsize=9.5, loc="left", color=INK)
    axis.set_xlim(-0.3, 20.3)
    axis.set_xticks(range(0, 21, 4))
    if upper is not None:
        axis.set_ylim(top=upper)       # without ferrous iron left the simulated potential leaves the scale
    axis.grid(True, color=GRID, linewidth=0.8)
    axis.set_axisbelow(True)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
for axis in axes[1]:
    axis.set_xlabel("Time after the first measurement (days)")
handles = []
for color, marker, name in TRIALS.values():
    handles.append(Line2D([], [], color=color, linewidth=2.0, label=name + ": model"))
    handles.append(Line2D([], [], color=color, marker=marker, markerfacecolor="white", markeredgewidth=1.1, linestyle="none",
                          label=name.split(",")[0] + ": measured (Mäkinen et al., 2020)"))
figure.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=8.5)
figure.suptitle("Cobalt-bearing pyrite tailings at 30 °C: " + TITLE, fontsize=10.5, x=0.02, ha="left")
figure.tight_layout(rect=(0, 0.04, 1, 0.965))
figure.savefig(HERE / f"leaching{SUFFIX}.png", dpi=150)
