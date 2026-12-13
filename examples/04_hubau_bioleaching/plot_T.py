# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Figure of example 4, step 4: the tests at 42 and 48 degC against Hubau et al. (2020).

Usage, after run.jl:  python examples/04_hubau_bioleaching/plot_T.py [data directory]
The data directory defaults to data/experiments/hubau2020/donnees. Requires matplotlib.
"""

import csv
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
DATA = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parents[1] / "data" / "experiments" / "hubau2020" / "donnees"
# Test of the campaign: colour, marker, label and suffix of its measured series.
TRIALS = {"KCC": ("#257de0", "o", "BRGM-KCC, 42 °C", "KCC_42C"), "TW48": ("#f47230", "s", "TW48, 48 °C", "TW48_48C")}
PANELS = [("Eh_", "Eh_mV", "Redox potential (mV, SHE)"), ("H_", "H_mol_per_kg", "Acid consumed (mol H+ per kg of ore)"),
          ("Co_", "Co_mg_L", "Dissolved cobalt (mg/L)"), ("Fe_", "Fe_mg_L", "Dissolved iron (mg/L)"),
          ("biomasse_", "cells_per_mL", "Cells per mL of liquid")]
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
# Series whose first point is the marker at the origin of the axes of Fig. 3, drawn in grey.
ORIGIN = "H_KCC_42C"

series = {}
for name in ("fig3_Eh_consommation_H.csv", "fig4B_Cu_Co.csv", "fig4C_Fe.csv", "figS2_biomasse_cellules.csv"):
    with open(DATA / name, newline="") as stream:
        for row in csv.DictReader(stream):
            if float(row["t_jour"]) > -0.5:
                series.setdefault(row["serie"], []).append((max(float(row["t_jour"]), 0.0), float(row["valeur"])))
model = {}
with open(HERE / "results_T.csv", newline="") as stream:
    for row in csv.DictReader(stream):
        model.setdefault(row.pop("trial"), []).append({key: float(value) for key, value in row.items()})

plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "text.color": INK})
figure, axes = plt.subplots(2, 3, figsize=(12.5, 7.4))
for axis, (prefix, column, label) in zip(axes.flat, PANELS):
    for trial, (color, marker, name, suffix) in TRIALS.items():
        rows = model[trial]
        days = [row["t_day"] for row in rows]
        axis.plot(days, [row[column] for row in rows], color=color, linewidth=2.0)
        if column == "Eh_mV":
            # The empirical correlation of Yue et al. (2016), for information: not calibrated.
            axis.plot(days, [row["Eh_yue_mV"] for row in rows], color=color, linewidth=1.2, linestyle=":")
        points = series[prefix + suffix]
        if prefix + suffix == ORIGIN:
            # Read at the origin of the axes of Fig. 3: not a point of this test (README.md).
            axis.plot(*points[0], marker, color=MUTED, markerfacecolor="white", markersize=5.5, markeredgewidth=1.1,
                      linestyle="none", zorder=3)
            points = points[1:]
        axis.plot(*zip(*points), marker, color=color, markerfacecolor="white", markersize=5.5, markeredgewidth=1.1,
                  linestyle="none", zorder=3)
    axis.set_title(label, fontsize=9.5, loc="left", color=INK)
    axis.set_xlim(0, 14)
    axis.set_xticks(range(0, 15, 2))
    axis.grid(True, color=GRID, linewidth=0.8)
    axis.set_axisbelow(True)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
axes.flat[4].set_yscale("log")
for axis in (axes[1][0], axes[1][1], axes[0][2]):
    axis.set_xlabel("Time after inoculation (days)")
# Last cell of the grid: the legend.
legend = axes.flat[5]
legend.axis("off")
handles = []
for color, marker, name, _ in TRIALS.values():
    handles.append(Line2D([], [], color=color, linewidth=2.0, label=name + ": model"))
    handles.append(Line2D([], [], color=color, marker=marker, markerfacecolor="white", markeredgewidth=1.1, linestyle="none",
                          label=name + ": measured (Hubau et al., 2020)"))
handles.append(Line2D([], [], color=MUTED, marker="o", markerfacecolor="white", markeredgewidth=1.1, linestyle="none",
                      label="marker at the origin of the axes of Fig. 3,\nnot used (acid at 42 °C starts at 0.47)"))
handles.append(Line2D([], [], color=MUTED, linewidth=1.2, linestyle=":",
                      label="potential by the correlation of Yue et al. (2016),\nfor information"))
legend.legend(handles=handles, loc="center left", frameon=False, fontsize=8.5)
figure.suptitle("Sotkamo secondary ore inoculated with two consortia: joint calibration of the tests at 42 and 48 °C",
                fontsize=10.5, x=0.02, ha="left")
figure.tight_layout(rect=(0, 0, 1, 0.965))
figure.savefig(HERE / "bioleaching_T.png", dpi=150)
