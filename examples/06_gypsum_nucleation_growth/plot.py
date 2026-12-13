# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Figure of example 6: the eight curves of crystallisation of gypsum of Ossorio et al.
(2017) and the curves of the calibrated laws.

Usage, after run.jl:  python examples/06_gypsum_nucleation_growth/plot.py [data directory]
The data directory defaults to data/experiments/ossorio2017/donnees. Writes
crystallisation.png. Requires matplotlib.
"""

import csv
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
DATA = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parents[1] / "data" / "experiments" / "ossorio2017" / "donnees"
CONDITIONS = [("50mM_4C", "50 mmol/L, 4 °C"), ("50mM_12C", "50 mmol/L, 12 °C"), ("50mM_21C", "50 mmol/L, 21 °C"),
              ("50mM_30C", "50 mmol/L, 30 °C"), ("50mM_40C", "50 mmol/L, 40 °C"), ("75mM_21C", "75 mmol/L, 21 °C"),
              ("100mM_21C", "100 mmol/L, 21 °C"), ("150mM_21C", "150 mmol/L, 21 °C")]
# Calibration of results.csv: colour, line style, label.
CALIBRATIONS = {
    "curves": ("#257de0", "-", "nucleation and growth, order 2 (main)"),
    "curves_order_1": ("#8e5bd0", "-", "nucleation and growth, order 1"),
    "empirical": ("#f47230", "--", "empirical law, constant delay"),
    "empirical_classical": ("#2a9d8f", "--", "empirical law, delay of the classical form"),
}
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"

measured = {}
with open(DATA / "alpha_curves.csv", newline="") as stream:
    for row in csv.DictReader(stream):
        measured.setdefault(row["serie"], []).append((float(row["t_jour"]), float(row["valeur"]), row["statut"]))
model = {}
with open(HERE / "results.csv", newline="") as stream:
    for row in csv.DictReader(stream):
        model.setdefault((row["calibration"], row["condition"]), []).append((float(row["t_min"]), float(row["alpha"])))

plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "text.color": INK})
figure, axes = plt.subplots(2, 4, figsize=(14.0, 6.6), sharey=True)
for axis, (condition, title) in zip(axes.flat, CONDITIONS):
    for name, (color, style, _) in CALIBRATIONS.items():
        rows = model.get((name, condition), [])
        axis.plot([t for t, _ in rows], [a for _, a in rows], color=color, linestyle=style, linewidth=1.6)
    points = measured["alpha_" + condition]
    for hidden, face in ((False, INK), (True, "white")):
        chosen = [(t, a) for t, a, status in points if (status == "partly_hidden") == hidden]
        axis.plot([t for t, _ in chosen], [a for _, a in chosen], linestyle="none", marker="o", markersize=3.2,
                  markerfacecolor=face, markeredgecolor=INK, markeredgewidth=0.7)
    axis.set_title(title, fontsize=9.5, loc="left")
    axis.set_xlim(0.0, max(t for t, _, _ in points))
    axis.set_ylim(-0.05, 1.1)
    axis.grid(color=GRID, linewidth=0.6)
    axis.set_axisbelow(True)
for axis in axes[1]:
    axis.set_xlabel("Time from the mixing (min)")
for axis in axes[:, 0]:
    axis.set_ylabel("Crystallised fraction, normalised")
handles = [Line2D([], [], color=color, linestyle=style, linewidth=1.6, label=label) for color, style, label in CALIBRATIONS.values()]
handles += [Line2D([], [], linestyle="none", marker="o", markersize=4, markerfacecolor=INK, markeredgecolor=INK,
                   label="measured (Ossorio et al., 2017, Fig. 3)"),
            Line2D([], [], linestyle="none", marker="o", markersize=4, markerfacecolor="white", markeredgecolor=INK,
                   label="measured, marker partly hidden")]
figure.legend(handles=handles, loc="lower center", ncol=3, frameon=False)
figure.suptitle("Precipitation of gypsum: one law for the eight conditions, each curve divided by its value at its last point",
                fontsize=10.5, x=0.01, ha="left")
figure.tight_layout(rect=(0, 0.07, 1, 0.96))
figure.savefig(HERE / "crystallisation.png", dpi=150)
print("crystallisation.png written")
