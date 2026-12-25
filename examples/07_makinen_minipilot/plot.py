# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Figure of example 7: the mini-pilot of Mäkinen et al. (2020, Fig. 4) simulated with
three sets of parameters of example 5, against the measurements.

Usage, after run.jl:  python examples/07_makinen_minipilot/plot.py [data directory]
The data directory defaults to data/experiments/makinen2020/donnees. Requires matplotlib.
"""

import csv
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
DATA = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parents[1] / "data" / "experiments" / "makinen2020" / "donnees"
# Set of parameters of example 5: colour, label.
SETS = {"joint_capacity": ("#f47230", "main set: the two pulp densities together"),
        "50": ("#257de0", "set at 50 g/L alone"),
        "100alone": ("#3a9a5b", "set at 100 g/L alone")}
# Sensitivity of the main set to the continuous feed before day 0: trial, dashes, label.
BEFORE = {"1tau": ((1, 1), "1 residence time"), "2tau": ((3, 1.5), "2 residence times"), "5tau": ((6, 2), "5 residence times")}
# Phase of the test: label, date of its middle on the axis of Fig. 4.
PHASES = [("continuous phase, residence time of 79 h", 1.0), ("batch phase", 10.5)]
# Panel: measured series, column of results.csv, title.
PANELS = [("Eh_continu", "Eh_mV", "Redox potential (mV, SHE)"), ("Co_rendement", "Co_pct", "Cobalt yield from the leachate (%)"),
          ("Ni_rendement", "Ni_pct", "Nickel yield from the leachate (%)"), ("Zn_rendement", "Zn_pct", "Zinc yield from the leachate (%)")]
INK, MUTED, GRID, PHASE = "#1f1f1f", "#6b6b6b", "#e6e6e6", "#f3f1ec"

series = {}
for name in ("fig4_mini_pilote_rendements.csv", "texte_mini_pilote.csv"):
    with open(DATA / name, newline="") as stream:
        for row in csv.DictReader(stream):
            series.setdefault(row["serie"], []).append((float(row["t_jour"]), float(row["valeur"])))
model = {}
with open(HERE / "results.csv", newline="") as stream:
    for row in csv.DictReader(stream):
        key = (row.pop("parameters"), row.pop("trial"))
        model.setdefault(key, []).append({name: float(value) for name, value in row.items()})

plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "text.color": INK})
figure, axes = plt.subplots(2, 2, figsize=(11.0, 8.0))
for axis, (measured, column, label) in zip(axes.flat, PANELS):
    axis.axvspan(-5.0, 7.0, color=PHASE, zorder=0)
    for name, (color, _) in SETS.items():
        rows = model[(name, "steady")]
        axis.plot([row["t_day"] for row in rows], [row[column] for row in rows], color=color, linewidth=2.0, zorder=2)
    for trial, (dashes, _) in BEFORE.items():
        rows = model[("joint_capacity", trial)]
        axis.plot([row["t_day"] for row in rows], [row[column] for row in rows], color=SETS["joint_capacity"][0],
                  linewidth=1.1, dashes=dashes, zorder=2)
    points = series[measured] + (series["Eh_batch_final"] if measured == "Eh_continu" else [])
    axis.plot(*zip(*points), "o", color=INK, markerfacecolor="white", markersize=5.5, markeredgewidth=1.1, linestyle="none", zorder=3)
    axis.set_title(label, fontsize=9.5, loc="left", color=INK)
    axis.set_xlim(-5.0, 14.3)
    axis.set_xticks(range(-4, 15, 2))
    if column == "Eh_mV":
        axis.set_ylim(330.0, 960.0)
        # Names of the two phases, at the top of the panel (date, fraction of the height).
        for phase, middle in PHASES:
            axis.text(middle, 0.975, phase, transform=axis.get_xaxis_transform(), fontsize=8.5, color=INK, ha="center", va="top")
    else:
        axis.set_ylim(-3.0, 105.0)
    axis.grid(True, color=GRID, linewidth=0.8)
    axis.set_axisbelow(True)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
for axis in axes[1]:
    axis.set_xlabel("Time on the axis of Fig. 4 (days)")
# Three groups in the legend, each under its title: the base case of the three sets, the
# sensitivity of the main set to the feed before day 0, the measurements and the phase.
groups = [
    ("Model, base case: fed for 10 residence times before day 0", 0.035,
     [Line2D([], [], color=color, linewidth=2.0, label=label) for color, label in SETS.values()]),
    ("Model, main set: fed for 1, 2, 5 residence times before day 0", 0.395,
     [Line2D([], [], color=SETS["joint_capacity"][0], linewidth=1.1, dashes=dashes, label=label) for dashes, label in BEFORE.values()]),
    ("Measurements and phases", 0.765,
     [Line2D([], [], color=INK, marker="o", markerfacecolor="white", markeredgewidth=1.1, linestyle="none",
             label="measured (Mäkinen et al., 2020)"),
      Patch(color=PHASE, label="continuous phase")]),
]
for title, left, handles in groups:
    figure.legend(handles=handles, title=title, loc="upper left", bbox_to_anchor=(left, 0.125), frameon=False,
                  fontsize=8.5, title_fontsize=8.5, alignment="left", handlelength=2.6)
figure.suptitle("Mini-pilot at 30 °C and 100 g/L, continuous then batch: predictions with the parameters of the 1 L reactors, unchanged",
                fontsize=10.5, x=0.02, ha="left")
figure.tight_layout(rect=(0, 0.13, 1, 0.965))
figure.savefig(HERE / "minipilot.png", dpi=150)
