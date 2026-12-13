# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Figure of example 3: three variants of the model against Hubau et al. (2020).

Usage, after run.jl:  python examples/03_hubau_abiotic_leaching/plot.py [data directory]
The data directory defaults to data/experiments/hubau2020/donnees. Requires matplotlib.
"""

import csv
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
DATA = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parents[1] / "data" / "experiments" / "hubau2020" / "donnees"
MODELLED = "eau_acidifiee"
PANELS = [("Eh", "Eh_nernst_mV", "Redox potential (mV, SHE)"), ("H", "H_mmol", "Acid consumed (mmol H+)"),
          ("Co_rendement", "Co_yield_pct", "Cobalt yield (%)"), ("Fe", "Fe_mg_L", "Dissolved iron (mg/L)")]
# One colour and one line style per variant: the style tells them apart without the colour.
STYLES = {"copper": ("#257de0", "-", "activity of the tests with nutrients (q*) and copper catalysis: reference"),
          "fixed": ("#f47230", "--", "q* alone"),
          "free": ("#00b894", "-.", "activity per gene copy calibrated on this test")}
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"

series = {}
for name in ("fig9_abiotiques_Eh_consommation_H.csv", "fig10CD_abiotiques_Co_Fe.csv"):
    with open(DATA / name, newline="") as stream:
        for row in csv.DictReader(stream):
            series.setdefault(row["serie"], []).append((float(row["t_jour"]), float(row["valeur"])))
model = {}
with open(HERE / "results.csv", newline="") as stream:
    for row in csv.DictReader(stream):
        model.setdefault(row.pop("variant"), []).append({key: float(value) for key, value in row.items()})

plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "text.color": INK})
figure, axes = plt.subplots(2, 2, figsize=(10, 7.4), sharex=True)
handles = []
for axis, (prefix, column, label) in zip(axes.flat, PANELS):
    for variant, (color, line, name) in STYLES.items():
        rows = model[variant]
        drawn, = axis.plot([row["t_day"] for row in rows], [row[column] for row in rows], color=color, linestyle=line,
                           linewidth=2.0, label=name)
        if axis is axes.flat[0]:
            handles.append(drawn)
    points = series[prefix + "_abiotique_" + MODELLED]
    measured, = axis.plot(*zip(*points), "o", color=INK, markerfacecolor="white", markersize=5.5, markeredgewidth=1.1,
                          label="measured (Hubau et al., 2020)", zorder=3)
    if axis is axes.flat[0]:
        handles.insert(0, measured)
    axis.set_title(label, fontsize=9.5, loc="left", color=INK)
    axis.set_xlim(0, 24)
    axis.set_xticks(range(0, 25, 4))
    axis.grid(True, color=GRID, linewidth=0.8)
    axis.set_axisbelow(True)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
for axis in axes[1]:
    axis.set_xlabel("Time (days)")
figure.suptitle("Sotkamo secondary ore at 55 °C without inoculum, test in acidified water: three variants of the model",
                fontsize=10.5, x=0.02, ha="left")
figure.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.02, 0.0), ncol=2, frameon=False, fontsize=8.5)
figure.tight_layout(rect=(0, 0.075, 1, 0.965))
figure.savefig(HERE / "leaching.png", dpi=150)
