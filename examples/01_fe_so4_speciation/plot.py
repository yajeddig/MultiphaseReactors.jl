# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Figure of example 1: saturation indices against ionic strength, model and PHREEQC.

Usage, after run.jl:  python examples/01_fe_so4_speciation/plot.py
Requires matplotlib.
"""

import csv
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
MINERALS = ["Gypsum", "Jarosite(K)", "Jarosite(NH4)", "Jarosite(H)"]
COLORS = {"25": "#1b6ca8", "42": "#d1791a", "60": "#b3262a"}

with open(HERE / "results.csv", newline="") as stream:
    rows = list(csv.DictReader(stream))

figure, axes = plt.subplots(1, len(MINERALS), figsize=(14, 3.6), sharex=True)
for axis, mineral in zip(axes, MINERALS):
    for temperature, color in COLORS.items():
        selected = sorted((r for r in rows if "%.0f" % float(r["temperature_C"]) == temperature),
                          key=lambda r: float(r["ionic_strength"]))
        strength = [float(r["ionic_strength"]) for r in selected]
        axis.plot(strength, [float(r["SI_" + mineral]) for r in selected], "-", color=color,
                  label="model, %s °C" % temperature)
        axis.plot(strength, [float(r["SI_phreeqc_" + mineral]) for r in selected], "o",
                  color=color, markerfacecolor="none", label="PHREEQC, %s °C" % temperature)
    axis.axhline(0.0, color="0.6", linewidth=0.8)
    axis.set_xscale("log")
    axis.set_title(mineral)
    axis.set_xlabel("Ionic strength (mol/kg)")
axes[0].set_ylabel("Saturation index")
axes[-1].legend(fontsize=7, frameon=False)
figure.suptitle("Fe-SO4-H2O at pH 1.5: saturation indices, native engine (lines) and PHREEQC (circles)",
                fontsize=10)
figure.tight_layout()
figure.savefig(HERE / "saturation_indices.png", dpi=150)
