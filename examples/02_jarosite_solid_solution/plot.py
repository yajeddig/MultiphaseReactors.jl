# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Figure of example 2: solution, amount and composition of the jarosite against time.

Usage, after run.jl:  python examples/02_jarosite_solid_solution/plot.py
Requires matplotlib.
"""

import csv
import pathlib
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
MEMBERS = ["Jarosite(K)", "Jarosite(Na)", "Jarosite(NH4)", "Jarosite(H)"]
COLORS = dict(zip(MEMBERS, ["#1b6ca8", "#d1791a", "#3b8f4f", "#b3262a"]))
FEED_END = 12.0          # hours
HOURS = 48.0

with open(HERE / "results.csv", newline="") as stream:
    rows = [{key: float(value) for key, value in row.items()} for row in csv.DictReader(stream)]
with open(HERE / "phreeqc_equilibrium.toml", "rb") as stream:
    reference = tomllib.load(stream)
rows = [r for r in rows if r["time_min"] <= HOURS * 60]
hours = [r["time_min"] / 60 for r in rows]
appearance = next(r["time_min"] / 60 for r in rows if r["phase_mol"] > 0)
expected = dict(zip(reference["members"], reference["amounts"]))

figure, axes = plt.subplots(1, 4, figsize=(15, 3.7), sharex=True)
for axis in axes:
    axis.axvspan(0, FEED_END, color="0.93", linewidth=0)
    axis.axvline(appearance, color="0.4", linewidth=0.8, linestyle=":")
    axis.set_xlabel("Time (h)")
    axis.set_xlim(0, HOURS)

axes[0].plot(hours, [r["pH"] for r in rows], color="0.15")
axes[0].plot([HOURS], [reference["pH"]], "o", color="0.15", markerfacecolor="none", clip_on=False)
axes[0].set_ylabel("pH")
axes[0].set_title("pH")

axes[1].plot(hours, [r["total_saturation"] for r in rows], color="0.15")
axes[1].axhline(10.0, color="0.6", linewidth=0.8, linestyle="--")
axes[1].axhline(1.0, color="0.6", linewidth=0.8)
axes[1].set_yscale("log")
axes[1].set_ylabel("Total saturation")
axes[1].set_title("Total saturation of the phase")
axes[1].text(HOURS * 0.98, 11.5, "nucleation threshold", ha="right", va="bottom", fontsize=7, color="0.4")
axes[1].text(HOURS * 0.98, 1.15, "equilibrium", ha="right", va="bottom", fontsize=7, color="0.4")

for member in MEMBERS:
    axes[2].plot(hours, [1e3 * r["n_" + member] for r in rows], color=COLORS[member], label=member)
    axes[2].plot([HOURS], [1e3 * expected[member]], "o", color=COLORS[member],
                 markerfacecolor="none", clip_on=False)
    axes[3].plot(hours, [r["x_" + member] for r in rows], color=COLORS[member])
    axes[3].plot([HOURS], [expected[member] / sum(expected.values())], "o", color=COLORS[member],
                 markerfacecolor="none", clip_on=False)
axes[2].set_ylabel("Amount (mmol)")
axes[2].set_title("End members in the solid")
axes[2].legend(fontsize=7, frameon=False, loc="center right")
axes[3].set_yscale("log")
axes[3].set_ylim(1e-3, 1.5)
axes[3].set_ylabel("Mole fraction")
axes[3].set_title("Composition of the solid")

figure.suptitle("Jarosite K/Na/NH4/H3O at 42 °C: model (lines), PHREEQC equilibrium (circles); "
                "grey band: NaOH feed, dotted line: appearance of the phase", fontsize=9)
figure.tight_layout()
figure.savefig(HERE / "jarosite_precipitation.png", dpi=150)
