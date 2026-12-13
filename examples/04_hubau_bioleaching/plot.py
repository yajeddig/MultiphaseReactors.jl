# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Figure of example 4, step A: four tests at 55 degC against Hubau et al. (2020).

Usage, after run.jl:  python examples/04_hubau_bioleaching/plot.py [data directory]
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
# Test of the campaign: colour, label, and its measured series for each panel.
TRIALS = {
    "original": ("#1b6ca8", "0Km, original ore", {
        "Eh": "Eh_abiotique_0Km_solide_original", "H": "H_abiotique_0Km_solide_original",
        "Co": "Co_rendement_abiotique_0Km_original", "Fe": "Fe_abiotique_0Km_original",
        "biomass": "copies_abiotique_0Km_original"}),
    "autoclaved": ("#d1791a", "0Km, autoclaved ore", {
        "Eh": "Eh_abiotique_0Km_solide_sterilise", "H": "H_abiotique_0Km_solide_sterilise",
        "Co": "Co_rendement_abiotique_0Km_sterilise", "Fe": "Fe_abiotique_0Km_sterilise",
        "biomass": "copies_abiotique_0Km_sterilise"}),
    "N55": ("#2f855a", "N55, comparison test (120 L/h)", {
        "Eh": "Eh_N55_biotique", "H": "H_N55_biotique", "Co": "Co_rendement_biotique", "Fe": "Fe_biotique",
        "biomass": "copies_N55_biotique"}),
    "N55_fig3": ("#7b3fa0", "N55, test of Fig. 3 (60 L/h)", {
        "Eh": "Eh_N55_55C", "H": "H_N55_55C", "Co": "Co_N55_55C", "Fe": "Fe_N55_55C",
        "biomass": "biomasse_N55_55C"}),
}
PANELS = [("Eh", "Eh_mV", "Redox potential (mV, SHE)"), ("H", "H_mmol", "Acid consumed (mmol H+)"),
          ("Co", "Co_yield_pct", "Cobalt yield (%)"), ("Fe", "Fe_mg_L", "Dissolved iron (mg/L)"),
          ("biomass", "biomass_per_mL", "Gene copies per mL of pulp; cells per mL of liquid (Fig. 3)")]
# The acid and the cobalt of the test of Fig. 3 are measured in mol of H+ per kg of ore
# (0.21374 kg) and in mg/L (37.405 mg of cobalt in the ore, WATER kg of water).
WATER = 1.92366
CONVERSION = {("N55_fig3", "H"): 213.74, ("N55_fig3", "Co"): 100 * WATER / 37.405}

series = {}
for name in ("fig9_abiotiques_Eh_consommation_H.csv", "fig10CD_abiotiques_Co_Fe.csv", "texte_copies_de_genes.csv",
             "fig3_Eh_consommation_H.csv", "fig4B_Cu_Co.csv", "fig4C_Fe.csv", "figS2_biomasse_cellules.csv"):
    with open(DATA / name, newline="") as stream:
        for row in csv.DictReader(stream):
            series.setdefault(row["serie"], []).append((float(row["t_jour"]), float(row["valeur"])))
model = {}
with open(HERE / "results_55.csv", newline="") as stream:
    for row in csv.DictReader(stream):
        model.setdefault(row.pop("trial"), []).append({key: float(value) for key, value in row.items()})

figure, axes = plt.subplots(1, 5, figsize=(18, 3.8))
for axis, (quantity, column, label) in zip(axes, PANELS):
    for trial, (color, name, measured) in TRIALS.items():
        factor = CONVERSION.get((trial, quantity), 1.0)
        axis.plot(*zip(*[(t, factor * value) for t, value in series[measured[quantity]]]), "o", color=color,
                  markerfacecolor="none", markersize=4)
        rows = model[trial]
        axis.plot([row["t_day"] for row in rows], [row[column] for row in rows], color=color, linewidth=1.3, label=name)
    axis.set_xlabel("Time (days)")
    axis.set_ylabel(label)
    axis.set_xlim(0, 24)
axes[4].set_yscale("log")
axes[4].set_ylim(1e4, 3e10)
axes[0].legend(fontsize=6, frameon=False)
axes[4].yaxis.label.set_size(7)
figure.suptitle("Sotkamo secondary ore at 55 °C, four tests calibrated together: model (lines) "
                "against Hubau et al. (2020) (circles)", fontsize=9)
figure.tight_layout()
figure.savefig(HERE / "bioleaching_55.png", dpi=150)
