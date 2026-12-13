# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
IMG = "hubau/img-005.png"; CSV = "hubau/hubau2020_fig3.csv"; OVERLAY = "hubau/ov_fig3.png"; WARN = 8
X2P = lambda t: 67 + t * (751 - 67) / 14.0
P2X = lambda p: (p - 67) * 14.0 / (751 - 67)
mv = (lambda v: 405 + (v - 600) * (8 - 405) / 300.0, lambda p: 600 + (p - 405) * 300.0 / (8 - 405))
hp = (lambda v: 405 + v * (8 - 405) / 3.0, lambda p: (p - 405) * 3.0 / (8 - 405))
T = [0, 0.8, 1.8, 2.8, 6, 6.8, 7.8, 8.8, 9.8, 12.8, 13.8]
def S(vals, flags=None, tt=T): return [(t, v, (flags or {}).get(t, "")) for t, v in zip(tt, vals)]
SERIES = {
 "Eh_KCC_42C":  dict(axis=mv, unit="mV_SHE", pts=S([633, 660, 675, 760, 815, 820, 829, 828, 857, 880, 888], {0: "superpose"})),
 "Eh_TW48_48C": dict(axis=mv, unit="mV_SHE", pts=S([631, 638, 665, 650, 815, 832, 857, 854, 876, 879, 886], {0: "superpose", 6: "superpose"}, tt=[0, 0.8, 1.8, 2.8, 6, 7.0, 7.8, 8.8, 9.8, 12.8, 13.8])),
 "Eh_N55_55C":  dict(axis=mv, unit="mV_SHE", pts=S([615, 608, 650, 686, 750, 810, 857, 835, 833, 876, 872], {7.8: "superpose", 12.8: "superpose"})),
 "H_KCC_42C":   dict(axis=hp, unit="mol_H_per_kg", dark=215, dec=3, pts=S([0.0, 0.55, 1.17, 1.45, 1.69, 1.69, 1.69, 1.68, 1.68, 1.66, 1.68], {0: "attribution_incertaine", 0.8: "attribution_incertaine"})),
 "H_TW48_48C":  dict(axis=hp, unit="mol_H_per_kg", dark=215, dec=3, pts=S([0.45, 0.6, 1.28, 1.70, 1.94, 1.90, 1.91, 1.88, 1.90, 1.87, 1.90], {0: "attribution_incertaine", 0.8: "attribution_incertaine"})),
 "H_N55_55C":   dict(axis=hp, unit="mol_H_per_kg", dark=215, dec=3, pts=S([0.5, 0.67, 1.57, 1.98, 1.89, 1.87, 1.86, 1.86, 1.88, 1.85, 1.87], {0: "attribution_incertaine", 0.8: "attribution_incertaine"})),
}
