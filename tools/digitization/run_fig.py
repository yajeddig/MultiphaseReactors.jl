# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Applique lectures visuelles + recalage sur une figure. Usage : run_fig.py config.py"""
import sys, importlib.util, json
sys.path.insert(0, sys.argv[0].rsplit("/", 1)[0])
from digitize import *
spec = importlib.util.spec_from_file_location("cfg", sys.argv[1]); cfg = importlib.util.module_from_spec(spec); spec.loader.exec_module(cfg)
img, a = load(cfg.IMG)
rows, ser_px, report = [], {}, []
for name, s in cfg.SERIES.items():
    Yv2p, Yp2v = s["axis"]
    pts = []
    for t, v, flag in s["pts"]:
        est = (cfg.X2P(t), Yv2p(v))
        (px, py), ok = refine(a, est, r=s.get("r", 6), dark=s.get("dark", 200))
        dv = Yp2v(py) - v
        if not ok or abs(px - est[0]) > 6:        # recalage refusé : on garde la lecture
            px, py = est; flag = (flag + ";" if flag else "") + "lecture_visuelle"
        pts.append((px, py))
        rows.append([name, round(cfg.P2X(px), 2), round(Yp2v(py), s.get("dec", 1)), s["unit"], flag or "ok"])
        report.append((name, t, v, round(Yp2v(py), 2)))
    ser_px[name] = pts
write_csv(cfg.CSV, rows, ["serie", "t_jour", "valeur", "unite", "statut"])
overlay(img, ser_px, cfg.OVERLAY, scale=2)
for r in report:
    if abs(r[3] - r[2]) > cfg.WARN: print("écart lecture/recalage", r)
print(len(rows), "points ->", cfg.CSV)
