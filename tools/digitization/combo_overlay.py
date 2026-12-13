# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Superposition combinée de plusieurs configs sur une même image (échelle 1)."""
import sys, csv, importlib.util
sys.path.insert(0, sys.argv[0].rsplit("/", 1)[0])
from digitize import *
out = sys.argv[1]; cfgs = sys.argv[2:]
pal = [(220,30,30),(30,120,220),(20,160,60),(230,120,0),(150,40,200),(0,170,170)]
im = None
for cf in cfgs:
    spec = importlib.util.spec_from_file_location("c", cf); c = importlib.util.module_from_spec(spec); spec.loader.exec_module(c)
    if im is None:
        im = Image.open(c.IMG).convert("RGB"); d = ImageDraw.Draw(im)
    names = list(c.SERIES)
    for row in csv.DictReader(open(c.CSV)):
        i = names.index(row["serie"]); ax = c.SERIES[row["serie"]]["axis"]
        x, y = c.X2P(float(row["t_jour"])), ax[0](float(row["valeur"]))
        d.ellipse((x-9, y-9, x+9, y+9), outline=pal[i % 6], width=3)
im.save(out)
