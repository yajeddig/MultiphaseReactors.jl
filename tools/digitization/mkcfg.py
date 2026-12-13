# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Génère un fichier de config run_fig à partir d'un calage linéaire et de lectures (t, v)."""
import sys, json
def write(path, img, csv, ov, xcal, ycal, series, unit, dark=200, r=10, dec=2, warn=999):
    (xp, xv), (yp, yv) = xcal, ycal
    s = f'''import numpy as np
IMG="{img}"; CSV="{csv}"; OVERLAY="{ov}"; WARN={warn}
_kx,_bx=np.polyfit({xv},{xp},1); _ky,_by=np.polyfit({yv},{yp},1)
X2P=lambda t:_kx*t+_bx; P2X=lambda p:(p-_bx)/_kx
AX=(lambda v:_ky*v+_by, lambda p:(p-_by)/_ky)
SERIES={{}}
'''
    for name, pts in series.items():
        s += f'SERIES["{name}"]=dict(axis=AX,unit="{unit}",dark={dark},r={r},dec={dec},pts={[(t, v, "") for t, v in pts]})\n'
    open(path, "w").write(s)
