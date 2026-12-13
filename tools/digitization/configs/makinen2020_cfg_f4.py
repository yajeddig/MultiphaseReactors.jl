# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
import numpy as np
IMG="makinen/im-006.jpg"; CSV="makinen/f4.csv"; OVERLAY="makinen/ov_f4.png"; WARN=999
_kx,_bx=np.polyfit([0, 14],[114, 1013],1); _ky,_by=np.polyfit([100, 0],[100, 600.5],1)
X2P=lambda t:_kx*t+_bx; P2X=lambda p:(p-_bx)/_kx
AX=(lambda v:_ky*v+_by, lambda p:(p-_by)/_ky)
SERIES={}
SERIES["Co_rendement"]=dict(axis=AX,unit="pct",dark=200,r=8,dec=1,pts=[(0, 33.8, ''), (1, 32.4, ''), (2, 33, ''), (3, 30.8, ''), (4, 30.8, ''), (6, 29.4, ''), (7, 28.6, ''), (8, 42.8, ''), (9, 56.6, ''), (10, 64, ''), (11, 71, ''), (14, 86.8, '')])
SERIES["Zn_rendement"]=dict(axis=AX,unit="pct",dark=200,r=8,dec=1,pts=[(0, 92.8, ''), (1, 94.8, ''), (2, 98.6, ''), (3, 96.6, ''), (4, 96.6, ''), (6, 96.6, ''), (7, 94.8, ''), (8, 100, ''), (9, 100, ''), (10, 100, ''), (11, 100, ''), (14, 100, '')])
SERIES["Ni_rendement"]=dict(axis=AX,unit="pct",dark=200,r=8,dec=1,pts=[(0, 28, ''), (1, 25.8, ''), (2, 28, ''), (3, 26, ''), (4, 23.6, ''), (6, 22.6, ''), (7, 28.4, ''), (8, 32.4, ''), (9, 40, ''), (10, 45.8, ''), (11, 51, ''), (14, 66.8, '')])
SERIES["Cu_rendement"]=dict(axis=AX,unit="pct",dark=200,r=8,dec=1,pts=[(0, 7.6, ''), (1, 7.6, ''), (2, 8.2, ''), (3, 7.6, ''), (4, 7.6, ''), (6, 7.6, ''), (7, 7.6, ''), (8, 27.4, ''), (9, 34.4, ''), (10, 34.4, ''), (11, 39.4, ''), (14, 43.2, '')])
SERIES["Fe_rendement"]=dict(axis=AX,unit="pct",dark=0,r=1,dec=1,pts=[(0, 42, 'trait_sans_marqueur'), (1, 42, 'trait_sans_marqueur'), (2, 44.6, 'trait_sans_marqueur'), (3, 44.6, 'trait_sans_marqueur'), (4, 42, 'trait_sans_marqueur'), (6, 42, 'trait_sans_marqueur'), (7, 42, 'trait_sans_marqueur'), (8, 59.4, 'trait_sans_marqueur'), (9, 70, 'trait_sans_marqueur'), (10, 78.8, 'trait_sans_marqueur'), (11, 81.6, 'trait_sans_marqueur'), (14, 100, 'trait_sans_marqueur')])
