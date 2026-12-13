# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
import numpy as np
IMG="makinen/im-005.jpg"; CSV="makinen/f3.csv"; OVERLAY="makinen/ov_f3.png"; WARN=999
_kx,_bx=np.polyfit([3, 6, 9, 12, 15, 18],[287.52700000000004, 408.184, 528.841, 649.498, 770.155, 890.812],1); _ky,_by=np.polyfit([100, 0],[99.5, 628],1)
X2P=lambda t:_kx*t+_bx; P2X=lambda p:(p-_bx)/_kx
AX=(lambda v:_ky*v+_by, lambda p:(p-_by)/_ky)
SERIES={}
SERIES["Co_SL_50gL"]=dict(axis=AX,unit="pct",dark=200,r=9,dec=1,pts=[(0, 0, ''), (1, 4, ''), (3, 8, ''), (6, 22, ''), (10, 48, ''), (14, 79, '')])
SERIES["Co_SL_100gL"]=dict(axis=AX,unit="pct",dark=200,r=9,dec=1,pts=[(0, 0, ''), (1, 2.5, ''), (3, 5, ''), (6, 12, ''), (10, 20.5, ''), (14, 36, ''), (17, 48, ''), (20, 66.5, '')])
SERIES["Ni_SL_50gL"]=dict(axis=AX,unit="pct",dark=200,r=9,dec=1,pts=[(0, 0, ''), (1, 10.5, ''), (3, 13.5, ''), (6, 21, ''), (10, 39, ''), (14, 61, '')])
SERIES["Ni_SL_100gL"]=dict(axis=AX,unit="pct",dark=200,r=9,dec=1,pts=[(0, 0, ''), (1, 8, ''), (3, 11, ''), (6, 15.5, ''), (10, 25, ''), (14, 38.5, ''), (17, 52, ''), (20, 68.5, '')])
SERIES["Zn_SL_50gL"]=dict(axis=AX,unit="pct",dark=200,r=9,dec=1,pts=[(0, 0, ''), (1, 51, ''), (3, 87.5, ''), (6, 84, ''), (10, 94, ''), (14, 100, '')])
SERIES["Zn_SL_100gL"]=dict(axis=AX,unit="pct",dark=200,r=9,dec=1,pts=[(0, 0, ''), (1, 32.5, ''), (3, 73, ''), (6, 87.5, ''), (10, 95, ''), (14, 93, ''), (17, 95.5, ''), (20, 100, '')])
