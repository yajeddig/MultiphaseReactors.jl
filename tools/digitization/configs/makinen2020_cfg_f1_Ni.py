# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
import numpy as np
IMG="makinen/im-003.jpg"; CSV="makinen/f1_Ni.csv"; OVERLAY="makinen/ov_f1_Ni.png"; WARN=999
_kx,_bx=np.polyfit([0, 3, 6, 9, 12, 15, 18, 21],[940.5, 1021.5, 1103.5, 1184.5, 1265, 1346.75, 1428.25, 1509.25],1); _ky,_by=np.polyfit([100, 80, 60, 40, 20, 0],[803, 887, 970.5, 1054, 1138, 1221.5],1)
X2P=lambda t:_kx*t+_bx; P2X=lambda p:(p-_bx)/_kx
AX=(lambda v:_ky*v+_by, lambda p:(p-_by)/_ky)
SERIES={}
SERIES["CC_controle_chimique"]=dict(axis=AX,unit="pct",dark=215,r=10,dec=1,pts=[(0, 9, ''), (2, 19.5, ''), (4, 27, ''), (7, 31.5, ''), (14, 39.5, ''), (17, 44.5, '')])
SERIES["BL_pH_libre"]=dict(axis=AX,unit="pct",dark=215,r=10,dec=1,pts=[(0, 10.5, ''), (2, 23.5, ''), (4, 32, ''), (7, 43, ''), (14, 55.5, ''), (17, 49.5, '')])
SERIES["BL_pH_2.0"]=dict(axis=AX,unit="pct",dark=215,r=10,dec=1,pts=[(0, 5, ''), (2, 13.5, ''), (4, 24.5, ''), (7, 36, ''), (14, 57.5, ''), (21, 68, '')])
SERIES["BL_pH_1.6"]=dict(axis=AX,unit="pct",dark=215,r=10,dec=1,pts=[(0, 5, ''), (2, 11.5, ''), (4, 19.5, ''), (7, 28.5, ''), (14, 44.5, ''), (21, 57, '')])
