# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
import numpy as np
IMG="makinen/im-003.jpg"; CSV="makinen/f1_Co.csv"; OVERLAY="makinen/ov_f1_Co.png"; WARN=999
_kx,_bx=np.polyfit([0, 3, 6, 9, 12, 15, 18],[141.5, 223, 305.5, 387.5, 468.75, 551.25, 633.5],1); _ky,_by=np.polyfit([100, 80, 60, 40, 20, 0],[803, 887, 972, 1057, 1141, 1225],1)
X2P=lambda t:_kx*t+_bx; P2X=lambda p:(p-_bx)/_kx
AX=(lambda v:_ky*v+_by, lambda p:(p-_by)/_ky)
SERIES={}
SERIES["CC_controle_chimique"]=dict(axis=AX,unit="pct",dark=215,r=10,dec=1,pts=[(0, 2, ''), (2, 5, ''), (4, 6, ''), (7, 10.5, ''), (14, 12, ''), (17, 13.5, '')])
SERIES["BL_pH_libre"]=dict(axis=AX,unit="pct",dark=215,r=10,dec=1,pts=[(0, 3, ''), (2, 6, ''), (4, 13, ''), (7, 28, ''), (14, 38, ''), (17, 54, '')])
SERIES["BL_pH_2.0"]=dict(axis=AX,unit="pct",dark=215,r=10,dec=1,pts=[(0, 3, ''), (2, 6, ''), (4, 13.5, ''), (7, 24, ''), (14, 39, ''), (21, 55.5, '')])
SERIES["BL_pH_1.6"]=dict(axis=AX,unit="pct",dark=215,r=10,dec=1,pts=[(0, 1.5, ''), (2, 5, ''), (4, 11, ''), (7, 18, ''), (14, 28.5, ''), (21, 46.5, '')])
