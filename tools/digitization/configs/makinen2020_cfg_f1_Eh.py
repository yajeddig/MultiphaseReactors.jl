# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
import numpy as np
IMG="makinen/im-003.jpg"; CSV="makinen/f1_Eh.csv"; OVERLAY="makinen/ov_f1_Eh.png"; WARN=999
_kx,_bx=np.polyfit([0, 3, 6, 9, 12, 15, 18, 21],[946, 1026.5, 1107.5, 1188.5, 1268.25, 1349.5, 1430.25, 1510.75],1); _ky,_by=np.polyfit([850, 750, 650, 450],[91.5, 200.5, 311.5, 532],1)
X2P=lambda t:_kx*t+_bx; P2X=lambda p:(p-_bx)/_kx
AX=(lambda v:_ky*v+_by, lambda p:(p-_by)/_ky)
SERIES={}
SERIES["CC_controle_chimique"]=dict(axis=AX,unit="mV_SHE",dark=215,r=10,dec=0,pts=[(0, 578, ''), (2, 543, ''), (4, 571, ''), (7, 570, ''), (14, 589, ''), (17, 597, '')])
SERIES["BL_pH_libre"]=dict(axis=AX,unit="mV_SHE",dark=215,r=10,dec=0,pts=[(0, 607, ''), (2, 696, ''), (4, 712, ''), (7, 713, ''), (14, 770, ''), (17, 795, '')])
SERIES["BL_pH_2.0"]=dict(axis=AX,unit="mV_SHE",dark=215,r=10,dec=0,pts=[(0, 685, ''), (2, 727, ''), (4, 719, ''), (7, 762, ''), (14, 750, ''), (21, 785, '')])
SERIES["BL_pH_1.6"]=dict(axis=AX,unit="mV_SHE",dark=215,r=10,dec=0,pts=[(0, 685, ''), (2, 662, ''), (4, 713, ''), (7, 738, ''), (14, 741, ''), (21, 785, '')])
