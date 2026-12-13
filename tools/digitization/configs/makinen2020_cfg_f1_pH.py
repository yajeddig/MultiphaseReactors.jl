# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
import numpy as np
IMG="makinen/im-003.jpg"; CSV="makinen/f1_pH.csv"; OVERLAY="makinen/ov_f1_pH.png"; WARN=999
_kx,_bx=np.polyfit([0, 3, 6, 9, 12, 15, 18],[143.5, 222, 302.5, 382.5, 460.75, 540.75, 620.25],1); _ky,_by=np.polyfit([4, 3, 2, 1],[93.5, 241, 389, 537.5],1)
X2P=lambda t:_kx*t+_bx; P2X=lambda p:(p-_bx)/_kx
AX=(lambda v:_ky*v+_by, lambda p:(p-_by)/_ky)
SERIES={}
SERIES["CC_controle_chimique"]=dict(axis=AX,unit="pH",dark=215,r=10,dec=2,pts=[(0, 2.25, ''), (2, 3.55, ''), (4, 3.56, ''), (7, 3.29, ''), (14, 2.94, ''), (17, 2.75, '')])
SERIES["BL_pH_libre"]=dict(axis=AX,unit="pH",dark=215,r=10,dec=2,pts=[(0, 2.08, ''), (2, 2.58, ''), (4, 2.08, ''), (7, 1.52, ''), (14, 1.34, ''), (17, 1.05, '')])
SERIES["BL_pH_2.0"]=dict(axis=AX,unit="pH",dark=215,r=10,dec=2,pts=[(0, 2.0, ''), (2, 2.6, ''), (4, 1.95, ''), (7, 1.47, ''), (14, 1.17, ''), (21, 1.01, '')])
SERIES["BL_pH_1.6"]=dict(axis=AX,unit="pH",dark=215,r=10,dec=2,pts=[(0, 1.6, ''), (2, 2.55, ''), (4, 1.95, ''), (7, 1.4, ''), (14, 1.1, ''), (21, 1.0, '')])
