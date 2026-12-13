# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
import numpy as np
IMG="makinen/im-004.jpg"; CSV="makinen/f2_pH.csv"; OVERLAY="makinen/ov_f2_pH.png"; WARN=999
_kx,_bx=np.polyfit([0, 3, 6, 9, 12, 15, 18, 21],[136.5, 240, 346.5, 450, 554, 659.25, 763.5, 868],1); _ky,_by=np.polyfit([3, 0],[75.5, 557],1)
X2P=lambda t:_kx*t+_bx; P2X=lambda p:(p-_bx)/_kx
AX=(lambda v:_ky*v+_by, lambda p:(p-_by)/_ky)
SERIES={}
SERIES["pH_SL_50gL"]=dict(axis=AX,unit="pH",dark=200,r=10,dec=2,pts=[(0, 1.85, ''), (1, 1.82, ''), (2, 2.03, ''), (3, 1.93, ''), (6, 1.43, ''), (7, 1.43, ''), (8, 1.48, ''), (9, 1.49, ''), (10, 1.61, ''), (13, 1.52, ''), (14, 1.32, '')])
SERIES["pH_SL_100gL"]=dict(axis=AX,unit="pH",dark=200,r=10,dec=2,pts=[(0, 1.85, ''), (1, 1.89, ''), (2, 2.04, ''), (3, 1.91, ''), (6, 1.43, ''), (7, 1.43, ''), (8, 1.59, ''), (9, 1.49, ''), (10, 1.59, ''), (13, 1.5, ''), (14, 1.25, ''), (17, 1.41, ''), (20, 1.39, '')])
