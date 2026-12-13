# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
import numpy as np
IMG="makinen/im-004.jpg"; CSV="makinen/f2_Eh.csv"; OVERLAY="makinen/ov_f2_Eh.png"; WARN=999
_kx,_bx=np.polyfit([0, 3, 6, 9, 12, 15, 18, 21],[136.5, 240, 346.5, 450, 554, 659.25, 763.5, 868],1); _ky,_by=np.polyfit([900, 500],[75.5, 557],1)
X2P=lambda t:_kx*t+_bx; P2X=lambda p:(p-_bx)/_kx
AX=(lambda v:_ky*v+_by, lambda p:(p-_by)/_ky)
SERIES={}
SERIES["Eh_SL_50gL"]=dict(axis=AX,unit="mV_SHE",dark=200,r=10,dec=0,pts=[(0, 645, ''), (1, 625, ''), (2, 660, ''), (3, 755, ''), (6, 782, ''), (7, 793, ''), (8, 822, ''), (9, 818, ''), (10, 818, ''), (13, 853, ''), (14, 866, '')])
SERIES["Eh_SL_100gL"]=dict(axis=AX,unit="mV_SHE",dark=200,r=10,dec=0,pts=[(0, 620, ''), (1, 572, ''), (2, 602, ''), (3, 707, ''), (6, 726, ''), (7, 731, ''), (8, 735, ''), (9, 745, ''), (10, 773, ''), (13, 788, ''), (14, 770, ''), (17, 808, ''), (20, 793, '')])
