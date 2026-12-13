# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
IMG="hubau/img-006.png"; CSV="hubau/hubau2020_fig4A.csv"; OVERLAY="hubau/ov_fig4A.png"; WARN=6
X2P=lambda t: 76.5+t*(683.75-76.5)/14; P2X=lambda p:(p-76.5)*14/(683.75-76.5)
zn=(lambda v: 353.8+v*(7.5-353.8)/400, lambda p:(p-353.8)*400/(7.5-353.8))
ni=(lambda v: 353.8+v*(7.5-353.8)/160, lambda p:(p-353.8)*160/(7.5-353.8))
T=[0,0.8,1.8,2.8,6,6.8,7.8,8.8,9.8,12.8,13.8]
def S(v,f=None): return [(t,x,(f or {}).get(t,"")) for t,x in zip(T,v)]
u={0:"attribution_incertaine"}
SERIES={
 "Zn_KCC_42C": dict(axis=zn,unit="mg/L",pts=S([100,170,190,232,278,287,300,289,303,302,280],u)),
 "Zn_TW48_48C":dict(axis=zn,unit="mg/L",pts=S([80,175,204,240,287,290,296,289,296,305,291],u)),
 "Zn_N55_55C": dict(axis=zn,unit="mg/L",pts=S([125,187,226,265,285,289,300,300,290,328,302],u)),
 "Ni_KCC_42C": dict(axis=ni,unit="mg/L",dark=215,pts=S([84,108,118,125,132,133,138,131,142,136,129],u)),
 "Ni_TW48_48C":dict(axis=ni,unit="mg/L",dark=215,pts=S([79,120,126,131,136,133,139,132,137,140,132],u)),
 "Ni_N55_55C": dict(axis=ni,unit="mg/L",dark=215,pts=S([91,122,128,134,135,133,139,141,133,152,139],u)),
}
