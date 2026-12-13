# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
IMG="hubau/img-006.png"; CSV="hubau/hubau2020_fig4C.csv"; OVERLAY="hubau/ov_fig4C.png"; WARN=40
X2P=lambda t: 83.5+t*(699-83.5)/14; P2X=lambda p:(p-83.5)*14/(699-83.5)
fe=(lambda v: 776+(v-3000)*(990-776)/(500-3000), lambda p: 3000+(p-776)*(500-3000)/(990-776))
T=[0,0.8,1.8,2.8,6,6.8,7.8,8.8,9.8,12.8,13.8]
def S(v,f=None,tt=T): return [(t,x,(f or {}).get(t,"")) for t,x in zip(tt,v)]
SERIES={
 "Fe_KCC_42C": dict(axis=fe,unit="mg/L",dec=0,pts=S([1064,1638,1911,2043,2303,2180,2217,2033,2177,1974,1829],{0:"attribution_incertaine",1.8:"superpose"})),
 "Fe_TW48_48C":dict(axis=fe,unit="mg/L",dec=0,pts=S([945,1714,1911,1973,2003,1763,1740,1630,1599,1641,1600],{0:"attribution_incertaine",1.8:"superpose",2.8:"superpose"},tt=[0,0.8,1.8,2.8,6,7.0,7.8,8.8,9.8,12.8,13.8])),
 "Fe_N55_55C": dict(axis=fe,unit="mg/L",dec=0,pts=S([1171,1823,1911,1973,1429,1291,1331,1331,1246,1448,1390],{1.8:"superpose",2.8:"superpose"})),
}
