# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
IMG="hubau/img-006.png"; CSV="hubau/hubau2020_fig4B.csv"; OVERLAY="hubau/ov_fig4B.png"; WARN=2
X2P=lambda t: 75.5+t*(685-75.5)/14; P2X=lambda p:(p-75.5)*14/(685-75.5)
cu=(lambda v: 740+v*(397-740)/100, lambda p:(p-740)*100/(397-740))
co=(lambda v: 740.5+v*(397-740.5)/40, lambda p:(p-740.5)*40/(397-740.5))
T=[0,0.8,1.8,2.8,6,6.8,7.8,8.8,9.8,12.8,13.8]
def S(v,f=None): return [(t,x,(f or {}).get(t,"")) for t,x in zip(T,v)]
gco={t:"attribution_incertaine" for t in T}
SERIES={
 "Cu_KCC_42C": dict(axis=cu,unit="mg/L",pts=S([26.5,41.3,47.5,50,57.5,59.7,63.8,62.4,66.6,69.8,66])),
 "Cu_TW48_48C":dict(axis=cu,unit="mg/L",pts=S([31,51.5,56.5,58,64.8,65.3,66.8,67.6,68.6,74.8,73.3])),
 "Cu_N55_55C": dict(axis=cu,unit="mg/L",pts=S([41.5,60.5,65,68.6,75.3,77.3,82.7,86,81.3,98.5,93.6])),
 "Co_KCC_42C": dict(axis=co,unit="mg/L",dark=215,dec=2,pts=S([6.2,7.6,8.2,8.4,10.8,11.6,12.4,12.5,13.4,14.6,13.6],gco)),
 "Co_TW48_48C":dict(axis=co,unit="mg/L",dark=215,dec=2,pts=S([7.5,7.8,8.5,8.6,11.0,11.8,12.8,12.8,13.0,15.0,14.0],gco)),
 "Co_N55_55C": dict(axis=co,unit="mg/L",dark=215,dec=2,pts=S([6.0,8.4,8.6,9.0,11.2,12.0,13.2,13.2,12.8,15.5,14.4])),
}
