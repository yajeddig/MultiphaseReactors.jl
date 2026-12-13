# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
IMG="hubau/img-008.png"; CSV="hubau/hubau2020_fig6.csv"; OVERLAY="hubau/ov_fig6.png"; WARN=400
X2P=lambda t: 86+t*(697.25-86)/10; P2X=lambda p:(p-86)*10/(697.25-86)
so4=(lambda v: 8+(v-25000)*(275.5-8)/(5000-25000), lambda p: 25000+(p-8)*(5000-25000)/(275.5-8))
T=[0.02,0.8,1.9,2.83,3.84,6.87,7.85,8.84,9.8]
def S(v,f=None,tt=T): return [(t,x,(f or {}).get(t,"")) for t,x in zip(tt,v)]
SERIES={
 "SO4_mesure_N55_55C": dict(axis=so4,unit="mg/L",dec=0,pts=S([11800,15100,16800,18050,18300,18900,18700,19650,19650])),
 "SO4_calc_0Km_plus_regulation_pH": dict(axis=so4,unit="mg/L",dec=0,r=5,pts=S([6600,10000,12500,13800,14050,14050],tt=[0.02,0.8,1.9,2.83,3.84,9.8])),
 "SO4_calc_0Km_regulation_dissolution_initiale": dict(axis=so4,unit="mg/L",dec=0,r=5,pts=S([11900,15300,17600,18950,19150,19250],{0.02:"superpose",0.8:"superpose"},tt=[0.02,0.8,1.9,2.83,3.84,9.8])),
}
