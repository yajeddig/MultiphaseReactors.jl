# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
IMG="hubau/img-011.png"; CSV="hubau/hubau2020_fig9.csv"; OVERLAY="hubau/ov_fig9.png"; WARN=15
# deux panneaux : on encode le panneau dans X2P/P2X via un décalage (t>=100 => panneau droit, t-100)
XL=lambda t: 64+t*(486-64)/25; XR=lambda t: 565+t*(1070-565)/25
X2P=lambda t: XR(t-100) if t>=100 else XL(t)
P2X=lambda p: ((p-565)*25/(1070-565)+100) if p>520 else (p-64)*25/(486-64)
eh=(lambda v: 322.5+(v-600)*(84.5-322.5)/300, lambda p: 600+(p-322.5)*300/(84.5-322.5))
hp=(lambda v: 365.5+v*(91.5-365.5)/600, lambda p:(p-365.5)*600/(91.5-365.5))
def Z(c0x,c0y,sc,lst,ax,right=False):
    out=[]
    for it in lst:
        zx,zy=it[0],it[1]; f=it[2] if len(it)>2 else ""
        x=c0x+zx/sc; y=c0y+zy/sc; out.append((P2X(x),ax[1](y),f))
    return out
I="attribution_incertaine"; P="marqueur_pale"
eA=(60,90,4); eB=(270,90,4); hA=(558,100,4); hB=(790,100,3)
SERIES={
 "Eh_N55_biotique": dict(axis=eh,unit="mV_SHE",pts=Z(*eA,[(18,827,I),(85,825),(150,793),(220,500),(285,433),(487,228),(555,225),(623,185),(690,145),(757,185)],eh)+Z(*eB,[(185,92),(250,150),(323,162),(385,168),(592,162)],eh)),
 "Eh_abiotique_eau_acidifiee": dict(axis=eh,unit="mV_SHE",pts=Z(*eA,[(18,910,I),(88,965),(140,935),(220,925),(292,815),(492,813),(540,797),(605,760),(675,700),(740,640)],eh)+Z(*eB,[(108,670),(190,592),(255,592),(312,492),(390,516),(592,562),(650,535),(715,508),(782,490)],eh)),
 "Eh_abiotique_0Km_solide_original": dict(axis=eh,unit="mV_SHE",dark=235,r=5,pts=Z(*eA,[(18,745,P),(85,795,P),(140,762,P),(210,765,P),(290,890,I),(490,857,I),(545,857,I),(600,725,P),(667,632,P),(735,392,P)],eh)+Z(*eB,[(108,345,P),(190,282,I),(250,275,I),(312,240,I),(390,232,I),(592,275,I),(650,310,P),(715,245,P),(782,240,P)],eh)),
 "Eh_abiotique_0Km_solide_sterilise": dict(axis=eh,unit="mV_SHE",dark=235,r=5,pts=Z(*eA,[(18,998,I),(88,925,P),(140,890,P),(220,890,P),(290,880,I),(490,857,I),(545,855,I),(605,845,P),(675,843,P),(740,838,P)],eh)+Z(*eB,[(108,318,P),(190,283,P),(250,262,P),(312,228,P),(390,218,P),(592,268,P),(650,285,P),(715,275,P),(782,280,P)],eh)),
 "H_N55_biotique": dict(axis=hp,unit="mmol_H",pts=Z(*hA,[(28,955),(102,882),(180,735),(268,640),(345,632),(585,655),(665,645),(755,652),(828,655),(905,650)],hp)+Z(*hB,[(228,470),(287,475),(352,486),(407,488),(592,486)],hp)),
 "H_abiotique_eau_acidifiee": dict(axis=hp,unit="mmol_H",pts=Z(*hA,[(28,890),(112,802),(172,658),(268,568),(352,497),(592,458),(648,402),(735,372),(815,340),(893,312)],hp)+Z(*hB,[(158,208),(232,185),(290,168),(342,160),(410,153),(592,132),(645,120),(705,105),(762,112)],hp)),
 "H_abiotique_0Km_solide_original": dict(axis=hp,unit="mmol_H",dark=235,r=5,pts=Z(*hA,[(28,915,I),(110,830,I),(180,690,I),(262,622,I),(350,555,I),(590,520,I),(650,465,P),(730,460,P),(810,455,P),(885,462,P)],hp)+Z(*hB,[(158,350,P),(232,352,P),(290,350,P),(340,365,P),(410,350,P),(592,350,P),(645,372,P),(705,362,P),(762,358,P)],hp)),
 "H_abiotique_0Km_solide_sterilise": dict(axis=hp,unit="mmol_H",dark=235,r=5,pts=Z(*hA,[(28,1018,I),(112,840,I),(172,690,I),(262,618,I),(355,565,I),(595,522,I),(648,470,P),(735,435,P),(815,405,P),(893,397,P)],hp)+Z(*hB,[(158,316,P),(232,318,P),(290,320,P),(340,336,P),(410,328,P),(592,318,P),(645,340,P),(705,326,P),(762,322,P)],hp)),
}
