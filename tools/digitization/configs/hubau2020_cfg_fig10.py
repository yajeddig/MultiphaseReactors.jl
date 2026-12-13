# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
IMG="hubau/img-012.png"; CSV="hubau/hubau2020_fig10CD.csv"; OVERLAY="hubau/ov_fig10.png"; WARN=999
XC=lambda t: 63.5+t*(528.75-63.5)/25; XD=lambda t: 598+t*(1072-598)/25
X2P=lambda t: XD(t-100) if t>=100 else XC(t)
P2X=lambda p: ((p-598)*25/(1072-598)+100) if p>560 else (p-63.5)*25/(528.75-63.5)
co=(lambda v: 502+v*(282-502)/100, lambda p:(p-502)*100/(282-502))
fe=(lambda v: 504+v*(289-504)/2500, lambda p:(p-504)*2500/(289-504))
def Z(c0x,c0y,sc,lst,ax):
    return [(P2X(c0x+it[0]/sc), ax[1](c0y+it[1]/sc), it[2] if len(it)>2 else "") for it in lst]
def V(lst,ax,right):            # valeurs lues directement (t, v, flag)
    return [(t+(100 if right else 0), v, f+";lecture_visuelle" if f else "lecture_visuelle") for t,v,f in lst]
I="attribution_incertaine"; P="marqueur_pale"
cA=(58,330,4); cB=(290,280,4); dA=(592,320,4); dB=(825,320,4)
SERIES={
 "Co_rendement_biotique": dict(axis=co,unit="%",dec=1,pts=V([(0,23,"")],co,False)+Z(*cA,[(96,345,I),(160,318),(240,295),(312,232),(535,92),(606,78),(685,22)],co)+V([(10,79,""),(11,83,"")],co,False)+Z(*cB,[(136,105),(205,95),(280,82),(358,88),(425,70),(650,45)],co)),
 "Co_rendement_abiotique_eau_acidifiee": dict(axis=co,unit="%",dec=1,pts=Z(*cA,[(22,398),(92,350,I),(155,327),(240,312,I),(320,305),(538,310),(590,300),(665,288),(742,290),(818,285)],co)+Z(*cB,[(120,447),(208,410),(280,400),(342,380),(428,368),(652,342),(715,340),(790,338),(862,315)],co)),
 "Co_rendement_abiotique_0Km_original": dict(axis=co,unit="%",dec=1,dark=235,r=5,pts=Z(*cA,[(22,420,I),(96,365,I),(160,340,I),(245,320,I),(320,335,I),(540,335,I),(612,330,I),(688,325,I),(760,305,P),(835,245,P)],co)+Z(*cB,[(120,315,P),(205,262,P),(280,240,P),(345,215,P),(425,215,P),(650,205,P),(715,195,P),(790,175,P),(862,155,P)],co)),
 "Co_rendement_abiotique_0Km_sterilise": dict(axis=co,unit="%",dec=1,dark=235,r=5,pts=Z(*cA,[(22,440,I),(90,380,I),(160,350,I),(240,330,I),(320,330,I),(540,345,I),(612,340,I),(665,330,I),(742,330,I),(818,310,P)],co)+Z(*cB,[(120,398,P),(205,345,P),(278,295,P),(345,285,P),(425,288,P),(650,243,P),(715,250,P),(790,205,P),(862,180,P)],co)),
 "Fe_biotique": dict(axis=fe,unit="mg/L",dec=0,pts=Z(*dA,[(28,440,I),(95,210,I),(176,175),(251,390),(327,425),(548,393),(625,372),(707,348),(782,345,I),(858,345,I)],fe)+Z(*dB,[(225,343),(300,358),(380,368),(452,366),(685,377)],fe)),
 "Fe_abiotique_eau_acidifiee": dict(axis=fe,unit="mg/L",dec=0,pts=Z(*dA,[(32,265),(100,210,I),(170,165),(252,185),(338,200),(562,272),(612,285),(686,305),(765,333),(838,345)],fe)+Z(*dB,[(140,405),(232,422),(300,445),(368,442),(455,460)],fe)+V([(21,745,""),(22,725,""),(23,710,""),(24,740,"")],fe,True)),
 "Fe_abiotique_0Km_original": dict(axis=fe,unit="mg/L",dec=0,dark=235,r=5,pts=Z(*dA,[(28,420,I),(100,240,I),(165,160,I),(250,163,P),(338,135,P),(560,120,P),(612,92,P),(688,165,P),(760,340,I),(838,350,I)],fe)+Z(*dB,[(140,300,I),(230,290,P),(300,305,P),(368,297,P),(455,300,P),(685,305,P),(750,295,P),(820,268,P),(893,270,P)],fe)),
 "Fe_abiotique_0Km_sterilise": dict(axis=fe,unit="mg/L",dec=0,dark=235,r=5,pts=Z(*dA,[(32,318,I),(100,200,I),(165,158,I),(255,98,P),(338,48,P),(562,63,P),(612,32,P),(688,45,P),(765,45,P),(838,15,P)],fe)+Z(*dB,[(140,297,I),(232,287,P),(300,260,P),(368,262,P),(455,268,P),(685,262,P),(745,260,P),(820,242,P),(893,242,P)],fe)),
}
