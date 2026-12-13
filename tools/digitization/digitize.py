# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG
"""Numérisation semi-automatique de courbes à marqueurs (figures raster en niveaux de gris).

Étapes : calage des axes sur les étiquettes de graduation, détection des marqueurs
(pleins ou creux, noirs ou gris), regroupement par date, suivi des séries par
continuité du trait (plein / tireté), superposition de contrôle.
"""
import numpy as np, csv
from PIL import Image, ImageDraw
from scipy import ndimage as ndi


def load(path):
    img = Image.open(path).convert("RGB")
    return img, np.array(img.convert("L")).astype(float)


def text_blocks(a, region, axis, thr=160, minlen=4):
    """Centres des blocs de texte (étiquettes) dans une région (y0,y1,x0,x1).
    axis='rows' : projette sur les lignes (étiquettes d'un axe Y) ; 'cols' : sur les colonnes (axe X)."""
    y0, y1, x0, x1 = region
    sub = a[y0:y1, x0:x1] < thr
    prof = sub.sum(axis=1 if axis == "rows" else 0)
    off = y0 if axis == "rows" else x0
    blocks, cur = [], None
    for i, v in enumerate(prof):
        if v > 0:
            cur = [i, i] if cur is None else [cur[0], i]
        elif cur is not None:
            blocks.append(cur); cur = None
    if cur is not None:
        blocks.append(cur)
    return [off + (b[0] + b[1]) / 2 for b in blocks if b[1] - b[0] + 1 >= minlen]


def merge_blocks(centers, gap):
    """Fusionne les blocs proches (chiffres d'un même nombre)."""
    out = []
    for c in sorted(centers):
        if out and c - out[-1][-1] < gap:
            out[-1].append(c)
        else:
            out.append([c])
    return [float(np.mean(g)) for g in out]


def calib(px, val):
    k, b = np.polyfit(px, val, 1)
    res = np.array(val) - (k * np.array(px) + b)
    return (lambda p: k * p + b), float(np.abs(res).max())


def detect_markers(a, bbox, excl=(), dark=200, size=(5, 15), open_k=4):
    """Détecte les marqueurs dans bbox=(y0,y1,x0,x1). Renvoie liste de dicts
    {x, y, gray: niveau du contour, hollow: bool, w, h}."""
    y0, y1, x0, x1 = bbox
    m = np.zeros_like(a, bool)
    m[y0:y1, x0:x1] = a[y0:y1, x0:x1] < dark
    for (ey0, ey1, ex0, ex1) in excl:
        m[ey0:ey1, ex0:ex1] = False
    filled = ndi.binary_fill_holes(m)
    core = ndi.binary_opening(filled, structure=np.ones((open_k, open_k)))
    lab, n = ndi.label(core)
    out = []
    for i, s in enumerate(ndi.find_objects(lab)):
        h = s[0].stop - s[0].start; w = s[1].stop - s[1].start
        if not (size[0] <= w <= size[1] and size[0] <= h <= 3 * size[1]):
            continue
        comp = lab[s] == i + 1
        cy, cx = ndi.center_of_mass(comp)
        cy += s[0].start; cx += s[1].start
        patch = a[s][comp]
        ring = a[s][comp & ~ndi.binary_erosion(comp, iterations=2)]
        centre = a[int(round(cy)) - 1:int(round(cy)) + 2, int(round(cx)) - 1:int(round(cx)) + 2].mean()
        fill = float(m[s][comp].mean())                                   # part de pixels sombres avant remplissage
        dmin = float(np.percentile(patch, 10))
        k = max(1, int(round(h / (w if w >= size[0] else size[0]))))   # marqueurs empilés
        for j in range(k):
            yy = s[0].start + (j + 0.5) * h / k if k > 1 else cy
            out.append(dict(x=cx, y=yy, gray=dmin, fill=fill,
                            hollow=bool(fill < 0.72), w=w, h=h, stacked=k))
    return out


def classify(mk, gray_split=100):
    for m in mk:
        m["cls"] = ("gray" if m["gray"] > gray_split else "black") + ("_hollow" if m["hollow"] else "_filled")
    return mk


def group_dates(mk, tol=8):
    mk = sorted(mk, key=lambda m: m["x"]); groups = []
    for m in mk:
        if groups and abs(m["x"] - groups[-1][0]["x"]) < tol:
            groups[-1].append(m)
        else:
            groups.append([m])
    return groups


def segment_continuity(a, p, q, thr, skip=6):
    """Fraction de pixels sombres le long du segment p→q (hors zones des marqueurs)."""
    n = int(np.hypot(q[0] - p[0], q[1] - p[1]))
    if n <= 2 * skip:
        return np.nan
    xs = np.linspace(p[0], q[0], n)[skip:-skip]; ys = np.linspace(p[1], q[1], n)[skip:-skip]
    vals = []
    for x, y in zip(xs, ys):
        xi, yi = int(round(x)), int(round(y))
        vals.append(a[yi - 1:yi + 2, xi].min() < thr)     # tolérance ±1 px verticale
    return float(np.mean(vals))


def track_two(a, groups_pts, thr, solid_name, dashed_name):
    """Deux séries de même marqueur : sépare trait plein / tireté par continuité.
    groups_pts : liste (par date) de listes de points (x,y). Renvoie dict nom -> liste de points."""
    series = {solid_name: [], dashed_name: []}
    prev = None
    for g in groups_pts:
        if len(g) == 1:          # marqueurs superposés : même point pour les deux
            g = [g[0], g[0]]
        g = sorted(g, key=lambda p: p[1])[:2]
        if prev is None:
            prev_assign = None
        if prev is not None:
            ps, pd = prev
            c00 = segment_continuity(a, ps, g[0], thr); c11 = segment_continuity(a, pd, g[1], thr)
            c01 = segment_continuity(a, ps, g[1], thr); c10 = segment_continuity(a, pd, g[0], thr)
            # le trait plein doit être le plus continu côté "solid"
            keep = np.nansum([c00, -c11]) >= np.nansum([c01, -c10])
            s, d = (g[0], g[1]) if keep else (g[1], g[0])
        else:
            s, d = g[0], g[1]
        series[solid_name].append(s); series[dashed_name].append(d); prev = (s, d)
    # validation globale : la série "plein" doit avoir la continuité moyenne la plus élevée
    def mean_cont(pts):
        v = [segment_continuity(a, pts[i], pts[i + 1], thr) for i in range(len(pts) - 1)]
        return np.nanmean(v) if v else np.nan
    cs, cd = mean_cont(series[solid_name]), mean_cont(series[dashed_name])
    if cs < cd:
        series = {solid_name: series[dashed_name], dashed_name: series[solid_name]}; cs, cd = cd, cs
    return series, (cs, cd)


def overlay(img, series_px, path, crop=None, scale=3, colors=None):
    im = img.crop(crop) if crop else img.copy()
    ox, oy = (crop[0], crop[1]) if crop else (0, 0)
    im = im.resize((im.width * scale, im.height * scale), Image.NEAREST)
    d = ImageDraw.Draw(im)
    pal = colors or [(220, 30, 30), (30, 120, 220), (20, 160, 60), (230, 120, 0), (150, 40, 200), (0, 170, 170)]
    for i, (name, pts) in enumerate(series_px.items()):
        c = pal[i % len(pal)]
        for (x, y) in pts:
            X, Y = (x - ox) * scale, (y - oy) * scale
            d.ellipse((X - 12, Y - 12, X + 12, Y + 12), outline=c, width=4)
        d.rectangle((10, 10 + i * 28, 34, 30 + i * 28), fill=c); d.text((40, 14 + i * 28), name, fill=(0, 0, 0))
    im.save(path)


def write_csv(path, rows, header):
    with open(path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(header); w.writerows(rows)


def grid_zoom(img, crop, scale, yline_px, xline_px, path, ylabels=None):
    """Agrandissement avec quadrillage fin pour la lecture visuelle."""
    x0, y0, x1, y1 = crop
    im = img.crop(crop).resize(((x1 - x0) * scale, (y1 - y0) * scale), Image.LANCZOS)
    d = ImageDraw.Draw(im)
    for i, yp in enumerate(yline_px):
        Y = (yp - y0) * scale
        d.line((0, Y, im.width, Y), fill=(255, 150, 150) if (ylabels and ylabels[i]) else (255, 210, 210), width=1)
        if ylabels and ylabels[i]:
            d.text((2, Y - 10), ylabels[i], fill=(200, 0, 0))
    for xp in xline_px:
        X = (xp - x0) * scale
        d.line((X, 0, X, im.height), fill=(150, 150, 255), width=1)
    im.save(path)


def refine(a, est, r=7, dark=200, hollow_ok=True):
    """Recale une estimation (x,y) en pixels sur le centre du marqueur le plus proche."""
    x, y = int(round(est[0])), int(round(est[1]))
    y0, x0 = max(0, y - r), max(0, x - r)
    w = a[y0:y + r + 1, x0:x + r + 1] < dark
    if hollow_ok:
        w = ndi.binary_fill_holes(w)
    core = ndi.binary_opening(w, structure=np.ones((3, 3)))
    lab, n = ndi.label(core)
    if n == 0:
        return est, False
    best, bd = None, 1e9
    for i in range(1, n + 1):
        cy, cx = ndi.center_of_mass(lab == i)
        dd = np.hypot(cx + x0 - est[0], cy + y0 - est[1])
        if dd < bd:
            bd, best = dd, (cx + x0, cy + y0)
    return best, bd <= r


def bar_top(a, xc, y_from, y_to, thr=120, half=2):
    """Premier pixel sombre (bord supérieur de barre) en descendant la colonne xc (±half px)."""
    xc = int(round(xc))
    for y in range(int(y_from), int(y_to)):
        if (a[y, xc - half:xc + half + 1] < thr).all():
            return y + 0.5
    return None
