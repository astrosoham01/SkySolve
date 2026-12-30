"""Builds the star catalogue, quad index and overlay data used by SkySolve.

usage: build_data.py stars | overlay | level N
"stars" must finish before any "level N"; levels are independent of each other.
"""
import csv
import glob
import gzip
import itertools
import json
import math
import os
import re
import sys

import numpy as np
from scipy.spatial import cKDTree

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from skysolve.index import LEVELS, NBIN, canonical_code, code_key  # noqa: E402

CAT = os.path.join(ROOT, "catalogs")
OUT = os.path.join(ROOT, "skysolve", "data")
D2R = math.pi / 180


def unit(ra, dec):
    ra, dec = np.asarray(ra) * D2R, np.asarray(dec) * D2R
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)


def fnum(s, default=np.nan):
    try:
        return float(s)
    except (TypeError, ValueError):
        return default


def read_hyg():
    with gzip.open(os.path.join(CAT, "misc", "hyg.csv.gz"), "rt", encoding="utf-8") as f:
        return [r for r in csv.DictReader(f) if r["proper"] != "Sol"]


def build_stars():
    files = sorted(glob.glob(os.path.join(CAT, "gaia", "z*.csv")))
    assert len(files) == 48, f"expected 48 Gaia zones, found {len(files)}"
    g = np.concatenate([np.loadtxt(f, delimiter=",", skiprows=1, ndmin=2) for f in files])
    print("gaia rows", len(g))

    # Gaia misses many naked-eye stars, so everything brighter than 7 comes from HYG.
    rows = [r for r in read_hyg() if fnum(r["mag"]) < 7]
    ra = np.array([float(r["ra"]) * 15 for r in rows])
    dec = np.array([float(r["dec"]) for r in rows])
    mag = np.array([float(r["mag"]) for r in rows])
    pmra = np.array([fnum(r["pmra"], 0) for r in rows])
    pmdec = np.array([fnum(r["pmdec"], 0) for r in rows])
    yrs = 16.0  # J2000 -> Gaia epoch 2016
    dec2 = dec + pmdec * yrs / 3.6e6
    ra2 = (ra + pmra * yrs / 3.6e6 / np.maximum(np.cos(dec * D2R), 1e-3)) % 360
    hv, gv = unit(ra2, dec2), unit(g[:, 0], g[:, 1])
    dist, _ = cKDTree(hv).query(gv, distance_upper_bound=20 / 3600 * D2R, workers=-1)
    keep = ~(np.isfinite(dist) & (g[:, 2] < 8.5))
    print("gaia dropped as HYG duplicates", int((~keep).sum()), "of", len(rows), "HYG stars")
    ra = np.concatenate([ra2, g[keep, 0]])
    dec = np.concatenate([dec2, g[keep, 1]])
    mag = np.concatenate([mag, g[keep, 2]])

    # Merge pairs closer than 8": they are one blob on the photos this app is for.
    o = np.argsort(mag, kind="stable")
    ra, dec, mag = ra[o], dec[o], mag[o]
    pairs = cKDTree(unit(ra, dec)).query_pairs(8 / 3600 * D2R, output_type="ndarray")
    drop = np.zeros(len(ra), bool)
    drop[pairs.max(1)] = True
    ra, dec, mag = ra[~drop], dec[~drop], mag[~drop]
    print("merged", int(drop.sum()), "close companions; total", len(ra))
    np.savez(os.path.join(OUT, "stars.npz"),
             ra=np.round(ra / 360 * 2**32).astype(np.uint64).clip(0, 2**32 - 1).astype(np.uint32),
             dec=np.round((dec + 90) / 180 * (2**32 - 1)).astype(np.uint32),
             mag=np.round((mag + 2) * 16).clip(0, 255).astype(np.uint8))


def cells(side):
    """Roughly equal-area sky cells: returns centres and a function mapping (ra, dec) to cell id."""
    nb = max(2, int(round(180 / side)))
    mid = -90 + (np.arange(nb) + .5) * 180 / nb
    nra = np.maximum(3, np.round(360 * np.cos(mid * D2R) / side).astype(int))
    start = np.concatenate([[0], np.cumsum(nra)])

    def cell_of(ra, dec):
        b = np.clip(((dec + 90) / 180 * nb).astype(int), 0, nb - 1)
        return start[b] + np.minimum((ra / 360 * nra[b]).astype(int), nra[b] - 1)
    band = np.repeat(np.arange(nb), nra)
    cra = (np.arange(start[-1]) - start[band] + .5) * 360 / nra[band]
    return cra, mid[band], cell_of


def build_level(k):
    from skysolve.index import load_stars
    ra, dec, mag, vec = load_stars()
    lo, per_cell = LEVELS[k]
    # Stars are stored brightest first, so a smaller index always means a brighter star.
    cra, cdec, cell_of = cells(lo)
    c = cell_of(ra, dec)
    order = np.argsort(c, kind="stable")
    cs = c[order]
    first = np.concatenate([[0], np.flatnonzero(np.diff(cs)) + 1])
    rank = np.arange(len(cs)) - np.repeat(first, np.diff(np.append(first, len(cs))))
    sel = np.sort(order[rank < 5])
    svec = vec[sel].astype(np.float64)
    tree = cKDTree(svec)
    cen = unit(cra, cdec)
    K = 10
    combos = np.array(list(itertools.combinations(range(K), 4)))
    combos = combos[np.argsort(combos.sum(1), kind="stable")]  # brightest combinations first
    lo_c, hi_c = 2 * math.sin(lo * D2R / 2), 2 * math.sin(lo * D2R)
    pair = list(itertools.combinations(range(4), 2))
    out = []
    for s in range(0, len(cen), 20000):
        cc = cen[s:s + 20000]
        _, idx = tree.query(cc, k=24, distance_upper_bound=2 * math.sin(lo * D2R / 2), workers=2)
        idx = np.sort(idx, 1)[:, :K]                       # brightest K within the radius
        ok = idx < len(sel)
        p = np.concatenate([svec, [[9., 9., 9.]]])[idx]    # (B, K, 3)
        dd = np.linalg.norm(p[:, :, None] - p[:, None], axis=-1).astype(np.float32)
        D = np.stack([dd[:, combos[:, i], combos[:, j]] for i, j in pair], -1)
        good = ok[:, combos].all(-1)
        mx = D.max(-1)
        good &= (mx >= lo_c) & (mx < hi_c) & (D.min(-1) > 0.08 * mx)
        am = D.argmax(-1)
        P = np.array(pair)
        # the other two stars must lie inside the circle whose diameter is the widest pair
        opp = np.array([[x for x in range(4) if x not in q] for q in pair])
        PI = {tuple(sorted(q)): n for n, q in enumerate(pair)}
        tbl = np.array([[[PI[tuple(sorted((P[n, 0], o)))], PI[tuple(sorted((P[n, 1], o)))]]
                         for o in opp[n]] for n in range(6)])
        t = tbl[am]
        D2 = D * D
        B, C = np.indices(am.shape)
        for q in range(2):
            good &= D2[B, C, t[..., q, 0]] + D2[B, C, t[..., q, 1]] <= mx * mx
        good &= np.cumsum(good, 1) <= per_cell
        b, ci = np.nonzero(good)
        q = idx[b[:, None], combos[ci]]
        a = am[b, ci]
        r = np.arange(len(q))
        out.append(sel[np.stack([q[r, P[a, 0]], q[r, P[a, 1]], q[r, opp[a, 0]], q[r, opp[a, 1]]], -1)])
    quads = np.concatenate(out)
    _, u = np.unique(np.sort(quads, 1), axis=0, return_index=True)
    quads = quads[u]
    code, quads = canonical_code(vec, quads)
    key = code_key(code)
    o = np.argsort(key, kind="stable")
    np.savez_compressed(os.path.join(OUT, f"level{k}.npz"), quads=quads[o].astype(np.uint32),
                        counts=np.bincount(key, minlength=NBIN**4).astype(np.uint16))
    print(f"level {k}: {lo:g}-{2*lo:g} deg, {len(sel)} stars, {len(quads)} quads", flush=True)


TYPES = {"*Ass": "Stellar association", "OCl": "Open cluster", "GCl": "Globular cluster",
         "Cl+N": "Cluster with nebula", "G": "Galaxy", "GPair": "Galaxy pair", "GTrpl": "Galaxy triplet",
         "GGroup": "Galaxy group", "PN": "Planetary nebula", "HII": "Emission nebula", "DrkN": "Dark nebula",
         "EmN": "Emission nebula", "Neb": "Nebula", "RfN": "Reflection nebula", "SNR": "Supernova remnant"}


def sexa(s):
    sign = -1 if s.strip().startswith("-") else 1
    h, m, x = s.strip().lstrip("+-").split(":")
    return sign * (float(h) + float(m) / 60 + float(x) / 3600)


# Where the catalogue's first nickname is not the one people use, or it has none.
NICKNAMES = {"M 11": "Wild Duck Cluster", "M 17": "Omega Nebula", "M 24": "Sagittarius Star Cloud", "M 33": "Triangulum Galaxy",
             "M 42": "Orion Nebula", "M 43": "De Mairan's Nebula", "M 44": "Beehive Cluster", "M 74": "Phantom Galaxy",
             "M 76": "Little Dumbbell Nebula", "M 101": "Pinwheel Galaxy", "M 99": "Coma Pinwheel", "M 13": "Hercules Cluster",
             "NGC 253": "Sculptor Galaxy", "NGC 2070": "Tarantula Nebula", "NGC 4755": "Jewel Box", "NGC 6302": "Butterfly Nebula",
             "NGC 6960": "Western Veil Nebula", "NGC 6992": "Eastern Veil Nebula", "Collinder 399": "Coathanger",
             "NGC 4567": "Butterfly Galaxies", "NGC 5139": "Omega Centauri", "NGC 104": "47 Tucanae"}
GREEK = dict(zip("Alp Bet Gam Del Eps Zet Eta The Iot Kap Lam Mu Nu Xi Omi Pi Rho Sig Tau Ups Phi Chi Psi Ome".split(),
                 "αβγδεζηθικλμνξοπρστυφχψω"))


def bayer(s):
    """'35Iot1Sco' -> 'ι¹ Sco', '61 Cyg' stays as it is."""
    m = re.match(r"^\s*(\d*)\s*([A-Z][a-z]{1,2})?\s*-?(\d?)\s*([A-Z][A-Za-z]{2})\s*$", s)
    if not m:
        return s.strip()
    num, letter, sup, con = m.groups()
    if letter in GREEK:
        return GREEK[letter] + ("¹²³⁴⁵⁶⁷⁸⁹"[int(sup) - 1] if sup and sup != "0" else "") + " " + con
    return f"{num} {con}" if num else s.strip()


def build_overlay():
    dso = []
    for name in ("NGC.csv", "addendum.csv"):
        with open(os.path.join(CAT, "misc", name), encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter=";"):
                if not r["RA"] or r["Type"] in ("Dup", "NonEx") or r["Type"] not in TYPES and not r["M"]:
                    continue
                n = r["Name"]
                for pre in ("NGC", "IC"):
                    if n.startswith(pre):
                        n = pre + " " + n[len(pre):].lstrip("0")
                for pre, nice in (("Cl", "Collinder "), ("Mel", "Mel "), ("C", "Caldwell "), ("B", "Barnard ")):
                    if n.startswith(pre) and n[len(pre):].isdigit():
                        n = nice + n[len(pre):].lstrip("0")
                        break
                m = int(r["M"]) if r["M"] else 0
                mag, blue = fnum(r["V-Mag"]), fnum(r["B-Mag"])
                # Galaxies are never much fainter in V than in B; where OpenNGC says so, its V value is wrong.
                if mag != mag or (r["Type"] == "G" and mag > blue + 1):
                    mag = blue
                common = r["Common names"].split(",")[0].strip()
                num = lambda x: None if x != x else round(x, 2)  # noqa: E731
                dso.append([f"M {m}" if m else n, n, TYPES.get(r["Type"], "Star group"),
                            round(sexa(r["RA"]) * 15, 5), round(sexa(r["Dec"]), 5),
                            num(fnum(r["MajAx"])), num(fnum(r["MinAx"])), num(fnum(r["PosAng"])), num(mag),
                            NICKNAMES.get(f"M {m}" if m else n, common[:1].upper() + common[1:]), r["Const"]])
    print("deep-sky objects", len(dso), "| Messier", len({d[0] for d in dso if d[0].startswith("M ")}),
          "| unused nicknames", set(NICKNAMES) - {d[0] for d in dso})

    def load(n):
        with open(os.path.join(CAT, "misc", n), encoding="utf-8") as f:
            return json.load(f)["features"]
    names = {f["id"]: f["properties"]["name"] for f in load("constellations.json")}
    lines = {f["id"]: f["geometry"]["coordinates"] for f in load("lines.json")}
    bounds = []
    for f in load("bounds.json"):
        g = f["geometry"]
        for poly in ([g["coordinates"]] if g["type"] == "Polygon" else g["coordinates"]):
            bounds.append([f["id"], poly[0]])
    stars = []
    for r in read_hyg():
        m = fnum(r["mag"])
        label = r["proper"]
        if label or (m < 5.5 and r["bf"]):
            stars.append([label or bayer(r["bf"]), round(float(r["ra"]) * 15, 5), round(float(r["dec"]), 5), m,
                          r["con"], r["spect"], bool(label)])
    stars.sort(key=lambda s: s[3])
    print("constellations", len(names), len(lines), "borders", len(bounds), "| named stars", len(stars))
    with open(os.path.join(OUT, "overlay.json"), "w", encoding="utf-8") as f:
        json.dump({"dso": dso, "names": names, "lines": lines, "bounds": bounds, "stars": stars}, f,
                  ensure_ascii=False, separators=(",", ":"))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    cmd = sys.argv[1]
    if cmd == "stars":
        build_stars()
    elif cmd == "overlay":
        build_overlay()
    else:
        build_level(int(sys.argv[2]))
