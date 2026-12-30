"""Works out what is in a solved picture and draws it (used by both the window and saved pictures)."""
import json
import math

import numpy as np
from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QPainterPath, QPen

from .index import data_path, radec_to_vec, vec_to_radec

KIND_COLOR = {"Galaxy": "#F2B45C", "Nebula": "#F08A9B", "Cluster": "#8FD694", "Dark": "#B9A7D9"}
LINE, BORDER, STAR, GRID = "#7DB7F0", "#5C6B80", "#E8EEF6", "#4E8C86"


def kind_of(t):
    if "alaxy" in t:
        return "Galaxy"
    if "Dark" in t:
        return "Dark"
    if "ebula" in t or "remnant" in t:
        return "Nebula"
    return "Cluster"


def _arc(ra, dec, step=1.0):
    """Subdivides a path given in degrees along great circles."""
    v = radec_to_vec(np.array(ra, float), np.array(dec, float))
    out = [v[:1]]
    for a, b in zip(v[:-1], v[1:]):
        n = max(1, int(math.degrees(math.acos(max(-1, min(1, float(a @ b))))) / step))
        t = np.arange(1, n + 1)[:, None] / n
        p = a * (1 - t) + b * t
        out.append(p / np.linalg.norm(p, axis=1, keepdims=True))
    return np.concatenate(out)


def _to_1875():
    """Rotation from J2000 to the 1875 equator, on which constellation borders run along RA and Dec lines."""
    t = -1.25
    z0, z, th = (math.radians(x / 3600) for x in ((2306.2181 + .30188 * t) * t, (2306.2181 + 1.09468 * t) * t,
                                                  (2004.3109 - .42665 * t) * t))

    def rz(a):
        return np.array([[math.cos(a), math.sin(a), 0], [-math.sin(a), math.cos(a), 0], [0, 0, 1]])
    ry = np.array([[math.cos(th), 0, -math.sin(th)], [0, 1, 0], [math.sin(th), 0, math.cos(th)]])
    return rz(-z) @ ry @ rz(-z0)


def _border(pts, P):
    """Subdivides a border along lines of constant 1875 right ascension and declination."""
    ra, dec = vec_to_radec(radec_to_vec(*np.array(pts, float).T) @ P.T)
    out = []
    for i in range(len(ra) - 1):
        d = (ra[i + 1] - ra[i] + 180) % 360 - 180
        n = max(1, int(max(abs(d), abs(dec[i + 1] - dec[i]))))
        t = np.arange(n) / n
        out.append(radec_to_vec(ra[i] + d * t, dec[i] + (dec[i + 1] - dec[i]) * t))
    out.append(out[0][:1])
    return np.concatenate(out) @ P


class Sky:
    """Catalogue of things that can be labelled."""

    def __init__(self):
        with open(data_path("overlay.json"), encoding="utf-8") as f:
            d = json.load(f)
        self.names = d["names"]
        self.lines = {k: [_arc(*zip(*seg)) for seg in v] for k, v in d["lines"].items()}
        P = _to_1875()
        self.bounds = [(k, _border(p + p[:1], P)) for k, p in d["bounds"]]
        self.dso = d["dso"]
        self.dso_vec = radec_to_vec(np.array([x[3] for x in self.dso]), np.array([x[4] for x in self.dso]))
        self.stars = d["stars"]
        self.star_vec = radec_to_vec(np.array([x[1] for x in self.stars]), np.array([x[2] for x in self.stars]))

    def constellation_at(self, v):
        """Name of the constellation whose border surrounds direction v."""
        e = np.cross([0, 0, 1.0], v)
        e = e / np.linalg.norm(e) if np.linalg.norm(e) > 1e-6 else np.array([1.0, 0, 0])
        n = np.cross(v, e)
        best = None
        for k, p in self.bounds:
            a = np.unwrap(np.arctan2(p @ n, p @ e))
            if abs(a[-1] - a[0]) > 5 and (p @ v).mean() > 0:
                far = float((p @ v).mean())
                if best is None or far > best[0]:
                    best = (far, k)
        return self.names[best[1]] if best else ""


def _runs(cam, vec, pad):
    """Projects a sky path and splits it where it leaves the picture."""
    xy, ok = cam.project(vec)
    ok &= cam.inside(xy, pad)
    out, i = [], 0
    while i < len(ok):
        if ok[i]:
            j = i
            while j + 1 < len(ok) and ok[j + 1] and np.hypot(*(xy[j + 1] - xy[j])) < cam.hd * .6:
                j += 1
            if j > i:
                out.append(xy[i:j + 1])
            i = j + 1
        else:
            i += 1
    return out


class Overlay:
    """Everything in one solved picture, in picture coordinates."""

    def __init__(self, sky, cam, info):
        self.cam, self.info = cam, info
        axis = cam.R[2]
        cosr = math.cos(min(math.pi, cam.radius() * 1.05))
        self.lines, self.borders, self.con_labels = [], [], []
        pad = .02 * cam.hd
        for k, segs in sky.lines.items():
            runs = [r for s in segs for r in _runs(cam, s, pad)]
            if runs:
                self.lines.append((k, runs))
                pts = np.concatenate(runs)
                inside = pts[cam.inside(pts)]
                if len(inside) >= 2:
                    full = sum(len(s) for s in segs)
                    self.con_labels.append((sky.names[k], *inside.mean(0), min(1.0, len(pts) / full)))
        for _, p in sky.bounds:
            self.borders += _runs(cam, p, pad)
        # cropped pictures have their lens axis off-centre, so ask about the middle of the picture itself
        self.centre = sky.constellation_at(cam.unproject(np.array([cam.w / 2 - .5, cam.h / 2 - .5])))
        self.con_labels.sort(key=lambda c: (c[0] != self.centre, -c[3]))
        self.constellations = [(c[0], c[3], c[1], c[2]) for c in self.con_labels]
        if self.centre and self.centre not in [c[0] for c in self.constellations]:
            self.constellations.insert(0, (self.centre, 0.0, cam.w / 2, cam.h / 2))

        self.dsos = []
        near = np.flatnonzero(sky.dso_vec @ axis > cosr)
        xy, ok = cam.project(sky.dso_vec[near])
        ok &= cam.inside(xy)
        for i, p in zip(near[ok], xy[ok]):
            name, cat, typ, ra, dec, maj, mnr, pa, mag, common, con = sky.dso[i]
            ppd = self._scale_at(sky.dso_vec[i])
            a = (maj or 0) / 60 * ppd / 2
            b = (mnr or maj or 0) / 60 * ppd / 2
            ang = self._angle(sky.dso_vec[i], pa or 0.0)
            # prominence: brighter, larger and better-known things first
            rank = (mag if mag is not None else (13 - 2.2 * math.log10(max(maj or 1, 1) + 1))) \
                - (4 if name.startswith("M ") else 0) - (2 if common else 0)
            self.dsos.append(dict(name=name, cat=cat, type=typ, kind=kind_of(typ), ra=ra, dec=dec, maj=maj, min=mnr,
                                  mag=mag, common=common, con=sky.names.get(con[:3], con), x=float(p[0]), y=float(p[1]),
                                  a=a, b=b, ang=ang, rank=rank))
        self.dsos.sort(key=lambda d: d["rank"])

        self.stars = []
        xy, ok = cam.project(sky.star_vec)
        ok &= cam.inside(xy) & (sky.star_vec @ axis > cosr)
        for i in np.flatnonzero(ok):
            n, ra, dec, mag, con, spec, proper = sky.stars[i]
            self.stars.append(dict(name=n, ra=ra, dec=dec, mag=mag, con=sky.names.get(con, con), spec=spec, proper=proper,
                                   x=float(xy[i, 0]), y=float(xy[i, 1])))
        self.grid = self._grid()

    def _scale_at(self, v):
        """Pixels per degree around direction v."""
        e = np.cross([0, 0, 1.0], v)
        e /= max(np.linalg.norm(e), 1e-9)
        s = math.radians(.02)
        p = self.cam.project(np.stack([v, v + s * e, v + s * np.cross(v, e)]))[0]
        return (np.hypot(*(p[1] - p[0])) + np.hypot(*(p[2] - p[0]))) / 2 / .02

    def _angle(self, v, pa):
        """Direction on the picture (degrees) of position angle pa."""
        e = np.cross([0, 0, 1.0], v)
        e /= max(np.linalg.norm(e), 1e-9)
        n = np.cross(v, e)
        t = math.radians(pa)
        p = self.cam.project(np.stack([v, v + 3e-4 * (math.cos(t) * n + math.sin(t) * e)]))[0]
        return math.degrees(math.atan2(p[1, 1] - p[0, 1], p[1, 0] - p[0, 0]))

    def _grid(self):
        cam = self.cam
        fov = math.hypot(self.info["width"], self.info["height"])
        step = next((s for s in (.1, .25, .5, 1, 2, 5, 10, 15) if fov / s < 9), 30)
        ra0, dec0 = self.info["ra"], self.info["dec"]
        r = math.degrees(cam.radius()) * 1.05
        lo, hi = max(-90, dec0 - r), min(90, dec0 + r)
        pole = lo <= -89 or hi >= 89
        half = 180 if pole else min(180, math.degrees(math.asin(min(1, math.sin(math.radians(min(r, 90)))
                                                                / max(math.cos(math.radians(dec0)), 1e-6)))) + 1)
        ras = step / max(math.cos(math.radians(min(abs(dec0), 80))), .1)
        ras = next(s for s in (.1, .25, .5, 1, 2.5, 5, 7.5, 15, 30, 45) if s >= min(ras, 45))
        out = []
        for d in np.arange(math.ceil(lo / step) * step, hi + 1e-6, step):
            if abs(d) < 89.99:
                a = np.linspace(ra0 - half, ra0 + half, 240)
                out += [(f"{d:+.4g}\u00b0", x) for x in _runs(cam, radec_to_vec(a, np.full(240, d)), 0)[:1]]
        for a in np.arange(math.ceil((ra0 - half) / ras) * ras, ra0 + half - 1e-6, ras):
            d = np.linspace(lo, min(hi, 89.9), 200)
            h = (a % 360) / 15
            m = round((h % 1) * 60, 1)
            lab = f"{int(h)}h" + (f"{m:g}m" if m else "")
            out += [(lab, x) for x in _runs(cam, radec_to_vec(np.full(200, a), d), 0)[:1]]
        return out


def visible_dsos(ov, field, detail):
    """Objects worth drawing when `field` degrees span the view; detail shifts the faint limit in magnitudes."""
    lim = 16.3 - 6.5 * math.log10(max(field, .5)) + detail
    out = []
    for d in ov.dsos:
        messier = d["name"].startswith("M ")
        if d["mag"] is None:
            show = (d["maj"] or 0) / 60 > field * (.012 if d["common"] else .03) * 10 ** (-detail / 5)
        else:
            show = d["mag"] <= lim + (4 if messier else 1.2 if d["common"] else 0)
        if show:
            out.append(d)
    return out


def draw(p, ov, scale, ox, oy, view, unit, layers, detail=0.0, selected=None):
    """Paints the overlay. Picture point (x, y) lands at (x*scale+ox, y*scale+oy); unit is the size of one UI pixel."""
    pts = lambda run: [QPointF(x * scale + ox, y * scale + oy) for x, y in run]  # noqa: E731
    taken = []
    p.setClipRect(view)

    def pen(color, width, alpha=255, style=Qt.SolidLine):
        c = QColor(color)
        c.setAlpha(alpha)
        q = QPen(c, width * unit, style)
        q.setCapStyle(Qt.RoundCap)
        q.setJoinStyle(Qt.RoundJoin)
        return q

    def text(s, x, y, color, size, bold=False, anchor="r", force=False, alpha=255, spacing=0):
        f = QFont("Segoe UI")
        f.setPixelSize(max(1, round(size * unit)))
        f.setWeight(QFont.DemiBold if bold else QFont.Normal)
        if spacing:
            f.setLetterSpacing(QFont.PercentageSpacing, 100 + spacing)
        fm = QFontMetricsF(f)
        w, h = fm.horizontalAdvance(s), fm.height()
        spots = {"c": [(x - w / 2, y - h / 2)], "r": [(x, y - h / 2), (x - w - 0, y - h / 2 - 1.1 * h), (x, y + .5 * h)]}[anchor]
        for sx, sy in spots:
            r = QRectF(sx, sy, w, h)
            if not view.contains(r):
                continue
            if force or not any(r.intersects(t) for t in taken):
                break
        else:
            return False
        taken.append(r)
        path = QPainterPath()
        path.addText(QPointF(r.x(), r.y() + fm.ascent()), f, s)
        p.setPen(QPen(QColor(6, 9, 14, 210), 3.2 * unit, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
        p.setBrush(Qt.NoBrush)
        p.drawPath(path)
        c = QColor(color)
        c.setAlpha(alpha)
        p.fillPath(path, c)
        return True

    p.setBrush(Qt.NoBrush)
    if layers.get("grid"):
        p.setPen(pen(GRID, 1, 150))
        for _, run in ov.grid:
            p.drawPolyline(pts(run))
    if layers.get("borders"):
        p.setPen(pen(BORDER, 1.2, 190, Qt.DashLine))
        for run in ov.borders:
            p.drawPolyline(pts(run))
    if layers.get("lines"):
        p.setPen(pen(LINE, 1.6, 200))
        for _, runs in ov.lines:
            for run in runs:
                p.drawPolyline(pts(run))

    field = math.hypot(view.width(), view.height()) / scale / (math.hypot(ov.cam.w, ov.cam.h) or 1) \
        * math.hypot(ov.info["width"], ov.info["height"])
    shown = visible_dsos(ov, field, detail) if layers.get("dso") else []
    if selected and selected not in shown and "kind" in selected:
        shown = [selected] + shown
    marks = []
    for d in shown:
        x, y = d["x"] * scale + ox, d["y"] * scale + oy
        a, b = max(d["a"] * scale, 7 * unit), max(d["b"] * scale, 7 * unit)
        if not view.adjusted(-a, -a, a, a).contains(QPointF(x, y)):
            continue
        p.save()
        p.translate(x, y)
        p.rotate(d["ang"])
        p.setPen(pen(KIND_COLOR[d["kind"]], 2.6 if d == selected else 1.4, 255 if d == selected else 220,
                     Qt.DashLine if d["kind"] == "Cluster" else Qt.SolidLine))
        p.drawEllipse(QPointF(0, 0), a, b)
        p.restore()
        marks.append((d, x, y, a, b))

    if layers.get("names"):
        for name, x, y, part in ov.con_labels:
            text(name.upper(), x * scale + ox, y * scale + oy, LINE, 17 if part > .5 else 13, True, "c", spacing=14, alpha=235)
    for d, x, y, a, b in marks:
        s = d["name"] + (f"  {d['common']}" if d["common"] else "")
        t = math.radians(d["ang"])
        w = math.hypot(a * math.cos(t), b * math.sin(t))  # half-width of the rotated ellipse
        text(s, x + min(w, view.width() * .25) + 5 * unit, y, KIND_COLOR[d["kind"]], 12.5, d == selected, force=d == selected)
    if layers.get("stars"):
        lim = 7.5 - 2.6 * math.log10(max(field, 1)) + detail * .6
        for s in ov.stars:
            if s != selected and s["mag"] > (lim + 1 if s["proper"] else lim):
                continue
            x, y = s["x"] * scale + ox, s["y"] * scale + oy
            if view.contains(QPointF(x, y)) and text(s["name"], x + 8 * unit, y, STAR, 12, force=s == selected):
                p.setPen(pen(STAR, 1.2, 170))
                p.drawEllipse(QPointF(x, y), 5 * unit, 5 * unit)
    if layers.get("grid"):
        for lab, run in ov.grid:
            q = pts(run)
            hit = next((k for k in q if view.adjusted(4 * unit, 9 * unit, -40 * unit, -9 * unit).contains(k)), None)
            if hit:
                text(lab, hit.x() + 3 * unit, hit.y(), GRID, 11)
    if selected:
        x, y = selected["x"] * scale + ox, selected["y"] * scale + oy
        r = max(selected.get("a", 0) * scale, 9 * unit) + 7 * unit
        p.setPen(pen("#FFFFFF", 1.6))
        for k in range(4):
            p.drawArc(QRectF(x - r, y - r, 2 * r, 2 * r), int((25 + 90 * k) * 16), 40 * 16)


def fmt_ra(ra):
    s = round(ra / 15 * 3600, 1) % 86400
    return f"{int(s // 3600):02d}h {int(s % 3600 // 60):02d}m {s % 60:04.1f}s"


def fmt_dec(dec):
    s = round(abs(dec) * 3600)
    return f"{'-' if dec < 0 else '+'}{s // 3600:02d}\u00b0 {s % 3600 // 60:02d}\u2032 {s % 60:02d}\u2033"


def fmt_angle(deg):
    return f"{deg:.1f}\u00b0" if deg >= 3 else f"{deg * 60:.1f}\u2032"


def wcs_header(cam):
    """Tangent-plane WCS cards for the picture centre (lens distortion is not included)."""
    x0, y0 = cam.w / 2 - .5, cam.h / 2 - .5
    p = cam.unproject(np.array([[x0, y0], [x0 + 1, y0], [x0 - 1, y0], [x0, y0 + 1], [x0, y0 - 1]]))
    c = p[0]
    ra, dec = vec_to_radec(c)
    e = np.array([-math.sin(math.radians(ra)), math.cos(math.radians(ra)), 0])
    n = np.cross(c, e)
    dx, dy = np.degrees((p[1] - p[2]) / 2), np.degrees((p[3] - p[4]) / 2)
    cards = [("WCSAXES", 2), ("CTYPE1", "'RA---TAN'"), ("CTYPE2", "'DEC--TAN'"), ("CUNIT1", "'deg     '"),
             ("CUNIT2", "'deg     '"), ("CRVAL1", float(ra)), ("CRVAL2", float(dec)), ("CRPIX1", x0 + 1), ("CRPIX2", y0 + 1),
             ("CD1_1", float(dx @ e)), ("CD1_2", float(dy @ e)), ("CD2_1", float(dx @ n)), ("CD2_2", float(dy @ n)),
             ("IMAGEW", cam.w), ("IMAGEH", cam.h)]
    out = [f"{'SIMPLE':<8}= {'T':>20}", f"{'BITPIX':<8}= {8:>20}", f"{'NAXIS':<8}= {0:>20}"]
    for k, v in cards:
        out.append(f"{k:<8}= {v:<20}" if isinstance(v, str) else f"{k:<8}= {v:>20.12G}")
    out += ["COMMENT Pixel rows count from the top of the picture. Distortion not included.", "END"]
    return "".join(x[:80].ljust(80) for x in out).ljust(2880)
