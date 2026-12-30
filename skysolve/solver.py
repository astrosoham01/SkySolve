"""Blind plate solver: finds where on the sky a picture points, from star positions alone."""
import itertools
import math
import time
from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import cKDTree

from .index import LEVELS, Level, canonicalise, load_stars, quad_z, radec_to_vec, vec_to_radec


def poly_terms(x, y, n):
    """Quadratic (n=3) or quadratic plus cubic (n=7) terms, held constant just outside the picture."""
    x, y = np.clip(x, -1.05, 1.05), np.clip(y, -1.05, 1.05)
    t = [x * x, x * y, y * y]
    if n == 7:
        t += [x**3, x * x * y, x * y * y, y**3]
    return np.stack(t, -1)


_Q = np.linspace(0, 3.0, 601)


@dataclass
class Camera:
    """Maps sky vectors to pixels. R rows are the camera's x, y and viewing axes on the sky."""
    w: int
    h: int
    R: np.ndarray
    f: float
    cx: float = 0.0          # optical centre offset, in half-diagonals
    cy: float = 0.0
    k1: float = 0.0
    k2: float = 0.0
    sa: float = 0.0          # uneven stretch of the picture: x by (1+sa), y by (1-sa)
    sb: float = 0.0          # shear
    fish: bool = False       # equidistant fisheye instead of a normal lens
    flip: bool = False       # mirrored picture
    poly: np.ndarray = None  # leftover distortion: pixel shifts as a polynomial of picture position

    def __post_init__(self):
        self.hd = math.hypot(self.w, self.h) / 2
        self.plain = not (self.k1 or self.k2 or self.cx or self.cy or self.sa or self.sb or self.poly is not None)
        self._q = self._d = _Q
        if not (self.k1 or self.k2):
            return
        q = _Q
        good = 1 + 3 * self.k1 * q**2 + 5 * self.k2 * q**4 > .15
        n = len(q) if good.all() else max(2, int(np.argmin(good)))
        self._q = q[:n]
        self._d = self._q * (1 + self.k1 * self._q**2 + self.k2 * self._q**4)

    def project(self, vec):
        c = np.asarray(vec) @ self.R.T
        rho = np.hypot(c[..., 0], c[..., 1])
        th = np.arctan2(rho, c[..., 2])
        ok = th < (1.75 if self.fish else 1.40)
        g = th if self.fish else np.tan(np.minimum(th, 1.40))
        q = self.f * g / self.hd
        ok &= q < self._q[-1]
        r = self.hd * q * (1 + self.k1 * q**2 + self.k2 * q**4) / np.maximum(rho, 1e-12)
        u, v = r * c[..., 0], r * c[..., 1]
        x = self.w / 2 - .5 + self.cx * self.hd + u * (1 + self.sa) + v * self.sb
        y = self.h / 2 - .5 + self.cy * self.hd + u * self.sb + v * (1 - self.sa)
        if self.poly is not None:
            sh = self._shift(x, y)
            x, y = x + sh[..., 0], y + sh[..., 1]
        if self.flip:
            x = self.w - 1 - x
        return np.stack([x, y], -1), ok

    def _shift(self, x, y):
        return poly_terms((x - self.w / 2) / self.hd, (y - self.h / 2) / self.hd, len(self.poly)) @ self.poly

    def unproject(self, xy):
        xy = np.asarray(xy, float)
        x = self.w - 1 - xy[..., 0] if self.flip else xy[..., 0]
        y = xy[..., 1]
        if self.poly is not None:
            x0, y0 = x, y
            for _ in range(8):
                sh = self._shift(x, y)
                x, y = x0 - sh[..., 0], y0 - sh[..., 1]
        dx = (x - self.w / 2 + .5) / self.hd - self.cx
        dy = (y - self.h / 2 + .5) / self.hd - self.cy
        det = 1 - self.sa**2 - self.sb**2
        dx, dy = ((1 - self.sa) * dx - self.sb * dy) / det, ((1 + self.sa) * dy - self.sb * dx) / det
        d = np.hypot(dx, dy)
        q = np.interp(d, self._d, self._q)
        th = q * self.hd / self.f
        if not self.fish:
            th = np.arctan(th)
        s = np.sin(th) / np.maximum(d, 1e-12)
        return np.stack([dx * s, dy * s, np.cos(th)], -1) @ self.R

    def inside(self, xy, pad=0):
        return (xy[..., 0] > -pad) & (xy[..., 0] < self.w - 1 + pad) & (xy[..., 1] > -pad) & (xy[..., 1] < self.h - 1 + pad)

    def radius(self):
        """Angle (radians) from the viewing axis to the farthest corner."""
        if self.plain:
            return self.hd / self.f if self.fish else math.atan(self.hd / self.f)
        c = np.array([[0, 0], [self.w - 1, 0], [0, self.h - 1], [self.w - 1, self.h - 1]])
        return float(np.arccos(np.clip(self.unproject(c) @ self.R[2], -1, 1)).max())

    def params(self):
        return dict(w=self.w, h=self.h, R=self.R, f=self.f, cx=self.cx, cy=self.cy, k1=self.k1, k2=self.k2,
                    sa=self.sa, sb=self.sb, fish=self.fish, flip=self.flip, poly=self.poly)


@dataclass
class Solution:
    cam: Camera
    score: float
    matched: int
    rms: float               # pixels
    pairs: np.ndarray        # detected-star x, y, catalogue ra, dec, mag
    seconds: float = 0.0
    info: dict = field(default_factory=dict)


def _sep(a, b):
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
    return math.degrees(2 * math.asin(min(1, np.linalg.norm(a - b) / 2)))


def describe(cam):
    w, h = cam.w, cam.h
    p = cam.unproject(np.array([[0, h / 2], [w - 1, h / 2], [w / 2, 0], [w / 2, h - 1], [w / 2 - .5, h / 2 - .5]]))
    ra, dec = vec_to_radec(p[4])
    # split into halves so that very wide fields measure correctly
    fw, fh = _sep(p[0], p[4]) + _sep(p[4], p[1]), _sep(p[2], p[4]) + _sep(p[4], p[3])
    a = cam.unproject(np.array([w / 2 - .5, h / 2 - 1.5]))
    b = cam.unproject(np.array([w / 2 - .5, h / 2 + .5]))
    c = p[4]
    east = np.array([-c[1], c[0], 0]) / max(math.hypot(c[0], c[1]), 1e-9)
    north = np.cross(c, east)
    up = a - b
    pa = math.degrees(math.atan2(up @ east, up @ north)) % 360
    return dict(ra=float(ra), dec=float(dec), width=fw, height=fh, scale=_sep(a, b) * 3600 / 2,
                up_angle=pa, mirrored=cam.flip)


def _rotvec(r):
    a = np.linalg.norm(r)
    if a < 1e-15:
        return np.eye(3)
    k = r / a
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + math.sin(a) * K + (1 - math.cos(a)) * K @ K


def _kl(m, M, p):
    """Log-likelihood gain of m matches out of M when chance alone would match a fraction p."""
    if M <= 0 or m <= 0:
        return 0.0
    q = min(m / M, 1 - 1e-6)
    p = min(max(p, 1e-9), .999)
    return 0.0 if q <= p else M * (q * math.log(q / p) + (1 - q) * math.log((1 - q) / (1 - p)))


def _rays(z, f, fish):
    """Viewing directions of centred pixel positions z (N, 4, 2) for focal lengths f (N)."""
    r = np.linalg.norm(z, axis=-1)
    t = r / f[:, None]
    if not fish:
        t = np.arctan(t)
    k = np.sin(t) / np.maximum(r, 1e-9)
    return np.stack([z[..., 0] * k, z[..., 1] * k, np.cos(t)], -1)


class Cancelled(Exception):
    pass


class Solver:
    def __init__(self):
        self.ra, self.dec, self.mag, self.vec = load_stars()
        self._depths = [d for d in (1000, 3000, 9000, 25000, 70000, 200000, 700000, len(self.mag)) if d <= len(self.mag)]
        self._trees = {}
        self._levels = {}

    def level(self, k):
        if k not in self._levels:
            self._levels[k] = Level(k)
        return self._levels[k]

    def _tree(self, n):
        if n not in self._trees:
            self._trees[n] = cKDTree(self.vec[:n], balanced_tree=False, compact_nodes=False)
        return self._trees[n]

    def _prescreen(self, R, f, fish, det, w, h, tol):
        """For every candidate at once: how many of the brightest detections land on a catalogue star."""
        z = det[:, :2] - np.array([w / 2 - .5, h / 2 - .5])
        hd = math.hypot(w, h) / 2
        half = hd / f if fish else np.arctan(hd / f)
        need = 60 * 4 / np.maximum(2 * np.sin(np.minimum(half, 1.5) / 2), 1e-4) ** 2
        which = np.minimum(np.searchsorted(self._depths, need), len(self._depths) - 1)
        hits = np.zeros(len(f), int)
        for a, b, least in ((0, 8, 0), (8, 26, 2)):  # a quick look first, then a closer one at the survivors
            for k in np.unique(which):
                go = np.flatnonzero((which == k) & (hits >= least))
                if not len(go) or not len(z[a:b]):
                    continue
                self._tick()
                zz = np.broadcast_to(z[a:b], (len(go),) + z[a:b].shape)
                v = np.einsum("nij,njk->nik", _rays(zz, f[go], fish), R[go]).reshape(-1, 3)
                lim = np.repeat(tol / f[go], zz.shape[1])
                d = self._tree(self._depths[k]).query(v, distance_upper_bound=float(lim.max()), workers=2)[0]
                hits[go] += (d < lim).reshape(len(go), -1).sum(1)
        return hits

    def stars_near(self, centre, radius, want):
        """Indices (brightest first) of catalogue stars within radius (radians), deep enough to hold `want`."""
        chord = 2 * math.sin(min(radius, math.pi) / 2)
        for n in self._depths:
            if n * chord * chord / 4 < want * 1.3 and n != self._depths[-1]:
                continue
            i = self._tree(n).query_ball_point(centre, chord, return_sorted=True)
            if len(i) >= want or n == self._depths[-1]:
                return np.asarray(i, int)
        return np.zeros(0, int)

    def in_frame(self, cam, want, slack=1.0):
        """Brightest `want` catalogue stars that land inside the picture, with their pixel positions."""
        radius = cam.radius() * slack
        frac = 0.35 if radius < 1 else .25
        idx = self.stars_near(cam.R[2], radius, int(want / frac))
        xy, ok = cam.project(self.vec[idx])
        ok &= cam.inside(xy)
        return idx[ok][:want], xy[ok][:want]

    def _quick(self, cam, dtree, nd, tol, seed):
        idx, xy = self.in_frame(cam, nd)
        if len(idx) < 5:
            return 0.0
        hit = np.isfinite(dtree.query(xy, distance_upper_bound=tol)[0])
        p = nd * math.pi * tol * tol / (cam.w * cam.h)
        near = np.hypot(*(xy - seed).T) < .5 * cam.hd  # distorted pictures only agree close to the seed
        return max(_kl(int(hit.sum()) - 3, len(idx), p), _kl(int(hit[near].sum()) - 3, int(near.sum()), p) - 1)

    # -- refinement -------------------------------------------------------
    def _fit(self, cam, xy, idx, level):
        """Robust least squares on matched stars. level controls which lens terms may move."""
        vec = self.vec[idx]
        active = [0, 1, 2, 3] + ([6] if level >= 1 else []) + ([4, 5] if level >= 2 else []) + ([7] if level >= 3 else []) + ([8, 9] if level >= 2 else [])
        prior = np.array([0, 0, 0, 0, 1 / .03, 1 / .03, 1 / .15, 1 / .10, 1 / .01, 1 / .01])
        step = np.array([1e-6, 1e-6, 1e-6, 1e-6, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5])
        P = cam.params()

        def make(p):
            q = dict(P)
            q["R"] = _rotvec(p[:3]) @ P["R"]
            q["f"] = P["f"] * math.exp(p[3])
            q["cx"], q["cy"], q["k1"], q["k2"] = P["cx"] + p[4], P["cy"] + p[5], P["k1"] + p[6], P["k2"] + p[7]
            q["sa"], q["sb"] = P["sa"] + p[8], P["sb"] + p[9]
            return Camera(**q)
        p = np.zeros(10)
        scale = max(1.0, cam.hd / 1500)
        rot_step = min(1e-4, cam.radius() * 1e-3)
        step[:3] = rot_step
        for _ in range(8):
            c = make(p)
            r = (c.project(vec)[0] - xy) / scale
            e = np.hypot(r[:, 0], r[:, 1])
            sig = max(.3, 1.5 * np.median(e))
            wt = np.sqrt(1 / (1 + (e / (2 * sig)) ** 2)) / sig
            J = []
            for j in active:
                q = p.copy()
                q[j] += step[j]
                J.append((((make(q).project(vec)[0] - xy) / scale - r) / step[j] * wt[:, None]).ravel())
            J = np.array(J).T
            b = (r * wt[:, None]).ravel()
            pr = prior[active]
            cur = np.array([0, 0, 0, 0, c.cx, c.cy, c.k1, c.k2, c.sa, c.sb])[active] * pr
            A = J.T @ J + np.diag(pr**2)
            d = np.linalg.lstsq(A, -(J.T @ b + pr * cur), rcond=1e-14)[0]
            p[active] += d
            if np.abs(d[:4]).max() < 1e-9:
                break
        return make(p)

    def refine(self, cam, det, tol, seed):
        """Grows the star match outward from the seed quad, re-fitting the lens as it goes."""
        xy = det[:, :2]
        nd = len(xy)
        trees = {}
        floor = 1.6 * max(1.0, cam.hd / 1500)
        have, reach, prev, best = None, tol, None, None
        for it in range(16):
            depth = min((60, 60, 90, 120, 160, 220)[min(it, 5)], max(12, int(nd * 1.5)))
            idx, p = self.in_frame(cam, depth, 1.05)
            if len(idx) < 4:
                return best
            if have is None:
                gap = np.hypot(*(p - seed).T)
                lim = np.where(gap < .45 * cam.hd, tol, 0)
            else:
                gap = have.query(p)[0]
                lim = np.where(gap < .35 * cam.hd, reach + min(.09, .02 * it) * gap, 0)
            # bright catalogue stars may only pair with bright detections
            top = min(nd, int(depth * 1.8))
            if top not in trees:
                trees[top] = cKDTree(xy[:top])
            d, j = trees[top].query(p)
            o = np.flatnonzero(d < lim)
            o = o[np.argsort(d[o])]
            o = o[np.unique(j[o], return_index=True)[1]]  # one catalogue star per detected star
            n = len(o)
            if n < 4 or (it == 4 and n < 7):
                return best
            now = set(zip(idx[o].tolist(), j[o].tolist()))
            if it > 7 and now == prev:
                break
            prev = now
            lens = 0 if n < 10 or it < 2 else 1 if n < 16 else 2 if n < 35 else 3
            try:
                base = self._fit(Camera(**{**cam.params(), "poly": None}), xy[j[o]], idx[o], lens)
            except (np.linalg.LinAlgError, ValueError):
                return best
            if not np.isfinite(base.f) or base.f <= 0:
                return best
            at = base.project(self.vec[idx[o]])[0]
            err = xy[j[o]] - at
            if n >= 24 and it >= 3:
                terms = 3 if n < 45 else 7
                T = poly_terms((at[:, 0] - cam.w / 2) / cam.hd, (at[:, 1] - cam.h / 2) / cam.hd, terms)
                e = np.hypot(*err.T)
                wt = np.sqrt(1 / (1 + (e / (3 * np.median(e) + .3)) ** 2))[:, None]
                ridge = np.eye(terms) * .15 * math.sqrt(n) / 5
                sh = np.linalg.lstsq(np.vstack([T * wt, ridge]), np.vstack([err * wt, np.zeros((terms, 2))]), rcond=None)[0]
                base = Camera(**{**base.params(), "poly": sh})
                err = xy[j[o]] - base.project(self.vec[idx[o]])[0]
            cam = best = base
            reach = float(np.clip(3.2 * np.median(np.hypot(*err.T)), floor, tol))
            have = cKDTree(at)
        return best

    def judge(self, cam, det):
        """Final evidence test: score, matches and rms with a tight tolerance."""
        xy = det[:, :2]
        nd = min(len(xy), 200)
        idx, p = self.in_frame(cam, nd)
        if len(idx) < 5:
            return 0.0, 0, 9e9, None
        tree = cKDTree(xy[:nd])
        k = min(6, nd)
        dk, jk = tree.query(p, k=k)
        d, j = dk[:, 0], jk[:, 0]
        # Chance matches are likelier inside star clusters, so use the local density there.
        dens = np.maximum(nd / (cam.w * cam.h), (k - 1) / (math.pi * np.maximum(dk[:, -1], 1) ** 2))
        base = max(1.0, cam.hd / 1500)
        best = (0.0, 0, 9e9, None)
        for t in (1.2, 2.0, 3.5):
            tol = t * base
            hit = np.flatnonzero(d < tol)
            hit = hit[np.argsort(d[hit])]
            hit = hit[np.unique(j[hit], return_index=True)[1]]
            m, M = len(hit), len(idx)
            if m < 5:
                continue
            q = min(m / M, .98)
            pc = np.clip(1 - np.exp(-dens * math.pi * tol * tol), 1e-9, .9)
            gain = np.log(q / pc[hit])
            miss = np.ones(M, bool)
            miss[hit] = False
            loss = np.log((1 - q) / (1 - pc[miss])).sum()
            # the fit itself makes the first few matches free, so they are not evidence
            free = 4 + (0 if cam.poly is None else len(cam.poly) / 2)
            s = float(gain.sum() * max(0.0, 1 - free / m) + loss)
            if s > best[0]:
                rms = float(np.sqrt(np.mean(d[hit] ** 2)))
                best = (s, m, rms, np.column_stack([xy[j[hit]], self.ra[idx[hit]], self.dec[idx[hit]], self.mag[idx[hit]]]))
        return best

    # -- hypothesis generation --------------------------------------------
    def _image_quads(self, xy, lo, hi):
        """All star quadruples from the first `hi` detections that use at least one with rank >= lo."""
        if lo is None:  # local mode: each star with its nearest neighbours among the first `hi`
            _, near = cKDTree(xy[:hi]).query(xy[:hi], k=min(10, hi))
            trio = np.array(list(itertools.combinations(range(1, near.shape[1]), 3)))
            c = np.concatenate([np.repeat(near[:, :1], len(trio), 1)[..., None], near[:, trio]], -1).reshape(-1, 4)
            c = np.unique(np.sort(c, 1), axis=0)
        else:
            c = np.array(list(itertools.combinations(range(hi), 4)), np.int32)
            c = c[c[:, 3] >= lo]
        p = xy[c, 0] + 1j * xy[c, 1]
        pairs = np.array(list(itertools.combinations(range(4), 2)))
        D = np.abs(p[:, pairs[:, 0]] - p[:, pairs[:, 1]])
        a = D.argmax(1)
        opp = np.array([[x for x in range(4) if x not in q] for q in pairs])
        order = np.concatenate([pairs[a], opp[a]], 1)
        r = np.arange(len(c))[:, None]
        c, p = c[r, order], p[r, order]
        mid, rad = (p[:, 0] + p[:, 1]) / 2, D.max(1) / 2
        ok = (np.abs(p[:, 2] - mid) <= rad * 1.02) & (np.abs(p[:, 3] - mid) <= rad * 1.02) & (D.min(1) > .07 * 2 * rad)
        return c[ok], 2 * rad[ok]

    def _candidates(self, xy, quads, diam, w, h, lens, levels, fov_range, tol):
        """Index matches for one lens guess, as (rotation matrices, focal lengths, seed positions)."""
        hd = math.hypot(w, h) / 2
        mid = np.array([w / 2 - .5, h / 2 - .5])
        z = (xy - mid)
        if lens is None:
            p = z[quads, 0] + 1j * z[quads, 1]
            ab = p[:, 1] - p[:, 0]
            zc, zd = (p[:, 2] - p[:, 0]) / ab, (p[:, 3] - p[:, 0]) / ab
            f0 = None
        else:
            half, fish = lens
            half = math.radians(half)
            f0 = hd / (half if fish else math.tan(half))
            guess = Camera(w, h, np.eye(3), f0, fish=fish)
            cv = guess.unproject(xy)
            zc, zd = quad_z(cv[quads])
            ang = 2 * np.arcsin(np.clip(np.linalg.norm(cv[quads[:, 0]] - cv[quads[:, 1]], axis=1) / 2, 0, 1))
        code, quads = canonicalise(zc, zd, quads)
        Rs, fs, ss = [], [], []
        for k in levels:
            lo = math.radians(LEVELS[k][0])
            if f0 is not None:
                use = np.flatnonzero((ang > lo * .85) & (ang < lo * 2.35))
            else:
                # keep only quads whose size at this level gives a believable field of view
                fov = 2 * hd * lo / diam
                use = np.flatnonzero((fov < math.radians(fov_range[1])) & (fov * 2 > math.radians(fov_range[0])))
            if not len(use):
                continue
            L = self.level(k)
            for s in range(0, len(use), 12000):
                self._tick()
                part = use[s:s + 12000]
                qi, ci = L.lookup(code[part])
                if not len(qi):
                    continue
                cat = L.quads[ci]
                cv4 = self.vec[cat]
                c2, _ = canonicalise(*quad_z(cv4.copy()), cat[:, :4].copy())
                ok = ((c2 - code[part][qi]) ** 2).sum(1) < tol * tol
                qi, cv4 = part[qi[ok]], cv4[ok]
                if not len(qi):
                    continue
                th = 2 * np.arcsin(np.linalg.norm(cv4[:, 0] - cv4[:, 1], axis=1) / 2)
                if f0 is None:
                    f = np.linalg.norm(z[quads[qi, 0]] - z[quads[qi, 1]], axis=1) / th
                    half = hd / f
                    ok = (2 * half < math.radians(fov_range[1])) & (2 * half > math.radians(fov_range[0]))
                    q4 = z[quads[qi]] / f[:, None, None]
                    q4 = np.concatenate([q4, np.ones(q4.shape[:2] + (1,))], -1)
                    q4 /= np.linalg.norm(q4, axis=-1, keepdims=True)
                else:
                    # find the focal length that gives this quad exactly the catalogue's size
                    f = f0 * ang[qi] / th
                    q4 = _rays(z[quads[qi]], f, fish)
                    for _ in range(3):
                        sep = 2 * np.arcsin(np.clip(np.linalg.norm(q4[:, 0] - q4[:, 1], axis=1) / 2, 1e-9, 1))
                        f = np.clip(f * sep / th, f0 * .5, f0 * 2)
                        q4 = _rays(z[quads[qi]], f, fish)
                    ok = np.abs(np.log(f / f0)) < .16
                if not ok.any():
                    continue
                f, q4, cv4 = f[ok], q4[ok], cv4[ok]
                ss.append(xy[quads[qi[ok]]].mean(1))
                H = np.einsum("nij,nik->njk", q4, cv4)       # camera <- sky
                U, _, Vt = np.linalg.svd(H)
                sgn = np.sign(np.linalg.det(U) * np.linalg.det(Vt))
                U[:, :, 2] *= sgn[:, None]
                Rs.append(U @ Vt)
                fs.append(f)
        if not Rs:
            return np.zeros((0, 3, 3)), np.zeros(0), np.zeros((0, 2))
        return np.concatenate(Rs), np.concatenate(fs), np.concatenate(ss)

    def _tick(self):
        if self._cancel and self._cancel():
            raise Cancelled()
        if time.time() > self._deadline:
            raise TimeoutError()

    def solve(self, det, w, h, fov_range=(0.2, 180), progress=None, cancel=None, timeout=120):
        """det: detected stars (x, y, flux), brightest first. fov_range: allowed diagonal field in degrees."""
        t0 = time.time()
        self._cancel, self._deadline = cancel, t0 + timeout
        say = progress or (lambda *_: None)
        if len(det) < 6:
            return None
        # Interleave the brightest stars of each part of the frame so one rich area can't dominate.
        def spread(d, n):
            gx = np.minimum((d[:, 0] / w * n[0]).astype(int), n[0] - 1)
            gy = np.minimum((d[:, 1] / h * n[1]).astype(int), n[1] - 1)
            cell, seen, rank = gy * n[0] + gx, {}, []
            for c in cell:
                rank.append(seen.get(c, 0))
                seen[c] = rank[-1] + 1
            return d[np.argsort(rank, kind="stable")]
        grid = (4, 3) if w >= h else (3, 4)
        base = spread(det, grid)
        narrow_max = min(fov_range[1], 34)
        lenses = [None] if narrow_max > fov_range[0] else []
        for half, fish in ((21, False), (25, False), (29, False), (33.5, False), (38, False), (42.5, False),
                           (47, False), (52, False), (57, False), (62, False), (50, True), (60, True), (72, True), (88, True)):
            if fov_range[0] / 2 * .85 < half < fov_range[1] / 2 * 1.2:
                lenses.append((half, fish))
        stages = [(0, 14), (None, 40), (14, 22), (None, 80), (None, 160), (22, 32), (None, 320), (32, 42)]
        best = None
        total = len(stages) * 2 * len(lenses)
        done = 0
        try:
            for lo, hi in stages:
                hi = min(hi, len(base))
                if hi <= max(lo or 0, 3):
                    continue
                for flip in (False, True):
                    d = det.copy()
                    b = base.copy()
                    if flip:
                        d[:, 0], b[:, 0] = w - 1 - d[:, 0], w - 1 - b[:, 0]
                    quads, diam = self._image_quads(b[:, :2], lo, hi)
                    nd = min(len(d), 60)
                    dtree = cKDTree(b[:nd, :2]) if len(b) > nd else cKDTree(d[:, :2])
                    for lens in lenses:
                        self._tick()
                        kind = "telephoto or telescope" if lens is None else f"{'fisheye' if lens[1] else 'wide'} lens, {2 * lens[0]:g}\u00b0"
                        say(done / total, f"Trying {kind}{' (mirrored)' if flip else ''}")
                        done += 1
                        levels = range(len(LEVELS) - 1, -1, -1) if lens is None else (3, 4, 5, 6, 7)
                        R, f, seed = self._candidates(b[:, :2], quads, diam, w, h, lens, levels,
                                                (fov_range[0], narrow_max), (.013 if hi < 60 else .02) if lens is None else .02)
                        sol = self._check(R, f, seed, lens, b, d, dtree, nd, w, h)
                        if sol:
                            c, s = sol
                            if flip:
                                c = Camera(**{**c.params(), "flip": True})
                            score, m, rms, pairs = self.judge(c, det)
                            best = Solution(c, score, m, rms, pairs, time.time() - t0, describe(c))
                            say(1.0, "Solved")
                            return best
        except TimeoutError:
            pass
        return None

    def _check(self, R, f, seed, lens, bright, det, dtree, nd, w, h):
        if not len(f):
            return None
        fish = bool(lens and lens[1])
        hd = math.hypot(w, h) / 2
        half = np.clip(hd / f, 1e-4, 1.2)
        # Correct answers repeat: many quads vote for the same pointing, roll and scale.
        feat = np.concatenate([R[:, 2] / (.12 * half[:, None]), R[:, 1] / .12, np.log(f)[:, None] / .05], 1)
        votes = cKDTree(feat).query_ball_point(feat, 1.0, return_length=True, workers=2)
        tol = max(3.0, .007 * hd if lens is None else .012 * hd)
        order = np.argsort(-votes, kind="stable")
        order = order[votes[order] >= 2][:400]
        hits = self._prescreen(R, f, fish, bright, w, h, tol)
        by_hits = np.argsort(-hits, kind="stable")
        by_hits = by_hits[hits[by_hits] >= 5][:300]
        order = np.concatenate([by_hits, order[~np.isin(order, by_hits)]])
        tried = []
        ranked = []
        for n, i in enumerate(order):
            if n % 50 == 0:
                self._tick()
            if any(np.abs(feat[i] - t).max() < .35 for t in tried[-40:]):
                continue
            tried.append(feat[i])
            cam = Camera(w, h, R[i], float(f[i]), fish=fish)
            q = self._quick(cam, dtree, nd, tol, seed[i])
            if q > 5.5:
                ranked.append((q, i))
                if q > 25:
                    got = self._confirm(cam, det, tol, seed[i])
                    if got:
                        return got
        ranked.sort(reverse=True)
        for q, i in ranked[:12]:
            self._tick()
            got = self._confirm(Camera(w, h, R[i], float(f[i]), fish=fish), det, tol, seed[i])
            if got:
                return got
        return None

    MIN_SCORE = 15.0

    def _confirm(self, cam, det, tol, seed):
        c = self.refine(cam, det[:400], tol, seed)
        if c is None or not (-.8 < c.k1 < 1.5) or abs(c.cx) > .3 or abs(c.cy) > .3:
            return None
        s, m, rms, _ = self.judge(c, det)
        if s > self.MIN_SCORE and m >= 6:
            return c, s
        return None


__all__ = ["Solver", "Camera", "Solution", "Cancelled", "describe", "radec_to_vec", "vec_to_radec"]
