"""Star catalogue and geometric-hash ("quad") index.

Four stars make a quad. The two farthest apart, A and B, define a frame with A=0 and B=1;
the positions of C and D in that frame are a 4-number code that does not change with
position, rotation or scale. Matching codes gives candidate sky positions.
"""
import os
import sys

import numpy as np

# (smallest quad diameter in degrees, quads kept per sky cell); each level spans a factor of 2
LEVELS = [(0.2, 3), (0.4, 8), (0.8, 16), (1.6, 24), (3.2, 40), (6.4, 60), (12.8, 80), (25.6, 120)]
NBIN = 40


def data_path(name):
    base = getattr(sys, "_MEIPASS", None)
    base = os.path.join(base, "skysolve") if base else os.path.dirname(os.path.abspath(__file__))
    return os.path.join(base, "data", name)


def radec_to_vec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)


def vec_to_radec(v):
    v = np.asarray(v)
    return np.degrees(np.arctan2(v[..., 1], v[..., 0])) % 360, \
        np.degrees(np.arctan2(v[..., 2], np.hypot(v[..., 0], v[..., 1])))


def load_stars():
    with np.load(data_path("stars.npz")) as z:
        ra = z["ra"] * (360 / 2**32)
        dec = z["dec"] * (180 / (2**32 - 1)) - 90
        mag = z["mag"] / 16.0 - 2
    return ra, dec, mag, radec_to_vec(ra, dec)


def quad_z(v):
    """Complex frame coordinates of C and D for unit vectors v (N, 4, 3), in the tangent plane at AB's middle."""
    m = v[:, 0] + v[:, 1]
    m /= np.linalg.norm(m, axis=1, keepdims=True)
    east = np.stack([-m[:, 1], m[:, 0], np.zeros(len(m))], -1)
    n = np.linalg.norm(east, axis=1, keepdims=True)
    east = np.where(n > 1e-9, east / np.maximum(n, 1e-9), [[1.0, 0.0, 0.0]])
    north = np.cross(m, east)
    w = np.einsum("nij,nj->ni", v, m)
    p = (np.einsum("nij,nj->ni", v, east) + 1j * np.einsum("nij,nj->ni", v, north)) / w
    ab = p[:, 1] - p[:, 0]
    return (p[:, 2] - p[:, 0]) / ab, (p[:, 3] - p[:, 0]) / ab


def canonicalise(zc, zd, quads):
    """Fix the A/B and C/D naming so the same four stars always give the same code."""
    quads = quads.copy()
    s = zc.real + zd.real > 1
    zc, zd = np.where(s, 1 - zc, zc), np.where(s, 1 - zd, zd)
    quads[s] = quads[s][:, [1, 0, 2, 3]]
    s = zc.real > zd.real
    zc, zd = np.where(s, zd, zc), np.where(s, zc, zd)
    quads[s] = quads[s][:, [0, 1, 3, 2]]
    return np.stack([zc.real, zc.imag, zd.real, zd.imag], -1), quads


def canonical_code(vec, quads):
    code, q = [], []
    for s in range(0, len(quads), 200000):
        part = quads[s:s + 200000]
        zc, zd = quad_z(vec[part].astype(np.float64))
        c, p = canonicalise(zc, zd, part)
        code.append(c)
        q.append(p)
    return np.concatenate(code), np.concatenate(q)


def _bins(code):
    return (code + np.array([0, .5, 0, .5])) * NBIN


def _pack(b):
    b = np.clip(b, 0, NBIN - 1)
    return ((b[..., 0] * NBIN + b[..., 1]) * NBIN + b[..., 2]) * NBIN + b[..., 3]


def code_key(code):
    return _pack(np.floor(_bins(code)).astype(np.int64))


_CORNERS = np.array([[(i >> k) & 1 for k in range(4)] for i in range(16)])


class Level:
    def __init__(self, k):
        with np.load(data_path(f"level{k}.npz")) as z:
            self.quads = z["quads"]
            self.start = np.concatenate([[0], np.cumsum(z["counts"], dtype=np.int64)])
        self.lo = LEVELS[k][0]

    def lookup(self, code):
        """Returns (query number, quad number) for every index quad in the bins around each code."""
        b = np.floor(_bins(code) - .5).astype(np.int64)[:, None] + _CORNERS
        inside = ((b >= 0) & (b < NBIN)).all(-1)
        qi, _ = np.nonzero(inside)
        key = _pack(b[inside])
        s, n = self.start[key], self.start[key + 1] - self.start[key]
        has = n > 0
        qi, s, n = qi[has], s[has], n[has]
        off = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
        return np.repeat(qi, n), np.repeat(s, n) + off
