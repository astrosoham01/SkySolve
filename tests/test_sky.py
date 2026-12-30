"""Checks constellation lookup against the catalogues' own labels, and that projection round-trips."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from skysolve.overlay import Overlay, Sky  # noqa: E402
from skysolve.solver import Camera, _rotvec, describe, radec_to_vec  # noqa: E402

sky = Sky()
rng = np.random.default_rng(1)
bad, seen = [], 0
for i in rng.permutation(len(sky.dso))[:1500]:
    d = sky.dso[i]
    want = sky.names.get(d[10][:3])
    if want:
        seen += 1
        got = sky.constellation_at(sky.dso_vec[i])
        if got != want:
            bad.append((d[0], d[3], d[4], want, got))
for i, s in enumerate(sky.stars[:400]):
    want = sky.names.get(s[4])
    if want:
        seen += 1
        got = sky.constellation_at(sky.star_vec[i])
        if got != want:
            bad.append((s[0], s[1], s[2], want, got))
print(f"constellation lookup: {len(bad)} wrong of {seen}", bad[:12])

# a cropped picture whose lens axis is in Ursa Minor but whose middle is in Draco
v = radec_to_vec(np.array([189.94]), np.array([68.49]))[0]
e = np.cross([0, 0, 1.0], v)
e /= np.linalg.norm(e)
c = Camera(2812, 2778, np.array([-e, -np.cross(v, e), v]), 2800, cy=.3)
o = Overlay(sky, c, describe(c))
assert sky.constellation_at(c.unproject(np.array([1405.5, 1388.5]))) == o.centre
c = Camera(2812, 2778, np.array([-e, -np.cross(v, e), v]), 2800)
assert Overlay(sky, c, describe(c)).centre == "Draco"
print("picture-centre constellation: ok")

worst = 0
for _ in range(200):
    fish = bool(rng.integers(2))
    c = Camera(3000, 2000, _rotvec(rng.normal(size=3)), rng.uniform(1500, 90000), rng.normal() * .03, rng.normal() * .03,
               rng.normal() * .04, rng.normal() * .01, rng.normal() * .01, rng.normal() * .01, fish, bool(rng.integers(2)),
               rng.normal(size=(7, 2)) * 5)
    xy = rng.uniform(0, 1, (50, 2)) * [2999, 1999]
    back, ok = c.project(c.unproject(xy))
    worst = max(worst, np.abs(back - xy)[ok].max())
    assert ok.all()
print(f"projection round trip: worst {worst:.4f} px")
sys.exit(int(len(bad) > seen * .005 or worst > .1))
