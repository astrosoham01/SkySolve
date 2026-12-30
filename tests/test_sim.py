"""Blind-solves simulated star fields at random pointings, and checks that meaningless fields are rejected.

usage: test_sim.py [per_field] [seconds]     shards run in parallel processes
"""
import math
import os
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from skysolve.solver import Camera, Solver, _rotvec  # noqa: E402

FIELDS = [.5, .7, 1, 1.5, 3, 6, 12, 25, 45, 55, 65, 75, 90, 105]
W, H = 3000, 2000


def simulate(s, rng, fov):
    f = W / 2 / math.tan(math.radians(fov / 2))
    wide = fov > 15
    cam = Camera(W, H, _rotvec(rng.normal(size=3) * 3), f, k1=rng.normal() * (.03 if wide else .004), flip=bool(rng.integers(2)))
    _, xy = s.in_frame(cam, 260)
    n = len(xy)
    order = np.argsort(np.arange(n) + rng.normal(size=n) * .12 * n)       # colour and exposure shuffle the brightness order
    xy = xy[order][rng.random(n) > .12]
    xy = xy + rng.normal(size=xy.shape) * .5
    fake = rng.random((int(len(xy) * .15) + 3, 2)) * [W, H]
    all_ = np.concatenate([xy, fake])
    rank = np.concatenate([np.arange(len(xy)), rng.uniform(0, max(len(xy), 4), len(fake))])
    all_ = all_[np.argsort(rank)]
    ok = (all_ > 2).all(1) & (all_[:, 0] < W - 3) & (all_[:, 1] < H - 3)
    return cam, np.column_stack([all_, np.arange(len(all_), 0, -1)])[ok]


def main(shard, shards, per, seconds):
    s = Solver()
    rng = np.random.default_rng(100 + shard)
    out = []
    if shard == shards - 1:  # meaningless input
        t0 = time.time()
        i = 0
        while time.time() - t0 < seconds:
            n = (40, 150, 400)[i % 3]
            xy = rng.random((n, 2)) * [W, H]
            if i % 2:  # clumpy, like foliage or city lights
                xy = (xy[rng.integers(0, 12, n)] + rng.normal(size=(n, 2)) * 180) % [W, H]
            r = s.solve(np.column_stack([xy, np.arange(n, 0, -1)]), W, H, timeout=12)
            print(f"random field of {n}: " + (f"FALSE MATCH score {r.score:.0f} matched {r.matched}" if r else "rejected"), flush=True)
            i += 1
        return
    for k, fov in enumerate(FIELDS):
        for j in range(per):
            if (k + j) % (shards - 1) != shard:
                continue
            cam, det = simulate(s, rng, fov)
            r = s.solve(det, W, H, timeout=20)
            err = 999.0
            if r:
                pts = np.array([[W / 2, H / 2], [100, 100], [W - 100, H - 100]])
                a, b = cam.unproject(pts), r.cam.unproject(pts)
                err = float(np.degrees(np.linalg.norm(a - b, axis=1)).max() / fov * W)
            out.append((fov, bool(r), err, r.seconds if r else 20, len(det), r.score if r else 0))
            print(f"{fov:>5} deg, {len(det):3d} stars: " + (f"{'ok' if err < 25 else 'WRONG'} err {err:.1f}px "
                  f"{r.seconds:.1f}s score {r.score:.0f}" if r else "not solved"), flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 5:
        main(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]))
        sys.exit()
    per = sys.argv[1] if len(sys.argv) > 1 else "4"
    sec = sys.argv[2] if len(sys.argv) > 2 else "50"
    ps = [subprocess.Popen([sys.executable, __file__, str(i), "3", per, sec], stdout=subprocess.PIPE, text=True) for i in range(3)]
    lines = [x for p in ps for x in p.communicate()[0].splitlines()]
    print("\n".join(sorted(lines, key=lambda x: float(x.split()[0]) if x.strip()[0].isdigit() else 1e9)))
    sim = [x for x in lines if " deg," in x]
    print(f"solved {sum(' ok ' in x for x in sim)}/{len(sim)}, wrong {sum('WRONG' in x for x in sim)}, "
          f"false matches on random fields {sum('FALSE' in x for x in lines)}/{sum('random' in x for x in lines)}")
