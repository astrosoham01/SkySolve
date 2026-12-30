"""Solves the real test photos and checks each answer against what the photo is known to show.

usage: test_photos.py [name ...]   (each photo runs in its own process, 3 at a time)
"""
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

# known subject: (ra, dec) in degrees that must fall inside the picture
EXPECT = {
    "summer_triangle": [("Vega", 279.235, 38.784), ("Deneb", 310.358, 45.280), ("Altair", 297.696, 8.868)],
    "scorpius": [("Antares", 247.352, -26.432), ("Shaula", 263.402, -37.104)],
    "ursa_major_minor": [("Dubhe", 165.932, 61.751), ("Polaris", 37.955, 89.264)],
    "orion_over_alma": [("Alnilam", 84.053, -1.202), ("Rigel", 78.634, -8.202)],
    "pleiades": [("Alcyone", 56.871, 24.105)],
    "andromeda": [("M31", 10.685, 41.269)],
    "around_m83": [("M83", 204.254, -29.866)],
    "ngc253": [("NGC 253", 11.888, -25.288)],
}


def one(name):
    import numpy as np
    from skysolve.images import detect_stars, load_image
    from skysolve.solver import Solver, radec_to_vec
    path = os.path.join(ROOT, "testphotos", name + ".jpg")
    t = time.time()
    _, lum = load_image(path)
    det = detect_stars(lum)
    t1 = time.time()
    s = Solver()
    t2 = time.time()
    h, w = lum.shape
    r = s.solve(det, w, h, timeout=45)
    head = f"{name}: {w}x{h} detected {len(det)} in {t1-t:.1f}s, load {t2-t1:.1f}s, solve {time.time()-t2:.1f}s ->"
    if not r:
        print(head, "NOT SOLVED")
        return 1
    i = r.info
    bad = []
    for label, ra, dec in EXPECT[name]:
        xy, ok = r.cam.project(radec_to_vec(np.array([ra]), np.array([dec])))
        if not (ok[0] and r.cam.inside(xy)[0]):
            bad.append(label)
    c = r.cam
    print(head, "WRONG, missing " + ",".join(bad) if bad else "ok",
          f"| RA {i['ra']:.3f} Dec {i['dec']:.3f} field {i['width']:.2f}x{i['height']:.2f} matched {r.matched} rms {r.rms:.2f}px "
          f"score {r.score:.0f} k1 {c.k1:.3f} k2 {c.k2:.3f} c {c.cx:.3f},{c.cy:.3f} stretch {c.sa:.4f},{c.sb:.4f} fish {c.fish} flip {c.flip} up {i['up_angle']:.1f} poly {0 if c.poly is None else abs(c.poly).max():.1f}")
    return bool(bad)


if __name__ == "__main__":
    names = sys.argv[1:] or list(EXPECT)
    if len(names) == 1:
        sys.exit(one(names[0]))
    procs, failed, todo = [], 0, list(names)
    while todo or procs:
        while todo and len(procs) < 3:
            procs.append(subprocess.Popen([sys.executable, __file__, todo.pop(0)]))
        for p in procs[:]:
            if p.poll() is not None:
                failed += p.returncode != 0
                procs.remove(p)
        time.sleep(.1)
    print(f"{len(names) - failed}/{len(names)} photos correct")
    sys.exit(failed)
