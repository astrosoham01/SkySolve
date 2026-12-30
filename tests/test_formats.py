"""Saves one real photo in every supported kind of file and checks each copy still solves; also tries hopeless files."""
import os
import sys
import tempfile

import numpy as np
import tifffile
from PIL import Image

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from skysolve.images import detect_stars, load_image  # noqa: E402
from skysolve.solver import Solver  # noqa: E402


def fits(path, a, bitpix, bzero=0):
    """a: (H, W) or (3, H, W), top row first."""
    a = a[..., ::-1, :]
    cards = [("SIMPLE", "T"), ("BITPIX", bitpix), ("NAXIS", a.ndim)] + [(f"NAXIS{i+1}", n) for i, n in enumerate(a.shape[::-1])]
    cards += [("BZERO", bzero), ("BSCALE", 1)]
    head = "".join(f"{k:<8}= {v:>20}".ljust(80) for k, v in cards) + "END".ljust(80)
    dt = {16: ">i2", -32: ">f4"}[bitpix]
    body = (a.astype(np.float64) - bzero).astype(dt).tobytes()
    with open(path, "wb") as f:
        f.write(head.ljust((len(head) + 2879) // 2880 * 2880).encode() + body.ljust((len(body) + 2879) // 2880 * 2880, b"\0"))


im = Image.open(os.path.join(ROOT, "testphotos", "scorpius.jpg")).convert("RGB")
im = im.resize((im.width // 2, im.height // 2), Image.LANCZOS)
rgb = np.asarray(im)
linear = (rgb / 255.0) ** 2.2 * 9000 + 800          # like an unprocessed astronomy camera frame
s, fails = Solver(), 0
with tempfile.TemporaryDirectory() as d:
    p = lambda n: os.path.join(d, n)  # noqa: E731
    im.save(p("a.png"))
    im.save(p("a.webp"), quality=90)
    ex = Image.Exif()
    ex[0x0112] = 6
    im.rotate(90, expand=True).save(p("phone.jpg"), quality=92, exif=ex)
    im.transpose(Image.FLIP_LEFT_RIGHT).save(p("mirror.jpg"), quality=92)
    tifffile.imwrite(p("rgb16.tif"), linear.astype(np.uint16), photometric="rgb")
    tifffile.imwrite(p("mono16.tif"), linear.mean(2).astype(np.uint16))
    tifffile.imwrite(p("float.tif"), (linear / 65535).astype(np.float32), photometric="rgb")
    fits(p("mono16.fits"), linear.mean(2), 16, 32768)
    fits(p("colour.fit"), np.moveaxis(linear, -1, 0) / 65535, -32)
    for n in sorted(os.listdir(d)):
        rgb8, lum = load_image(p(n))
        r = s.solve(detect_stars(lum), lum.shape[1], lum.shape[0], (20, 70), timeout=20)
        ok = bool(r) and abs(r.info["ra"] - 251.951) < .1 and abs(r.info["dec"] + 31.825) < .1 and rgb8.shape[:2] == lum.shape \
            and r.info["mirrored"] == (n == "mirror.jpg") and 25 < np.median(rgb8[::9, ::9]) + 25 < 170
        fails += not ok
        print(f"{n:12s} {rgb8.shape} sky level {np.median(rgb8[::9, ::9]):.0f} -> {'ok' if ok else 'FAILED'} {r and r.matched}")
    Image.new("RGB", (800, 600), (12, 12, 20)).save(p("blank.png"))
    Image.fromarray(np.random.default_rng(0).normal(60, 9, (700, 900)).clip(0, 255).astype(np.uint8)).save(p("noise.png"))
    Image.new("L", (20, 20)).save(p("tiny.png"))
    for n in ("blank.png", "noise.png", "tiny.png"):
        _, lum = load_image(p(n))
        det = detect_stars(lum)
        r = s.solve(det, lum.shape[1], lum.shape[0], timeout=10)
        fails += bool(r)
        print(f"{n:12s} {len(det)} stars -> {'FALSE MATCH' if r else 'rejected'}")
    with open(p("junk.jpg"), "wb") as f:
        f.write(b"not a picture")
    try:
        load_image(p("junk.jpg"))
        fails += 1
        print("junk.jpg     FAILED: no error raised")
    except Exception as e:
        print("junk.jpg     refused:", type(e).__name__)
print("failures:", fails)
sys.exit(int(fails))
