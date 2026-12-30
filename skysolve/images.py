"""Image loading (JPEG/PNG/TIFF/FITS/camera raw) and star detection."""
import os

import numpy as np
from PIL import Image, ImageFile, ImageOps
from scipy import ndimage as ndi

Image.MAX_IMAGE_PIXELS = 400_000_000
ImageFile.LOAD_TRUNCATED_IMAGES = True  # a few missing bytes at the end should not stop a solve
FITS_EXT = {".fit", ".fits", ".fts"}
RAW_EXT = {".cr2", ".cr3", ".nef", ".arw", ".dng", ".orf", ".rw2", ".raf", ".pef", ".srw"}
PLAIN_EXT = {".jpg", ".jpeg", ".png", ".tif", ".tiff", ".bmp", ".webp"}
ALL_EXT = sorted(PLAIN_EXT | FITS_EXT | RAW_EXT)


def _read_fits(path):
    with open(path, "rb") as f:
        while True:
            cards = {}
            while True:
                block = f.read(2880)
                if len(block) < 2880:
                    raise ValueError("No image found in this FITS file (compressed FITS is not supported).")
                ended = False
                for i in range(0, 2880, 80):
                    card = block[i:i + 80].decode("latin-1")
                    if card.startswith("END") and not card[3:].strip():
                        ended = True
                        break
                    if card[8:10] == "= ":
                        val = card[10:].strip()
                        val = val[1:].split("'")[0].strip() if val.startswith("'") else val.split("/")[0].strip()
                        cards[card[:8].strip()] = val
                if ended:
                    break
            shape = [int(cards[f"NAXIS{i}"]) for i in range(int(cards.get("NAXIS", 0)), 0, -1)]
            bits = int(cards.get("BITPIX", 8))
            count = int(np.prod(shape)) if shape else 0
            size = (count + int(cards.get("PCOUNT", 0))) * int(cards.get("GCOUNT", 1)) * abs(bits) // 8
            if len(shape) >= 2 and count and cards.get("XTENSION", "IMAGE") == "IMAGE":
                dt = {8: ">u1", 16: ">i2", 32: ">i4", 64: ">i8", -32: ">f4", -64: ">f8"}[bits]
                buf = f.read(count * abs(bits) // 8)
                if len(buf) < count * abs(bits) // 8:
                    raise ValueError("This FITS file is cut short.")
                a = np.frombuffer(buf, dt).reshape(shape).astype(np.float32)
                a = a * float(cards.get("BSCALE", 1)) + float(cards.get("BZERO", 0))
                break
            f.seek((size + 2879) // 2880 * 2880, 1)
    while a.ndim > 3:
        a = a[0]
    if a.ndim == 3:
        a = np.moveaxis(a[:3], 0, -1) if a.shape[0] in (3, 4) else a[0]
    if "BAYERPAT" in cards and a.ndim == 2:  # undebayered colour camera: average each 2x2 cell
        h, w = a.shape[0] // 2 * 2, a.shape[1] // 2 * 2
        a = (a[:h:2, :w:2] + a[1:h:2, :w:2] + a[:h:2, 1:w:2] + a[1:h:2, 1:w:2]) / 4
    return np.nan_to_num(a[::-1])  # FITS rows run bottom to top


def _stretch(a):
    """Turns linear data into a viewable 8-bit picture."""
    a = a.astype(np.float32)
    s = a[::max(1, a.shape[0] // 800), ::max(1, a.shape[1] // 800)]
    axes = (0, 1)
    med = np.median(s, axis=axes)
    mad = np.median(np.abs(s - med), axis=axes) * 1.4826 + 1e-9
    lo = med - 2.0 * mad
    hi = np.maximum(np.percentile(s, 99.8, axis=axes), med + 10 * mad)
    x = np.clip((a - lo) / (hi - lo), 0, 1)
    m = np.clip(np.median((s - lo) / (hi - lo), axis=axes), 1e-4, .5)
    t = .18  # target sky level after the midtone stretch
    b = m * (t - 1) / (2 * m * t - t - m)
    return (np.clip((b - 1) * x / ((2 * b - 1) * x - b), 0, 1) * 255 + .5).astype(np.uint8)


def load_image(path):
    """Returns (rgb uint8 HxWx3 for display, luminance float32 HxW for detection)."""
    ext = os.path.splitext(path)[1].lower()
    if ext in FITS_EXT:
        a = _read_fits(path)
        rgb = _stretch(a)
    elif ext in RAW_EXT:
        import rawpy
        with rawpy.imread(path) as raw:
            a = rgb = raw.postprocess(use_camera_wb=True, output_bps=8)
    else:
        a = None
        if ext in (".tif", ".tiff"):
            import tifffile
            try:
                t = tifffile.imread(path)
                if t.dtype != np.uint8:
                    while t.ndim > 3:
                        t = t[0]
                    if t.ndim == 3 and t.shape[0] in (3, 4) and t.shape[-1] not in (3, 4):
                        t = np.moveaxis(t, 0, -1)
                    if t.ndim == 3:
                        t = t[..., :3] if t.shape[-1] >= 3 else t[..., 0]
                    a = np.nan_to_num(t.astype(np.float32))
            except (ValueError, KeyError, tifffile.TiffFileError):
                a = None
        if a is not None:
            full = 65535 if a.max() > 1.5 else 1.0
            linear = np.median(a[::7, ::7]) < 0.03 * max(full, float(a.max()))
            rgb = _stretch(a) if linear else (np.clip(a / max(full, a.max()), 0, 1) * 255).astype(np.uint8)
        else:
            with Image.open(path) as im:
                im = ImageOps.exif_transpose(im)
                if im.mode in ("I", "I;16", "F"):
                    a = np.asarray(im, np.float32)
                    rgb = _stretch(a)
                else:
                    a = rgb = np.asarray(im.convert("RGB"))
    if rgb.ndim == 2:
        rgb = np.repeat(rgb[..., None], 3, -1)
    lum = a.astype(np.float32)
    if lum.ndim == 3:
        lum = lum @ np.array([.3, .4, .3], np.float32)
    return np.ascontiguousarray(rgb), lum


def _bin(a, n):
    if n == 1:
        return a
    h, w = a.shape[0] // n * n, a.shape[1] // n * n
    return a[:h, :w].reshape(h // n, n, w // n, n).mean((1, 3))


def _tiles(a, t, fn):
    h, w = a.shape
    ny, nx = max(1, round(h / t)), max(1, round(w / t))
    ys, xs = np.linspace(0, h, ny + 1).astype(int), np.linspace(0, w, nx + 1).astype(int)
    return np.array([[fn(a[ys[i]:ys[i + 1], xs[j]:xs[j + 1]]) for j in range(nx)] for i in range(ny)], np.float32)


def _expand(t, shape):
    y = (np.arange(shape[0]) + .5) * t.shape[0] / shape[0] - .5
    x = (np.arange(shape[1]) + .5) * t.shape[1] / shape[1] - .5
    ty = ndi.map_coordinates(t, [np.repeat(y[:, None], t.shape[1], 1), np.repeat(np.arange(t.shape[1])[None], len(y), 0)],
                             order=1, mode="nearest")
    x0 = np.clip(np.floor(x).astype(int), 0, t.shape[1] - 1)
    x1 = np.clip(x0 + 1, 0, t.shape[1] - 1)
    fx = np.clip(x - x0, 0, 1).astype(np.float32)
    return ty[:, x0] * (1 - fx) + ty[:, x1] * fx


def _detect_scale(a, nsig):
    """Finds compact round peaks; returns x, y, flux."""
    med = ndi.median_filter(_tiles(a, 24, lambda b: np.median(b[::2, ::2])), 3, mode="nearest")
    r = a - _expand(med, a.shape)
    s = ndi.gaussian_filter(r, 1.2)
    dog = s - ndi.gaussian_filter(r, 4.0)
    noise = _tiles(dog, 48, lambda b: np.median(np.abs(b[::2, ::2])) * 1.4826)
    noise = np.maximum(ndi.median_filter(noise, 3, mode="nearest"), np.median(noise) * .5 + 1e-6)
    snr = dog / _expand(noise, a.shape)
    peak = (dog == ndi.maximum_filter(dog, 5)) & (snr > nsig)
    peak[:4] = peak[-4:] = False
    peak[:, :4] = peak[:, -4:] = False
    y, x = np.nonzero(peak)
    if len(x) > 6000:
        k = np.argsort(-dog[y, x])[:6000]
        y, x = y[k], x[k]
    if not len(x):
        return np.zeros((0, 3))
    # A star stands clear of its surroundings on every side; branches, ridges and edges do not.
    ang = np.arange(12) * np.pi / 6
    ring = ndi.map_coordinates(s, [y[:, None] + 5 * np.sin(ang), x[:, None] + 5 * np.cos(ang)], order=1, mode="nearest")
    ring = np.sort(ring, 1)
    top = s[y, x]
    base = ring[:, 5]
    keep = (top - ring[:, 9]) > .45 * (top - base)
    keep &= (top - base) > 0
    y, x = y[keep], x[keep]
    dy, dx = np.mgrid[-3:4, -3:4]
    inside = (dy * dy + dx * dx <= 10)
    cy, cx = y.astype(float), x.astype(float)
    win = np.clip(s[np.clip(y[:, None, None] + dy, 0, a.shape[0] - 1), np.clip(x[:, None, None] + dx, 0, a.shape[1] - 1)]
                  - base[keep][:, None, None], 0, None) * inside
    tot = win.sum((1, 2)) + 1e-9
    cy += (win * dy).sum((1, 2)) / tot
    cx += (win * dx).sum((1, 2)) / tot
    return np.stack([cx, cy, tot], 1)


def detect_stars(lum, nsig=5.0, limit=600):
    """Returns an (N, 3) array of x, y, flux in full-resolution pixels, brightest first."""
    n0 = max(1, int(np.ceil(max(lum.shape) / 2600)))
    found = []
    a = _bin(lum, n0)
    n = n0
    for _ in range(3):  # coarser passes pick up bloated, saturated stars
        if min(a.shape) < 60:
            break
        d = _detect_scale(a, nsig)
        d[:, :2] = (d[:, :2] + .5) * n - .5
        d[:, 2] *= (n / n0) ** 2
        found.append((d, n))
        a = _bin(a, 2)
        n *= 2
    if not found:
        return np.zeros((0, 3))
    from scipy.spatial import cKDTree
    out = found[0][0]
    for d, n in found[1:]:
        if not len(d):
            continue
        if not len(out):
            out = d
            continue
        near = cKDTree(d[:, :2]).query_ball_point(out[:, :2], 3.0 * n)
        used = np.zeros(len(d), bool)
        flux = out[:, 2].copy()
        # one coarse blob may cover several fine peaks: only its brightest peak inherits the flux
        for i in np.argsort(-out[:, 2]):
            for j in near[i]:
                if not used[j]:
                    used[j] = True
                    flux[i] = max(flux[i], d[j, 2])
        out = np.concatenate([np.column_stack([out[:, :2], flux]), d[~used]])
    return out[np.argsort(-out[:, 2])][:limit]
