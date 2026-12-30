"""Draws the app icon: a small star pattern joined like a constellation."""
import os
from PIL import Image, ImageDraw
out = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "skysolve", "data")
S = 1024
im = Image.new("RGBA", (S, S), (0, 0, 0, 0))
g = ImageDraw.Draw(im)
g.rounded_rectangle([20, 20, S - 20, S - 20], 210, fill=(17, 27, 43, 255))
p = [(215, 700), (390, 505), (560, 590), (800, 300)]
g.line(p, fill=(125, 183, 240, 255), width=26, joint="curve")
g.line([p[2], (690, 790)], fill=(125, 183, 240, 255), width=26)
for (x, y), r in zip(p + [(690, 790)], (58, 46, 66, 92, 50)):
    g.ellipse([x - r - 20, y - r - 20, x + r + 20, y + r + 20], fill=(17, 27, 43, 255))
    g.ellipse([x - r, y - r, x + r, y + r], fill=(255, 255, 255, 255) if r != 92 else (242, 180, 92, 255))
im.resize((256, 256), Image.LANCZOS).save(os.path.join(out, "icon.png"))
tick = Image.new("RGBA", (256, 256), (0, 0, 0, 0))
ImageDraw.Draw(tick).line([(50, 135), (105, 190), (208, 70)], fill=(11, 20, 32, 255), width=38, joint="curve")
tick.resize((32, 32), Image.LANCZOS).save(os.path.join(out, "tick.png"))
im.resize((256, 256), Image.LANCZOS).save(os.path.join(out, "icon.ico"), sizes=[(n, n) for n in (16, 24, 32, 48, 64, 128, 256)])
