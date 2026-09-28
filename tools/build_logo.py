"""Make the web copies of the logo used by the site: a small "photocopied"
greyscale version (docs/logo/logo-photocopy.png) and a favicon
(docs/logo/favicon.png), from docs/logo/bioinformatics_logo.png.

The original (1254 px, 1.6 MB) stays untouched. The copy is what a
photocopier would do to it: grey levels only, harder contrast, toner grain,
a few stray specks, slightly soft edges. Seeded, so rebuilding gives the same
file.

Run in the Python image (Pillow comes with matplotlib):
    docker run --rm --user "$(id -u):$(id -g)" -v "$PWD":/work -w /work \
        learn-stats-py:1.0 python tools/build_logo.py
"""
from pathlib import Path

import numpy as np
from PIL import Image, ImageFilter

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "docs/logo/bioinformatics_logo.png"
OUT = ROOT / "docs/logo/logo-photocopy.png"
FAV = ROOT / "docs/logo/favicon.png"
SIZE = 360                       # 2x the largest size the page shows it at

rng = np.random.default_rng(7)
img = Image.open(SRC).convert("RGBA").resize((SIZE, SIZE), Image.LANCZOS)
alpha = np.asarray(img.getchannel("A"), float)
grey = np.asarray(img.convert("L"), float) / 255          # luminance, 0 black .. 1 white

# Copier tone curve: whites blow out, darks go darker, mid-tones stay grey.
tone = np.clip((grey - 0.12) / 0.78, 0, 1) ** 1.35
# Toner grain, strongest in the mid-tones where a copier dithers.
grain = rng.normal(0, 1, grey.shape) * 0.16 * (1 - np.abs(2 * tone - 1)) ** 0.7
# Sparse stray specks of toner, and a few dropouts in the dark areas.
specks = (rng.random(grey.shape) < 0.004) * -0.6
drops = (rng.random(grey.shape) < 0.003) * (tone < 0.3) * 0.5
copy = np.clip(tone + grain + specks + drops, 0, 1)

out = Image.fromarray((copy * 255).astype(np.uint8), "L")
out = out.filter(ImageFilter.GaussianBlur(0.45))            # toner bleed
a = Image.fromarray(alpha.astype(np.uint8), "L")
Image.merge("LA", (out, a)).save(OUT, optimize=True)
Image.merge("LA", (out, a)).resize((64, 64), Image.LANCZOS).save(FAV, optimize=True)
print(f"{OUT.relative_to(ROOT)} {OUT.stat().st_size // 1024} KB, {FAV.relative_to(ROOT)} {FAV.stat().st_size // 1024} KB")
