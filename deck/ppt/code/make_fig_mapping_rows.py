"""Build the two-row version of fig1_2_mapping_direction.png (deck-only figure).

Why this exists
---------------
Slide 10 shows the document's forward/backward mapping figure. The figure is two
stacked rows separated by a band of pure white 180 px tall -- 15% of its height
-- and the page is height-limited, so that band alone caps the in-figure text at
about 15 px on the projector. Removing the band and stacking the two rows back
to back raises the usable scale to about 0.87, i.e. roughly 19 px of in-figure
text, which is what slide 10 uses.

What it does NOT do
-------------------
It does not redraw anything and it does not rescale anything: every pixel of
both rows is copied verbatim, only the blank band between them (plus the blank
edges) is dropped. The drawing therefore stays identical to the document's.

Input choice
------------
The input is the deck's own copy, not docs/img/: the deck copy has been trimmed
by hand at the edges, and this script should follow whatever trim is there. The
row bands are *detected*, never hard-coded, so re-trimming or re-rendering the
input cannot silently produce a crop that cuts through the drawing.

Run
---
    lectures\\.venv\\Scripts\\python.exe deck\\ppt\\code\\make_fig_mapping_rows.py
"""

from pathlib import Path

import numpy as np
from PIL import Image

# The deck directory, from this file: deck/ppt/code/ -> deck/ppt/
PPT = Path(__file__).resolve().parents[1]
SRC = PPT / "assets" / "img" / "fig1_2_mapping_direction.png"
DST = PPT / "assets" / "img" / "fig1_2_mapping_direction_rows.png"

INK = 220     # grey level below which a pixel counts as ink
MIN_INK = 3   # ink pixels in a row before that row counts as non-blank
PAD = 6       # blank pixels kept around each row block
GAP = 20      # blank pixels inserted between the two rows
MIN_SPLIT = 100   # the inter-row band must be at least this tall


def bands_of(ink_rows: np.ndarray) -> list[tuple[int, int]]:
    """Contiguous [start, stop] runs of rows that carry ink."""
    bands = []
    y, h = 0, len(ink_rows)
    while y < h:
        if ink_rows[y]:
            y0 = y
            while y < h and ink_rows[y]:
                y += 1
            bands.append((y0, y - 1))
        else:
            y += 1
    return bands


def main() -> None:
    gray = np.asarray(Image.open(SRC).convert("L"))
    h, w = gray.shape
    ink_rows = (gray < INK).sum(axis=1) >= MIN_INK
    bands = bands_of(ink_rows)
    if len(bands) < 3:
        raise SystemExit("%s: only %d ink band(s); not the expected two rows"
                         % (SRC.name, len(bands)))

    gaps = [(bands[i + 1][0] - bands[i][1] - 1, i) for i in range(len(bands) - 1)]
    gaps.sort(reverse=True)
    split_gap, after = gaps[0]
    if split_gap < MIN_SPLIT:
        raise SystemExit("%s: widest blank band is %d px, below the %d px the "
                         "row split needs" % (SRC.name, split_gap, MIN_SPLIT))
    if len(gaps) > 1 and split_gap < 1.5 * gaps[1][0]:
        raise SystemExit("%s: the widest blank band (%d px) is not clearly wider "
                         "than the next one (%d px); refusing to guess where the "
                         "rows split" % (SRC.name, split_gap, gaps[1][0]))

    top = (max(0, bands[0][0] - PAD), bands[after][1] + PAD + 1)
    bot = (max(0, bands[after + 1][0] - PAD), bands[-1][1] + PAD + 1)

    rgb = np.asarray(Image.open(SRC).convert("RGB"))
    blank = np.full((GAP, w, 3), 255, dtype=np.uint8)
    out = np.concatenate([rgb[top[0]:top[1]], blank, rgb[bot[0]:bot[1]]], axis=0)

    Image.fromarray(out).save(DST)
    print("input  %s  %dx%d" % (SRC.name, w, h))
    print("bands  " + ", ".join("%d-%d" % b for b in bands))
    print("split  blank band %d-%d (%d px)"
          % (bands[after][1] + 1, bands[after + 1][0] - 1, split_gap))
    print("rows   %d-%d (%d px), %d-%d (%d px), gap %d"
          % (top[0], top[1] - 1, top[1] - top[0],
             bot[0], bot[1] - 1, bot[1] - bot[0], GAP))
    print("wrote  %s  %dx%d (ratio %.3f)"
          % (DST.name, out.shape[1], out.shape[0], out.shape[1] / out.shape[0]))


if __name__ == "__main__":
    main()
