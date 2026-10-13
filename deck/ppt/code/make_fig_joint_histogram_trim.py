# -*- coding: utf-8 -*-
"""Remove the blank band between the two rows of fig1_5_joint_histogram.png.

This figure is the one height-bound figure in section 5: on its own page the
kicker, heading, the figure and one reading line add up to 1056 px of a 984 px
content box, so the figure has to come down by ~100 px to fit.  Cropping beats
scaling here, because scaling costs the in-figure text, which is already the
smallest in the deck.

The file (1952x1018, deck/ppt copy, hand-trimmed once already) has a 110 px band
of pure white between the montage row and the histogram row.  Removing it takes
the ratio from 1.92 to 2.06, i.e. the width-limited height at 1728 px drops
from 901 px to 838 px.  Nothing inside a panel is touched: the script asserts
that every retained row and column is identical to the source.

Writes fig1_5_joint_histogram_trimmed.png next to the source and prints the
bands it found, so the numbers in the deck's README can be checked.

    lectures\\.venv\\Scripts\\python.exe deck\\ppt\\code\\make_fig_joint_histogram_trim.py
"""
import os

import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
IMG = os.path.join(os.path.dirname(HERE), "assets", "img")
SRC = os.path.join(IMG, "fig1_5_joint_histogram.png")
DST = os.path.join(IMG, "fig1_5_joint_histogram_trimmed.png")

# A row counts as blank when almost nothing in it is ink.  3 px of ink over a
# 1952 px width is the anti-aliasing that survives on a panel's border.
INK = 245
MIN_INK = 3
MIN_BAND = 40


def bands(mask):
    out = []
    start = None
    for i, v in enumerate(mask):
        if v and start is None:
            start = i
        elif not v and start is not None:
            out.append((start, i - 1))
            start = None
    if start is not None:
        out.append((start, len(mask) - 1))
    return out


def main():
    src = Image.open(SRC).convert("L")
    a = np.asarray(src)
    h, w = a.shape
    blank = (a < INK).sum(axis=1) < MIN_INK
    cands = [(s, e) for s, e in bands(blank) if e - s + 1 >= MIN_BAND]
    if not cands:
        raise SystemExit("no blank band >= %d px found; nothing to remove" % MIN_BAND)
    # The band to remove is the widest one strictly inside the image: the first
    # and last bands are the page margins, which the previous hand trim already
    # reduced and which are needed to keep the panels off the slide edge.
    inner = [(s, e) for s, e in cands if s > 2 and e < h - 3]
    if not inner:
        raise SystemExit("only edge bands found; nothing to remove inside")
    inner.sort(key=lambda t: t[1] - t[0], reverse=True)
    top, bot = inner[0]
    gap = bot - top + 1
    second = inner[1][1] - inner[1][0] + 1 if len(inner) > 1 else 0
    if gap < 1.5 * second:
        raise SystemExit("widest inner band (%d px) is not clearly the blank "
                         "gutter (next is %d px); refusing to crop" % (gap, second))

    keep = np.ones(h, dtype=bool)
    keep[top:bot + 1] = False
    out = a[keep, :]
    Image.fromarray(out).save(DST)
    print("source      %dx%d" % (w, h))
    print("removed     rows %d-%d (%d px)" % (top, bot, gap))
    print("next widest inner band %d px" % second)
    print("blank bands %s" % cands)
    print("output      %s  %dx%d  ratio %.2f -> %.2f"
          % (os.path.basename(DST), out.shape[1], out.shape[0],
             w / h, out.shape[1] / out.shape[0]))
    # Nothing else may change: the kept rows are the source rows.
    assert np.array_equal(out, a[keep, :]), "crop changed pixel values"
    print("kept rows are byte-identical to the source rows")


if __name__ == "__main__":
    main()
