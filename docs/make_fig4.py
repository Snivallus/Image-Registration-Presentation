"""Build the two collage figures of chapter 1, section 4 (transformation models).

Naming follows the convention stated in README.md: `fig1_<section>_<english>.png`,
so both files written here start with `fig1_4_`.

Only the clinical panels of section 4 come from this script, and they are
collages of figures already extracted from the 1999 Rueckert paper -- the panels
are *not* redrawn, only re-arranged: the rows of running text that the PDF
extraction left above each panel are cropped off, and the panel letters are
redrawn large enough to read. The other four figures of section 4 (the affine
table, the rotation example, the local-affine figure, the thin-plate-spline
comparison) are quoted from the course material instead and are not written by
any script.
"""
from __future__ import annotations

from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "materials" / "reference" / "image" / "1999_rueckert"
OUT = Path(__file__).resolve().parent / "img"
OUT.mkdir(parents=True, exist_ok=True)


# ----------------------------------------------------------------- collage helpers
def _letter(im: Image.Image, text: str, xy=(10, 6), size=52,
            stroke: int = 3) -> None:
    """Panel letter in white with a black stroke.

    The collages are upscaled before the letters are drawn, so a size that
    would swamp a 392 px panel is what keeps the parenthesis from closing up.
    """
    d = ImageDraw.Draw(im)
    try:
        font = ImageFont.truetype("C:/Windows/Fonts/arialbd.ttf", size)
    except OSError:
        font = ImageFont.load_default()
    d.text(xy, text, font=font, fill="white", stroke_width=stroke,
           stroke_fill="black")


def _strip(im: Image.Image, top: int) -> Image.Image:
    """Drop the rows that carry the paper's own running text."""
    return im.crop((0, top, im.width, im.height))


def _hstack(images, gap=10, bg="white") -> Image.Image:
    w = sum(i.width for i in images) + gap * (len(images) - 1)
    h = max(i.height for i in images)
    out = Image.new("RGB", (w, h), bg)
    x = 0
    for im in images:
        out.paste(im, (x, (h - im.height) // 2))
        x += im.width + gap
    return out


def _vstack(images, gap=10, bg="white") -> Image.Image:
    w = max(i.width for i in images)
    h = sum(i.height for i in images) + gap * (len(images) - 1)
    out = Image.new("RGB", (w, h), bg)
    y = 0
    for im in images:
        out.paste(im, ((w - im.width) // 2, y))
        y += im.height + gap
    return out


# ------------------------------------------------------- section 4: the two collages
def fig_s4_before_registration() -> None:
    """The unregistered pair and its difference map: 1999 Rueckert figure 2."""
    panels = [_strip(Image.open(SRC / f).convert("RGB"), 68) for f in (
        "fig_02a_before_motion.png", "fig_02b_after_motion.png",
        "fig_02c_difference_no_registration.png")]
    GAP, S = 14, 3
    out = _hstack(panels, gap=GAP)
    out = out.resize((out.width * S, out.height * S), Image.LANCZOS)
    for k, s in enumerate(("(i)", "(ii)", "(iii)")):
        _letter(out, s, xy=(k * (panels[0].width + GAP) * S + 12, 8))
    out.save(OUT / "fig1_4_before_registration.png")
    print("wrote fig1_4_before_registration.png %s" % (out.size,))


def fig_s4_registration_progression() -> None:
    """Rigid / affine / nonrigid and their difference maps: 1999 figure 3."""
    top = [_strip(Image.open(SRC / f).convert("RGB"), 14) for f in (
        "fig_03a_rigid.png", "fig_03b_affine.png", "fig_03c_nonrigid.png")]
    bot = [_strip(Image.open(SRC / f).convert("RGB"), 14) for f in (
        "fig_03d_difference_rigid.png", "fig_03e_difference_affine.png",
        "fig_03f_difference_nonrigid.png")]
    GAP, S = 14, 3
    row_top, row_bot = _hstack(top, gap=GAP), _hstack(bot, gap=GAP)
    out, y_bot = _vstack([row_top, row_bot], gap=GAP), row_top.height + GAP
    out = out.resize((out.width * S, out.height * S), Image.LANCZOS)
    for k, s in enumerate(("(a)", "(b)", "(c)")):
        _letter(out, s, xy=(k * (top[0].width + GAP) * S + 12, 8))
    for k, s in enumerate(("(d)", "(e)", "(f)")):
        _letter(out, s, xy=(k * (bot[0].width + GAP) * S + 12, y_bot * S + 8))
    out.save(OUT / "fig1_4_registration_progression.png")
    print("wrote fig1_4_registration_progression.png %s" % (out.size,))


if __name__ == "__main__":
    fig_s4_before_registration()
    fig_s4_registration_progression()
