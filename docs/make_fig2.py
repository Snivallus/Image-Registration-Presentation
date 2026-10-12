"""Build the figures for chapter 2 (sections 2.1-2.5).

Self-drawn panels use matplotlib; the rest are montages of the source figures in
materials/reference/image/. Panel letters are white with a black stroke, matching
part 1, and never clash within a section.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "materials" / "reference" / "image"
OUT = Path(__file__).resolve().parent / "img"
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": ["Microsoft YaHei", "SimHei", "DejaVu Sans"],
    "mathtext.fontset": "cm",
    "axes.unicode_minus": False,
})


def panel_letter(img: Image.Image, text: str, xy=(6, 4), size=26) -> None:
    """Draw a panel letter in white with a black stroke."""
    d = ImageDraw.Draw(img)
    try:
        font = ImageFont.truetype("C:/Windows/Fonts/arialbd.ttf", size)
    except OSError:
        font = ImageFont.load_default()
    d.text(xy, text, font=font, fill="white",
           stroke_width=2, stroke_fill="black")


def hstack(images, gap=8, bg="white"):
    w = sum(i.width for i in images) + gap * (len(images) - 1)
    h = max(i.height for i in images)
    out = Image.new("RGB", (w, h), bg)
    x = 0
    for im in images:
        out.paste(im, (x, (h - im.height) // 2))
        x += im.width + gap
    return out


# ----------------------------------------------------------------- 2.1, self-drawn
def _basis(t):
    """The four cubic B-spline pieces, evaluated pointwise."""
    t = np.asarray(t, dtype=float)
    t2, t3 = t * t, t * t * t
    return np.stack([(1 - t) ** 3 / 6, (3 * t3 - 6 * t2 + 4) / 6,
                     (-3 * t3 + 3 * t2 + 3 * t + 1) / 6, t3 / 6])


def _shifted(t, s):
    """Basis of anchor s evaluated at t.

    Support [s-2, s+2]. Inside cell k (t in [k, k+1]) the tap for anchor s uses
    piece l = s - k + 1, which is exactly the <=4-tap structure the text uses.
    """
    out = np.zeros_like(np.asarray(t, dtype=float))
    for k in range(int(np.floor(t.min())) - 2, int(np.ceil(t.max())) + 2):
        m = (t >= k) & (t < k + 1)
        if not m.any():
            continue
        l = s - k + 1
        if 0 <= l <= 3:
            out[m] = _basis(t[m] - k)[l]
    return out


def fig_bspline():
    t = np.linspace(0, 1, 400)
    B = _basis(t)

    fig, ax = plt.subplots(1, 2, figsize=(10.6, 4.0))

    for l in range(4):
        ax[0].plot(t, B[l], lw=1.8, label=rf"$B_{l}(t)$")
    ax[0].set_xlabel(r"单元内归一化坐标 $t$")
    ax[0].set_ylabel("基函数取值")
    ax[0].set_title(r"(a) 四段三次 B 样条基，$\sum_{l=0}^{3}B_l(t)\equiv1$",
                    fontsize=11)
    ax[0].legend(fontsize=9, ncol=2)
    ax[0].grid(alpha=0.3)
    ax[0].set_xlim(0, 1)
    ax[0].set_ylim(0, 0.72)

    tt = np.linspace(-1.6, 2.6, 1200)
    for s in (-1, 0, 1, 2):
        ax[1].plot(tt, _shifted(tt, s), lw=1.8, label=rf"锚点 ${s}$")
    ax[1].axvspan(0, 1, color="0.86", zorder=0)
    ax[1].text(0.5, 0.70, "单元 $k$", ha="center", fontsize=10)
    ax[1].set_xlabel(r"锚点坐标（单位：格宽 $h$）")
    ax[1].set_title(r"(b) 单元 $k$ 的 $4$ 个 tap：锚点 $k-1,\dots,k+2$",
                    fontsize=11)
    ax[1].legend(fontsize=9, ncol=2)
    ax[1].grid(alpha=0.3)
    ax[1].set_xlim(-1.6, 2.6)
    ax[1].set_ylim(0, 0.80)

    fig.tight_layout()
    fig.savefig(OUT / "fig2_1_bspline_basis.png", dpi=170)
    plt.close(fig)
    print("wrote fig2_1_bspline_basis.png")


# ----------------------------------------------------------------- source montages
def fig_2_1_comparison():
    im = Image.open(SRC / "1999_rueckert"
                    / "table_01_02_registration_error_and_radiologist_ranking.png")
    im = im.convert("RGB")
    # the two tables sit side by side; label them
    half = im.width // 2
    left = im.crop((0, 0, half, im.height))
    right = im.crop((half, 0, im.width, im.height))
    panel_letter(left, "(a)")
    panel_letter(right, "(a)")
    out = hstack([left, right], gap=24)
    out.save(OUT / "fig2_1_metric_comparison.png")
    print(f"wrote fig2_1_metric_comparison.png {out.size}")


def fig_2_2_optimization():
    names = ["fig_07a_ssd_versus_iterations.jpg", "fig_07b_ssd_versus_time.jpg",
             "fig_07c_warping_index_versus_iterations.jpg",
             "fig_07d_warping_index_versus_time.jpg"]
    ims = [Image.open(SRC / "2003_kybic" / n).convert("RGB") for n in names]
    letters = ["(a)", "(b)", "(c)", "(d)"]
    for im, s in zip(ims, letters):
        panel_letter(im, s)
    top = hstack(ims[:2], gap=14)
    bot = hstack(ims[2:], gap=14)
    w = max(top.width, bot.width)
    out = Image.new("RGB", (w, top.height + bot.height + 14), "white")
    out.paste(top, ((w - top.width) // 2, 0))
    out.paste(bot, ((w - bot.width) // 2, top.height + 14))
    out.save(OUT / "fig2_2_optimization.png")
    print(f"wrote fig2_2_optimization.png {out.size}")


def fig_2_4_active_passive():
    im = Image.open(SRC / "2001_schnabel"
                    / "fig_02_active_passive_control_points.jpg").convert("RGB")
    im = im.resize((im.width * 2, im.height * 2), Image.LANCZOS)
    im.save(OUT / "fig2_4_active_passive.png")
    print(f"wrote fig2_4_active_passive.png {im.size}")


def fig_2_4_uniform_vs_nonuniform():
    a = Image.open(SRC / "2001_schnabel"
                   / "fig_06d_uniform_nonrigid_10_5mm_roi.jpg").convert("RGB")
    b = Image.open(SRC / "2001_schnabel"
                   / "fig_06e_nonuniform_entropy_roi.jpg").convert("RGB")
    panel_letter(a, "(a)")
    panel_letter(b, "(b)")
    out = hstack([a, b], gap=16)
    out.save(OUT / "fig2_4_uniform_vs_nonuniform.png")
    print(f"wrote fig2_4_uniform_vs_nonuniform.png {out.size}")


def fig_2_5_deformations():
    names = [("fig_02a_deformation_method_a_folding.jpg", "(a)"),
             ("fig_02b_deformation_method_b.jpg", "(b)"),
             ("fig_02c_deformation_method_c.jpg", "(c)")]
    ims = []
    for n, s in names:
        im = Image.open(SRC / "2006_rueckert" / n).convert("RGB")
        panel_letter(im, s)
        ims.append(im)
    out = hstack(ims, gap=14)
    out.save(OUT / "fig2_5_deformations.png")
    print(f"wrote fig2_5_deformations.png {out.size}")


def fig_2_5_similarity_index():
    im = Image.open(SRC / "2006_rueckert"
                    / "fig_03_similarity_index_chart.jpg").convert("RGB")
    im.save(OUT / "fig2_5_similarity_index.png")
    print(f"wrote fig2_5_similarity_index.png {im.size}")


if __name__ == "__main__":
    fig_bspline()
    fig_2_1_comparison()
    fig_2_2_optimization()
    fig_2_4_active_passive()
    fig_2_4_uniform_vs_nonuniform()
    fig_2_5_deformations()
    fig_2_5_similarity_index()
