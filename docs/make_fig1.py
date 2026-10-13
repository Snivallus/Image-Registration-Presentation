"""Build every figure of `docs/ch1_registration_basics.md` that the repository
draws itself, as opposed to quoting.

Every written file is named `fig1_<section>_<english>.png`: the number is the
section the figure sits in, so section 4's figures are all `fig1_4_*`.

  fig1_1_registration_concept.png      (a) the fixed image, (b) the moving image,
                                       (c) I_m o T -- the moving image read at
                                       the fixed grid points through a real warp
  fig1_1_registration_categories.png   the three registration categories of
                                       section 1, three rows of two panels
  fig1_2_mapping_direction.png         section 2: forward mapping (scan the input
                                       pixels) against backward mapping (scan the
                                       output grid points), same T both ways
  fig1_3_*                             section 3: interpolation structure, the
                                       chronometer comparison, the displacement
                                       field of the square-to-circle example
  fig1_4_tps_kernel.png                section 4.3.1, self-drawn: the thin-plate
                                       kernel s(d) = d^2 log d, as a profile and
                                       as a radial kernel about one control point
  fig1_4_tps_warp.png                  section 4.3.1, self-drawn: a square bent
                                       onto its circumcircle by a 17-point TPS,
                                       with the control-point displacements and
                                       both components of the displacement field
  fig1_4_before_registration.png       section 4: collage of the unregistered
  fig1_4_registration_progression.png  section 4: collages of the three
                                       registration stages and their differences

The two collages reproduce panels of the 1999 Rueckert paper -- they are
*re-arranged*, not redrawn: the running text that the PDF extraction left above
each panel is cropped off and the panel letters are drawn large enough to read.
The clinical images themselves are untouched. The other section 4 figures (the
affine table, the local-affine grid, and the rotation/interpolation pair cropped
out of the textbook) are all quoted.  The two TPS figures replace an earlier
TPS/FFD comparison that was withdrawn for looking bad (README section 2.2).

Every figure can be rebuilt on its own with `--only <tag>`, where the tag is the
part of the file name after `fig1_`: `--only 4_before_registration`.

The warp of the first figure is computed with the real kernel
(lectures/ffd_registration.py), so the deformed grid is a genuine tensor-product
cubic B-spline deformation in the frame of materials/notation_guide.md 1.5
(x along the columns, y = h - row upwards, channel 0 = u1, channel 1 = u2, and a
positive displacement makes the *content* move the other way). The lattice is
not hand-tuned: it is the least-squares fit of the intended deformation on the
very same basis, which reproduces the affine part exactly (linear reproduction)
and leaves only the local residual to approximate.

What the intended deformation is, exactly. Let C be the "reference content": an
axis-aligned grid plus a triangle centred at c with vertex up, sized to have the
same area as the disk of radius R (its circumradius is R * sqrt(pi / (9 sqrt(3) /
4)) and its inradius half that). The moving image is C seen through a rigid
motion A (8 degrees about c plus a 36 px shift), and the fixed image is that
disk. The warp is T = A o M with

    M(q) = c + [1 + alpha (s(theta) - 1) w(|q - c|)] (q - c),
    s(theta) = R_tri(theta) / R,   R_tri(theta) = rho / max_k cos(theta - theta_k)

the radial map that carries the disk onto the triangle, blended back to the
identity outside the disk (alpha = 1 is the exact map). Then

    I_m o T (x) = C(M(x)),

so the red content of the result is exactly the disk, and the grid shows M^-1:
the triangle's flat edges are stretched outwards onto the circle while its
corners are held. Read the other way round, the visible motion is the triangle
being bent into the disk -- which is what section 1's first paragraph says
registration does.

The collage crops figures already extracted from the reference papers under
materials/reference/image/. Nothing is downloaded and no source image is
redrawn; the sources are named in the collage functions below.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Circle, Rectangle
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import gaussian_filter

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "lectures"))
import ffd_registration as K  # noqa: E402  (needs the path above)

OUT = Path(__file__).resolve().parent / "img"
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": ["Microsoft YaHei", "SimHei", "DejaVu Sans"],
    "mathtext.fontset": "cm",
    "axes.unicode_minus": False,
})

# ------------------------------------------------------------------ first figure
# The figure is drawn at 600 px per panel; the warp itself runs on a 1200 px
# canvas so that a rotated and shifted sampling position (T can leave the window
# by up to ~210 px) never falls outside the moving image, which warp() would
# otherwise clamp to its border row/column.
WIN = 600
EXT = 1200
RECT = (EXT - WIN) // 2          # rows/cols of the window inside the extended canvas
N_CELL = 20                      # control cells across the extended canvas, h = 60 px
SCALE = 8                        # the lattice fit runs on a EXT/SCALE canvas

C = np.array([300.0, 300.0])     # window centre, in window coordinates (x right, y up)
R_DISK = 198.0                   # fixed image: blue disk
RHO = R_DISK * np.sqrt(np.pi / (9.0 * np.sqrt(3.0) / 4.0)) / 2.0   # triangle inradius
THETA = np.deg2rad(8.0)          # rigid part of the moving image
SHIFT = np.array([36.0, -24.0])
ALPHA = 1.0                      # 1.0 = the triangle is carried exactly onto the disk
BLEND = 200.0                    # the shape morph fades out between R_DISK and R_DISK+BLEND
BLUR = 18.0                      # smoothing of the creased part of the target field, in px
GRID_H = 100.0                   # grid spacing of the moving image
AA = 1.5                         # anti-aliasing width, in pixels

FIXED_RGB = np.array([0.16, 0.42, 0.80])
MOVING_RGB = np.array([0.82, 0.13, 0.14])
GRID_RGB = np.array([0.80, 0.80, 0.80])
BACK_RGB = np.array([1.0, 1.0, 1.0])
FILL_ALPHA = 0.32

NORMAL_ANGLES = np.deg2rad([30.0, 150.0, 270.0])   # outward normals, vertex up
NORMALS = np.stack([np.cos(NORMAL_ANGLES), np.sin(NORMAL_ANGLES)], axis=-1)


def _line_cov(dist: np.ndarray, half: float) -> np.ndarray:
    """Coverage of a stripe of half-width `half`, from a distance-to-axis array."""
    return np.clip((half + 0.5 * AA - dist) / AA, 0.0, 1.0)


def _inside_cov(sdf: np.ndarray) -> np.ndarray:
    """Coverage of a region given a signed distance that is positive inside."""
    return np.clip(sdf / AA + 0.5, 0.0, 1.0)


def _grid_cov(x: np.ndarray, y: np.ndarray, half: float = 1.1) -> np.ndarray:
    """Coverage of an axis-aligned grid of spacing GRID_H."""
    dx = np.abs(np.mod(x + 0.5 * GRID_H, GRID_H) - 0.5 * GRID_H)
    dy = np.abs(np.mod(y + 0.5 * GRID_H, GRID_H) - 0.5 * GRID_H)
    return np.maximum(_line_cov(dx, half), _line_cov(dy, half))


def _triangle_sdf(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Signed distance to the reference triangle (centre C, vertex up).

    Positive inside: the triangle is the intersection of the three half-planes
    n_k . (q - c) <= rho, whose outward normals sit at 30, 150 and 270 degrees.
    """
    d = np.stack([x - C[0], y - C[1]], axis=-1)
    return np.min(RHO - d @ NORMALS.T, axis=-1)


def _rigid(p: np.ndarray) -> np.ndarray:
    """A: reference-content position -> position inside the moving image."""
    d = p - C
    cs, sn = np.cos(THETA), np.sin(THETA)
    return C + np.stack([cs * d[..., 0] - sn * d[..., 1],
                         sn * d[..., 0] + cs * d[..., 1]], axis=-1) + SHIFT


def _rigid_inv(p: np.ndarray) -> np.ndarray:
    """A^-1: position inside the moving image -> reference-content position."""
    d = p - C - SHIFT
    cs, sn = np.cos(-THETA), np.sin(-THETA)
    return C + np.stack([cs * d[..., 0] - sn * d[..., 1],
                         sn * d[..., 0] + cs * d[..., 1]], axis=-1)


def _falloff(r: np.ndarray) -> np.ndarray:
    """1 inside the disk, smoothly down to 0 at R_DISK + BLEND."""
    t = np.clip((r - R_DISK) / BLEND, 0.0, 1.0)
    return 1.0 - t * t * (3.0 - 2.0 * t)


def _morph(p: np.ndarray) -> np.ndarray:
    """M: the disk is carried onto the triangle (see the module docstring)."""
    d = p - C
    r = np.hypot(d[..., 0], d[..., 1])
    th = np.arctan2(d[..., 1], d[..., 0])
    cos_max = np.max(np.cos(th[..., None] - NORMAL_ANGLES[None, None, :]), axis=-1)
    s = 1.0 + ALPHA * (RHO / (R_DISK * cos_max) - 1.0) * _falloff(r)
    return C + d * s[..., None]


def _affine_u(p: np.ndarray) -> np.ndarray:
    """Displacement of A alone, i.e. the rigid part of the intended map."""
    d = p - C
    cs, sn = np.cos(THETA), np.sin(THETA)
    rot = np.stack([cs * d[..., 0] - sn * d[..., 1],
                    sn * d[..., 0] + cs * d[..., 1]], axis=-1)
    return rot + SHIFT - d


def _target_u(p: np.ndarray) -> np.ndarray:
    """Intended displacement T(p) - p, in pixels, at reference coordinates p."""
    return _rigid(_morph(p)) - p


def _world(size: int, scale: float = 1.0):
    """World coordinates (x right, y up) of every pixel of a `size` canvas.

    Pixel (row, col) sits at (col, size - row) in the canvas frame, so the
    window centre lands at the middle of the canvas for any scale.
    """
    off = (size - WIN / scale) / 2.0
    cols = np.arange(size)[None, :] - off
    rows = (size - np.arange(size))[:, None] - off
    return np.broadcast_to(cols, (size, size)).astype(float), \
        np.broadcast_to(rows, (size, size)).astype(float)


def _content(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """The reference content C at reference coordinates (x, y)."""
    cov_g = _grid_cov(x, y) * 0.85
    sdf = _triangle_sdf(x, y)
    cov_f = _inside_cov(sdf) * FILL_ALPHA
    cov_e = _line_cov(np.abs(sdf), 2.0)

    rgb = np.broadcast_to(BACK_RGB, x.shape + (3,)).copy()
    rgb = rgb * (1.0 - cov_g)[..., None] + GRID_RGB * cov_g[..., None]
    rgb = rgb * (1.0 - cov_f)[..., None] + MOVING_RGB * cov_f[..., None]
    return rgb * (1.0 - cov_e)[..., None] + MOVING_RGB * cov_e[..., None]


def _fixed_image() -> np.ndarray:
    """The fixed image: a solid blue disk on a white background."""
    x, y = _world(EXT)
    cov = _inside_cov(R_DISK - np.hypot(x - C[0], y - C[1]))
    win = slice(RECT, RECT + WIN)
    rgb = np.broadcast_to(BACK_RGB, (EXT, EXT, 3)).copy()
    rgb = rgb * (1.0 - cov)[..., None] + FIXED_RGB * cov[..., None]
    return rgb[win, win]


def _fit_lattice(n: int, shape: tuple[int, int], target: np.ndarray) -> np.ndarray:
    """Least-squares lattice for a target displacement field.

    The field is linear in the control displacements -- disp = sum_i phi_i c_i
    per channel, with phi_i the tensor-product B-spline basis of anchor i -- so
    the fit is one linear least-squares problem. The impulse responses phi_i are
    taken from the kernel itself, which is what keeps the figure honest: the
    lattice really is the best approximation of the intended deformation on the
    basis the kernel evaluates.
    """
    size = n + 1 + 2 * K.RING
    n_anchor = size * size
    design = np.empty((shape[0] * shape[1], n_anchor))
    for k in range(n_anchor):
        impulse = np.zeros((size, size, 2))
        impulse.reshape(-1, 2)[k, 0] = 1.0
        design[:, k] = K.displacement_field(impulse, shape)[..., 0].ravel()
    sol, *_ = np.linalg.lstsq(design, target.reshape(-1, 2), rcond=None)
    lattice = np.zeros((size, size, 2))
    lattice.reshape(-1, 2)[:] = sol
    return lattice


def fig_registration_concept() -> None:
    # ---- the moving image, on the extended canvas -----------------------
    x, y = _world(EXT)
    ref = _rigid_inv(np.stack([x, y], axis=-1))
    moving = _content(ref[..., 0], ref[..., 1])

    # ---- the FFD lattice: fit at 1/SCALE, then scale up ------------------
    # M is a max of three cosines, so its displacement has a crease along the
    # triangle's vertex directions. The rigid part is exactly representable
    # (linear reproduction), so only the local residual is smoothed, with a
    # kernel well under one cell; without that, a smooth B-spline fit of a
    # creased field overshoots right at the crease and prints three spikes.
    coarse = EXT // SCALE
    xc, yc = _world(coarse, scale=SCALE)
    q_full = np.stack([xc, yc], axis=-1) * SCALE
    residual = _target_u(q_full) - _affine_u(q_full)
    residual = gaussian_filter(residual, sigma=(BLUR / SCALE, BLUR / SCALE, 0.0))
    target = (_affine_u(q_full) + residual) / SCALE
    lattice = _fit_lattice(N_CELL, (coarse, coarse), target) * SCALE
    disp = K.displacement_field(lattice, (EXT, EXT))

    # ---- the result: the moving image read at the fixed grid points ------
    warped = np.stack([K.warp(moving[..., ch], disp) for ch in range(3)], axis=-1)

    win = slice(RECT, RECT + WIN)
    panels = [_fixed_image(),
              np.clip(moving[win, win], 0.0, 1.0),
              np.clip(warped[win, win], 0.0, 1.0)]

    print(f"  max |u| = {np.hypot(*np.moveaxis(disp, -1, 0)).max():6.1f} px, "
          f"cell h = {EXT / N_CELL:.0f} px, "
          f"folded pixels = {100 * K.folding_ratio(disp):.4f}% "
          f"(min det J = {K.jacobian(disp).min():.3f})")

    # ---- draw ------------------------------------------------------------
    # Note the braces around the subscript: mathtext accepts \mathrm{f} but not
    # the LaTeX-style \mathrm f that the prose uses.
    titles = ["(a) 固定图像 $I_{\\mathrm{f}}$",
              "(b) 浮动图像 $I_{\\mathrm{m}}$",
              "(c) 形变后的 $I_{\\mathrm{m}}\\circ T$"]
    fig, axes = plt.subplots(1, 3, figsize=(9.4, 3.9), dpi=200)
    fig.subplots_adjust(left=0.012, right=0.988, top=0.855, bottom=0.095, wspace=0.05)
    for ax, img, title in zip(axes, panels, titles):
        ax.imshow(img, extent=[0, WIN, 0, WIN], origin="upper",
                  interpolation="nearest")
        ax.set_xlim(0, WIN)
        ax.set_ylim(0, WIN)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(title, fontsize=12.5)
        for side in ax.spines.values():
            side.set_edgecolor("0.72")
            side.set_linewidth(0.8)

    # (c) also carries the fixed image's disk as a dashed outline, so that the
    # reader can judge how far the warp got without holding three panels in mind.
    axes[2].add_patch(Circle((C[0], C[1]), R_DISK, fill=False, edgecolor="#1f4fbf",
                             linewidth=1.4, linestyle=(0, (5, 4)), zorder=3))

    fig.savefig(OUT / "fig1_1_registration_concept.png", dpi=200,
                facecolor="white")
    plt.close(fig)
    print("wrote fig1_1_registration_concept.png")


# --------------------------------------------------------------- second figure
# Row label, then (file, letter, side label, pixels to crop off the top).
CAT_ROWS = [
    ("① 同一受试者不同时间", [
        ("1999_rueckert/fig_02a_before_motion.png", "(a)", "第一次扫描", 0),
        ("1999_rueckert/fig_02b_after_motion.png", "(b)", "第二次扫描", 0),
    ]),
    ("② 不同模态", [
        ("2001_schnabel/fig_05a_post_implant_ct_electrodes.jpg", "(c)", "CT", 0),
        ("2001_schnabel/fig_05b_ct_contours_on_mr_rigid.jpg", "(d)", "MR", 0),
    ]),
    ("③ 不同受试者", [
        ("2003_kybic/fig_04b_atlas_mri_without_labels.jpg", "(e)", "图谱", 26),
        ("2003_kybic/fig_04c_sample_test_slice.jpg", "(f)", "受试者", 26),
    ]),
]
SRC = ROOT / "materials" / "reference" / "image"
PANEL_H = 380
LETTER_FX = [pe.withStroke(linewidth=2.6, foreground="black")]


def _trim_white(im: Image.Image, tol: int = 246) -> Image.Image:
    """Drop the near-white frame some of the cropped paper figures carry."""
    a = np.asarray(im.convert("L"))
    rows = np.where(a.min(axis=1) < tol)[0]
    cols = np.where(a.min(axis=0) < tol)[0]
    if len(rows) and len(cols):
        box = (int(cols[0]), int(rows[0]), int(cols[-1]) + 1, int(rows[-1]) + 1)
        im = im.crop(box)
    return im


def _load(path: str, crop_top: int) -> Image.Image:
    im = Image.open(SRC / path).convert("RGB")
    if crop_top:
        im = im.crop((0, crop_top, im.width, im.height))
    im = _trim_white(im)
    scale = PANEL_H / im.height
    return im.resize((max(1, round(im.width * scale)), PANEL_H), Image.LANCZOS)


def fig_registration_categories() -> None:
    fig = plt.figure(figsize=(7.9, 8.5), dpi=160)
    grid = fig.add_gridspec(3, 3, width_ratios=[1.5, 2.6, 2.6],
                            left=0.012, right=0.985, top=0.985, bottom=0.052,
                            hspace=0.30, wspace=0.05)
    for row, (label, entries) in enumerate(CAT_ROWS):
        ax_label = fig.add_subplot(grid[row, 0])
        ax_label.axis("off")
        ax_label.text(0.98, 0.5, label, ha="right", va="center", fontsize=12)
        for col, (path, letter, side, crop_top) in enumerate(entries):
            ax = fig.add_subplot(grid[row, col + 1])
            ax.imshow(np.asarray(_load(path, crop_top)))
            ax.set_xticks([])
            ax.set_yticks([])
            for side_spine in ax.spines.values():
                side_spine.set_visible(False)
            ax.add_patch(Rectangle((0, 0), 1, 1, transform=ax.transAxes,
                                   fill=False, edgecolor="0.72", linewidth=0.9))
            ax.text(0.035, 0.975, letter, transform=ax.transAxes, ha="left",
                    va="top", fontsize=15, color="white",
                    path_effects=LETTER_FX, zorder=5)
            ax.text(0.5, -0.045, side, transform=ax.transAxes, ha="center",
                    va="top", fontsize=11, color="0.25")
    fig.savefig(OUT / "fig1_1_registration_categories.png", dpi=160,
                facecolor="white")
    plt.close(fig)
    print("wrote fig1_1_registration_categories.png")


# ------------------------------------------------- second figure (section 2)
# An 8x8 patch of the moving image, drawn at UNIT pixels per image pixel. The
# two rows show the same pair of frames -- input on the left, output on the
# right in both rows -- and the same deformation T, traversed in opposite
# directions: the arrows of the forward row leave every input pixel centre for
# its landing point q with T(q) = p, the arrows of the backward row leave every
# output cell centre for its sampling position T(x). The arrow direction is
# therefore the whole point of the figure: it flips between the two rows.
#
# T is a real cubic B-spline field on the kernel's lattice. T itself is the
# similarity map of the example (rotate THETA2 about the frame centre, scale by
# SCALE2, offset by SHIFT2); because that map is affine, writing its value at
# every anchor into the lattice reproduces it exactly -- the linear reproduction
# identity, the same one the prose uses to say FFD contains every affine map.
# A similarity is the textbook case that produces both artefacts of forward
# mapping at once: the landing lattice is oblique to the output cells, so some
# cells receive two input pixels and others none. A pure compression or shear
# does not do it -- both keep the lattice aligned with the cells, so every cell
# still receives exactly one point.
UNIT = 40                        # pixels per patch pixel
NPATCH = 8                       # patch size, in pixels
MARGIN2 = 2                      # canvas margin around the patch, in patch pixels
CANVAS2 = NPATCH + 2 * MARGIN2   # canvas size, in patch pixels
N_LATTICE2 = 6                   # control cells across the canvas, h = 2 patch pixels
THETA2 = np.deg2rad(6.0)         # rotation of the mapping (max |u| = 0.88 px here)
SCALE2 = 1.0                     # isotropic scale of the mapping
SHIFT2 = np.array([0.25, 0.25])  # offset of the mapping at the frame centre
GAP2 = 3.2                       # gap between the input frame and the output frame
MOVING_EDGE = "#c03030"
FIXED_EDGE = "#1f4fbf"
MARK = "#d97706"
NEAREST_C = "#b03030"            # one colour per interpolation method, used by both
LINEAR_C = "#1f4fbf"             # the structure figure and the reader's memory
CUBIC_C = "#1f8a4c"
BSPLINE_C = "#7b52ab"


def _patch_image() -> np.ndarray:
    """The input patch: a dark letter T on a light background."""
    img = np.full((NPATCH, NPATCH, 3), 0.93)
    img[0, :] = 0.20             # the top bar
    img[1:, 3:5] = 0.20          # the stem
    return img


def _mapping_lattice() -> np.ndarray:
    """The control lattice of T (see the note above the constants)."""
    lattice = K.new_lattice(N_LATTICE2)
    centre = NPATCH / 2.0
    rot = SCALE2 * np.array([[np.cos(THETA2), -np.sin(THETA2)],
                             [np.sin(THETA2), np.cos(THETA2)]])
    for iy in range(lattice.shape[0]):
        for ix in range(lattice.shape[1]):
            # anchor (ix - RING, iy - RING) sits at 2 patch pixels per anchor
            patch = np.array([2.0 * (ix - K.RING) - MARGIN2,
                              2.0 * (iy - K.RING) - MARGIN2])
            lattice[iy, ix] = (centre + rot @ (patch - centre) + SHIFT2
                               - patch) * UNIT
    return lattice


def _field_at(lattice: np.ndarray, points: np.ndarray) -> np.ndarray:
    """The lattice's displacement at arbitrary canvas coordinates.

    Same tensor product as K.displacement_field, only evaluated at the points we
    ask for instead of on a pixel grid: the split of (x, y) into a cell index and
    an in-cell coordinate, and the anchor index arithmetic, are that function's.
    """
    n = lattice.shape[0] - 1 - 2 * K.RING
    step = CANVAS2 * UNIT / n
    cell = np.floor(points / step).astype(int)
    wx = K.cubic_bspline_weights(points[..., 0] / step - cell[..., 0])
    wy = K.cubic_bspline_weights(points[..., 1] / step - cell[..., 1])
    size = lattice.shape[0]
    out = np.zeros(points.shape)
    for l in range(4):
        for k in range(4):
            ix = np.clip(cell[..., 0] - 1 + K.RING + l, 0, size - 1)
            iy = np.clip(cell[..., 1] - 1 + K.RING + k, 0, size - 1)
            out += (wy[k] * wx[l])[..., None] * lattice[iy, ix]
    return out


def _canvas_from_patch(patch: np.ndarray) -> np.ndarray:
    """Patch coordinates (0..NPATCH, y up) -> canvas coordinates."""
    return (patch + MARGIN2) * UNIT


def _map(lattice: np.ndarray, patch: np.ndarray) -> np.ndarray:
    """T: patch coordinates of the output frame -> sampling position in the input."""
    canvas = _canvas_from_patch(patch)
    return (canvas + _field_at(lattice, canvas)) / UNIT - MARGIN2


def _unmap(lattice: np.ndarray, patch: np.ndarray, rounds: int = 12) -> np.ndarray:
    """T^-1: landing point in the output frame -> the input pixel that lands there.

    Fixed-point iteration x <- q - u(x); the offset and the checkerboard keep
    |grad u| well below 1, so it converges in a few rounds.
    """
    canvas = _canvas_from_patch(patch)
    x = canvas.copy()
    for _ in range(rounds):
        x = canvas - _field_at(lattice, x)
    return x / UNIT - MARGIN2


def _cell_of(points: np.ndarray) -> np.ndarray:
    """The (column, row) index of the unit output cell holding each point."""
    return np.floor(points).astype(int)


def fig_mapping_direction() -> None:
    lattice = _mapping_lattice()

    # input pixel centres, and the lattice of the output frame
    rows, cols = np.mgrid[0:NPATCH, 0:NPATCH]
    sources = np.stack([cols + 0.5, NPATCH - rows - 0.5], axis=-1).astype(float)
    sources = sources.reshape(-1, 2)
    landing = _unmap(lattice, sources)                    # forward: p -> T^-1(p)
    samples = _map(lattice, sources.copy())               # backward: x -> T(x)

    cells = _cell_of(landing)
    inside = np.all((cells >= 0) & (cells < NPATCH), axis=-1)
    counts = np.zeros((NPATCH, NPATCH), dtype=int)
    for cx, cy in cells[inside]:
        counts[cy, cx] += 1

    # one overlap and one hole, both as close to the frame centre as possible:
    # a hole on the border is the trivial one (nothing was pushed into the frame),
    # and a hole right next to the overlap would make the two notes collide
    centre = (NPATCH - 1) / 2.0
    def _dist(a, b, c, d):
        return (a - c) ** 2 + (b - d) ** 2

    interior = [c for c in ((x, y) for y in range(1, NPATCH - 1)
                            for x in range(1, NPATCH - 1)) if counts[c[1], c[0]] == 0]
    overlap = min(((x, y) for y in range(NPATCH) for x in range(NPATCH)
                   if counts[y, x] == 2),
                  key=lambda c: _dist(*c, centre, centre))
    if interior:
        hole = max(interior, key=lambda c: _dist(*c, *overlap))
    else:
        hole = min(((x, y) for y in range(NPATCH) for x in range(NPATCH)
                    if counts[y, x] == 0), key=lambda c: _dist(*c, centre, centre))
    print(f"  forward mapping: {counts.max()} pixels in one cell at most, "
          f"{int((counts == 0).sum())} empty cells out of {NPATCH * NPATCH}; "
          f"overlap at {overlap}, hole at {hole}")

    # the pair of input pixels that collide in `overlap`
    pair = [i for i in range(len(landing)) if tuple(cells[i]) == overlap]
    # one output cell whose sampling position sits between four input pixels
    inner = np.all((samples > 0.5) & (samples < NPATCH - 0.5), axis=-1)
    pick = int(min(np.where(inner)[0],
                   key=lambda i: _dist(*np.floor(samples[i]).astype(int),
                                       centre, centre)))
    neighbours = np.floor(samples[pick] - 0.5).astype(int)   # lower-left of the 4

    # ---- draw -----------------------------------------------------------
    fig, axes = plt.subplots(2, 1, figsize=(11.0, 8.0), dpi=150)
    fig.subplots_adjust(left=0.005, right=0.995, top=0.93, bottom=0.015, hspace=0.04)
    x0, x1 = 0.0, NPATCH + GAP2
    for ax in axes:
        ax.set_xlim(-4.2, x1 + NPATCH + 7.2)
        ax.set_ylim(-2.1, NPATCH + 1.5)
        ax.set_aspect("equal")
        ax.axis("off")

    def frame(ax, origin, image=None, edge=FIXED_EDGE):
        """One 8x8 frame: pixel content (or a blank fixed lattice) and its edge."""
        ax.add_patch(Rectangle((origin, 0), NPATCH, NPATCH, facecolor="white",
                               edgecolor=edge, linewidth=1.8, zorder=2))
        if image is not None:
            ax.imshow(image, extent=[origin, origin + NPATCH, 0, NPATCH],
                      origin="upper", interpolation="nearest", zorder=3)
        for k in range(1, NPATCH):
            ax.plot([origin + k] * 2, [0, NPATCH], color="0.82", lw=0.6, zorder=4)
            ax.plot([origin, origin + NPATCH], [k] * 2, color="0.82", lw=0.6, zorder=4)

    def arrow(ax, start, end, color="0.35", lw=0.7, scale=7, zorder=5):
        ax.annotate("", xy=end, xytext=start, zorder=zorder,
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=lw,
                                    mutation_scale=scale, shrinkA=0, shrinkB=0))

    def dot(ax, point, color, size, edge=None):
        ax.plot([point[0]], [point[1]], marker="o", ms=size, color=color,
                markeredgecolor=edge or "none",
                markeredgewidth=0.6 if edge else 0.0, zorder=8)

    patch = _patch_image()

    # ---- row 0: forward mapping -----------------------------------------
    # Its arrows start at the input pixel centres, so they are drawn *under* the
    # patch: the part inside the input frame is then hidden by the pixels being
    # scanned, and what remains visible is the fan crossing the gap, with the
    # right slope because the invisible end is still on the pixel centre.
    ax = axes[0]
    frame(ax, x0, image=patch, edge=MOVING_EDGE)
    frame(ax, x1, edge=FIXED_EDGE)
    for i in range(len(sources)):
        if inside[i]:
            arrow(ax, (x0 + sources[i, 0], sources[i, 1]),
                  (x1 + landing[i, 0], landing[i, 1]), zorder=2.5)
            dot(ax, (x1 + landing[i, 0], landing[i, 1]), FIXED_EDGE, 1.8)
    for i in pair:
        arrow(ax, (x0 + sources[i, 0], sources[i, 1]),
              (x1 + landing[i, 0], landing[i, 1]), color=MARK, lw=1.5, scale=10,
              zorder=6)
        ax.add_patch(Rectangle((x0 + sources[i, 0] - 0.5, sources[i, 1] - 0.5), 1, 1,
                               fill=False, edgecolor=MARK, linewidth=1.4, zorder=9))
    ax.add_patch(Rectangle((x1 + overlap[0], overlap[1]), 1, 1, fill=False,
                           edgecolor=MARK, linewidth=2.0, zorder=9))
    ax.add_patch(Rectangle((x1 + hole[0], hole[1]), 1, 1, facecolor="none",
                           hatch="////", edgecolor=MARK, linewidth=1.2, zorder=9))
    ax.text(x1 + NPATCH + 0.35, NPATCH - 0.3,
            "两个输入像素落到同一格:\n需要额外决定如何合并灰度", color=MARK,
            fontsize=10.5, ha="left", va="top")
    ax.plot([x1 + overlap[0] + 1.0, x1 + NPATCH + 0.25],
            [overlap[1] + 0.5, NPATCH - 0.85], color=MARK, lw=0.8, zorder=9)
    ax.text(x1 + NPATCH + 0.35, hole[1] + 1.1,
            "空洞: 没有输入像素落到这里", color=MARK, fontsize=10.5,
            ha="left", va="center")
    ax.plot([x1 + hole[0] + 1.0, x1 + NPATCH + 0.25], [hole[1] + 0.5] * 2,
            color=MARK, lw=0.8, zorder=9)
    ax.text(-4.0, NPATCH - 0.2, "① 正向映射\n扫描输入像素", fontsize=12,
            ha="left", va="top")
    ax.text(-4.0, NPATCH - 3.3,
            "每个输入像素算出\n它在输出格上的落点", fontsize=9.5, color="0.35",
            ha="left", va="top")

    # ---- row 1: backward mapping ----------------------------------------
    # Same trick as row 0, mirrored: the arrows start on the output cell centres
    # (visible, the output frame is empty) and are hidden once they enter the
    # input frame, so every sampling position is marked with a dot instead.
    ax = axes[1]
    frame(ax, x0, image=patch, edge=MOVING_EDGE)
    frame(ax, x1, image=None, edge=FIXED_EDGE)
    for i in range(len(sources)):
        arrow(ax, (x1 + sources[i, 0], sources[i, 1]),
              (x0 + samples[i, 0], samples[i, 1]), zorder=2.5)
        dot(ax, (x1 + sources[i, 0], sources[i, 1]), FIXED_EDGE, 1.8)
        # white face with a dark edge: the sample can sit on a dark pixel of the
        # patch, where a grey dot would vanish
        dot(ax, (x0 + samples[i, 0], samples[i, 1]), "white", 2.2, edge="0.25")
    for dx in (0, 1):
        for dy in (0, 1):
            ax.add_patch(Rectangle((x0 + neighbours[0] + dx, neighbours[1] + dy), 1, 1,
                                   fill=False, edgecolor=MARK, linewidth=1.4, zorder=9))
    arrow(ax, (x1 + sources[pick, 0], sources[pick, 1]),
          (x0 + samples[pick, 0], samples[pick, 1]), color=MARK, lw=1.5, scale=10,
          zorder=6)
    dot(ax, (x0 + samples[pick, 0], samples[pick, 1]), MARK, 5)
    ax.text(x0 + neighbours[0] + 1.0, -1.95,
            "内插: 取样位置不在格点上, 取相邻 4 个输入像素加权", color=MARK,
            fontsize=10.5, ha="center", va="bottom")
    ax.plot([x0 + samples[pick, 0]] * 2, [neighbours[1] - 0.05, -1.75],
            color=MARK, lw=0.8, zorder=9)
    ax.text(x1 + NPATCH + 0.35, NPATCH - 0.3,
            "每个输出格恰好取一次:\n既不重叠, 也不留空洞", color="0.25",
            fontsize=10.5, ha="left", va="top")
    ax.text(-4.0, NPATCH - 0.2, "② 反向映射\n扫描输出格点", fontsize=12,
            ha="left", va="top")
    ax.text(-4.0, NPATCH - 3.3,
            "每个格点算出它在\n输入图像里的位置", fontsize=9.5, color="0.35",
            ha="left", va="top")

    # ---- column headers, once for both rows ------------------------------
    for origin, text in ((x0, "浮动图像 $I_{\\mathrm{m}}$ (输入)"),
                         (x1, "固定图像 $I_{\\mathrm{f}}$ (输出)")):
        xf = fig.transFigure.inverted().transform(
            axes[0].transData.transform((origin + NPATCH / 2, 0)))[0]
        fig.text(xf, 0.965, text, ha="center", va="top", fontsize=12)

    fig.savefig(OUT / "fig1_2_mapping_direction.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_2_mapping_direction.png")


# ------------------------------------------------ third figure set (section 3)
# (i) fig1_3_interpolation_methods.png     the three methods in structure: the
#     sampling geometry, the three kernels, one step edge reconstructed
# (ii) fig1_3_interpolation_comparison.png the textbook's chronometer example
#     re-run on its own source scan (data/DIP 2.20(a) ... .tif) instead of being
#     cropped out of the book page: area-average downsample 13x, then upsample
#     with each of the three methods
# (iii) fig1_3_displacement_fields.png     the square-to-circle deformation of the
#     last paragraph as its two displacement components, with the two shapes as
#     insets, so that the example is visible inside section 3 itself
CHRONO = ROOT / "data" / "DIP 2.20(a) (chronometer 3600x2808).tif"
DOWN3 = 13                        # downsample factor (the book: 2136 -> 165)
CROP3 = 160 * DOWN3               # 2080 px crop, so the reduced image is 160x160
VIEW3 = 520                       # display size of one panel (crop / 4, box filter)
ZOOM3 = (0.10, 0.35, 0.33, 0.58)  # zoom region, fractions of the crop (l, r, b, t)


def _kernel_table(t: np.ndarray) -> dict:
    """The four kernels: nearest, linear, cubic convolution, cubic B-spline."""
    a = np.abs(t)
    return {
        "nearest": (a <= 0.5).astype(float),
        "linear": np.maximum(0.0, 1.0 - a),
        # the W(t) of the prose: 1.5|t|^3 - 2.5|t|^2 + 1 with negative lobes
        "cubic": np.where(a <= 1.0, 1.5 * a ** 3 - 2.5 * a ** 2 + 1.0,
                          np.where(a < 2.0,
                                   -0.5 * a ** 3 + 2.5 * a ** 2 - 4.0 * a + 2.0, 0.0)),
        "bspline": np.where(a <= 1.0, 2.0 / 3.0 - a ** 2 + a ** 3 / 2.0,
                            np.where(a < 2.0, (2.0 - a) ** 3 / 6.0, 0.0)),
    }


def fig_interpolation_methods() -> None:
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.3), dpi=150)
    fig.subplots_adjust(left=0.045, right=0.995, top=0.82, bottom=0.13, wspace=0.22)

    # ---- (a) sampling geometry ------------------------------------------
    ax = axes[0]
    s = 6                                     # a 6x6 lattice of sample values
    for k in range(s):
        ax.plot([k, k], [0, s - 1], color="0.9", lw=0.8, zorder=1)
        ax.plot([0, s - 1], [k, k], color="0.9", lw=0.8, zorder=1)
    pts = np.arange(s)
    ax.plot(np.tile(pts, s), np.repeat(pts, s), "o", ms=3.2, color="0.55", zorder=2)
    pt = np.array([2.62, 2.35])
    x0, y0 = int(np.floor(pt[0])), int(np.floor(pt[1]))
    # the 4x4 = 16 taps of the cubic kernel: the lattice points (x0-1 .. x0+2)^2
    ax.add_patch(Rectangle((x0 - 1, y0 - 1), 3, 3, fill=False, edgecolor=CUBIC_C,
                           linewidth=1.4, linestyle=(0, (5, 3)), zorder=3))
    # the cubic B-spline reads the same 4x4 neighbourhood, but of coefficients
    # solved from every lattice value rather than of the values themselves
    ax.plot(np.tile(np.arange(x0 - 1, x0 + 3), 4),
            np.repeat(np.arange(y0 - 1, y0 + 3), 4), "D", ms=4.6,
            markerfacecolor="none", markeredgecolor=BSPLINE_C, zorder=5)
    ax.add_patch(Rectangle((x0, y0), 1, 1, fill=False, edgecolor=LINEAR_C,
                           linewidth=2.0, zorder=4))
    for dx in (0, 1):
        for dy in (0, 1):
            ax.plot([x0 + dx], [y0 + dy], marker="o", ms=7.5, color=LINEAR_C,
                    zorder=5)
    ax.plot([round(pt[0])], [round(pt[1])], marker="s", ms=8, color=NEAREST_C,
            zorder=5)
    ax.plot(*pt, marker="*", ms=16, color="black", zorder=7)
    ax.annotate("", xy=(x0, pt[1]), xytext=pt, zorder=7,
                arrowprops=dict(arrowstyle="<->", color="0.35", lw=1.0))
    ax.annotate("", xy=(pt[0], y0), xytext=pt, zorder=7,
                arrowprops=dict(arrowstyle="<->", color="0.35", lw=1.0))
    ax.text(x0 + 0.5 * (pt[0] - x0), pt[1] - 0.30, r"${\mathrm{d}}x$",
            ha="center", va="top")
    ax.text(pt[0] + 0.12, y0 + 0.5 * (pt[1] - y0), r"${\mathrm{d}}y$", va="center")
    ax.text(pt[0] - 0.18, pt[1] + 0.20, r"$\mathbf{x}$", fontsize=12, ha="right",
            va="bottom")
    ax.text(x0 + 0.42, y0 - 0.26, r"$(x_0,y_0)$", fontsize=10, ha="center",
            va="top")
    ax.text(x0 + 1.25, y0 + 0.88, "双线性 (4 点)", color=LINEAR_C, fontsize=10.5,
            ha="left", va="center")
    ax.plot([x0 + 1.0, x0 + 1.2], [y0 + 0.5, y0 + 0.82], color=LINEAR_C, lw=0.9)
    ax.text(x0 + 1.25, y0 + 0.08, "最邻近 (1 点)", color=NEAREST_C, fontsize=10.5,
            ha="left", va="center")
    ax.text(x0 - 0.95, y0 + 2.35, "双三次 (16 点)", color=CUBIC_C, fontsize=10.5,
            ha="left", va="bottom")
    ax.text(x0 - 1.15, y0 - 1.45, "三次 B 样条: 同一 $4\\times4$ 支撑,\n"
            "但取的是系数 (须先由格点值解出)",
            color=BSPLINE_C, fontsize=9.5, ha="left", va="top")
    ax.set_xlim(-0.7, s - 0.25)
    ax.set_ylim(y0 - 3.6, s + 0.35)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("(a) 采样几何", fontsize=12)

    # ---- (b) the kernels -------------------------------------------------
    ax = axes[1]
    t = np.linspace(-2.2, 2.2, 900)
    ker = _kernel_table(t)
    ax.plot(t, ker["nearest"], color=NEAREST_C, lw=1.8, label="最邻近 (方波)")
    ax.plot(t, ker["linear"], color=LINEAR_C, lw=1.8, label="双线性 (三角核)")
    ax.plot(t, ker["cubic"], color=CUBIC_C, lw=1.8, label="双三次 $W(t)$")
    ax.plot(t, ker["bspline"], color=BSPLINE_C, lw=1.6, ls=(0, (5, 3)),
            label="三次 B 样条核")
    ax.axhline(0, color="0.8", lw=0.8)
    ax.axvline(0, color="0.8", lw=0.8)
    ax.set_xlabel("离格点的距离 $t$ (单位: 格宽)")
    ax.set_ylabel("权重")
    ax.set_title("(b) 三种方法的权重核", fontsize=12)
    ax.legend(fontsize=9, loc="upper right")
    ax.grid(alpha=0.25)

    # ---- (c) one step edge reconstructed ---------------------------------
    ax = axes[2]
    samples = np.array([0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0])
    xs = np.linspace(0.0, len(samples) - 1.0, 700)
    idx = np.clip(np.rint(xs).astype(int), 0, len(samples) - 1)
    near = samples[idx]
    lin = np.empty_like(xs)
    cub = np.empty_like(xs)
    bsp = np.empty_like(xs)
    # cubic B-spline interpolation solves for the coefficients first: the
    # interpolation condition is (c_{k-1} + 4 c_k + c_{k+1}) / 6 = s_k, with the
    # missing neighbour at either end reflected onto the sample itself
    m = len(samples)
    mat = np.zeros((m, m))
    for k in range(m):
        mat[k, k] = 4.0 / 6.0
        mat[k, max(k - 1, 0)] += 1.0 / 6.0
        mat[k, min(k + 1, m - 1)] += 1.0 / 6.0
    coeff = np.linalg.solve(mat, samples)
    for i, xv in enumerate(xs):
        k = int(np.floor(xv))
        d = xv - k
        k0, k1 = min(k, len(samples) - 1), min(k + 1, len(samples) - 1)
        lin[i] = (1 - d) * samples[k0] + d * samples[k1]
        taps = np.arange(k - 1, k + 3)
        tap = np.clip(taps, 0, len(samples) - 1)
        ker = _kernel_table(xv - taps)
        cub[i] = np.sum(ker["cubic"] * samples[tap])
        bsp[i] = np.sum(ker["bspline"] * coeff[tap])
    ax.plot(xs, near, color=NEAREST_C, lw=1.8, label="最邻近: 阶梯")
    ax.plot(xs, lin, color=LINEAR_C, lw=1.8, label="双线性: 斜坡")
    ax.plot(xs, cub, color=CUBIC_C, lw=1.8, label="双三次: 平滑, 有过冲")
    ax.plot(xs, bsp, color=BSPLINE_C, lw=1.8, ls=(0, (5, 3)),
            label="三次 B 样条: $C^2$, 更光滑")
    ax.plot(np.arange(len(samples)), samples, "o", ms=6, color="black", zorder=5,
            label="格点上的采样值")
    ax.axhline(1, color="0.8", lw=0.8, ls=":")
    ax.axhline(0, color="0.8", lw=0.8, ls=":")
    ax.annotate("过冲", xy=(4.25, 1.09), xytext=(5.0, 1.32), fontsize=10,
                arrowprops=dict(arrowstyle="->", color="0.3", lw=0.9))
    ax.annotate("下冲", xy=(3.8, -0.09), xytext=(2.1, -0.35), fontsize=10,
                arrowprops=dict(arrowstyle="->", color="0.3", lw=0.9))
    ax.set_xlabel("位置 (单位: 格宽)")
    ax.set_ylabel("灰度")
    ax.set_title("(c) 一条台阶边上的重建", fontsize=12)
    ax.set_ylim(-0.5, 1.5)
    ax.legend(fontsize=8.5, loc="center right")
    ax.grid(alpha=0.25)

    fig.savefig(OUT / "fig1_3_interpolation_methods.png", dpi=150,
                facecolor="white")
    plt.close(fig)
    print("wrote fig1_3_interpolation_methods.png")


def _chrono_crop() -> Image.Image:
    """The 2080 px crop of the chronometer scan that the example works on."""
    img = Image.open(CHRONO).convert("L")
    g = np.asarray(img)
    dark = g < 190
    rows = np.where(dark.any(axis=1))[0]
    cols = np.where(dark.any(axis=0))[0]
    cy = (rows[0] + rows[-1]) // 2
    cx = (cols[0] + cols[-1]) // 2
    half = CROP3 // 2
    r0 = int(np.clip(cy - half, 0, g.shape[0] - CROP3))
    c0 = int(np.clip(cx - half, 0, g.shape[1] - CROP3))
    return img.crop((c0, r0, c0 + CROP3, r0 + CROP3))


def fig_interpolation_comparison() -> None:
    crop = _chrono_crop()
    small = crop.resize((CROP3 // DOWN3, CROP3 // DOWN3), Image.BOX)
    names = [("(a) 最邻近", Image.NEAREST), ("(b) 双线性", Image.BILINEAR),
             ("(c) 双三次", Image.BICUBIC)]
    l, r, b, t = ZOOM3
    box = (int(l * CROP3), int((1 - t) * CROP3), int(r * CROP3), int((1 - b) * CROP3))
    zoom_size = box[2] - box[0]
    print(f"  chronometer: crop {crop.size} -> {small.size} (box filter) -> back "
          f"with three methods; zoom box {box}")

    fig, axes = plt.subplots(2, 3, figsize=(11.4, 7.9), dpi=150)
    fig.subplots_adjust(left=0.055, right=0.995, top=0.93, bottom=0.03,
                        wspace=0.05, hspace=0.09)
    for col, (title, resample) in enumerate(names):
        big = small.resize((CROP3, CROP3), resample)
        top = big.resize((VIEW3, VIEW3), Image.BOX)
        ax = axes[0, col]
        ax.imshow(np.asarray(top), cmap="gray", vmin=0, vmax=255)
        ax.add_patch(Rectangle((box[0] / 4, (CROP3 - box[3]) / 4),
                               zoom_size / 4, zoom_size / 4, fill=False,
                               edgecolor="#d97706", linewidth=1.4))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(title, fontsize=12)
        bottom = big.crop(box)
        ax2 = axes[1, col]
        ax2.imshow(np.asarray(bottom), cmap="gray", vmin=0, vmax=255)
        ax2.set_xticks([])
        ax2.set_yticks([])
        for side in list(ax.spines.values()) + list(ax2.spines.values()):
            side.set_edgecolor("0.72")
            side.set_linewidth(0.8)
    axes[0, 0].set_ylabel("整幅\n(原始尺寸)", fontsize=11.5)
    axes[1, 0].set_ylabel("局部放大\n(框出区域, 1:1)", fontsize=11.5)
    fig.savefig(OUT / "fig1_3_interpolation_comparison.png", dpi=150,
                facecolor="white")
    plt.close(fig)
    print("wrote fig1_3_interpolation_comparison.png")


def fig_displacement_fields() -> None:
    """Square -> circle, drawn as its two displacement components."""
    n = 141
    half = 50.0                      # the square is 100 x 100 px
    ticks = np.linspace(-half, half, n)
    X, Y = np.meshgrid(ticks, ticks)
    R = np.hypot(X, Y)
    th = np.arctan2(Y, X)
    p = 8.0                          # smooth max, so the surfaces have no crease
    r_square = (np.abs(np.cos(th)) ** p + np.abs(np.sin(th)) ** p) ** (-1.0 / p)
    r_circle = half * 2.0 / np.sqrt(np.pi)      # equal area
    # r_square is in units of the half-side, so the circle's radius divided by
    # the square's radius is the radial scale the map applies on that ray
    scale = np.where(R > 0, r_circle / (r_square * half), 1.0)
    U1 = (scale - 1.0) * X
    U2 = (scale - 1.0) * Y
    print(f"  square -> circle: radius {r_circle:.1f} px, displacement "
          f"[{min(U1.min(), U2.min()):.1f}, {max(U1.max(), U2.max()):.1f}] px")

    fig = plt.figure(figsize=(11.0, 4.9), dpi=150)
    outer = fig.add_gridspec(1, 3, width_ratios=[0.80, 1.5, 1.5],
                             left=0.055, right=0.99, top=0.90, bottom=0.10,
                             wspace=0.08)
    inner = outer[0].subgridspec(2, 1, hspace=0.34)
    lim = 62.0
    for row, (shape, label) in enumerate([("square", "(i) 方块"),
                                          ("circle", "(ii) 弯成的圆")]):
        ax = fig.add_subplot(inner[row])
        if shape == "square":
            ax.add_patch(Rectangle((-half, -half), 2 * half, 2 * half,
                                   facecolor="0.78", edgecolor="none"))
        else:
            ax.add_patch(Circle((0.0, 0.0), r_circle, facecolor="0.78",
                                edgecolor="none"))
        ax.axhline(0, color="0.25", lw=0.8, zorder=3)
        ax.axvline(0, color="0.25", lw=0.8, zorder=3)
        ax.plot([0], [0], "o", ms=3, color="0.15", zorder=4)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect("equal")
        ax.set_xticks([-50, 0, 50])
        ax.set_yticks([-50, 0, 50])
        ax.tick_params(labelsize=7, pad=1)
        ax.set_ylabel("$y$ (像素)", fontsize=8.5, labelpad=0)
        ax.set_title(label, fontsize=10.5, pad=3)
        if row == 0:
            ax.set_xticklabels([])
            ax.annotate("原点", xy=(0, 0), xytext=(5, 7), textcoords="offset points",
                        fontsize=8.5)
        else:
            ax.set_xlabel("$x$ (像素)", fontsize=8.5, labelpad=0)
        for side in ax.spines.values():
            side.set_edgecolor("0.72")
            side.set_linewidth(0.8)

    for col, (U, label) in enumerate([(U1, "(a) 水平方向位移 $u_1$"),
                                      (U2, "(b) 垂直方向位移 $u_2$")]):
        ax = fig.add_subplot(outer[col + 1], projection="3d")
        lim = max(abs(U1).max(), abs(U2).max())
        ax.plot_surface(X, Y, U, cmap="coolwarm", vmin=-lim, vmax=lim,
                        rstride=3, cstride=3, linewidth=0.15, edgecolor="0.55",
                        antialiased=True, alpha=0.95)
        ax.set_xlabel("$x$ (像素)", fontsize=9.5, labelpad=-2)
        ax.set_ylabel("$y$ (像素)", fontsize=9.5, labelpad=0)
        ax.set_zlabel("位移 (像素)", fontsize=9.5, labelpad=-4)
        ax.set_zlim(-lim * 1.15, lim * 1.15)
        ax.tick_params(labelsize=7.5, pad=-1)
        ax.view_init(elev=26, azim=-66)
        ax.set_title(label, fontsize=12, pad=-8)

    fig.savefig(OUT / "fig1_3_displacement_fields.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_3_displacement_fields.png")


# ------------------------------------------------- section 4.3.1: the TPS figures
# Two figures for the radial-basis part of section 4:
#
#   fig1_4_tps_kernel.png   the kernel s(d) = d^2 log d of the thin-plate spline:
#                           (a) the 1-D profile, (b) the same kernel radial about
#                           one control point
#   fig1_4_tps_warp.png     a square bent onto a circle by TPS: (a) the source
#                           with the 17 control points and their displacements,
#                           (b) the warped content, (c)(d) the forward
#                           displacement field split into its two components
#
# This is a re-design: an earlier TPS/FFD comparison figure was withdrawn for
# looking bad (README section 2.2), and the old figure is not reused here.
#
# The configuration of fig1_4_tps_warp, and why exactly this one.  The source is
# an inscribed square (half-side S) and the target is its circumcircle
# (R = S*sqrt(2)).  The 4 corners of an inscribed square already LIE on that
# circle, so they cannot move; the other 12 boundary control points (5 per side)
# each slide radially outward onto the circle, the edge midpoints furthest of all
# (0.414 S).  Measured on the resulting fit:
#
#   * the interpolation is exact: max |T(phi_i) - phi_i'| = 1.1e-15 in double
#     precision, i.e. the fit solves its own linear system to machine zero;
#   * the map does not fold anywhere: det J_T in [0.284, 2.606] over the box
#     [-2S, 2S]^2, and the minimum sits at the corners, not at the edge midpoints;
#   * 5 points per side are needed for the square's image to read as a circle.
#     With 3 per side (9 control points) the outline is an octagon with bowed
#     edges, off the circle by 0.079 R; with 5 per side it is off by 0.015 R.
#   * the centre control point must NOT be moved.  Nudging it by just 0.35 S
#     folds the map (det J_T falls to -0.388, 2.9% of the domain inverted).  That
#     is a real property of TPS, not a bug, and it is the reason section 6 has to
#     introduce the bending energy and the displacement bound; but a figure meant
#     to be read at a glance must not fold, so the centre stays put.
#
# The two displacement surfaces show the FORWARD field w(x) = T^{-1}(x) - x, not
# the map T itself.  Section 1.3 defines the displacement as u = T(x) - x, and
# that is what fig1_3_displacement_fields.png plots; here the forward field is the
# one that agrees with the arrows in panel (a) and with what panel (b) shows the
# content doing, and mixing the two directions inside one figure is worse than
# departing from the general definition in a figure whose caption says so.  T is
# inverted by Newton's method with the analytic Jacobian below (6 iterations to
# machine precision: 4.1e-1 -> 1.7e-6 -> 7.3e-12 -> 3.6e-15).  The print in this
# function reports the residual so that a regression cannot pass unnoticed.
class TPS:
    """Thin-plate spline through n corresponding point pairs.

    sigma(d) = 0.5 d^2 log d, i.e. half of the sigma(d) = d^2 log(d) that
    section 4.3.1 writes: the 1/2 is the usual convention and it keeps
    sigma'(d) = d log d + d/2, but it changes nothing about the shape.  A point
    pair (phi_i, phi_i') contributes the constraint T(phi_i) = phi_i', and the
    affine part A x + t absorbs whatever linear trend is left over.
    """

    def __init__(self, phi: np.ndarray, phi_prime: np.ndarray) -> None:
        phi = np.asarray(phi, float)
        phi_prime = np.asarray(phi_prime, float)
        n = len(phi)
        d = np.hypot(phi[:, None, 0] - phi[None, :, 0], phi[:, None, 1] - phi[None, :, 1])
        K = 0.5 * d * d * np.log(np.where(d > 0, d, 1.0))
        M = np.zeros((n + 3, n + 3))
        M[:n, :n] = K
        M[:n, n:] = np.column_stack([np.ones(n), phi])
        M[n:, :n] = M[:n, n:].T
        sol = np.linalg.solve(M, np.vstack([phi_prime, np.zeros((3, 2))]))
        self.phi = phi
        self.B = sol[:n]
        self.a0, self.ax, self.ay = sol[n], sol[n + 1], sol[n + 2]

    def _kernel(self, p: np.ndarray):
        d = np.hypot(p[..., None, 0] - self.phi[None, :, 0],
                     p[..., None, 1] - self.phi[None, :, 1])
        return d, 0.5 * d * d * np.log(np.where(d > 0, d, 1.0))

    def __call__(self, p: np.ndarray) -> np.ndarray:
        """T(p), shape (..., 2) for p of shape (..., 2)."""
        p = np.asarray(p, float)
        _, sig = self._kernel(p)
        return np.stack([self.a0[0] + self.ax[0] * p[..., 0] + self.ay[0] * p[..., 1]
                         + sig @ self.B[:, 0],
                         self.a0[1] + self.ax[1] * p[..., 0] + self.ay[1] * p[..., 1]
                         + sig @ self.B[:, 1]], axis=-1)

    def jacobian(self, p: np.ndarray) -> np.ndarray:
        """dT/dp, shape (..., 2, 2), row i = the derivative of component i.

        Verified against central differences (max relative deviation 7e-10) --
        the Newton inversion in `inverse` depends on this being right, and a
        transposed Jacobian still *looks* plausible while making Newton crawl.
        """
        p = np.asarray(p, float)
        d, _ = self._kernel(p)
        d = np.where(d > 0, d, 1.0)
        ds = 0.5 * d * (2.0 * np.log(d) + 1.0)          # d sigma / d d
        ux = (p[..., None, 0] - self.phi[None, :, 0]) / d
        uy = (p[..., None, 1] - self.phi[None, :, 1]) / d
        gx = np.stack([ds * ux @ self.B[:, 0], ds * ux @ self.B[:, 1]], axis=-1)
        gy = np.stack([ds * uy @ self.B[:, 0], ds * uy @ self.B[:, 1]], axis=-1)
        return np.stack([np.stack([self.ax[0] + gx[..., 0], self.ay[0] + gy[..., 0]], -1),
                         np.stack([self.ax[1] + gx[..., 1], self.ay[1] + gy[..., 1]], -1)],
                        axis=-2)

    def det_jacobian(self, p: np.ndarray) -> np.ndarray:
        J = self.jacobian(p)
        return J[..., 0, 0] * J[..., 1, 1] - J[..., 0, 1] * J[..., 1, 0]

    def inverse(self, q: np.ndarray, iterations: int = 20):
        """T^{-1}(q) by Newton, plus the final residual.

        Starting from q itself, which is within the basin everywhere on the
        canvas; the reported residual is checked by the caller so that a bad fit
        or a folded map cannot quietly produce a wrong picture.
        """
        q = np.asarray(q, float)
        p = q.copy()
        for _ in range(iterations):
            r = self(p) - q
            if np.abs(r).max() < 1e-13:
                break
            J = self.jacobian(p)
            det = J[..., 0, 0] * J[..., 1, 1] - J[..., 0, 1] * J[..., 1, 0]
            det = np.where(np.abs(det) < 1e-12, 1e-12, det)
            p = p - np.stack([(J[..., 1, 1] * r[..., 0] - J[..., 0, 1] * r[..., 1]) / det,
                              (-J[..., 1, 0] * r[..., 0] + J[..., 0, 0] * r[..., 1]) / det],
                             axis=-1)
        return p, float(np.abs(self(p) - q).max())


def tps_square_to_circle(m: int = 5) -> tuple[np.ndarray, np.ndarray, float]:
    """An inscribed square's boundary, and the same points pushed onto its
    circumcircle.  m is the number of points per side (m = 5 -> 17 points).

    Returns (phi, phi_prime, half_side); the target radius is sqrt(2) * half_side.
    """
    half = 1.0
    R = half * np.sqrt(2.0)
    pts = []
    for k in range(m):
        u = -half + 2.0 * half * k / (m - 1)
        pts += [(u, half), (half, -u), (-u, -half), (-half, u)]
    phi = np.unique(np.round(np.array(pts, float), 12), axis=0)   # corners listed twice
    phi = np.vstack([phi, [[0.0, 0.0]]])
    phi_prime = phi.copy()
    r = np.hypot(phi[:, 0], phi[:, 1])
    moving = r > 0
    phi_prime[moving] = phi[moving] * (R / r[moving])[:, None]
    return phi, phi_prime, half


TPS_BLOBS = [
    # (name, centre in half-sides (x right, y up), RGB).  Deliberately NOT
    # symmetric about the axes: a blob set that is symmetric under x -> -x or
    # y -> -y cannot reveal a mirrored warp.  These three positions are what make
    # `_tps_blob_report` a real test instead of a tautology.
    ("red", (0.00, 0.00), (0.85, 0.22, 0.20)),
    ("blue", (-0.55, 0.52), (0.16, 0.36, 0.80)),
    ("green", (0.52, -0.55), (0.15, 0.55, 0.30)),
]

TPS_FOLD_DELTA = 1.5
"""How far the centre control point moves up in fig1_4_tps_folding, in half-sides.

Measured thresholds for this 17-point configuration (det J_T over [-1.8, 1.8]^2):
delta = 1.0 still gives det min +0.128; delta = 1.2 gives -0.124 with 5.2% of the
square inverted; delta = 1.5 gives -0.653 with 18.7% inverted, centred at
(0, +0.75).  So folding here needs a displacement of roughly one half-side -- much
more than the "0.35" that an earlier, buggy probe appeared to show (that probe
moved a corner instead of the centre, because np.unique had re-ordered the
points).  1.5 is chosen for a fold that is unmistakable at a glance without the
whole square turning inside out.
"""


def _tps_source_image(n: int, half: float, lim: float):
    """The content that gets bent: a 9 x 9 grid inside the square, plus three
    shapes so that the deformation is readable in the interior and not only on
    the boundary.  Returned as an RGB array over [-lim, lim]^2 plus its extent."""
    t = np.linspace(-lim, lim, n)
    X, Y = np.meshgrid(t, t)
    img = np.ones((n, n, 3))
    inside = (np.abs(X) <= half) & (np.abs(Y) <= half)
    img[inside] = np.array([0.93, 0.95, 0.985])
    for g in np.linspace(-half, half, 9):
        img[(np.abs(X - g) < 0.007 * lim) & inside] = np.array([0.66, 0.66, 0.72])
        img[(np.abs(Y - g) < 0.007 * lim) & inside] = np.array([0.66, 0.66, 0.72])
    for _, (cx, cy), colour in TPS_BLOBS:
        rad = 0.34 if (cx, cy) == (0.0, 0.0) else (0.20 if cx < 0 else 0.17)
        img[((X - cx) ** 2 + (Y - cy) ** 2 < rad ** 2) & inside] = np.array(colour)
    border = inside & ((np.abs(np.abs(X) - half) < 0.012) |
                       (np.abs(np.abs(Y) - half) < 0.012))
    img[border] = np.array([0.08, 0.08, 0.12])
    return img, t


def _tps_sample(rgb: np.ndarray, t: np.ndarray, src: np.ndarray) -> np.ndarray:
    """Sample an RGB image defined on `t` x `t` at the source coordinates `src`.

    `src` is in the same (x right, y up) frame as the RGB array itself -- the
    array's row axis already runs along -y, by construction in
    `_tps_source_image` -- so this is a plain index conversion in which y = row:
    row = (y - lo) / (hi - lo) * (N - 1).  No sign flip belongs here.  Note the
    asymmetry with `tps.inverse`, which Newton-solves in the same (x, y) frame
    and converts nothing; the row axis is never exposed there either.

    Anything outside the source is white (cval = 1), which is exactly right for
    this figure: the map carries the square onto the circle, so the corners of
    the canvas have no preimage inside the square and must read as empty.

    `_tps_check_sampling` asserts the identity case (src = q) reproduces `rgb`
    exactly.  That assertion is what distinguishes the conversion from its
    negation: a negated y is still a perfectly plausible-looking warp of a
    symmetric grid, and it silently mirrors the panel.
    """
    from scipy.ndimage import map_coordinates
    lo, hi = t[0], t[-1]
    rows = (src[..., 1] - lo) / (hi - lo) * (len(t) - 1)
    cols = (src[..., 0] - lo) / (hi - lo) * (len(t) - 1)
    return np.stack([
        map_coordinates(rgb[..., c], [rows, cols], order=3, mode="constant", cval=1.0)
        for c in range(3)], axis=-1)


def _tps_check_sampling(rgb: np.ndarray, t: np.ndarray) -> None:
    """Sampling a source at its own coordinates must reproduce it exactly.

    This is the one test that separates the correct row conversion from its
    negation, and it needs no TPS at all.  Measured: correct form gives 6.7e-14
    (the residual of the cubic interpolant returning grid samples), negated form
    gives 7.8e-1.  Keeping it here means the sign cannot silently flip again.
    """
    q = np.stack(np.meshgrid(t, t), axis=-1)
    err = float(np.abs(_tps_sample(rgb, t, q) - rgb).max())
    print(f"  sampling self-check: max|sample(rgb, q) - rgb| = {err:.2e}")
    if err > 1e-6:
        raise AssertionError(
            "sampling a source at its own coordinates does not reproduce it; "
            "the y-to-row conversion in _tps_sample is wrong (likely negated).")


def _tps_blob_report(rgb: np.ndarray, t: np.ndarray, warped: np.ndarray,
                     tps: "TPS") -> None:
    """Report where each blob landed, and fail if it is not T(blob).

    `t` is a coordinate axis and doubles as the row index axis (y = row), so a
    centroid's row index maps straight back to y with no flip on either side of
    the comparison.  Both sides must be measured in that one frame: a check that
    transforms the two sides differently from the way the generator does would be
    self-consistent and worthless.  The blob positions in TPS_BLOBS are also
    deliberately asymmetric, so that a mirrored warp cannot pass.
    """
    for name, centre, colour in TPS_BLOBS:
        ys, xs = np.nonzero(np.linalg.norm(rgb - np.array(colour), axis=-1) < 0.15)
        p = np.array([t[xs].mean(), t[ys].mean()])
        want = tps(p[None, :])[0]
        ys_w, xs_w = np.nonzero(np.linalg.norm(warped - np.array(colour), axis=-1) < 0.15)
        got = np.array([t[xs_w].mean(), t[ys_w].mean()])
        err = float(np.linalg.norm(got - want))
        print(f"  blob {name:5s}: source ({p[0]:+.2f},{p[1]:+.2f}) -> warped "
              f"({got[0]:+.2f},{got[1]:+.2f}), T(p) ({want[0]:+.2f},{want[1]:+.2f}), "
              f"err {err:.3f}  {'ok' if err < 0.06 else 'MISPLACED'}")
        if err >= 0.06:
            raise AssertionError(
                f"blob {name} did not land at T(p): got {got}, expected {want}.")


def _tps_centre_index(phi: np.ndarray) -> int:
    """Index of the centre control point.

    NOT the last entry: `tps_square_to_circle` passes the points through
    np.unique, which sorts them, so the centre silently moves to the middle of
    the array.  Assuming it stayed last is how the first version of this probe
    ended up moving a corner instead -- the map stayed fold-free and looked like
    evidence that folding needs a much larger displacement than it does.
    """
    k = int(np.argmin(np.hypot(phi[:, 0], phi[:, 1])))
    if not np.allclose(phi[k], 0.0):
        raise AssertionError(f"no centre control point found; nearest is {phi[k]}")
    return k


def _tps_grid_lines(tps: "TPS", half: float, lim: float, n_lines: int = 15,
                    n_pts: int = 300):
    """The image of an evenly spaced grid drawn on the square.

    Returns a list of (xs, ys) polylines -- already mapped through T, so drawing
    them is a forward operation and needs no inversion.  That matters here: in a
    folded region T has no single-valued inverse, so a backward-sampled picture
    of the content would either fail to converge or silently pick one branch.
    Self-crossings of these polylines ARE the fold, and they cannot be faked.
    """
    s = np.linspace(-half, half, n_lines)
    u = np.linspace(-half, half, n_pts)
    lines = []
    for g in s:
        for fixed, varying in ((0, 1), (1, 0)):
            p = np.empty((n_pts, 2))
            p[:, fixed] = g
            p[:, varying] = u
            q = tps(p)
            lines.append((q[:, 0], q[:, 1]))
    return lines


def _tps_fold_report(tps: "TPS", lim: float, half: float) -> dict:
    """Where the map reverses orientation, and how much of the square is inverted.

    Also re-measures det J_T before the displacement is applied, which must be
    strictly positive -- that is the whole point of the pair of figures, so it
    would be a poor demonstration indeed if the "unfolded" case folded too.
    """
    n = 601
    ax = np.linspace(-lim, lim, n)
    X, Y = np.meshgrid(ax, ax)
    det = tps.det_jacobian(np.stack([X, Y], -1))
    neg = det < 0.0
    inside = (np.abs(X) <= half) & (np.abs(Y) <= half)
    out = {"det_min": float(det.min()), "det_max": float(det.max()),
           "omega_x": X, "omega_y": Y, "det": det,
           "neg_in_square": float(neg[inside].mean())}
    if neg.any():
        ys, xs = np.nonzero(neg)
        out["neg_centroid"] = (float(X[ys, xs].mean()), float(Y[ys, xs].mean()))
    else:
        out["neg_centroid"] = None
    return out


def fig_tps_folding() -> None:
    """The same TPS configuration as fig1_4_tps_warp, with the centre moved.

    A square bent onto its circumcircle by 17 control points, with the centre
    control point displaced; the map folds.  No inversion is used anywhere in
    this figure."
    """
    phi, phi_base, half = tps_square_to_circle(5)
    k = _tps_centre_index(phi)
    lim = 1.62

    # First: the configuration of fig1_4_tps_warp must NOT fold.  If it ever
    # does, the two figures stop being a clean contrast and the claim in the
    # text is wrong, so fail loudly rather than draw a misleading pair.
    base = _tps_fold_report(TPS(phi, phi_base), lim, half)
    if base["det_min"] <= 0.0:
        raise AssertionError(
            f"the unfolded reference already folds (det min {base['det_min']:.3f}); "
            f"fig1_4_tps_warp and this figure are no longer a valid contrast")

    # Then the folded one: same points, centre moved up by DELTA.
    phi_fold = phi_base.copy()
    phi_fold[k] = phi_fold[k] + np.array([0.0, TPS_FOLD_DELTA])
    tps_fold = TPS(phi, phi_fold)
    fold = _tps_fold_report(tps_fold, lim, half)
    if fold["det_min"] >= 0.0:
        raise AssertionError(
            f"the folded variant does not fold (det min {fold['det_min']:.3f}); "
            f"increase TPS_FOLD_DELTA")
    print(f"  folding: centre control point moved up by {TPS_FOLD_DELTA}, giving "
          f"det J_T in [{fold['det_min']:.3f}, {fold['det_max']:.3f}]; "
          f"{fold['neg_in_square'] * 100:.1f}% of the square is inverted, "
          f"centred at ({fold['neg_centroid'][0]:+.2f},{fold['neg_centroid'][1]:+.2f})")
    print(f"  reference (same configuration, centre fixed): det J_T min "
          f"{base['det_min']:+.3f}, no inverted area")

    lines = _tps_grid_lines(tps_fold, half, lim)
    span = max(max(abs(xs).max(), abs(ys).max()) for xs, ys in lines)
    print(f"  grid image reaches |coordinate| <= {span:.3f} "
          f"(the square's boundary lands on radius sqrt(2) = 1.414)")

    fig = plt.figure(figsize=(10.8, 3.7), dpi=150)
    x0s = (0.050, 0.345, 0.640)
    AXW, AXH, AXB = 0.285, 0.60, 0.175

    # ---- (a) source
    ax = fig.add_axes([x0s[0], AXB, AXW, AXH])
    ax.add_patch(Rectangle((-half, -half), 2 * half, 2 * half,
                           facecolor="0.95", edgecolor="none", zorder=0))
    for g in np.linspace(-half, half, 9):
        ax.plot([g, g], [-half, half], color="0.80", lw=0.7, zorder=1)
        ax.plot([-half, half], [g, g], color="0.80", lw=0.7, zorder=1)
    ax.add_patch(Rectangle((-half, -half), 2 * half, 2 * half, facecolor="none",
                           edgecolor="0.35", lw=1.0, zorder=2))
    c = phi_fold - phi
    arrow = dict(arrowstyle="-|>", color="crimson", lw=1.6, shrinkA=0.0,
                 shrinkB=0.0, mutation_scale=11)
    for i, p in enumerate(phi):
        ax.plot([p[0]], [p[1]], "o", ms=4.8, mfc="crimson", mec="white", mew=0.9,
                zorder=6)
        if np.hypot(*c[i]) > 1e-9:
            ax.annotate("", xy=(p[0] + c[i, 0], p[1] + c[i, 1]), xytext=(p[0], p[1]),
                        arrowprops=arrow, zorder=7)
    # The centre's displacement is the only special one here, so it is the only
    # one labelled -- and the label sits inside the square to stay clear of the
    # tick labels.
    ax.annotate(r"中心点上移 " f"${TPS_FOLD_DELTA}$",
                xy=(0.0, TPS_FOLD_DELTA * 0.55), xytext=(0.02, 0.20),
                fontsize=8.5, color="crimson", ha="left", va="bottom",
                arrowprops=dict(arrowstyle="->", color="crimson", lw=0.9))
    ax.set_title(r"(a) 原始图像: 中心点控制点过度上移", fontsize=11.5, pad=6)
    _tps_axes(ax, lim)

    # ---- (b) the image of the grid: crossings are the fold.  The flat grid is
    # drawn in the light grey and its image in crimson on top, so a place where
    # the two disagree in colour is a place two source points landed together.
    ax = fig.add_axes([x0s[1], AXB, AXW, AXH])
    for g in np.linspace(-half, half, 15):
        ax.plot([g, g], [-half, half], color="0.86", lw=0.7, zorder=1)
        ax.plot([-half, half], [g, g], color="0.86", lw=0.7, zorder=1)
    ax.add_patch(Rectangle((-half, -half), 2 * half, 2 * half, facecolor="none",
                           edgecolor="0.75", lw=0.9, ls="--", zorder=2))
    for xs, ys in lines:
        ax.plot(xs, ys, color="crimson", lw=0.8, alpha=0.9, zorder=3)
    for i, p in enumerate(phi_fold):
        ax.plot([p[0]], [p[1]], "o", ms=3.4, mfc="white", mec="crimson", mew=1.1,
                zorder=6)
    ax.set_title(r"(b) 网格像: 红网格自交处即折叠", fontsize=11.5, pad=6)
    _tps_axes(ax, lim)

    # ---- (c) sign of det J_T
    ax = fig.add_axes([x0s[2], AXB, AXW, AXH])
    vmax = abs(fold["det"]).max() * 0.35
    im = ax.pcolormesh(fold["omega_x"], fold["omega_y"], fold["det"],
                       cmap="coolwarm", vmin=-vmax, vmax=vmax, shading="auto",
                       rasterized=True)
    ax.contour(fold["omega_x"], fold["omega_y"], fold["det"], levels=[0.0],
               colors="k", linewidths=1.6)
    ax.add_patch(Rectangle((-half, -half), 2 * half, 2 * half, facecolor="none",
                           edgecolor="0.3", lw=1.0, ls="--", zorder=5))
    ax.set_title(r"(c) $\det\mathbf{J}_T$ 的符号", fontsize=11.5, pad=6)
    _tps_axes(ax, lim)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label(r"$\det\mathbf{J}_T$", fontsize=9)
    cb.ax.tick_params(labelsize=8)

    fig.savefig(OUT / "fig1_4_tps_folding.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_4_tps_folding.png")


def _tps_setup(m: int = 5, n_field: int = 161):
    """Fit the map and build every array the figure needs, once."""
    phi, phi_prime, half = tps_square_to_circle(m)
    tps = TPS(phi, phi_prime)
    S = 1.0                                    # work in units of the half-side
    lim = 1.62                                 # canvas half-width, in half-sides
    residual = float(np.abs(tps(phi) - phi_prime).max())

    t = np.linspace(-lim, lim, n_field)
    X, Y = np.meshgrid(t, t)
    P = np.stack([X, Y], axis=-1)
    W = tps.inverse(P)[0] - P                   # forward field, in half-sides
    det = tps.det_jacobian(np.stack(np.meshgrid(np.linspace(-2 * S, 2 * S, 301),
                                                np.linspace(-2 * S, 2 * S, 301)),
                                    axis=-1))
    return dict(tps=tps, phi=phi, phi_prime=phi_prime, half=half, S=S, lim=lim,
                t=t, X=X, Y=Y, W=W, det=det, residual=residual)


def fig_tps_kernel() -> None:
    """s(d) = d^2 log d: the profile and the radial kernel about one centre."""
    t = np.linspace(0.0, 4.0, 1201)
    sig = t * t * np.log(np.where(t > 0, t, 1.0))
    t_max = 4.0
    scale = t_max ** 2 * np.log(t_max)          # 22.18, the normalisation constant
    norm = sig / scale
    t_min = np.exp(-0.5)                        # the kernel's minimum sits here
    s_min = t_min ** 2 * np.log(t_min)
    print(f"  kernel: sigma(t) = t^2 log t, normalised by sigma({t_max:.0f}) = {scale:.3f};"
          f"  minimum sigma({t_min:.4f}) = {s_min:.4f}, zero at t = 1")

    fig = plt.figure(figsize=(10.8, 4.5), dpi=150)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], left=0.075, right=0.925,
                          top=0.86, bottom=0.135, wspace=0.30)

    ax = fig.add_subplot(gs[0])
    ax.axhline(0, color="0.45", lw=0.9)
    ax.plot(t, norm, color="crimson", lw=2.2, zorder=4)
    ax.plot([1.0], [0.0], "o", ms=7, mfc="white", mec="crimson", mew=2.0, zorder=5)
    ax.plot([t_min], [s_min / scale], "o", ms=6.5, color="crimson", zorder=5)
    ax.annotate(r"$\sigma=0$ 于 $t=1$", xy=(1.0, 0.0), xytext=(1.34, 0.135),
                fontsize=10, color="0.15",
                arrowprops=dict(arrowstyle="-", color="0.45", lw=0.9,
                                connectionstyle="arc3,rad=0.20"))
    ax.annotate(r"极小 $\sigma(e^{-1/2})=-0.1839$", xy=(t_min, s_min / scale),
                xytext=(2.02, -0.030), fontsize=9.5, color="0.15",
                arrowprops=dict(arrowstyle="->", color="0.45", lw=0.9,
                                connectionstyle="arc3,rad=-0.30"))
    ax.text(2.62, 0.88, r"$\dfrac{d^2\log d}{d_{\max}^2\log d_{\max}}$", fontsize=13,
            color="crimson", ha="center")
    ax.set_xlabel(r"归一化距离 $t=d/h$", fontsize=11)
    ax.set_ylabel(r"归一化核 $\sigma(d)\,/\,(d_{\max}^2\log d_{\max})$", fontsize=11)
    ax.set_title(r"(a) 核函数剖面: 内侧为负、向外二次增长", fontsize=12, pad=6)
    ax.set_xlim(0, t_max)
    ax.set_ylim(-0.075, 1.08)
    ax.grid(alpha=0.3)
    ax.tick_params(labelsize=9)

    # The negative dip is -0.0083 of the range on the main axes, i.e. invisible
    # there, so it gets its own zoom.  That is the whole point of the panel: the
    # kernel is a *growing* function with a shallow negative well just inside
    # t = 1, and the well is the only place where the two directions race.
    axi = ax.inset_axes([0.105, 0.355, 0.345, 0.275])
    m = (t >= 0.35) & (t <= 1.00)
    axi.axhline(0, color="0.55", lw=0.8)
    axi.plot(t[m], norm[m], color="crimson", lw=1.9)
    axi.plot([t_min], [s_min / scale], "o", ms=5, color="crimson")
    axi.set_xlim(0.35, 1.00)
    axi.set_ylim(-0.0135, 0.0035)
    axi.set_xticks([0.4, 0.6, 0.8, 1.0])
    axi.set_yticks([-0.010, 0.0])
    axi.tick_params(labelsize=7, pad=1.5)
    axi.set_title(r"放大: $t\in[0.35,1]$（纵向 $40\times$）", fontsize=8, pad=2.5)
    axi.grid(alpha=0.3)
    for side in axi.spines.values():
        side.set_edgecolor("0.6")
        side.set_linewidth(0.8)

    ax = fig.add_subplot(gs[1])
    tt = np.linspace(-2.2, 2.2, 401)
    XX, YY = np.meshgrid(tt, tt)
    RR = np.hypot(XX, YY)
    S2 = np.where(RR > 0, RR, 1.0)
    Z = S2 * S2 * np.log(S2)                    # plain sigma, NOT normalised
    # sigma spans -0.18 to +23 over this window.  An ordinary linear scale would
    # paint the entire negative well as one flat shade and turn everything past
    # d = 1.5 into a single saturated red; this two-slope scale keeps the well,
    # the zero crossing and the start of the growth all distinguishable, and the
    # label says outright that the far field is saturated.
    norm_c = TwoSlopeNorm(vcenter=0.0, vmin=-0.3, vmax=2.0)
    im = ax.pcolormesh(XX, YY, Z, cmap="coolwarm", norm=norm_c,
                       shading="auto", rasterized=True)
    cs = ax.contour(XX, YY, Z, levels=[-0.18, -0.09, 0.5, 1.0],
                    colors="k", linewidths=0.5, alpha=0.5)
    ax.clabel(cs, levels=[0.5, 1.0], fmt="%.2f", fontsize=7)
    ax.plot([0], [0], "o", ms=7, mfc="white", mec="k", mew=1.6, zorder=5)
    ax.annotate(r"控制点 $\phi_i$",
                xy=(0, 0), xytext=(0.72, 1.02), fontsize=10,
                arrowprops=dict(arrowstyle="->", color="k", lw=1.0))
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(t_min * np.cos(th), t_min * np.sin(th), "--", color="k", lw=1.1,
            alpha=0.85, zorder=4)
    ax.annotate(r"$d=e^{-1/2}$: $\sigma$ 的最小值", xy=(-t_min * 0.71, -t_min * 0.71),
                xytext=(-2.10, -1.28), fontsize=9,
                arrowprops=dict(arrowstyle="->", color="k", lw=0.9))
    ax.text(-2.10, -2.02, r"只依赖距离 $d=\|x-\phi_i\|_2$", fontsize=9.5)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$x$ (单位: $h$)", fontsize=11)
    ax.set_ylabel(r"$y$ (单位: $h$)", fontsize=11)
    ax.set_title(r"(b) 径向核: 一个控制点影响整幅图像", fontsize=12, pad=6)
    ax.tick_params(labelsize=9)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label(r"$\sigma$ (未归一化; $>2$ 已到色标上限)", fontsize=8.5)
    cb.ax.tick_params(labelsize=8)

    fig.savefig(OUT / "fig1_4_tps_kernel.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_4_tps_kernel.png")


def fig_tps_warp() -> None:
    """A square bent onto a circle by TPS, with the displacement field."""
    d = _tps_setup()
    tps, phi, phi_prime = d["tps"], d["phi"], d["phi_prime"]
    half, lim, t = d["half"], d["lim"], d["t"]
    X, Y, W, det = d["X"], d["Y"], d["W"], d["det"]
    c = phi_prime - phi
    print(f"  TPS: n = {len(phi)} control points, max |T(phi_i)-phi_i'| = {d['residual']:.2e}, "
          f"max |c_i| = {np.abs(c).max():.3f} half-sides, "
          f"det J_T in [{det.min():.3f}, {det.max():.3f}] (fold-free: {bool((det > 0).all())})")

    # --- the warped content
    n_img = 561
    # The source image covers a slightly wider window than the figure axes so
    # that panel (b), whose own kinks push samples outwards, never runs out of
    # source inside the visible frame.
    rgb, ti = _tps_source_image(n_img, half, lim * 1.05)
    q = np.stack(np.meshgrid(ti, ti), axis=-1)              # target grid, y up
    src, inv_res = tps.inverse(q)
    warped = _tps_sample(rgb, ti, src)
    inside = (np.abs(src[..., 0]) <= half) & (np.abs(src[..., 1]) <= half)
    # soften the one-pixel boundary of the mask so the outline is not aliased
    inside = gaussian_filter(inside.astype(float), 1.0)
    warped = warped * inside[..., None] + 1.0 * (1.0 - inside[..., None])
    print(f"  warp: Newton residual {inv_res:.2e}, warped content covers "
          f"{inside.mean() * 100:.1f}% of the canvas")

    # Two checks, both cheap, both needed.  The self-check pins the frame; the
    # blob check then pins the warp itself.
    _tps_check_sampling(rgb, ti)
    _tps_blob_report(rgb, ti, warped, tps)

    # Four panels, placed by hand: the two flat ones only need to be square,
    # while a 3-D axes hides about 40% of its own box as internal margin, so its
    # *box* has to be positioned well above where the surface finally lands.  The
    # numbers below are the third attempt: a gridspec first let the 3-D panels
    # swallow the bottom half, and an over-tall box then pushed the (c)/(d)
    # titles up into the x-labels of (a)/(b).
    fig = plt.figure(figsize=(11.0, 7.2), dpi=150)
    BOX = 0.335                      # side of each flat panel, in figure fraction
    TOP = 0.545                      # its bottom edge
    arrow = dict(arrowstyle="-|>", color="crimson", lw=1.9,
                 shrinkA=0.0, shrinkB=0.0, mutation_scale=13)

    # ---- (a) the source
    ax = fig.add_axes([0.055, TOP, BOX, BOX])
    ax.imshow(rgb, extent=[ti[0], ti[-1], ti[0], ti[-1]], origin="lower")
    for i, p in enumerate(phi):
        ax.plot([p[0]], [p[1]], "o", ms=5.5, mfc="crimson", mec="white", mew=1.0,
                zorder=6)
        if np.hypot(*c[i]) > 1e-9:
            ax.annotate("", xy=(p[0] + c[i, 0], p[1] + c[i, 1]), xytext=(p[0], p[1]),
                        arrowprops=arrow, zorder=7)
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.sqrt(2.0) * np.cos(th), np.sqrt(2.0) * np.sin(th), "--",
            color="crimson", lw=1.1, alpha=0.75, zorder=3)
    ax.set_title(r"(a) 原始: 内接正方形与 $17$ 个控制点 $\phi_i$, 箭头是 $\mathbf{c}_i=\phi_i'-\phi_i$",
                 fontsize=11.5, pad=7)
    _tps_axes(ax, lim)

    # ---- (b) the warped content
    ax = fig.add_axes([0.545, TOP, BOX, BOX])
    ax.imshow(np.clip(warped, 0, 1), extent=[ti[0], ti[-1], ti[0], ti[-1]],
              origin="lower")
    ax.plot(phi_prime[:, 0], phi_prime[:, 1], "o", ms=4.5, mfc="none",
            mec="crimson", mew=1.5, zorder=6)
    ax.plot(np.sqrt(2.0) * np.cos(th), np.sqrt(2.0) * np.sin(th), "--",
            color="crimson", lw=1.1, alpha=0.75, zorder=3)
    ax.set_title(r"(b) $I_{\mathrm{m}}\circ T$: 正方形被弯成外接圆", fontsize=11.5, pad=7)
    _tps_axes(ax, lim)

    # ---- (c)(d) the two components of the forward field
    lim_w = max(np.abs(W).max(), 1e-9)
    for col, (ch, name) in enumerate([(0, r"$w_1$ (水平)"), (1, r"$w_2$ (垂直)")]):
        ax = fig.add_axes([0.005 + 0.505 * col, 0.055, 0.49, 0.33],
                          projection="3d")
        ax.plot_surface(X, Y, W[..., ch], cmap="coolwarm", vmin=-lim_w, vmax=lim_w,
                        rstride=4, cstride=4, linewidth=0.12, edgecolor="0.62",
                        antialiased=True, alpha=0.96)
        # The control points themselves are marked in (a) and (b); marking them
        # again on the surface only adds ink at the zero plane, where the surface
        # is not, so it is left out.
        ax.set_xlabel(r"$x$ (半边长)", fontsize=9.5, labelpad=-1)
        ax.set_ylabel(r"$y$ (半边长)", fontsize=9.5, labelpad=-1)
        ax.set_zlabel("位移 (半边长)", fontsize=9.5, labelpad=-3)
        ax.set_zlim(-lim_w * 1.25, lim_w * 1.25)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.tick_params(labelsize=7.5, pad=-2)
        ax.view_init(elev=26, azim=-60)
        ax.set_box_aspect((1.0, 1.0, 0.42))
        ax.set_title(f"({'cd'[col]}) 正向位移 {name}", fontsize=11.5, pad=-4)

    fig.savefig(OUT / "fig1_4_tps_warp.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_4_tps_warp.png")


def _tps_axes(ax, lim: float) -> None:
    """Shared cosmetics of the two flat panels."""
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.tick_params(labelsize=8.5)
    ax.set_xlabel(r"$x$ (半边长)", fontsize=10)
    ax.set_ylabel(r"$y$ (半边长)", fontsize=10)
    for side in ax.spines.values():
        side.set_edgecolor("0.7")
        side.set_linewidth(0.8)


# ------------------------------------------------------- section 4: the collages
SRC4 = ROOT / "materials" / "reference" / "image" / "1999_rueckert"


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


def fig_s4_before_registration() -> None:
    """The unregistered pair and its difference map: 1999 Rueckert figure 2."""
    panels = [_strip(Image.open(SRC4 / f).convert("RGB"), 68) for f in (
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
    top = [_strip(Image.open(SRC4 / f).convert("RGB"), 14) for f in (
        "fig_03a_rigid.png", "fig_03b_affine.png", "fig_03c_nonrigid.png")]
    bot = [_strip(Image.open(SRC4 / f).convert("RGB"), 14) for f in (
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


FIGURES = {
    "1_registration_concept": fig_registration_concept,
    "1_registration_categories": fig_registration_categories,
    "2_mapping_direction": fig_mapping_direction,
    "3_interpolation_methods": fig_interpolation_methods,
    "3_interpolation_comparison": fig_interpolation_comparison,
    "3_displacement_fields": fig_displacement_fields,
    "4_tps_kernel": fig_tps_kernel,
    "4_tps_warp": fig_tps_warp,
    "4_tps_folding": fig_tps_folding,
    "4_before_registration": fig_s4_before_registration,
    "4_registration_progression": fig_s4_registration_progression,
}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--only", action="append", choices=sorted(FIGURES),
                        metavar="TAG",
                        help="rebuild one figure (part of its name after 'fig1_'; "
                             "repeatable); default: all of them")
    args = parser.parse_args()
    for tag in (args.only or sorted(FIGURES)):
        FIGURES[tag]()
