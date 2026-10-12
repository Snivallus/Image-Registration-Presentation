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
  fig1_4_before_registration.png       section 4: collage of the unregistered
  fig1_4_registration_progression.png  section 4: collages of the three
                                       registration stages and their differences

The two collages reproduce panels of the 1999 Rueckert paper -- they are
*re-arranged*, not redrawn: the running text that the PDF extraction left above
each panel is cropped off and the panel letters are drawn large enough to read.
The clinical images themselves are untouched. This script draws nothing else for
section 4: its other figures (the affine table, the local-affine grid, and the
rotation/interpolation pair cropped out of the textbook) are all quoted.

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
