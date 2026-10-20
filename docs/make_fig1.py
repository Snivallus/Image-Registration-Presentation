"""Build every figure of `docs/ch1_registration_basics.md` that the repository
draws itself, as opposed to quoting.

Every written file is named `fig1_<section>_<english>.png`: the number is the
section the figure sits in, so section 4's figures are all `fig1_4_*`.

  fig1_1_registration_concept.png      (a) the fixed image, (b) the moving image,
                                       (c) I_m o T -- the moving image read at
                                       the fixed grid points through a real warp
  fig1_1_registration_categories.png   the three registration categories of
                                       section 1, three rows of two panels
  fig1_2_registration_framework.png    section 2, self-drawn: the five technical
                                       components as one loop, with the document's
                                       own symbols on the cells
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
  fig1_4_tps_folding.png               section 4.3.1, self-drawn: the same 17
                                       points with the centre moved, so the map
                                       folds
  fig1_4_ffd_*.png                     section 4.3.2, self-drawn, six figures:
                                       the control lattice, the B-spline basis and
                                       the four taps of one cell, the outer ring
                                       free against pinned, coarse against fine
                                       lattice, the folding threshold, and TPS
                                       against FFD for one moved control point
  fig1_4_before_registration.png       section 4: collage of the unregistered
  fig1_4_registration_progression.png  section 4: collages of the three
                                       registration stages and their differences
  fig1_5_joint_histogram.png           section 5, self-drawn: the fixed image
                                       and four moving images with the four
                                       joint histograms they form, on one shared
                                       logarithmic scale
  fig1_5_histogram_estimation.png      section 5, self-drawn: what the bin
                                       count, the sampling/binning and Parzen
                                       smoothing do to MI(delta)
  fig1_5_intensity_change.png          section 5: collage of the pre-contrast,
                                       post-contrast and difference panels of
                                       the 1999 Rueckert paper
  fig1_6_field_examples.png            section 6, self-drawn: the atlas slice on
                                       section 6's canvas with a grid painted
                                       into it, and that same slice resampled by
                                       the three fields of the next figure
  fig1_6_bending_energy.png            section 6, self-drawn: what the naive
                                       ||u||^2 and the bending energy each
                                       punish, and the wavelength sweep that
                                       makes the latter a high-pass penalty
  fig1_6_folding_fields.png            section 6, self-drawn: the checkerboard
                                       probe's mesh at four amplitudes, over the
                                       undeformed slice
  fig1_6_folding_bound.png             section 6, self-drawn: the measured
                                       folding threshold against the sufficient
                                       bound, the det J_T histograms, and the
                                       soft penalty's threshold gamma
  fig1_7_step_size.png                 section 7, self-drawn: section 5's own
                                       pair, the objective's staircase along the
                                       initial error, and the three step-size
                                       rules run from that pair
  fig1_8_framework_recap.png           section 8, self-drawn: section 2's
                                       framework diagram with the section that
                                       answered each cell written into it

All three section 5 figures run on one real slice of the Whole Brain Atlas
(`data/aanlib/mr1_024.gif`).  The atlas exports the same slice in T1, PD and T2,
but those exports are not framed identically -- the T1 and T2 of one slice share
less mutual information than two neighbouring T2 slices do, and mutual
information is invariant under any deterministic per-image grey mapping, so the
loss has to be geometric.  The slice is therefore used as one real texture and
never as an already-registered pair: the grey-level relations the joint
histogram figure contrasts are all constructed, and the figure says so.

Section 6's four figures reuse that same slice and section 4.3.2's geometry.  The
slice is scaled so its long side fits a 128 x 128 canvas and centred on black --
no cropping, no aspect change -- and a uniform grid of 8 cells per axis
(h = 16 px, the canvas section 6's text quotes) is painted into the image.  Both
montages then resample the content, and the painted grid travels with it, so they
read the same way: what a displacement field does to an image, and, for the
checkerboard probe, where it folds (the det J_T = 0 contour).  A one-pixel grid
was chosen over two and three pixel lines, which buried the anatomy; the field's
own cell width was chosen over a finer grid, since a crossing is easier to see
than to read off a raster.  Every displacement is the lecture kernel's, and the
montages assert rather than assume: the sampler must reproduce the source under
the identity field, the unfolded amplitudes must show no mesh crossing on a finer
probe mesh, and the largest must show one.

Section 8's one self-drawn figure is section 2's diagram again, from the same
helper and deliberately with no new layout: the section's claim is that the whole
chapter *is* that diagram, so the recap adds a section number and an answer to
each cell and moves nothing else.  Its captions are measured against their cells
at build time, since a line that overflows its box is otherwise invisible.  The
section's closing MIP collage, like the collages of sections 4 and 5, is quoted.

Section 7's figure is section 5's experiment continued: same slice, same
constructed pair, same joint histogram, so "interpolation artefacts make the
gradient never vanish" -- the sentence section 7 ends on -- is the roughness
section 5 had already measured, seen from the optimiser's side.  Its three
step-size rules share one start, one alpha_0 (twice the basin's half-width, both
measured) and one stopping rule, because the panel's claim is about how the step
is chosen and nothing else.  The step is a distance in pixels and the gradient's
length is divided out to make it one: this objective's slope is 0.05 bit/px out
where the descent starts and 1.7 bit/px in the basin, so a multiplicative alpha
would be either too small to leave the flat part or far too large to enter the
basin.

The six section 4.3.2 figures are computed by `deck/ppt/code/ffd_registration.py`
itself (`K.displacement_field`, `K.jacobian`, `K.new_lattice`), not by a
re-implementation of it, and they reuse section 4.3.1's self-drawn content so that the two halves of
section 4 show the same object being moved.  Two of them assert rather than assume:
the folding figure requires the small-displacement case NOT to fold and the large
one to fold, and the ring figure requires a lattice constant over all of I_Phi to
give a constant field.

The two collages reproduce panels of the 1999 Rueckert paper -- they are
*re-arranged*, not redrawn: the running text that the PDF extraction left above
each panel is cropped off and the panel letters are drawn large enough to read.
The clinical images themselves are untouched. The other section 4 figures (the
affine table, the local-affine grid, and the rotation/interpolation pair cropped
out of the textbook) are all quoted.

Every figure can be rebuilt on its own with `--only <tag>`, where the tag is the
part of the file name after `fig1_`: `--only 4_before_registration`.

The warp of the first figure is computed with the real kernel
(deck/ppt/code/ffd_registration.py), so the deformed grid is a genuine tensor-product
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
from matplotlib.colors import LogNorm, TwoSlopeNorm
from matplotlib.patches import (Circle, FancyArrowPatch, FancyBboxPatch,
                                Rectangle)
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import (binary_erosion, binary_fill_holes, gaussian_filter,
                           label, map_coordinates)

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "deck" / "ppt" / "code"))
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
# fig1_4_tps_warp has a STANDALONE EXTRACT at `docs/demo/` (`tps_warp.py` plus a
# README that walks through it), for a reader who wants this one figure without
# the rest of this script: the extract drops the ffd_registration import and every
# data file, keeps the same kernel, the same 20x20 system, the same layout, and
# writes a byte-identical PNG.  Editing one copy without the other makes them
# drift, so after a change to either, rebuild both and compare the two hashes.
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
    the boundary.  Returned as an RGB array over [-lim, lim]^2 plus its extent.

    Everything here is measured in units of `half`, the square's half-side: the
    TPS_BLOBS centres are given that way, so their radii have to be scaled the
    same way.  A caller that passes `half` in PIXELS -- `_ffd_canvas` does, with
    half = 32 -- would otherwise get three single-pixel dots instead of three
    discs, which is exactly what an earlier version of the section 4.3.2 figures
    showed.  Section 4.3.1 passes half = 1.0, so its output is unchanged."""
    t = np.linspace(-lim, lim, n)
    X, Y = np.meshgrid(t, t)
    img = np.ones((n, n, 3))
    inside = (np.abs(X) <= half) & (np.abs(Y) <= half)
    img[inside] = np.array([0.93, 0.95, 0.985])
    for g in np.linspace(-half, half, 9):
        img[(np.abs(X - g) < 0.007 * lim) & inside] = np.array([0.66, 0.66, 0.72])
        img[(np.abs(Y - g) < 0.007 * lim) & inside] = np.array([0.66, 0.66, 0.72])
    for _, (cx, cy), colour in TPS_BLOBS:
        rad = (0.34 if (cx, cy) == (0.0, 0.0) else (0.20 if cx < 0 else 0.17)) * half
        bx, by = cx * half, cy * half
        img[((X - bx) ** 2 + (Y - by) ** 2 < rad ** 2) & inside] = np.array(colour)
    border = inside & ((np.abs(np.abs(X) - half) < 0.012 * half) |
                       (np.abs(np.abs(Y) - half) < 0.012 * half))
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
    # The FORWARD field T^{-1}(x) - x, which is what the prose and the panel titles
    # promise.  `tps` is the map the fit produced -- phi_i -> phi_i', the moving
    # image bent onto the target -- so the guide's T (the map inside I_m o T) is
    # tps.inverse and T^{-1} is tps itself.  Writing `tps.inverse(P)[0] - P` here
    # instead plotted T(x) - x, the backward field: on the +x axis at x = 1.19 that
    # reads -0.390 where the text promises +0.376, so every colour in (c)(d) came
    # out reversed.  It also broke the one relation the figure can check for
    # itself -- this field sampled at the 17 control points IS the arrow vector c_i
    # drawn in (a), and it agrees to 1.1e-15 once the sign is right.
    W = tps(P) - P                              # forward field, in half-sides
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
    axi.set_title(r"放大: $t\in[0.35,1]$ (纵向 $40\times$)", fontsize=8, pad=2.5)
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


# ------------------------------------------------- section 4.3.2: the FFD figures
# Six figures for the free-form-deformation part of section 4:
#
#   fig1_4_ffd_lattice.png   the control lattice itself: the domain, the interior
#                            anchors and the outer ring, and the 4x4 stencil of
#                            one cell
#   fig1_4_ffd_support.png   the four cubic B-spline pieces, and the four taps of
#                            one cell: section 4.3.2 previews the basis, and
#                            chapter 2's 2.1 shows this same file
#   fig1_4_ffd_ring.png      one row of the displacement field when the outer
#                            ring is a free parameter and when it is pinned to 0
#   fig1_4_ffd_cell.png      the same object fitted with 4, 6 and 8 cells per
#                            axis: what the cell width buys, and where it stops
#   fig1_4_ffd_folding.png   one cell of displacement away from folding, and the
#                            same lattice pushed until det J_T goes negative
#   fig1_4_tps_vs_ffd.png    the same single control point displaced under TPS and
#                            under FFD -- global support against local support
#
# All the numbers come from the same kernel the figure scripts import
# (deck/ppt/code/ffd_registration.py): K.new_lattice / K.displacement_field /
# K.jacobian.  The figures are therefore evidence about the real FFD rather than
# about a re-implementation of it.  content is sampled with _tps_sample, the
# bicubic sampler section 4.3.1 already uses and already self-checks.
#
# Note on the frame.  K.displacement_field works in pixel units with y up, its
# field is indexed [row, col] with row 0 at y = H, and _tps_sample takes source
# coordinates in that same (x right, y up) frame with y = row.  So the figures
# are drawn on an extent of [0, H] x [0, H] and the anchor (ix, iy) sits at
# (ix * h, iy * h) -- x = 0 and y = 0 are the bottom-left CORNER of pixel (H-1, 0),
# not the centre of a pixel.  Getting this half-pixel wrong shifts every control
# point off the grid lines it is supposed to sit on.
FFD_SCENE = 128                       # the canvas both the field and the content use
FFD_CELLS = 8                         # default cells per axis, h = 16 px
FFD_FIT_CELLS = 16                    # fig1_4_tps_vs_ffd: at 16 cells the
                                      # boundary reaches 0.49 px of the circle
FFD_DET_SPAN = 0.6                    # det J panels are drawn on 1 +/- this, so
                                      # two panels can be compared by eye


FFD_MARK = dict(ms=3.0, mfc="white", mec="0.15", mew=0.7, ls="none", zorder=6)
"""How a control point is marked on this section's field panels."""

FFD_CIRCLE = dict(color="crimson", lw=1.3, alpha=0.85, ls="--", zorder=5)
"""The circumcircle: the target, drawn over the result so it can be checked."""

TPS_ARROW = dict(arrowstyle="-|>", color="crimson", lw=1.3, shrinkA=0.0,
                 shrinkB=0.0, mutation_scale=8)
"""Seventeen of them, so the TPS row can afford heavy arrows."""

FFD_ARROW = dict(arrowstyle="-|>", color="crimson", lw=1.0, shrinkA=0.0,
                 shrinkB=0.0, mutation_scale=6)
"""Forty-nine to three hundred and sixty-one, so the FFD arrows are lighter."""


def _ffd_lattice(cells: int, interior: tuple[float, float] | None = None,
                 ring: tuple[float, float] | None = None) -> np.ndarray:
    """A (cells+3)^2 lattice with the interior and the ring set independently."""
    lat = K.new_lattice(cells)
    if interior is not None:
        lat[1:-1, 1:-1] = interior
    if ring is not None:
        lat[0, :] = lat[-1, :] = ring
        lat[:, 0] = lat[:, -1] = ring
    return lat


def _ffd_anchor_xy(cells: int, size: int = FFD_SCENE):
    """Pixel coordinates of every anchor, as arrays shaped (cells+3, cells+3).

    Anchor (ix, iy) sits at (ix * h, iy * h) for ix, iy = -1 .. cells+1, so the
    array index [iy + 1, ix + 1] is what lines up with K's lattice layout.
    """
    h = size / cells
    idx = np.arange(-1, cells + 2)
    gx, gy = np.meshgrid(idx * h, idx * h)
    return gx, gy


def _ffd_canvas(cells: int, size: int = FFD_SCENE):
    """A pixel-coordinate grid and a scene rendered on it, both aligned to [0, size].

    The scene comes from section 4.3.1 so that the FFD figures and the TPS figures
    show the same object being moved -- that is what makes them a set rather than
    six unrelated pictures.

    `_tps_source_image` draws the square at the CENTRE of whatever extent it is
    given, so the render necessarily comes back on [-size/2, size/2].  The scene is
    therefore built on that extent and then shifted by size/2, which puts the
    content's pixel coordinates on [0, size] and lines them up with
    `K.displacement_field`, whose pixel (row, col) sits at (col, size - row).

    An earlier version returned the centred axis unshifted, so the content sat a
    quarter-frame away from the field displacing it; the panels still looked
    plausible and only the printed statistics exposed it.

    The grid has 2*size+1 points, so gx == t[col] and gy == t[row] exactly and
    `_tps_sample` needs no interpolation to read the content.
    """
    half = size / 2.0
    n = 2 * size + 1
    rgb, t = _tps_source_image(n, half / 2.0, half)
    gx, gy = np.meshgrid(t + half, t + half)
    if gx.min() < 0.0 or gx.max() > size or gy.min() < 0.0 or gy.max() > size:
        raise AssertionError(
            f"content axis escaped [0, size]: {gx.min()} .. {gx.max()}")
    return gx, gy, rgb, t + half, half


def _ffd_det(disp: np.ndarray) -> np.ndarray:
    """det J of the backward map, straight from the lecture kernel."""
    return K.jacobian(disp)


def _ffd_sample_disp(disp: np.ndarray, gx: np.ndarray, gy: np.ndarray) -> np.ndarray:
    """Read a displacement field at arbitrary pixel coordinates.

    The field is evaluated on a size x size grid while the content is rendered on
    a finer 2*size+1 grid (see _ffd_canvas), so the two do not line up index for
    index. Bilinear interpolation is the right reading here: the field is the
    thing being sampled, and the figure is about its shape rather than about
    sub-pixel detail.
    """
    from scipy.ndimage import map_coordinates
    size = disp.shape[0] - 1
    coords = np.stack([gy / size * (disp.shape[0] - 1),
                       gx / size * (disp.shape[1] - 1)], axis=0)
    return np.stack([map_coordinates(disp[..., c], coords, order=1, mode="nearest")
                     for c in (0, 1)], axis=-1)


def _ffd_grid_lines(disp: np.ndarray, cells: int, size: int = FFD_SCENE,
                    n_lines: int = 17, n_pts: int = 400):
    """The image of an evenly spaced grid under x -> x + u(x).

    Mapping a polyline forward only needs u at every sample, so no inversion is
    required -- which is what lets the folding figure be drawn at all, since a
    folded map has no single-valued inverse.

    The polyline samples are continuous positions in [0, size], not pixel indices,
    so the displacement is read through the same sampler the content uses. Reading
    it with `disp[row, col]` instead would silently shift the grid by up to a
    pixel and, worse, misindex wherever the two grids differ in resolution.
    """
    edges = np.linspace(0.0, size, n_lines)
    u = np.linspace(0.0, size, n_pts)
    lines = []
    for g in edges:
        for fixed, varying in ((0, 1), (1, 0)):
            pts = np.empty((n_pts, 2))
            pts[:, fixed] = g
            pts[:, varying] = u
            dd = _ffd_sample_disp(disp, pts[:, 0], pts[:, 1])
            lines.append((pts[:, 0] + dd[:, 0], pts[:, 1] + dd[:, 1]))
    return lines


def _ffd_axes(ax, lim: float) -> None:
    """Square pixel axes, matching _tps_axes but in pixel units."""
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_aspect("equal")
    ax.tick_params(labelsize=8)
    ax.set_xlabel(r"$x$ (像素)", fontsize=9.5)
    ax.set_ylabel(r"$y$ (像素)", fontsize=9.5)
    for side in ax.spines.values():
        side.set_edgecolor("0.72")
        side.set_linewidth(0.8)


def _ffd_lattice_panel(ax, cells: int, size: int = FFD_SCENE,
                       limits: tuple[float, float] | None = None) -> None:
    """Draw the domain, the anchors, and the cell boundaries.

    The outer ring is drawn whether or not it is a degree of freedom -- that is
    the whole subject of fig1_4_ffd_ring -- and it is drawn in a different colour
    so that the figure says which anchors are inside the image.
    """
    h = size / cells
    lim = size if limits is None else limits[1]
    ax.add_patch(Rectangle((0, 0), size, size, facecolor="0.965", edgecolor="none",
                           zorder=0))
    for k in range(cells + 1):
        ax.plot([k * h, k * h], [0, size], color="0.82", lw=0.8, zorder=1)
        ax.plot([0, size], [k * h, k * h], color="0.82", lw=0.8, zorder=1)
    ax.add_patch(Rectangle((0, 0), size, size, facecolor="none", edgecolor="0.35",
                           lw=1.2, zorder=2))
    gx, gy = _ffd_anchor_xy(cells, size)
    inside = (gx >= 0) & (gx <= size) & (gy >= 0) & (gy <= size)
    ax.plot(gx[inside], gy[inside], "o", ms=4.2, mfc="white", mec="0.2", mew=1.0,
            zorder=5, ls="none")
    ax.plot(gx[~inside], gy[~inside], "o", ms=4.2, mfc="0.72", mec="0.35", mew=0.9,
            zorder=5, ls="none")


def _basis(t):
    """The four cubic B-spline pieces, evaluated pointwise.

    This used to be a copy of the one in the second chapter's own script; that
    script and its figure are gone (chapter 2 now shows this figure), so this is
    the only copy left.
    """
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


def fig_ffd_lattice() -> None:
    """The control lattice: domain, interior anchors, outer ring, and one cell's
    sixteen taps."""
    cells, size = FFD_CELLS, FFD_SCENE
    h = size / cells
    gx, gy = _ffd_anchor_xy(cells, size)

    # Which cell to highlight, and its 4x4 stencil.  Cell (5, 3) is off-centre on
    # purpose: a centred cell would make the stencil look symmetric with the ring,
    # and the point is precisely that a cell reaches one anchor beyond each side.
    cx, cy = 5, 3
    print(f"  lattice: {cells} cells per axis, h = {h:.1f} px, "
          f"{cells + 3} anchors per axis ({cells + 3}**2 = {(cells + 3) ** 2} total)")
    print(f"  highlighted cell ({cx}, {cy}) spans x in [{cx * h:.0f}, {(cx + 1) * h:.0f}], "
          f"y in [{cy * h:.0f}, {(cy + 1) * h:.0f}]; its taps are anchors "
          f"ix = {cx - 1}..{cx + 2}, iy = {cy - 1}..{cy + 2}")

    fig = plt.figure(figsize=(11.2, 5.0), dpi=150)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.12], left=0.055, right=0.985,
                          top=0.88, bottom=0.115, wspace=0.20)

    # ---- (a) the whole lattice
    ax = fig.add_subplot(gs[0])
    _ffd_lattice_panel(ax, cells, size)
    pad = 1.7 * h
    ax.set_xlim(-pad, size + pad)
    ax.set_ylim(-pad, size + pad)
    ax.set_aspect("equal")
    ax.set_title(r"(a) 控制网格: $n_1=n_2=" + f"{cells}$ 个单元，"
                 r"每维 $n_r+3$ 个锚点", fontsize=11, pad=7)
    ax.set_xlabel(r"$x$ (像素)", fontsize=9.5)
    ax.set_ylabel(r"$y$ (像素)", fontsize=9.5)
    ax.tick_params(labelsize=8)
    # Labelled in the margins with no leader lines: every route from a margin into
    # the plot crosses an anchor row, and a crossing leader reads as if it pointed
    # at whatever it happens to pass over. The grey colour already says which
    # anchors are outside the image, so the text only has to name that colour.
    # Both labels go where nothing is drawn: above the top ring row, and in the
    # axis's own bottom margin.
    ax.text(size * 0.5, pad * 1.45, "灰色: 外圈锚点，也在 $I_\\Phi$ 内",
            fontsize=8.8, color="0.35", ha="center", va="center")
    ax.text(size * 0.5, -pad * 0.95, "细黑框 = 图像边界",
            fontsize=8.8, color="0.35", ha="center", va="center")

    # ---- (b) one cell and its 16 taps
    ax = fig.add_subplot(gs[1])
    _ffd_lattice_panel(ax, cells, size)
    x0, y0 = cx * h, cy * h
    ax.add_patch(Rectangle((x0, y0), h, h, facecolor="#f6d9d9", edgecolor="crimson",
                           lw=1.6, zorder=3))
    ix = np.arange(cx - 1, cx + 3)
    iy = np.arange(cy - 1, cy + 3)
    for a in ix:
        for b in iy:
            ax.plot([a * h], [b * h], "o", ms=9.5, mfc="crimson", mec="white",
                    mew=1.2, zorder=6)
    ax.add_patch(Rectangle(((cx - 1) * h, (cy - 1) * h), 4 * h, 4 * h,
                           facecolor="none", edgecolor="crimson", lw=1.1, ls="--",
                           zorder=4))
    ax.text(x0 + h / 2, y0 + h / 2, "单元 $j$", ha="center", va="center",
            fontsize=9.5, color="crimson", zorder=7)
    ax.set_title(r"(b) 落在单元 $j$ 内的点只用到 $4\times4=16$ 个控制点", fontsize=11, pad=7)
    ax.set_xlim(x0 - 1.9 * h, x0 + 3.9 * h)
    ax.set_ylim(y0 - 1.9 * h, y0 + 3.9 * h)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$x$ (像素)", fontsize=9.5)
    ax.tick_params(labelsize=8)

    fig.savefig(OUT / "fig1_4_ffd_lattice.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_4_ffd_lattice.png")


def fig_ffd_support() -> None:
    """The four cubic pieces and the four taps of one cell.

    Section 4.3.2 previews the basis and chapter 2's 2.1 shows it as its own
    figure, so both chapters point at this one file.
    """
    t = np.linspace(0, 1, 400)
    B = _basis(t)
    sums = np.abs(B.sum(axis=0) - 1.0).max()
    print(f"  support: max |sum_l B_l(t) - 1| = {sums:.2e}")

    fig, ax = plt.subplots(1, 2, figsize=(10.6, 4.0), dpi=150)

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
    ax[1].set_xlabel(r"锚点坐标 (单位: 格宽 $h$)")
    ax[1].set_title(r"(b) 单元 $k$ 的 $4$ 个 tap: 锚点 $k-1,\dots,k+2$",
                    fontsize=11)
    ax[1].legend(fontsize=9, ncol=2)
    ax[1].grid(alpha=0.3)
    ax[1].set_xlim(-1.6, 2.6)
    ax[1].set_ylim(0, 0.80)

    fig.tight_layout()
    fig.savefig(OUT / "fig1_4_ffd_support.png", dpi=170, facecolor="white")
    plt.close(fig)
    print("wrote fig1_4_ffd_support.png")


def fig_ffd_ring() -> None:
    """One row of the field: ring free against ring pinned to zero.

    The two cases differ only in the twelve anchors of the outer ring, and the
    figure exists because that difference is easy to dismiss as a border detail
    when in fact it decides whether the model can reproduce a pure translation.
    """
    cells, size = FFD_CELLS, FFD_SCENE
    h = size / cells

    lat_free = _ffd_lattice(cells, interior=(0.0, 5.0), ring=(0.0, 5.0))
    lat_pin = _ffd_lattice(cells, interior=(0.0, 5.0), ring=(0.0, 0.0))
    u_free = K.displacement_field(lat_free, (size, size))[..., 1]
    u_pin = K.displacement_field(lat_pin, (size, size))[..., 1]

    # Column means are the honest summary of "the left edge" / "the right edge":
    # a single pixel at y = 1 sits at t = 1/h inside its cell and is not the
    # extreme value, so quoting it as "the boundary" understates the falloff.
    print(f"  ring free:  u2 min {u_free.min():.2f} max {u_free.max():.2f}  "
          f"(constant to {np.ptp(u_free):.2e})")
    mid = size // 2
    print(f"  ring pinned: u2 min {u_pin.min():.2f} max {u_pin.max():.2f}  "
          f"centre {u_pin[mid, mid]:.2f} | mid-edge left/right "
          f"{u_pin[mid, 0]:.2f}/{u_pin[mid, -1]:.2f} | column means "
          f"{u_pin[:, 0].mean():.2f}/{u_pin[:, -1].mean():.2f} | corners "
          f"{u_pin[0, 0]:.2f}/{u_pin[0, -1]:.2f}/{u_pin[-1, 0]:.2f}/"
          f"{u_pin[-1, -1]:.2f}")
    if np.ptp(u_free) > 1e-9:
        raise AssertionError(
            f"a lattice constant over all of I_Phi must give a constant field, "
            f"got a spread of {np.ptp(u_free):.3e}")

    fig = plt.figure(figsize=(11.2, 4.6), dpi=150)
    xs = np.arange(size)

    # ---- (a) the profile, both cases
    ax = fig.add_axes([0.065, 0.135, 0.415, 0.745])
    ax.axhline(5.0, color="crimson", lw=2.4, label=r"$I_\Phi$ 全部取 $5$", zorder=3)
    ax.plot(xs, u_pin[-1, :], color="#1f4fa8", lw=1.9,
            label=r"外圈留 $0$ (下边界 $y=1$)", zorder=4)
    ax.plot(xs, u_pin[:, 0], color="#1f4fa8", lw=0.0, marker="", zorder=4)
    ax.set_xlim(0, size - 1)
    ax.set_ylim(3.2, 5.25)
    ax.set_xlabel(r"$x$ (像素)", fontsize=10)
    ax.set_ylabel(r"垂直位移 $u_2$ (像素)", fontsize=10)
    ax.set_title(r"(a) 同一行上的位移剖面", fontsize=11.5, pad=8)
    ax.legend(fontsize=9, loc="center left")
    ax.grid(alpha=0.3)
    ax.tick_params(labelsize=8.5)
    ax.annotate(r"中心仍是 $5.00$", xy=(size / 2, 5.02), xytext=(size * 0.5, 4.74),
                fontsize=8.6, color="crimson",
                arrowprops=dict(arrowstyle="->", color="crimson", lw=0.9))
    # This row is the image's bottom boundary (y = 1), so its two ends are the two
    # bottom CORNERS -- and the text quotes the two boundary COLUMN MEANS, 4.12 and
    # 4.27, which are different numbers for different things.  Labelling them "左端
    # / 右端" invited reading them as the 4.12/4.27 pair; they are not.  The row's
    # own summary is that it runs 3.59 -> about 4.31 -> 3.72, so the left corner is
    # pinned noticeably tighter than the right one, which is the asymmetry.
    ax.annotate(f"左下角 {u_pin[-1, 0]:.2f}", xy=(0.5, u_pin[-1, 0]),
                xytext=(size * 0.10, 3.62), fontsize=8.6, color="#1f4fa8",
                arrowprops=dict(arrowstyle="->", color="#1f4fa8", lw=0.9))
    ax.annotate(f"右下角 {u_pin[-1, -1]:.2f}", xy=(size - 1.5, u_pin[-1, -1]),
                xytext=(size * 0.60, 3.44), fontsize=8.6, color="#1f4fa8",
                arrowprops=dict(arrowstyle="->", color="#1f4fa8", lw=0.9))
    ax.annotate(f"角上最深 {u_pin.min():.2f}", xy=(1.0, u_pin[-2, 1]),
                xytext=(size * 0.055, 3.30), fontsize=8.6, color="#1f4fa8",
                arrowprops=dict(arrowstyle="->", color="#1f4fa8", lw=0.9))

    # ---- (b) the field as an image, ring pinned
    ax = fig.add_axes([0.535, 0.135, 0.335, 0.745])
    im = ax.imshow(u_pin, origin="lower", extent=[0, size, 0, size], cmap="viridis",
                   vmin=3.4, vmax=5.05)
    gx, gy = _ffd_anchor_xy(cells, size)
    ax.plot(gx, gy, "o", ms=2.6, mfc="white", mec="0.25", mew=0.5, ls="none", zorder=5)
    ax.set_title(r"(b) 外圈留 $0$ 的整幅 $u_2$", fontsize=11.5, pad=8)
    ax.set_xlabel(r"$x$ (像素)", fontsize=9.5)
    ax.set_ylabel(r"$y$ (像素)", fontsize=9.5)
    ax.tick_params(labelsize=8)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label(r"$u_2$ (像素)", fontsize=9)
    cb.ax.tick_params(labelsize=8)

    fig.savefig(OUT / "fig1_4_ffd_ring.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_4_ffd_ring.png")


def _ffd_checker_lattice(cells: int, amplitude: float):
    """The classic folding probe: neighbouring anchors pushed opposite ways.

    Each anchor's displacement is +/- amplitude in both components, with the sign
    alternating like a checkerboard.  This is the configuration the text's
    displacement bound is about, and it is the one deck/ppt/code/test_ffd.py
    already uses, so the figure and the test cannot drift apart.
    """
    lat = np.zeros((cells + 3, cells + 3, 2))
    for i in range(cells + 3):
        for j in range(cells + 3):
            s = 1.0 if (i + j) % 2 == 0 else -1.0
            lat[i, j] = [s * amplitude, s * amplitude]
    return lat


def fig_ffd_folding() -> None:
    """One cell of displacement is safe; more than that folds."""
    size, cells = FFD_SCENE, FFD_CELLS
    h = size / cells
    gx, gy, rgb, t, half = _ffd_canvas(size)

    reports = []
    for amplitude in (2.5 * h, 4.0 * h):
        lat = _ffd_checker_lattice(cells, amplitude)
        disp = K.displacement_field(lat, (size, size))
        det = _ffd_det(disp)
        ratio = float((det <= 0).mean())
        reports.append((amplitude / h, disp, det, ratio))
        print(f"  amplitude {amplitude / h:.1f} cells ({amplitude:.1f} px): "
              f"det J_T in [{det.min():.3f}, {det.max():.3f}], "
              f"inverted {ratio * 100:.3f}%")
    if reports[0][3] > 0.0:
        raise AssertionError(
            "the 2.5-cell case is supposed to stay unfolded; if it now folds, the "
            "figure no longer shows a threshold")
    if reports[1][3] <= 0.0:
        raise AssertionError(
            "the 4.0-cell case is supposed to fold; increase the amplitude")

    # A proper 2x2 grid.  Placing four axes by hand left the top row's x-label
    # colliding with the bottom row's title, so a gridspec does the spacing and
    # both rows carry titles and labels.
    vmax_det = max(float(np.abs(det).max()) for _, _, det, _ in reports)
    fig = plt.figure(figsize=(10.2, 6.4), dpi=150)
    gs = fig.add_gridspec(2, 2, left=0.085, right=0.935, top=0.925, bottom=0.075,
                          wspace=0.26, hspace=0.34)
    for col, (amp, disp, det, ratio) in enumerate(reports):
        # ---- top row: the field, with the grid image on top
        ax = fig.add_subplot(gs[0, col])
        v = float(np.abs(disp).max())
        ax.imshow(disp[..., 1], origin="lower", extent=[0, size, 0, size],
                  cmap="coolwarm", vmin=-v, vmax=v)
        for xs, ys in _ffd_grid_lines(disp, cells, size):
            ax.plot(xs, ys, color="k", lw=0.5, alpha=0.55, zorder=4)
        gx_a, gy_a = _ffd_anchor_xy(cells, size)
        ax.plot(gx_a, gy_a, "o", ms=2.2, mfc="white", mec="0.15", mew=0.5,
                ls="none", zorder=5)
        ax.set_title(rf"({'ab'[col]}) 位移界 $\delta_c = {amp:.1f}h$"
                     rf"{' (网格线开始自交)' if ratio > 0 else ' (无折叠)'}",
                     fontsize=11, pad=6)
        _ffd_axes(ax, size)
        cb = fig.colorbar(ax.images[0], ax=ax, fraction=0.046, pad=0.03)
        cb.set_label(r"$u_2$ (像素)", fontsize=8.5)
        cb.ax.tick_params(labelsize=7)

        # ---- bottom row: det J_T, diverging and CENTRED ON ZERO.  The centre is
        # what makes the sign readable: coolwarm's 0 end is BLUE, so mapping
        # "unfolded" to 0.0 painted every unfolded panel blue while the caption
        # said blue meant det < 0.  With vmin = -vmax = 0 the neutral colour is a
        # positive value and the sign lives in which half of the map is used.
        ax = fig.add_subplot(gs[1, col])
        im = ax.imshow(det, origin="lower", extent=[0, size, 0, size], cmap="coolwarm",
                       vmin=-vmax_det, vmax=vmax_det)
        ax.contour(np.linspace(0, size, size), np.linspace(0, size, size), det,
                   levels=[0.0], colors="k", linewidths=1.6)
        gx_a, gy_a = _ffd_anchor_xy(cells, size)
        ax.plot(gx_a, gy_a, "o", ms=2.2, mfc="white", mec="0.15", mew=0.5,
                ls="none", zorder=5)
        ax.set_title(rf"({'cd'[col]}) $\det\mathbf{{J}}_T$ (黑线 $=0$): "
                     rf"翻面 {ratio * 100:.1f}%，最小 {det.min():+.2f}", fontsize=11, pad=6)
        _ffd_axes(ax, size)
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        cb.set_label(r"$\det\mathbf{J}_T$", fontsize=8.5)
        cb.ax.tick_params(labelsize=7)
        cb.ax.axhline(0.0, color="k", lw=1.2)

    fig.savefig(OUT / "fig1_4_ffd_folding.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_4_ffd_folding.png")


def cell_weights(pos: np.ndarray, cells: int, cell_size: float):
    """Cell index and the four cubic weights for 1-D positions `pos`.

    The same convention as `ffd_registration.displacement_field`: a point in cell
    j uses taps l = 0..3, which are the anchors j + l - 1.  Written out here rather
    than imported because the kernel does not expose it, and the figures need the
    mapping explicitly in order to build a least-squares system.
    """
    t = np.asarray(pos, dtype=float) / cell_size
    cell = np.floor(t).astype(np.int64)
    return cell, K.cubic_bspline_weights(t - cell)


def _ffd_circle_target(size: int, square_half: float):
    """The FORWARD field of the square -> circumcircle deformation, on the canvas.

    This is section 4.3.1's thin-plate spline: the same 17 control points, the same
    map.  The two rows of fig1_4_tps_vs_ffd are then two parameterisations of ONE
    deformation rather than two different ones.

    The obvious alternative -- the radial map, which is exact by construction -- is
    worse here, and why is the point of the figure.  A radial map carries the
    square's boundary radius rho(theta) = s / max(|cos|, |sin|), whose derivative
    jumps by 2R at each of the four corners.  A Cartesian tensor-product B-spline
    can only round that crease off over one cell, so its error is proportional to
    h: measured on the boundary, a radial target fitted with 16 x 16 cells lands
    1.28 px off, 24 x 24 lands 0.94 px off, 48 x 48 lands 0.53 px off, and it
    never converges at a usable lattice size.  The TPS field is analytic, the
    lattice reproduces it to 0.09 px, and what is left -- 0.49 px -- is the TPS
    map's own distance from the circle: it pins 16 boundary points, and between
    them the boundary bulges out by 0.46 px.

    Neither is exact, and neither can be.  Mapping a square onto a circle has a
    genuine singularity at every corner (the conformal map has a z^(1/2) one
    there), so an exactly circular boundary forces a corner into the displacement
    field -- precisely the thing a 16 x 16 lattice cannot represent.  Exactness and
    smoothness are not both available; the figure shows the smooth one and prints
    what it costs.

    The p = 8 superellipse of `fig_displacement_fields` would be wrong here either
    way: it is smooth, but it reads 41.50 where the square is at 45.25, so a map
    built on it drives the four corners 3.8 px past the circumcircle.  That figure
    draws a surface and needs the smoothness; this one is checked against the
    circle section 4.3.1 defines.

    Positions, not array indices.  The kernel's convention is that pixel (row, col)
    sits at (col, size - row) -- `warp` and `displacement_field` both say so.  Using
    (col + 0.5, size - row) was wrong by half a pixel, and the fit is sensitive
    enough to show it: a lattice refitted from its own output came back different
    by 4.0 instead of 1e-12.
    """
    centre = size / 2.0
    cols, rows = np.arange(size), np.arange(size)
    X, Y = np.meshgrid(cols.astype(float), (size - rows).astype(float))
    phi, phi_prime, _ = tps_square_to_circle(5)
    tps = TPS(phi, phi_prime)
    q = np.stack([(X - centre) / square_half, (Y - centre) / square_half], axis=-1)
    mapped = tps(q)
    return ((mapped[..., 0] - q[..., 0]) * square_half,
            (mapped[..., 1] - q[..., 1]) * square_half, X, Y)


def _ffd_weight_matrix(px: np.ndarray, py: np.ndarray, cells: int,
                       size: int) -> np.ndarray:
    """B-spline weights: one row per point, one column per control point.

    This is `displacement_field` written as a matrix, so a lattice can be *solved
    for* rather than evaluated.  It has to agree with the kernel exactly, and it is
    checked that way: `K.displacement_field` of a random lattice, pushed through
    this matrix and back with lstsq, returns the same lattice to 3.6e-12.  The
    check is what caught the half-pixel frame error -- with (col + 0.5, size - row)
    the same round trip came back different by 4.0.

    Point positions, not array indices -- see `_ffd_circle_target`.
    """
    cell_w = size / cells
    cx, bx = cell_weights(px, cells, cell_w)
    cy, by = cell_weights(py, cells, cell_w)
    W = np.zeros((px.size, (cells + 3) ** 2))
    rows = np.arange(px.size)
    for l in range(4):
        for k in range(4):
            # Same clip as displacement_field, for the same reason.
            idx = (np.clip(cy + k, 0, cells + 2) * (cells + 3)
                   + np.clip(cx + l, 0, cells + 2))
            W[rows, idx] += by[k] * bx[l]
    return W


def _ffd_fit_to_circle(cells: int, size: int, square_half: float):
    """Least-squares fit of the control lattice to the square -> circle map.

    Exact interpolation is not an option: the TPS figure pins 17 control points,
    and 17 constraints cannot determine (cells + 3)^2 parameters.  Projecting the
    whole field instead leaves a residual of 0.09 px, and the square's boundary
    lands 0.49 px off the circumcircle -- almost all of which is the target map's
    own deviation, not the lattice's.  The figure prints both numbers rather than
    leaving the eye to guess.
    """
    wx, wy, X, Y = _ffd_circle_target(size, square_half)
    W = _ffd_weight_matrix(X.ravel(), Y.ravel(), cells, size)
    b = np.stack([wx.ravel(), wy.ravel()], axis=1)
    # Without a penalty the projection is ill-conditioned enough to be useless:
    # at 16 x 16 cells it puts det J_T as low as -0.49 (the map folds) and the
    # forward map can no longer be inverted at all (closed-loop error 6.6e+02 px).
    # The penalty is the kernel's own bending energy, scaled to the data term.
    D = _ffd_second_difference(cells + 3)
    lam = 1e-3 * W.shape[0] / D.shape[0]
    A = np.vstack([W, np.sqrt(lam) * D])
    rhs = np.vstack([b, np.zeros((D.shape[0], 2))])
    sol, *_ = np.linalg.lstsq(A, rhs, rcond=None)
    lat = sol.reshape(cells + 3, cells + 3, 2)
    bend = float(((D @ sol) ** 2).sum())
    if abs(bend - K.bending_energy(lat)) > 1e-9 * max(bend, 1.0):
        raise AssertionError(
            "the fit's second-difference penalty is not K.bending_energy, so the "
            "regulariser in the figure would not be the lecture's")
    return lat, float(np.abs(W @ sol - b).max())


def _ffd_second_difference(n: int) -> np.ndarray:
    """The operator whose squared norm is `K.bending_energy`, for one component.

    D a sums the second differences of an (n, n) lattice along both axes; applied
    to the (n*n, 2) stack of both components, ||D a||^2 is exactly the kernel's
    bending energy, which `_ffd_fit_to_circle` checks rather than assumes.
    """
    rows = 2 * n * (n - 2)
    D = np.zeros((rows, n * n))
    k = 0
    for i in range(n - 2):
        for j in range(n):
            D[k, (i + 2) * n + j] = 1.0
            D[k, (i + 1) * n + j] = -2.0
            D[k, i * n + j] = 1.0
            k += 1
    for i in range(n):
        for j in range(n - 2):
            D[k, i * n + j + 2] = 1.0
            D[k, i * n + j + 1] = -2.0
            D[k, i * n + j] = 1.0
            k += 1
    return D


def _ffd_field_at(lat: np.ndarray, cells: int, size: int, xs, ys):
    """The lattice's own field at arbitrary positions, straight from the basis.

    Reading the raster `displacement_field` returns with map_coordinates instead
    would clamp outside the pixel grid, and the Newton inversion below probes a
    quarter of a pixel past wherever it currently stands.  The basis is exact
    anywhere the anchors reach, so it is used directly and nothing in the FFD row
    is clamped.
    """
    shape = np.shape(xs)
    W = _ffd_weight_matrix(np.asarray(xs, dtype=float).ravel(),
                           np.asarray(ys, dtype=float).ravel(), cells, size)
    v = W @ lat.reshape(-1, 2)
    return v[:, 0].reshape(shape), v[:, 1].reshape(shape)


def _ffd_invert(lat: np.ndarray, cells: int, size: int, xs, ys, iterations: int = 60):
    """Phi^{-1} at the positions (xs, ys), by Newton with a difference Jacobian.

    The lattice holds the FORWARD field, so panels (e), (g) and (h) need no
    inversion at all -- they are the lattice.  Rendering (f) does: `warp` resamples
    at x + u(x) and therefore wants the backward map.  For this deformation the
    inverse never leaves the canvas (the preimage of (0, 64) is (18.75, 64), and
    the canvas corners are fixed points), so the iteration only ever evaluates the
    field where the fit actually constrains it.

    Everything is in physical coordinates.  `disp[row, col]` belongs to the
    position (col, size - row); using the array index AS the position is a y-flip,
    and that flip is what once made the centre of a radial map -- a fixed point --
    appear to move 6 px.

    Returns the source positions and the closed-loop error max |Phi(Phi^{-1}) - q|.
    """
    qx = np.asarray(xs, dtype=float)
    qy = np.asarray(ys, dtype=float)
    px, py = qx.copy(), qy.copy()
    step = 0.25
    for _ in range(iterations):
        wx, wy = _ffd_field_at(lat, cells, size, px, py)
        rx, ry = px + wx - qx, py + wy - qy
        if np.hypot(rx, ry).max() < 1e-11:
            break
        w1x, w1y = _ffd_field_at(lat, cells, size, px + step, py)
        w2x, w2y = _ffd_field_at(lat, cells, size, px, py + step)
        a11 = 1.0 + (w1x - wx) / step
        a21 = (w1y - wy) / step
        a12 = (w2x - wx) / step
        a22 = 1.0 + (w2y - wy) / step
        det = a11 * a22 - a12 * a21
        det = np.where(np.abs(det) < 1e-9, 1e-9, det)
        px = px - (a22 * rx - a12 * ry) / det
        py = py - (-a21 * rx + a11 * ry) / det
    wx, wy = _ffd_field_at(lat, cells, size, px, py)
    residual = float(np.hypot(px + wx - qx, py + wy - qy).max())
    return px, py, residual


def _ffd_square_boundary_points(square_half: float, centre: float, n_per_edge: int = 400):
    """Points on the square's boundary, as positions in the canvas frame."""
    u = np.linspace(-square_half, square_half, n_per_edge, endpoint=False)
    pts = np.concatenate([
        np.stack([u, np.full_like(u, square_half)], 1),
        np.stack([np.full_like(u, square_half), -u], 1),
        np.stack([-u, np.full_like(u, -square_half)], 1),
        np.stack([np.full_like(u, -square_half), u], 1)])
    return pts[:, 0] + centre, pts[:, 1] + centre


FFD_CELL_SET = (4, 6, 8)
"""The three lattices fig1_4_ffd_cell compares, in cells per axis.

Measured on the section 4.3.1 map: 4 cells land the square's boundary 2.771 px off
the circumcircle -- a rounded square, not a circle; 6 cells land it 1.940 px off;
8 cells 0.540 px.  Sixteen cells give 0.488 px, and that 0.488 is the TARGET's own
0.478 px, so there is nothing left to see after 8 and nothing to draw at 16.
"""


def fig_ffd_cell() -> None:
    """What the cell width buys on the section 4.3.1 map, and where it stops.

    All three rows fit the SAME target by least squares -- the thin-plate spline of
    section 4.3.1, the one the TPS row of fig1_4_tps_vs_ffd draws -- so the rows
    differ in exactly one thing, the cell width.  (An earlier version projected an
    artificial Gaussian bump instead.  That showed the cell width too, but it said
    nothing about the deformation the section is actually about, and it could not
    show where the returns stop.)

    The returns stop early.  4 cells to 8 takes the square's boundary from 2.77 px
    off the circumcircle to 0.54 px, and that IS visible: at 4 the boundary is a
    rounded square.  8 cells to 16 takes it to 0.49 px, which is not, because
    0.48 px is the target's own distance from the circle -- it pins only 16
    boundary points and bulges out between them.  A finer lattice keeps improving
    the FIELD (the fit residual falls from 0.382 px at 8 cells to 0.086 px at 16)
    but not the thing the eye is judging.
    """
    size = FFD_SCENE
    centre, half_side = size / 2.0, size / 4.0
    R = half_side * np.sqrt(2.0)
    gx, gy, rgb, t, _ = _ffd_canvas(size)
    bx, by = _ffd_square_boundary_points(half_side, centre)

    rows = []
    for cells in FFD_CELL_SET:
        lat, fit = _ffd_fit_to_circle(cells, size, half_side)
        fwd = K.displacement_field(lat, (size, size))   # the lattice IS this field
        det = _ffd_det(fwd)
        ex, ey = _ffd_field_at(lat, cells, size, bx, by)
        border = np.hypot(bx + ex - centre, by + ey - centre) - R
        sx, sy, inv = _ffd_invert(lat, cells, size, gx, gy)
        inside = (sx >= 0) & (sx <= size) & (sy >= 0) & (sy <= size)
        warped = np.where(inside[..., None],
                          np.clip(_tps_sample(rgb, t, np.stack([sx, sy], -1)), 0, 1),
                          1.0)
        rows.append(dict(cells=cells, lat=lat, fwd=fwd, det=det, warped=warped,
                         fit=fit, bmax=float(np.abs(border).max()),
                         brms=float(np.sqrt((border ** 2).mean())), inv=inv))
        print(f"  n = {cells:2d} ({cells + 3}x{cells + 3} = {(cells + 3) ** 2:3d} "
              f"anchors, h = {size / cells:5.2f} px): field fit {fit:6.3f} px | "
              f"boundary {np.abs(border).max():6.3f} px off the circle "
              f"(rms {np.sqrt((border ** 2).mean()):.3f}) | inversion {inv:.1e} | "
              f"det J in [{det.min():.3f}, {det.max():.3f}]")

    # The figure's whole content is a comparison, so the comparison is asserted.
    if min(r["det"].min() for r in rows) <= 0.0:
        raise AssertionError("one of the three lattices folds; the figure says none do")
    if rows[0]["bmax"] < 1.5:
        raise AssertionError(
            f"the {rows[0]['cells']}-cell lattice is only {rows[0]['bmax']:.3f} px off "
            f"the circle, so the figure no longer shows that a coarse one fails")
    if rows[-1]["bmax"] > 1.0:
        raise AssertionError(
            f"the {rows[-1]['cells']}-cell lattice is {rows[-1]['bmax']:.3f} px off "
            f"the circle, so the figure no longer shows that 8 cells suffice")

    fig = plt.figure(figsize=(14.6, 8.6), dpi=150)
    # Seven gridspec columns: four panel columns, and a narrow colourbar column
    # after each of the last three.  Reserving them is what keeps the panel columns
    # the same width in all three rows -- `fig.colorbar(ax=[three axes])` does NOT
    # span a gridspec block, it shrinks whichever axes it picks, and the middle row
    # came out narrower than the other two.
    gs = fig.add_gridspec(3, 7, width_ratios=[1.0, 1.0, 0.055, 1.0, 0.055, 1.0, 0.055],
                          left=0.045, right=0.965, top=0.945, bottom=0.055,
                          wspace=0.24, hspace=0.40)
    panel_col = (0, 1, 3, 5)
    # One colour scale per column, shared by the three rows: with three rows on
    # screen the only way to compare them is the colour, and a per-row scale would
    # hide the coarse lattice's overshoot (it reaches 28 px where the target does
    # 13) behind a rescaled axis.
    m_w = max(float(np.abs(r["fwd"]).max()) for r in rows)
    norm_det = TwoSlopeNorm(vcenter=1.0,
                            vmin=min(float(r["det"].min()) for r in rows),
                            vmax=max(float(r["det"].max()) for r in rows))
    th = np.linspace(0.0, 2.0 * np.pi, 400)
    handle = {}
    for row, d in enumerate(rows):
        cells = d["cells"]
        gx_a, gy_a = _ffd_anchor_xy(cells, size)
        inb = (gx_a >= 0) & (gx_a <= size) & (gy_a >= 0) & (gy_a <= size)
        tag = "abcdefghijkl"[row * 4:(row + 1) * 4]

        # ---- the result, the lattice, and where each control point goes
        ax = fig.add_subplot(gs[row, panel_col[0]])
        ax.imshow(d["warped"], extent=[0, size, 0, size], origin="lower",
                  interpolation="bilinear")
        for iy, ix in zip(*np.nonzero(inb)):
            dx, dy = d["lat"][iy, ix]
            if np.hypot(dx, dy) < 0.6:
                continue
            ax.annotate("", xy=(gx_a[iy, ix] + dx, gy_a[iy, ix] + dy),
                        xytext=(gx_a[iy, ix], gy_a[iy, ix]),
                        arrowprops=FFD_ARROW, zorder=7)
        ax.plot(gx_a[inb], gy_a[inb], "o", ms=1.5, mfc="crimson", mec="none",
                ls="none", zorder=6)
        ax.plot(centre + R * np.cos(th), centre + R * np.sin(th), **FFD_CIRCLE)
        ax.set_title(rf"({tag[0]}) $n={cells}$ (${cells + 3}\times{cells + 3}"
                     rf"={((cells + 3) ** 2)}$ 个锚点)", fontsize=9.5, pad=6)
        _ffd_axes(ax, size)
        if row != len(rows) - 1:
            ax.set_xlabel("")

        # ---- two views of the field the lattice holds
        for col, (data, cmap, vmin, vmax, key, title) in enumerate([
                (d["fwd"][::-1, :, 1], "coolwarm", -m_w, m_w, "w2",
                 rf"({tag[1]}) $w_2$ (像素)"),
                (np.abs(d["fwd"][::-1]).max(axis=-1), "magma", 0.0, m_w, "abs",
                 rf"({tag[2]}) $\|\mathbf{{w}}\|$ (像素)")]):
            ax = fig.add_subplot(gs[row, panel_col[1 + col]])
            im = ax.imshow(data, extent=[0, size, 0, size], origin="lower",
                           cmap=cmap, vmin=vmin, vmax=vmax)
            ax.plot(gx_a[inb], gy_a[inb], "o", ms=1.3, mfc="white", mec="none",
                    ls="none", zorder=6)
            ax.set_title(title, fontsize=9.5, pad=6)
            _ffd_axes(ax, size)
            ax.set_ylabel("")
            if row != len(rows) - 1:
                ax.set_xlabel("")
            handle[key] = im

        # ---- the cost, on the scale shared by all three rows
        ax = fig.add_subplot(gs[row, panel_col[3]])
        im = ax.imshow(d["det"][::-1], extent=[0, size, 0, size], origin="lower",
                       cmap="PRGn", norm=norm_det)
        ax.plot(gx_a[inb], gy_a[inb], "o", ms=1.3, mfc="white", mec="none",
                ls="none", zorder=6)
        ax.set_title(rf"({tag[3]}) $\det\mathbf{{J}}_T$", fontsize=9.5, pad=6)
        _ffd_axes(ax, size)
        ax.set_ylabel("")
        if row != len(rows) - 1:
            ax.set_xlabel("")
        handle["det"] = im

    # No labels on the bars: the column titles carry the quantity and the
    # unit, and a label here would run into the next column.
    for cax_col, key in ((2, "w2"), (4, "abs"), (6, "det")):
        cb = fig.colorbar(handle[key], cax=fig.add_subplot(gs[:, cax_col]))
        cb.ax.tick_params(labelsize=7)

    fig.savefig(OUT / "fig1_4_ffd_cell.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_4_ffd_cell.png")


def _field_at_positions(field: np.ndarray, size: int, x, y) -> np.ndarray:
    """Read a field drawn on the 2*size+1 content grid, at pixel positions.

    `_ffd_canvas` samples the content at positions 0, 0.5, ..., size, so a
    position p is array index p / size * 2 * size with no half-pixel anywhere: the
    grid's samples ARE the positions.  Reading the field by integer index instead
    would shift it by up to half a pixel.
    """
    from scipy.ndimage import map_coordinates
    n = field.shape[0] - 1
    c = np.stack([np.asarray(y, dtype=float) / size * n,
                  np.asarray(x, dtype=float) / size * n])
    return np.stack([map_coordinates(field[..., ch], c, order=1, mode="nearest")
                     for ch in (0, 1)], axis=-1)


def _tps_vs_ffd_axes(fig, row: int):
    """The four panel axes of one row of fig1_4_tps_vs_ffd.

    Four columns: the geometry, the deformed result, and the two views of the
    field.  The figure is wide because each panel still has to read as a square --
    the panels are equal-aspect, so a narrower row would simply shrink them.
    """
    base = 0.930 - row * 0.478
    return [fig.add_axes([x, base - 0.345, 0.185, 0.345])
            for x in (0.050, 0.280, 0.510, 0.740)]


def _draw_tps_row(fig, row: int, size: int, canvas) -> None:
    """The TPS row: the source, the result, and the field that produced it.

    The arrows are c_i = phi_i' - phi_i -- precisely the configuration
    fig1_4_tps_warp draws -- and the field panels show w(x) = T^{-1}(x) - x, the map
    those arrows come from, so w(phi_i) = c_i holds to 3.6e-14 and the two halves
    of the row cannot describe two different maps.  An earlier version drew, at
    those same points, the BACKWARD field T^{-1}(x) - x, which is a different
    quantity: at the zero-displacement corner (-1, -1) it reads [+7.8, +1.9] px.
    """
    gx, gy, rgb, t, _ = canvas
    half = size / 2.0                    # the canvas half-width, in pixels
    half_side = half / 2.0               # the scene's square half-side
    centre = half
    R = half_side * np.sqrt(2.0)

    phi, phi_prime, _ = tps_square_to_circle(5)
    tps = TPS(phi, phi_prime)
    c = (phi_prime - phi) * half_side
    phi_px = phi * half_side + centre
    phi_prime_px = phi_prime * half_side + centre
    q = np.stack([(gx - centre) / half_side, (gy - centre) / half_side], axis=-1)
    u = (tps(q) - q) * half_side         # [row, col, (u1, u2)], in pixels

    err_fit = float(np.abs(tps(phi) - phi_prime).max())
    err_arrow = float(np.abs(_field_at_positions(u, size, phi_px[:, 0],
                                                 phi_px[:, 1]) - c).max())
    # The result panel is the same map read backwards: T^{-1} at every output
    # pixel.  Newton converges on the whole canvas here, so the panel and the
    # fields above really are one map seen from its two sides.
    src, inv_res = tps.inverse(q)
    warped = np.clip(_tps_sample(rgb, t, np.stack(
        [src[..., 0] * half_side + centre, src[..., 1] * half_side + centre], -1)),
        0.0, 1.0)
    print(f"  TPS row: 17 control points, max |T(phi_i)-phi_i'| = {err_fit:.2e}, "
          f"field sampled at them is c_i to {err_arrow:.2e} px, "
          f"max |c_i| = {np.abs(c).max():.2f} px, max |w| = {np.abs(u).max():.2f} px, "
          f"Newton residual {inv_res:.2e}")
    if err_fit > 1e-9:
        raise AssertionError("TPS does not interpolate its own control points")
    if err_arrow > 0.05:
        raise AssertionError(
            "the arrows are not the field's values at the control points; the TPS "
            "row would be showing two different maps in one row")
    if inv_res > 1e-9:
        raise AssertionError(f"the result panel is not the inverse of the field "
                             f"panels: Newton residual {inv_res:.2e}")

    axes = _tps_vs_ffd_axes(fig, row)
    th = np.linspace(0.0, 2.0 * np.pi, 400)
    m = float(np.abs(u).max())

    # ---- (a) the source, the control points, their displacement, and the target
    ax = axes[0]
    ax.imshow(rgb, extent=[0, size, 0, size], origin="lower",
              interpolation="bilinear")
    ax.plot(phi_px[:, 0], phi_px[:, 1], "o", ms=3.4, mfc="crimson", mec="white",
            mew=0.8, ls="none", zorder=6)
    for i in range(len(phi)):
        if np.hypot(c[i, 0], c[i, 1]) < 1e-9:
            continue                     # the centre control point does not move
        ax.annotate("", xy=(phi_px[i, 0] + c[i, 0], phi_px[i, 1] + c[i, 1]),
                    xytext=(phi_px[i, 0], phi_px[i, 1]),
                    arrowprops=TPS_ARROW, zorder=7)
    ax.plot(centre + R * np.cos(th), centre + R * np.sin(th), **FFD_CIRCLE)
    ax.set_title(r"(a) 源图与箭头 $\mathbf{c}_i=\phi_i'-\phi_i$ (中心 $0$)",
                 fontsize=10.5, pad=6)
    _ffd_axes(ax, size)

    # ---- (b) the deformed result, with where the control points ended up
    ax = axes[1]
    ax.imshow(warped, extent=[0, size, 0, size], origin="lower",
              interpolation="bilinear")
    ax.plot(phi_prime_px[:, 0], phi_prime_px[:, 1], "o", ms=3.2, mfc="none",
            mec="crimson", mew=1.3, ls="none", zorder=6)
    ax.plot(centre + R * np.cos(th), centre + R * np.sin(th), **FFD_CIRCLE)
    ax.set_title(r"(b) 形变结果 $I_{\mathrm{m}}\circ T$: 正方形弯成外接圆",
                 fontsize=10.5, pad=6)
    _ffd_axes(ax, size)

    # ---- (c)(d) two views of the one field that did it
    ax = axes[2]
    ax.imshow(u[..., 1], extent=[0, size, 0, size], origin="lower",
              cmap="coolwarm", vmin=-m, vmax=m)
    ax.plot(phi_px[:, 0], phi_px[:, 1], **FFD_MARK)
    ax.set_title(r"(c) 正向位移场 $w_2$", fontsize=10.5, pad=6)
    _ffd_axes(ax, size)
    cb = fig.colorbar(ax.images[0], ax=ax, fraction=0.046, pad=0.025)
    cb.set_label(r"$w_2$ (像素)", fontsize=8.5)
    cb.ax.tick_params(labelsize=7)

    ax = axes[3]
    ax.imshow(np.abs(u).max(axis=-1), extent=[0, size, 0, size], origin="lower",
              cmap="magma", vmin=0.0, vmax=m)
    ax.plot(phi_px[:, 0], phi_px[:, 1], **FFD_MARK)
    ax.set_title(r"(d) $\|\mathbf{w}\|$", fontsize=10.5, pad=6)
    _ffd_axes(ax, size)
    cb = fig.colorbar(ax.images[0], ax=ax, fraction=0.046, pad=0.025)
    cb.set_label(r"$\|\mathbf{w}\|$ (像素)", fontsize=8.5)
    cb.ax.tick_params(labelsize=7)


def _draw_ffd_row(fig, row: int, size: int, canvas) -> None:
    """The FFD row: the same job done with a lattice of control points.

    The lattice holds the FORWARD displacement -- where each control point goes --
    so the arrows of (e) and the fields of (g)(h) are the lattice itself, with no
    inversion anywhere.  Rendering (f) needs the backward map, recovered by
    solving Phi(p) = x.  That keeps the row self-consistent: the picture the
    arrows promise and the picture (f) shows come from one lattice.

    This is the reverse of the usual presentation, where the lattice holds the
    backward field and the forward one has to be recovered.  Here the forward one
    is the one with a clean domain: it is what the arrows mean, it stays finite
    over the whole canvas, and every point the inversion visits is inside the
    canvas -- whereas the backward field near the canvas edge is an extrapolation
    the lattice was never fitted to.
    """
    gx, gy, rgb, t, _ = canvas
    half_side = size / 4.0
    centre = size / 2.0
    cells = FFD_FIT_CELLS
    R = half_side * np.sqrt(2.0)

    lat, fit_resid = _ffd_fit_to_circle(cells, size, half_side)
    # The lattice IS the forward field, so these are the numbers the panels show.
    fwd = K.displacement_field(lat, (size, size))         # [row, col, (u1, u2)]
    det = _ffd_det(fwd)
    src_x, src_y, inv_res = _ffd_invert(lat, cells, size, gx, gy)
    sampled = np.clip(_tps_sample(rgb, t, np.stack([src_x, src_y], -1)), 0.0, 1.0)
    # Near the canvas edge the preimage of a pixel leaves the canvas, and there the
    # basis `_ffd_weight_matrix` builds is a clamped extension rather than the
    # field that was fitted.  Those pixels are painted white instead, which costs
    # nothing as long as the band holds no content -- the source is white outside
    # the square -- and that is asserted rather than assumed.
    inside = (src_x >= 0.0) & (src_x <= size) & (src_y >= 0.0) & (src_y <= size)
    if not inside.all():
        far = np.maximum(np.abs(src_x - centre), np.abs(src_y - centre))
        bad = (far <= half_side + 2.0) & ~inside
        if bad.any():
            raise AssertionError(
                f"{int(bad.sum())} output pixels would read image content through a "
                f"position where the lattice's basis is clamped, not fitted")
    warped = np.where(inside[..., None], sampled, 1.0)

    # Where the square's boundary actually lands, measured on the continuous field
    # rather than on the raster, so the number is not a pixel-grid artefact.
    bx, by = _ffd_square_boundary_points(half_side, centre)
    wx, wy = _ffd_field_at(lat, cells, size, bx, by)
    b_err = np.hypot(bx + wx - centre, by + wy - centre) - R
    print(f"  FFD row: {cells}x{cells} lattice, field fit residual "
          f"{fit_resid:.3f} px | the square's boundary lands {np.abs(b_err).max():.3f} "
          f"px off the circumcircle (rms {np.sqrt((b_err ** 2).mean()):.3f}) | "
          f"inversion residual {inv_res:.2e} | forward field reaches "
          f"{np.abs(fwd).max():.2f} px | det J in [{det.min():.3f}, {det.max():.3f}] "
          f"| preimages span [{min(src_x.min(), src_y.min()):.2f}, "
          f"{max(src_x.max(), src_y.max()):.2f}]")
    if np.abs(b_err).max() > 1.0:
        raise AssertionError(
            f"the FFD result is {np.abs(b_err).max():.2f} px away from the "
            f"circumcircle; the figure would be claiming a circle it does not draw")
    if det.min() <= 0.0:
        raise AssertionError("the fitted lattice folds somewhere on the canvas")


    gx_a, gy_a = _ffd_anchor_xy(cells, size)
    inside = (gx_a >= 0) & (gx_a <= size) & (gy_a >= 0) & (gy_a <= size)
    axes = _tps_vs_ffd_axes(fig, row)
    th = np.linspace(0.0, 2.0 * np.pi, 400)

    # ---- (e) the source, the regular control grid, and where each point goes
    ax = axes[0]
    ax.imshow(rgb, extent=[0, size, 0, size], origin="lower",
              interpolation="bilinear")
    ax.plot(gx_a[inside], gy_a[inside], "o", ms=1.6, mfc="crimson", mec="none",
            ls="none", zorder=6)
    for iy, ix in zip(*np.nonzero(inside)):
        dx, dy = lat[iy, ix]
        if np.hypot(dx, dy) < 0.6:
            continue
        ax.annotate("", xy=(gx_a[iy, ix] + dx, gy_a[iy, ix] + dy),
                    xytext=(gx_a[iy, ix], gy_a[iy, ix]),
                    arrowprops=FFD_ARROW, zorder=7)
    ax.plot(centre + R * np.cos(th), centre + R * np.sin(th), **FFD_CIRCLE)
    ax.set_title(rf"(e) 源图与 ${cells}\times{cells}$ 控制点网格: 箭头 "
                 rf"$\mathbf{{w}}(\mathbf{{p}})$", fontsize=10.5, pad=6)
    _ffd_axes(ax, size)

    # ---- (f) the result: the same map, read backwards
    ax = axes[1]
    ax.imshow(warped, extent=[0, size, 0, size], origin="lower",
              interpolation="bilinear")
    ax.plot(centre + R * np.cos(th), centre + R * np.sin(th), **FFD_CIRCLE)
    ax.set_title(r"(f) 形变结果: 正方形弯成外接圆", fontsize=10.5, pad=6)
    _ffd_axes(ax, size)

    # ---- (g)(h) the forward field itself, flipped into the drawing frame
    m = float(np.abs(fwd).max())
    for col, (data, cmap, lo, title, label) in enumerate([
            (fwd[::-1, :, 1], "coolwarm", -m, r"(g) 正向位移场 $w_2$",
             r"$w_2$ (像素)"),
            (np.abs(fwd[::-1]).max(axis=-1), "magma", 0.0, r"(h) $\|\mathbf{w}\|$",
             r"$\|\mathbf{w}\|$ (像素)")]):
        ax = axes[2 + col]
        ax.imshow(data, extent=[0, size, 0, size], origin="lower", cmap=cmap,
                  vmin=lo, vmax=m)
        ax.plot(gx_a[inside], gy_a[inside], "o", ms=1.4, mfc="white", mec="none",
                ls="none", zorder=6)
        ax.set_title(title, fontsize=10.5, pad=6)
        _ffd_axes(ax, size)
        cb = fig.colorbar(ax.images[0], ax=ax, fraction=0.046, pad=0.025)
        cb.set_label(label, fontsize=8.5)
        cb.ax.tick_params(labelsize=7)


def fig_tps_vs_ffd() -> None:
    """Both rows bend the square onto its circumcircle; only the basis differs.

    TPS and FFD are shown doing the SAME job on the SAME object, so the only thing
    that varies between the rows is how the displacement is parameterised.  Each
    row carries the source with its control points and their displacements, the
    deformed result, the vertical component of the FORWARD displacement field, and
    its magnitude.  Both rows show the forward field: it is the one the arrows
    mean, and it is the one whose domain covers the figure.

    The TPS centre control point is left where it is: bending a square onto its
    circumcircle needs the 16 boundary points only, and moving the centre as well
    is a different demonstration (that is fig1_4_tps_folding).
    """
    size = FFD_SCENE
    print(f"figure fig1_4_tps_vs_ffd: canvas {size} px, square half-side "
          f"{size / 4.0:.1f} px, target radius {size / 4.0 * np.sqrt(2.0):.2f} px")
    canvas = _ffd_canvas(size)
    fig = plt.figure(figsize=(15.0, 7.2), dpi=150)
    _draw_tps_row(fig, 0, size, canvas)
    _draw_ffd_row(fig, 1, size, canvas)
    fig.savefig(OUT / "fig1_4_tps_vs_ffd.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_4_tps_vs_ffd.png")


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


# --------------------------------------------------- section 2: the framework
#
# One diagram, drawn twice: section 2 needs the framework bare, section 8 needs
# the same cells each carrying the answer some section gave, and both come out of
# `_framework_diagram`.  Sharing the *drawing* is the point -- section 8's figure
# exists to say "the chapter is this diagram", so a second copy of the layout
# would be a second thing to keep in step with that claim.
#
# The geometry of the two modes is nevertheless written out mode by mode rather
# than derived.  Section 2's figure is committed and quoted by the text, and
# rebuilding it has to reproduce it byte for byte; coordinates computed by
# arithmetic that merely happens to land on the same floats would be a fragile
# way to promise that, so only the drawing is shared, not the numbers.
def _framework_diagram(recap: bool = False):
    """Draw the registration loop of section 2, bare or answered.

    `recap=False` gives `fig1_2_registration_framework.png`: the five technical
    components as section 2 introduces them, before any of them is answered.
    `recap=True` gives `fig1_8_framework_recap.png`: the same topology, each cell
    grown by the height of its grey answer lines, plus a title, so that the
    figure also stands on its own as the chapter's closing slide.
    """
    BOX_FC, BOX_EC, INK = "#dfe9ee", "0.35", "0.2"
    # In data units: one 14 pt title line, the gap under it, and one 10.5 pt
    # answer line at linespacing 1.5.  They place the caption block, which is
    # centred in its cell -- a title pinned to the top edge reads as a header,
    # which is not what these cells are.
    TITLE_H, GAP, LINE_H = 0.24, 0.10, 0.26
    fitted = []                     # (Text, box) pairs the fit check measures

    def cell(x, y, w, h, text, lines=(), size=14):
        ax.add_patch(FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0,rounding_size=0.10",
            facecolor=BOX_FC, edgecolor=BOX_EC, lw=1.2, zorder=2))
        if not lines:
            ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                    fontsize=size, zorder=3)
            return
        top = y + h / 2 + (TITLE_H + GAP + LINE_H * len(lines)) / 2
        head = ax.text(x + w / 2, top, text, ha="center", va="top",
                       fontsize=size, zorder=3)
        body = ax.text(x + w / 2, top - TITLE_H - GAP, "\n".join(lines),
                       ha="center", va="top", fontsize=10.5, color="0.34",
                       linespacing=1.5, zorder=3)
        fitted.append((head, (x, y, w, h)))
        fitted.append((body, (x, y, w, h)))

    def arrow(a, b, style):
        ax.add_patch(FancyArrowPatch(
            a, b, arrowstyle="-|>", mutation_scale=13, lw=1.2, color=INK,
            shrinkA=0.0, shrinkB=0.0, connectionstyle=style, zorder=4))

    fig, ax = plt.subplots(figsize=(12.6, 4.32) if not recap else (12.6, 5.73),
                           dpi=150)
    ax.set_xlim(0, 14.6)
    ax.set_ylim(0, 5.0 if not recap else 6.0)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.subplots_adjust(left=0.005, right=0.995, bottom=0.005,
                        top=0.995 if not recap else 0.895)

    if not recap:
        # Section 2's own coordinates, unchanged: the image pair is the two left
        # cells, and the five components of the section are the six cells.
        cell(0.20, 3.70, 2.60, 0.90, "固定图像 $I_{\\rm f}$")
        cell(0.20, 1.95, 2.60, 1.00, "浮动图像 $I_{\\rm m}$")
        cell(3.35, 1.95, 2.50, 1.00, "图像建模 (内插)")
        cell(6.10, 3.50, 3.10, 1.05, "代价函数 $\\mathcal{M}$")
        cell(9.30, 1.95, 1.90, 1.00, "优化")
        cell(6.10, 0.65, 3.10, 0.95, "坐标变换 $T_\\Phi$")

        arrow((2.80, 4.15), (6.05, 4.15), "arc3,rad=0")       # I_f  -> 代价函数
        arrow((2.80, 2.30), (3.30, 2.30), "arc3,rad=0")       # I_m  -> 图像建模
        # This elbow turns under the I_f line: entering the same edge from above
        # it would cross that line, and a crossing reads as a wrong connection.
        arrow((4.60, 2.95), (6.05, 3.85), "angle,angleA=90,angleB=0,rad=0")
        arrow((9.20, 4.00), (10.25, 2.95), "angle,angleA=0,angleB=90,rad=0")
        arrow((10.25, 1.95), (9.25, 1.10), "angle,angleA=90,angleB=0,rad=0")
        arrow((6.10, 1.10), (4.95, 1.95), "angle,angleA=0,angleB=90,rad=0")
        arrow((3.80, 1.95), (14.20, 0.30), "angle,angleA=90,angleB=0,rad=0")
        arrow((11.20, 2.45), (14.20, 2.45), "arc3,rad=0")

        loop = (7.45, 8.05, 1.95, 3.05, 7.5, 2.50)
        results = ((14.20, 2.70, "结果: 坐标变换 $T_\\Phi$"),
                   (14.20, 0.55,
                    "结果: 形变后的浮动图像 $I_{\\rm m}\\circ T_\\Phi$"))
        title = None
    else:
        # Section 8: same topology, every cell grown so the answer fits under its
        # title.  The transform cell is section 4's ladder, the interpolation cell
        # is section 3's three methods, sections 5 and 6 share the objective cell
        # -- section 2's own text puts the penalty inside component 4 -- and the
        # optimiser is section 7.  Section 1 appears twice because section 1 is
        # what names the two images, not what processes them.
        cell(0.20, 4.65, 2.60, 1.25, "固定图像 $I_{\\rm f}$",
             ("§1 提供参考格点, 全程不动",))
        cell(0.20, 2.55, 2.60, 1.35, "浮动图像 $I_{\\rm m}$",
             ("§1 被重采样的一方",))
        cell(3.35, 2.55, 2.50, 1.35, "图像建模 (内插)",
             ("§3 最邻近 / 双线性 / 双三次",))
        cell(6.10, 4.55, 3.10, 1.35,
             "代价函数 $J=\\mathcal{M}+\\lambda\\mathcal{R}$",
             ("§5 相似度: $\\mathcal{S}_{\\rm SSD}$·$\\mathcal{S}_{\\rm CC}$ | MI·NMI", "§6 正则化: 弯曲能 + 位移界·软约束"))
        cell(9.00, 2.55, 2.20, 1.35, "优化",
             ("§7 梯度下降 / Powell", "多分辨率由粗到细"))
        cell(6.10, 0.70, 3.10, 1.35, "坐标变换 $T_\\Phi$",
             ("§4 仿射 → 局部仿射", "TPS / B 样条 FFD"))

        arrow((2.80, 5.28), (6.05, 5.28), "arc3,rad=0")
        arrow((2.80, 3.10), (3.30, 3.10), "arc3,rad=0")
        arrow((4.60, 3.90), (6.05, 5.10), "angle,angleA=90,angleB=0,rad=0")
        arrow((9.20, 5.20), (10.10, 3.90), "angle,angleA=0,angleB=90,rad=0")
        arrow((10.10, 2.55), (9.25, 1.38), "angle,angleA=90,angleB=0,rad=0")
        arrow((6.10, 1.38), (4.95, 2.55), "angle,angleA=0,angleB=90,rad=0")
        arrow((3.80, 2.55), (14.20, 0.30), "angle,angleA=90,angleB=0,rad=0")
        arrow((11.20, 3.23), (14.20, 3.23), "arc3,rad=0")

        loop = (7.45, 8.05, 2.75, 3.85, 7.5, 3.30)
        results = ((14.20, 3.48, "结果: 坐标变换 $T_\\Phi$"),
                   (14.20, 0.55,
                    "结果: 形变后的浮动图像 $I_{\\rm m}\\circ T_\\Phi$"))
        title = "§2 的框架图回填: 每一格由哪一节回答"

    # The iteration itself: the loop has neither a start nor an end, so it is
    # drawn as two arcs with their ends swapped while the curvature keeps its
    # sign -- together they close into one circle, each with its own head.
    xl, xr, y0, y1, tx, ty = loop
    for a, b in (((xl, y0), (xl, y1)), ((xr, y1), (xr, y0))):
        ax.add_patch(FancyArrowPatch(
            a, b, arrowstyle="-|>", mutation_scale=15, lw=1.8,
            color="#d97706", shrinkA=0.0, shrinkB=0.0,
            connectionstyle="arc3,rad=-1.0", zorder=4))
    ax.text(tx, ty, "迭代", ha="left", va="center", fontsize=16,
            color="#b45309", zorder=3)

    # One line each, above its own arrow: a wrapped label would break up the
    # continuous text the reader is meant to take in at a glance.
    for x, y, text in results:
        ax.text(x, y, text, ha="right", va="bottom", fontsize=14)

    if title is not None:
        fig.suptitle(title, fontsize=12.5, y=0.965, color="0.15")

    if recap:
        # An answer line is the one thing here that can overflow a cell with no
        # other symptom: nothing is clipped, the text simply leaves its box.  So
        # measure every caption against the cell it sits in and fail loudly.
        fig.canvas.draw()
        rend = fig.canvas.get_renderer()
        slack = []
        for txt, (x, y, w, h) in fitted:
            bb = txt.get_window_extent(renderer=rend)
            (px0, py0), (px1, py1) = ax.transData.transform(
                [(x, y), (x + w, y + h)])
            slack.append(min(px1 - px0 - bb.width, py1 - py0 - bb.height))
            assert bb.width <= px1 - px0 - 16, (
                "caption overflows its cell: %r is %.1f px wide, the cell "
                "allows %.1f px" % (txt.get_text(), bb.width, px1 - px0 - 16))
            assert bb.height <= py1 - py0 - 16, (
                "caption overflows its cell: %r is %.1f px tall, the cell "
                "allows %.1f px" % (txt.get_text(), bb.height, py1 - py0 - 16))
        print("figure fig1_8_framework_recap: %d captions, tightest room to the "
              "cell edge %.0f px" % (len(fitted), min(slack)))

    return fig


def fig_s2_framework() -> None:
    """Section 2: the technical components of one registration loop.

    Self-drawn rather than quoted.  What this replaces was a crop of figure 3.5
    of the reference thesis, and its two input labels read "Reference Image" and
    "Floating Image" -- exactly the two terms that `materials/notation_guide.md`
    section 2 rules out (the document's terms are fixed image and moving image,
    and `p(f, m)` keeps the letter f for the *fixed* image).  Redrawing also puts
    the document's own symbols on the boxes, so the loop can be read straight off
    the objective function that follows in section 2.
    """
    fig = _framework_diagram()
    fig.savefig(OUT / "fig1_2_registration_framework.png", dpi=150,
                facecolor="white")
    plt.close(fig)
    print("wrote fig1_2_registration_framework.png")


def fig_s8_framework_recap() -> None:
    """Section 8: the wrapper, each cell saying which section filled it in.

    The section's first sentence is that the whole chapter *is* section 2's
    framework figure; this is that sentence drawn.  It is the only figure of
    section 8 that the repository draws -- the closing MIP collage is quoted --
    and it is drawn here, next to section 2's, because the two share
    `_framework_diagram`.
    """
    fig = _framework_diagram(recap=True)
    fig.savefig(OUT / "fig1_8_framework_recap.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_8_framework_recap.png")


# ------------------------------------------- section 5: the similarity measures
# All three section 5 figures run on one real slice: the Whole Brain Atlas' case
# M, slice 24, T2-weighted.  The atlas exports that same slice in T1, PD and T2,
# but the three exports are not framed identically.  Measured: the T1 and T2 of
# one slice share LESS mutual information (0.580 bit at 32 bins) than two
# *neighbouring* T2 slices do (0.909 bit), and mutual information is invariant
# under any deterministic per-image grey-level mapping -- so the loss cannot be
# an intensity effect, the two exports are geometrically offset.  The slice is
# therefore used as one real texture, never as an already-registered pair.
AANLIB = ROOT / "data" / "aanlib"
S5_SLICE = AANLIB / "mr1_024.gif"
S5_URL = "http://www.med.harvard.edu/AANLIB/cases/caseM/mr1/024.gif"
S5_BINS = 64                   # bins per axis of every joint histogram
S5_SHIFT = (7.4, 4.6)          # panel (a): displacement of the moving image
S5_NOISE = 3.0                 # panel (a): the moving image's own noise, in grey
S5_SEED = 0                    # ... and the seed that makes it reproducible
S5_PAD = 10                    # background margin kept around the head, in px
S5_GAIN = (0.60, 60.0)         # panel (c): I_m = a I_f + b
S5_FOLD = 80.0                 # panel (d): where the folded grey map turns over


def _s5_base():
    """The atlas slice cropped to the head, plus the mask every metric runs on.

    The mask is the head region eroded by eight pixels, so that a point inside
    it is still inside the head after the largest displacement any panel applies
    (panel (a)'s 7.4 px).  That is the overlap-of-content mask a registration
    run would use, and it keeps the figure's readings about the grey-level
    relation rather than about the tissue-against-background band which the
    displacement alone would add.  All four panels share this one mask, which is
    what makes their readings comparable at all.  The crop keeps a margin of
    background around the head (the mask is unaffected by it) so that panel (a)
    does not have its shift band cut into the scalp.
    """
    if not S5_SLICE.exists():
        raise FileNotFoundError(
            "%s is missing.\nFetch it from %s (Whole Brain Atlas, case M, slice "
            "24, T2-weighted); the atlas' terms are quoted in README 2.2."
            % (S5_SLICE, S5_URL))
    im = np.asarray(Image.open(S5_SLICE).convert("L"), float)
    head = binary_fill_holes(gaussian_filter(im, 4) > 8)
    lab, _ = label(head)
    sizes = np.bincount(lab.ravel())
    sizes[0] = 0
    head = lab == sizes.argmax()
    r = np.where(head.any(1))[0]
    c = np.where(head.any(0))[0]
    window = (slice(max(r[0] - S5_PAD, 0), min(r[-1] + 1 + S5_PAD, im.shape[0])),
              slice(max(c[0] - S5_PAD, 0), min(c[-1] + 1 + S5_PAD, im.shape[1])))
    return im[window], binary_erosion(head, iterations=8)[window]


def _s5_displace(im, dr: float, dc: float, noise: float = 0.0) -> np.ndarray:
    """`im` resampled with its content moved by (dr, dc) pixels.

    The shift is fractional and the sample between two pixels is interpolated,
    because a real second acquisition is not the first one translated by a whole
    number of pixels -- an integer shift would be a pure array copy with no
    resampling in it at all.  Outside the field of view the sample is black,
    which is what an MR image shows outside the body anyway.  The noise is the
    other half of the same point: two acquisitions of one slice never share a
    noise realisation, so the moving image is given its own.
    """
    rows = np.arange(im.shape[0]) - dr
    cols = np.arange(im.shape[1]) - dc
    rr, cc = np.meshgrid(rows, cols, indexing="ij")
    out = map_coordinates(im, [rr, cc], order=1, mode="constant", cval=0.0)
    if noise > 0.0:
        out = out + np.random.default_rng(S5_SEED).normal(0.0, noise, im.shape)
    return np.clip(out, 0.0, 255.0)


def _s5_joint(f, g, nbins=S5_BINS, pv=False) -> np.ndarray:
    """The joint histogram of a pair, in samples (fractional when `pv`).

    With `pv` each sample is spread over the two neighbouring bins of each axis
    with the weights of linear interpolation -- the partial-volume binning
    section 5's second bullet is about.  Without it a sample lands in exactly
    one cell, which is what makes the measure a staircase in the shift.
    """
    step = 255.0 / nbins
    tf, tg = f / step, g / step
    if not pv:
        fq = np.clip(tf.astype(int), 0, nbins - 1)
        gq = np.clip(tg.astype(int), 0, nbins - 1)
        counts = np.bincount(fq * nbins + gq, minlength=nbins * nbins)
        return counts.reshape(nbins, nbins).astype(float)
    f0 = np.floor(tf).astype(int)
    g0 = np.floor(tg).astype(int)
    wf = np.where(f0 >= nbins, 0.0, tf - f0)
    wg = np.where(g0 >= nbins, 0.0, tg - g0)
    f0 = np.clip(f0, 0, nbins - 1)
    g0 = np.clip(g0, 0, nbins - 1)
    f1 = np.clip(f0 + 1, 0, nbins - 1)
    g1 = np.clip(g0 + 1, 0, nbins - 1)
    counts = np.zeros(nbins * nbins)
    for a, wa in ((f0, 1.0 - wf), (f1, wf)):
        for b, wb in ((g0, 1.0 - wg), (g1, wg)):
            counts += np.bincount(a * nbins + b, weights=wa * wb,
                                  minlength=nbins * nbins)
    return counts.reshape(nbins, nbins)


def _s5_entropy(p) -> float:
    q = p[p > 0]
    return float(-(q * np.log2(q)).sum())


def _s5_measures(f, g, nbins=S5_BINS, pv=False) -> dict:
    """SSD, CC, MI and NMI of one pair, on one bin grid."""
    p = _s5_joint(f, g, nbins, pv)
    p = p / p.sum()
    hf, hg, hfg = _s5_entropy(p.sum(1)), _s5_entropy(p.sum(0)), _s5_entropy(p)
    return {"ssd": float(np.mean((f - g) ** 2)),
            "cc": float(np.corrcoef(f, g)[0, 1]),
            "mi": hf + hg - hfg, "nmi": (hf + hg) / hfg,
            "hf": hf, "hg": hg}


def _s5_smooth(p, sigma: float) -> np.ndarray:
    """Parzen smoothing of a joint histogram; `sigma` is in bins."""
    if sigma <= 0.0:
        return p
    k = np.exp(-0.5 * (np.arange(-6, 7) / sigma) ** 2)
    k /= k.sum()
    p = np.apply_along_axis(lambda v: np.convolve(v, k, "same"), 0, p)
    p = np.apply_along_axis(lambda v: np.convolve(v, k, "same"), 1, p)
    p = np.clip(p, 0.0, None)
    return p / p.sum()


def _s5_shift(im, delta: float, mode: str = "lin") -> np.ndarray:
    """`im` resampled on its own grid with the content displaced by `delta` px.

    `mode` is how the sample between two pixels is obtained: "nn" rounds to the
    nearer pixel, "lin" interpolates.  Both are what section 3 called the
    sampling step, and section 5's second bullet is about the difference.
    """
    w = im.shape[1]
    xs = np.arange(w) - delta
    if mode == "nn":
        return im[:, np.clip(np.round(xs), 0, w - 1).astype(int)]
    x0 = np.floor(xs)
    t = xs - x0
    return ((1.0 - t) * im[:, np.clip(x0, 0, w - 1).astype(int)]
            + t * im[:, np.clip(x0 + 1, 0, w - 1).astype(int)])


def _s5_mi_curve(base, mask, deltas, nbins=S5_BINS, sigma=0.0, mode="lin",
                 pv=False) -> np.ndarray:
    """MI as the moving image slides along one axis, at fixed binning."""
    fixed = base[mask]
    out = []
    for d in deltas:
        p = _s5_joint(fixed, _s5_shift(base, d, mode)[mask], nbins, pv)
        p = _s5_smooth(p / p.sum(), sigma)
        out.append(_s5_entropy(p.sum(1)) + _s5_entropy(p.sum(0))
                   - _s5_entropy(p))
    return np.array(out)


def _s5_roughness(y) -> float:
    """rms of the second difference: how much a curve jitters, in bit."""
    return float(np.sqrt((np.diff(y, 2) ** 2).mean()))


def _s5_fold(im, hinge: float = S5_FOLD) -> np.ndarray:
    """A non-monotone grey-level assignment: below the hinge the levels are
    stretched onto [0, 255], above it they are folded back down.

    This is the one construction that separates mutual information from the
    correlation coefficient.  A continuous INJECTIVE map on an interval is
    necessarily monotone, and a monotone map keeps CC near one -- measured,
    even a strong gamma (exponent 0.35) still reads CC +0.893 while MI only
    drops from 5.500 to 4.818.  A fold is not injective, so two grey levels
    share an output: CC collapses, while MI stays near its ceiling because the
    mapping is still a deterministic function of the fixed image's intensity --
    which is exactly what "the grey levels correspond by class" means.
    """
    return np.where(im <= hinge, 255.0 * im / hinge,
                    255.0 * (255.0 - im) / (255.0 - hinge))


def fig_s5_joint_histogram() -> None:
    """Section 5: what each similarity measure assumes about the grey levels.

    Row one is the fixed image and the four moving images, row two the four
    joint histograms they form with it, on one shared logarithmic colour scale:
    with a shared scale "registered" reads directly as "concentrated".
    """
    base, mask = _s5_base()
    displaced = _s5_displace(base, *S5_SHIFT, noise=S5_NOISE)
    gain = np.clip(S5_GAIN[0] * base + S5_GAIN[1], 0.0, 255.0)
    folded = _s5_fold(base)
    cases = [
        ("(a)", "未配准 (平移 $7.4,4.6$ 像素 $+$ 噪声)", displaced),
        ("(b)", "配准且灰度相同", base.copy()),
        ("(c)", "灰度仿射关系 $0.6\\,I+60$", gain),
        ("(d)", "灰度类别对应 (非单调)", folded),
    ]

    fixed = base[mask]
    readings = [_s5_measures(fixed, im[mask]) for _, _, im in cases]
    r = readings
    assert any(abs(v - round(v)) > 0.05 for v in S5_SHIFT), \
        "a whole-pixel shift would be an array copy, not a resampling"
    assert S5_NOISE > 0.0, "the moving image must carry its own noise"
    assert r[0]["mi"] < 0.15 * r[1]["mi"], "the misregistered panel must lose MI"
    assert r[1]["ssd"] == 0.0, "identical images must have zero SSD"
    assert r[2]["cc"] > 0.999, "an affine grey relation must keep CC at one"
    assert r[2]["ssd"] > 500.0, "and yet SSD must be far from zero there"
    assert r[3]["cc"] < 0.4, "a folded grey relation must break CC"
    assert r[3]["mi"] > 0.85 * r[1]["mi"], "the fold must not cost much MI"
    assert r[3]["ssd"] > r[2]["ssd"], "the fold must also break SSD"
    probe = np.array([[0.0, S5_FOLD, 255.0]])
    f = _s5_fold(probe)
    assert f[0, 1] > f[0, 0] and f[0, 1] > f[0, 2], "the fold must turn over"

    fig = plt.figure(figsize=(16.2, 7.6), dpi=150)
    gs = fig.add_gridspec(2, 5, height_ratios=[1.0, 1.15],
                          hspace=0.22, wspace=0.16)
    top = [fig.add_subplot(gs[0, k]) for k in range(5)]
    bot = [fig.add_subplot(gs[1, k]) for k in range(5)]

    top[0].imshow(base, cmap="gray", vmin=0, vmax=255)
    top[0].set_title("固定图像 $I_{\\rm f}$ (T2 脑 MR)\n"
                     "来源: Whole Brain Atlas case M 第 $24$ 层", fontsize=9.5)
    for ax, (letter, desc, im) in zip(top[1:], cases):
        ax.imshow(im, cmap="gray", vmin=0, vmax=255)
        ax.set_title("%s %s" % (letter, desc), fontsize=10.5)
    for ax in top:
        ax.set_xticks([])
        ax.set_yticks([])

    ps = [_s5_joint(fixed, im[mask]) for _, _, im in cases]
    vmax = max(p.max() for p in ps)
    vmin = max(vmax * 1e-3, 1.0)
    norm = LogNorm(vmin=vmin, vmax=vmax)
    cmap = matplotlib.colormaps["magma"].copy()
    cmap.set_bad("0.93")
    handle = None
    for k, (ax, p, read) in enumerate(zip(bot[1:], ps, readings)):
        handle = ax.imshow(np.ma.masked_where(p <= 0, p), origin="lower",
                           cmap=cmap, norm=norm, interpolation="nearest",
                           extent=(0, S5_BINS, 0, S5_BINS), aspect="equal")
        ax.set_xlabel("移动图 $I_{\\rm m}\\circ T$ (bin)", fontsize=9.5)
        ax.set_xticks([0, 32, 64])
        ax.tick_params(labelsize=8)
        if k == 0:
            ax.set_ylabel("固定图 $I_{\\rm f}$ (bin)", fontsize=9.5)
            ax.set_yticks([0, 32, 64])
        else:
            ax.set_yticks([])
        ax.text(0.03, 0.97,
                "SSD %.0f\nCC %+.3f\nMI %.3f\nNMI %.3f"
                % (read["ssd"], read["cc"], read["mi"], read["nmi"]),
                transform=ax.transAxes, va="top", ha="left", fontsize=8.5,
                bbox=dict(fc="white", ec="0.65", alpha=0.88, pad=2.5))

    # The bar lives in a slim inset at the left of its own reserved cell, with
    # its ticks and label on the right.  fig.colorbar(ax=[...]) would instead
    # shrink only the axes it is given and break the column alignment, and a bar
    # filling the cell would sit on the first histogram's y label.
    bot[0].set_axis_off()
    cb = fig.colorbar(handle, cax=bot[0].inset_axes([0.04, 0.06, 0.11, 0.88]))
    cb.set_label("样本数 (对数色标，四格共用)", fontsize=9.5)
    cb.ax.tick_params(labelsize=8)

    fig.savefig(OUT / "fig1_5_joint_histogram.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_5_joint_histogram.png")
    for (letter, desc, _), read in zip(cases, readings):
        print("  %s %-22s SSD %8.0f  CC %+.3f  MI %.3f  NMI %.3f  H(f) %.3f"
              % (letter, desc, read["ssd"], read["cc"], read["mi"],
                 read["nmi"], read["hf"]))


def fig_s5_histogram_estimation() -> None:
    """Section 5, the three implementation bullets: bins, sampling, smoothing.

    Each panel is MI as the moving image slides, at a fixed alignment of the
    other two knobs, and each legend carries the rms of the curve's second
    difference -- the jitter that a gradient-based optimiser has to walk on
    (section 7's "interpolation artefacts make the gradient never vanish").
    """
    base, mask = _s5_base()
    # Symmetric about the true alignment, so that the maximum sits inside the
    # panel rather than on its edge.
    deltas = np.arange(-2.0, 2.001, 0.02)

    curves = [
        ("(a) bin 的划分", "bin 数",
         [(r"%d bin" % n, _s5_mi_curve(base, mask, deltas, nbins=n))
          for n in (8, 32, 256)]),
        ("(b) 采样与分箱", "方式",
         [("最近邻采样 $+$ 硬分箱",
           _s5_mi_curve(base, mask, deltas, mode="nn")),
          ("线性内插 $+$ 硬分箱", _s5_mi_curve(base, mask, deltas)),
          ("线性内插 $+$ 部分体积分箱",
           _s5_mi_curve(base, mask, deltas, pv=True))]),
        ("(c) 直方图平滑", "Parzen 核 $\\sigma$",
         [(r"$\sigma=%g$ bin" % s,
           _s5_mi_curve(base, mask, deltas, sigma=s))
          for s in (0.0, 0.5, 1.0, 2.0)]),
    ]

    rough = [[_s5_roughness(y) for _, y in group] for _, _, group in curves]
    peak = [[float(y.max()) for _, y in group] for _, _, group in curves]
    nn_distinct = len(np.unique(np.round(curves[1][2][0][1], 9)))
    assert rough[1][0] > 10.0 * rough[1][1], "the NN histogram must staircase"
    assert rough[1][1] > 1.5 * rough[1][2], "partial volume must beat hard bins"
    assert nn_distinct < 0.1 * deltas.size, "NN+hard bins must be piecewise flat"
    assert peak[2][0] > 2.0 * peak[2][3], "smoothing must not keep the peak"
    assert rough[2][3] < 0.25 * rough[2][0], "smoothing must remove the jitter"
    assert peak[0][2] > 2.0 * peak[0][0], "8 bins must lose MI against 256"
    assert rough[0][2] > 3.0 * rough[0][1], "256 bins must jitter against 32"

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.3), dpi=150)
    for ax, (title, xname, group), rr, pp in zip(axes, curves, rough, peak):
        for (label, y), value in zip(group, rr):
            ax.plot(deltas, y, lw=1.7, label="%s (粗糙度 %.4f)" % (label, value))
        ax.axvline(0.0, color="0.35", lw=1.0, ls="--")
        ax.set_title(title, fontsize=11)
        ax.set_xlabel("平移量 $\\Delta$ (像素)", fontsize=10)
        ax.set_ylabel("MI (bit)", fontsize=10)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8.2, loc="upper right")
        ax.text(0.03, 0.95, "峰值 " + " / ".join("%.3f" % v for v in pp),
                transform=ax.transAxes, fontsize=8.5, color="0.3", va="top")

    fig.tight_layout()
    fig.savefig(OUT / "fig1_5_histogram_estimation.png", dpi=150,
                facecolor="white")
    plt.close(fig)
    print("wrote fig1_5_histogram_estimation.png")
    for (title, _, group), rr, pp in zip(curves, rough, peak):
        for (label, _), value, p in zip(group, rr, pp):
            print("  %-16s %-26s 峰值 %.4f  粗糙度 %.5f"
                  % (title, label, p, value))
    print("  (b) 最近邻那条曲线在 %d 个采样点上只有 %d 个不同取值"
          % (deltas.size, nn_distinct))


def _s5_panel(name: str, top: int = 69, frac: float = 0.5,
              tol: int = 250) -> Image.Image:
    """Crop one panel out of a figure the PDF extraction left ragged.

    Each of these three extractions keeps a sliver of the paper's caption text
    in its FIRST row, followed by a wide white band.  Measured, the panels'
    content starts at row 69 and ends at row 403-406, and that first row is
    34-59% ink -- more than several real image rows -- so it has to be dropped
    by position rather than by an ink threshold.  The other three edges are
    found by ink.
    """
    im = Image.open(SRC4 / name).convert("RGB")
    im = im.crop((0, top, im.width, im.height))
    a = np.asarray(im.convert("L"), float)
    rows = np.where((a < tol).mean(1) > frac)[0]
    cols = np.where((a < tol).mean(0) > frac)[0]
    return im.crop((cols[0], rows[0], cols[-1] + 1, rows[-1] + 1))


def fig_s5_intensity_change() -> None:
    """Pre-contrast, post-contrast and their difference: 1999 Rueckert figure 6.

    Section 5's example of "the grey relation itself changes": the uptake makes
    corresponding voxels differ, so SSD and CC have nothing to stand on.
    """
    panels = [_s5_panel(f) for f in (
        "fig_06a_pre_contrast.png", "fig_06b_post_contrast.png",
        "fig_06c_difference_no_registration.png")]
    GAP, S = 14, 3
    out = _hstack(panels, gap=GAP)
    out = out.resize((out.width * S, out.height * S), Image.LANCZOS)
    for k, s in enumerate(("(a)", "(b)", "(c)")):
        _letter(out, s, xy=(k * (panels[0].width + GAP) * S + 12, 8))
    out.save(OUT / "fig1_5_intensity_change.png")
    print("wrote fig1_5_intensity_change.png %s" % (out.size,))


# ------------------------------------------------- section 6: regularisation
S6_SCENE = 128                    # the canvas both section 6 figures live on
S6_CELLS = 8                      # cells per axis, h = 16 px
S6_SHIFT = 20.0                   # figure A (a): a pure translation, in px
S6_ANGLE = 15.0                   # figure A (b): the affine case, in degrees
S6_AFFINE_SHIFT = (6.0, -4.0)     # ... and its translation part
S6_RIPPLE_A = 6.0                 # figure A (c): the small-amplitude ripple
S6_RIPPLE_CELLS = 3.0             # ... and its wavelength, in cells
S6_SWEEP = (2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0)
S6_AMP_GRID = tuple(np.round(np.arange(0.25, 4.501, 0.25), 2))
S6_LATTICES = (6, 8, 16)          # the three cell counts that must agree
S6_HIST_AMPS = (1.5, 2.5, 3.0, 4.0)
S6_GAMMAS = (0.0, 0.5, 1.0)
S6_KAPPA2 = 2.046392675           # 2000 Choi, per-axis, 2D
S6_VARKAPPA2 = 1.596416           # ... and the spherical one
S6_GRID_RGB = (0.99, 0.85, 0.20)  # the grid drawn on the atlas slice
S6_FOLD_RGB = (0.15, 0.35, 1.00)  # the det J_T = 0 contour on the montage
S6_GRID_LINES = 13                # lines per axis of the *probe* mesh below

# The probe mesh `_s6_grid_crossings` counts self-intersections on is finer than
# the grid painted into the image: one cell of it is 10.7 px against the field's
# 16 px.  At the field's own spacing the fold cores fall *on* the mesh vertices
# and never become visible as crossings -- measured, not guessed: at 4.0 cells a
# 9-line mesh reports 0 crossings while a 13-line mesh reports 96, and neither
# reports any before that amplitude.


def _s6_grid_line_mask(size: int = S6_SCENE) -> np.ndarray:
    """One-pixel lines of the uniform grid painted into section 6's montages.

    Lines sit at x = k h and y = k h in the kernel's frame -- pixel (row, col)
    sits at (col, size - row), h being the field's own cell width -- so they are
    the columns and rows whose index is a multiple of h.  The grid is painted
    *into the image*, which is the point: both montages resample the content, so
    the grid is carried along with it, and a folded area shows up as grid lines
    crossing, the reading section 6 states for the quoted 2006 figure.  One pixel
    wide is deliberate; two and three pixel lines were tried and buried the
    anatomy under the net.
    """
    h = size / S6_CELLS
    t = np.arange(size, dtype=float)
    hit = np.abs(t - np.round(t / h) * h) < 0.5
    return hit[None, :] | hit[:, None]


def _s6_scene(grid: bool = True) -> np.ndarray:
    """The atlas slice on section 6's canvas, optionally with the grid on it.

    Same slice as section 5 (`_s5_base`), scaled so its long side fits the
    128 x 128 canvas and centred on black: no cropping, no aspect change, so the
    head stays a head.  With `grid` a uniform grid of the field's own cell width
    is painted into the image, so that resampling the content carries the grid
    with it -- see `_s6_grid_line_mask`.
    """
    base, _ = _s5_base()
    im = Image.fromarray(np.uint8(np.clip(base, 0.0, 255.0)))
    scale = S6_SCENE / max(im.size)
    im = im.resize((max(1, round(im.width * scale)), max(1, round(im.height * scale))),
                   Image.LANCZOS)
    canvas = Image.new("L", (S6_SCENE, S6_SCENE), 0)
    canvas.paste(im, ((S6_SCENE - im.width) // 2, (S6_SCENE - im.height) // 2))
    rgb = np.repeat(np.asarray(canvas, float)[..., None] / 255.0, 3, axis=-1)
    if grid:
        rgb[_s6_grid_line_mask()] = S6_GRID_RGB
    return rgb


def _s6_warp(rgb: np.ndarray, disp: np.ndarray) -> np.ndarray:
    """The kernel's own backward rule, but black outside the field of view.

    Frame and sampling are `deck/ppt/code/ffd_registration.py::warp`'s exactly: pixel
    (row, col) sits at (col, size - row), the displacement is *added* to the
    source coordinate, so a positive u1 samples from the right and moves the
    content left -- the sign convention of notation_guide.md 1.5 and of section
    1.3's u = T(x) - x.  The one difference is the boundary: warp() clamps to the
    edge, which would paint a 20-px smear down two borders of the translation
    panel, whereas black is what an MR image shows outside the body and what
    section 5's `_s5_displace` already uses.
    """
    size = rgb.shape[0]
    rows, cols = np.meshgrid(np.arange(size), np.arange(size), indexing="ij")
    sx = cols + disp[..., 0]
    sy = (size - rows) + disp[..., 1]
    coords = np.stack([size - sy, sx], axis=0)
    out = [map_coordinates(rgb[..., ch], coords, order=1, mode="constant",
                           cval=0.0) for ch in range(rgb.shape[2])]
    return np.clip(np.stack(out, axis=-1), 0.0, 1.0)


def _s6_checker_at(cells: int, amp_cells: float) -> np.ndarray:
    """The checkerboard lattice of `_s6_checker`, on the montage's canvas."""
    return K.displacement_field(_s6_checker(cells, amp_cells),
                                (S6_SCENE, S6_SCENE))


def _s6_segment_crossings(a, b) -> np.ndarray:
    """Positions where two polylines properly cross, vectorised over segment pairs."""
    p0, p1 = np.asarray(a)[:-1], np.asarray(a)[1:]
    q0, q1 = np.asarray(b)[:-1], np.asarray(b)[1:]
    r = (p1 - p0)[:, None, :]
    s = (q1 - q0)[None, :, :]
    qp = q0[None, :, :] - p0[:, None, :]

    def cross(u, v):
        return u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]

    denom = cross(r, s)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = cross(qp, s) / denom
        u = cross(qp, r) / denom
    hit = (denom != 0.0) & (t > 0.0) & (t < 1.0) & (u > 0.0) & (u < 1.0)
    i, j = np.nonzero(hit)
    if i.size == 0:
        return np.zeros((0, 2))
    return p0[i] + t[i, j, None] * (p1[i] - p0[i])


def _s6_grid_crossings(disp: np.ndarray, cells: int, size: int = S6_SCENE,
                       tol: float = 1.0) -> int:
    """How many times a probe mesh crosses itself away from its own vertices.

    The figure claims "crossing grid lines are folding", so the claim is counted
    rather than eyeballed -- on a mesh a little finer than the painted grid, since
    that is what makes the crossings resolvable at all (see S6_GRID_LINES).  A
    locally injective map on a convex domain is injective, so a mesh that crosses
    somewhere other than at its nodes is a mesh whose det J_T went negative.  The
    nodes themselves have to be excluded -- perpendicular lines meet there by
    construction, and since the polylines are
    discretised a node usually falls *between* two samples and would otherwise be
    counted as a proper crossing (the identity field reported 49 of them before
    this filter existed).
    """
    lines = _ffd_grid_lines(disp, cells, size, n_lines=S6_GRID_LINES, n_pts=200)
    edges = np.linspace(0.0, size, S6_GRID_LINES)
    gxx, gyy = np.meshgrid(edges, edges)
    nodes = (_ffd_sample_disp(disp, gxx, gyy) + np.stack([gxx, gyy], axis=-1))
    nodes = nodes.reshape(-1, 2)

    total = 0
    for a in lines[0::2]:
        for b in lines[1::2]:
            hits = _s6_segment_crossings(np.stack(a, axis=-1), np.stack(b, axis=-1))
            for p in hits:
                if float(np.min(np.hypot(nodes[:, 0] - p[0],
                                         nodes[:, 1] - p[1]))) > tol:
                    total += 1
    return total


def _s6_anchor_xy(cells: int, size: int = S6_SCENE):
    """(x, y) of every control point, in the lecture kernel's lattice layout.

    `K.new_lattice(cells)` stores entry [RING + iy, RING + ix] as the anchor
    (ix, iy), so the meshgrid is built in 'xy' indexing: X[i, j] = idx[j] * h is
    that anchor's x and Y[i, j] = idx[i] * h is its y.  A transposed layout costs
    nothing in the bending energy (it is symmetric in the two axes) but mirrors
    the rotation, so it is written out rather than left to chance.
    """
    h = size / cells
    idx = np.arange(cells + 3) - K.RING
    return np.meshgrid(idx * h, idx * h)


def _s6_num(value: float) -> str:
    """A measured value as mathtext, with an exact zero called out as such."""
    if value == 0.0:
        return r"$0$ (精确)"
    if value < 1e-3:
        exp = int(np.floor(np.log10(abs(value))))
        return rf"${value / 10.0 ** exp:.1f}\times10^{{{exp}}}$"
    return rf"${value:.0f}$"


def _s6_cases(cells: int = S6_CELLS, size: int = S6_SCENE):
    """The three displacement fields of the first section 6 figure.

    (a) a pure translation: every anchor, ring included, moves by one and the
        same vector, so the map is affine and all its second derivatives vanish;
    (b) an affine field, 15 degrees about the canvas centre plus a shift;
    (c) a small-amplitude ripple of three cells per period -- the case a
        magnitude penalty lets through and the bending energy does not.
    """
    gx, gy = _s6_anchor_xy(cells, size)
    h = size / cells
    shape = (cells + 3, cells + 3, 2)

    trans = np.zeros(shape)
    trans[..., 0] = S6_SHIFT

    th = np.deg2rad(S6_ANGLE)
    qx, qy = gx - size / 2.0, gy - size / 2.0
    aff = np.zeros(shape)
    aff[..., 0] = (np.cos(th) * qx - np.sin(th) * qy
                   + size / 2.0 - gx + S6_AFFINE_SHIFT[0])
    aff[..., 1] = (np.sin(th) * qx + np.cos(th) * qy
                   + size / 2.0 - gy + S6_AFFINE_SHIFT[1])

    rip = np.zeros(shape)
    rip[..., 1] = S6_RIPPLE_A * np.cos(2 * np.pi * gx / (S6_RIPPLE_CELLS * h))

    return ((r"整场平移 $20$ 像素", trans),
            (r"$15^\circ$ 旋转 $+$ 平移 (仿射)", aff),
            (rf"波纹 $A={S6_RIPPLE_A:.0f}$ 像素, 波长 ${S6_RIPPLE_CELLS:.0f}$ 格宽", rip))


def fig_s6_field_examples() -> None:
    """What section 6's three displacement fields do to an image.

    The figure that comes *before* the field/metric figure, because a reader who
    has only seen colour maps of ||u|| cannot tell what the three fields are
    doing.  The content is section 5's atlas slice on section 6's canvas with a
    uniform grid painted into it, and every panel is resampled by the very field
    figure A draws -- same lattice, same 128 x 128 canvas, same h = 16 px.

    The identity case is checked rather than assumed: the sampler has to return
    the source unchanged, which is what pins the row <-> y conversion (a negated
    y is a plausible-looking warp of a plausible-looking image).
    """
    size, cells = S6_SCENE, S6_CELLS
    scene = _s6_scene()
    identity = K.displacement_field(np.zeros((cells + 3, cells + 3, 2)), (size, size))
    back = _s6_warp(scene, identity)
    if float(np.abs(back - scene).max()) > 1e-12:
        raise AssertionError(
            "the identity field must resample the scene onto itself exactly, "
            f"got max |diff| = {np.abs(back - scene).max():.3e}")

    panels = [("(a) 源图 (未施加位移)", scene)]
    for letter, (title, lat) in zip("bcd", _s6_cases(cells, size)):
        disp = K.displacement_field(lat, (size, size))
        panels.append((f"({letter}) {title}", _s6_warp(scene, disp)))
    grid_kept = [float(np.abs(p - scene).max()) for _, p in panels[1:]]
    if min(grid_kept) < 0.05:
        raise AssertionError(
            f"each field has to move the content visibly, got {grid_kept}")
    print("  max |warped - source| = " + " ".join(f"{v:.3f}" for v in grid_kept))

    fig = plt.figure(figsize=(13.8, 4.1), dpi=150)
    gs = fig.add_gridspec(1, 4, left=0.045, right=0.985, top=0.80, bottom=0.115,
                          wspace=0.16)
    for k, (title, panel) in enumerate(panels):
        ax = fig.add_subplot(gs[0, k])
        ax.imshow(panel, origin="lower", extent=[0, size, 0, size],
                  interpolation="nearest")
        ax.set_title(title, fontsize=10.5, pad=6)
        _ffd_axes(ax, size)
    fig.suptitle(r"位移场 $\mathbf{u}$ 给的是采样方向, 内容朝它的反方向移动 (§$1.3$)",
                 fontsize=11.5, y=0.955)
    fig.savefig(OUT / "fig1_6_field_examples.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_6_field_examples.png")


def fig_s6_bending_energy() -> None:
    """What a magnitude penalty and a bending penalty each punish.

    Section 6 says the naive ||u||^2 "only presses on the size and ignores the
    shape: one overall translation is punished hard while a small but violently
    twisted field is barely punished at all".  The figure measures that claim on
    the lecture kernel instead of asserting it: three fields, each in both
    penalties, with the two exact zeros of the bending energy among them.

    Both penalties are summed over the control anchors -- the same convention
    `K.bending_energy` uses -- so the two bars of a case are comparable, which is
    the only reason the ranking can be read off one axis.
    """
    size, cells = S6_SCENE, S6_CELLS
    h = size / cells
    anchors = (cells + 3) ** 2
    gx, gy = _s6_anchor_xy(cells, size)

    reports = []
    for title, lat in _s6_cases(cells, size):
        disp = K.displacement_field(lat, (size, size))
        mag = np.hypot(disp[..., 0], disp[..., 1])
        reports.append(dict(title=title, lat=lat, mag=mag, disp=disp,
                            mag2=float((lat ** 2).sum()),
                            bend=K.bending_energy(lat),
                            peak=float(mag.max())))

    trans, aff, rip = reports
    if trans["bend"] != 0.0:
        raise AssertionError(
            f"a constant lattice is a pure translation and must cost exactly 0, "
            f"got {trans['bend']!r} -- the summation anchor range is wrong")
    if aff["bend"] > 1e-20:
        raise AssertionError(
            f"an affine field has no second derivatives, so its bending energy "
            f"must be round-off; got {aff['bend']:.3e}")
    if rip["bend"] < 1e4:
        raise AssertionError(
            f"the ripple is meant to be the expensive case, got {rip['bend']:.1f}")
    if rip["mag2"] > trans["mag2"] / 20.0:
        raise AssertionError(
            f"the ripple must be the cheap case for ||u||^2, got "
            f"{rip['mag2']:.0f} against {trans['mag2']:.0f}")
    if rip["peak"] > 4.0:
        raise AssertionError(
            f"the ripple has to be small in pixels, got max|u| = {rip['peak']:.2f}")

    # (e) the wavelength sweep: bending energy is a high-pass penalty.  The phase
    # is a cosine because sines are sampled exactly at their zeros when the
    # wavelength is twice the cell width -- that trap reads as "0 for a sawtooth".
    lam = np.array(S6_SWEEP, dtype=float)
    sweep = []
    for cells_wl in lam:
        lat = np.zeros((cells + 3, cells + 3, 2))
        lat[..., 1] = S6_RIPPLE_A * np.cos(2 * np.pi * gx / (cells_wl * h))
        sweep.append(K.bending_energy(lat) / (S6_RIPPLE_A ** 2 * anchors))
    sweep = np.array(sweep)
    if np.any(np.diff(sweep) > 0.0):
        raise AssertionError(f"the sweep must decay with wavelength: {sweep}")
    tail = np.polyfit(np.log(lam[-3:]), np.log(sweep[-3:]), 1)[0]
    if not -4.8 < tail < -3.2:
        raise AssertionError(
            f"the large-wavelength tail has to approach the lambda^-4 law, "
            f"fitted slope {tail:.3f}")

    for r in reports:
        print(f"  {r['title']}: sum|c|^2 = {r['mag2']:.0f} px^2, "
              f"R_bend = {r['bend']:.6g}, max|u| = {r['peak']:.2f} px")
    print("  sweep lam/h = " + " ".join(f"{v:.0f}" for v in lam))
    print("  R_bend/(A^2 |I_Phi|) = "
          + " ".join(f"{v:.3e}" for v in sweep) + f"   (tail slope {tail:.2f})")

    fig = plt.figure(figsize=(13.2, 7.0), dpi=150)
    gs = fig.add_gridspec(2, 6, left=0.055, right=0.985, top=0.90, bottom=0.085,
                          wspace=1.45, hspace=0.42)

    for k, r in enumerate(reports):
        ax = fig.add_subplot(gs[0, 2 * k:2 * k + 2])
        im = ax.imshow(r["mag"], origin="lower", extent=[0, size, 0, size],
                       cmap="magma", vmin=0.0, vmax=float(r["mag"].max()))
        # The arrows are the field itself, drawn at their true length in pixels
        # (`scale_units="xy"`, `scale=1`), so panel (a) shows one and the same
        # vector at every anchor while (c)'s arrows really are short.  Without
        # them (a) would be a flat colour patch: a uniform magnitude is exactly
        # what a magnitude map cannot distinguish from a bug.
        uv = _ffd_sample_disp(r["disp"], gx, gy)
        arrows = ax.quiver(gx[::2, ::2], gy[::2, ::2], uv[::2, ::2, 0],
                           uv[::2, ::2, 1], angles="xy", scale_units="xy",
                           scale=1.0, color="0.10", width=0.0035, headwidth=3.6,
                           headlength=4.6, headaxislength=4.2, zorder=5)
        # Dark arrows on a pale magma field are unreadable without an outline,
        # and pale arrows on a dark one are just as bad; the stroke settles both.
        arrows.set_path_effects([pe.withStroke(linewidth=1.5, foreground="white",
                                               alpha=0.85)])
        ax.plot(gx, gy, "o", ms=1.4, mfc="none", mec="white", mew=0.5, ls="none",
                alpha=0.45, zorder=4)
        ax.set_title(rf"({'abc'[k]}) {r['title']}"
                     "\n" rf"$\max\|\mathbf{{u}}\|={r['peak']:.1f}$ 像素",
                     fontsize=10.5, pad=6)
        _ffd_axes(ax, size)
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        cb.set_label(r"$\|\mathbf{u}\|$ (像素); 箭头按真实长度", fontsize=8.5)
        cb.ax.tick_params(labelsize=7)

    # ---- (d) the two penalties, one logarithmic axis, the ranking inverted
    ax = fig.add_subplot(gs[1, 0:3])
    floor = 1e-3
    xpos = np.arange(len(reports))
    width = 0.36
    for off, key, name, colour in (
            (-width / 3, "mag2", r"$\sum_{\mathbf{i}}\|\mathbf{c}_{\mathbf{i}}\|^2$ (像素$^2$)", "#3b6ea5"),
            (width / 2, "bend", r"$\mathcal{R}_{\mathrm{bend}}$", "#c0392b")):
        vals = np.array([r[key] for r in reports])
        ax.bar(xpos + off, np.maximum(vals, floor), width, bottom=floor,
               color=colour, label=name)
        for xi, v in zip(xpos + off, vals):
            ax.text(xi, max(v, floor) * 1.8, _s6_num(v), ha="center", va="bottom",
                    fontsize=9)
    ax.set_yscale("log")
    # Head-room for the legend: the tallest bar's label already sits at 8.7e4, so
    # a ceiling of 1.2e6 left the box lying across the middle group's bars.
    ax.set_ylim(floor * 0.8, 1.0e8)
    ax.set_xticks(xpos)
    ax.set_xticklabels([r"(a) 平移", r"(b) 仿射", r"(c) 波纹"], fontsize=10)
    ax.set_ylabel("指标取值 (对数轴)", fontsize=9.5)
    ax.set_title("(d) 同一批位移场, 两个指标的排名正好相反", fontsize=10.5, pad=6)
    ax.legend(fontsize=8, loc="upper right", ncol=2, framealpha=0.95,
              columnspacing=1.2, borderpad=0.35)
    ax.grid(axis="y", alpha=0.3)

    # ---- (e) the sweep: short wavelengths are what the penalty is for
    ax = fig.add_subplot(gs[1, 3:6])
    ax.loglog(lam, sweep, "o-", color="#c0392b", lw=1.8, ms=5,
              label=r"波纹 (只有 $u_2$ 分量)")
    guide = sweep[-1] * (lam / lam[-1]) ** (-4.0)
    ax.loglog(lam, guide, "--", color="0.55", lw=1.3, label=r"$\lambda^{-4}$ 参考线")
    ax.axvline(S6_RIPPLE_CELLS, color="#3b6ea5", ls=":", lw=1.4)
    ax.text(S6_RIPPLE_CELLS * 1.12, 22.0, "(c) 用的波长", color="#3b6ea5", fontsize=9)
    ax.text(5.6, 6.0, "整场平移 $\\Rightarrow$ 恒为 $0$\n(对数轴上画不出来)",
            fontsize=9, ha="left", va="top")
    ax.set_xlabel(r"波纹波长 (格宽 $h$)", fontsize=9.5)
    ax.set_ylabel(r"$\mathcal{R}_{\mathrm{bend}}/(A^2\,|I_\Phi|)$", fontsize=9.5)
    ax.set_title(r"(e) 弯曲能是位移场的高通惩罚: 波长越短罚得越狠",
                 fontsize=10.5, pad=6)
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8.5, loc="lower left")

    fig.savefig(OUT / "fig1_6_bending_energy.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_6_bending_energy.png")


def _s6_checker(cells: int, amp_cells: float) -> np.ndarray:
    """The document's folding probe: the whole I_Phi alternates, ring included.

    Section 4.3.2 settles that the outer ring is a free parameter like every
    other control point, so the checkerboard has to alternate through the ring as
    well.  Pinning the ring to zero instead breaks the periodicity at the border
    and folds earlier (about 1.5 cells against 2.9), which is why
    `deck/ppt/code/test_ffd.py` quotes a lower threshold than the text does.
    """
    idx = np.arange(cells + 3) - K.RING
    sign = np.where((idx[:, None] + idx[None, :]) % 2 == 0, 1.0, -1.0)
    amp = amp_cells * (S6_SCENE / cells)
    lat = K.new_lattice(cells)
    lat[..., 0] = sign * amp
    lat[..., 1] = sign * amp
    return lat


def _s6_det(cells: int, amp_cells: float) -> np.ndarray:
    """det J of the checkerboard field at one amplitude, in cells."""
    return K.jacobian(K.displacement_field(_s6_checker(cells, amp_cells),
                                           (S6_SCENE, S6_SCENE)))


def fig_s6_folding_fields() -> None:
    """The checkerboard probe, applied to the image.

    Figure B measures min det J_T; this figure shows what those numbers mean: the
    same slice, canvas and painted grid as the previous montage -- resampled here
    by the checkerboard at the four amplitudes figure B's histograms use.  Both
    montages therefore have the same reading, "the content and the grid painted
    into it are resampled together"; what changes is the field, and this one adds
    the det J_T = 0 contour, so that "23.1% of the pixels inverted" has a place on
    the picture.

    Folding is checked, not eyeballed: the two small amplitudes must not fold and
    the two large ones must, and a probe mesh at the same field may only cross
    itself where det J_T is negative -- a locally injective map on a convex domain
    is injective, so a crossing with every det J_T > 0 would mean the two disagree.
    """
    size, cells = S6_SCENE, S6_CELLS
    scene = _s6_scene(grid=True)
    panels = [(r"(a) 源图: 均匀方格", scene, None, None)]
    for letter, amp in zip("bcde", (1.5, 2.5, 3.0, 4.0)):
        disp = _s6_checker_at(cells, amp)
        det = _s6_det(cells, amp)
        folded = float((det <= 0).mean())
        if (folded > 0.0) != (amp >= 3.0):
            raise AssertionError(
                f"{amp} cells folds {folded * 100:.2f}% of the canvas; the montage "
                f"and figure B's histograms have to agree on where folding starts")
        crossings = _s6_grid_crossings(disp, cells)
        # One-sided plus one hard case.  An unfolded map cannot cross itself (a
        # locally injective map on a convex domain is injective), so that
        # direction is asserted; whether a *folded* mesh shows the crossing
        # depends on where the lines fall, which is why the folded area is also
        # outlined in blue.  The largest amplitude, though, has to show it --
        # otherwise the figure does not show folding at all.
        if folded == 0.0 and crossings > 0:
            raise AssertionError(
                f"{amp} cells: {crossings} mesh crossings while every det J_T > 0 "
                f"-- the drawn mesh and det J_T cannot disagree this way")
        if amp == 4.0 and crossings == 0:
            raise AssertionError(
                "the largest amplitude must show the mesh crossing itself; a mesh "
                "this fine failing to cross means the figure shows no folding")
        panels.append((rf"({letter}) 位移界 ${amp:.1f}h$", _s6_warp(scene, disp),
                       det, folded))
        tt = np.linspace(0.0, size, 33)
        uv = _ffd_sample_disp(disp, *np.meshgrid(tt, tt))
        peak = float(np.hypot(uv[..., 0], uv[..., 1]).max())
        print(f"  {amp:.1f} cells: min det J = {det.min():+.3f}, "
              f"folded {folded * 100:.2f}%, mesh crossings {crossings}, "
              f"the grid moves by up to {peak:.2f} px")

    fig = plt.figure(figsize=(17.0, 4.1), dpi=150)
    gs = fig.add_gridspec(1, 5, left=0.038, right=0.988, top=0.845, bottom=0.115,
                          wspace=0.14)
    for k, (title, panel, det, folded) in enumerate(panels):
        ax = fig.add_subplot(gs[0, k])
        ax.imshow(panel, origin="lower", extent=[0, size, 0, size],
                  interpolation="nearest")
        if det is not None:
            ax.contour(np.linspace(0, size, size), np.linspace(0, size, size), det,
                       levels=[0.0], colors=[S6_FOLD_RGB], linewidths=1.3, zorder=5)
            note = "无折叠" if folded == 0.0 else f"翻面 {folded * 100:.1f}%"
            ax.set_title(f"{title}: {note}", fontsize=10.5, pad=6)
        else:
            ax.set_title(title, fontsize=10.5, pad=6)
        _ffd_axes(ax, size)
    fig.suptitle(r"图像的方格与内容一起被位移场重采样 (与上一张同构); "
                 r"蓝线 $= \det\mathbf{J}_T=0$", fontsize=11.5, y=0.965)
    fig.savefig(OUT / "fig1_6_folding_fields.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_6_folding_fields.png")


def fig_s6_folding_bound() -> None:
    """Where the checkerboard really folds, against the sufficient bound.

    Section 6 quotes the analytic bound delta_c < kappa_d^-1 h and then says it
    is conservative.  The figure measures how conservative, on the same
    configuration section 4.3.2's folding figure uses, and adds the soft
    topological penalty, whose threshold gamma is the other half of the section.

    Three cell counts are drawn on purpose: min det J_T falls on one and the same
    line for n = 6, 8 and 16, which is the self-similarity the analytic bound
    claims and which the numbers in the text therefore may quote once.
    """
    bounds = ((1.0 / S6_KAPPA2, r"逐轴界 $\kappa_2^{-1}h$", "#3b6ea5"),
              (1.0 / S6_VARKAPPA2, r"球形界 $\varkappa_2^{-1}h$", "#7d3c98"))

    curves = {}
    for cells in S6_LATTICES:
        mins, folded = [], []
        for amp in S6_AMP_GRID:
            det = _s6_det(cells, amp)
            mins.append(float(det.min()))
            folded.append(float((det <= 0).mean()))
        mins, folded = np.array(mins), np.array(folded)
        slope, intercept = np.polyfit(np.array(S6_AMP_GRID), mins, 1)
        crossing = -intercept / slope
        curves[cells] = dict(mins=mins, folded=folded, slope=slope,
                             crossing=crossing)

        for amp, _label, _c in bounds:
            if float((_s6_det(cells, amp) <= 0).mean()) != 0.0:
                raise AssertionError(
                    f"n={cells}: the sufficient bound at {amp:.3f} cells must not "
                    f"fold, otherwise it is not sufficient")
        if not 2.7 < crossing < 3.0:
            raise AssertionError(
                f"n={cells}: the measured threshold came out {crossing:.2f} cells, "
                f"outside the range the text quotes")
        if float((_s6_det(cells, 3.0) <= 0).mean()) <= 0.0:
            raise AssertionError(
                f"n={cells}: 3.0 cells has to fold, or the sweep shows no onset")
        print(f"  n={cells:2d}: min det J slope {slope:+.4f}/cell, crossing "
              f"{crossing:.2f} cells, min det J at the bound "
              f"{_s6_det(cells, bounds[0][0]).min():+.3f}")

    hist = {amp: _s6_det(S6_LATTICES[1], amp) for amp in S6_HIST_AMPS}
    frac = {amp: float((det <= 0).mean()) for amp, det in hist.items()}
    for a, b in zip(S6_HIST_AMPS, S6_HIST_AMPS[1:]):
        if frac[b] < frac[a]:
            raise AssertionError(
                f"the folded fraction must grow with amplitude: "
                f"{a} -> {frac[a]:.4f}, {b} -> {frac[b]:.4f}")
    if frac[S6_HIST_AMPS[0]] != 0.0 or frac[S6_HIST_AMPS[1]] != 0.0:
        raise AssertionError(
            f"1.5 and 2.5 cells are meant to stay unfolded, got {frac}")

    # the soft penalty's coverage: what gamma buys and what it costs
    soft = {}
    for amp in (bounds[0][0],) + S6_HIST_AMPS:
        det = hist[amp] if amp in hist else _s6_det(S6_LATTICES[1], amp)
        soft[amp] = {gamma: float((np.maximum(0.0, gamma - det) > 0.0).mean())
                     for gamma in S6_GAMMAS}
        boundary = float((det == 0.0).mean())
        if abs(soft[amp][0.0] - float((det <= 0.0).mean())) > boundary + 1e-12:
            raise AssertionError(
                f"gamma = 0 must penalise exactly the folded set; at {amp:.3f} "
                f"cells it covers {soft[amp][0.0] * 100:.2f}% against "
                f"{float((det <= 0.0).mean()) * 100:.2f}% folded")
        if not 0.40 < soft[amp][1.0] < 0.60:
            raise AssertionError(
                f"gamma = 1 penalised {soft[amp][1.0] * 100:.1f}% at {amp:.3f} "
                f"cells; the figure claims it is around half the field everywhere")
    print("  folded% = " + ", ".join(f"{a}h: {frac[a] * 100:.2f}" for a in S6_HIST_AMPS))
    print("  penalised% (gamma=0/0.5/1) = "
          + " | ".join(f"{a}: " + "/".join(f"{soft[a][g] * 100:.1f}"
                                           for g in S6_GAMMAS)
                       for a in soft))

    fig = plt.figure(figsize=(13.8, 4.5), dpi=150)
    gs = fig.add_gridspec(1, 3, left=0.055, right=0.985, top=0.885, bottom=0.135,
                          wspace=0.30)

    # ---- (a) the sweep against the two sufficient bounds
    ax = fig.add_subplot(gs[0, 0])
    # One lattice is drawn: n = 8 is the canvas section 6's text quotes, and the
    # other two only repeat it to within 5%.  They are still swept and asserted
    # above -- the self-similarity is checked, just not plotted, and the crossing
    # is annotated instead of explained by a three-entry legend.
    draw = S6_LATTICES[1]
    c = curves[draw]
    ax.plot(S6_AMP_GRID, c["mins"], "-", color="#c0392b", lw=1.8)
    ax.axhline(0.0, color="k", lw=1.1)
    ax.plot([c["crossing"]], [0.0], "o", ms=6.0, color="#c0392b", zorder=5)
    ax.annotate(rf"过零 ${c['crossing']:.2f}h$", xy=(c["crossing"], 0.0),
                xytext=(c["crossing"] + 0.25, -0.44), fontsize=9.5,
                color="#c0392b", va="center",
                arrowprops=dict(arrowstyle="-|>", color="#c0392b", lw=1.1))
    # The two sufficient bounds are 0.14 cells apart, so their labels are
    # staggered over two heights instead of racing each other at one.
    for k, (amp, label, colour) in enumerate(bounds):
        ax.axvline(amp, color=colour, ls="--", lw=1.3)
        ax.annotate(label, xy=(amp, 0.90 - 0.13 * k),
                    xytext=(amp + 0.08, 0.95 - 0.13 * k),
                    color=colour, fontsize=8.5, va="center",
                    arrowprops=dict(arrowstyle="-", color=colour, lw=0.8))
    safe = _s6_det(draw, bounds[0][0]).min()
    ax.annotate(rf"界上 $\min\det\mathbf{{J}}_T={safe:+.2f}$" "\n" "门槛比界松 $5.9$ 倍",
                xy=(0.42, 0.96), xycoords="axes fraction", fontsize=9.5,
                ha="left", va="top")
    ax.set_xlim(0.0, 4.6)
    ax.set_ylim(-0.60, 1.05)
    ax.set_xlabel(r"位移界 $\delta_{\mathbf{c}}/h$ (格宽)", fontsize=9.5)
    ax.set_ylabel(r"$\min\det\mathbf{J}_T$", fontsize=9.5)
    ax.set_title(rf"(a) $n={draw}$: $\min\det\mathbf{{J}}_T$ 随幅度线性下降, 界偏保守",
                 fontsize=10.5, pad=6)
    ax.grid(alpha=0.3)

    # ---- (b) the distribution of det J crossing zero
    ax = fig.add_subplot(gs[0, 1])
    lo = min(float(d.min()) for d in hist.values())
    hi = max(float(d.max()) for d in hist.values())
    # 40 bins, not 90: det J of a checkerboard is a deterministic field, so its
    # histogram is spiky by nature and a fine binning turns into a picket fence.
    bins = np.linspace(lo, hi, 40)
    print(f"  det J range over the four amplitudes: [{lo:+.3f}, {hi:+.3f}]")
    for colour, amp in zip(("#3b6ea5", "#5dade2", "#e08a1e", "#c0392b"), S6_HIST_AMPS):
        ax.hist(hist[amp].ravel(), bins=bins, density=True, histtype="stepfilled",
                alpha=0.32, edgecolor=colour, lw=1.2,
                label=rf"$\delta_c={amp}h$: 翻面 {frac[amp] * 100:.1f}%")
    ax.axvline(0.0, color="k", lw=1.1)
    ax.set_xlabel(r"$\det\mathbf{J}_T$", fontsize=9.5)
    ax.set_ylabel("归一化直方图", fontsize=9.5)
    ax.set_title(r"(b) 幅度越大分布越左移, 尾巴跨过 $0$ 就是折叠", fontsize=10.5, pad=6)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8.5, loc="upper left")

    # ---- (c) the soft penalty and its threshold
    ax = fig.add_subplot(gs[0, 2])
    grid = np.linspace(-0.5, 1.6, 800)
    for colour, gamma in zip(("#3b6ea5", "#e08a1e", "#c0392b"), S6_GAMMAS):
        ax.plot(grid, np.maximum(0.0, gamma - grid) ** 2, color=colour, lw=1.8,
                label=rf"$\gamma={gamma:.1f}$")
    ax.axvline(0.0, color="k", lw=1.1)
    # The 2.5-cell field is unfolded and still has min det J = +0.14; naming that
    # in the legend keeps the panel free of arrows that would cross the curves.
    ax.axvline(safe, color="0.45", ls=":", lw=1.3,
               label=rf"$\delta_c=2.5h$ 不折叠, 但 $\min\det\mathbf{{J}}_T={safe:+.2f}$")
    # What gamma costs and what it buys is quoted in the running text (29.6% of
    # the 2.5-cell field, and about half the field at any amplitude for gamma = 1);
    # printing it here as well only collided with the legend.
    ax.set_xlim(-0.5, 1.6)
    ax.set_ylim(0.0, 1.7)
    ax.set_xlabel(r"$\det\mathbf{J}_T$", fontsize=9.5)
    ax.set_ylabel(r"$\max\{0,\gamma-\det\mathbf{J}_T\}^2$", fontsize=9.5)
    ax.set_title(r"(c) 阈值 $\gamma$: 从 '只罚折叠' 到 '要求处处舒展'",
                 fontsize=10.5, pad=6)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8.5, loc="center right", framealpha=0.95)

    fig.savefig(OUT / "fig1_6_folding_bound.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_6_folding_bound.png")


# --------------------------------------------------- section 7: the step sizes
#
# Section 5 measured how rough the objective's estimators are; section 7 has to
# optimise on the result, so this figure is that experiment seen from the
# optimiser's side -- same slice, same constructed pair, same joint histogram,
# same three estimators.  The moving image *is* section 5's panel (a) pair (the
# slice displaced by S5_SHIFT, with its own noise), so the optimiser's job is to
# walk that 8.71 px error back to zero, and panel (b) starts from the very pair
# the reader has already been shown.
S7_SWEEP = np.arange(-3.0, 12.001, 0.02)     # the cut, in px along the error
S7_START = float(np.hypot(*S5_SHIFT))        # 8.71 px: how far that pair sits
S7_UNIT = np.array(S5_SHIFT, dtype=float) / S7_START      # (row, col) direction
S7_SIGMA = 2.0                               # Parzen width of (b)'s objective
S7_FD = 0.05                                 # central-difference step, in px
S7_R = 0.5                                   # the adaptive rule's decay, r
S7_CAP = 60                                  # iteration cap of every rule
S7_STOP = 1.0e-3                             # and the stopping rule they share
S7_ALPHA = 2.0                               # alpha_0, in basin half-widths
S7_BASIN = 0.1                               # a half-width being where J has
                                             # risen by this much, in bit


def _s7_shift(im, dr, dc, noise, mode="lin"):
    """`im`'s content moved by (dr, dc) px, read nearest or bilinear.

    `_s5_displace` is exactly this function's bilinear half; the nearest-neighbour
    half is what makes panel (a)'s staircase.  Both halves carry the *same* noise
    realisation, or the two curves would differ by more than the one thing the
    panel is about -- how the sample between two pixels is obtained.
    """
    if mode == "lin":
        return _s5_displace(im, dr, dc, noise=noise)
    ri = np.round(np.arange(im.shape[0]) - dr).astype(int)
    ci = np.round(np.arange(im.shape[1]) - dc).astype(int)
    inside = (((ri >= 0) & (ri < im.shape[0]))[:, None]
              & ((ci >= 0) & (ci < im.shape[1]))[None, :])
    out = np.where(inside,
                   im[np.ix_(np.clip(ri, 0, im.shape[0] - 1),
                             np.clip(ci, 0, im.shape[1] - 1))].astype(float),
                   0.0)
    if noise > 0.0:
        out = out + np.random.default_rng(S5_SEED).normal(0.0, noise, im.shape)
    return np.clip(out, 0.0, 255.0)


def _s7_objective(base, mask, dr, dc, sigma=0.0, mode="lin"):
    """-MI of section 5's pair while the moving image sits at (dr, dc) px.

    The sign is section 7's: the optimiser minimises, a similarity enters with a
    minus in front of it, and panel (a)'s basin is therefore the alignment.
    """
    mov = _s7_shift(base, dr, dc, S5_NOISE, mode)
    p = _s5_joint(base[mask], mov[mask], S5_BINS)
    p = _s5_smooth(p / p.sum(), sigma)
    return -(_s5_entropy(p.sum(1)) + _s5_entropy(p.sum(0)) - _s5_entropy(p))


def _s7_descent(base, mask, rule: str, alpha0: float) -> dict:
    """One step-size rule on the smoothed objective, from section 5's pair.

    Every rule gets the same start, the same `alpha0` and the same stopping rule,
    because the panel's claim is about how the step is *chosen* and nothing else.
    The gradient's *direction* is what the rules use, and its length is divided
    out, so that `alpha` is the distance walked per step in pixels -- the only
    reading of "step size" under which the three rules are comparable at all:
    this objective's slope is 0.05 bit/px out where the descent starts and 1.7
    bit/px in the basin, so a multiplicative alpha would be either too small to
    leave the flat part or far too large to enter the basin.  `alpha0` is then
    measured from the basin itself (twice its half-width) rather than picked.
    The gradient is a central difference -- two evaluations per parameter, four
    per step -- i.e. section 7's first gradient recipe; the analytic one, a single
    sweep for the whole gradient, is what the panel annotates.
    """
    def grad(d):
        g = np.zeros(2)
        for k in range(2):
            step = np.zeros(2)
            step[k] = S7_FD
            g[k] = (_s7_objective(base, mask, *(d + step), sigma=S7_SIGMA)
                    - _s7_objective(base, mask, *(d - step), sigma=S7_SIGMA)
                    ) / (2.0 * S7_FD)
        return g

    d = np.array(S5_SHIFT, dtype=float)
    curve = [_s7_objective(base, mask, *d, sigma=S7_SIGMA)]
    alphas, flips, stopped = [], [], False
    alpha, g_prev = alpha0, None
    for t in range(1, S7_CAP + 1):
        g = grad(d)
        if rule == "adaptive":
            if g_prev is not None and float(g @ g_prev) < 0.0:
                alpha *= S7_R
                flips.append(t)
        elif rule == "decay":
            alpha = alpha0 / t
        else:
            assert rule == "fixed", rule
        alphas.append(alpha)
        d = d - alpha * g / float(np.hypot(*g))
        curve.append(_s7_objective(base, mask, *d, sigma=S7_SIGMA))
        g_prev = g
        if abs(curve[-1] - curve[-2]) < S7_STOP:
            stopped = True
            break
    return {"j": np.array(curve), "alpha": np.array(alphas), "flips": flips,
            "stopped": stopped, "end": d,
            "evals": 1 + 5 * len(alphas)}      # the start, then 4 + 1 per step


def fig_s7_step_size() -> None:
    """Section 7: what the optimiser walks on, and the three step-size rules.

    One experiment underneath three panels: section 5's pair and section 5's
    histogram.  (a) cuts the objective along the direction of the initial 8.71 px
    error, in section 5's three estimators -- the staircase is the jitter the
    section's last paragraph warns about; (b) runs the three step-size rules from
    that unregistered pair on the smoothed objective; (c) is the adaptive rule's
    own decay against the harmonic one, and where the direction turns.
    """
    base, mask = _s5_base()

    def cut(s, sigma=0.0, mode="lin"):
        return _s7_objective(base, mask, S7_UNIT[0] * s, S7_UNIT[1] * s,
                             sigma=sigma, mode=mode)

    curves = [
        ("最近邻采样 $+$ 硬分箱",
         np.array([cut(s, mode="nn") for s in S7_SWEEP])),
        ("线性内插 $+$ 硬分箱", np.array([cut(s) for s in S7_SWEEP])),
        (r"线性内插 $+$ Parzen $\sigma=2$",
         np.array([cut(s, sigma=S7_SIGMA) for s in S7_SWEEP])),
    ]
    rough = [_s5_roughness(y) for _, y in curves]
    levels = [int(np.unique(np.round(y, 9)).size) for _, y in curves]
    smooth = curves[2][1]
    i_min = int(np.argmin(smooth))
    basin = float(smooth[i_min])
    assert abs(float(S7_SWEEP[i_min])) < 0.5, "the basin must sit at s = 0"
    assert rough[0] > 10.0 * rough[1], "the NN curve must staircase"
    assert rough[1] > 1.5 * rough[2], "Parzen smoothing must remove the jitter"
    assert levels[0] < 0.1 * S7_SWEEP.size, "NN+hard bins must be piecewise flat"
    assert basin < smooth[-1] - 1.5, "the start must be uphill"
    assert smooth[0] > basin + 0.3, "the cut must leave the basin on both sides"

    # alpha_0 from the basin itself: its half-width is where J has risen by
    # S7_BASIN bit, and twice that half-width is a step bound to overshoot --
    # which is what "a fixed step that is too large" has to mean for the
    # comparison to say anything at all.
    rise = np.nonzero(smooth[i_min:] > basin + S7_BASIN)[0]
    assert rise.size > 0, "the basin must rise on the far side"
    half = float(S7_SWEEP[i_min + rise[0]] - S7_SWEEP[i_min])
    alpha0 = S7_ALPHA * half
    # A harmonic step travels alpha0 * H_t before the cap, so covering the
    # initial error takes about exp(S7_START / alpha0) steps -- the number the
    # panel quotes next to the curve that stops early.
    harmonic = float(np.exp(S7_START / alpha0 - 0.5772))
    assert harmonic > 1.0e4, "the harmonic rule must be hopelessly slow here"

    runs = {r: _s7_descent(base, mask, r, alpha0)
            for r in ("fixed", "decay", "adaptive")}

    def tail(run):
        """Spread of the last three points: what the rule settles into.

        Three and not ten, because the adaptive rule's last ten steps are still
        its final approach -- the spread there says how fast it is coming in, not
        whether it has stopped swinging.
        """
        return float(np.ptp(run["j"][-3:]))

    assert not runs["fixed"]["stopped"], "a fixed step must not settle"
    assert runs["decay"]["stopped"], "the harmonic step must settle somewhere"
    assert tail(runs["fixed"]) > 20.0 * tail(runs["adaptive"]), \
        "the fixed step must keep swinging where the adaptive one has stopped"
    assert runs["adaptive"]["j"][-1] < basin + 0.05, \
        "the adaptive rule must arrive in the basin"
    assert runs["decay"]["j"][-1] > basin + 1.0, \
        "the harmonic rule must stop far from the basin"
    assert runs["adaptive"]["flips"], "the adaptive rule must turn at least once"

    colours = {"nn": "#1f4e9c", "lin": "#d97706", "par": "#15803d"}
    fig = plt.figure(figsize=(13.8, 7.2), dpi=150)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.88], hspace=0.44,
                          wspace=0.20)
    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])

    # ---- (a) the cut
    ax_a.axvline(0.0, color="0.35", lw=1.0, ls="--")
    ax_a.axvline(S7_START, color="#b45309", lw=1.0, ls=":")
    for (label, y), r, n, c in zip(curves, rough, levels, colours.values()):
        ax_a.plot(S7_SWEEP, y, lw=1.6, color=c,
                  label="%s (粗糙度 %.4f, %d 个取值)" % (label, r, n))
    ax_a.set_xlabel("沿初值 $\\to$ 真值方向的位移量 $s$ (像素)", fontsize=10)
    ax_a.set_ylabel("$J=-\\mathrm{MI}$ (bit)", fontsize=10)
    ax_a.set_title("(a) 目标函数沿这条方向的样子: 台阶、抖动与一个单谷",
                   fontsize=11, pad=6)
    ax_a.grid(alpha=0.3)
    ax_a.legend(fontsize=8.2, loc="lower right")
    ax_a.text(0.0, 0.93, " 对齐 $s=0$", transform=ax_a.get_xaxis_transform(),
              fontsize=9, color="0.3", ha="left", va="top")
    ax_a.text(S7_START, 0.44, " 初值 $s=%.2f$" % S7_START,
              transform=ax_a.get_xaxis_transform(), fontsize=9,
              color="#b45309", ha="left", va="top")

    zoom = (S7_SWEEP >= -0.6) & (S7_SWEEP <= 0.6)
    jitter = float(np.abs(np.diff(curves[0][1][zoom])).max())
    ins = ax_a.inset_axes([0.63, 0.52, 0.35, 0.38])
    for (label, y), c in zip(curves, colours.values()):
        ins.plot(S7_SWEEP[zoom], y[zoom], lw=1.3, color=c)
    ins.axhspan(basin, basin + jitter, color="0.55", alpha=0.25)
    ins.text(0.02, 0.96, "台阶 %.2f bit" % jitter, transform=ins.transAxes,
             fontsize=7.8, color="0.25", va="top")
    ins.text(0.42, 0.50, "蓝线的平坦段 $\\nabla J=0$,\n跳变处是尖峰",
             transform=ins.transAxes, fontsize=7.6, color="0.25", va="center")
    ins.set_title("谷底放大", fontsize=8.8, pad=4)
    ins.tick_params(labelsize=7.5)
    ins.grid(alpha=0.25)

    # ---- (b) the three rules
    styles = [("fixed", "#b91c1c",
               "固定步长 $\\alpha_t\\equiv\\alpha_0=%.2f$ px" % alpha0),
              ("decay", "#1f4e9c", "递减 $\\alpha_t=\\alpha_0/t$"),
              ("adaptive", "#15803d",
               "自适应 (方向反号就衰减, $r=0.5$)")]
    for key, colour, label in styles:
        run = runs[key]
        ax_b.plot(np.arange(run["j"].size), run["j"], lw=1.7, color=colour,
                  label="%s: %d 步, %.0f 次求值"
                        % (label, run["j"].size - 1, run["evals"]))
    ax_b.axhline(basin, color="0.4", lw=1.0, ls="--")
    ax_b.set_ylim(basin - 0.55, None)
    ax_b.set_xlabel("迭代次数 $t$", fontsize=10)
    ax_b.set_ylabel("$J=-\\mathrm{MI}$ (bit, Parzen $\\sigma=2$)", fontsize=10)
    ax_b.set_title("(b) 三类步长 (方向归一化后 $\\alpha_t$ 就是每步走多远):\n"
                   "同一初值、同一 $\\alpha_0$、同一停止判据", fontsize=10.5,
                   pad=6)
    ax_b.grid(alpha=0.3)
    ax_b.legend(fontsize=8.2, loc="upper right")
    ax_b.text(0.02, 0.02,
              "$\\alpha_0=%.2f$ px $=$ 谷底半宽的两倍\n"
              "递减: 第 $%d$ 步就停了, 离谷底还差 $%.2f$ bit\n"
              "按 $\\alpha_0 H_t$ 估算要 $10^{%.1f}$ 步才走完 $%.2f$ px"
              % (alpha0, runs["decay"]["j"].size - 1,
                 runs["decay"]["j"][-1] - basin, np.log10(harmonic), S7_START),
              transform=ax_b.transAxes, fontsize=8.2, color="0.3", va="bottom")

    # ---- (c) the step sizes themselves
    run = runs["adaptive"]
    t = np.arange(1, run["alpha"].size + 1)
    ax_c.semilogy(t, run["alpha"], lw=1.7, color="#15803d", marker="o", ms=3.5,
                  label="自适应 $\\alpha_t$")
    ax_c.semilogy(t, alpha0 / t, lw=1.4, ls="--", color="#1f4e9c",
                  label="递减 $\\alpha_0/t$")
    if run["flips"]:
        ax_c.semilogy(np.array(run["flips"]),
                      run["alpha"][np.array(run["flips"]) - 1], "v", ms=7.5,
                      color="#b91c1c", ls="none",
                      label="方向反号 (%d 次)" % len(run["flips"]))
    ax_c.set_xlabel("迭代次数 $t$", fontsize=10)
    ax_c.set_ylabel("步长 $\\alpha_t$ (像素 $=$ 每步走多远)", fontsize=10)
    ax_c.set_title("(c) 那条自适应规则: 反号才衰减", fontsize=11, pad=6)
    ax_c.grid(alpha=0.3, which="both")
    ax_c.legend(fontsize=8.2, loc="upper right")

    fig.suptitle("优化在这里为什么难: 谷底的台阶与三类步长", fontsize=12.5,
                 y=0.975, color="0.15")
    fig.subplots_adjust(left=0.055, right=0.985, top=0.895, bottom=0.105)
    fig.text(0.5, 0.026,
             "每步 $5$ 次求值 (中心差分 $2$ 次/参数 $+1$): 本例只有 $2$ 个参数; "
             "$n=8$ 的 FFD 有 $242$ 个参数 $\\Rightarrow$ 有限差分每步 $484$ 次, "
             "而解析梯度借 B 样条的局部支撑每步只要 $1$ 次",
             fontsize=8.6, color="0.3", ha="center", va="bottom")
    fig.savefig(OUT / "fig1_7_step_size.png", dpi=150, facecolor="white")
    plt.close(fig)
    print("wrote fig1_7_step_size.png")
    print("  (a) 粗糙度 %.4f / %.4f / %.4f bit, 取值数 %s 个 / %d 个采样点, "
          "谷底台阶 %.4f bit" % (rough[0], rough[1], rough[2], levels,
                               S7_SWEEP.size, jitter))
    print("  (a) 谷底半宽 %.4f px (J 上升 %.2f bit 处) $\\Rightarrow$ "
          "$\\alpha_0$ = %.4f px" % (half, S7_BASIN, alpha0))
    for key, _, _ in styles:
        run = runs[key]
        print("  (b) %-8s %2d 步, %3.0f 次求值, 末值 $J$ = %.4f, 末位置 "
              "(%.3f, %.3f), 触发停止判据: %s"
              % (key, run["j"].size - 1, run["evals"], run["j"][-1],
                 run["end"][0], run["end"][1],
                 "是" if run["stopped"] else "否 (到迭代上限)"))
    print("  (b) 递减步长按 $\\alpha_0 H_t$ 估算需约 $10^{%.1f}$ 步才走完 %.2f px"
          % (np.log10(harmonic), S7_START))
    print("  (c) 方向反号 %d 次, 在第 %s 步"
          % (len(runs["adaptive"]["flips"]), runs["adaptive"]["flips"]))


FIGURES = {
    "1_registration_concept": fig_registration_concept,
    "1_registration_categories": fig_registration_categories,
    "2_framework": fig_s2_framework,
    "2_mapping_direction": fig_mapping_direction,
    "3_interpolation_methods": fig_interpolation_methods,
    "3_interpolation_comparison": fig_interpolation_comparison,
    "3_displacement_fields": fig_displacement_fields,
    "4_tps_kernel": fig_tps_kernel,
    "4_tps_warp": fig_tps_warp,
    "4_tps_folding": fig_tps_folding,
    "4_ffd_lattice": fig_ffd_lattice,
    "4_ffd_support": fig_ffd_support,
    "4_ffd_ring": fig_ffd_ring,
    "4_ffd_cell": fig_ffd_cell,
    "4_ffd_folding": fig_ffd_folding,
    "4_tps_vs_ffd": fig_tps_vs_ffd,
    "4_before_registration": fig_s4_before_registration,
    "4_registration_progression": fig_s4_registration_progression,
    "5_joint_histogram": fig_s5_joint_histogram,
    "5_histogram_estimation": fig_s5_histogram_estimation,
    "5_intensity_change": fig_s5_intensity_change,
    "6_field_examples": fig_s6_field_examples,
    "6_bending_energy": fig_s6_bending_energy,
    "6_folding_fields": fig_s6_folding_fields,
    "6_folding_bound": fig_s6_folding_bound,
    "7_step_size": fig_s7_step_size,
    "8_framework_recap": fig_s8_framework_recap,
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
