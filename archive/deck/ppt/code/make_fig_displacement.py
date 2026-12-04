"""Build the deck-only companion of `fig1_1_registration_concept.png`: the same
triangle deformation, this time with the machinery that produces it exposed.

The figure has five panels, two rows:

  (a) the source image I_m -- the triangle of fig1_1_registration_concept --
      with the REGULAR control lattice drawn over it and the forward
      displacement w marked at every control point;
  (b) the deformed image I_m o T_Phi, i.e. the same warp the concept figure
      shows, with the fixed image's disk dashed in as the target;
  (c) w_1, (d) w_2, (e) ||w||, the three views of the forward displacement field.

Why the forward field. `materials/notation_guide.md` 1.3 defines the
displacement as u(x) = T(x) - x, the direction the SAMPLER walks: the warp reads
I_m at x + u(x). The arrows and the three field panels here show
w(q) = T^{-1}(q) - q instead, because that is the direction the CONTENT is seen
to move -- the triangle's corners travelling out onto the circle -- and a figure
whose arrows disagree with the thing they are drawn on cannot be read. The
concept figure and fig1_3_displacement_fields.png keep u; this figure's caption
says which one it is. The two are related by T(p) = p + u(p), inverted here.

Nothing about the deformation is re-derived. The lattice, the content and the
warp come from `docs/make_fig1.py` itself (`_content`, `_rigid_inv`, `_morph`,
`_affine_u`, `_target_u`, `_fit_lattice` and its constants), so (b) is the same
warp as the concept figure's panel (c) rather than a lookalike: the fit is
reproduced with the identical constants and would differ if either side changed.

How w is obtained. u is known on the pixel raster; w needs T inverted. Newton's
method with a difference Jacobian solves p + u(p) = q for p on the window grid,
sampling u bilinearly -- the same interpolation `warp` uses -- and w = p - q.
Two checks run before anything is written, neither of them self-referential:

  * the closed loop, max |p + u(p) - q|, which is the equation being solved;
  * det J of the forward map against 1 / det J_T read back at p = q + w(q).
    This is the one that catches a sign or a frame error: a mirrored inversion
    still solves its own equation but makes det J_FWD * det J_T come out -1.

Run it with the project environment (from the repository root):

    uv run python deck/ppt/code/make_fig_displacement.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "docs"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_fig1 as M          # noqa: E402  (also sets plt.rcParams and the kernel's path)
import ffd_registration as K   # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "assets" / "img"
OUT.mkdir(parents=True, exist_ok=True)

WIN = M.WIN              # 600: the window every panel shows, in pixels
EXT = M.EXT              # 1200: the canvas the warp runs on
RECT = M.RECT            # 300: where the window sits inside that canvas
CELL = EXT / M.N_CELL    # 60: control cell width h

# --------------------------------------------------------------------- geometry
# Everything below works in ARRAY coordinates, because that is the frame
# `displacement_field`, `warp` and `sample` all use: pixel (row, col) sits at
# (x, y) = (col, EXT - row). make_fig1's `_world` is the same frame shifted by
# RECT, which is why the window lands on [0, WIN] once RECT is subtracted.
# Displacements are unaffected by that shift; positions are not.


def _window_grid():
    """The window, as arrays of array-frame positions (x, y)."""
    cols = np.arange(RECT, RECT + WIN, dtype=float)
    rows = np.arange(RECT, RECT + WIN, dtype=float)
    x = np.broadcast_to(cols[None, :], (WIN, WIN)).copy()
    y = (EXT - rows)[:, None]
    y = np.broadcast_to(y, (WIN, WIN)).copy()
    return x, y


def _u_at(disp: np.ndarray, x: np.ndarray, y: np.ndarray):
    """u(x, y) read off the raster, bilinearly -- exactly what `warp` does."""
    coords = np.stack([x, y], axis=-1)
    return (K.sample(disp[..., 0], coords, degree=1),
            K.sample(disp[..., 1], coords, degree=1))


def forward_field(disp: np.ndarray, qx: np.ndarray, qy: np.ndarray,
                  iterations: int = 40):
    """w(q) = T^{-1}(q) - q for T(p) = p + u(p), by Newton with a difference
    Jacobian. Returns (w1, w2, closed-loop residual max |p + u(p) - q|).

    The Jacobian is taken by differencing u at a quarter pixel rather than from
    `sample_gradient`, because the field being inverted is the raster the fit
    produced, not the basis: the two agree to the fit residual and differ at the
    canvas border, where `displacement_field` clips its last tap.
    """
    qx = np.asarray(qx, dtype=float)
    qy = np.asarray(qy, dtype=float)
    px, py = qx.copy(), qy.copy()
    step = 0.25
    for _ in range(iterations):
        ux, uy = _u_at(disp, px, py)
        rx, ry = px + ux - qx, py + uy - qy
        if np.hypot(rx, ry).max() < 1e-10:
            break
        ux1, uy1 = _u_at(disp, px + step, py)
        ux2, uy2 = _u_at(disp, px, py + step)
        a11 = 1.0 + (ux1 - ux) / step
        a21 = (uy1 - uy) / step
        a12 = (ux2 - ux) / step
        a22 = 1.0 + (uy2 - uy) / step
        det = a11 * a22 - a12 * a21
        det = np.where(np.abs(det) < 1e-9, 1e-9, det)
        px = px - (a22 * rx - a12 * ry) / det
        py = py - (-a21 * rx + a11 * ry) / det
    ux, uy = _u_at(disp, px, py)
    residual = float(np.hypot(px + ux - qx, py + uy - qy).max())
    return px - qx, py - qy, residual


def anchor_positions(margin_cells: int = 0):
    """Anchor positions in array coordinates.

    With the default margin the lattice spans exactly the window on both axes --
    cells RECT/h .. (RECT+WIN)/h = 5 .. 15, i.e. 11 anchors a side -- so the
    control grid drawn over panel (a) starts and stops on the frame instead of
    hanging over it, and the arrows all have both ends inside the panel.

    Anchor (ix, iy) sits at (ix*h, iy*h) -- notation_guide.md 1.4 / the docstring
    of `displacement_field`.
    """
    lo = int(RECT / CELL) - margin_cells
    hi = int((RECT + WIN) / CELL) + margin_cells
    ix, iy = np.meshgrid(np.arange(lo, hi + 1), np.arange(lo, hi + 1), indexing="xy")
    return ix.ravel() * CELL, iy.ravel() * CELL


# ------------------------------------------------------------------ the figure
BOT_Y = 0.45             # inches below the bottom row, for its x labels
S_B = 2.70               # bottom panel side, inches
S_T = 1.50 * S_B         # top panel side: 2 of them are as wide as 3 of the others
CB_W = 0.10              # colorbar width
GAP_PC = 0.05            # panel -> its own colorbar
GAP_LBL = 0.42           # colorbar -> whatever follows it: holds its tick labels
GAP_PANEL = 0.30         # panel -> panel
MARGIN = 0.50            # room for the leftmost panel's y labels + axis title
TITLE_PAD = 0.72         # fixed panel -> the next row's title; must hold the
                         # upper row's x tick labels AND the lower row's title

_fig_w = (MARGIN + 3 * S_B + GAP_PANEL + 2 * (GAP_PC + CB_W + GAP_LBL) + MARGIN)
_top_y = BOT_Y + S_B + TITLE_PAD
_fig_h = _top_y + S_T + TITLE_PAD + MARGIN


def _rect(x_in: float, y_in: float, side: float):
    return [x_in / _fig_w, y_in / _fig_h, side / _fig_w, side / _fig_h]


def _panel_frame(ax, xlabel: bool, ylabel: bool, yticks: bool = True,
                 anchor_marks: bool = False):
    """Ticks, frame and labels.

    The font sizes are set for PROJECTION, not for print. The figure is ~9.9 in
    wide but lands on the slide at ~680 px, a scale of about 0.34: a 9.5 pt label
    would reach the audience at ~9 px while the slide's body text is 24 px. So the
    titles and labels are large and the tick count is low (0/200/400/600 rather
    than every 100) to buy the room for them.

    `yticks=False` drops the y tick LABELS only, keeping the ticks. The bottom
    row needs it: a colorbar's own labels sit to the right of the bar, which is
    exactly where the next panel's y labels would go -- the shared w colorbar and
    panel (e) otherwise print their numbers on top of each other.
    """
    ax.set_xlim(0, WIN)
    ax.set_ylim(0, WIN)
    ax.set_xticks(np.arange(0, WIN + 1, 200))
    ax.set_yticks(np.arange(0, WIN + 1, 200))
    ax.tick_params(labelsize=11, length=3, pad=2)
    if not yticks:
        ax.tick_params(labelleft=False)
    if xlabel:
        ax.set_xlabel("$x$ (像素)", fontsize=12.5)
    if ylabel:
        ax.set_ylabel("$y$ (像素)", fontsize=12.5)
    if anchor_marks:
        axx, ayy = anchor_positions()
        ax.plot(axx - RECT, ayy - RECT, linestyle="none", marker="+", markersize=3.0,
                markeredgewidth=0.7, color="0.5", alpha=0.75, zorder=4)
    for side in ax.spines.values():
        side.set_linewidth(0.7)
        side.set_edgecolor("0.35")


def build():
    # ---- the moving image and the fitted lattice, exactly as make_fig1 does --
    x_world, y_world = M._world(EXT)
    ref = M._rigid_inv(np.stack([x_world, y_world], axis=-1))
    moving = M._content(ref[..., 0], ref[..., 1])

    coarse = EXT // M.SCALE
    xc, yc = M._world(coarse, scale=M.SCALE)
    q_full = np.stack([xc, yc], axis=-1) * M.SCALE
    residual = M._target_u(q_full) - M._affine_u(q_full)
    residual = M.gaussian_filter(residual, sigma=(M.BLUR / M.SCALE, M.BLUR / M.SCALE, 0.0))
    target = (M._affine_u(q_full) + residual) / M.SCALE
    lattice = M._fit_lattice(M.N_CELL, (coarse, coarse), target) * M.SCALE

    disp = K.displacement_field(lattice, (EXT, EXT))
    warped = np.stack([K.warp(moving[..., ch], disp) for ch in range(3)], axis=-1)

    win = slice(RECT, RECT + WIN)
    fixed = M._fixed_image()

    # ---- the forward field on the window grid --------------------------------
    qx, qy = _window_grid()
    w1, w2, inv_res = forward_field(disp, qx, qy)
    wmag = np.hypot(w1, w2)

    # ---- check 1: the forward map's Jacobian is the inverse of T's -----------
    # Array axis 0 is the row, i.e. -y; axis 1 is the column, i.e. +x.
    d_w1_dx = np.gradient(w1, axis=1)
    d_w2_dx = np.gradient(w2, axis=1)
    d_w1_dy = -np.gradient(w1, axis=0)
    d_w2_dy = -np.gradient(w2, axis=0)
    det_fwd = (1.0 + d_w1_dx) * (1.0 + d_w2_dy) - d_w1_dy * d_w2_dx

    det_T = K.sample(K.jacobian(disp), np.stack([qx + w1, qy + w2], axis=-1), degree=1)

    core = slice(WIN // 4, 3 * WIN // 4)          # away from the border, where both are clipped
    product = det_fwd[core, core] * det_T[core, core]
    jac_err = float(np.median(np.abs(product - 1.0)))

    folded = 100.0 * K.folding_ratio(disp[win, win])

    if not np.isfinite(w1).all() or not np.isfinite(w2).all():
        raise AssertionError("the forward field did not converge: non-finite values")
    if inv_res > 1e-6:
        raise AssertionError(f"Newton closed-loop residual {inv_res:.2e} px is too large")
    if folded != 0.0:
        raise AssertionError(f"the window folds ({folded:.3f}%), so w has no single branch")
    if jac_err > 0.02:
        raise AssertionError(
            f"det J_FWD * det J_T deviates from 1 by {jac_err:.3f}; a mirrored or "
            "mis-framed inversion still solves its own equation but flips this product")

    print(f"  lattice {M.N_CELL} cells, h = {CELL:.0f} px, max |u| = "
          f"{np.hypot(disp[..., 0], disp[..., 1]).max():.1f} px, folded = {folded:.4f}%")
    print(f"  forward field: max |w| = {wmag.max():.1f} px, Newton residual {inv_res:.2e} px, "
          f"median |det J_FWD * det J_T - 1| = {jac_err:.2e}")

    # ---- draw ---------------------------------------------------------------
    fig = plt.figure(figsize=(_fig_w, _fig_h), dpi=200)
    fig.patch.set_facecolor("white")

    top_left = MARGIN + (3 * S_B + GAP_PANEL + 2 * (GAP_PC + CB_W + GAP_LBL)
                         - (2 * S_T + GAP_PANEL)) / 2.0
    x_w1 = MARGIN
    x_w2 = x_w1 + S_B + GAP_PANEL
    x_cbw = x_w2 + S_B + GAP_PC
    x_wm = x_cbw + CB_W + GAP_LBL
    x_cbm = x_wm + S_B + GAP_PC

    ax_src = fig.add_axes(_rect(top_left, _top_y, S_T))
    ax_warp = fig.add_axes(_rect(top_left + S_T + GAP_PANEL, _top_y, S_T))
    ax_w1 = fig.add_axes(_rect(x_w1, BOT_Y, S_B))
    ax_w2 = fig.add_axes(_rect(x_w2, BOT_Y, S_B))
    ax_wm = fig.add_axes(_rect(x_wm, BOT_Y, S_B))
    cb_w = fig.add_axes([x_cbw / _fig_w, BOT_Y / _fig_h, CB_W / _fig_w, S_B / _fig_h])
    cb_m = fig.add_axes([x_cbm / _fig_w, BOT_Y / _fig_h, CB_W / _fig_w, S_B / _fig_h])

    # ---- (a) source image + control lattice + forward arrows ----------------
    ax_src.imshow(np.clip(moving[win, win], 0.0, 1.0), extent=[0, WIN, 0, WIN],
                  origin="upper", interpolation="nearest")
    axx, ayy = anchor_positions()
    axx, ayy = axx - RECT, ayy - RECT
    side = int(np.sqrt(axx.size))
    grid_x = axx.reshape(side, side)
    grid_y = ayy.reshape(side, side)
    ax_src.plot(grid_x, grid_y, color="#2b6cb0", lw=0.5, alpha=0.45, zorder=3)
    ax_src.plot(grid_x.T, grid_y.T, color="#2b6cb0", lw=0.5, alpha=0.45, zorder=3)
    ax_src.plot(axx, ayy, linestyle="none", marker="o", markersize=1.7,
                color="#1a4f8a", zorder=4)

    aw1, aw2, arrow_res = forward_field(disp, axx + RECT, ayy + RECT)
    ax_src.quiver(axx, ayy, aw1, aw2, angles="xy", scale_units="xy", scale=1.0,
                  color="#c0392b", width=0.0028, headwidth=3.4, headlength=4.4,
                  headaxislength=3.8, alpha=0.8, zorder=5)

    _panel_frame(ax_src, xlabel=False, ylabel=True)
    ax_src.set_title("(a) 源图像与控制点位移 $\\mathbf{w}$", fontsize=15, pad=8)

    # ---- (b) the deformed image -------------------------------------------
    ax_warp.imshow(np.clip(warped[win, win], 0.0, 1.0), extent=[0, WIN, 0, WIN],
                   origin="upper", interpolation="nearest")
    ax_warp.add_patch(Circle((M.C[0], M.C[1]), M.R_DISK, fill=False, edgecolor="#1f4fbf",
                             linewidth=1.4, linestyle=(0, (5, 4)), zorder=3))
    _panel_frame(ax_warp, xlabel=False, ylabel=False)
    ax_warp.set_title("(b) 形变后的 $I_{\\mathrm{m}}\\circ T_\\Phi$", fontsize=15, pad=8)

    # ---- (c)(d) the two components, one shared diverging colorbar ----------
    lim = float(np.ceil(max(np.abs(w1).max(), np.abs(w2).max()) / 5.0) * 5.0)
    for ax, field, label in ((ax_w1, w1, "(c) $w_1$ (像素)"),
                             (ax_w2, w2, "(d) $w_2$ (像素)")):
        im = ax.imshow(field, extent=[0, WIN, 0, WIN], origin="upper",
                       interpolation="bilinear", cmap="RdBu_r",
                       vmin=-lim, vmax=+lim)
        ax.set_title(label, fontsize=15, pad=8)
    _panel_frame(ax_w1, xlabel=True, ylabel=True, anchor_marks=True)
    _panel_frame(ax_w2, xlabel=True, ylabel=False, yticks=False, anchor_marks=True)
    cbar = fig.colorbar(im, cax=cb_w)
    cbar.ax.tick_params(labelsize=11, length=3)
    cbar.outline.set_linewidth(0.6)

    # ---- (e) the magnitude, its own colorbar ------------------------------
    imm = ax_wm.imshow(wmag, extent=[0, WIN, 0, WIN], origin="upper",
                       interpolation="bilinear", cmap="magma", vmin=0.0)
    imm.set_clim(0.0, np.ceil(wmag.max() / 5.0) * 5.0)
    ax_wm.set_title("(e) $\\|\\mathbf{w}\\|$ (像素)", fontsize=15, pad=8)
    _panel_frame(ax_wm, xlabel=True, ylabel=False, yticks=False, anchor_marks=True)
    cbarm = fig.colorbar(imm, cax=cb_m)
    cbarm.ax.tick_params(labelsize=11, length=3)
    cbarm.outline.set_linewidth(0.6)

    path = OUT / "fig1_1_ffd_displacement.png"
    fig.savefig(path, dpi=200, facecolor="white")
    plt.close(fig)
    print(f"  arrows: {axx.size} control points, closed-loop residual {arrow_res:.2e} px")
    print(f"wrote {path.relative_to(ROOT)}")
    return path


if __name__ == "__main__":
    build()
