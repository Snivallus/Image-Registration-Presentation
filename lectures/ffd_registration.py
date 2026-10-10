"""Free-form deformation (FFD) registration kernel.

This module IS the code the talk explains and demonstrates. It is deliberately
numpy-only, because FFD's machinery -- the cubic B-spline basis, the control
lattice, the dense displacement field, the similarity metric, the bending-energy
regulariser, the Jacobian -- needs no medical-imaging library at all. SimpleITK
enters only when reading and writing real volumes, which is a separate demo.

Convention (matching materials/notes/homework/FFD/ffd_backward.py, i.e. this
course's own convention): BACKWARD mapping. For each target pixel we work out
where to sample in the source image.

The control lattice is stored with one extra ring of control points on every
side, so border pixels receive their full 4x4 support (I_Phi = {-1, ..., n+1}
per axis; see notation_guide.md 1.4). The ring holds free parameters like every
other control point -- nothing is pinned to zero -- so a constant lattice is a
pure translation and costs exactly zero bending energy.

Correctness checks: test_ffd.py
"""

from __future__ import annotations

import numpy as np

RING = 1
"""Control points outside the domain, per side.

A point in cell j is built from the anchors j-1 .. j+2, so a border cell reaches
one anchor beyond the domain and the control point index set is
I_Phi = {-1, ..., n+1} per axis. With RING = 1 the array holds exactly those
n+3 anchors; entry [RING + iy, RING + ix] is the control point at anchor
(ix, iy). There is no spare cell and none is pinned to zero.
"""


def cubic_bspline_weights(t: np.ndarray) -> np.ndarray:
    """Uniform cubic B-spline basis at fractional positions t.

    Returns an array shaped (4, ...) matching t. The four weights sum to 1 for
    every t, which is the property that lets FFD represent a rigid translation
    exactly rather than approximately.
    """
    t = np.asarray(t, dtype=np.float64)
    t2 = t * t
    t3 = t2 * t
    return np.stack([
        (1 - t) ** 3 / 6.0,
        (3 * t3 - 6 * t2 + 4) / 6.0,
        (-3 * t3 + 3 * t2 + 3 * t + 1) / 6.0,
        t3 / 6.0,
    ], axis=0)


def new_lattice(n: int) -> np.ndarray:
    """A zero-displacement control lattice for a domain of n x n cells.

    Shape is (n + 1 + 2*RING, n + 1 + 2*RING, 2) = (n+3, n+3, 2): the n+1
    interior control points (the cell corners) plus one ring anchor per side --
    exactly I_Phi. Every entry is a free parameter.
    """
    size = n + 1 + 2 * RING
    return np.zeros((size, size, 2))


def displacement_field(lattice: np.ndarray, shape: tuple[int, int]) -> np.ndarray:
    """Control lattice -> dense displacement field.

    lattice : (n+3, n+3, 2) displacements in pixels, indexed by anchor: entry
              [RING + iy, RING + ix] is the control point at anchor (ix, iy).
    shape   : (h, w) of the target image.

    Returns (h, w, 2).

    The basis is evaluated once per distinct fractional offset per axis -- only
    `n` of them, since cells are equal width -- and the lattice is then gathered.
    Doing it per pixel instead is what makes the naive version unusable
    interactively: measured against the course's own ffd_backward.py (400x400
    image, 20x20 lattice) the per-pixel loop takes 23.3 s against 0.31 s for this
    module end to end, a 75x difference. See the project README.
    """
    h, w = shape
    n = lattice.shape[0] - 1 - 2 * RING        # cells per axis
    lx, ly = w / n, h / n

    xs = np.arange(w) / lx
    ys = np.arange(h) / ly
    cx = np.floor(xs).astype(np.int64)
    cy = np.floor(ys).astype(np.int64)
    bx = cubic_bspline_weights(xs - cx)          # (4, w)
    by = cubic_bspline_weights(ys - cy)          # (4, h)
    cx = cx - 1 + RING         # cell index -> anchor index -> array index
    cy = cy - 1 + RING

    disp = np.zeros((h, w, 2))
    for l in range(4):
        for k in range(4):
            wgt = by[k][:, None] * bx[l][None, :]        # (h, w) outer product
            disp += wgt[..., None] * lattice[np.ix_(cy + k, cx + l)]
    return disp


def warp(image: np.ndarray, disp: np.ndarray) -> np.ndarray:
    """Backward-resample `image` at (x + dx, y + dy), bilinear.

    `disp` is added to the source coordinate, so a positive dx samples from the
    right and shifts the image LEFT. (Consistent with ffd_backward.py.)
    """
    h, w = image.shape
    yy, xx = np.meshgrid(np.arange(h), np.arange(w), indexing="ij")
    sx = xx + disp[..., 0]
    sy = yy + disp[..., 1]

    x0 = np.floor(sx).astype(np.int64)
    y0 = np.floor(sy).astype(np.int64)
    fx = sx - x0
    fy = sy - y0
    x0c = np.clip(x0, 0, w - 1); x1c = np.clip(x0 + 1, 0, w - 1)
    y0c = np.clip(y0, 0, h - 1); y1c = np.clip(y0 + 1, 0, h - 1)

    return (image[y0c, x0c] * (1 - fx) * (1 - fy) +
            image[y0c, x1c] * fx * (1 - fy) +
            image[y1c, x0c] * (1 - fx) * fy +
            image[y1c, x1c] * fx * fy)


def ssd(fixed: np.ndarray, warped: np.ndarray) -> float:
    """Sum of squared differences, normalised by the number of pixels."""
    d = fixed - warped
    return float((d * d).mean())


def bending_energy(lattice: np.ndarray) -> float:
    """Bending energy of the lattice: summed squared second differences.

    Penalises curvature, not magnitude: a pure translation -- the same
    displacement at every control point, ring included -- costs exactly zero.
    This is the regulariser the assignment asks to define and compute.

    Evaluated over all of I_Phi. The ring is a free parameter, not padding, so
    there is nothing to slice away; a constant lattice is constant everywhere and
    therefore genuinely costs zero.
    """
    total = 0.0
    for axis in (0, 1):
        total += float((np.diff(lattice, n=2, axis=axis) ** 2).sum())
    return total


def jacobian(disp: np.ndarray) -> np.ndarray:
    """Per-pixel Jacobian determinant of the backward map.

        J = (1 + du_x/dx)(1 + du_y/dy) - (du_x/dy)(du_y/dx)

    J > 0 everywhere implies the mapping is locally one-to-one (inverse function
    theorem); the converse does not hold, because a locally injective map may
    still be degenerate at isolated points. J <= 0 at a point means the
    deformation folded there.
    """
    dydy = np.gradient(disp[..., 1], axis=0)
    dxdx = np.gradient(disp[..., 0], axis=1)
    dydx = np.gradient(disp[..., 1], axis=1)
    dxdy = np.gradient(disp[..., 0], axis=0)
    return (1 + dxdx) * (1 + dydy) - dxdy * dydx


def folding_ratio(disp: np.ndarray) -> float:
    """Fraction of pixels with non-positive Jacobian (i.e. folded).

    This is what the 2000 (injectivity) and 2006 (diffeomorphic) papers are
    about. Worth stating when presenting: a deformation can look visibly bent and
    still be perfectly valid. Measured on a 6x6 lattice over a 128x128 image
    (one cell = 21.3 px), a checkerboard displacement stays unfolded at 1.0 cell
    and only starts folding at about 1.5 cells. "Smooth" does not imply "valid".
    """
    return float((jacobian(disp) <= 0).mean())
