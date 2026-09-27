"""Free-form deformation (FFD) registration kernel.

This module IS the code the talk explains and demonstrates. It is deliberately
numpy-only, because FFD's machinery -- the cubic B-spline basis, the control
lattice, the dense displacement field, the similarity metric, the bending-energy
regulariser, the Jacobian -- needs no medical-imaging library at all. SimpleITK
enters only when reading and writing real volumes, which is a separate demo.

Convention (matching materials/notes/homework/FFD/ffd_backward.py, i.e. this
course's own convention): BACKWARD mapping. For each target pixel we work out
where to sample in the source image.

The control lattice is stored with PAD extra cells on every side, so border
pixels receive their full 4x4 support. Without that padding the border is
under-constrained -- the straight index arithmetic runs off the lattice and
those pixels silently get zero displacement.

Correctness checks: test_ffd.py
"""

from __future__ import annotations

import numpy as np

PAD = 2
"""Lattice padding in cells. 2 is enough for a 4-tap cubic kernel."""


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
    """A zero-displacement n x n control lattice, padding included."""
    return np.zeros((n + 2 * PAD, n + 2 * PAD, 2))


def displacement_field(lattice: np.ndarray, shape: tuple[int, int]) -> np.ndarray:
    """Control lattice -> dense displacement field.

    lattice : (n + 2*PAD, n + 2*PAD, 2) displacements in pixels; the interior
              [PAD:-PAD, PAD:-PAD] holds the user-visible control points.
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
    n = lattice.shape[0] - 2 * PAD
    lx, ly = w / n, h / n

    xs = np.arange(w) / lx
    ys = np.arange(h) / ly
    cx = np.floor(xs).astype(np.int64)
    cy = np.floor(ys).astype(np.int64)
    bx = cubic_bspline_weights(xs - cx)          # (4, w)
    by = cubic_bspline_weights(ys - cy)          # (4, h)
    cx = cx - 1 + PAD
    cy = cy - 1 + PAD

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


def interior(lattice: np.ndarray) -> np.ndarray:
    """The user-visible control points, i.e. the lattice without its padding.

    Functions that measure a property OF THE DEFORMATION must use this. The
    padding cells are an indexing device, not something the user manipulates, and
    new_lattice() leaves them at zero -- so including them in a finite difference
    invents a cliff at the border. A constant displacement over the interior is a
    pure translation and must cost nothing; measured over the padded array it
    instead reported a large bending energy. This helper is what makes that come
    out right.
    """
    return lattice if lattice.shape[0] <= 2 * PAD else lattice[PAD:-PAD, PAD:-PAD]


def bending_energy(lattice: np.ndarray) -> float:
    """Bending energy of the lattice: summed squared second differences.

    Penalises curvature, not magnitude: a pure translation costs exactly zero.
    This is the regulariser the assignment asks to define and compute.

    Evaluated over the interior control points only -- see `interior`.
    """
    lat = interior(lattice)
    total = 0.0
    for axis in (0, 1):
        total += float((np.diff(lat, n=2, axis=axis) ** 2).sum())
    return total


def jacobian(disp: np.ndarray) -> np.ndarray:
    """Per-pixel Jacobian determinant of the backward map.

        J = (1 + du_x/dx)(1 + du_y/dy) - (du_x/dy)(du_y/dx)

    J > 0 everywhere <=> the mapping is locally one-to-one. J <= 0 means the
    deformation folded onto itself.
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
