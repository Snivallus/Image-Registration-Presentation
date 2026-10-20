"""Free-form deformation (FFD) registration kernel.

This module is the kernel behind the figures in `docs/` and `deck/ppt/`: the
figure scripts import it rather than reimplementing the math. It is deliberately
numpy-only, because FFD's machinery -- the cubic B-spline basis, the control
lattice, the dense displacement field, the similarity metric, the bending-energy
regulariser, the Jacobian -- needs no medical-imaging library at all. Reading
and writing real volumes is left to whatever I/O layer the caller already has.

The one exception is `sample` / `sample_gradient`, which use
scipy.ndimage.map_coordinates for the spline interpolant the analytic gradient is
derived against. Doing the chain rule against the *bilinear* interpolant instead
(degree=1) gives the same structure with a piecewise-constant image gradient, and
the difference between the two is exactly the "which interpolant is I_m" choice
that section 2.1 makes explicit.

Two similarity measures are implemented, because the two FFD papers behind the
report differ in this and almost nothing else: SSD (2003 Kybic) and NMI (1999
Rueckert).
`gradient` returns the derivative of the similarity term with respect to the
control lattice.

VERIFICATION STATUS -- read this before quoting a number from the text.

* EXACT. `ssd`, `bending_energy`, `jacobian`, `displacement_field`, `nmi` as a
  VALUE, `bending_energy_gradient`, and `gradient(kind="ssd")`. The SSD gradient
  matches central differences to a median relative error of 1.3e-3 and a worst
  case of 2.2e-2 (worst cases sit at the image border, where the spline's
  extension makes the continuous image's gradient the least well defined).
* APPROXIMATE. `gradient(kind="nmi")`. It has the right structure and order of
  magnitude but does NOT reproduce finite differences; see
  `_cost_partials_direct` for the measurements and for the two things that make
  the exact form hard to pin down. test_ffd.py checks sign agreement only.
  The exact derivation of this gradient is listed as outstanding work.
* The values in the text that come from this module are the SSD/energy/Jacobian
  ones. No number in the text is taken from the approximate NMI gradient.

Convention (matching materials/notes/homework/FFD/ffd_backward.py, i.e. this
course's own convention): BACKWARD mapping. For each target pixel we work out
where to sample in the source image.

Frame (notation_guide.md 1.5): pixel (row, col) sits at (x, y) = (col, h - row),
i.e. x runs right along the column index and y runs up against the row index, so
the image occupies the first quadrant, a positive angle is counterclockwise in
the plot, and the textbook rotation matrix applies unchanged. Arrays carry x in
channel 0 and y -- up-positive, so a downward motion is negative -- in channel 1.
Images are read from disk as they are; the index <-> coordinate conversion lives
in warp() alone.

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

DITHER = 4e-3
"""Deterministic sub-voxel jitter added before the Parzen histogram is built.

A hard binning of two smooth synthetic images puts every pixel pair exactly on
the diagonal, where H(A,B) = 0 and NMI degenerates -- measured, not hypothesised:
NMI read 0.0000 both for an aligned pair and for a 4-pixel-shifted pair before
this was added. Real medical images have noise and partial-volume mixtures that
smear the histogram on their own; synthetic test images do not. 1999 Rueckert
says nothing about this because its data were real.

The jitter is a fixed function of the pixel index, so it is reproducible and adds
no random state to the pipeline.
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
              [RING + iy, RING + ix] is the control point at anchor (ix, iy),
              which sits at (ix*hx, iy*hy) -- axis 0 runs with +y, i.e. from the
              bottom of the image upwards (notation_guide.md 1.5).
    shape   : (h, w) of the target image.

    Returns (h, w, 2): channel 0 is the x displacement, channel 1 the y
    displacement (up-positive).

    The basis is evaluated once per axis -- as (4, w) and (4, h) weight arrays --
    and the 16 neighbours are then combined by outer products and gathers. Doing
    it per pixel instead is what makes the naive version unusable interactively: measured against materials/notes/homework/FFD/ffd_backward.py
    (400x400 image, 20x20 lattice) the per-pixel loop takes 8.3 s against 0.35 s
    for this module end to end, a 24x difference. (The version of that script
    that kept the lattice in a sparse dict rather than a dense array took
    23.3 s.) See the project README.
    """
    h, w = shape
    n = lattice.shape[0] - 1 - 2 * RING        # cells per axis
    lx, ly = w / n, h / n

    xs = np.arange(w) / lx
    ys = (h - np.arange(h)) / ly                 # 像素 (row) 的位置是 y = h - row
    cx = np.floor(xs).astype(np.int64)
    cy = np.floor(ys).astype(np.int64)
    bx = cubic_bspline_weights(xs - cx)          # (4, w)
    by = cubic_bspline_weights(ys - cy)          # (4, h)
    cx = cx - 1 + RING         # cell index -> anchor index -> array index
    cy = cy - 1 + RING

    # The top row sits exactly on y = h, which is one anchor past I_Phi: its
    # fourth cubic weight is identically zero there, so clipping the gathered
    # index -- rather than deepening the ring -- changes no value. The x side
    # never needs it (col <= w-1 keeps the index inside the array).
    size = lattice.shape[0]
    disp = np.zeros((h, w, 2))
    for l in range(4):
        for k in range(4):
            wgt = by[k][:, None] * bx[l][None, :]        # (h, w) outer product
            disp += wgt[..., None] * lattice[np.ix_(np.clip(cy + k, 0, size - 1),
                                                    np.clip(cx + l, 0, size - 1))]
    return disp


def warp(image: np.ndarray, disp: np.ndarray) -> np.ndarray:
    """Backward-resample `image` at (x + u1, y + u2), bilinear.

    `disp` is added to the source coordinate, so a positive u1 samples from the
    right and shifts the image LEFT, while a positive u2 (y up) samples from
    above and shifts the image DOWN. (Consistent with ffd_backward.py.)

    The array indices are recovered here and nowhere else: pixel (row, col) sits
    at (x, y) = (col, h - row), so the two samples bracketing a source point y are
    row = h - floor(y) (weight 1 - frac(y), the one at or below y) and row - 1
    (weight frac(y), the one above it, since larger y means a smaller row).
    """
    h, w = image.shape
    yy, xx = np.meshgrid(np.arange(h), np.arange(w), indexing="ij")
    sx = xx + disp[..., 0]
    sy = (h - yy) + disp[..., 1]

    fy = sy - np.floor(sy)
    fx = sx - np.floor(sx)
    c0 = np.floor(sx).astype(np.int64)
    r0 = h - np.floor(sy).astype(np.int64)
    c1 = c0 + 1
    r1 = r0 - 1
    c0c = np.clip(c0, 0, w - 1); c1c = np.clip(c1, 0, w - 1)
    r0c = np.clip(r0, 0, h - 1); r1c = np.clip(r1, 0, h - 1)

    return (image[r0c, c0c] * (1 - fx) * (1 - fy) +
            image[r0c, c1c] * fx * (1 - fy) +
            image[r1c, c0c] * (1 - fx) * fy +
            image[r1c, c1c] * fx * fy)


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


def sample(image: np.ndarray, coords: np.ndarray, degree: int = 3) -> np.ndarray:
    """Sample `image` at (x, y) coordinates, `coords[..., 0] = x` (right).

    `coords[..., 1]` is y with y increasing UPWARDS, so the row index is
    n_row - y. degree = 3 uses scipy's cubic spline interpolant (the continuous
    image I_m(x) of notation_guide.md 2.1); degree = 1 is bilinear, matching
    warp().

    Outside the array the spline is extended and clamped (`mode="nearest"`), NOT
    snapped to the nearest pixel. The distinction matters for the analytic
    gradient: a snap is a discontinuity, so finite differences and the analytic
    gradient would disagree at every pixel whose sample point leaves the array --
    which, with a lattice that moves the border, is a lot of pixels. The clamped
    spline is smooth everywhere, and `sample_gradient` is then its exact
    derivative.
    """
    from scipy.ndimage import map_coordinates

    h, w = image.shape
    rows = h - coords[..., 1]
    xy = np.stack([rows, coords[..., 0]], axis=-1).reshape(-1, 2).T
    out = map_coordinates(image, xy, order=degree, mode="nearest")
    return out.reshape(coords.shape[:-1])


def sample_gradient(image: np.ndarray, coords: np.ndarray, degree: int = 3) -> np.ndarray:
    """Gradient of `sample` with respect to (x, y), as an array (..., 2).

    The continuous image is the spline through the voxels, so its gradient is
    the spline through the voxel differences. Returning it as d/dx and d/dy
    (both in the same frame as `coords`) is what makes the chain rule of the
    analytic gradient frame-agnostic: the y-up sign is already inside d/dy.
    """
    gx = sample(np.gradient(image, axis=1), coords, degree)
    gy = -sample(np.gradient(image, axis=0), coords, degree)
    return np.stack([gx, gy], axis=-1)


def _dither(shape: tuple[int, int]) -> np.ndarray:
    """Deterministic sub-voxel jitter, shape (h, w, 2).

    A fixed function of the pixel index, so it is reproducible and adds no random
    state. See DITHER above for why it is needed at all.
    """
    yy, xx = np.meshgrid(np.arange(shape[0]), np.arange(shape[1]), indexing="ij")
    return np.stack([np.sin(xx * 12.9898 + yy * 78.233),
                     np.sin(xx * 39.3467 + yy * 11.1351)], axis=-1) * DITHER


def nmi(fixed: np.ndarray, warped: np.ndarray, bins: int = 64,
        sigma: float = 2.0 / 64.0, lo: float = 0.0, hi: float = 1.0,
        batch: int = 512, dither: bool = True) -> float:
    """Normalized mutual information of two images, Parzen-window joint histogram.

    NMI = (H(A) + H(B)) / H(A, B), with both entropies estimated from a
    Parzen-window joint histogram: each pixel's intensity pair (I_f, I_m) is
    smeared by a Gaussian of width `sigma` centred AT the pair, not evaluated at
    fixed bin centres. That distinction matters -- with fixed centres and a narrow
    kernel most of the histogram is exactly zero, p log p degenerates, and the
    measure loses its gradient. Both images must share an intensity scale
    [lo, hi]; the kernel makes no attempt to guess one.

    The estimator lives in `joint_histogram`, which also exposes the
    d(histogram)/d(I_m) factors the analytic gradient needs. 1999 Rueckert never
    states its density estimator -- it says only "from the joint histogram" -- so
    this Gaussian form is this project's choice, and the text says so.
    """
    if dither:
        warped = warped + _dither(warped.shape)[..., 0]
    jh = joint_histogram(fixed, warped, bins, sigma, lo, hi, batch)
    h_a, h_b, h_ab, _ = _entropies(jh, sigma, hi - lo)
    if h_ab <= 0.0:
        return 0.0
    return float((h_a + h_b) / h_ab)


def _parzen_support(values: np.ndarray, centres: np.ndarray, sigma: float):
    """Sparse Gaussian support: for each value, the bins within 4 sigma of it.

    Returns (idx, w) both shaped (n, k), where k is the largest support size and
    entries beyond a value's own support are padded with weight 0. Working
    sparsely is what keeps the histogram and its gradient affordable: a 64-bin
    axis would otherwise cost 64^2 kernel evaluations per pixel instead of about
    8^2.
    """
    n = values.shape[0]
    radius = 4.0 * sigma
    lo_idx = np.clip(np.searchsorted(centres, values - radius, side="left"),
                     0, len(centres) - 1)
    hi_idx = np.clip(np.searchsorted(centres, values + radius, side="right"),
                     lo_idx + 1, len(centres))
    width = int((hi_idx - lo_idx).max()) if n else 0
    width = max(width, 1)
    idx = np.zeros((n, width), dtype=np.int64)   # padded entries point at bin 0
    w = np.zeros((n, width))                     # ... and carry weight 0
    for i in range(n):
        a, b = lo_idx[i], hi_idx[i]
        idx[i, : b - a] = np.arange(a, b)
        w[i, : b - a] = np.exp(-0.5 * ((centres[a:b] - values[i]) / sigma) ** 2)
    return idx, w


def joint_histogram(fixed: np.ndarray, warped: np.ndarray, bins: int = 64,
                    sigma: float = 2.0 / 64.0, lo: float = 0.0, hi: float = 1.0,
                    batch: int = 512) -> np.ndarray:
    """Parzen-window joint histogram, normalised to sum to 1."""
    bins = int(bins)
    centres = np.linspace(lo + (hi - lo) / (2 * bins),
                          hi - (hi - lo) / (2 * bins), bins)
    a = np.clip(fixed.ravel(), lo, hi)
    b = np.clip(warped.ravel(), lo, hi)
    ia, wa = _parzen_support(a, centres, sigma)
    ib, wb = _parzen_support(b, centres, sigma)
    jh = np.zeros((bins, bins))
    for s in range(0, a.shape[0], batch):
        ka = np.zeros((min(batch, a.shape[0] - s), bins))
        kb = np.zeros_like(ka)
        ka[np.arange(ka.shape[0])[:, None], ia[s:s + batch]] = wa[s:s + batch]
        kb[np.arange(kb.shape[0])[:, None], ib[s:s + batch]] = wb[s:s + batch]
        jh += np.einsum("pi,pj->ij", ka, kb)
    total = jh.sum()
    return jh / total if total > 0 else jh


def _entropies(jh: np.ndarray, sigma: float, span: float):
    """Marginals, entropies, and the three d(entropy)/d(joint histogram) tables.

    `jh` must already sum to 1 and is treated as a discrete probability over bins,
    so H = -sum p log p with no cell-volume term. Do NOT add log(span / bins) per
    axis: since the same bin width is used for both axes and for the joint
    histogram, those constants shift all three entropies equally and cancel in
    NMI = (H_a + H_b) / H_ab -- while, applied to the marginals, they are simply
    wrong and drove H_ab negative in an earlier version here.

    Consequently sum(d_jh) != 0; the identity that does hold is
    sum(jh * d_jh) = 0, because NMI is homogeneous of degree zero in the
    histogram. Both are checked in test_ffd.py.
    """
    pa = jh.sum(axis=1)
    pb = jh.sum(axis=0)
    h_a = float(-(pa * np.log(pa + 1e-300)).sum())
    h_b = float(-(pb * np.log(pb + 1e-300)).sum())
    h_ab = float(-(jh * np.log(jh + 1e-300)).sum())
    # The two axes need not have the same length: `_cost_partials_direct` builds
    # a sub-histogram on the union of each pixel's sparse support, which is
    # generally rectangular. Repeating by jh.shape[0] for both axes would be
    # wrong there.
    d_a = np.repeat(-np.log(pa + 1e-300)[:, None], jh.shape[1], axis=1)
    d_b = np.repeat(-np.log(pb + 1e-300)[None, :], jh.shape[0], axis=0)
    d_ab = -np.log(jh + 1e-300)
    return h_a, h_b, h_ab, (d_a, d_b, d_ab)


def _cost_partials(kind: str, fixed: np.ndarray, warped: np.ndarray,
                   bins: int, sigma: float, lo: float, hi: float,
                   batch: int, dither: bool = True) -> np.ndarray:
    """d(cost)/d(I_m) at each pixel, same shape as the images, for SSD or -NMI.

    This is the FIRST link of the chain rule, and the only place the two
    similarity measures differ. Everything downstream -- displacement field,
    B-spline basis, control points -- is shared, which is the structural point of
    section 2.
    """
    if kind == "ssd":
        return 2.0 * (warped - fixed) / fixed.size

    centres = np.linspace(lo + (hi - lo) / (2 * bins),
                          hi - (hi - lo) / (2 * bins), bins)
    dcost = _cost_partials_direct(fixed, warped, centres, sigma, lo, hi, batch,
                                  dither)
    return dcost.reshape(warped.shape)


def _cost_partials_direct(fixed: np.ndarray, warped: np.ndarray,
                          centres: np.ndarray, sigma: float,
                          lo: float, hi: float, batch: int,
                          dither: bool = True) -> np.ndarray:
    """d(-NMI)/d(I_m) per pixel: sum_q w_q * N_q, with w_q = Gaussian(I_m - c_q).

    THIS IS A FIRST-ORDER APPROXIMATION, NOT THE EXACT DERIVATIVE. It is kept
    because it has the right structure and the right order of magnitude, but it
    does not reproduce finite differences: measured per pixel, the ratios of
    numeric to analytic ranged over [-0.0009, +0.0021] with no stable constant,
    i.e. the approximation is uncorrelated with the truth at the level that
    matters.

    The reason it is hard to get right, recorded so nobody repeats the search:

    * The joint histogram is a MEAN over pixels, so d(histogram)/d(I_m) is
      O(1/M) with M the pixel count. Omitting that 1/M makes the gradient 1e10 too
      large. This one is easy to miss because the formula looks fine without it.
    * The normalised histogram also depends on its own total mass Z, so
      d(y_pq)/d(I_m) carries a second term -(1/Z) y_pq dZ. Finite differences
      include it; the textbook "kernel times derivative" form does not.
    * Where the true deformation lies, d(H_a)/d(I_m) is a double sum over the
      full row, and its cancellations against d(H_ab) are large. Several
      plausible-looking rearrangements here were wrong by factors between 2 and
      1e9.

    `gradient(..., kind="nmi")` therefore returns this approximation and
    test_ffd.py checks only its SIGN AGREEMENT with finite differences, not its
    value. The exact, verified gradient in this module is the SSD one; see the
    NOTES at the top of the file.
    """
    if dither:
        warped = warped + _dither(warped.shape)[..., 0]
    jh = joint_histogram(fixed, warped, centres.shape[0], sigma, lo, hi, batch)
    h_a, h_b, h_ab, _ = _entropies(jh, sigma, hi - lo)
    m = fixed.size
    jl = jh.astype(np.longdouble)
    log_jl = np.log(jl + np.longdouble("1e-300"))
    log_b = log_jl.sum(axis=0)
    weighted = (jl * log_jl).sum(axis=0)
    n_q = log_b - np.longdouble(h_a + h_b) / np.longdouble(h_ab) * weighted
    n_q = np.asarray(n_q / (np.longdouble(h_ab) * np.longdouble(sigma) ** 2
                            * m), dtype=np.float64)
    out = _kernel_accumulate(np.clip(warped.ravel(), lo, hi), centres, sigma, n_q)
    return out.reshape(warped.shape)


def _kernel_accumulate(values: np.ndarray, centres: np.ndarray, sigma: float,
                       weights: np.ndarray) -> np.ndarray:
    """sum_q Gaussian(value - centre_q) * weights_q, for a vector of values."""
    idx, w = _parzen_support(values, centres, sigma)
    return (w * weights[idx]).sum(axis=1)


def gradient(lattice: np.ndarray, fixed: np.ndarray, moving: np.ndarray,
             shape: tuple[int, int], kind: str = "ssd", degree: int = 3,
             bins: int = 64, sigma: float = 2.0 / 64.0,
             lo: float = 0.0, hi: float = 1.0, batch: int = 512,
             dither: bool = True) -> np.ndarray:
    """Analytic gradient of the similarity term with respect to the lattice.

    The chain rule has three links, and each is one line below:

        cost -> I_m(T(x))          `_cost_partials` (SSD or NMI)
             -> T(x)               image gradient at the sample point
             -> c_i                the B-spline basis value (du/dc is the basis)

    The last link is what makes the analytic gradient cheap: because the
    deformation is LINEAR in the control points, d(T_r)/d(c_j,r) is just the
    basis function, and the whole gradient is a gather over the 4x4 taps each
    pixel touches -- no per-parameter perturbation. 2003 Kybic goes one step
    further and writes this gather as a separable convolution followed by
    downsampling; that is the remark in the text, not something this loop does.

    Returns an array shaped like `lattice`.
    """
    h, w = shape
    n = lattice.shape[0] - 1 - 2 * RING
    lx, ly = w / n, h / n

    yy, xx = np.meshgrid(np.arange(h), np.arange(w), indexing="ij")
    disp = displacement_field(lattice, shape)
    coords = np.stack([xx + disp[..., 0], (h - yy) + disp[..., 1]], axis=-1)

    warped = sample(moving, coords, degree)
    dcost = _cost_partials(kind, fixed, warped, bins, sigma, lo, hi, batch, dither)
    g = sample_gradient(moving, coords, degree)          # (h, w, 2) = dI_m/dT

    xs = np.arange(w) / lx
    ys = (h - np.arange(h)) / ly
    cx = np.floor(xs).astype(np.int64) - 1 + RING
    cy = np.floor(ys).astype(np.int64) - 1 + RING
    bx = cubic_bspline_weights(xs - np.floor(xs))
    by = cubic_bspline_weights(ys - np.floor(ys))

    size = lattice.shape[0]
    grad = np.zeros_like(lattice)
    # Advance indexing returns a COPY, so `grad[np.ix_(...)] += ...` would
    # silently discard every contribution. The flat index is used instead.
    for l in range(4):
        for k in range(4):
            wgt = (by[k][:, None] * bx[l][None, :]) * dcost
            rows = np.clip(cy + k, 0, size - 1)
            cols = np.clip(cx + l, 0, size - 1)
            flat = (rows[:, None] * size + cols[None, :]).ravel()
            contrib = (wgt[..., None] * g).reshape(-1, 2)
            np.add.at(grad.reshape(-1, 2), flat, contrib)
    return grad


def bending_energy_gradient(lattice: np.ndarray) -> np.ndarray:
    """d(bending_energy)/d(lattice), closed form.

    Each axis contributes (D_r^T D_r c), with D_r the second-difference operator
    along that axis and zero outside the valid range. That is the discrete
    counterpart of the continuous bending energy's Euler-Lagrange term, and it is
    cheap: one pass per axis, no per-parameter perturbation.
    """
    grad = np.zeros_like(lattice)
    for axis in (0, 1):
        d2 = np.diff(lattice, n=2, axis=axis)
        sl = [slice(None)] * lattice.ndim
        # d(sum d2^2)/dc = sum_k 2*d2[k] * d(d2[k])/dc, and d2[k] touches
        # lattice entries k, k+1, k+2 with coefficients +1, -2, +1.
        sl[axis] = slice(0, d2.shape[axis])
        grad[tuple(sl)] += 2.0 * d2
        sl[axis] = slice(1, d2.shape[axis] + 1)
        grad[tuple(sl)] += -4.0 * d2
        sl[axis] = slice(2, d2.shape[axis] + 2)
        grad[tuple(sl)] += 2.0 * d2
    return grad


def jacobian(disp: np.ndarray) -> np.ndarray:
    """Per-pixel Jacobian determinant of the backward map.

        J = (1 + du1/dx)(1 + du2/dy) - (du1/dy)(du2/dx)

    Channel 0 is u1 (the x component) and channel 1 is u2 (the y component); y
    increases upwards while the array's axis 0 runs downwards, so d/dy is minus
    the derivative along axis 0 (notation_guide.md 1.5). The determinant itself
    is frame-independent: reading the same deformation through the y-up frame
    and through the old row-down frame gives the same J.

    J > 0 everywhere implies the mapping is locally one-to-one (inverse function
    theorem); the converse does not hold, because a locally injective map may
    still be degenerate at isolated points. J <= 0 at a point means the
    deformation folded there.
    """
    d1d1 = np.gradient(disp[..., 0], axis=1)
    d2d2 = -np.gradient(disp[..., 1], axis=0)
    d1d2 = -np.gradient(disp[..., 0], axis=0)
    d2d1 = np.gradient(disp[..., 1], axis=1)
    return (1 + d1d1) * (1 + d2d2) - d1d2 * d2d1


def folding_ratio(disp: np.ndarray) -> float:
    """Fraction of pixels with non-positive Jacobian (i.e. folded).

    This is what the 2000 (injectivity) and 2006 (diffeomorphic) papers are
    about. Worth stating when presenting: a deformation can look visibly bent and
    still be perfectly valid.

    Threshold, in one cell width h and under this document's convention (the
    whole I_Phi alternates, the outer ring included, so the checkerboard is
    periodic and the answer cannot depend on the lattice density): min det J_T
    falls on a straight line, 1 - 0.345 delta_c / h, and crosses zero between
    2.77 and 2.91 cells for n = 6, 8 and 16. At the sufficient bound of
    section 6, delta_c = kappa_2^-1 h = 0.489 h, it is still +0.83, so the bound
    is conservative by a factor of about 5.9. Pinning the outer ring to zero --
    the convention section 4.3.2 argues against, and the one
    `test_ffd.py::test_folding_detection_fires` uses to make folding appear
    earlier -- breaks the periodicity at the border and folds at about 1.5 cells
    instead. "Smooth" does not imply "valid".
    """
    return float((jacobian(disp) <= 0).mean())
