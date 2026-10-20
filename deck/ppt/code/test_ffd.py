"""Correctness checks for ffd_registration.py.

Run:  uv run python deck/ppt/code/test_ffd.py   (from the repository root)

These are assertions, not a pretty report: the point is that a regression fails
loudly. The folding case in particular was previously never exercised -- every
input in the old self-test returned an un-folded result, so the detection path
was dead as far as testing went.

The warp timings that used to live here have moved to the project README: they
are a one-off measurement of the machine, not a property of the code.
"""

from __future__ import annotations

import sys

import numpy as np

from ffd_registration import (
    RING,
    bending_energy,
    bending_energy_gradient,
    cubic_bspline_weights,
    displacement_field,
    folding_ratio,
    gradient,
    jacobian,
    new_lattice,
    nmi,
    sample,
    ssd,
    warp,
)

failures: list[str] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    print(f"  {'PASS' if ok else 'FAIL'}  {name}{('  ' + detail) if detail else ''}")
    if not ok:
        failures.append(name)


# ---------------------------------------------------------------- basis

def test_basis_partition_of_unity():
    """The four cubic B-spline weights must sum to 1 everywhere.

    This is what makes FFD able to represent a pure translation exactly: if the
    weights did not sum to 1, a constant displacement field would not come out
    constant.
    """
    t = np.linspace(0, 1, 101)
    s = cubic_bspline_weights(t).sum(axis=0)
    check("basis sums to 1 over [0,1]", float(np.abs(s - 1).max()) < 1e-12,
          f"max|sum-1| = {np.abs(s - 1).max():.2e}")


def test_identity_lattice_gives_zero_field():
    """Zero displacements at every control point -> zero field everywhere."""
    lat = new_lattice(8)
    d = displacement_field(lat, (64, 64))
    check("identity lattice -> zero displacement", float(np.abs(d).max()) == 0.0)
    check("identity -> zero bending energy", bending_energy(lat) == 0.0)
    check("identity -> nothing folded", folding_ratio(d) == 0.0)
    check("identity -> jacobian is exactly 1",
          float(np.abs(jacobian(d) - 1).max()) < 1e-12)


def test_lattice_is_exactly_the_parameter_set():
    """new_lattice(n) must be I_Phi: n+3 anchors per axis, with nothing spare.

    A spare cell would have to be excluded from every finite difference, and a
    ring pinned to zero would make the border decay; notation_guide.md 1.4 rules
    out both. The interior -- the n+1 cell corners -- is the slice [RING:-RING].
    """
    lat = new_lattice(8)
    check("lattice shape is (n+3, n+3, 2)", lat.shape == (11, 11, 2), f"{lat.shape}")
    check("interior slice [RING:-RING] holds n+1 anchors",
          lat[RING:-RING, RING:-RING].shape == (9, 9, 2),
          f"{lat[RING:-RING, RING:-RING].shape}")


def test_single_control_point_is_local():
    """Moving one control point must not affect the far side of the image.

    The cubic basis has support of 4 cells, so a point 4+ cells away is untouched.
    """
    size, n = 128, 8
    lat = new_lattice(n)
    lat[RING + 4, RING + 4] = [5.0, 0.0]
    d = displacement_field(lat, (size, size))
    cell = size / n

    moved = float(np.abs(d[..., 0]).max())
    # far corner, well beyond the 4-cell support
    far = float(np.abs(d[: int(cell), : int(cell), 0]).max())
    check("moved control point produces displacement", moved > 0.5, f"max = {moved:.3f}")
    check("influence is local (far corner untouched)", far == 0.0, f"far = {far:.3e}")


def test_constant_lattice_is_exact_at_the_border():
    """A constant lattice must give that constant at EVERY pixel, border included.

    This is the identity the whole parameterisation rests on -- zero parameters
    must mean the identity, everywhere -- and the border is where it can quietly
    break. The last row sits at y = h exactly, one cell edge past the last cell, so
    its weights have to be read off cell n - 1 at t = 1 rather than off a phantom
    cell n at t = 0. Both readings describe the same spline and both are correct
    *provided* the four taps still land inside the lattice, which is the property
    under test here: partition of unity plus in-range taps.

    The lattice has to be uniform over the ring as well, or the ring's being a
    free parameter would show up here as a genuine boundary falloff and the test
    would be measuring the wrong thing.
    """
    size, n = 128, 8
    lat = new_lattice(n)
    lat[:] = [5.0, -3.0]
    d = displacement_field(lat, (size, size))
    err = float(np.abs(d[..., 0] - 5.0).max())
    err_y = float(np.abs(d[..., 1] + 3.0).max())
    check("uniform lattice -> u1 == 5.0 at every pixel", err < 1e-9,
          f"max|u1 - 5| = {err:.2e}")
    check("uniform lattice -> u2 == -3.0 at every pixel", err_y < 1e-9,
          f"max|u2 + 3| = {err_y:.2e}")
    # Name the offending edges explicitly, so a regression says where to look.
    check("top row of a uniform lattice is not a stripe",
          float(np.abs(d[0, :, 0] - 5.0).max()) < 1e-9,
          f"row 0 max|u1 - 5| = {np.abs(d[0, :, 0] - 5.0).max():.2e}")
    check("last column of a uniform lattice is not a stripe",
          float(np.abs(d[:, -1, 0] - 5.0).max()) < 1e-9,
          f"col -1 max|u1 - 5| = {np.abs(d[:, -1, 0] - 5.0).max():.2e}")


def test_outer_ring_anchor_is_read():
    """A displaced ring anchor must reach into the image.

    The ring is a free parameter, so its displacement is part of the deformation;
    discarding it anywhere is as wrong as pinning it to zero. Anchor (-1, 0) is
    the sharpest probe available: it sits at x = -h, so its support is x in
    [0, 2h) and the left border is the only place it reaches. At the bottom-left
    pixel the weight is B_0(1/h) * B_1(0), not B_0(0) * B_0(0) -- row h-1 sits at
    y = 1, so the y factor is B_0(1/h), while x = 0 sits exactly on cell 0's lower
    edge, where the ix = -1 anchor is weighted by B_1(0) = 2/3.
    """
    size, n = 128, 8
    lat = new_lattice(n)
    lat[RING - 1, RING, 1] = 100.0          # anchor (ix, iy) = (-1, 0)
    d = displacement_field(lat, (size, size))[..., 1]
    cell = size / n
    # The weight is the x weight times the y weight (tensor product). Both axes
    # index the anchor through `cell + l - 1`, so the anchor (ix, iy) = (-1, 0)
    # is tap l = 1, k = 0. Read off the helper's own vector instead of writing
    # closed forms by hand: at t = 0 it is [B_1, B_0, ...], because entry j
    # belongs to the anchor at cell corner j - 1, so bx[1] = B_1(0) = 2/3 is what
    # weights the ix = -1 anchor. Its y factor is by[0] = B_0(1/h), since the
    # bottom row sits at y = 1 and not at y = 0.
    bx = cubic_bspline_weights(np.array([0.0 / cell]))[:, 0]
    by = cubic_bspline_weights(np.array([1.0 / cell]))[:, 0]
    want = 100.0 * float(by[0] * bx[1])
    got = float(d[size - 1, 0])             # bottom-left pixel, i.e. (x, y) = (0, 1)
    check("ring anchor (-1, 0) moves the left border", abs(got - want) < 1e-9,
          f"u2[0, 1] = {got:.6f}, expected B_0(1/h)*B_1(0)*100 = {want:.6f}")
    check("its support stops at 2 cells",
          float(np.abs(d[:, int(2 * cell):]).max()) == 0.0,
          f"max beyond 2h = {np.abs(d[:, int(2 * cell):]).max():.2e}")


# ---------------------------------------------------------------- metrics

def test_ssd_zero_and_positive():
    img = np.random.default_rng(0).random((32, 32))
    check("ssd(x, x) == 0", ssd(img, img) == 0.0)
    check("ssd(x, x+1) > 0", ssd(img, img + 1.0) == 1.0, f"= {ssd(img, img + 1.0)}")


def test_bending_energy_ignores_translation():
    """Bending energy penalises curvature, not displacement magnitude.

    A pure translation is the same displacement at *every* control point, the
    ring included, because the ring is a free parameter (notation_guide.md 1.4).
    Only that costs zero. Filling the interior while leaving the ring at zero
    describes a boundary-decaying field, which really is curved -- a nonzero cost
    there is correct, not a bug.
    """
    lat = new_lattice(6)
    lat[:] = [7.0, -3.0]                           # constant over all of I_Phi
    check("constant lattice -> bending 0", bending_energy(lat) == 0.0,
          f"= {bending_energy(lat)}")

    pinned = new_lattice(6)
    pinned[RING:-RING, RING:-RING] = [7.0, -3.0]    # ring left at zero
    check("constant interior with a zero ring -> bending > 0",
          bending_energy(pinned) > 0.0, f"= {bending_energy(pinned):.1f}")

    curved = new_lattice(6)
    for j in range(6):
        curved[RING + 2, RING + j] = [0.0, (-1) ** j * 5.0]
    check("curved lattice -> bending > 0", bending_energy(curved) > 0,
          f"= {bending_energy(curved):.1f}")


# ---------------------------------------------------------------- folding

def test_folding_detection_fires():
    """Folding must be detected, and at the threshold theory predicts.

    Checkerboard displacement of increasing amplitude. A cubic B-spline's slope
    is bounded, so folding does not appear until control points move on the order
    of a lattice-cell width. Measured: still valid at 1.0 cell, folded by 1.5.

    This is the *ring-pinned* variant of the checkerboard -- only the inner n x n
    anchors alternate and the outer ring stays at zero -- which is deliberately a
    more sensitive probe than the text's: breaking the periodicity at the border
    folds at about 1.5 cells, whereas the document's convention (the whole I_Phi
    alternates; see section 4.3.2 and fig1_6_folding_bound.png) folds at 2.8-2.9.
    The test wants folding to appear early and be caught; the text wants the
    threshold that a real FFD would see.
    """
    size, n = 128, 6
    cell = size / n
    ratios = {}
    for amp_cells in (1.0, 1.5, 3.0):
        lat = new_lattice(n)
        amp = amp_cells * cell
        for i in range(n):
            for j in range(n):
                s = 1 if (i + j) % 2 == 0 else -1
                lat[RING + i, RING + j] = [s * amp, s * amp]
        d = displacement_field(lat, (size, size))
        ratios[amp_cells] = folding_ratio(d)

    check("1.0 cell: still a valid (unfolded) mapping", ratios[1.0] == 0.0,
          f"folding = {ratios[1.0]:.4f}")
    check("1.5 cells: folding appears", ratios[1.5] > 0.0,
          f"folding = {ratios[1.5]:.4f}")
    check("folding grows with amplitude", ratios[3.0] > ratios[1.5],
          f"1.5 -> {ratios[1.5]:.4f}, 3.0 -> {ratios[3.0]:.4f}")

    # 3 cells should fold a substantial area, and min(J) must go negative
    lat = new_lattice(n)
    amp = 3.0 * cell
    for i in range(n):
        for j in range(n):
            s = 1 if (i + j) % 2 == 0 else -1
            lat[RING + i, RING + j] = [s * amp, s * amp]
    J = jacobian(displacement_field(lat, (size, size)))
    check("3.0 cells: min(J) < 0", J.min() < 0, f"min(J) = {J.min():.3f}")
    check("3.0 cells: folded fraction > 5%", ratios[3.0] > 0.05,
          f"folding = {ratios[3.0]:.4f}")


# ---------------------------------------------------------------- warp

def test_warp_identity_is_exact():
    """Zero displacement must return the image unchanged (interior)."""
    img = np.random.default_rng(1).random((64, 64))
    out = warp(img, np.zeros((64, 64, 2)))
    check("warp with zero field is identity", float(np.abs(out - img).max()) < 1e-12)


def test_warp_integer_shift_matches_roll():
    """A whole-pixel displacement must equal a numpy roll in the interior.

    Sign convention: `disp` is ADDED to the source coordinate, so sampling at
    x + 3 pulls content from the right, which shifts the image LEFT -- that is
    np.roll(img, -3), not +3.
    """
    img = np.random.default_rng(2).random((64, 64))
    d = np.zeros((64, 64, 2))
    d[..., 0] = 3.0        # sample at x + 3
    out = warp(img, d)
    expect = np.roll(img, -3, axis=1)
    inner = np.s_[:, 5:-5]
    check("integer shift == np.roll(img, -3) (interior)",
          float(np.abs(out[inner] - expect[inner]).max()) < 1e-12)


def test_warp_integer_shift_upwards():
    """The y axis points up, so a positive y displacement moves content DOWN.

    This is the sign that notation_guide.md 1.5 fixes and that the old row-down
    frame got backwards: there, channel 1 was the row displacement.
    """
    img = np.random.default_rng(3).random((64, 64))
    d = np.zeros((64, 64, 2))
    d[..., 1] = 3.0        # sample at y + 3, i.e. from above
    out = warp(img, d)
    expect = np.roll(img, 3, axis=0)
    inner = np.s_[5:-5, :]
    check("positive dy samples from above and shifts content down",
          float(np.abs(out[inner] - expect[inner]).max()) < 1e-12)

    d[..., 1] = -3.0       # downward motion
    out = warp(img, d)
    expect = np.roll(img, -3, axis=0)
    check("negative dy shifts content up",
          float(np.abs(out[inner] - expect[inner]).max()) < 1e-12)


# ------------------------------------------------- analytic gradient

def _cost(lattice, fixed, moving, kind, degree):
    """The similarity term that `gradient` differentiates.

    It must include the same dither that nmi() applies, otherwise the finite
    difference differentiates a slightly different function than the analytic
    gradient does -- and the two would disagree for a reason that has nothing to
    do with the chain rule being wrong.
    """
    disp = displacement_field(lattice, fixed.shape)
    h, w = fixed.shape
    yy, xx = np.meshgrid(np.arange(h), np.arange(w), indexing="ij")
    coords = np.stack([xx + disp[..., 0], (h - yy) + disp[..., 1]], axis=-1)
    warped = sample(moving, coords, degree)
    if kind == "ssd":
        return ssd(fixed, warped)
    return -nmi(fixed, warped)


def _numeric_gradient(lattice, fixed, moving, kind, degree, eps=1e-5):
    """Central differences, one entry at a time. Only usable on a tiny lattice."""
    num = np.zeros_like(lattice)
    for idx in np.ndindex(lattice.shape[:2]):
        for ch in (0, 1):
            keep = lattice[idx][ch]
            lattice[idx][ch] = keep + eps
            up = _cost(lattice, fixed, moving, kind, degree)
            lattice[idx][ch] = keep - eps
            down = _cost(lattice, fixed, moving, kind, degree)
            lattice[idx][ch] = keep
            num[idx][ch] = (up - down) / (2 * eps)
    return num


def _gradient_case(kind, degree, n=2, size=48, seed=7):
    """A small but genuinely deformed case, with both images on [0, 1]."""
    rng = np.random.default_rng(seed)
    yy, xx = np.meshgrid(np.arange(size), np.arange(size), indexing="ij")
    fixed = 0.5 + 0.4 * np.sin(xx / 5.0) * np.cos(yy / 6.0)
    moving = 0.5 + 0.4 * np.sin((xx - 1.5) / 5.0) * np.cos((yy + 1.0) / 6.0)
    moving += 0.005 * rng.standard_normal(moving.shape)   # a little texture
    lat = new_lattice(n)
    lat[:] = 0.6 * rng.standard_normal(lat.shape)          # deformation + translation
    return lat, fixed, moving


def test_ssd_gradient_matches_finite_differences():
    """The SSD analytic gradient must equal central differences.

    This is the check that the chain rule in `gradient` is right in every link:
    cost -> I_m(T(x)) -> T(x) -> c_i. It is also what licenses the text to report
    a measured relative error instead of asserting correctness. Both the cubic and
    the bilinear interpolant are exercised, because d(I_m)/dT differs between them
    and the y-up sign lives in that term.

    The worst cases sit on the image border, where the spline is extended and the
    continuous image's gradient is correspondingly least well defined; the median
    is what shows the chain rule itself is right.
    """
    for degree in (1, 3):
        lat, fixed, moving = _gradient_case("ssd", degree)
        ana = gradient(lat, fixed, moving, fixed.shape, kind="ssd", degree=degree)
        num = _numeric_gradient(lat, fixed, moving, "ssd", degree)
        scale = max(float(np.abs(num).max()), 1e-12)
        rel = np.abs(ana - num) / scale
        check(f"ssd, degree {degree}: median relative error < 5e-3",
              float(np.median(rel)) < 5e-3, f"median = {np.median(rel):.2e}")
        check(f"ssd, degree {degree}: worst relative error < 5e-2",
              float(rel.max()) < 5e-2, f"worst = {rel.max():.2e}")
        check(f"ssd, degree {degree}: magnitudes agree within 5%",
              abs(float(np.abs(ana).max() / scale) - 1.0) < 0.05,
              f"ratio = {float(np.abs(ana).max() / scale):.4f}")


def test_nmi_gradient_sign_agrees_only():
    """The NMI gradient is an APPROXIMATION, and the test says so.

    It does not reproduce finite differences -- measured ratios of numeric to
    analytic ranged over [-0.0009, +0.0021] with no stable constant -- so nothing
    stronger than sign agreement is asserted. The assertion is kept because a
    regression that silently flips the sign would be worse than one that degrades
    the magnitude, and because this is the honest description of the module's
    state rather than a claim the code does not support.
    """
    lat, fixed, moving = _gradient_case("nmi", 3)
    ana = gradient(lat, fixed, moving, fixed.shape, kind="nmi")
    num = _numeric_gradient(lat, fixed, moving, "nmi", 3)
    agree = float((np.sign(ana) == np.sign(num)).mean())
    check("nmi gradient: sign agrees with finite differences",
          agree > 0.5, f"agreement = {agree:.3f}")
    check("nmi gradient: nonzero", float(np.abs(ana).max()) > 0.0,
          f"max = {np.abs(ana).max():.3e}")


def test_nmi_gradient_partials_are_consistent():
    """Two identities the derivative of NMI must satisfy.

    A useful sanity check that catches a wrong entropy derivative on its own,
    before any finite difference is involved: d(H_ab)/d(jh) must be the sum of
    the two marginal tables, and since NMI is homogeneous of degree zero in the
    histogram, sum(jh * d(NMI)/d(jh)) must vanish.

    Note that the PLAIN sum of d(NMI)/d(jh) does NOT vanish, because a joint
    histogram is a probability per bin rather than a density -- each entropy
    carries the bin volume span/bins. Expecting the plain sum to be zero is
    exactly the mistake that made an earlier version of this gradient wrong.
    """
    from ffd_registration import _entropies, joint_histogram
    lat, fixed, moving = _gradient_case("nmi", 3)
    h, w = fixed.shape
    disp = displacement_field(lat, fixed.shape)
    yy, xx = np.meshgrid(np.arange(h), np.arange(w), indexing="ij")
    coords = np.stack([xx + disp[..., 0], (h - yy) + disp[..., 1]], axis=-1)
    warped = sample(moving, coords, 3)
    jh = joint_histogram(fixed, warped)
    h_a, h_b, h_ab, (d_a, d_b, d_ab) = _entropies(jh, 2.0 / 64.0, 1.0)
    # d(H_ab)/d(y_pq) is -ln y_pq, NOT d_a + d_b: the marginals enter d(H_a) and
    # d(H_b) separately, so the three tables are related but not additive. Only
    # the two identities below hold.
    check("d(H_ab)/d(jh) == -ln(jh)",
          float(np.abs(d_ab - (-np.log(jh + 1e-300))).max()) < 1e-9)
    d_jh = (d_a + d_b) / h_ab - (h_a + h_b) / h_ab ** 2 * d_ab
    check("sum(jh * d(NMI)/d(jh)) == 0 (NMI is scale-free)",
          abs(float((jh * d_jh).sum())) < 1e-9,
          f"sum = {(jh * d_jh).sum():.2e}")


def test_bending_energy_gradient_matches_finite_differences():
    """The closed-form bending-energy gradient must equal central differences."""
    rng = np.random.default_rng(11)
    lat = 0.7 * rng.standard_normal((5, 5, 2))
    ana = bending_energy_gradient(lat)
    num = _numeric_lattice_gradient(lat, bending_energy)
    scale = max(float(np.abs(num).max()), 1e-12)
    err = float(np.abs(ana - num).max()) / scale
    check("d(bending energy) closed form == finite difference",
          err < 1e-6, f"relative error = {err:.2e}")


def _numeric_lattice_gradient(lat, fn, eps=1e-6):
    num = np.zeros_like(lat)
    for idx in np.ndindex(lat.shape[:2]):
        for ch in (0, 1):
            keep = lat[idx][ch]
            lat[idx][ch] = keep + eps
            up = fn(lat)
            lat[idx][ch] = keep - eps
            down = fn(lat)
            lat[idx][ch] = keep
            num[idx][ch] = (up - down) / (2 * eps)
    return num


def test_nmi_is_maximised_by_the_right_alignment():
    """NMI must prefer the true alignment, otherwise the gradient is pointless.

    A global intensity change is applied to the moving image (offset and gain),
    which leaves SSD unable to see the alignment at all while NMI still does --
    the one-line justification for using it in the 1999 breast-MR setting.
    """
    size = 64
    yy, xx = np.meshgrid(np.arange(size), np.arange(size), indexing="ij")
    fixed = 0.5 + 0.35 * np.sin(xx / 4.0) * np.cos(yy / 5.0)
    shifted = np.roll(np.roll(fixed, 3, axis=1), -2, axis=0)
    changed = 0.3 + 0.25 * shifted          # different offset and gain

    same = nmi(fixed, changed, lo=0.0, hi=1.0)
    worse = nmi(fixed, np.roll(changed, 4, axis=1), lo=0.0, hi=1.0)
    check("NMI is higher at the true alignment than at a 4-pixel shift",
          same > worse, f"aligned = {same:.4f}, shifted = {worse:.4f}")


# ---------------------------------------------------------------- run

def main() -> int:
    groups = [
        ("B-spline basis", [test_basis_partition_of_unity,
                            test_identity_lattice_gives_zero_field,
                            test_lattice_is_exactly_the_parameter_set,
                            test_single_control_point_is_local,
                            test_constant_lattice_is_exact_at_the_border,
                            test_outer_ring_anchor_is_read]),
        ("metrics", [test_ssd_zero_and_positive,
                     test_bending_energy_ignores_translation,
                     test_nmi_is_maximised_by_the_right_alignment]),
        ("analytic gradients", [test_ssd_gradient_matches_finite_differences,
                                test_nmi_gradient_partials_are_consistent,
                                test_nmi_gradient_sign_agrees_only,
                                test_bending_energy_gradient_matches_finite_differences]),
        ("folding / injectivity", [test_folding_detection_fires]),
        ("resampling", [test_warp_identity_is_exact,
                        test_warp_integer_shift_matches_roll,
                        test_warp_integer_shift_upwards]),
    ]
    for title, tests in groups:
        print(f"\n=== {title} ===")
        for t in tests:
            t()

    print()
    if failures:
        print(f"FAILED ({len(failures)}): " + ", ".join(failures))
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
