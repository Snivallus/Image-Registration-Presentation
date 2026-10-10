"""Correctness checks for ffd_registration.py.

Run:  uv run python test_ffd.py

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
    cubic_bspline_weights,
    displacement_field,
    folding_ratio,
    jacobian,
    new_lattice,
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


# ---------------------------------------------------------------- run

def main() -> int:
    groups = [
        ("B-spline basis", [test_basis_partition_of_unity,
                            test_identity_lattice_gives_zero_field,
                            test_lattice_is_exactly_the_parameter_set,
                            test_single_control_point_is_local]),
        ("metrics", [test_ssd_zero_and_positive,
                     test_bending_energy_ignores_translation]),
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
