"""Independently replay the Schur decoder and the sign-design variance certificate."""

from fractions import Fraction

import numpy as np
import pytest
from sympy import Matrix

from search.code.dyadic_partial_lift import sylvester
from theory.code.short_border_signal import ShortBorderDesign, build_short_border


def full_matrix(design):
    return np.block([[design.donor, design.right], [design.bottom, design.corner]])


def test_exact_five_signal_control():
    h = sylvester(4)
    b = np.array([[1], [1], [1], [-1]])
    design = ShortBorderDesign.from_blocks(h, b, b.T, [[-1]])
    m = full_matrix(design).astype(int)
    w = np.r_[b[:, 0], 1]
    np.testing.assert_array_equal(m.T @ m, 4 * np.eye(5, dtype=int) + np.outer(w, w))
    assert design.relative_mean_variance == Fraction(10, 9)
    assert sum(v**2 for v in Matrix(m.tolist()).inv()) == design.relative_mean_variance
    y = np.array([1, 1, 3, -1, 2], dtype=float)
    np.testing.assert_allclose(design.solve(y), np.linalg.solve(m, y), atol=1e-14)


@pytest.mark.parametrize("h,gap", [(8, 1), (32, 2), (128, 3)])
def test_seeded_construction_against_dense_linear_algebra(h, gap):
    rng = np.random.default_rng(131)
    base = sylvester(h)
    # Scramble rows and signs to exercise H^-1=H.T/h for asymmetric donors.
    source = base[rng.permutation(h)] * rng.choice([-1, 1], (1, h))
    design = build_short_border(source, gap, seed=13, max_borders=512)
    m = full_matrix(design)
    assert set(np.unique(m)) == {-1, 1}
    integer_m = m.astype(np.int64)
    spectrum = np.linalg.eigvalsh(integer_m.T @ integer_m)
    assert np.count_nonzero(np.isclose(spectrum, h)) >= max(0, h - 2 * gap)
    f = design.bottom.astype(int) @ source.T.astype(int) @ design.right / h
    assert np.all(f.diagonal() >= np.sqrt(h / 12))
    assert np.linalg.norm(f - np.diag(f.diagonal())) / np.sqrt(h) <= np.sqrt(1 / 192)
    assert np.linalg.svd(design.corner - f, compute_uv=False)[-1] >= np.sqrt(h / 48)
    dense_inverse = np.linalg.inv(m)
    variance = design.relative_mean_variance
    assert isinstance(variance, Fraction) and variance >= 1
    assert float(variance) == pytest.approx(np.sum(dense_inverse**2), rel=3e-13)
    for signal in [rng.normal(size=len(m)), rng.normal(size=(len(m), 4))]:
        np.testing.assert_allclose(design.forward(signal), m @ signal, atol=2e-14)
        np.testing.assert_allclose(design.solve(signal), np.linalg.solve(m, signal), atol=2e-14)
        np.testing.assert_allclose(design.solve(design.forward(signal)), signal, atol=2e-14)
    other = build_short_border(source, gap, seed=13, max_borders=512, trust_donor_gram=True)
    np.testing.assert_array_equal(full_matrix(other), m)


def test_variance_for_arbitrary_non_symmetric_border_by_exact_rationals():
    h = sylvester(4)
    b = np.array([[1, -1], [1, 1], [1, 1], [-1, 1]])
    c = np.array([[1, 1, -1, 1], [-1, 1, -1, -1]])
    d = np.array([[1, -1], [-1, -1]])
    design = ShortBorderDesign.from_blocks(h, b, c, d)
    full_inverse = Matrix(full_matrix(design).tolist()).inv()
    assert design.relative_mean_variance == sum(v**2 for v in full_inverse)


def test_controls_reject_invalid_inputs_and_terminate_at_the_cap():
    h = sylvester(4)
    with pytest.raises(ValueError, match="Gram"):
        build_short_border(np.ones((3, 3)), 1)
    with pytest.raises(ValueError, match="real signs"):
        build_short_border(np.zeros((4, 4)), 1, trust_donor_gram=True)
    with pytest.raises(ValueError, match="positive"):
        build_short_border(h, 0)
    with pytest.raises(ValueError, match="positive"):
        build_short_border(h, 1, max_draws_per_pair=0)
    with pytest.raises(ValueError, match="dimensions"):
        ShortBorderDesign.from_blocks(h, np.ones((3, 1)), np.ones((1, 4)), [[1]])
    with pytest.raises(ValueError, match="singular Schur"):
        ShortBorderDesign.from_blocks(h, h[:, :1], h[:1], h[:1, :1])
    with pytest.raises(RuntimeError, match="1 proposals"):
        build_short_border(h, 7, seed=28, max_borders=1)
    design = build_short_border(h, 1)
    with pytest.raises(ValueError, match="design order"):
        design.solve([1, 2])


def test_randomized_acquisition_and_ordinary_decoder():
    design = build_short_border(sylvester(32), 2, seed=13, max_borders=512)
    n = design.order
    scan = design.randomized_scan(seed=204)
    physical = np.stack([scan.mask(j) for j in range(n)]).astype(float)
    assert set(np.unique(physical)) == {-1, 1}
    signal = np.linspace(-1, 2, n)
    for x in (signal, np.stack([signal, signal[::-1]], axis=1)):
        np.testing.assert_allclose(scan.encode(x), physical @ x, atol=2e-14)
        np.testing.assert_allclose(scan.decode(physical @ x), x, atol=2e-14)

    # Invert the physical measurement matrix on every coordinate, including
    # the off-diagonal error covariances conditional on this acquisition key.
    inverse = scan.decode(np.eye(n))
    np.testing.assert_allclose(inverse, np.linalg.inv(physical), atol=2e-14)
    fixed = full_matrix(design).astype(float)
    covariance = np.linalg.inv(fixed.T @ fixed)
    physical_covariance = np.empty_like(covariance)
    physical_covariance[np.ix_(scan.permutation, scan.permutation)] = (
        covariance * np.outer(scan.signs, scan.signs))
    np.testing.assert_allclose(inverse @ inverse.T, physical_covariance, atol=2e-14)
    replay = design.randomized_scan(seed=204)
    np.testing.assert_array_equal(replay.permutation, scan.permutation)
    np.testing.assert_array_equal(replay.signs, scan.signs)
    with pytest.raises(IndexError, match="mask row"):
        scan.mask(n)


def test_fixed_readout_assignment_against_physical_covariance_and_gaussian_bound():
    from theory.code.short_border_signal import fixed_readout_assignment

    rng = np.random.default_rng(172)
    while True:
        matrix = rng.choice([-1, 1], size=(6, 6))
        if np.linalg.matrix_rank(matrix) == 6:
            break
    u = np.linalg.qr(rng.standard_normal((6, 3)), mode="reduced")[0]
    key = fixed_readout_assignment(matrix, u)
    n, k = u.shape
    p = np.zeros((n, n))
    p[np.arange(n), key.permutation] = key.signs
    assert set(key.permutation) == set(range(n))
    assert set(key.signs) == {-1, 1}
    np.testing.assert_allclose(p @ u, key.signs[:, None] * u[key.permutation])

    physical = matrix @ p
    inverse = np.linalg.solve(physical, np.eye(n))
    c = n * u.T @ inverse @ inverse.T @ u
    g = matrix.T @ matrix / n
    d = g + np.linalg.inv(g) - 2 * np.eye(n)
    trace = np.trace(u.T @ p.T @ d @ p @ u)
    assert key.trace_contraction == pytest.approx(trace, abs=1e-12)
    assert key.mean_trace_target == pytest.approx(k * np.trace(d) / n)
    assert trace < key.mean_trace_target
    assert key.gaussian_tv_bound == pytest.approx(min(1, np.sqrt(trace / 8)))

    logdet = np.linalg.slogdet(c)[1]
    kl = (np.trace(c) - logdet - k) / 2
    reverse_kl = (np.trace(np.linalg.inv(c)) + logdet - k) / 2
    assert np.sqrt(min(kl, reverse_kl) / 2) <= key.gaussian_tv_bound + 1e-13
    # The rearrangement is already no worse than the mean before the signs.
    diag_cost = np.diag(d) @ np.sum(u[key.permutation]**2, axis=1)
    assert key.trace_contraction < diag_cost <= key.mean_trace_target + 1e-12


def test_fixed_readout_ideal_and_one_dimensional_controls():
    from math import erf, sqrt
    from theory.code.short_border_signal import fixed_readout_assignment

    u = np.eye(4)[:, :2]
    exact = fixed_readout_assignment(sylvester(4), u)
    assert exact.gaussian_tv_bound == exact.trace_contraction == exact.mean_trace_target == 0
    assert fixed_readout_assignment(sylvester(4), u[:, :0]).gaussian_tv_bound == 0
    matrix = np.array([[1, 1, 1], [1, -1, 1], [1, 1, -1]])
    readout = np.array([[2], [1], [-1]]) / np.sqrt(6)
    key = fixed_readout_assignment(matrix, readout)
    v = (key.signs[:, None] * readout[key.permutation])[:, 0]
    var = np.linalg.norm(np.linalg.solve(matrix.T, v))**2 * 3
    assert abs(var - 1) > 1e-4
    crossing = sqrt(var * np.log(var) / (var - 1))
    true_tv = abs(erf(crossing/sqrt(2)) - erf(crossing/sqrt(2*var)))
    assert 0 < true_tv <= key.gaussian_tv_bound
    all_outputs = fixed_readout_assignment(matrix, np.eye(3))
    assert all_outputs.trace_contraction == pytest.approx(all_outputs.mean_trace_target)


def test_fixed_readout_rejects_invalid_design_and_readout():
    from theory.code.short_border_signal import fixed_readout_assignment

    with pytest.raises(ValueError, match="invertible"):
        fixed_readout_assignment(np.ones((3, 3)), np.eye(3))
    with pytest.raises(ValueError, match="orthonormal"):
        fixed_readout_assignment(sylvester(4), np.ones((4, 2)))
    with pytest.raises(ValueError, match="orthonormal"):
        fixed_readout_assignment(sylvester(4), np.eye(3))
    with pytest.raises(ValueError, match="orthonormal"):
        fixed_readout_assignment(sylvester(4), np.full((4, 1), np.nan))
    with pytest.raises(ValueError, match="square"):
        fixed_readout_assignment(np.ones((3, 2)), np.eye(3))
