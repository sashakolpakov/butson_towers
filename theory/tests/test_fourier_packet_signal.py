"""Independent dense checks on an odd-period, nonsymmetric packet donor."""

import numpy as np
import pytest

from theory.code.complementary_matrix_lengths import ExactLengthPlan, PacketPlan
from theory.code.complementary_matrix_packets import spread_packet
from theory.code.fourier_packet_signal import FourierPacketTransform


def _control():
    plan = ExactLengthPlan(3, 1, (PacketPlan(0, 0, ()),))
    taps = spread_packet(plan.packet())
    # S e_j = e_(j+1). The Kronecker expression groups channels before
    # times; permute both axes to the public time-major convention.
    q, k, _ = taps.shape
    shift = np.roll(np.eye(q, dtype=int), 1, axis=0)
    dense = sum(np.kron(tap, np.linalg.matrix_power(shift, t)) for t, tap in enumerate(taps))
    dense = dense.reshape(k, q, k, q).transpose(1, 0, 3, 2).reshape(q*k, q*k)
    assert q == 3 and not np.array_equal(dense, dense.T)
    np.testing.assert_array_equal(dense.T @ dense, q*k*np.eye(q*k, dtype=int))
    return plan, taps, dense


@pytest.mark.parametrize("extra", [0, 2])
def test_fft_scan_transpose_and_solve_match_literal_shift(extra):
    plan, taps, dense = _control()
    walsh = np.ones((1, 1), dtype=int)
    for _ in range(extra):
        walsh = np.kron(walsh, [[1, 1], [1, -1]])
    dense = np.kron(walsh, dense)
    rng = np.random.default_rng(8)
    columns = rng.normal(size=(len(dense), 3)) + 1j*rng.normal(size=(len(dense), 3))
    for transform in (FourierPacketTransform(taps, extra_doublings=extra),
                      FourierPacketTransform.from_plan(plan, extra_doublings=extra)):
        for x in (columns, columns[:, 0].real):
            np.testing.assert_allclose(transform.forward(x), dense @ x, atol=2e-13)
            np.testing.assert_allclose(transform.transpose(x), dense.T @ x, atol=2e-13)
            np.testing.assert_allclose(transform.solve(dense @ x), x, atol=2e-13)
        assert transform.forward(columns[:, :0]).shape == (len(dense), 0)


def test_nonsymmetric_short_border_and_singular_rejection():
    plan, _, dense = _control()
    donor = FourierPacketTransform.from_plan(plan)
    rng = np.random.default_rng(5)
    right = rng.choice([-1, 1], size=(len(dense), 3))
    bottom = rng.choice([-1, 1], size=(3, len(dense)))
    corner = rng.choice([-1, 1], size=(3, 3))
    matrix = np.block([[dense, right], [bottom, corner]])
    assert np.linalg.matrix_rank(matrix) == len(matrix)
    transform = donor.with_border(right, bottom, corner)
    x = rng.normal(size=(len(matrix), 4))
    for signal in (x, x[:, 0]):
        np.testing.assert_allclose(transform.forward(signal), matrix @ signal, atol=1e-13)
        np.testing.assert_allclose(transform.transpose(signal), matrix.T @ signal, atol=1e-13)
        np.testing.assert_allclose(transform.solve(signal), np.linalg.solve(matrix, signal), atol=1e-13)
    with pytest.raises(ValueError, match="Schur"):
        donor.with_border(dense[:, :1], dense[:1], dense[:1, :1])


@pytest.mark.parametrize("extra,gap,eta,mode", [
    (0, 0, 0.1, "donor"), (2, 1, 0.25, "identity"), (0, 3, 0.19, "quantized"),
])
def test_calibrated_feedback_matches_physical_masks_energy_and_inverse(extra, gap, eta, mode):
    plan, _, dense = _control()
    walsh = np.ones((1, 1), dtype=int)
    for _ in range(extra):
        walsh = np.kron(walsh, [[1, 1], [1, -1]])
    dense = np.kron(walsh, dense)
    h = len(dense)
    n = h - gap
    transform = FourierPacketTransform.from_plan(plan, extra_doublings=extra).calibrated(n, tolerance=eta)
    assert transform.feedback_mode == mode
    physical = np.stack([transform.mask(i) for i in range(n)])
    assert len(np.unique(np.abs(physical))) <= transform.magnitude_count_bound
    assert np.abs(physical).max() <= transform.peak_bound + 2e-15
    assert np.sum(physical.astype(float)**2) == pytest.approx(n**2, rel=3e-15)
    if gap:
        normalized = dense / np.sqrt(h)
        a, b = normalized[:gap, :gap], normalized[:gap, gap:]
        c, core = normalized[gap:, :gap], normalized[gap:, gap:]
        exact = np.linalg.inv(np.eye(gap) - a)
        ideal = core + c @ exact @ b
        np.testing.assert_allclose(ideal.T @ ideal, np.eye(n), atol=6e-15)
        rounded = np.eye(gap) if mode == "identity" else (eta/gap) * np.rint(exact / (eta/gap))
        expected = core + c @ rounded @ b
        expected *= n / np.linalg.norm(expected, "fro")
        np.testing.assert_allclose(physical, expected, atol=7e-15)
        s = np.linalg.svd(physical / np.sqrt(n), compute_uv=False)
        tv_bound = np.linalg.norm(s - 1/s) / np.sqrt(8)
        assert tv_bound <= transform.gaussian_tv_bound + 2e-14
        distance = np.linalg.norm(physical / np.sqrt(n) - ideal, "fro")
        assert transform.gaussian_tv_bound == pytest.approx((1 + 1/(1-distance))*distance / np.sqrt(8))
        assert transform.gaussian_tv_bound <= eta
        assert distance <= eta
    else:
        np.testing.assert_array_equal(physical, dense)

    rng = np.random.default_rng(38)
    signals = rng.normal(size=(n, 2)) + 1j*rng.normal(size=(n, 2))
    for x in (signals, signals[:, 0].real):
        np.testing.assert_allclose(transform.forward(x), physical @ x, atol=1e-13)
        np.testing.assert_allclose(transform.transpose(x), physical.T @ x, atol=1e-13)
        np.testing.assert_allclose(transform.solve(x), np.linalg.solve(physical, x), atol=5e-14)


def test_calibrated_rejects_excess_gap_and_invalid_tolerance():
    plan, _, dense = _control()
    donor = FourierPacketTransform.from_plan(plan)
    with pytest.raises(ValueError, match="sqrt"):
        donor.calibrated(len(dense)-5, tolerance=0.1)
    for eta in [0, 0.26, np.nan]:
        with pytest.raises(ValueError, match="tolerance"):
            donor.calibrated(len(dense)-1, tolerance=eta)


@pytest.mark.parametrize("n,source,h", [
    (1, "sylvester", 1), (8, "sylvester", 8),
    (17, "hartley", None), (21, "hartley", None), (23, "packet", 24), (141, "packet", 144),
])
def test_width_entry_respects_peak_and_actual_interval_plan(n, source, h):
    from theory.code.calibrated_packet_signal import calibrated_transform_for_width

    transform = calibrated_transform_for_width(n, tolerance=0.1)
    assert transform.donor_source == source
    if h is None:
        assert transform.donor is None
    else:
        assert transform.donor.order == h
    if n in (17, 21):
        # Same order-24 donor. It misses the strict gap at 17; at 21 the
        # admitted crop exceeds the peak gate for this calibration.
        from theory.code.doubling_block_packets import theorem_order_above
        order, plan, pad = theorem_order_above(n-1)
        assert order == 24
        if n == 21:
            supplied = FourierPacketTransform.from_plan(plan, extra_doublings=pad)
            assert supplied.calibrated(n, tolerance=0.1).peak_bound > np.sqrt(2)
    assert transform.peak_bound <= np.sqrt(2)
    physical = np.stack([transform.mask(i) for i in range(n)]).astype(float)
    signal = np.random.default_rng(882).normal(size=n)
    measured = physical @ signal
    np.testing.assert_allclose(transform.forward(signal), measured, atol=2e-13)
    np.testing.assert_allclose(transform.solve(measured), signal, atol=2e-13)
    assert np.sum(physical**2) == pytest.approx(n*n, rel=5e-15)
    assert transform.gaussian_tv_bound <= 0.1


def test_width_entry_rejects_nonpositive_order():
    from theory.code.calibrated_packet_signal import calibrated_transform_for_width

    with pytest.raises(ValueError, match="positive"):
        calibrated_transform_for_width(0, tolerance=0.2)

@pytest.mark.parametrize("n", [17, 21])
def test_hartley_mask_fft_transpose_and_complex_batches(n):
    from theory.code.calibrated_packet_signal import calibrated_transform_for_width

    transform = calibrated_transform_for_width(n, tolerance=0.1)
    dense = np.stack([transform.mask(i) for i in range(n)])
    phases = 2*np.pi * np.multiply.outer(np.arange(n), np.arange(n)) / n
    np.testing.assert_allclose(dense, np.cos(phases) + np.sin(phases), atol=3e-14)
    np.testing.assert_allclose(dense.T @ dense, n*np.eye(n), atol=3e-14)
    assert np.abs(dense).max() <= transform.peak_bound
    assert len(np.unique(np.abs(dense))) <= transform.magnitude_count_bound == n
    assert transform.gaussian_tv_bound == 0
    rng = np.random.default_rng(52)
    x = rng.normal(size=(n, 3)) + 1j*rng.normal(size=(n, 3))
    np.testing.assert_allclose(transform.forward(x), dense @ x, atol=2e-14)
    np.testing.assert_allclose(transform.transpose(x), dense.T @ x, atol=2e-14)
    np.testing.assert_allclose(transform.solve(x), np.linalg.solve(dense, x), atol=2e-14)
    assert transform.forward(x[:, :0]).shape == (n, 0)
