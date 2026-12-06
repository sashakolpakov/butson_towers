"""Check both full scans on scrambled Walsh donors and authenticate the large donor."""

import hashlib
import math

import numpy as np
import pytest

from theory.code.full_scan_masks import (
    ARCHIVE, ARCHIVE_SHA256, PACKED_SHA256, BinaryCoreScan, FullScan,
    load_7572, synthesize_padded_counts,
)


def scrambled_donor():
    walsh = np.array([[(-1) ** (i & j).bit_count() for j in range(8)] for i in range(8)])
    row_signs = np.array([-1, 1, -1, -1, 1, 1, -1, 1])
    col_signs = np.array([1, -1, -1, 1, 1, 1, -1, 1])
    signs = walsh[[3, 0, 6, 2, 1, 4, 7, 5]] * row_signs[:, None] * col_signs
    return signs, np.packbits(signs < 0, axis=1, bitorder="little")


@pytest.mark.parametrize("mode,pixels", [("binary", 1), ("binary", 5), ("binary", 8),
                                         ("two-level", 7)])
def test_masks_gram_forward_and_inverse(mode, pixels):
    donor, packed = scrambled_donor()
    scan = FullScan(packed, pixels, mode)
    rows = list(scan.batches(3))
    assert all(len(block) <= 3 for _, block in rows)
    assert [i for active, _ in rows for i in range(active.start, active.stop)] == list(range(scan.rows))
    matrix = np.vstack([block for _, block in rows])
    if mode == "binary":
        np.testing.assert_array_equal(matrix, donor[:, :pixels])
        assert scan.gram_scale == 8
    else:
        normalized = donor * donor[:, :1] * donor[:1, :] * donor[0, 0]
        scale = 1 + 1 / (np.sqrt(8) + 1)
        expected = (normalized[1:, 1:] - (scale - 1)) / scale
        np.testing.assert_allclose(matrix, expected)
        np.testing.assert_allclose(np.unique(matrix), [-1, np.sqrt(8) / (np.sqrt(8) + 2)])
    np.testing.assert_allclose(matrix.T @ matrix, scan.gram_scale * np.eye(pixels), atol=2e-14)
    positive = (1 + matrix) / 2
    negative = (1 - matrix) / 2
    assert np.all((0 <= positive) & (positive <= 1))
    np.testing.assert_array_equal(positive + negative, np.ones_like(matrix))
    image = np.linspace(0.125, 1.0, pixels)
    differences = scan.forward(image, batch_rows=1)
    np.testing.assert_allclose(differences, positive @ image - negative @ image, atol=1e-14)
    np.testing.assert_allclose(scan.reconstruct(differences, batch_rows=4), image, atol=1e-14)
    y = np.arange(scan.rows) + 0.75
    np.testing.assert_allclose(scan.reconstruct(y), np.linalg.pinv(matrix) @ y, atol=1e-14)


@pytest.mark.parametrize("mode,pixels", [("binary", 5), ("binary", 8), ("two-level", 7)])
def test_equal_total_exposure_noise_ratios(mode, pixels):
    _, packed = scrambled_donor()
    scan = FullScan(packed, pixels, mode)
    masks = np.vstack([block for _, block in scan.batches()])
    scene = np.linspace(0.2, 1.0, pixels)
    duration = pixels / scan.rows  # reference has one time unit per polarity
    plus = (1 + masks) @ scene * duration / 2
    minus = (1 - masks) @ scene * duration / 2
    inverse = np.linalg.pinv(masks)
    shot_cov = (inverse * ((plus + minus) / duration**2)) @ inverse.T
    read_cov = (2.0 / duration**2) * inverse @ inverse.T
    ratios = scan.variance_factors()
    np.testing.assert_allclose(shot_cov, (ratios["shot"] * scene.sum() / pixels) * np.eye(pixels),
                               atol=1e-14)
    np.testing.assert_allclose(read_cov, (ratios["read"] * 2 / pixels) * np.eye(pixels), atol=1e-14)


def test_actual_archive():
    assert hashlib.sha256(ARCHIVE.read_bytes()).hexdigest() == ARCHIVE_SHA256
    packed = load_7572()
    assert hashlib.sha256(packed).hexdigest() == PACKED_SHA256
    assert not packed.flags.writeable
    # All 7572 rows participate, although only three physical columns are used.
    image = np.array([0.2, 0.45, 0.9])
    scan = FullScan(packed, 3)
    np.testing.assert_allclose(scan.reconstruct(scan.forward(image)), image, atol=1e-13)


def test_invalid_parameters():
    _, packed = scrambled_donor()
    for bad_pixels in [0, 9]:
        with pytest.raises(ValueError, match="pixel count"):
            FullScan(packed, bad_pixels)
    with pytest.raises(ValueError, match="order-1"):
        FullScan(packed, 5, "two-level")
    with pytest.raises(ValueError, match="positive"):
        list(FullScan(packed, 5).batches(0))
    with pytest.raises(ValueError, match="pixel"):
        FullScan(packed, 5).forward([1])
    with pytest.raises(ValueError, match="difference"):
        FullScan(packed, 5).reconstruct([1])


def test_binary_core_count_recovery_and_poisson_covariance():
    donor, packed = scrambled_donor()
    core = (donor * donor[:, :1] * donor[:1, :] * donor[0, 0])[1:, 1:]
    scan = BinaryCoreScan(packed)
    n = scan.pixels
    t = 1.75
    image = np.linspace(0.0, 2.0, n) ** 2
    plus, minus = scan.expected_counts(image, t, batch_rows=2)
    np.testing.assert_allclose(plus, (1 + core) @ image * t / 2)
    np.testing.assert_allclose(minus, (1 - core) @ image * t / 2)
    np.testing.assert_allclose(scan.reconstruct_counts(plus, minus, t), image, atol=2e-15)

    # Propagate the 2n independent Poisson count variances through the actual
    # reconstruction, including correlations between sums and differences.
    basis = np.eye(2 * n)
    inverse = np.array([scan.reconstruct_counts(v[:n], v[n:], t) for v in basis]).T
    observed_covariance = (inverse * np.r_[plus, minus]) @ inverse.T
    projector = np.eye(n) - np.ones((n, n)) / n
    centered = image - image.mean()
    expected = (image.sum() / t) * (projector / (n + 1) + np.ones((n, n)) / n**3)
    expected += (centered[:, None] + centered[None, :]) / (n**2 * t)
    np.testing.assert_allclose(observed_covariance, expected, atol=3e-15)
    mse = (image.sum() / t) * ((1 - 1 / n) / (n + 1) + 1 / n**3)
    assert np.trace(observed_covariance) / n == pytest.approx(mse)


def test_thinning_sampler_conserves_counts_and_keeps_polarities():
    plus = np.array([2, 6, 20], dtype=np.uint64)
    minus = np.array([5, 1, 12])
    rng = np.random.default_rng(341)
    oracle = np.random.default_rng(341)
    expected_plus = oracle.binomial(plus.astype(np.int64), 3 / 4)
    expected_minus = oracle.binomial(minus, 3 / 4)
    actual_plus, actual_minus = synthesize_padded_counts(plus, minus, rng)
    np.testing.assert_array_equal(actual_plus[1:], expected_plus)
    np.testing.assert_array_equal(actual_minus[1:], expected_minus)
    assert actual_minus[0] == 0
    assert actual_plus.sum() + actual_minus.sum() == plus.sum() + minus.sum()


def test_pooled_thinning_matches_full_padded_poisson_law():
    donor, packed = scrambled_donor()
    scan = BinaryCoreScan(packed)
    image = np.array([0, 1, 2, 0, 3, 4, 5])
    n = scan.pixels
    keep = n / (n + 1)
    t = 0.8
    plus, minus = scan.expected_counts(image, t)
    rates = np.r_[plus, minus]
    # The joint probability of k retained and l discarded equals the product of
    # the two Poisson probabilities. Row and polarity splits are independent.
    for rate in rates:
        for k in range(4):
            for ell in range(4):
                joint = (math.exp(-rate) * rate**(k + ell) / math.factorial(k + ell)
                         * math.comb(k + ell, k) * keep**k * (1 - keep)**ell)
                marginal_product = (math.exp(-keep * rate) * (keep * rate)**k / math.factorial(k)
                                    * math.exp(-(1 - keep) * rate)
                                    * ((1 - keep) * rate)**ell / math.factorial(ell))
                assert joint == pytest.approx(marginal_product, rel=1e-13, abs=1e-16)
    # Compute means and the full covariance after pooling every discarded stream.
    split_rates = np.r_[keep * rates, (1 - keep) * rates]
    collection = np.zeros((2 * (n + 1), 4 * n))
    collection[0, 2 * n:] = 1
    collection[1:n + 1, :n] = np.eye(n)
    collection[n + 2:, n:2 * n] = np.eye(n)
    dephased = donor * donor[:, :1] * donor[:1, :] * donor[0, 0]
    padded = dephased[:, 1:]
    ideal_means = np.r_[(1 + padded) @ image, (1 - padded) @ image] * (t * keep / 2)
    np.testing.assert_allclose(collection @ split_rates, ideal_means)
    np.testing.assert_allclose((collection * split_rates) @ collection.T, np.diag(ideal_means))


def test_core_validates_inputs():
    _, packed = scrambled_donor()
    scan = BinaryCoreScan(packed)
    with pytest.raises(ValueError, match="nonnegative"):
        scan.expected_counts([-1] * scan.pixels)
    with pytest.raises(ValueError, match="exposure"):
        scan.expected_counts([1] * scan.pixels, 0)
    with pytest.raises(ValueError, match="per polarity"):
        scan.reconstruct_counts([1], [1])
    with pytest.raises(ValueError, match="integer"):
        synthesize_padded_counts([0.5], [1], np.random.default_rng(17))


@pytest.mark.parametrize("order,cut", [(8, 1), (8, 2), (16, 3)])
def test_grayscale_crop_against_dense_orthogonal_feedback(order, cut):
    rng = np.random.default_rng(432 + cut)
    donor = np.array([[(-1) ** (i & j).bit_count() for j in range(order)] for i in range(order)])
    donor = donor[rng.permutation(order)][:, rng.permutation(order)]
    donor *= rng.choice([-1, 1], order)[:, None] * rng.choice([-1, 1], order)
    pixels = order - cut
    packed = np.packbits(donor < 0, axis=1, bitorder="little")
    scan = FullScan(packed, pixels, "grayscale", batch_rows=2)
    orthogonal = donor / math.sqrt(order)
    a, b = orthogonal[:cut, :cut], orthogonal[:cut, cut:]
    c, d = orthogonal[cut:, :cut], orthogonal[cut:, cut:]
    u = d + c @ np.linalg.inv(np.eye(cut) - a) @ b
    np.testing.assert_allclose(u.T @ u, np.eye(pixels), atol=2e-15)
    peak = np.abs(u).max()
    assert scan.gram_scale == pytest.approx(1 / peak**2)
    rows = list(scan.batches(batch_rows=3))
    assert max(len(block) for _, block in rows) <= 3
    masks = np.vstack([block for _, block in rows])
    np.testing.assert_allclose(masks, u / peak, atol=2e-15)
    np.testing.assert_allclose(masks.T @ masks, scan.gram_scale * np.eye(pixels), atol=8e-15)
    np.testing.assert_allclose(scan.signed_range, (masks.min(), masks.max()))
    assert np.all((np.abs(masks) <= 1)) and np.abs(masks).max() == 1
    assert np.all((1 + masks) / 2 >= 0) and np.all((1 - masks) / 2 >= 0)
    assert scan.signed_levels is None
    image = rng.uniform(0.1, 2.0, pixels)
    y = rng.normal(size=pixels)
    np.testing.assert_allclose(scan.forward(image, batch_rows=4), masks @ image, atol=3e-15)
    np.testing.assert_allclose(scan.reconstruct(y, batch_rows=4), np.linalg.solve(masks, y), atol=3e-15)
    np.testing.assert_allclose(scan.reconstruct(scan.forward(image)), image, atol=4e-15)
    noise = pixels * peak**2
    assert scan.variance_factors() == pytest.approx({"shot": noise, "read": noise})


def test_grayscale_respects_strict_cut_bound_and_peak_batch_size():
    donor = np.tile(np.uint8(0), (16, 2))
    for pixels in [16, 12]:
        with pytest.raises(ValueError, match="sqrt"):
            FullScan(donor, pixels, "grayscale")
    _, packed = scrambled_donor()
    with pytest.raises(ValueError, match="batch_rows"):
        FullScan(packed, 6, "grayscale", batch_rows=0)
