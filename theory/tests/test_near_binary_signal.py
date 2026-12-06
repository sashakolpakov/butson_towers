from itertools import product
from math import erf, log, sqrt

import numpy as np
import pytest

from theory.code.near_binary_signal import gaussian_decision_gap_bounds, transform_blocks


def _packed_walsh(order):
    h = np.array([[1]])
    while len(h) < order:
        h = np.block([[h, h], [h, -h]])
    return np.packbits(h < 0, axis=1, bitorder="little")


@pytest.mark.parametrize("width", [13, 14, 15, 16])
def test_equal_energy_and_two_sided_entry_bound(width):
    h = 16
    packed = _packed_walsh(h)
    w = np.vstack([block for _, block in transform_blocks(packed, width, batch_rows=3)])
    np.testing.assert_allclose(w.T @ w, width * np.eye(width), atol=2e-14)
    d = h - width
    bound = 1 - np.sqrt(width / h) + np.sqrt(width / h) * d / (np.sqrt(h) - d)
    assert np.abs(np.abs(w) - 1).max() <= bound + 2e-15
    def blocks(size):
        return np.vstack([block for _, block in transform_blocks(
            packed, width, batch_rows=size, sign_rng=np.random.default_rng(31))])

    signs = blocks(3)
    assert signs.dtype == np.int8 and np.all(np.abs(signs) == 1)
    np.testing.assert_array_equal(signs, blocks(4))
    if width == h:
        np.testing.assert_array_equal(signs, w)


def test_gap_uses_only_weak_singular_directions():
    # At width four the two weak gain ratios are 1/2 and 1/4.
    affinity_squared = (4 / 5) * (8 / 17)
    expected = (1 - sqrt(affinity_squared), sqrt(1 - affinity_squared))
    for values in ([1, 2, 0.5, 3], [100, 0.5, 1, 2]):
        np.testing.assert_allclose(gaussian_decision_gap_bounds(values), expected)
    assert gaussian_decision_gap_bounds([2, 4, 3, 2]) == (0, 0)
    assert gaussian_decision_gap_bounds([2, 4, 3, 0]) == (1, 1)


def test_gap_contains_one_dimensional_gaussian_total_variation():
    # A one-dimensional gain of 1/2 gives a decoded variance of four.
    radius = sqrt(log(4) / (1 - 1 / 4))
    exact = erf(radius / sqrt(2)) - erf(radius / (2 * sqrt(2)))
    lower, upper = gaussian_decision_gap_bounds([0.5])
    assert lower < exact < upper


def test_gap_with_gains_close_to_ideal_and_to_zero():
    almost_two = np.nextafter(2.0, 0.0)
    delta = (2 - almost_two) / 2
    bounds = gaussian_decision_gap_bounds([almost_two, 2, 2, 2])
    np.testing.assert_allclose(bounds, [delta**2 / 4, delta / sqrt(2)], rtol=1e-14, atol=0)
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        assert gaussian_decision_gap_bounds([np.nextafter(0.0, 1.0), 2]) == (1, 1)


def test_quantizer_distortion_after_random_input_signs():
    ideal = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
                      [1, 1, -1, -1], [1, -1, -1, 1]]) / 2
    binary = ideal.copy()
    binary[0, 0] *= -1
    signal = np.array([0.5, 1, 0.75, 0.25])
    signs = np.array(list(product([-1, 1], repeat=4)))
    round_up = np.array(list(product([0, 1], repeat=4)))

    def distortions(matrix):
        inverse = np.linalg.inv(matrix)
        total_clipped = total_stochastic = 0.0
        for polarity in signs:
            coefficients = matrix @ (polarity * signal)
            clipped = np.clip(np.round(coefficients), -0.5, 0.5)
            total_clipped += np.linalg.norm(polarity * (inverse @ clipped) - signal)**2

            lower = np.floor(coefficients)
            fraction = coefficients - lower
            probabilities = np.prod(np.where(round_up, fraction, 1 - fraction), axis=1)
            reconstructions = polarity * ((lower + round_up) @ inverse.T)
            total_stochastic += probabilities @ np.sum((reconstructions - signal)**2, axis=1)
        return total_clipped / len(signs), total_stochastic / len(signs)

    clipped, stochastic = distortions(binary)
    ideal_clipped, ideal_stochastic = distortions(ideal)
    largest, *_, smallest = np.linalg.svd(binary, compute_uv=False)
    assert ideal_clipped / largest**2 <= clipped <= ideal_clipped / smallest**2
    mean_variance = np.trace(np.linalg.inv(binary.T @ binary)) / len(binary)
    assert mean_variance == pytest.approx(5 / 2)
    assert ideal_stochastic == pytest.approx(5 / 8)
    assert stochastic == pytest.approx(mean_variance * ideal_stochastic)


@pytest.mark.parametrize("values", [[], 2, [[1, 2]], [-1], [0, np.nan], [np.inf], [1j]])
def test_gap_rejects_invalid_spectra(values):
    with pytest.raises(ValueError, match="singular values"):
        gaussian_decision_gap_bounds(values)
