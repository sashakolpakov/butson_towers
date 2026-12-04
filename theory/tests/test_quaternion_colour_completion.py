import numpy as np
import pytest

from theory.code.quaternion_bridge_exact import hamilton, qconj
from theory.code.quaternion_colour_completion import (
    _forced_signs,
    complete_colours,
    hadamard_from_colours,
    sign_candidate,
)


@pytest.mark.parametrize("m", [1, 3, 5, 7, 11, 17])
def test_forced_signs_against_literal_quaternion_congruence(m):
    rng = np.random.default_rng(m)
    lower = np.tril(rng.integers(0, 4, size=(m - 1, m - 1)), k=-1)
    interior = lower + lower.T
    colours = complete_colours(interior)
    assert np.array_equal(colours, colours.T)
    assert not np.bitwise_xor.reduce(colours, axis=1).any()
    signs = _forced_signs(colours)

    # Twice each entry avoids half-integers at the diagonal quaternion.
    units = 2 * np.eye(4, dtype=int)
    reference = units[colours]
    reference[np.diag_indices(m)] = (1, 1, 1, 1)
    for i in range(m):
        for j in range(i):
            for a, b in ((i, j), (j, i)):
                products = [hamilton(x, qconj(y)) for x, y in zip(reference[a], reference[b])]
                gamma4 = sum(sum(p) for p in products)
                assert gamma4 % 8 == 0
                assert signs[b, a] == (-1) ** (int(gamma4) // 8 % 2)
                gram4 = sum(np.asarray(p) * signs[a, k] * signs[b, k]
                            for k, p in enumerate(products))
                assert not (gram4 % 8).any()
                assert sum(gram4) % 16 == 0
    matrix = sign_candidate(interior).astype(np.int64)
    gram_is_exact = np.array_equal(matrix @ matrix.T, 4 * m * np.eye(4 * m))
    assert (hadamard_from_colours(interior) is not None) == gram_is_exact


def test_recovers_previous_quaternion_source_at_length_five():
    twice_w = (1, 1, 1, 1)
    sequence = [(-1, -1, 1, -1), twice_w, (1, 1, -1, -1), (1, 1, -1, -1), twice_w]
    # Left-multiply the known source by w times the conjugate of its diagonal.
    multiplier4 = hamilton(twice_w, qconj(sequence[0]))
    normalized = np.array([hamilton(multiplier4, q) for q in sequence]) // 4
    assert np.array_equal(normalized[0], twice_w)
    assert np.all(np.sum(normalized[1:] ** 2, axis=1) == 4)
    colours = np.array([0, *np.argmax(abs(normalized[1:]), axis=1)])
    indices = np.arange(5)
    interior = colours[(indices[:, None] - indices) % 5][:-1, :-1]
    result = hadamard_from_colours(interior)
    assert result is not None
    exact = result.astype(np.int64)
    assert set(np.unique(exact)) == {-1, 1}
    assert np.array_equal(exact @ exact.T, 20 * np.eye(20))
    assert np.array_equal(exact.T @ exact, 20 * np.eye(20))


def test_rejects_a_colour_graph_with_no_signing_and_invalid_free_edges():
    assert hadamard_from_colours(np.zeros((4, 4), dtype=int)) is None
    for invalid in ([[0]], [[0, 1], [2, 0]], [[1, 0], [0, 0]], [[0, 4], [4, 0]]):
        with pytest.raises(ValueError):
            complete_colours(invalid)
