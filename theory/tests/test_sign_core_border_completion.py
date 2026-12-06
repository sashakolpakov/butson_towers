from itertools import combinations, permutations, product

import numpy as np
import pytest
from sympy import Matrix, eye, ones

from theory.code.scarpis_extension import paley_core
from theory.code.sign_core_border_completion import complete_sign_core


@pytest.mark.parametrize("missing_rows, missing_cols", [
    (0, 0), (0, 5), (5, 0), (1, 7), (3, 4), (4, 3), (5, 5),
    (6, 4), (5, 6), (6, 6), (6, 7), (7, 6), (7, 7),
])
def test_recovers_full_square_from_switched_rectangular_corner(missing_rows, missing_cols):
    n = 12
    donor = np.ones((n, n), dtype=int)
    donor[1:, 1:] = paley_core(n - 1)[0]
    rng = np.random.default_rng(620)
    donor = donor[rng.permutation(n)][:, rng.permutation(n)]
    donor[::2] *= -1
    donor[:, ::3] *= -1
    core = Matrix(donor[:n - missing_rows, :n - missing_cols])
    recovered = complete_sign_core(core, n)
    assert recovered[:core.rows, :core.cols] == core
    assert recovered * recovered.T == n * eye(n)
    assert set(recovered) == {-1, 1}


def test_recovers_shuffled_order_548_paley_corner_with_seven_missing_lines():
    p = 547
    n = p + 1
    residues = np.arange(p, dtype=np.int64)
    character = -np.ones(p, dtype=np.int64)
    character[residues[1:] ** 2 % p] = 1
    donor = np.ones((n, n), dtype=np.int64)
    donor[1:, 1:] = character[(residues[:, None] - residues) % p]
    np.testing.assert_array_equal(donor @ donor.T, n * np.eye(n, dtype=np.int64))

    rng = np.random.default_rng(91)
    kept_rows = rng.permutation(n)[:n - 7]
    kept_columns = rng.permutation(n)[:n - 7]
    corner = donor[np.ix_(kept_rows, kept_columns)]
    recovered = complete_sign_core(corner, n)

    assert isinstance(recovered, Matrix)
    assert recovered.shape == (n, n)
    assert set(recovered) == {-1, 1}
    result = np.asarray(recovered, dtype=np.int64)
    np.testing.assert_array_equal(result[:n - 7, :n - 7], corner)

    # A sign row has squared norm n. Its dot product with another row
    # is n minus twice their Hamming distance.
    packed = np.packbits(result < 0, axis=1)
    words = [int.from_bytes(row.tobytes(), "big") for row in packed]
    assert all((a ^ b).bit_count() == n // 2 for a, b in combinations(words, 2))


def test_every_normalized_three_square_corner_at_order_four():
    balanced = [word for word in product((1, -1), repeat=4) if word[0] == 1 and sum(word) == 0]
    possible = set()
    for rows in permutations(balanced):
        full = Matrix([(1, 1, 1, 1), *rows])
        assert full * full.T == 4 * eye(4)
        possible.add(tuple(full[:3, :3]))
    for middle in product((1, -1), repeat=4):
        core = ones(3)
        core[1:, 1:] = Matrix(2, 2, middle)
        recovered = complete_sign_core(core, 4)
        assert (recovered is not None) == (tuple(core) in possible)
        if recovered is not None:
            assert recovered[:3, :3] == core
            assert recovered * recovered.T == 4 * eye(4)


def test_negative_corner_and_invalid_inputs():
    assert complete_sign_core(ones(7, 7), 12) is None
    for rows, order in (([[1]], 6), ([[1]], 12), ([[0]], 4), ([[1.0]], 4), ([], 4)):
        with pytest.raises(ValueError):
            complete_sign_core(rows, order)
