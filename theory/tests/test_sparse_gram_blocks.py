from math import comb

import numpy as np

from theory.code.sparse_gram_blocks import paley_control


def test_order_84_literal_pair_counts():
    matrix = paley_control()
    assert matrix.shape == (84, 84)
    assert set(np.unique(matrix)) == {-1, 1}
    assert not np.array_equal(matrix, matrix.T)
    for gram in (matrix @ matrix.T, matrix.T @ matrix):
        assert np.array_equal(np.diag(gram), np.full(84, 84))
        assert np.all(gram[:64, 64:] == 0)
        for i, j in zip(*np.triu_indices(64, 1)):
            if i % 8 != j % 8:
                assert gram[i, j] == 0
        upper = gram[np.triu_indices(84, 1)]
        assert np.all(upper % 8 == 0)
        assert np.count_nonzero(np.triu(gram[:64, :64], 1)) == 224
        assert np.count_nonzero(np.triu(gram[64:, 64:], 1)) == 138
        assert np.count_nonzero(upper) == 362 <= 8 * comb(8, 2) + comb(20, 2)


def test_first_even_layer_forces_every_within_group_top_pair():
    from theory.code.scarpis_extension import paley_core

    n, s, k, d = 88, 8, 8, 24
    skew_core, _ = paley_core(d - 1)
    library = np.column_stack((np.ones(k, dtype=int), skew_core[:k]))
    assert np.all(library.sum(axis=1) == 0)
    assert np.array_equal(library @ library.T, d * np.eye(k))
    walsh = np.array([[(-1) ** (i & j).bit_count() for j in range(k)] for i in range(k)])
    outer = np.array([[1 if (i-j) % s in (0, 1, 4, 7) else -1
                       for j in range(s)] for i in range(s)])
    bridge = np.tile(library, (s, 1))
    full = np.block([[np.kron(outer, walsh), bridge],
                     [bridge.T, np.ones((d, d), dtype=int)]])
    assert n == s*k + d and n % 16 == 8
    gram = full @ full.T
    assert np.array_equal(gram, full.T @ full)
    assert not gram[:s*k, s*k:].any()
    assert np.array_equal(gram[:s*k, :s*k], np.kron(k * (outer @ outer) + d, np.eye(k)))
    assert np.count_nonzero(np.triu(gram[:s*k, :s*k], 1)) == k * comb(s, 2)
