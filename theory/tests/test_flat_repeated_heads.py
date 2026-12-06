from itertools import product

import numpy as np


def normalized_paley(prime):
    residues = np.arange(1, prime) ** 2 % prime
    character = np.full(prime, -1, dtype=np.int16)
    character[residues] = 1
    labels = np.arange(prime)
    core = character[(labels[None, :] - labels[:, None]) % prime]
    matrix = np.ones((prime + 1, prime + 1), dtype=np.int16)
    matrix[1:, 1:] = core
    return matrix


def test_three_independent_flat_rows_repeat_native_heads():
    walsh = np.ones((1, 1), dtype=np.int16)
    for _ in range(3):
        walsh = np.block([[walsh, walsh], [walsh, -walsh]])
    paley = normalized_paley(83)
    tail_bank = np.kron(walsh, paley)
    heads = normalized_paley(571)
    anchors = [(1, 1), (2, 2), (3, 3)]
    ordinary = [(a, s) for a in (0, 4, 5, 6, 7) for s in range(4, 84)]
    labels = anchors + ordinary
    heads = heads[1:len(labels) + 1]
    tails = tail_bank[[84 * a + s for a, s in labels]]
    native = np.column_stack((heads, tails))
    width = native.shape[1]
    assert width == 1244
    assert np.array_equal(native @ native.T, width * np.eye(len(native)))

    patterns, counts = np.unique(paley[[1, 2, 3]].T, axis=0, return_counts=True)
    common = patterns[np.argmax(counts)]
    reservoir = np.flatnonzero(np.all(paley[[1, 2, 3]].T == common, axis=1))
    assert len(reservoir) >= 6
    pools = []
    for i, (_, s) in enumerate(anchors):
        options = []
        for column in reservoir[2 * i:2 * i + 2]:
            changed = np.zeros((8, 84), dtype=bool)
            changed[:, column] = True
            changed[i, paley[s] != common[i]] = True
            assert np.sum(changed) == (len(tail_bank) - heads.shape[1]) // 2
            word = np.concatenate((heads[i], np.where(changed.ravel(), tails[i], -tails[i])))
            assert np.array_equal(word[:heads.shape[1]], native[i, :heads.shape[1]])
            assert not np.any(native @ word)
            options.append(word)
        assert not np.array_equal(*options)
        pools.append(options)

    for selection in product(*pools):
        selected = np.stack(selection)
        assert np.array_equal(selected @ selected.T, width * np.eye(3))
