from itertools import combinations, product

import numpy as np
import pytest
from sympy import I, Matrix

from theory.code.mixed_conference_pairs import MixedConferencePairs
from theory.tests.test_mixed_conference_completion import fixture


def score(a, b):
    powers = [(u-v) % 4 for u, v in zip(a, b)]
    return powers.count(0)-powers.count(2), powers.count(1)-powers.count(3)


def test_pairs_are_bijective_and_preserve_all_cross_conflicts():
    frame, *_ = fixture()
    paired = MixedConferencePairs(frame)
    pools = [list(paired.row_pairs(c)) for c in range(paired.h)]
    for c, pairs in enumerate(pools):
        assert {u for u, v in pairs} == set(frame.row_candidates(c))
        assert {v for u, v in pairs} == set(frame.row_candidates(c+paired.h))
        assert len(pairs) == 2
        assert all(score(u, v) == (0, 0) for u, v in pairs)
    for left, right in combinations(pools, 2):
        for (x, y), (u, v) in product(left, right):
            a, b = score(x, u)
            assert score(x, v) == score(y, u) == (-a, -b)
            assert score(y, v) == (a, b)


def test_only_basis_pools_used_and_all_squares_recovered(monkeypatch):
    frame, _, _, paley = fixture()
    pools = [tuple(frame.row_candidates(j)) for j in range(8)]
    oracle = {frame.native_rows + words for words in product(*pools)
              if all(score(u, v) == (0, 0) for u, v in combinations(words, 2))}
    assert len(oracle) == 2
    assert tuple(map(tuple, paley)) in oracle
    paired = MixedConferencePairs(frame)
    original = frame.row_candidates
    for basis in ((0,1), (2,3), (1,3), (2,0)):
        assert paired.integral_propagation(basis)
        used = []

        def counted(j):
            used.append(j)
            return original(j)

        monkeypatch.setattr(frame, "row_candidates", counted)
        assert set(paired.completions(basis)) == oracle
        assert used == list(basis)


def test_pair_sum_projection_uses_physical_column_and_both_gauges():
    frame, c, b, _ = fixture()
    p = MixedConferencePairs(frame)
    a = len(c)
    head = Matrix(b[:, :4] + b[:, 4:]).T
    projected = head.row_join(-head*(Matrix(c)-I*Matrix.eye(a))*Matrix(b)/8)
    assert (p._sums-projected).expand().is_zero_matrix
    for u, v in p.row_pairs(0):
        raw = np.array([1, 1j, -1, -1j])[np.array([u,v])]
        np.testing.assert_array_equal(raw.sum(axis=0), np.array(projected[0,:], complex)[0])


def test_nonintegral_pair_sums_stop_before_enumeration(monkeypatch):
    frame, *_ = fixture(perturb=True)
    paired = MixedConferencePairs(frame)
    assert not any(paired.pair_sum_possible(c) for c in range(4))
    assert not paired.integral_propagation()

    def unexpected(_):
        raise AssertionError("pair sum already excludes the frame")

    monkeypatch.setattr(frame, "row_candidates", unexpected)
    assert list(paired.row_pairs(0)) == []
    assert list(paired.completions()) == []
    with pytest.raises(ValueError, match="nonsingular"):
        list(paired.completions((0,3)))
    with pytest.raises(ValueError, match="index"):
        list(paired.row_pairs(4))


def test_two_coupled_conference_switches_preserve_the_canonical_frame():
    frame, _, _, paley = fixture()
    roots = (1, I, -1, -I)
    original = Matrix([[roots[e] for e in row] for row in paley])
    identity = Matrix.eye(14)
    conference = original - I * identity
    supports = ((0, 3), (1, 2))
    paired = Matrix.zeros(14, 2)
    for j, support in enumerate(supports):
        for c in support:
            paired[6+c, j] = 1
            paired[10+c, j] = -1
    reduced = Matrix([[-3, 2], [2, 3]])
    assert conference * paired == paired * reduced
    assert paired.T * paired == 4 * Matrix.eye(2)

    changes = []
    for j, sign in enumerate((1, -1)):
        word = paired.col(j)
        changes.append((sign-I) * word * word.T)
    for change in changes:
        single = original + change
        assert (single * single.H).expand() != 14 * identity
    switched = original + changes[0] + changes[1]
    assert (switched * switched.H).expand() == 14 * identity
    assert set(switched) <= set(roots)
    completions = [Matrix([[roots[e] for e in row] for row in candidate])
                   for candidate in MixedConferencePairs(frame).completions()]
    assert len(completions) == 2 and original in completions and switched in completions
    difference = switched - original
    assert difference.rank() == 2
    assert sum(x != 0 for x in difference) == 32
    assert all(any(difference[c, :]) for c in range(6, 10))

    for square, count in ((original, 14), (switched, 30)):
        mask = np.array([[int(e in (I, -I)) for e in row]
                         for row in square.tolist()])
        outside = mask[6:, 6:]
        graph = (outside[:4, :4] + np.eye(4, dtype=int)) % 2
        assert np.array_equal(graph, graph.T)
        edges = np.triu(graph, 1).sum()
        assert mask.sum() == count == 14 + 8 * edges
