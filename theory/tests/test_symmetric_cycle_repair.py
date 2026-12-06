import numpy as np
import pytest


def walsh(n):
    return np.array([[1-2*((i & j).bit_count() % 2) for j in range(n)]
                     for i in range(n)], dtype=np.int64)


def support_channels(z, pairs):
    plus = np.array([a for a, _ in pairs])
    minus = np.array([b for _, b in pairs])
    first = z[np.ix_(plus, plus)]
    second = z[np.ix_(plus, minus)]
    assert np.array_equal(z[np.ix_(minus, minus)], first)
    assert np.array_equal(z[np.ix_(minus, plus)], second)
    return (first+second)//2, (first-second)//2


def replace_channel(z, pairs, target):
    sums, original = support_channels(z, pairs)
    assert np.array_equal(target != 0, original != 0)
    out = z.copy()
    for i, (a, b) in enumerate(pairs):
        for j, (c, d) in enumerate(pairs):
            out[a, c] = out[b, d] = sums[i, j] + target[i, j]
            out[a, d] = out[b, c] = sums[i, j] - target[i, j]
    return out


def full_support_fixture():
    source = walsh(8)
    pairs = [(1, 2), (5, 6)]
    _, weighing = support_channels(source, pairs)
    return replace_channel(source, pairs, np.ones((2, 2), dtype=np.int64)), pairs, weighing


def one_zero_fixture():
    weighing = np.array([[0, 1, 1, 1], [1, 0, -1, 1], [1, -1, 1, 0], [1, 1, 0, -1]])
    bad = np.array([[0, -1, -1, -1], [-1, 0, -1, -1], [-1, -1, 1, 0], [-1, -1, 0, 1]])
    sums = (weighing == 0).astype(np.int64)
    sums[0, 0] = -1
    mixing = walsh(4)
    clean = -(mixing.T @ sums @ mixing)//2
    couples = np.repeat(mixing, 2, axis=0)
    pairs = [(2*i, 2*i+1) for i in range(4)]
    paired = np.kron(sums, np.ones((2, 2), dtype=np.int64)) + np.kron(bad, [[1, -1], [-1, 1]])
    source = np.block([[paired, couples], [couples.T, clean]])
    return source, pairs, weighing


@pytest.mark.parametrize("fixture", [full_support_fixture, one_zero_fixture])
def test_exact_weighing_repairs_with_the_kernel_fixed(fixture):
    z, pairs, weighing = fixture()
    n = len(z)
    defect = z @ z - n*np.eye(n, dtype=np.int64)
    assert set(np.unique(z)) == {-1, 1}
    assert np.array_equal(z, z.T)
    assert np.all(defect.sum(axis=1) == 0)
    active = np.flatnonzero((defect != 0).any(axis=1))
    assert n//2 <= len(active) < 3*n/4
    assert np.all(np.count_nonzero(defect[active], axis=1) == 2)
    assert set(active) == {v for pair in pairs for v in pair}
    assert all(np.array_equal(defect[a], -defect[b]) and defect[a, b] == 0 for a, b in pairs)
    _, u = support_channels(z, pairs)
    assert np.all(np.diag(u @ u) == n//4)
    assert np.all(np.count_nonzero(u == 0, axis=1) == len(pairs)-n//4)
    assert np.array_equal(weighing.T @ weighing, (n//4)*np.eye(len(pairs)))

    for row_sign in (1, -1):
        target = weighing.copy()
        target[0] *= row_sign
        repaired = replace_channel(z, pairs, target)
        assert set(np.unique(repaired)) == {-1, 1}
        assert np.array_equal(repaired.T @ repaired, n*np.eye(n))
        assert np.array_equal(repaired, repaired.T) == (row_sign == 1)
        delta = repaired-z
        assert all(np.all(delta[:, a]+delta[:, b] == 0) for a, b in pairs)
        assert np.all(delta[:, np.setdiff1d(np.arange(n), active)] == 0)


def test_six_cycle_meets_but_does_not_cross_the_three_quarters_bound():
    masks = [0x1E, 0x55, 0x87, 0x99, 0x7B, 0x30, 0x12, 0x0C]
    seed = np.array([[2*((r >> j) & 1)-1 for j in range(8)] for r in masks])
    gauge = np.array([1, 1, 1, 1, 1, -1, 1, -1])
    z = seed*gauge[:, None]*gauge[None, :]
    defect = z @ z-8*np.eye(8, dtype=np.int64)
    assert np.all(defect.sum(axis=1) == 0)
    cycle = [0, 6, 5, 2, 4, 7]
    active = np.flatnonzero((defect != 0).any(axis=1))
    assert set(active) == set(cycle)
    assert all(defect[i, j] != 0 for i, j in zip(cycle, cycle[1:]+cycle[:1]))
    assert np.all(np.count_nonzero(defect[active], axis=1) == 2)
    clean = np.setdiff1d(np.arange(8), active)
    for side in (cycle[::2], cycle[1::2]):
        sums = z[side].sum(axis=0)
        assert np.all(abs(sums[clean]) == 3)
        assert np.all(abs(sums[active]) == 1)


def test_nonsymmetric_repair_with_independent_row_and_column_pairs():
    seed, pairs, target = one_zero_fixture()
    n = len(seed)
    column_order = np.roll(np.arange(n), 3)
    column_positions = np.argsort(column_order)
    column_pairs = [(column_positions[a], column_positions[b]) for a, b in pairs]
    source = seed[:, column_order]
    assert not np.array_equal(source, source.T)
    row_defect = source @ source.T - n * np.eye(n, dtype=np.int64)
    col_defect = source.T @ source - n * np.eye(n, dtype=np.int64)
    assert np.all(row_defect.sum(axis=1) == 0)
    assert np.all(col_defect.sum(axis=1) == 0)
    assert all(np.array_equal(row_defect[a], -row_defect[b]) for a, b in pairs)
    assert all(np.array_equal(col_defect[a], -col_defect[b]) for a, b in column_pairs)

    repaired = source.copy()
    for i, (a, b) in enumerate(pairs):
        for j, (c, d) in enumerate(column_pairs):
            block = source[np.ix_((a, b), (c, d))]
            assert np.array_equal(block, block[::-1, ::-1])
            mean = (block[0, 0] + block[0, 1]) // 2
            assert (mean == 0) == (target[i, j] != 0)
            repaired[np.ix_((a, b), (c, d))] = mean + target[i, j] * np.array([[1, -1], [-1, 1]])
    assert np.all(abs(repaired) == 1)
    assert np.array_equal(repaired @ repaired.T, n * np.eye(n, dtype=np.int64))
    assert np.array_equal(repaired.T @ repaired, n * np.eye(n, dtype=np.int64))
    difference = repaired - source
    assert all(np.all(difference[:, c] + difference[:, d] == 0) for c, d in column_pairs)


def test_twelve_cycle_has_an_irrational_eigenvalue_even_with_a_rational_first_mode():
    k = 6
    eye = np.eye(k, dtype=np.int64)
    cross = eye - np.roll(eye, 1, axis=1)
    square = cross @ cross.T
    # The two displayed integer vectors are real cosine modes. The associated
    # symmetric cycle defect has singular values 1 and sqrt(3), respectively.
    first = np.array([2, 1, -1, -2, -1, 1])
    second = np.array([2, -1, -1, 2, -1, -1])
    assert np.array_equal(square @ first, first)
    assert np.array_equal(square @ second, 3 * second)
