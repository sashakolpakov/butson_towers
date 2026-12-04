import numpy as np
import pytest

from theory.code.symmetric_mod16 import _candidate_changes, _columns, _fold, _start, _switch_sites, _targets, build


@pytest.mark.parametrize("sums", [(29, 17, 21, 39), (-91, 79, 65, -43)])
def test_literal_quartet_with_all_prescribed_sums(sums):
    witness = build(sums)
    assert witness is not None and witness.switches > 0
    m = witness.length
    rows = np.array([[1 - 2 * ((word >> t) & 1) for t in range(m)] for word in witness.rows])
    np.testing.assert_array_equal(rows[:, 1:], rows[:, :0:-1])
    np.testing.assert_array_equal(rows.sum(axis=1), sums)
    correlations = [int(np.sum(rows * np.roll(rows, k, axis=1))) for k in range(1, m // 2 + 1)]
    assert sum(correlations) == 0 and all(v % 16 == 0 for v in correlations)
    assert any(correlations)


def test_forced_axis_signs_agree_with_literal_group_ring_product():
    m = 773
    z, targets, _ = _targets(m, (29, 17, 21, 39))
    endpoint = 100 + int((z[2] + z[3]) % 2)
    s = np.arange(m // 2 + 1)
    y = ((s > 0) & (s <= endpoint)).astype(int)
    x, positive, twisted, residual = _start(m, endpoint, s, y, targets, 234)
    circle = _fold(np.arange(m), m)
    xy = np.convolve(x[circle], y[circle])
    xy[:m-1] += xy[m:]
    half = _fold(s * pow(2, -1, m), m)
    eta = (x[half] + xy[s] + y[half]) % 2
    np.testing.assert_array_equal(positive, 1 - 2*eta)
    np.testing.assert_array_equal(twisted, 1 - 2*(eta ^ x))
    assert np.all(residual % 4 == 0)


def test_length_and_finite_failure():
    with pytest.raises(ValueError, match="four odd row sums"):
        build((2, 7, 9, -3))
    assert build((1, -1, 1, -1)) is None
    with pytest.raises(ValueError, match="zero modulo"):
        build((29, 17, 21, 39), zero_shifts=[773])
    with pytest.raises(ValueError, match="attempts must be positive"):
        build((29, 17, 21, 39), zero_shifts=[1], attempts=0)


@pytest.mark.parametrize("m", [16381, 16401])
def test_two_bit_mixed_difference_changes_one_target_correlation(m):
    cutoff = (13*m) // 100
    step, rank = 16, 2
    t = 73*m // 1000
    u = 2*t + rank*step + 3
    shift_list = [step*i for i in range(1, 5)]
    rng = np.random.default_rng(51)
    v = rng.integers(2, size=m // 2 + 1)
    v[0] = 0
    times = np.arange(m)
    positive_index = np.minimum(times, (-times) % m)
    y = ((positive_index > 0) & (positive_index <= cutoff)).astype(int)
    half = times * pow(2, -1, m) % m

    def literal_statistics(flip_t, flip_u):
        bits = v.copy()
        bits[t] ^= flip_t
        bits[u] ^= flip_u
        circular = bits[positive_index]
        x = np.roll(circular, 1) ^ np.roll(circular, -1)
        extended = np.concatenate([x[-cutoff:], x, x[:cutoff]])
        prefix = np.concatenate([[0], np.cumsum(extended)])
        width = 2*cutoff + 1
        xy = (prefix[width:] - prefix[:-width] - x) % 2
        eta = x[half] ^ y[half] ^ xy
        labels = x + 2*y
        sign = 1 - 2*((m//2 + (labels != 0) + eta) % 2)
        rows = np.array([sign * (1 - 2*(labels == i)) for i in range(4)])
        rows[:, 0] = 1
        correlations = [np.sum(rows * np.roll(rows, k, axis=1)) for k in shift_list]
        return np.concatenate([rows.sum(axis=1), correlations])

    difference = (literal_statistics(1, 1) - literal_statistics(1, 0)
                  - literal_statistics(0, 1) + literal_statistics(0, 0))
    np.testing.assert_array_equal(abs(difference), [0, 0, 0, 0, 0, 16, 0, 0])


def test_sparse_moves_equal_full_cyclic_differences_including_internal_edges():
    m = 773
    z, targets, _ = _targets(m, (29, 17, 21, 39))
    endpoint = 100 + int((z[2] + z[3]) % 2)
    sites = np.arange(m // 2 + 1)
    y = ((sites > 0) & (sites <= endpoint)).astype(int)
    axis, signs, _, _ = _start(m, endpoint, sites, y, targets, 67)
    columns = _columns(axis, signs, y, m)
    columns[0] = 1
    _, all_sites = _switch_sites(m, y, whole_cycle=True)
    positions = all_sites.T[[0, 40, -1]]
    p, q = positions[0, :2]
    shifts = (1, m // 2, int(2*p % m), int((p + q) % m), int(abs(p - q)))
    predicted = _candidate_changes(m, axis, signs, y, columns, positions, shifts)

    def physical_stats(words):
        literal = np.concatenate([words, words[:0:-1]])
        corrs = [np.sum(literal * np.roll(literal, k, axis=0)) for k in shifts]
        return np.concatenate([literal.sum(axis=0), corrs])

    baseline = physical_stats(columns)
    for i, support in enumerate(positions):
        new_axes, new_signs = axis.copy(), signs.copy()
        new_axes[support[-2:]] ^= 1
        new_signs[support] *= -1
        after = _columns(new_axes, new_signs, y, m)
        after[0] = 1
        np.testing.assert_array_equal(physical_stats(after) - baseline,
                                      predicted[i] * np.array([4]*4 + [16]*len(shifts)))


def test_prescribed_correlations_include_shift_of_order_three():
    sums = (37, 51, 65, 71)
    m = 3309
    shifts = [1, 3, 5, 11, m // 3]
    initial = build(sums)
    witness = build(sums, zero_shifts=[-1, m + 3, 5, 11, m // 3, -5])
    assert initial is not None and witness is not None
    assert initial.length == witness.length == m and witness.switches > initial.switches

    def literal(word):
        return [1 - 2 * ((word >> t) & 1) for t in range(m)]

    for quartet, expected in ((initial, [160, -464, 352, 448, 80]), (witness, [0]*5)):
        words = np.array([literal(word) for word in quartet.rows])
        np.testing.assert_array_equal(words.sum(axis=1), sums)
        np.testing.assert_array_equal(words[:, 1:], words[:, :0:-1])
        actual = [np.sum(words * np.roll(words, k, axis=1)) for k in shifts]
        np.testing.assert_array_equal(actual, expected)
