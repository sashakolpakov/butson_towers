import numpy as np
import pytest

from theory.code.symmetric_mod16 import _columns, _fold


@pytest.mark.parametrize("length", [800001, 800003])
def test_integer_slopes_for_sets_of_prescribed_lags(length):
    rng = np.random.default_rng(length)
    cutoff = 13 * length // 100
    half = pow(2, -1, length)
    indices = np.arange(12)
    first = 73 * length // 1000 + 8 * indices
    offset = 16 * (length // 32000)
    second = 2 * first[0] + offset + 3 + 16 * indices
    lags = np.array([1, 3, 4, 6])
    shifts = offset + 16 * lags
    baseline = rng.integers(2, size=length // 2 + 1, dtype=np.int8)
    baseline[0] = 0

    def columns_at(sites, bits):
        folded = _fold(sites, length)
        halfway = _fold(folded * half, length)
        y = (folded > 0) & (folded <= cutoff)
        axis = bits[_fold(folded - 1, length)] ^ bits[_fold(folded + 1, length)]
        eta = bits[_fold(halfway - 1, length)] ^ bits[_fold(halfway + 1, length)]
        eta ^= (halfway > 0) & (halfway <= cutoff)
        for distance in (1, cutoff, cutoff + 1):
            eta ^= bits[_fold(folded - distance, length)] ^ bits[_fold(folded + distance, length)]
        columns = _columns(axis, 1 - 2 * eta, y, length)
        columns[folded == 0] = 1
        return columns

    def measure_slopes(flips):
        bits = baseline.copy()
        bits[first[flips]] ^= 1
        slopes = []
        for switch in second:
            support = np.array([2 * switch - 2, 2 * switch + 2,
                                switch - 1, switch + 1, switch - cutoff, switch + cutoff,
                                switch - cutoff - 1, switch + cutoff + 1])
            sites = np.r_[support, -support]
            adjacent = sites[:, None] + shifts
            opposite = sites[:, None] - shifts
            assert not np.isin(_fold(adjacent, length), _fold(sites, length)).any()
            neighbours = columns_at(adjacent, bits) + columns_at(opposite, bits)
            before = columns_at(sites, bits)
            bits[switch] ^= 1
            delta = columns_at(sites, bits) - before
            bits[switch] ^= 1
            change = np.sum(delta[:, None, :] * neighbours, axis=(0, 2))
            assert np.all(change % 16 == 0)
            slopes.append(change // 16)
        return np.asarray(slopes)

    initial = measure_slopes(np.array([], dtype=int))
    changes = []
    for i in indices:
        difference = measure_slopes([i]) - initial
        np.testing.assert_array_equal(abs(difference), indices[:, None] - lags == i)
        changes.append(difference)
    for _ in range(3):
        selected = rng.choice(indices, size=5, replace=False)
        np.testing.assert_array_equal(measure_slopes(selected), initial + np.sum(np.array(changes)[selected], axis=0))
