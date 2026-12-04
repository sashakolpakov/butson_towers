from math import gcd

import pytest

from theory.code.cyclic_lag_switches import coordinate_sums, correlations
from theory.code.sparse_one_hot_correlations import (
    build, choose_unit, cyclic_correlations, dimensions, golay_block_and_correction,
    possible_lags, replay,
)


@pytest.mark.parametrize("b", [8, 16, 64])
def test_literal_negacyclic_kernel_and_golay_identity(b):
    block, correction = golay_block_and_correction(b)
    for parity in range(2):
        assert sum(v is not None for v in correction[parity::2]) % 2 == 1
    for lag in range(b):
        ordinary = sum(s * bsign for (a, s), (c, bsign) in zip(block, block[lag:]) if a == c)
        assert ordinary == (b if lag == 0 else 0)
        wrapped = 0
        for j, (axis, sign) in enumerate(block):
            val = correction[(j + lag) % b]
            if val is not None and val[0] == axis:
                wrapped += sign * val[1] * (-1 if j + lag >= b else 1)
        assert wrapped == 0


@pytest.mark.parametrize("m,roots", [(1601, (-40, 1, 0, 0)), (1603, (-40, 1, 1, -1))])
def test_all_cyclic_lags_and_two_parity_cases(m, roots):
    word, target = build(m, roots)
    assert len(word) == m
    assert coordinate_sums(word) == target
    assert sorted(target) == sorted(roots)
    assert all(axis % 2 == i % 2 for i, (axis, _) in enumerate(word))
    ordinary = correlations(word, range(m))
    assert cyclic_correlations(word) == [ordinary[t] for t in range(m)]
    assert {t for t in range(1, m) if ordinary[t]} <= possible_lags(m)
    b, copies, width = dimensions(m)
    assert len(possible_lags(m)) <= 2 * (width + copies - 2)
    assert 3 * b + 10 <= width < 5 * b + 10


@pytest.mark.parametrize("m,lags", [(8191, (1, 2, 3)), (8193, (3, 9, 27))])
def test_dilation_and_unavoidable_surviving_displacement(m, lags):
    sums, unit, count, largest = replay(m, lags)
    assert gcd(unit, m) == 1 and choose_unit(m, lags) == unit
    assert sum(t*t for t in sums) == m and 0 < count < m - 1
    word, _ = build(m)
    b, copies, _ = dimensions(m)
    assert largest > 0
    assert correlations(word, [10*b])[10*b] == b * (copies - 10)


@pytest.mark.parametrize("m,roots", [(1601, (-40, 1, 0, 0)), (1603, (1, -40, 1, -1))])
def test_flat_word_by_literal_sums_at_every_lag(m, roots):
    from theory.code.sparse_one_hot_correlations import flat_build, flat_support
    word, b, outer, remainder = flat_build(m, roots, seed=8)
    assert coordinate_sums(word) == roots
    j, d = len(outer), b + 1
    width = m - j*d
    gram = correlations(word, range(m))
    allowed = flat_support(m, b, j)
    assert {t for t in range(1, m) if gram[t]} <= allowed
    peak = max(abs(v) for t, v in gram.items() if t)
    coarse_peak = max(abs(sum(x*y for x, y in zip(outer, outer[l:]))) for l in range(1, j))
    assert peak <= 2*d*coarse_peak + width + 2*abs(remainder)
    assert abs(remainder) <= (d-1)//2
    middle = [l for l in range(1, j) if m//3 <= d*l <= m//2 and (j-l)%2]
    assert width < m//3 and m % d and middle
    assert all(abs(gram[d*l]) > d//2 for l in middle)


def test_flat_dilated_composite_replay():
    from theory.code.sparse_one_hot_correlations import flat_replay
    sums, unit, errors, height = flat_replay(16385, (2, 3), seed=9)
    assert sum(s*s for s in sums) == 16385 and gcd(unit, 16385) == 1
    assert 0 < errors < 16384 and 0 < height < 16385
