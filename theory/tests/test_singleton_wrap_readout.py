from itertools import permutations

import pytest

from theory.code.singleton_wrap_readout import audit, build


def physical_rows(word):
    return [[1 - 2 * ((row >> t) & 1) for t in range(word.length)] for row in word.rows]


@pytest.mark.parametrize("sums,first_parity,pivot", [
    ((29, 21, 17, 39), 1, 1),
    ((29, 17, 21, 39), 1, 2),  # Lag A is the source for the later lag A+2.
    ((29, -13, -25, 27), 0, 2),
    ((29, -25, -13, 27), 0, 1),
])
def test_folded_rows_and_entire_upper_half_by_literal_products(sums, first_parity, pivot):
    m = sum(s * s for s in sums) // 4
    word = build(m, sums, first_parity=first_parity, seed=811)
    r = m // 2
    first_zero = (r + 1) // 2
    assert word.pivot == pivot
    assert word.window == r - first_zero + 1
    rows = physical_rows(word)
    assert tuple(map(sum, rows)) == sums
    correlations = tuple(sum(sum(a * b for a, b in zip(row, row[k:] + row[:k]))
                             for row in rows) for k in range(r + 1))
    assert audit(m, word.rows) == (sums, correlations)
    assert correlations[0] == 4 * m
    assert all(value % 8 == 0 for value in correlations[1:first_zero])
    assert correlations[first_zero:] == (0,) * word.window

    # Recover the axes and the reflection mask from the four physical rows.
    centre_first = rows[0][0] != rows[1][0]
    centre_second = rows[2][0] != rows[3][0]
    exceptional = []
    for t in range(1, r + 1):
        mask = rows[0][t] * rows[0][-t]
        assert [row[-t] for row in rows] == [
            mask * rows[0][t], mask * rows[1][t], -mask * rows[2][t], -mask * rows[3][t],
        ]
        first = (rows[0][t] != rows[1][t]) ^ centre_first
        second = (rows[2][t] != rows[3][t]) ^ centre_second
        if first != second:
            exceptional.append(t)
    assert exceptional == [pivot]


def test_signed_permuted_targets_and_seeds():
    totals = (29, 21, 17, 39)
    m = sum(s * s for s in totals) // 4
    for i, order in enumerate(permutations(totals)):
        target = tuple(-s if (i >> k) & 1 else s for k, s in enumerate(order))
        word = build(m, target, first_parity=i % 2, seed=997 + i)
        sums, correlations = audit(m, word.rows)
        assert sums == target
        assert all(value % 8 == 0 for value in correlations[1:])
        assert not any(correlations[-word.window:])
    assert build(m, totals, seed=7) == build(m, totals, seed=7)
    assert build(m, totals, seed=7).rows != build(m, totals, seed=8).rows


def test_input_checks_and_small_mask_capacity():
    with pytest.raises(ValueError, match="positive odd"):
        build(6, (1, 1, 1, 1))
    with pytest.raises(ValueError, match="four odd sums"):
        build(773, (29, 21, 17, 37))
    with pytest.raises(ValueError, match="first_parity"):
        build(773, (29, 21, 17, 39), first_parity=2)
    with pytest.raises(ValueError, match="length too small"):
        build(1, (1, 1, 1, 1))
    with pytest.raises(ValueError, match="row masks"):
        audit(7, (1, 2, 3, 1 << 7))
