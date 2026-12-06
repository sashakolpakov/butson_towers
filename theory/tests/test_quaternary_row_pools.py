from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product

import numpy as np
import pytest

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.quaternary_row_pools import (
    prepare_quaternary_row_pool,
    quaternary_row_pool_conflicts,
    select_quaternary_row_pools,
)


def direct_inner(left, right):
    return sum((1, 1j, -1, -1j)[(p-q) % 4] for p, q in zip(left, right))


def imag_mask(row):
    return sum(int(e % 2) << i for i, e in enumerate(row[1:]))


def test_every_independent_next_mask_and_exact_prefix_at_width_six():
    first = (0,)*6
    # All 4^5 dephased rows are searched independently of GF(2) parity.
    rows = [first[:1]+w for w in product(range(4), repeat=5) if not direct_inner(first, first[:1]+w)]
    masks = defaultdict(set)
    neighbours = {row: {other for other in rows if not direct_inner(row, other)} for row in rows}
    for row in rows:
        masks[imag_mask(row)].add(row)

    tested = [0]*4
    def visit(nonfirst, eligible, span):
        prefix = (first, *nonfirst)
        previous = [imag_mask(row) for row in nonfirst]
        for bits in range(1, 32):
            if bits.bit_count() % 2 or bits in span or any(not (a & bits).bit_count() % 2 for a in previous):
                continue
            pool = prepare_quaternary_row_pool(prefix, bits)
            assert set(pool.eligible_rows()) == eligible.intersection(masks[bits])
            assert len(set(pool.parity_signs())) == pool.signs.count == 2**(6-len(prefix)-2)
            tested[len(nonfirst)] += 1
        if len(nonfirst) == 3:
            return
        # Orthogonality and the sign equations are invariant under permutation
        # of the nonfirst prefix rows. Visit each unordered prefix only once.
        for row in eligible:
            b = imag_mask(row)
            if b not in span and (not nonfirst or row > nonfirst[-1]):
                visit(nonfirst+(row,), eligible & neighbours[row], span | {v ^ b for v in span})
    visit((), set(rows), {0})
    assert tested == [15, 720, 2160, 1440]


def dephased_paley(prime):
    raw = paley_quaternary_donor(prime)
    return (raw - raw[0, :] - raw[:, :1] + raw[0, 0]) % 4


def test_width_14_pools_against_all_signs_and_exact_conflict_counts():
    square = dephased_paley(13)
    prefix = square[:9]
    sign_rows = ((np.arange(1 << 13)[:, None] >> np.arange(13)) & 1)
    real, imag = np.array([1, 0, -1, 0]), np.array([0, 1, 0, -1])
    pools = []
    for known in square[9:]:
        mask = tuple(known[1:] % 2)
        pool = prepare_quaternary_row_pool(prefix, mask)
        assert pool.signs.count == 8
        obtained = tuple(pool.eligible_rows())
        trial = np.column_stack((np.zeros(len(sign_rows), dtype=int), mask + 2*sign_rows))
        tr, ti = real[trial], imag[trial]
        pr, pi = real[prefix], imag[prefix]
        keep = np.all((tr @ pr.T + ti @ pi.T == 0) & (ti @ pr.T - tr @ pi.T == 0), axis=1)
        assert set(obtained) == set(map(tuple, trial[keep]))
        assert tuple(known) in obtained
        pools.append(obtained)
    report = quaternary_row_pool_conflicts(pools)
    for i, j in combinations(range(len(pools)), 2):
        count = sum(bool(direct_inner(a, b)) for a, b in product(pools[i], pools[j]))
        assert report.probabilities[i][j] == Fraction(count, len(pools[i])*len(pools[j]))
    assert report.position_sums == tuple(map(sum, report.probabilities))


def test_late_width_30_pool_visits_only_64_parity_assignments():
    square = dephased_paley(29)
    for known in square[22:]:
        pool = prepare_quaternary_row_pool(square[:22], imag_mask(known))
        assert pool.signs.count == 64 and tuple(known) in set(pool.eligible_rows())


def test_empty_pools_and_rational_conflict_with_repeated_entries():
    a, b = (0, 0), (0, 2)
    report = quaternary_row_pool_conflicts([[a, a, b], [b], [a, b]])
    assert report.position_sums == (Fraction(5, 6), Fraction(5, 6), Fraction(1))
    assert not report.meets_quarter_bound
    admissible = [prepare_quaternary_row_pool([(0,)*6], mask).eligible_rows() for mask in (3, 5)]
    conflicts = quaternary_row_pool_conflicts(admissible)
    assert conflicts.sizes == (6, 6) and conflicts.position_sums == (Fraction(2, 3),)*2
    passing = quaternary_row_pool_conflicts([[a], [b]])
    assert passing.meets_quarter_bound and passing.position_sums == (0, 0)
    empty = quaternary_row_pool_conflicts([[a], [], []])
    assert empty.empty_positions == (1, 2) and empty.probabilities is None
    assert empty.position_sums is None and not empty.meets_quarter_bound


def test_reject_invalid_prefixes_masks_and_dependent_admissible_masks():
    n = 6
    first = (0,)*n
    for mask in (0, 1, 32, [1, 1], [0, 0, 0, 2, 0]):
        with pytest.raises(ValueError):
            prepare_quaternary_row_pool([first], mask)
    square = dephased_paley(5)
    with pytest.raises(ValueError, match="linearly independent"):
        prepare_quaternary_row_pool(square[:3], imag_mask(square[1]) ^ imag_mask(square[2]))
    with pytest.raises(ValueError, match="odd number"):
        prepare_quaternary_row_pool(square[:2], imag_mask(square[1]))
    with pytest.raises(ValueError, match="first row and first column"):
        prepare_quaternary_row_pool([[1]*n], 3)
    with pytest.raises(ValueError, match="orthogonal"):
        prepare_quaternary_row_pool([first, first], 3)
    with pytest.raises(ValueError, match="two missing"):
        prepare_quaternary_row_pool(square[:5], 3)
    with pytest.raises(ValueError, match="common width"):
        quaternary_row_pool_conflicts([[(0, 0)], [], [(0,)]])


def test_selector_repairs_a_tied_mode_across_phase_representatives():
    donor = dephased_paley(13)
    a, b, c, d, e = donor[9:]
    prefix = (donor[:9] + 1) % 4
    pools = [[a, (a + 1) % 4, b, (b + 3) % 4], [(a + 2) % 4, a, c, d], [e]]
    result = select_quaternary_row_pools(prefix, pools)
    assert result.conflicts.position_sums == (Fraction(1, 4), Fraction(1, 4), 0)
    assert result.frame == tuple(map(tuple, prefix)) + tuple(map(tuple, (a, c, e)))
    assert result.square[:len(result.frame)] == result.frame
    assert len(result.square) == 14
    assert all(not direct_inner(p, q) for p, q in combinations(result.square, 2))


def test_selector_filters_pinned_conflicts_and_selects_three_light_pools():
    donor = dephased_paley(13)
    a, b, c, d, e, f, g = donor[7:]
    # Each light pool has three distinct modes of weight 1/3. All three
    # pool pairs overlap, and each pair spends 1/9 of both incident budgets.
    result = select_quaternary_row_pools(donor[:7], [[a], [b, c, d], [b, e, f], [c, e, g]])
    assert result.conflicts.position_sums == (0,) + (Fraction(2, 9),) * 3
    assert result.frame[7:] == tuple(map(tuple, (a, b, e, c)))
    assert len(result.square) == 14 and result.square[:11] == result.frame
    assert all(not direct_inner(p, q) for p, q in combinations(result.square, 2))

    result = select_quaternary_row_pools(donor[:7], [[a], [a, b, c, d]])
    assert result.conflicts.position_sums == (Fraction(1, 4),) * 2
    assert result.frame[7:] == tuple(map(tuple, (a, b))) and result.square is None


def test_selector_returns_only_diagnostics_on_missed_certificate_and_validates_inputs():
    a, b = (0, 0), (0, 2)
    # The compatible pair (a,b) exists even though its pools miss the bound.
    missed = select_quaternary_row_pools([], [[a], [a, b]], width=2)
    assert missed.conflicts.position_sums == (Fraction(1, 2),) * 2
    assert missed.frame is None and missed.square is None
    empty = select_quaternary_row_pools([], [[], [a]], width=2)
    assert empty.frame is None and empty.conflicts.empty_positions == (0,)
    assert len(select_quaternary_row_pools([], [], width=2).square) == 2
    with pytest.raises(ValueError, match="width"):
        select_quaternary_row_pools([a], [[(0,)]])
    with pytest.raises(ValueError, match="perpendicular"):
        select_quaternary_row_pools([a], [[a]])
    with pytest.raises(ValueError, match="0..3"):
        select_quaternary_row_pools([a], [[(0, 4)]])


def test_light_pool_search_skips_a_first_line_that_blocks_the_entire_next_pool():
    walsh = [tuple(2 * ((i & j).bit_count() % 2) for j in range(8)) for i in range(8)]
    # This quadratic sign word has a nonzero coefficient on each of the
    # first four Walsh words. Each other line in its pool misses all four.
    first = tuple(2 * ((j & 3) == 3) for j in range(8))
    assert all(direct_inner(first, row) for row in walsh[:4])
    result = select_quaternary_row_pools(
        [], [[first, *walsh[4:7]], walsh[:4], [walsh[7]]], width=8
    )
    assert result.conflicts.position_sums == (Fraction(1, 4), Fraction(1, 4), 0)
    assert result.frame == (walsh[4], walsh[0], walsh[7])


@pytest.mark.parametrize("groups", [1, 2])
def test_weighted_selector_uses_the_exhaustive_minimum_number_of_third_choices(groups):
    # Three pools share their two heaviest lines. Each triple requires at
    # least one exception, and the two triples have disjoint Walsh supports.
    n = 32
    walsh = [tuple(2 * ((i & j).bit_count() % 2) for j in range(n)) for i in range(n)]
    pools, labels = [], []
    for group in range(groups):
        base = 11 * group
        for j in range(3):
            ids = (base, base + 1, *(base + 2 + 3*j + h for h in range(3)))
            labels.append(ids)
            pools.append([walsh[i] for i, weight in zip(ids, (3, 3, 2, 2, 2))
                          for _ in range(weight)])
    best = min(sum(a not in pool[:2] for a, pool in zip(draw, labels))
               for draw in product(*labels) if len(set(draw)) == len(draw))
    assert best == groups
    result = select_quaternary_row_pools(walsh[11*groups:], pools, width=n)
    assert result.conflicts.position_sums == (Fraction(1, 4),) * (3 * groups)
    chosen = tuple(walsh.index(row) for row in result.frame[-len(pools):])
    assert len(set(chosen)) == len(chosen)
    assert all(row in pool for row, pool in zip(chosen, labels))
    assert sum(row not in pool[:2] for row, pool in zip(chosen, labels)) == best


def test_weighted_selector_handles_both_original_modes_blocked_by_a_pinned_row():
    walsh = [tuple(2 * ((i & j).bit_count() % 2) for j in range(32)) for i in range(32)]
    fixed = tuple(2 * ((j & 3) == 3) for j in range(32))
    pools = [[fixed], [walsh[0], walsh[0], walsh[1], walsh[1], *walsh[4:18]],
             [walsh[18], walsh[18], walsh[19], walsh[19], walsh[20]]]
    result = select_quaternary_row_pools(walsh[21:], pools)
    assert result.conflicts.position_sums == (Fraction(2, 9), Fraction(2, 9), 0)
    first, second, third = result.frame[-3:]
    assert first == fixed and second in walsh[4:18] and third in walsh[18:20]
    assert all(not direct_inner(a, b) for a, b in combinations(result.frame, 2))
