from itertools import product

import pytest

from theory.code.singleton_orientation_lift import (
    _flip_columns, _unused_pools, lift_orientations, lift_unused_orientations,
)
from theory.code.singleton_wrap_readout import audit, build


def tied_spare_axes(length, positive_sites):
    rows = [0] * 4
    for t in range(1, length // 2 + 1):
        mask = 1 if t in positive_sites else -1
        for i, (sign, mirror) in enumerate(zip((1, -1, 1, -1), (mask, -mask, -mask, mask))):
            if sign == -1:
                rows[i] |= 1 << t
            if mirror == -1:
                rows[i] |= 1 << (length - t)
    return tuple(rows)


def flip_physical(length, rows, t, *, occupied=False):
    result = list(rows)
    positive = ((rows[0] >> t) & 1) == ((rows[0] >> (length - t)) & 1)
    pair = (1 << t) | (1 << (length - t))
    for i in ((2, 3) if positive != occupied else (0, 1)):
        result[i] ^= pair
    return tuple(result)


def lag_parity(length, rows):
    _, values = audit(length, rows)
    assert all(v % 8 == 0 for v in values[1:])
    return sum(((v // 8) % 2) << i for i, v in enumerate(values[1:]))


def test_mixed_orientations_return_a_physical_lift_preserving_selected_entries():
    m = 17
    original = tied_spare_axes(m, range(1, 5))
    assert lag_parity(m, original) == 0
    rows = flip_physical(m, flip_physical(m, original, 1), 6)
    assert lag_parity(m, rows)
    result = lift_unused_orientations(m, rows)
    assert result.flip_sites and not result.incompatible_lags
    rebuilt = rows
    for t in result.flip_sites:
        rebuilt = flip_physical(m, rebuilt, t)
    assert result.rows == rebuilt
    sums, correlations = audit(m, result.rows)
    assert sums == audit(m, rows)[0]
    assert all(v % 16 == 0 for v in correlations[1:]) and any(correlations[1:])


def test_dual_lags_have_odd_physical_parity_under_every_orientation():
    m = 9
    rows = tied_spare_axes(m, range(1, 5))
    result = lift_unused_orientations(m, rows)
    assert result.rows is None and not result.flip_sites and result.incompatible_lags
    dual = sum(1 << (s - 1) for s in result.incompatible_lags)
    for flips in product((False, True), repeat=m // 2):
        candidate = rows
        for t, selected in enumerate(flips, 1):
            if selected:
                candidate = flip_physical(m, candidate, t)
        assert (dual & lag_parity(m, candidate)).bit_count() % 2 == 1


def test_all_four_sampler_pools_give_the_literal_single_flip_columns():
    m = 773
    readout = build(m, (29, 17, 21, 39), first_parity=1, seed=811)
    original = readout.rows
    pool_at_site, pools = _unused_pools(m, original)
    assert set(pool_at_site) == {0, 1, 2, 3}
    baseline = lag_parity(m, original)
    columns = tuple(_flip_columns(m, pool_at_site, pools))
    # Exercise both ends of every pool, including reflected lag wraparound.
    for pool in range(4):
        sites = [t for t, idx in enumerate(pool_at_site, 1) if idx == pool]
        for t in (sites[0], sites[-1]):
            assert columns[t - 1] == baseline ^ lag_parity(m, flip_physical(m, original, t))
    result = lift_unused_orientations(m, original)
    assert result.rows is None and result.rank == 382
    dual = sum(1 << (s - 1) for s in result.incompatible_lags)
    assert (dual & baseline).bit_count() % 2 == 1
    assert all((dual & c).bit_count() % 2 == 0 for c in columns)


def test_empty_lag_list_and_invalid_inputs():
    assert lift_unused_orientations(1, (0, 1, 0, 1)).rank == 0
    rows = tied_spare_axes(9, range(1, 5))
    with pytest.raises(ValueError, match="reflection"):
        lift_unused_orientations(9, (rows[0] ^ 2, *rows[1:]))
    with pytest.raises(ValueError, match="divisible by eight"):
        lift_unused_orientations(9, (rows[0] ^ 1, *rows[1:]))
    with pytest.raises(ValueError, match="odd length"):
        lift_unused_orientations(8, rows)


def test_joint_lift_at_the_incompatible_fixed_sign_reference():
    m = 773
    sums = (29, 17, 21, 39)
    rows = build(m, sums, first_parity=1, seed=811).rows
    assert lift_unused_orientations(m, rows).rows is None
    result = lift_orientations(m, rows)
    assert result.rows is not None and result.occupied_flip_sites
    for t in result.occupied_flip_sites:
        rows = flip_physical(m, rows, t, occupied=True)
    for t in result.unused_flip_sites:
        rows = flip_physical(m, rows, t)
    assert rows == result.rows
    physical_sums, correlations = audit(m, rows)
    assert physical_sums == sums
    assert all(value % 16 == 0 for value in correlations[1:])


def test_joint_lift_with_thin_pools_against_every_physical_orientation():
    # The first four sites have positive mask. The first site changes axis
    # between planes. One occupied pool has three distinct column types.
    m = 11
    reference = (64, 328, 1920, 650)
    margins = set()
    realizable = set()
    for choices in product(range(4), repeat=m // 2):
        rows = reference
        for t, choice in enumerate(choices, 1):
            if choice & 1:
                rows = flip_physical(m, rows, t)
            if choice & 2:
                rows = flip_physical(m, rows, t, occupied=True)
        sums, values = audit(m, rows)
        margins.add(sums)
        if all(v % 16 == 0 for v in values[1:]):
            realizable.add(sums)
    assert realizable and margins - realizable
    for sums in margins:
        result = lift_orientations(m, reference, sums)
        assert result.type_counts == (3, 1, 1, 0)
        assert (result.rows is not None) == (sums in realizable)
        if result.rows is not None:
            assert audit(m, result.rows)[0] == sums and lag_parity(m, result.rows) == 0
    assert lift_orientations(m, reference, (m + 2,) * 4).rows is None
