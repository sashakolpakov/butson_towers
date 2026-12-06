from itertools import combinations, product

import numpy as np
import pytest

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.walsh_block_sections import prepare_walsh_block_sections


def cartesian(exponents):
    return tuple(np.array(table, dtype=np.int32)[exponents]
                 for table in ((1, 0, -1, 0), (0, 1, 0, -1)))


def gram(left, right):
    x, y = left
    u, v = right
    return x @ u.T + y @ v.T, y @ u.T - x @ v.T


def test_every_quaternary_head_and_free_phase_in_three_slots():
    # H_2 with nonreal row and column phases. The remainder is C_6+iI.
    donor = np.array([[1, 2], [2, 1]])
    remainder = paley_quaternary_donor(5)
    plan = prepare_walsh_block_sections(donor, remainder, 3, 4)
    assert plan.slot_count == 3 and plan.free_block_count == 2
    assert plan.native.shape == (2, 22)
    np.testing.assert_array_equal(plan.native[:, :2], donor)
    np.testing.assert_array_equal(plan.native[:, -6:], remainder[:2])
    native = cartesian(plan.native)
    re, im = gram(native, native)
    np.testing.assert_array_equal(re, 22 * np.eye(2, dtype=int))
    assert not im.any()

    assignments = list(product(range(4), repeat=4))
    row_phases = cartesian(np.array(assignments))
    phases_re, phases_im = gram(row_phases, row_phases)
    pools = []
    for slot in range(3):
        rows = np.stack([plan.row(slot, p[:2], p[2:]) for p in assignments])
        np.testing.assert_array_equal(rows[:, :2], np.array(assignments)[:, :2])
        np.testing.assert_array_equal(rows[:, -6:], np.tile(remainder[2 + slot], (256, 1)))
        assert len(np.unique(rows, axis=0)) == 256
        pool = cartesian(rows)
        assert all(not part.any() for part in gram(pool, native))
        re, im = gram(pool, pool)
        # Scalar phases are independent even on blocks occupied by the
        # heads. Same-slot scores have real part 2 mod 4 at this width.
        np.testing.assert_array_equal(re, 6 + 4 * phases_re)
        np.testing.assert_array_equal(im, 4 * phases_im)
        assert np.all(re % 4 == 2)
        pools.append(pool)
    for i, j in combinations(range(3), 2):
        # Includes all duplicate heads, and every assignment of free phases.
        assert all(not part.any() for part in gram(pools[i], pools[j]))


def test_four_slots_and_large_remainder_conflict_bound():
    donor = [[0, 0], [0, 2]]
    # Here R=42 > gL=32, so even the smallest real same-slot score
    # achieved by opposite phases on every block is strictly positive.
    remainder = paley_quaternary_donor(41)
    plan = prepare_walsh_block_sections(donor, remainder[:6], 4, 4, walsh_width=8)
    head = (3, 1)
    choices = [plan.row(i, head, ((i + 1) % 4, i % 4)) for i in range(4)]
    frame = np.vstack((plan.native, *choices))
    re, im = gram(cartesian(frame), cartesian(frame))
    np.testing.assert_array_equal(re, 74 * np.eye(6, dtype=int))
    assert not im.any()
    opposite = plan.row(2, (1, 3), (1, 0))
    re, im = gram(cartesian(choices[2]), cartesian(opposite))
    assert (re, im) == (42 - 32, 0)
    np.testing.assert_array_equal(plan.row(0, head), plan.row(0, iter(head), iter((0, 0))))


def test_input_validation():
    donor = [[0, 0], [0, 2]]
    remainder = paley_quaternary_donor(5)
    for args in [(donor, remainder, 0, 4), (donor, remainder, 1, 2),
                 (donor, remainder, 1, 5), (donor, remainder, 3, 4, 2),
                 (donor, remainder, 4, 4, 4), (donor, remainder, 1, 4, 6),
                 (donor, remainder[:3], 2, 4), (donor, [[0] * 6] * 3, 1, 4),
                 (donor, np.array([[0, 0, 0, 0], [0, 2, 0, 2], [0, 0, 2, 2]]), 1, 4),
                 ([[0, 0], [0, 0]], remainder, 1, 4)]:
        with pytest.raises(ValueError):
            prepare_walsh_block_sections(*args)
    plan = prepare_walsh_block_sections(donor, remainder, 2, 4)
    for args in [(-1, (1, 1)), (2, (1, 1)), (0, (1,)), (0, (1, 4)),
                 (0, (1.0, 2)), (1, (2, 1), (0,)), (1, (0, 0), (0, -1))]:
        with pytest.raises(ValueError):
            plan.row(*args)
