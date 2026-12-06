from itertools import combinations, product

import numpy as np
import pytest

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.walsh_head_sections import prepare_walsh_head_sections


def walsh(order):
    return np.array([[2 * ((i & j).bit_count() % 2) for j in range(order)]
                     for i in range(order)])


def cartesian(rows):
    return tuple(np.array(table, dtype=np.int32)[rows]
                 for table in ((1, 0, -1, 0), (0, 1, 0, -1)))


def scores(left, right):
    x, y = left
    u, v = right
    return x @ u.T + y @ v.T, y @ u.T - x @ v.T


def test_every_head_for_three_slots_and_nonconstant_phases():
    a = 6
    plan = prepare_walsh_head_sections(paley_quaternary_donor(5), walsh(16), 3, 2048)
    assert plan.native.shape == (a, 2070)
    assert plan.slot_count == 3 and plan.phase_pair_count == 112
    native = cartesian(plan.native)
    real, imag = scores(native, native)
    np.testing.assert_array_equal(real, 2070 * np.eye(a, dtype=int))
    assert not imag.any()

    heads = np.array(list(product((1, -1), repeat=a)))
    families = []
    for slot in range(3):
        pool = []
        for k, head in enumerate(heads):
            # All four phases occur within every row. The assignment also
            # changes when either the head or the slot is changed.
            phases = (np.arange(plan.phase_pair_count) + k + slot) % 4
            row = plan.row(slot, head, phases)
            np.testing.assert_array_equal(row[:a], 1 - head)
            unchanged = plan.row(slot, head)
            difference = (row.astype(int) - unchanged) % 4
            for phase in (1, 2, 3):
                assert np.count_nonzero(difference == phase) == 2 * np.count_nonzero(phases == phase)
            pool.append(row)
        family = cartesian(np.stack(pool))
        assert all(not part.any() for part in scores(family, native))
        real, imag = scores(family, family)
        np.testing.assert_array_equal(np.diag(real), np.full(64, 2070))
        assert not np.diag(imag).any()
        # Sampling the same slot always conflicts in this control, even
        # for different heads. For uniform slots the probability is 1/3.
        assert np.all((real != 0) | (imag != 0))
        families.append(family)
    for i, j in combinations(range(3), 2):
        # All 4096 ordered pairs, including identical prescribed heads.
        assert all(not part.any() for part in scores(families[i], families[j]))


def test_second_conference_panel_and_slot_count():
    plan = prepare_walsh_head_sections(paley_quaternary_donor(17), walsh(32), 4, 16384)
    rows = []
    for i in range(4):
        head = np.where((np.arange(18) + i) % (i + 2) == 0, -1, 1)
        rows.append(plan.row(i, head))
    frame = np.vstack((plan.native, *rows))
    real, imag = scores(cartesian(frame), cartesian(frame))
    np.testing.assert_array_equal(real, frame.shape[1] * np.eye(22, dtype=int))
    assert not imag.any()


def test_single_slot_and_validation():
    head = paley_quaternary_donor(5)
    donor = walsh(8)
    plan = prepare_walsh_head_sections(head, donor, 1, 256)
    row = plan.row(0, [-1] * 6, [3] * plan.phase_pair_count)
    assert all(not s.any() for s in scores(cartesian(row[None, :]), cartesian(plan.native)))
    for args in [(head, donor, 0, 256), (head, donor, 1, 255),
                 (head, donor, 1, 64), (head, donor[:4], 1, 256),
                 (head, donor[:, :7], 1, 256), (head, donor + 1, 1, 256),
                 (head, np.zeros_like(donor), 1, 256), ((head + 2) % 4, donor, 1, 256)]:
        with pytest.raises(ValueError):
            prepare_walsh_head_sections(*args)
    for args in [(-1, [1] * 6), (1, [1] * 6), (0, [1] * 5), (0, [1.] * 6),
                 (0, [0] * 6), (0, [1] * 6, [2]), (0, [1] * 6, [4] * plan.phase_pair_count)]:
        with pytest.raises(ValueError):
            plan.row(*args)
