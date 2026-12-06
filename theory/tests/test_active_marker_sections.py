from itertools import combinations, product

import numpy as np
import pytest

from theory.code.active_marker_sections import _marker_packet, prepare_active_marker_sections
from theory.code.quaternary_fiber_donors import paley_quaternary_donor


def walsh(rows, order):
    return np.array([[2 * ((i & j).bit_count() % 2) for j in range(order)]
                     for i in range(rows)], dtype=np.uint8)


def cartesian(rows):
    return (np.array([1, 0, -1, 0], dtype=np.int32)[rows],
            np.array([0, 1, 0, -1], dtype=np.int32)[rows])


def scores(left, right):
    x, y = left
    u, v = right
    return x @ u.T + y @ v.T, y @ u.T - x @ v.T


def assert_frame(rows):
    coords = cartesian(rows)
    real, imag = scores(coords, coords)
    np.testing.assert_array_equal(real, rows.shape[1] * np.eye(len(rows), dtype=int))
    assert not imag.any()


def test_every_head_with_every_head_in_other_slots():
    head = paley_quaternary_donor(5)
    plan = prepare_active_marker_sections(head, head, walsh(6, 32), walsh(4, 16),
                                          4, free_packets=2)
    assert (plan.slot_count, plan.free_packet_count) == (4, 2)
    assert plan.native.shape == (6, 430)
    np.testing.assert_array_equal(plan.native[:, :6], head)
    tail = plan.native[:, 6:]
    assert not (tail % 2).any()
    np.testing.assert_array_equal(tail[:, ::2], tail[:, 1::2])
    assert_frame(plan.native)
    heads = np.array(list(product((1, -1), repeat=6)))
    families = []
    for slot in range(4):
        rows = []
        for j, signs in enumerate(heads):
            phases = [(slot + j) % 4, (slot + j//4 + 1) % 4]
            row = plan.row(slot, signs, phases)
            np.testing.assert_array_equal(row[:6], 1 - signs)
            shift = (row - plan.row(slot, signs)) % 4
            # Each independently rotated packet occupies four physical pairs.
            for phase in (1, 2, 3):
                assert np.count_nonzero(shift == phase) == 8 * phases.count(phase)
            rows.append(row)
        family = cartesian(np.stack(rows))
        assert all(not x.any() for x in scores(family, cartesian(plan.native)))
        real, imag = scores(family, family)
        np.testing.assert_array_equal(np.diag(real), np.full(64, 430))
        assert not np.diag(imag).any()
        families.append(family)
    # Six slot pairs, 4096 ordered head pairs each, including every repeated head.
    for left, right in combinations(families, 2):
        assert all(not x.any() for x in scores(left, right))


def test_all_packet_phases_on_distinct_slots_with_a_repeated_head():
    head = paley_quaternary_donor(5)
    # Both donors have nonconstant first rows or columns before normalization.
    parity = (head + np.arange(6)[None, :]) % 4
    fill = (walsh(4, 16) + np.arange(4)[:, None] + np.arange(16)[None, :]) % 4
    plan = prepare_active_marker_sections(head, parity, walsh(6, 32), fill, 4, free_packets=2)
    signs = (1, -1, -1, 1, -1, 1)
    families = []
    for slot in range(plan.slot_count):
        rows = np.stack([plan.row(slot, signs, phases) for phases in product(range(4), repeat=2)])
        assert len(np.unique(rows, axis=0)) == 16
        family = cartesian(rows)
        assert all(not x.any() for x in scores(family, cartesian(plan.native)))
        families.append(family)
    for left, right in combinations(families, 2):
        assert all(not x.any() for x in scores(left, right))


@pytest.mark.parametrize('t', [2, 4, 8, 16])
def test_active_packet_recursion(t):
    packet = _marker_packet(t)
    assert_frame(packet)
    assert np.all(np.isin(np.diag(packet), [0, 3]))
    off_diagonal = ~np.eye(t, dtype=bool)
    np.testing.assert_array_equal(((packet + packet.T) % 4)[off_diagonal], 1)
    # Adding i-1 to each diagonal entry preserves every off-diagonal score.
    changed = packet.copy()
    np.fill_diagonal(changed, np.where(np.diag(packet) == 0, 1, 2))
    assert_frame(changed)


def test_two_slots_at_non_dyadic_fill_width_and_no_native_remainder():
    head = paley_quaternary_donor(5)
    fill = np.array([[0] * 22, [0, 2] * 11])
    plan = prepare_active_marker_sections(head, head, np.empty((6, 0), dtype=int), fill, 2)
    assert plan.free_packet_count == 0
    rows = np.vstack((plan.native, plan.row(0, [1] * 6, []), plan.row(1, [-1] * 6)))
    assert_frame(rows)


def test_input_checks():
    head = paley_quaternary_donor(5)
    rest = walsh(6, 32)
    fill = walsh(4, 16)
    plan = prepare_active_marker_sections(head, head, rest, fill, 4, free_packets=2)
    for args in [((head + 2) % 4, head, rest, fill, 4), (head, walsh(8, 8), rest, fill, 4),
                 (head, head, rest, fill, 8), (head, head, rest, fill, 3),
                 (head, head, (rest + 1) % 4, fill, 4), (head, head, rest[:4], fill, 4),
                 (head, head, np.zeros_like(rest), fill, 4), (head, head, rest, fill[:, :-1], 4),
                 (head, head, rest, np.zeros_like(fill), 4)]:
        with pytest.raises(ValueError):
            prepare_active_marker_sections(*args, free_packets=2)
    for args in [(-1, [1] * 6), (4, [1] * 6), (0, [1] * 5), (0, [1.] * 6),
                 (0, [0] * 6), (0, [1] * 6, [0]), (0, [1] * 6, [0, 4])]:
        with pytest.raises(ValueError):
            plan.row(*args)
