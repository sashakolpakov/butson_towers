"""Direct integer Gram checks for shared group labels on real order 468."""

import numpy as np
import pytest

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.quaternary_group_assignments import assign_grouped_rows, redraw_group_collisions
from theory.tests.test_quaternary_scalar_group_frames import pairs, scalar_bulk


def gram(left, right):
    real = np.array([1, 0, -1, 0])
    imag = np.array([0, 1, 0, -1])
    a, b = real[left], imag[left]
    c, d = real[right], imag[right]
    return a @ c.T + b @ d.T, b @ c.T - a @ d.T


def compressed_bulk_heads(bulk, pairing, ell):
    group_pairs = np.array(list(pairs(pairing)))
    first, second, signs = group_pairs.T
    physical = np.arange(ell)
    first = (first[:, None]*ell + physical).ravel()
    second = (second[:, None]*ell + physical).ravel()
    signs = np.repeat(signs, ell)
    a = bulk[np.ix_(first, first)]
    b = bulk[np.ix_(second, first)] * signs[:, None]
    np.testing.assert_array_equal(bulk[np.ix_(first, second)] * signs, -b)
    np.testing.assert_array_equal(bulk[np.ix_(second, second)] * np.outer(signs, signs), a)
    # Exponents of (a+ib)/(1+i), where both signed coordinates are +/-1.
    exponents = np.where(a > 0, np.where(b > 0, 0, 3), np.where(b > 0, 1, 2))
    return exponents.reshape(len(group_pairs), ell, len(first))


def test_shared_group_labels_and_all_descendants():
    bulk, pairing, ell, m = scalar_bulk((29, 2, 1))
    heads = compressed_bulk_heads(bulk, pairing, ell)
    donor = paley_quaternary_donor(83)
    n = 2*(heads.shape[2] + donor.shape[1])
    d = len(pairing) - m
    k = d//8
    fixed_count = len(donor) - k
    assert (n, len(pairing), m, d, k, fixed_count) == (468, 128, 84, 44, 5, 37)
    fixed = assign_grouped_rows(heads, donor[:fixed_count], range(fixed_count))
    assert fixed.shape == (111, 234)
    assert len(heads) - fixed_count == 27
    pool_size = 5*k
    pool = heads[fixed_count:fixed_count + pool_size]
    varying = donor[fixed_count:]
    labels = np.tile(np.arange(pool_size), k)
    ids = np.repeat(np.arange(k), pool_size)
    candidates = assign_grouped_rows(pool, varying[ids], labels, physical_index=0)
    assert not np.any(gram(candidates, fixed))

    # All 6,250 cross-donor placement pairs, as well as every within-donor pair.
    real, imag = gram(candidates, candidates)
    same_label = labels[:, None] == labels
    same_donor = ids[:, None] == ids
    expected = same_label*((n - m)//2) + same_donor*(m//2)
    np.testing.assert_array_equal(real, expected)
    assert not imag.any()
    cross = np.triu(~same_donor)
    assert cross.sum() == 6250
    assert np.count_nonzero(real[cross]) == cross.sum()//pool_size

    # A collision at different physical indices produces -M/2 between donors.
    simultaneous = assign_grouped_rows(pool, varying[:2], [0, 0])
    real, imag = gram(simultaneous[:ell], simultaneous[ell:])
    np.testing.assert_array_equal(real, (n//2)*np.eye(ell, dtype=int) - m//2)
    assert not imag.any()

    group_ids = np.array([2, 2, 2, 3, 3])
    positions = np.array([0, 0, 1, 2, 0])
    selected = assign_grouped_rows(pool, varying, group_ids, physical_index=positions)
    packets = assign_grouped_rows(pool, varying, group_ids).reshape(k, ell, 234)
    np.testing.assert_array_equal(selected, packets[np.arange(k), positions])
    same_group = group_ids[:, None] == group_ids
    same_position = positions[:, None] == positions
    expected = same_group*((n//2)*same_position - m//2) + (m//2)*np.eye(k, dtype=int)
    real, imag = gram(selected, selected)
    np.testing.assert_array_equal(real, expected)
    assert real[0, 1] == 192 and real[0, 2] == -42 and real[0, 3] == 0
    assert not imag.any()
    assert not np.any(gram(selected, fixed))

    rng = np.random.default_rng(468)
    for start in (np.zeros(k, dtype=int), rng.integers(pool_size, size=k), np.arange(k)):
        original = start.copy()
        labels = redraw_group_collisions(start, pool_size, rng)
        np.testing.assert_array_equal(start, original)
        assert len(set(labels)) == k
        lifted = assign_grouped_rows(pool, varying, labels)
        full = np.vstack((fixed, lifted))
        assert full.shape == (126, 234)
        real, imag = gram(full, full)
        np.testing.assert_array_equal(real, 234*np.eye(126, dtype=int))
        assert not imag.any()


def test_group_assignment_rejects_invalid_inputs():
    heads = np.zeros((2, 3, 7), dtype=int)
    donor = np.zeros((2, 2), dtype=int)
    with pytest.raises(ValueError, match="one group label"):
        assign_grouped_rows(heads, donor, [1])
    with pytest.raises(ValueError, match="outside"):
        assign_grouped_rows(heads, donor, [0, -1])
    with pytest.raises(ValueError, match="physical_index"):
        assign_grouped_rows(heads, donor, [0, 1], physical_index=3)
    for invalid in ([0, -1], [3, 1], [0], [[0, 1]], [0.5, 1.5]):
        with pytest.raises(ValueError, match="physical_index"):
            assign_grouped_rows(heads, donor, [0, 1], physical_index=invalid)
    with pytest.raises(ValueError, match="exponents"):
        assign_grouped_rows(heads, donor + 4, [0, 1])
    with pytest.raises(ValueError, match="at least one group"):
        redraw_group_collisions([0, 0, 0], 2, np.random.default_rng(1))


def test_pair_redraw_commutes_with_relabeling_the_pool():
    class Draws:
        def __init__(self, pairs):
            self.pairs = iter(pairs)

        def integers(self, high, size):
            pair = np.asarray(next(self.pairs))
            assert size == 2 and np.all((0 <= pair) & (pair < high))
            return pair

    initial = np.array([0, 0, 1, 1, 0])
    steps = np.array([[4, 5], [4, 6], [1, 2]])
    relabel = np.array([6, 4, 2, 5, 1, 0, 3])
    result = redraw_group_collisions(initial, 7, Draws(steps))
    relabeled = redraw_group_collisions(relabel[initial], 7, Draws(relabel[steps]))
    np.testing.assert_array_equal(relabeled, relabel[result])


def test_full_packet_residual_has_no_adjacent_pair_at_width_234():
    from theory.code.quaternary_simplex_completion import forced_adjacent_rows

    bulk, pairing, ell, m = scalar_bulk((29, 2, 1))
    heads = compressed_bulk_heads(bulk, pairing, ell)
    donor = paley_quaternary_donor(83)
    layouts = (np.arange(len(donor)), np.random.default_rng(42).choice(len(heads), len(donor), replace=False))
    for labels in layouts:
        frame = assign_grouped_rows(heads, donor, labels)
        real, imaginary = gram(frame.T, frame.T)
        np.fill_diagonal(real, 0)
        largest = np.max(real**2 + imaginary**2)
        deficiency = frame.shape[1] - len(frame)
        assert len(frame) > deficiency
        holes = len(pairing) - m
        # Nine times the proved lower bound for D - max |K_ij|.
        gap_times_nine = min(9 * (m // 2), ell * holes)
        assert 81 * largest <= (9 * deficiency - gap_times_nine)**2
        assert forced_adjacent_rows(frame).shape == (0, frame.shape[1])
