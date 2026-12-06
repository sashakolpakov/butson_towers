"""Exact real and quaternary one-to-two exchanges on maximal sign frames."""

from itertools import product
import numpy as np
import pytest

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.tests.test_quaternary_scalar_group_frames import H2, LEFT, RIGHT_I, pairs, realify


def _spence_factor(s):
    """The prime-three recurrence, followed by compression in the signed i-pair basis."""
    size = 3**s
    conference = -sum(LEFT[1:])
    core = conference[1:, 1:]
    if not s:
        real = np.eye(4, dtype=int) + conference
    else:
        j = np.ones((3, 3), dtype=int)
        eye = np.eye(3, dtype=int)
        u = np.kron(np.eye(4, dtype=int), j) + np.kron(conference, core)
        v = np.kron(conference, eye)
        for r in range(1, s):
            if r % 2:
                u, v = np.kron(u, eye), np.kron(v, j) + np.kron(u, core)
            else:
                u, v = np.kron(u, j) + np.kron(v, core), np.kron(v, eye)
        real = u + v
    action = np.kron(RIGHT_I, np.eye(size, dtype=int))
    assert np.all(abs(real) == 1)
    np.testing.assert_array_equal(real @ real.T, 4*size*np.eye(4*size, dtype=int))
    np.testing.assert_array_equal(real @ action, action @ real)
    first, second, signs = np.array(list(pairs(action))).T
    a = real[np.ix_(first, first)]
    b = real[np.ix_(second, first)] * signs[:, None]
    exponents = np.where(a == 1, np.where(b == 1, 0, 3), np.where(b == 1, 1, 2))
    np.testing.assert_array_equal(realify(exponents) @ realify(exponents).T,
                                  4*size*np.eye(4*size, dtype=int))
    return exponents


@pytest.mark.parametrize("exponent", [0, 1, 2, 3])
def test_quaternary_spence_factor(exponent):
    assert _spence_factor(exponent).shape == (2*3**exponent, 2*3**exponent)


def _maximal_frame(left, a, b, c, reserved):
    height = len(left)
    width = len(a)*len(b)*len(c)
    selected = list(product(range(reserved, len(a)), range(reserved, len(b)), range(len(c))))[:height]
    assert len(selected) == height
    assert all(selected[j][:2] == selected[j+1][:2] for j in range(0, height, 2))
    right = np.array([(a[i, :, None, None] + b[j, None, :, None] + c[k, None, None, :]).ravel()
                      for i, j, k in selected]) % 4
    left_color = realify(left).prod(axis=0)
    assert np.all(left_color == left_color[0])
    assert np.all(realify(right).prod(axis=0) == 1)
    if left_color[0] != 1:
        right[0] = (1 + right[0]) % 4
    original = realify(np.column_stack((left, right)))
    np.testing.assert_array_equal(original @ original.T,
                                  2*(height+width)*np.eye(2*height, dtype=int))
    assert np.all(original.prod(axis=0) == left_color[0])
    return original


def _families(a, b, c, label, x, y):
    """Both signs use private labels label and label+1 on both axes."""
    quarters = np.array_split(np.arange(len(c)), 4)
    families = []
    for role in range(2):
        n_a = (x + role)//2
        n_b = (y + role)//2
        a_slices = list(product(range(len(b)), quarters[role]))
        b_slices = list(product(range(len(a)), quarters[role + 2]))
        assert n_a <= len(a_slices) and n_b <= len(b_slices)
        bank = []
        for offset in range(4):
            word = (a[label, :, None, None] + b[label, None, :, None] +
                    c[0, None, None, :] + 2*role).copy()
            for index in range(n_a):
                j, k = a_slices[(index + offset) % len(a_slices)]
                word[:, j, k] += a[label+1] - a[label]
            for index in range(n_b):
                i, k = b_slices[(index + offset) % len(b_slices)]
                word[i, :, k] += b[label+1] - b[label]
            bank.append(word.ravel() % 4)
        assert len(set(map(tuple, bank))) == len(bank)
        families.append(bank)
    return families


@pytest.mark.parametrize("prime", [61, 107])
def test_pair_of_independent_row_families(prime):
    left = paley_quaternary_donor(prime)
    height = len(left)
    assert height in (54, 62)
    a = _spence_factor(1)
    b = (np.kron(H2, H2) < 0).astype(int)*2
    c = (np.kron(np.kron(H2, H2), H2) < 0).astype(int)*2
    width = len(a)*len(b)*len(c)
    original = _maximal_frame(left, a, b, c, reserved=2)
    x = 15
    y = ((width-height)//2 - 3*x)//2
    assert 6*x + 4*y == width - height
    positive, negative = _families(a, b, c, 0, x, y)
    for release in (0, height-1):
        old = original[2*release:2*release+2]
        keep = np.delete(original, [2*release, 2*release+1], axis=0)
        expanded = []
        for bank in (positive, negative):
            replacements = [realify(np.r_[left[release], word][None, :]) for word in bank]
            for row in replacements:
                np.testing.assert_array_equal(keep @ row.T, 0)
                np.testing.assert_array_equal(old @ row.T, 2*height*np.eye(2, dtype=int))
            expanded.append(replacements)
        for first, second in product(*expanded):
            np.testing.assert_array_equal(first @ second.T, np.zeros((2, 2), dtype=int))
        joined = np.vstack((keep, old[1], expanded[0][0][0], expanded[1][0][0]))
        np.testing.assert_array_equal(joined @ joined.T,
                                      2*(width+height)*np.eye(2*height+1, dtype=int))


@pytest.mark.parametrize("prime", [61, 107])
def test_two_adaptive_releases_with_independent_masks(prime):
    left = paley_quaternary_donor(prime)
    height = len(left)
    a = _spence_factor(1)
    b = c = 2*(np.kron(np.kron(H2, H2), H2) < 0).astype(int)
    width = len(a)*len(b)*len(c)
    original = _maximal_frame(left, a, b, c, reserved=4)
    x = 27
    y = ((width-height)//2 - 3*x)//4
    assert 6*x + 8*y == width-height

    def expanded_families(label, release):
        banks = _families(a, b, c, label, x, y)
        return [np.array([realify(np.r_[left[release], tail][None, :])
                          for tail in bank]) for bank in banks]

    first = expanded_families(0, 0)
    for first_choice, second_release in [(0, height-1), (1, height//2)]:
        second = expanded_families(2, second_release)
        old_positions = [0, 1, 2*second_release, 2*second_release+1]
        unchanged = np.delete(original, old_positions, axis=0)
        banks = first + second
        # The rows of each flattened bank contain both real positions of every word.
        stacked = [bank.reshape(-1, original.shape[1]) for bank in banks]
        for j, family in enumerate(stacked):
            np.testing.assert_array_equal(unchanged @ family.T, 0)
            for other in stacked[:j]:
                np.testing.assert_array_equal(family @ other.T, 0)
        # Both real positions of the first complex row and just one of the second are released.
        selected = [first[0][first_choice], first[1][3], second[0][1, 1], second[1][2, 1]]
        retained_partner = original[2*second_release]
        taller = np.vstack([unchanged, retained_partner, *selected])
        assert taller.shape == (2*height+3, 2*(height+width))
        np.testing.assert_array_equal(taller @ taller.T, taller.shape[1]*np.eye(len(taller), dtype=int))
