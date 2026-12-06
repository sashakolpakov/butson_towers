from itertools import combinations, product

import numpy as np
import pytest

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.quaternary_parity_section import prepare_parity_section


def orthogonal(a, b):
    counts = [0] * 4
    for left, right in zip(a, b):
        counts[(int(left) - int(right)) % 4] += 1
    return counts[0] == counts[2] and counts[1] == counts[3]


def frame(rows):
    return all(orthogonal(a, b) for a, b in combinations(rows, 2))


def signed_row(axis, signs, width):
    return (0,) + tuple(((axis >> j) & 1) + 2*((signs >> j) & 1) for j in range(width-1))


@pytest.mark.parametrize('axes', [(3, 5), (3, 29), (15, 23)])
def test_exhaustive_width_six(axes):
    # Up to column and nonfirst-row permutations the two support sizes
    # are (2,2), (2,4) or (4,4); odd intersection fixes their overlap.
    zero = (0,) * 6
    words = [[signed_row(axis, signs, 6) for signs in range(32)] for axis in axes]
    exact = {(s, t) for s, t in product(range(32), repeat=2)
             if frame((zero, words[0][s], words[1][t]))}
    # Enumerate the character actions independently of the solver's basis.
    chars = [c for c in range(32) if c.bit_count() % 2 == 0
             and all((c & a).bit_count() % 2 == 0 for a in axes)]
    assert len(chars) == 4
    for s, t in product(range(32), repeat=2):
        plan = prepare_parity_section((zero, words[0][s], words[1][t]))
        assert sorted(plan.cell_sizes) == [1, 1, 1, 3]
        assert plan.allowed_difference_counts[4] == 0
        for fixed in (1, 2, 3):
            available = product(chars if fixed == 1 else (0,), chars if fixed < 3 else (0,))
            possible = any((s ^ c, t ^ d) in exact for c, d in available)
            corrected = plan.solve(fixed)
            assert (corrected is not None) == possible
            if possible:
                assert frame(corrected) and corrected[:fixed] == plan.base[:fixed]
                for row, base in zip(corrected, plan.base):
                    diffs = tuple(x ^ y for x, y in zip(row, base))
                    assert set(diffs) <= {0, 2} and not diffs[0]
                    assert sum((d // 2) << j for j, d in enumerate(diffs[1:])) in chars


def donor_prefix(prime):
    donor = paley_quaternary_donor(prime).astype(int)
    return ((donor - donor[:, :1] - donor[:1, :] + donor[0, 0]) % 4)[:-3]


def rotate(row, labels, d):
    return tuple(int(e) ^ (2 * ((d & label).bit_count() % 2)) for e, label in zip(row, labels))


@pytest.mark.parametrize(('prime', 'sizes'), [(19, (1, 3, 3, 3)), (13, (1, 1, 1, 11))])
def test_pinned_donors_and_literal_pair_masks(prime, sizes):
    donor = donor_prefix(prime)
    original = prepare_parity_section(donor)
    assert tuple(sorted(original.cell_sizes)) == sizes
    fixed = len(donor)-2
    assert original.solve(len(donor)) == original.base
    mutated = list(original.base)
    mutated[-2] = rotate(mutated[-2], original.cell_labels, 1)
    mutated[-1] = rotate(mutated[-1], original.cell_labels, 3)
    plan = prepare_parity_section(mutated)
    assert not frame(mutated)
    masks = []
    for a, b in combinations(mutated, 2):
        masks.append(sum(1 << d for d in range(4) if orthogonal(rotate(a, plan.cell_labels, d), b)))
    assert plan.pair_masks == tuple(masks)
    for pin in (fixed, fixed + 1, fixed + 2):
        admissible = []
        for assignments in product(range(4), repeat=len(donor)-pin):
            trial = tuple(mutated[:pin]) + tuple(rotate(row, plan.cell_labels, d)
                                                for row, d in zip(mutated[pin:], assignments))
            if frame(trial):
                admissible.append(trial)
        corrected = plan.solve(pin)
        assert (corrected is not None) == bool(admissible)
        if admissible:
            assert corrected in admissible
    assert plan.solve(fixed) is not None and plan.solve(len(donor)) is None


@pytest.mark.parametrize('prime', [19, 13])
def test_single_coordinate_sign_mutations(prime):
    # A participating character flips even numbers of both imaginary and
    # real entries in each row. A lone sign change cannot be repaired.
    donor = donor_prefix(prime)
    for i in range(1, len(donor)):
        for j in range(1, donor.shape[1]):
            bad = donor.copy()
            bad[i, j] ^= 2
            plan = prepare_parity_section(bad)
            assert plan.allowed_difference_counts[0] > 0
            assert plan.solve() is None


def test_validation():
    base = donor_prefix(5)
    invalid = [[], np.zeros((1, 4), dtype=int), base[:-1], base[:, :-1], base.astype(float),
               np.zeros_like(base), [base[0], base[1], base[2][:-1]]]
    for loc, value in [((0, 1), 2), ((1, 0), 2), ((1, 1), 4), ((1, 1), int(base[1, 1]) ^ 1)]:
        changed = base.copy()
        changed[loc] = value
        invalid.append(changed)
    for bad in invalid:
        with pytest.raises(ValueError):
            prepare_parity_section(bad)
    plan = prepare_parity_section(base)
    for fixed in [0, 4, 1.5]:
        with pytest.raises(ValueError):
            plan.solve(fixed)
