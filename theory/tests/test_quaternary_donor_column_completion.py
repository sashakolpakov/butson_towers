"""Compare prescribed donor suffixes with direct flat-column enumeration."""

from itertools import combinations, combinations_with_replacement, product
from random import Random

import pytest

from theory.code.quaternary_donor_column_completion import (
    complete_donor_from_column_types, complete_donor_terminal_columns,
)


FOURIER = tuple(tuple(i*j % 4 for j in range(4)) for i in range(4))
WALSH = tuple(tuple(2*((i & j).bit_count() % 2) for j in range(4)) for i in range(4))
ROOTS = (1, 1j, -1, -1j)


def inner(a, b):
    return sum(ROOTS[(x-y) % 4] for x, y in zip(a, b))


def direct_solution(donor, selected, prescribed, d):
    fixed = list(zip(*donor))[:-d]
    candidates = [c for c in product(range(4), repeat=len(donor))
                  if all(not inner(c, old) for old in fixed)]
    pools = [[c for c in candidates if all(c[i] == y[j] for i,y in zip(selected, prescribed))]
             for j in range(d)]
    return any(all(not inner(a, b) for a, b in combinations(cols, 2))
               for cols in product(*pools))


def check_solution(actual, donor, selected, targets, d):
    assert all(row[:-d] == old[:-d] for row, old in zip(actual, donor))
    assert [actual[i][-d:] for i in selected] == list(targets)
    assert all(not inner(a, b) for a, b in combinations(actual, 2))


@pytest.mark.parametrize("d", [1, 2, 3])
def test_exhaustive_column_oracle_on_scrambled_donors(d):
    rng = Random(20261205+d)
    for original in (FOURIER, WALSH):
        donor = tuple(tuple((e+i*i+3*j+1) % 4 for j,e in enumerate(row))
                      for i,row in enumerate(reversed(original)))
        for trial in range(14):
            selected = rng.sample(range(4), 1+trial % 4)
            if trial % 2:
                order = rng.sample(range(d), d)
                phases = rng.choices(range(4), k=d)
                targets = [tuple((donor[i][-d+j]+p) % 4 for j,p in zip(order, phases))
                           for i in selected]
            else:
                targets = [tuple(rng.choices(range(4), k=d)) for _ in selected]
            actual = complete_donor_terminal_columns(donor, selected, targets)
            assert (actual is not None) == direct_solution(donor, selected, targets, d)
            if actual is not None:
                check_solution(actual, donor, selected, targets, d)


def test_nonmonomial_extension_from_projectively_representative_rows():
    # The two real lines represented by rows 0 and 1 are all that occur.
    # Keep the first literal and multiply the second by i. Interchanging
    # or phasing the old columns cannot implement this change.
    indices = (1, 0)
    targets = ((1, 3), (0, 0))
    actual = complete_donor_terminal_columns(WALSH, indices, targets)
    check_solution(actual, WALSH, indices, targets, 2)
    assert actual != WALSH
    old = tuple(zip(*WALSH))[-2:]
    for new in tuple(zip(*actual))[-2:]:
        assert all(len({(x-y) % 4 for x,y in zip(new, col)}) != 1 for col in old)


def test_equal_row_grams_and_full_selected_rank_can_still_fail():
    # Rows 0 and 2 of the Fourier suffix are (1,1), (1,-1).
    # The proposed images force the missing (1,i) to have a zero entry.
    labels = (0, 2)
    targets = ((0, 0), (1, 3))
    old = [FOURIER[i][-2:] for i in labels]
    assert inner(*old) == inner(*targets) == 0
    assert complete_donor_terminal_columns(FOURIER, labels, targets) is None
    assert not direct_solution(FOURIER, labels, targets, 2)


@pytest.mark.parametrize("selected", [(0, 4), tuple(range(7))])
def test_nonmonomial_three_columns_with_unrepresented_rows(selected):
    # The final three columns of the Fourier donor of C2 x C4 are
    # (1, r, s), r in {1,-1}, s in mu4. Replace (1,-1) by (i,-i)
    # while keeping (1,1) literal. The third coordinate stays unchanged.
    group = tuple(product(range(2), range(4)))
    suffix_labels = ((0,0), (1,0), (0,1))
    order = tuple(p for p in group if p not in suffix_labels) + suffix_labels
    donor = tuple(tuple((2*a*c+b*d) % 4 for c,d in order) for a,b in group)
    changed = tuple((0,0,b) if not a else (1,3,b) for a,b in group)
    assert len({row[-3:] for row in donor}) == 8
    targets = tuple(changed[i] for i in selected)
    actual = complete_donor_terminal_columns(donor, selected, targets)
    check_solution(actual, donor, selected, targets, 3)
    if len(selected) == 7:
        # The seven projective types span the cubic lifts of all eight.
        # Therefore any equal-Gram prescription on these rows extends.
        from sympy import I, Matrix
        units = (1,I,-1,-I)
        monomials = tuple(combinations_with_replacement(range(3), 3))
        lift = Matrix([[units[sum(row[-3:][j] for j in indices) % 4]
                        for indices in monomials] for row in donor])
        assert lift.rank() == lift[:7,:].rank() == 7
        assert tuple(row[-3:] for row in actual) == changed


def test_single_column_and_empty_prescriptions():
    assert complete_donor_terminal_columns(FOURIER, (), (), missing_columns=3) == FOURIER
    targets = [(0,), (3,)]
    actual = complete_donor_terminal_columns(FOURIER, (1, 2), targets)
    check_solution(actual, FOURIER, (1, 2), targets, 1)
    assert complete_donor_terminal_columns(FOURIER, (1, 2), [(0,), (2,)]) is None
    assert complete_donor_terminal_columns(((2,),), (0,), [(1,)]) == ((1,),)


@pytest.mark.parametrize("donor,labels,targets,d", [
    (FOURIER[:-1], [0], [(0,)], None),
    (FOURIER[:3]+FOURIER[:1], [0], [(0,)], None),
    (FOURIER, [0, 0], [(0,), (0,)], None),
    (FOURIER, [4], [(0,)], None),
    (FOURIER, [1], [(0, 1)], 3),
    (FOURIER, [1], [(0, 1, 2, 3)], 4),
    (FOURIER, [1], [(0, 4)], None),
    (FOURIER, [], [], None),
])
def test_malformed_input(donor, labels, targets, d):
    with pytest.raises(ValueError):
        complete_donor_terminal_columns(donor, labels, targets, missing_columns=d)


def test_all_half_height_type_counts_at_four():
    # Exhaust the ordered labels of all four candidate columns. Fourier
    # has four different types on this pair, Walsh has two repeated types.
    for donor in (FOURIER, WALSH):
        selected = (1,0)
        for labels in product(range(4), repeat=4):
            bank = tuple(tuple((donor[i][j]+k) % 4 for k,j in enumerate(labels))
                         for i in selected)
            if inner(*bank):
                continue
            actual = complete_donor_from_column_types(donor, selected, bank)
            assert tuple(actual[i] for i in selected) == bank
            assert all(not inner(a, b) for a,b in combinations(actual, 2))


@pytest.mark.parametrize("removed", [0, 1, 2, 3])
def test_genuine_doubles_singles_and_missing_labels_below_half(removed):
    # F4 tensor Walsh4. Half of the rows support a change from one copy
    # of each Fourier column to two even copies at just one Walsh label.
    group = tuple(product(range(4), range(4)))
    donor = tuple(tuple((a*c + 2*(b & d).bit_count()) % 4 for c,d in group)
                  for a,b in group)
    selected = (6, 1, 4, 0, 3, 7, 2, 5)[:8-removed]
    columns = [j for j,(c,d) in enumerate(group)
               for _ in range(1 if d else (2 if c % 2 == 0 else 0))]
    columns.reverse()
    bank = tuple(tuple((donor[i][j]+k*k+1) % 4 for k,j in enumerate(columns))
                 for i in selected)
    actual = complete_donor_from_column_types(donor, selected, bank)
    assert tuple(actual[i] for i in selected) == bank
    assert all(not inner(a, b) for a,b in combinations(actual, 2))
    # Monomial relabeling cannot change which restricted column types repeat.
    def types(restricted):
        return sorted(tuple((v-col[0]) % 4 for v in col) for col in zip(*restricted))
    assert types(bank) != types(tuple(donor[i] for i in selected))


def test_below_half_rejection_depends_on_the_matching_of_repeated_types():
    group = tuple(product(range(4), range(2)))
    donor = tuple(tuple((a*c+2*b*d) % 4 for c,d in group) for a,b in group)
    selected = (0,2)
    counts = (3,1,3,1)
    bank = ((0,)*8, tuple(c for c in range(4) for _ in range(counts[c])))
    actual = complete_donor_from_column_types(donor, selected, bank)
    assert tuple(actual[i] for i in selected) == bank
    assert all(not inner(a, b) for a,b in combinations(actual, 2))
    # Interchanging two columns of one type changes which donor label the
    # deterministic assignment drops. The new weighted graph has an odd cycle.
    reordered = tuple(tuple(row[j] for j in (0,1,3,2,4,5,6,7)) for row in donor)
    assert complete_donor_from_column_types(reordered, selected, bank) is None


def test_type_restriction_shape_and_orthogonality():
    # At height three the selected data recover a phased column permutation.
    labels = (2,0,1)
    bank = tuple(tuple((FOURIER[i][j]+k) % 4 for k,j in enumerate((3,1,2,0)))
                 for i in labels)
    result = complete_donor_from_column_types(FOURIER, labels, bank)
    assert tuple(result[i] for i in labels) == bank
    assert all(not inner(a, b) for a,b in combinations(result, 2))
    assert complete_donor_from_column_types(WALSH, (0,1), FOURIER[:2]) is None
    assert complete_donor_from_column_types(FOURIER, (), ()) == FOURIER
    with pytest.raises(ValueError, match="orthogonal"):
        complete_donor_from_column_types(FOURIER, (0,1), (bank[0],)*2)
    with pytest.raises(ValueError, match="one candidate"):
        complete_donor_from_column_types(FOURIER, (1,), bank)
    with pytest.raises(ValueError, match="distinct"):
        complete_donor_from_column_types(FOURIER, (1,1), bank[:2])
