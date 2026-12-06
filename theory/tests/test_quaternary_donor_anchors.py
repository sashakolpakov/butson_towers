"""Check injective anchor matching against literal labeled row and phase enumeration."""

from collections import Counter
from itertools import combinations, permutations, product
from math import ceil, log2

import pytest

from theory.code.quaternary_donor_anchors import iter_donor_anchor_matches, separating_donor_columns
from theory.tests.test_quaternary_four_bank_transfer import EIGHT, FOURTEEN, GROUPS14, USED8


FOURIER = tuple(tuple(i*j % 4 for j in range(4)) for i in range(4))


def inner(a, b):
    return sum((1, 1j, -1, -1j)[(x-y) % 4] for x,y in zip(a,b))


def brute(donor, anchors, fixed, fixed_columns):
    width, k = len(donor), len(anchors[0])
    solutions = set()
    for columns in permutations(range(width), k):
        if any(old is not None and old != new for old,new in zip(fixed_columns, columns)):
            continue
        for tail in product(range(4), repeat=k-1):
            phases = (0,)+tail
            for labels in permutations(range(width), len(anchors)):
                if any(old is not None and old != new for old,new in zip(fixed, labels)):
                    continue
                rotations = [tuple((e-donor[i][j]-p) % 4 for e,j,p in zip(row, columns, phases))
                             for i,row in zip(labels, anchors)]
                if all(len(set(r)) == 1 for r in rotations):
                    full = [0]*width
                    for i, r in zip(labels, rotations):
                        full[i] = r[0]
                    solutions.add((columns, phases, labels, tuple(full)))
    return solutions


@pytest.mark.parametrize("anchors,fixed,columns", [
    (((1,), (3,)), (None, None), (None,)),
    (((1,), (3,)), (2, 0), (None,)),
    (((2,1), (1,3), (0,0)), (None, 3, None), (None, None)),
    (((2,3), (1,0), (3,2)), (None, None, None), (0, None)),
    (((0,1,0), (1,1,3)), (None, None), (None, None, None)),
    (((0,1,1), (0,1,1), (0,1,1)), (None, None, None), (2,3,1)),
])
def test_all_labeled_matches_against_independent_enumeration(anchors, fixed, columns):
    expected = brute(FOURIER, anchors, fixed, columns)
    counts = Counter((c,p) for c,p,_,_ in expected)
    seen = set()
    for match in iter_donor_anchor_matches(FOURIER, anchors, selected=fixed, anchor_columns=columns):
        key = match.anchor_columns, match.anchor_phases, match.selected, match.row_phases
        assert key not in seen
        seen.add(key)
        assert match.correspondences_for_gauge == counts[key[:2]]
        assert tuple(match.donor[i][:len(columns)] for i in match.selected) == anchors
        assert all(not inner(a,b) for a,b in combinations(match.donor,2))
    assert seen == expected


def test_separation_does_not_fix_a_global_translation_of_fourier_row_labels():
    anchors = tuple(row[:2] for row in FOURIER)
    actual = list(iter_donor_anchor_matches(FOURIER, anchors, anchor_columns=(0,1)))
    assert len(actual) == 4
    assert {m.anchor_phases for m in actual} == {(0,k) for k in range(4)}
    assert all(m.correspondences_for_gauge == 1 for m in actual)
    pinned = list(iter_donor_anchor_matches(FOURIER, anchors, selected=(0,None,None,None),
                                            anchor_columns=(0,1)))
    assert len(pinned) == 1
    assert pinned[0].selected == (0,1,2,3)
    assert not list(iter_donor_anchor_matches(FOURIER, [(0,), (1,)], require_separating=True))
    filtered = list(iter_donor_anchor_matches(FOURIER, anchors, require_separating=True))
    assert len(filtered) == 32
    assert all(m.correspondences_for_gauge == 1 for m in filtered)


def test_single_anchor_fixed_labels_costs_exactly_one_guess_per_donor_column():
    fixed = (2,0,3)
    matches = list(iter_donor_anchor_matches(FOURIER, [(0,), (1,), (2,)], selected=fixed))
    assert len(matches) == 4 and {m.anchor_columns for m in matches} == {(k,) for k in range(4)}
    assert all(m.anchor_phases == (0,) and m.correspondences_for_gauge == 1 for m in matches)
    assert all(m.row_phases[1] == 0 for m in matches)


def test_separating_anchors_recover_scrambled_rows_on_the_order_fourteen_transfer():
    # The known full transfer puts all four eight-column donors in a common
    # physical column order. The projected anchors obey the global left-null
    # condition even though they need not be orthogonal on individual banks.
    chosen = separating_donor_columns(EIGHT)
    left_columns = tuple(zip(*(row[:6] for row in FOURTEEN)))
    physical = tuple(tuple(row[6+j] for j in chosen) for row in FOURTEEN)
    assert all(not inner(a,b) for a in left_columns for b in zip(*physical))
    assert all(not inner(a,b) for a,b in combinations(zip(*physical),2))
    for g, donor in enumerate(EIGHT):
        rows = tuple((3*i+g) % 8 for i in range(8))
        cols = tuple((5*j+g+1) % 8 for j in range(8))
        scrambled = tuple(tuple((donor[i][j]+2*i+g+3*j) % 4 for j in cols) for i in rows)
        expected = tuple(rows.index(i) for i in USED8[g])
        labels = tuple(cols.index(j) for j in chosen)
        anchors = tuple(physical[i] for i in GROUPS14[g])
        matches = list(iter_donor_anchor_matches(scrambled, anchors, anchor_columns=labels,
                                                 require_separating=True))
        assert all(m.correspondences_for_gauge == 1 for m in matches)
        assert any(m.selected == expected for m in matches)
        fixed = (expected[0],) + (None,)*(len(anchors)-1)
        result, = iter_donor_anchor_matches(scrambled, anchors, selected=fixed, anchor_columns=labels)
        assert result.selected == expected
        assert tuple(result.donor[i][:len(chosen)] for i in expected) == anchors


def test_greedy_bound_for_four_column_aligned_donors():
    width = 32
    banks = [tuple(tuple((2*(i & ((j*(2*g+1)+g) % width)).bit_count()+i+j) % 4
                         for j in range(width)) for i in range(width)) for g in range(4)]
    chosen = separating_donor_columns(banks)
    assert len(chosen) <= min(width, ceil(2*log2(width))+2)
    for h in banks:
        keys = {tuple((row[j]-row[chosen[0]]) % 4 for j in chosen) for row in h}
        assert len(keys) == width
    assert separating_donor_columns([((2,),)]) == (0,)


def test_empty_bank_unconstrained_gauges_and_invalid_input():
    match, = iter_donor_anchor_matches(FOURIER, (), anchor_columns=(2,None))
    assert match.selected == () and match.anchor_columns == (2,0)
    assert match.row_phases == (0,0,0,0)
    for anchors, kwargs in [
        ((), {}),
        (((0,), (1,2)), {}),
        (((0,), (1,)), {"selected": (0,0)}),
        (((0,),), {"selected": (4,)}),
        (((0,1),), {"anchor_columns": (2,2)}),
        (((4,),), {}),
        (((),), {}),
    ]:
        with pytest.raises(ValueError):
            list(iter_donor_anchor_matches(FOURIER, anchors, **kwargs))
    with pytest.raises(ValueError, match="square"):
        list(iter_donor_anchor_matches(FOURIER[:3], [(0,)]))
    with pytest.raises(ValueError, match="orthogonal"):
        list(iter_donor_anchor_matches((FOURIER[0],)*4, [(0,)]))
    with pytest.raises(ValueError, match="at least one"):
        separating_donor_columns([])
