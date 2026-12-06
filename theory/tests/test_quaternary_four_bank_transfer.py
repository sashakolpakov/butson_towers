"""Replay two consecutive transfers and carry genuine local row repairs forward."""

from itertools import combinations

import pytest

from theory.code.quaternary_four_bank_transfer import (
    choose_absorbing_rows, four_bank_transfer, panel_divisibility,
)
from theory.tests.test_quaternary_four_bank_profiles import ORDER_TEN, ORDER_FOURTEEN, four_word


def _words(strings):
    return tuple(tuple(map(int, s)) for s in strings)


TEN = _words(ORDER_TEN)
FOURTEEN = _words(ORDER_FOURTEEN)
GROUPS10 = ((0,5), (1,2,6,8), (7,9), (3,4))
GROUPS14 = ((0,1,2,3), (4,5), (6,7,8,9), (10,11,12,13))
FOUR = tuple(tuple(map(four_word, group)) for group in
             ((0,10,34,40), (2,8,37,47), (4,18,44,58), (9,23,33,63)))
USED4 = ((1,3), (), (0,1), (2,3))
SIX = tuple(tuple(TEN[i][4:] for i in g) + tuple(FOURTEEN[i][:6] for i in h)
            for g,h in zip(GROUPS10,GROUPS14))
USED6 = tuple(tuple(range(len(g))) for g in GROUPS10)
# Literal completions of the four right restrictions at order fourteen.
EXTRA8 = (("01230213", "01232031", "02021302", "03212200"),
          ("00000020", "00122003", "00202222", "02022220", "02220022", "03313101"),
          ("00001103", "02103012", "02130230", "02321111"),
          ("00211322", "00330300", "01003232", "03013020"))
EIGHT = tuple(tuple(FOURTEEN[i][6:] for i in g) + _words(extra)
              for g,extra in zip(GROUPS14,EXTRA8))
USED8 = tuple(tuple(range(len(g))) for g in GROUPS14)


def _check_square(rows):
    assert all(len(row) == len(rows) for row in rows)
    for a,b in combinations(rows, 2):
        counts = [0]*4
        for x,y in zip(a,b):
            counts[(x-y) % 4] += 1
        assert counts[0] == counts[2] and counts[1] == counts[3]


def _check_result(result):
    for square in (result.square,) + result.old_donors + result.new_donors:
        _check_square(square)
    expected = tuple(left[i] + right[j]
                     for left, right, ii, jj in zip(result.old_donors, result.new_donors,
                                                    result.old_unused, result.new_selected)
                     for i,j in zip(ii,jj))
    assert result.square == expected


@pytest.mark.parametrize("cycle", (1,2,3))
def test_two_transfers_and_minimum_number_of_slot_repairs(cycle):
    proposed = list(USED6)
    original = proposed[1]
    proposed[1] = original[1:cycle] + original[:1] + original[cycle:]
    needed = 0 if cycle == 1 else cycle
    if needed:
        assert four_bank_transfer(FOUR, USED4, SIX, proposed, max_repairs=needed-1) is None
    first = four_bank_transfer(FOUR, USED4, SIX, proposed, max_repairs=needed)
    assert first.repaired_indices == tuple(range(2,2+needed))
    assert first.square == tuple(TEN[i] for group in GROUPS10 for i in group)
    _check_result(first)

    second = four_bank_transfer(first.new_donors, first.new_selected, EIGHT, USED8,
                                max_repairs=0)
    assert second.square == FOURTEEN
    assert not second.repaired_indices
    _check_result(second)


def test_independent_native_row_phases_are_carried_into_both_donors():
    def phased(donors, step):
        return tuple(tuple(tuple((x+g+step*i) % 4 for x in row)
                           for i,row in enumerate(bank)) for g,bank in enumerate(donors))
    old, new = phased(FOUR, 1), phased(SIX, 3)
    result = four_bank_transfer(old, USED4, new, USED6, max_repairs=0)
    assert result.old_donors == old
    assert result.new_donors != new
    for g in range(4):
        for i in range(6):
            actual, proposed = result.new_donors[g][i], new[g][i]
            if i in USED6[g]:
                assert len({(a-b) % 4 for a,b in zip(actual, proposed)}) == 1
            else:
                assert actual == proposed
    _check_result(result)
    _check_result(four_bank_transfer(result.new_donors, result.new_selected, EIGHT, USED8))


def test_invalid_donors_and_both_tightness_requirements():
    with pytest.raises(ValueError, match="four donors"):
        four_bank_transfer(FOUR[:3], USED4, SIX, USED6)
    with pytest.raises(ValueError, match="distinct"):
        four_bank_transfer(FOUR, ((1,1),) + USED4[1:], SIX, USED6)
    with pytest.raises(ValueError, match="perpendicular columns"):
        four_bank_transfer(FOUR, ((0,3),) + USED4[1:], SIX, USED6)
    with pytest.raises(ValueError, match="new selected panel"):
        four_bank_transfer(FOUR, USED4, SIX, ((0,2),) + USED6[1:])
    with pytest.raises(ValueError, match="match all unused"):
        four_bank_transfer(FOUR, USED4, SIX, ((0,),) + USED6[1:])
    bad = ((SIX[0][0],)*6,) + SIX[1:]
    with pytest.raises(ValueError, match="mutually orthogonal"):
        four_bank_transfer(FOUR, USED4, bad, USED6)


def test_missing_rows_follow_by_integrality_in_independent_gauges():
    from sympy import I, Matrix

    units = (1,I,-1,-I)
    for t,square,groups,k in ((4,TEN,GROUPS10,2),(6,FOURTEEN,GROUPS14,3)):
        ordered = [i for group in groups for i in group]
        labels = [g for g,group in enumerate(groups) for i in group]
        # Rephase rows and columns independently, leaving the missing left
        # block and the available right block in their original input gauges.
        rows = [[(square[i][j]+i*i+j//2+2*i) % 4 for j in range(len(square))]
                for i in ordered]
        left = [row[:t] for row in rows]
        lost = choose_absorbing_rows(left,labels)
        assert len(lost) == k and len({labels[i] for i in lost}) == 1
        certificate = panel_divisibility([left[i] for i in lost])
        assert certificate.forces_fourth_roots
        assert certificate.odd_ranks == (() if t == 4 else ((3,6),))
        kept = [i for i in range(len(rows)) if i not in lost]
        matrix = Matrix([[units[e] for e in row] for row in rows])
        missing_left = matrix.extract(lost, range(t))
        kept_left = matrix.extract(kept, range(t))
        kept_right = matrix.extract(kept,range(t,len(rows)))
        recovered = (-missing_left*kept_left.H*kept_right/t).applyfunc(lambda x:x.expand())
        assert recovered == matrix.extract(lost,range(t,len(rows)))


def test_rank_screens_for_split_inert_and_ramified_primes():
    from theory.code.finite_mod128 import paley_exponents
    from theory.code.quaternary_fiber_donors import paley_quaternary_donor
    split = (1-paley_exponents(9)) % 4
    assert panel_divisibility(split[:3]).odd_ranks == ((5,6),)
    deficit = panel_divisibility(split[:4])
    assert deficit.augmented_mask_rank == 4 and deficit.odd_ranks == ((5,7),)
    assert not deficit.forces_fourth_roots
    inert = panel_divisibility(paley_quaternary_donor(5)[:4])
    assert inert.augmented_mask_rank == 4 and inert.odd_ranks == ((3,6),)
    assert not inert.forces_fourth_roots
    real_pair = panel_divisibility(((0,0,0,0),(0,2,0,2)))
    assert real_pair.augmented_mask_rank == 1 and not real_pair.forces_fourth_roots


def test_coherent_remaining_rows_can_force_zero_when_the_mask_test_fails():
    from sympy import I, Matrix, eye
    units = (1,I,-1,-I)
    h = Matrix([[units[e] for e in word] for word in TEN])
    lost = [0,5]
    kept = [i for i in range(10) if i not in lost]
    # A different orthogonal basis for the same two-dimensional left
    # subspace. It is flat on those four columns.
    change = Matrix([[1+I,1-I],[1-I,1+I]])/2
    new_left = (change*h.extract(lost,range(4))).applyfunc(lambda x:x.expand())
    left_words = [tuple(units.index(x) for x in row) for row in new_left.tolist()]
    assert not panel_divisibility(left_words).forces_fourth_roots
    left = h[:, :4]
    for j,i in enumerate(lost):
        left[i,:] = new_left[j,:]
    assert (left.H*left).applyfunc(lambda x:x.expand()) == 10*eye(4)
    right = h[kept,4:]
    glued = left[kept,:].row_join(right)
    assert (glued*glued.H).applyfunc(lambda x:x.expand()) == 10*eye(8)
    answer = (-new_left*left[kept,:].H*right/4).applyfunc(lambda x:x.expand())
    assert answer == (change*h[lost,4:]).applyfunc(lambda x:x.expand())
    assert 0 in answer and any((x*x.conjugate()).expand()==2 for x in answer)


def test_two_components_can_meet_different_coordinates_of_one_uncertified_row():
    from sympy import I, Matrix, eye
    from theory.code.quaternary_fiber_donors import paley_quaternary_donor

    units = (1,I,-1,-I)
    words = paley_quaternary_donor(5).tolist()
    matrix = Matrix([[units[e] for e in row] for row in words])
    lost, kept = [0,1], [2,3,4,5]
    assert not panel_divisibility([words[i][:2] for i in lost]).forces_fourth_roots
    first, second = [2,5], [3,4]
    assert matrix[first,:2]*matrix[second,:2].H == Matrix.zeros(2)
    baseline = None
    for phase in units:
        right = matrix[kept,2:]
        for j,i in enumerate(kept):
            if i in first:
                right[j,:] = right[j,:]*phase
        known = matrix[kept,:2].row_join(right)
        assert (known*known.H).applyfunc(lambda x:x.expand()) == 6*eye(4)
        missing = (-matrix[lost,:2]*matrix[kept,:2].H*right/2).applyfunc(lambda x:x.expand())
        assert all(x in units for x in missing)
        if phase == 1:
            baseline = missing
        else:
            assert any(x==y for x,y in zip(missing[0,:],baseline[0,:]))
            assert any(x!=y for x,y in zip(missing[0,:],baseline[0,:]))


def test_saturated_determinant_and_affine_rank_on_three_consecutive_widths():
    from sympy import GF, I, Matrix, factorial2
    from sympy.polys.matrices import DomainMatrix

    for donors, selected in ((FOUR,USED4), (SIX,USED6), (EIGHT,USED8)):
        t = len(donors[0])
        unused = [[word for i,word in enumerate(bank) if i not in chosen]
                  for bank,chosen in zip(donors,selected)]
        row_ids = [g for g,bank in enumerate(unused) for x in bank]
        left = [word for bank in unused for word in bank]
        chosen = choose_absorbing_rows(left,row_ids)
        assert panel_divisibility([left[i] for i in chosen]).forces_fourth_roots
        if t in (4,8):
            assert len(chosen) >= t//2
        for g,h in combinations(range(4),2):
            if len(unused[g])+len(unused[h]) != t:
                continue
            bank = unused[g]+unused[h]
            stack = Matrix([[(1,I,-1,-I)[e] for e in row] for row in bank])
            determinant = stack.det().expand()
            assert (determinant*determinant.conjugate()).expand() == (2**(t//2)*factorial2(t-1))**2
            masks = Matrix([[1]+[(e-row[0])%2 for e in row] for row in bank])
            assert DomainMatrix.from_Matrix(masks).convert_to(GF(2)).rank() == t-1
