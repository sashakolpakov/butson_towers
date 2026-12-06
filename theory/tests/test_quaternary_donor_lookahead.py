from itertools import product
from random import Random

import numpy as np
import pytest

from theory.code.quaternary_donor_lookahead import _solve_tables, lookahead_donor_columns
from theory.code.quaternary_four_bank_transfer import four_bank_transfer
from theory.tests.test_quaternary_four_bank_transfer import (
    EIGHT, FOUR, FOURTEEN, GROUPS10, SIX, TEN, USED4, USED6, USED8, _check_result, _check_square,
)


PAIRS = ((0,1,2), (0,4,5), (2,0,2), (2,3,4), (3,0,4), (3,2,3))
TARGET = tuple(row[6:] for row in FOURTEEN)


def swap_columns(donors, pairs):
    banks = [[list(row) for row in bank] for bank in donors]
    for g, j, k in pairs:
        reference = banks[g][USED6[g][0]]
        phase = (reference[j] - reference[k]) % 4
        for row in banks[g]:
            row[j], row[k] = (row[k]+phase) % 4, (row[j]-phase) % 4
    return tuple(tuple(map(tuple, bank)) for bank in banks)


def free_rows(banks):
    return tuple(row for bank, ids in zip(banks, USED6)
                 for i, row in enumerate(bank) if i not in ids)


def cross_zero(left, right):
    a, b = np.asarray(left), np.asarray(right)
    # Check by directly counting the four possible exponent differences.
    differences = (b[:,None,:] - a[:,:,None]) % 4
    return (np.array_equal((differences==0).sum(0), (differences==2).sum(0))
            and np.array_equal((differences==1).sum(0), (differences==3).sum(0)))


def test_current_square_kept_literally_and_next_square_recovered():
    hidden = (PAIRS[0], PAIRS[1], PAIRS[3], PAIRS[4])
    scrambled = swap_columns(SIX, hidden)
    first = four_bank_transfer(FOUR, USED4, scrambled, USED6, max_repairs=0)
    assert first.square == tuple(TEN[i] for group in GROUPS10 for i in group)
    _check_result(first)
    assert not cross_zero(free_rows(first.new_donors), TARGET)
    fit = lookahead_donor_columns(first.new_donors, first.new_selected, TARGET)
    assert fit.swapped_pairs == hidden
    assert fit.solver_nodes == 1
    assert fit.next_left == tuple(r[:6] for r in FOURTEEN)
    for old, new, used in zip(first.new_donors, fit.donors, fit.selected):
        assert [old[i] for i in used] == [new[i] for i in used]
        _check_square(new)
    assert cross_zero(fit.next_left,TARGET)
    second = four_bank_transfer(fit.donors, fit.selected, EIGHT, USED8, max_repairs=0)
    assert second.square == FOURTEEN
    _check_result(second)


def test_one_or_several_future_anchors_match_all_64_hidden_assignments():
    rng = Random(164)
    banks = swap_columns(SIX, (PAIRS[1], PAIRS[3]))
    possibilities = []
    for choice in product((0,1), repeat=len(PAIRS)):
        swaps = tuple(p for p, on in zip(PAIRS, choice) if on)
        possibilities.append(free_rows(swap_columns(banks,swaps)))
    examples = [[row[:k] for row in TARGET] for k in (1,3,8)]
    examples.extend([tuple(rng.randrange(4) for _ in range(k)) for _ in TARGET]
                    for k in (1,1,3))
    success = set()
    for future in examples:
        expected = any(cross_zero(left,future) for left in possibilities)
        result = lookahead_donor_columns(banks, USED6, future)
        assert (result is not None) == expected
        if result is not None:
            assert result.next_left in possibilities and cross_zero(result.next_left,future)
        success.add(expected)
    assert success == {False,True}


def test_binary_relations_and_a_strictly_ternary_relation():
    # On this long chain each four-bit table has just two possible words.
    chain = [((j,j+1,j+2,j+3), (0,15)) for j in range(100)]
    assignment, nodes = _solve_tables(103,chain + [((0,), (1,))])
    assert assignment == (1,)*103 and nodes == 1
    exact_one = [((0,1,2),(1,2,4))]
    assignment, nodes = _solve_tables(3,exact_one)
    assert sum(assignment)==1 and nodes>1
    assert _solve_tables(3,exact_one + [((0,1),(0,3)), ((1,2),(0,3))])[0] is None


def test_small_table_solver_matches_direct_enumeration():
    rng = Random(257)
    for _ in range(80):
        n = 5
        tables = []
        for _ in range(5):
            terms = tuple(rng.sample(range(n),rng.randrange(1,5)))
            allowed = tuple(i for i in range(1 << len(terms)) if rng.randrange(3))
            tables.append((terms,allowed))
        def satisfies(x):
            return all(sum(x[v] << j for j,v in enumerate(terms)) in allowed
                       for terms,allowed in tables)
        possible = [x for x in product((0,1),repeat=n) if satisfies(x)]
        answer, _ = _solve_tables(n,tables)
        assert (answer in possible) if possible else answer is None


def test_larger_classes_empty_reference_and_wrong_target_height():
    with pytest.raises(ValueError,match="more than twice"):
        lookahead_donor_columns(SIX,((0,),*USED6[1:]), [(0,)]*15)
    with pytest.raises(ValueError,match="reference row"):
        lookahead_donor_columns(SIX,((),*USED6[1:]), [(0,)]*16)
    with pytest.raises(ValueError,match="unused donor row"):
        lookahead_donor_columns(SIX,USED6,TARGET[:-1])
