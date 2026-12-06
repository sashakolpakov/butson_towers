from itertools import combinations, product

import pytest

from theory.code.quaternary_fiber_selection import select_quaternary_row


def brute_force(baseline, fibers, count, constraints):
    units = (1, 1j, -1, -1j)
    answers = set()
    for subset in combinations(fibers, count):
        row = list(baseline)
        for fiber in subset:
            for j in fiber:
                row[j] = (row[j] + 2) % 4
        if all(sum(units[a] * units[b].conjugate() for a, b in zip(row, word)) == 0
               for word in constraints):
            answers.add(tuple(row))
    return answers


def test_only_two_of_four_masks_work():
    baseline = (0, 0, 0, 0)
    fibers = [(j,) for j in range(4)]
    constraints = [(0, 0, 0, 2), (1, 1, 3, 1)]
    expected = {(2, 0, 0, 0), (0, 2, 0, 0)}
    assert brute_force(baseline, fibers, 1, constraints) == expected
    assert select_quaternary_row(baseline, fibers, 1, constraints) in expected


def test_all_four_letter_words_against_direct_enumeration():
    baseline = (0, 1, 3, 2)
    fibers = [(0,), (1, 2), (3,)]
    for word in product(range(4), repeat=4):
        for constraints in ([word], [word, (3, 2, 0, 1)]):
            for count in range(len(fibers) + 1):
                expected = brute_force(baseline, fibers, count, constraints)
                actual = select_quaternary_row(baseline, fibers, count, constraints)
                if expected:
                    assert actual in expected
                else:
                    assert actual is None


def test_recover_multi_fiber_witness_with_untouched_positions():
    baseline = [3, 0, 1, 0, 1, 2, 0, 2]
    fibers = [(1, 2), (3,), (4, 6), (5,)]
    constraints = [(3, 2, 3, 0, 3, 2, 2, 0), (3, 1, 1, 1, 1, 3, 2, 3)]
    # Flipping (1, 2) and (5,) gives four opposite pairs against each word.
    expected = brute_force(baseline, fibers, 2, constraints)
    assert (3, 2, 3, 0, 1, 0, 0, 2) in expected
    assert select_quaternary_row(baseline, fibers, 2, constraints) in expected


def test_empty_constraints_and_no_optional_coordinates():
    assert select_quaternary_row([0, 1], [(0,), (1,)], 2, []) == (2, 3)
    assert select_quaternary_row([0, 2], [], 0, [(1, 1)]) == (0, 2)
    assert select_quaternary_row([0, 2], [], 0, [(1, 3)]) is None


@pytest.mark.parametrize("fibers,count,words", [
    ([(0,), (0,)], 1, []), ([(1, 1)], 0, []), ([(2,)], 0, []),
    ([(-1,)], 0, []), ([(0.5,)], 0, []), ([(0,)], 2, []),
    ([], -1, []), ([], 0.5, []), ([], 0, [(1,)]), ([], 0, [(0, 4)]),
])
def test_invalid_inputs(fibers, count, words):
    with pytest.raises(ValueError):
        select_quaternary_row([1, 2], fibers, count, words)
