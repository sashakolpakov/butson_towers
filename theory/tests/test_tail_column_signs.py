from itertools import product

import pytest
from sympy import Rational

from theory.code.tail_column_signs import relative_column_signs


def row_space(rows, prime):
    return {
        tuple(sum(a * b for a, b in zip(coefficients, column)) % prime
              for column in zip(*rows))
        for coefficients in product(range(prime), repeat=len(rows))
    }


@pytest.mark.parametrize("prime", [3, 5, 7])
@pytest.mark.parametrize(("source", "target"), [
    ([[1, 0, 1, 1], [0, 1, 1, 1]], [[2, 1, 1, 1], [1, 0, 1, 1]]),
    ([[1, 0, 1, 1], [0, 1, 1, 1]], [[1, 0, 1, 1], [0, 1, 1, -1]]),
    ([[1, 0, -1, 0], [0, 0, 0, 1]], [[0, 0, 0, 2], [1, 0, 1, 1]]),
    ([[1, 0, 2]], [[1, 0, 1]]),
    ([[1, 0, 0]], [[0, 1, 0]]),
    ([[0, 0, 0]], [[0, 0, 0], [0, 0, 0]]),
    ([[1, 0]], [[1, 0], [0, 1]]),
])
def test_all_orientations_match_exhaustive_row_spaces(prime, source, target):
    base = row_space(source, prime)
    goal = row_space(target, prime)
    expected = set()
    for signs in product([-1, 1], repeat=len(source[0])):
        switched = {tuple(x * s % prime for x, s in zip(row, signs)) for row in base}
        if switched == goal:
            expected.add(signs)

    solution = relative_column_signs(source, target, prime)
    actual = set()
    if solution is not None:
        signs, components = solution
        for switches in product([-1, 1], repeat=len(components)):
            assignment = list(signs)
            for sign, component in zip(switches, components):
                for index in component:
                    assignment[index] *= sign
            actual.add(tuple(assignment))
    assert actual == expected


@pytest.mark.parametrize(("source", "target", "prime"), [
    ([[1]], [[1]], 2), ([[1]], [[1]], 9),
    ([[1]], [[1, 1]], 3), ([[Rational(1, 2)]], [[1]], 3),
])
def test_invalid_inputs(source, target, prime):
    with pytest.raises(ValueError):
        relative_column_signs(source, target, prime)
