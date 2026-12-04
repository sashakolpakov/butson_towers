from itertools import product

import numpy as np
import pytest
from sympy import Matrix, Quaternion, Rational, diag, eye, zeros

from theory.code.theta_linear_multiplier import WilliamsonMultiplier, linear_multiplier


ROWS3 = ((1, 1, 1), (-1, 1, 1), (-1, 1, 1), (-1, 1, 1))
Q3 = (0, 1, 1, 1)


@pytest.mark.parametrize(("triples", "sign_entries"), [
    ((), 0), ((1,), 180), ((0, 2), 504), ((0, 1, 2), 972),
])
def test_literal_rational_embedding_and_both_grams(triples, sign_entries):
    recipe = WilliamsonMultiplier(ROWS3, triples, quaternion=Q3)
    n = recipe.order
    matrix = Matrix(n, n, recipe.entry)
    assert all(x % 2 for x in matrix)
    assert sum(abs(x) == 1 for x in matrix) == sign_entries
    assert matrix * matrix.T == matrix.T * matrix == 108 * eye(n)

    # Build the original projection expression independently of the block lookup.
    h = zeros(12)
    e = zeros(n, 12)
    k = 0
    for i in range(3):
        for j in range(3):
            coeffs = [x[(j-i) % 3] for x in ROWS3]
            h[4*i:4*i+4, 4*j:4*j+4] = Quaternion(*coeffs).product_matrix_right
        count = 3 if i in triples else 1
        block = Quaternion(*Q3).product_matrix_left / 3 if count == 3 else eye(4)
        for _ in range(count):
            e[4*k:4*k+4, 4*i:4*i+4] = block
            k += 1
    p = e * e.T
    local = diag(*[Quaternion(*Q3).product_matrix_right] * (n // 4))
    assert matrix == 3*e*h*e.T + 6*local*(eye(n)-p)


@pytest.mark.parametrize("m", [1, 3, 9, 11, 22])
def test_automatic_prime_and_dyadic_recipes(m):
    recipe = linear_multiplier(m)
    n = 4*m
    matrix = Matrix(n, n, recipe.entry)
    assert recipe.order == n
    assert all(x % 2 for x in matrix)
    assert matrix * matrix.T == matrix.T * matrix == 4*recipe.multiplier*eye(n)
    if m in (11, 22):
        assert recipe.core.width == 7
        assert len(recipe.core.tripled_groups) == 2
        assert recipe.multiplier == (m // 11) * 63


def test_ordinary_dyadic_branch_can_index_a_large_order():
    m = 3 << 15
    recipe = linear_multiplier(m)
    assert recipe.order == 393216
    assert recipe.multiplier == m
    recipe.core.verify()
    assert all(recipe.entry(i, j) in (-1, 1)
               for i, j in product((0, 1, recipe.order - 1), repeat=2))


def test_one_group_ternary_descent_with_a_chosen_quaternion():
    rows = [(1, a, b, c, c, b, a) for a, b, c in
            [(-1, -1, -1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)]]
    recipe = WilliamsonMultiplier(rows, [0], quaternion=(2, -1, -1, -1))
    m = Matrix(36, 36, recipe.entry)
    t = Quaternion(0, 1, 1, 1).product_matrix_left
    descended = m * diag(*[t]*9) / 3
    assert all(x.is_Integer and x % 2 for x in descended)
    assert descended * descended.T == descended.T * descended == 84 * eye(36)


def test_invalid_source_size_coefficients_and_coordinates():
    with pytest.raises(ValueError, match="odd-length"):
        WilliamsonMultiplier(np.ones((4, 2), dtype=int), [])
    with pytest.raises(ValueError, match="symmetric"):
        WilliamsonMultiplier([[1, -1, 1]] * 4, [])
    with pytest.raises(ValueError, match="Gram"):
        WilliamsonMultiplier([[1, 1, 1]] * 4, [])
    with pytest.raises(ValueError, match="distinct"):
        WilliamsonMultiplier(ROWS3, [0, 0])
    with pytest.raises(ValueError, match="norm"):
        WilliamsonMultiplier(ROWS3, [0], quaternion=(1, 0, 0, 0))
    for value in (-1, 0, 1.0, True):
        with pytest.raises(ValueError):
            linear_multiplier(value)
    recipe = linear_multiplier(11)
    for i in [-1, recipe.order, Rational(1, 2)]:
        with pytest.raises(ValueError):
            recipe.entry(0, i)
