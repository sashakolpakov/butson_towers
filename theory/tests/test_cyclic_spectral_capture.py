from functools import reduce
from itertools import product
from math import gcd

import pytest
import sympy as sp


def circulant(half):
    """D has zero diagonal and equal entries at opposite displacements."""
    row = (0, *half, *reversed(half))
    n = len(row)
    return [[row[(j - i) % n] for j in range(n)] for i in range(n)]


def positive_semidefinite(matrix):
    # Each positive pivot replaces the matrix by a positive multiple of
    # its Schur complement. At a zero pivot every entry in its row must vanish.
    while matrix:
        pivot, *border = matrix[0]
        if pivot < 0 or (pivot == 0 and any(border)):
            return False
        tail = [row[1:] for row in matrix[1:]]
        if pivot:
            tail = [[pivot * a - border[i] * border[j] for j, a in enumerate(row)]
                    for i, row in enumerate(tail)]
            common = reduce(gcd, (abs(a) for row in tail for a in row), 0)
            if common > 1:
                tail = [[a // common for a in row] for row in tail]
        matrix = tail
    return True


def accepted_patterns(order):
    result = set()
    for half in product((-1, 0, 1), repeat=(order - 1) // 2):
        if sum(half):
            continue
        difference = circulant(half)
        gram = [[2 * (i == j) - a for j, a in enumerate(row)]
                for i, row in enumerate(difference)]
        if positive_semidefinite(gram):
            result.add(half)
    return result


@pytest.mark.parametrize("order", (3, 5, 9))
def test_no_nonzero_small_component(order):
    assert accepted_patterns(order) == {(0,) * ((order - 1) // 2)}


@pytest.mark.parametrize("order", (4, 6, 8))
def test_even_exceptional_ranks_exclude_strict_upper_bound(order):
    for half in product((-1, 0, 1), repeat=order // 2 - 1):
        if sum(half) != 0 or not any(half):
            continue
        # A zero row sum forces the middle displacement to be even,
        # hence zero for independent norm-two roots.
        row = (0, *half, 0, *reversed(half))
        defect = sp.Matrix(order, order, lambda i, j: row[(j - i) % order])
        gram = 2 * sp.eye(order) - defect
        assert any(gram[:k, :k].det() <= 0 for k in range(1, order + 1))


def test_seven_patterns_and_strict_threshold():
    # Seven row vectors rotating the first seven positions, keeping the
    # eighth fixed. Divide each by two to give squared norm two.
    base = (1, 1, 1, 1, -1, -1, -1)
    model = tuple(-(1 + sum(base[i] * base[(i+s) % 7] for i in range(7))) // 4
                  for s in (1, 2, 3))
    assert model == (-1, 0, 1)
    row = (0, *model, *reversed(model))
    expected = {tuple(row[(u*s) % 7] for s in (1, 2, 3)) for u in (1, 2, 3)}
    assert accepted_patterns(7) == expected | {(0, 0, 0)}
    x = sp.Symbol("x")
    cubic = x**3 - 7*x + 7
    for half in expected:
        char = sp.Matrix(circulant(half)).charpoly(x).as_expr()
        assert char == sp.expand(x * cubic**2)
    # This isolates the largest root: the cubic increases above sqrt(7/3).
    assert cubic.subs(x, sp.Rational(169, 100)) < 0 < cubic.subs(x, sp.Rational(17, 10))
    opposite = sp.Matrix(circulant(tuple(-a for a in model))).charpoly(x).as_expr()
    assert opposite == sp.expand(x * (x**3 - 7*x - 7)**2)
    assert (x**3 - 7*x - 7).subs(x, 3) < 0


def test_fifteen_patterns_and_threshold_equality():
    expected = set()
    for a in (1, 2):
        y = [0 if j == 0 else (1 if j in (a, 5-a) else 2) for j in range(5)]
        half = tuple(int(j % 3 != 0) + y[j % 5] - 2 for j in range(1, 8))
        expected.add(half)
    assert accepted_patterns(15) == expected | {(0,) * 7}
    x = sp.Symbol("x")
    polynomial = x * (x + 3)**2 * (x*x + 5*x - 5)**2 * (x - 2)**8
    for half in expected:
        matrix = sp.Matrix(circulant(half))
        assert matrix.charpoly(x).as_expr() == sp.expand(polynomial)
        assert (2 * sp.eye(15) - matrix).rank() == 7


@pytest.mark.parametrize("b,axes", [
    (3, (1, 2, 3)),
    (7, (1, 1, -1, 2, 3, 2, 4)),
])
def test_binary_library_refill_on_whole_cosets(b, axes):
    library = list(product((-1, 1), repeat=b))
    stride = len(library) + 3
    m = b * stride
    fixed = {0, 2, stride - 2}
    selected = [j for j in range(stride) if j not in fixed]
    sites = [j + k * stride for j in selected for k in range(b)]
    before = [[0] * m for _ in range(4)]
    # The four Walsh rows of these signed coordinate words have zero
    # total correlation on the other three cosets, which stay untouched.
    for j in fixed:
        for k in range(b):
            axis = axes[(j+k) % b]
            for i, row in enumerate(before):
                row[j + k * stride] = (1 if axis > 0 else -1) * (-1)**(
                    (i & (abs(axis) - 1)).bit_count()
                )
    for j, word in zip(selected, library):
        for row in before:
            for k, sign in enumerate(word):
                row[j + k * stride] = sign

    after = [row.copy() for row in before]
    margins = (-4, -2, 2, 6)
    for row, target in zip(after, margins):
        to_negate = [i for i, word in enumerate(library)
                     if sum(word) == (1 if target < 0 else -1)][:abs(target) // 2]
        assert len(to_negate) == abs(target) // 2
        for i, word in enumerate(library):
            # An odd multiplier permutes a power-of-two library. All
            # four rows receive the same permutation and internal rotations.
            j = selected[(3*i + 1) % len(library)]
            for k in range(b):
                row[j + k * stride] = (-1 if i in to_negate else 1) * word[(k+j) % b]

    for old, new, target in zip(before, after, margins):
        assert set(old) == set(new) == {-1, 1}
        assert all(old[j::stride] == new[j::stride] for j in fixed)
        assert sum(old[t] for t in sites) == 0
        assert sum(new[t] for t in sites) == sum(new) - sum(old) == target
    for lag in range(stride, m, stride):
        for words in (before, after):
            for row in words:
                assert sum(row[t] * row[(t+lag) % m] for t in sites) == 0
            assert sum(row[t] * row[(t+lag) % m] for row in words for t in range(m)) == 0


@pytest.mark.parametrize("bad_entry", [-1, 2])
def test_parseval_excess_for_nonbinary_indicator_lift(bad_entry):
    m = 7
    g = (5, 1, 1, 1)
    assert sum(i*i for i in g) == 4*m
    counts = [(m + i) // 2 for i in g]
    rows = [[int(j < count) for j in range(m)] for count in counts]
    if bad_entry == 2:
        rows[1][:2] = [0, 2]
    else:
        rows[1][-2:] = [1, -1]
    assert [sum(row) for row in rows] == counts
    coefficient_excess = sum(a*(a-1) for row in rows for a in row)
    assert coefficient_excess == 2

    # Multiplication by a primitive seventh root on the basis 1,z,...,z^5.
    # Its field trace sums the six nontrivial Fourier evaluations exactly.
    zeta = sp.zeros(6)
    for j in range(5):
        zeta[j+1, j] = 1
    zeta[:, 5] = sp.ones(6, 1) * -1
    powers = [zeta**j for j in range(m)]
    total_power = sp.zeros(6)
    for row in rows:
        value = sum((a * powers[j] for j, a in enumerate(row)), sp.zeros(6))
        conjugate = sum((a * powers[-j % m] for j, a in enumerate(row)), sp.zeros(6))
        total_power += value * conjugate
    assert (total_power - m * sp.eye(6)).trace() == m * coefficient_excess > 2*(m-1)
