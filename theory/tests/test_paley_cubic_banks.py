"""Exact replay of the two marked Paley banks over F_11[y]/(y³+y+4)."""

import numpy as np
import pytest


P = 11
Q = P**3
INFINITY = Q
Y = P
T = P**2


def element(a, b, c):
    return a % P + P * (b % P) + P**2 * (c % P)


def coordinates(z):
    return z % P, z // P % P, z // P**2


def difference(x, y):
    a, b, c = coordinates(x)
    d, e, f = coordinates(y)
    return element(a - d, b - e, c - f)


def product(x, y):
    a, b, c = coordinates(x)
    d, e, f = coordinates(y)
    cubic = b * f + c * e
    quartic = c * f
    return element(a * d - 4 * cubic, a * e + b * d - cubic - 4 * quartic,
                   a * f + b * e + c * d - quartic)


def power(x, exponent):
    result = 1
    while exponent:
        if exponent % 2:
            result = product(result, x)
        x = product(x, x)
        exponent //= 2
    return result


@pytest.fixture(scope="module")
def character():
    squares = {product(z, z) for z in range(1, Q)}
    assert len(squares) == (Q - 1) // 2
    return np.array([0] + [1 if z in squares else -1 for z in range(1, Q)],
                    dtype=np.int8)


def test_cubic_norm_character_and_trace(character):
    cubic = [(x**3 + x + 4) % P for x in range(P)]
    assert 0 not in cubic  # A cubic with no base-field root is irreducible.
    assert (4 + 27 * 4**2) % P != 0
    assert product(Y, Y) == T
    prime_character = character[:P]
    base_squares = {x**2 % P for x in range(1, P)}
    assert list(prime_character) == [0] + [
        1 if x in base_squares else -1 for x in range(1, P)
    ]
    for z in range(Q):
        norm = power(z, 1 + P + P**2)
        assert 0 <= norm < P
        assert character[z] == prime_character[norm]
    for v in range(P):
        z = element(v, 1, 0)
        assert power(difference(v, Y), 1 + P + P**2) == cubic[v]
        assert power(z, 1 + P + P**2) == -cubic[-v] % P
        conjugates = [coordinates(power(z, k)) for k in (1, P, P**2)]
        assert element(*(sum(col) for col in zip(*conjugates))) == 3 * v % P
    point_count = 1 + sum(w**2 % P == value for value in cubic for w in range(P))
    trace = P + 1 - point_count
    assert trace == 3
    assert sum(int(prime_character[value]) for value in cubic) == -trace
    assert sum(int(character[element(v, 1, 0)]) for v in range(P)) == trace


@pytest.fixture(scope="module")
def paley(character):
    labels = np.arange(Q, dtype=np.int16)
    differences = np.zeros((Q, Q), dtype=np.int16)
    for place in (1, P, P**2):
        axis = (labels // place) % P
        differences += place * ((axis[None, :] - axis[:, None]) % P)
    matrix = np.ones((Q + 1, Q + 1), dtype=np.int8)
    matrix[:Q, :Q] = character[differences]
    np.fill_diagonal(matrix[:Q, :Q], -1)
    return matrix


@pytest.mark.parametrize("symmetric", [False, True])
def test_both_marked_grams_and_reserved_sites(paley, symmetric):
    marked_rows = list(range(P))
    small = list(range(P))
    large = [element(v, u, 0) for u in range(1, P) for v in range(P)]
    plane = set(small + large)
    assert len(plane) == P**2 and set(small).isdisjoint(large)

    if symmetric:
        permutation = [difference(T, j) for j in range(Q)] + [INFINITY]
        matrix = paley[:, permutation]
        assert np.array_equal(matrix, matrix.T)
        marked_cols = marked_rows
        row_for_source = {z: difference(T, z) for z in plane}
        col_for_source = row_for_source
        assert all(permutation[col_for_source[z]] == z for z in plane)
    else:
        matrix = paley
        marked_cols = [element(x, 0, 1) for x in marked_rows]
        row_for_source = {z: element(*coordinates(z)[:2], 1) for z in plane}
        col_for_source = {z: z for z in plane}

    assert len(set(row_for_source.values())) == len(set(col_for_source.values())) == P**2
    assert set(row_for_source.values()).isdisjoint(marked_rows)
    assert set(col_for_source.values()).isdisjoint(marked_cols)
    assert INFINITY not in plane | set(row_for_source.values()) | set(col_for_source.values())
    identity = np.eye(P, dtype=np.int32)
    for finite, border_copies, width in ((small, 1, P + 1), (large, P - 9, P**2 - 9)):
        cols = [col_for_source[z] for z in finite] + [INFINITY] * border_copies
        rows = [row_for_source[z] for z in finite] + [INFINITY] * border_copies
        assert len(cols) == len(rows) == width
        row_panel = matrix[np.ix_(marked_rows, cols)].astype(np.int32)
        col_panel = matrix[np.ix_(rows, marked_cols)].T.astype(np.int32)
        if symmetric:
            assert np.array_equal(row_panel, col_panel)
            assert np.array_equal(row_panel[:, :len(finite)], paley[np.ix_(marked_rows, finite)])
        for panel in (row_panel, col_panel):
            assert np.all(panel[:, len(finite):] == 1)
            core = panel[:, :len(finite)]
            assert np.array_equal(core @ core.T, width * identity - border_copies)
            assert np.array_equal(panel @ panel.T, width * identity)


def test_hyperplane_has_no_second_exact_length_after_averaging(paley):
    plane = np.arange(P**2)
    rows = paley[plane].astype(np.int32)
    inside = rows[:, plane]
    outside = rows[:, P**2:Q]
    within = inside[1:] @ inside[0]
    across = outside[1:] @ outside[0]
    assert np.all(within % 4 == 1)
    assert np.unique(within).size >= 2
    assert int(within.sum()) == 1 - P**2
    assert np.all(within + across == -1)
    # Two different correlations force the inside, outside and border
    # weights of the averaged multiset to agree.
    equations = {(int(x), int(y), 1) for x, y in zip(within, across)}
    first, second = sorted(equations)[:2]
    normal = np.cross(first, second)
    assert normal[0] != 0 and (normal == normal[0]).all()
