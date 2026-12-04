from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod

import pytest
import sympy as sp


def normalized(rows):
    return tuple(tuple(v * row[0] * rows[0][j] * rows[0][0] for j, v in enumerate(row))
                 for row in rows)


def nonnegative_principal_minors(matrix):
    for width in range(1, len(matrix) + 1):
        for indices in combinations(range(len(matrix)), width):
            determinant = 0
            for p in permutations(range(width)):
                inversions = sum(p[i] > p[j] for i, j in combinations(range(width), 2))
                determinant += (-1)**inversions * prod(
                    matrix[indices[i]][indices[p[i]]] for i in range(width)
                )
            if determinant < 0:
                return False
    return True


@pytest.mark.parametrize("a", [1, 2, 3, 4])
def test_four_by_four_embeddings(a):
    walsh = [[(-1)**((i & j).bit_count()) for j in range(4)] for i in range(4)]
    for b in range(1, 5):
        embeddings = {
            normalized(tuple(tuple(walsh[i][j] for j in cols) for i in rows))
            for cols in permutations(range(4), b) for rows in permutations(range(4), a)
        }
        for interior in product((-1, 1), repeat=(a-1)*(b-1)):
            signs = tuple(tuple(1 if i*j == 0 else interior[(i-1)*(b-1)+j-1]
                                for j in range(b)) for i in range(a))
            slack = [[4 * (i == j) - sum(x*y for x, y in zip(signs[i], signs[j]))
                      for j in range(a)] for i in range(a)]
            assert nonnegative_principal_minors(slack) == (signs in embeddings)


def test_mixed_parity_crop_and_small_singular_values():
    donor = sp.Matrix(32, 32, lambda i, j: (-1)**((int(i) & int(j)).bit_count()))
    columns_out = (0, 1, 2, 4)
    columns = [i for i in range(32) if i not in columns_out]
    rows = list(range(28))
    y = donor.extract(rows, columns)
    assert {sum(v == -1 for v in row) % 2 for row in y.tolist()} == {0, 1}
    supplied = donor.extract(rows, columns_out)
    slack = 32 * sp.eye(28) - y*y.T
    assert slack == supplied * supplied.T and slack.rank() == 4
    assert y.rows**2 - (y.rows - 4)*32 == 16
    assert (y*y.T - 28*sp.eye(28)).rank() == 28


def test_size_two_weighing_blocks_construct_an_endpoint():
    p = sp.eye(4)
    q = sp.Matrix([[0, 1, 1, 1], [-1, 0, 1, -1],
                   [-1, -1, 0, 1], [-1, 1, -1, 0]])
    assert q*q.T == 3 * sp.eye(4)
    j = sp.ones(2)
    contrast = sp.Matrix([[1, -1], [-1, 1]])
    y = sp.kronecker_product(p, j) + sp.kronecker_product(q, contrast)
    assert 12*sp.eye(8) - y*y.T == 4*sp.kronecker_product(sp.eye(4), j)
    a, b = p + q, p - q
    output = a.row_join(b).col_join((-b.T).row_join(a.T))
    assert set(output) == {-1, 1}
    assert output*output.T == 8*sp.eye(8)


def balanced_seven_rows():
    """Enumerate up to permutations preserving the rows assigned so far."""
    order = 7
    matrix = [[0] * order for _ in range(order)]

    def assign_row(i):
        if i == order:
            yield tuple(tuple(row) for row in matrix)
            return
        groups = {}
        for j in range(i+1, order):
            prefix = tuple(matrix[k][j] for k in range(i))
            groups.setdefault(prefix, []).append(j)
        blocks = list(groups.values())

        def assign_block(index, remaining_sum):
            if index == len(blocks):
                if remaining_sum == 0 and any(matrix[i]):
                    yield from assign_row(i+1)
                return
            columns = blocks[index]
            capacity = sum(len(block) for block in blocks[index+1:])
            for values in combinations_with_replacement((-1, 0, 1), len(columns)):
                rest = remaining_sum - sum(values)
                if abs(rest) <= capacity:
                    for j, value in zip(columns, values):
                        matrix[i][j] = matrix[j][i] = value
                    yield from assign_block(index+1, rest)

        yield from assign_block(0, -sum(matrix[i][:i]))

    yield from assign_row(0)


def positive_definite(matrix):
    """Check successive leading minors by fraction-free elimination."""
    current = [list(row) for row in matrix]
    previous = 1
    for k in range(len(current)):
        pivot = current[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1, len(current)):
            for j in range(i, len(current)):
                numerator = pivot * current[i][j] - current[i][k] * current[k][j]
                value, remainder = divmod(numerator, previous)
                assert remainder == 0
                current[i][j] = current[j][i] = value
        previous = pivot
    return True


def test_unrestricted_seven_row_exception():
    records = 0
    survivors = []
    for matrix in balanced_seven_rows():
        assert all(sum(row) == 0 and any(row) for row in matrix)
        records += 1
        slack = [[1733*(i == j) - 1000*v for j, v in enumerate(row)]
                 for i, row in enumerate(matrix)]
        if positive_definite(slack):
            survivors.append(matrix)
    assert records == 611
    assert len(survivors) == 1
    gram = sp.Matrix(survivors[0])
    x = sp.Symbol("x")
    assert gram.charpoly(x).as_expr() == sp.expand(x * (x**3 - 7*x + 7)**2)
    model = (0, -1, 0, 1, 1, 0, -1)
    assert any(all(gram[i, j] == model[(p[j]-p[i]) % 7]
                   for i, j in combinations(range(7), 2)) for p in permutations(range(7)))
