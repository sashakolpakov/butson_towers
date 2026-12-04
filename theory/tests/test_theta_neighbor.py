from itertools import product

import pytest
from sympy import Matrix, eye

from theory.code.theta_neighbor import neighbor_unit_lines, recover_neighbor_signs


def walsh(n):
    return Matrix([[(-1) ** (i & j).bit_count() for j in range(n)] for i in range(n)])


@pytest.mark.parametrize(("p", "line"), [
    (3, [1, 1, 1, 0]), (5, [1, 2, 0, 0]), (7, [1, 1, 1, 2]),
])
def test_centered_subset_sum_matches_direct_shell_enumeration(p, line):
    expected = set()
    for y in product(range(-p, p + 1), repeat=len(line)):
        if sum(value**2 for value in y) != p**2:
            continue
        if next(value for value in y if value) < 0:
            continue
        a = y[0] % p
        if any((value - a * base) % p for value, base in zip(y, line)):
            continue
        if a or sum((value // p) * base for value, base in zip(y, line)) % p == 0:
            expected.add(y)
    units = neighbor_unit_lines(line, p)
    assert len(units) == len(expected)
    assert set(units) == expected
    assert units == neighbor_unit_lines([p - 2 * x for x in line], p)
    assert Matrix(units) * Matrix(units).T == p**2 * eye(len(units))


def test_ternary_line_of_support_nine_has_eight_missing_unit_directions():
    units = neighbor_unit_lines([1] * 9 + [0] * 7, 3)
    assert len(units) == 8
    assert (1,) * 9 + (0,) * 7 in units
    assert sum(sum(x != 0 for x in y) == 1 for y in units) == 7
    assert neighbor_unit_lines([1] * 12, 3) == ()


def test_genuine_characteristic_frame_recovers_hadamard_columns():
    n, p = 8, 3
    original = walsh(n)
    u = Matrix([1, 1, 1, 0, 0, 0, 0, 0])
    frame = original * (p * eye(n) - 2 * u * u.T)
    assert any(x % p for x in frame)
    result = recover_neighbor_signs(frame, p)
    assert result * result.T == n * eye(n)
    columns = sorted(tuple(result[0, j] * result[i, j] for i in range(n)) for j in range(n))
    assert columns == sorted(tuple(original[:, j]) for j in range(n))


def test_genuine_characteristic_frame_in_a_nonstandard_neighbor_is_inconclusive():
    # Orthogonal E8 roots in nine coordinates, scaled by three, followed by
    # an H8 frame on the orthogonal copy of Z^8 with first axis (1^9,0^7)/3.
    roots = []
    for i in range(4):
        roots.append([3 * (int(j == 2*i) - int(j == 2*i+1)) for j in range(9)])
    for i in range(4):
        roots.append([1 - 3 * (j in (2*i, 2*i+1, 8)) for j in range(9)])
    signs = walsh(8)
    rows = []
    for i, root in enumerate(roots):
        tail = [3 * signs[i, j] for j in range(1, 8)]
        for sign in (-1, 1):
            rows.append([2 * x + sign for x in root] + [sign * x for x in tail])
    frame = Matrix(rows)
    assert frame * frame.T == 16 * 9 * eye(16)
    assert recover_neighbor_signs(frame, 3) is None


@pytest.mark.parametrize(("vector", "p"), [
    ([], 3), ([0, 3], 3), ([1, 1], 3), ([1.0, 1, 1], 3),
    ([1, 1], 2), ([1, 1, 1], 9),
])
def test_invalid_prime_and_line(vector, p):
    with pytest.raises(ValueError):
        neighbor_unit_lines(vector, p)


def test_invalid_frame_hypotheses_and_rank_two():
    with pytest.raises(ValueError, match="square"):
        recover_neighbor_signs([[1, 1, 1, 1]], 3)
    with pytest.raises(ValueError, match="prime to p"):
        recover_neighbor_signs(eye(12), 3)
    with pytest.raises(ValueError, match="odd integer"):
        recover_neighbor_signs(eye(4), 3)
    with pytest.raises(ValueError, match="Gram"):
        recover_neighbor_signs(walsh(4), 3)
    with pytest.raises(ValueError, match="rank one"):
        recover_neighbor_signs(3 * walsh(4), 3)
    u = Matrix([1, 1, 1, 0, 0, 0, 0, 0])
    v = Matrix([0, 0, 0, 1, 1, 1, 0, 0])
    frame = walsh(8) * (3 * eye(8) - 2 * u * u.T - 2 * v * v.T)
    with pytest.raises(ValueError, match="rank one"):
        recover_neighbor_signs(frame, 3)
