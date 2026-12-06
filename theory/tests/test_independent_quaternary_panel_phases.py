from itertools import combinations, product

import numpy as np
import pytest

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.quaternary_triple_quadruples import _paley_row


def walsh_exponents(order):
    return np.array([[2*((i & j).bit_count() % 2) for j in range(order)]
                     for i in range(order)])


def cartesian(rows):
    exponents = np.asarray(rows)
    return np.array([1, 0, -1, 0])[exponents], np.array([0, 1, 0, -1])[exponents]


def gram(left, right):
    x, y = cartesian(left)
    z, w = cartesian(right)
    return x @ z.T + y @ w.T, y @ z.T - x @ w.T


def check_pools(pools, sizes):
    for rows, size in zip(pools, sizes, strict=True):
        assert len(rows) == size
        normalized = (rows - rows[:, :1]) % 4
        assert len(np.unique(normalized, axis=0)) == size
        re, im = gram(rows, rows)
        assert np.all((re != 0) | (im != 0))
    for left, right in combinations(pools, 2):
        re, im = gram(left, right)
        assert not (re.any() or im.any())


@pytest.mark.parametrize("k", [2, 3, 4])
def test_independent_phase_positions(k):
    head = paley_quaternary_donor(5)
    tail = walsh_exponents(8)
    pools = []
    for a, b in zip(head, tail):
        words = [np.concatenate([a, *((b + phase) % 4 for phase in phases)])
                 for phases in product(range(4), repeat=k-1)]
        pools.append(np.stack(words))
    check_pools(pools, [4**(k-1)] * 6)


def test_full_span_width_fourteen_and_integer_grams():
    # N=14, a=6, h=4, u=4, v=2. All 14 ambient dimensions are used.
    head = paley_quaternary_donor(5)
    tail = walsh_exponents(4)
    pools = []
    basis = []
    for j in range(6):
        if j < 4:
            b = tail[j//2]
            phases = [(z, (z + 2*(j % 2)) % 4) for z in range(4)]
            independent = (0, 2)
        else:
            b = tail[j-2]
            phases = list(product(range(4), repeat=2))
            independent = (0, 2, 8)
        words = np.stack([np.concatenate([head[j], (b+z) % 4, (b+w) % 4])
                          for z, w in phases])
        pools.append(words)
        basis.extend(words[list(independent)])
    check_pools(pools, [4]*4 + [16]*2)
    re, im = gram(basis, basis)
    assert not im.any()
    np.testing.assert_array_equal(np.diag(re), np.full(14, 14))
    np.testing.assert_array_equal(np.count_nonzero(re, axis=1)-1, [1]*8 + [2]*6)
    # Two-row blocks have Gram [[14,-2],[-2,14]]. The three-row blocks
    # have determinant 16 times the product of their three panel widths.
    offset = 0
    for d in (2, 2, 2, 2, 3, 3):
        block = re[offset:offset+d, offset:offset+d]
        if d == 2:
            assert (block == [[14, -2], [-2, 14]]).all()
        else:
            assert (block == [[14, 6, 6], [6, 14, -2], [6, -2, 14]]).all()
        offset += d
    stacked = np.stack(basis)
    dre, dim = gram(head[4:].T, head[4:].T)
    cre, cim = gram(stacked[:, :6].T, stacked[:, :6].T)
    np.testing.assert_array_equal(cre, 12*np.eye(6, dtype=int) + dre)
    np.testing.assert_array_equal(cim, dim)
    assert np.count_nonzero((cre != 0) | (cim != 0))-6 >= 6*(6-2)//2
    # Literal doubled sign matrix rather than doubling the conflict count.
    x, y = cartesian(stacked)
    real_square = np.block([[x-y, -(x+y)], [x+y, x-y]])
    assert np.all(abs(real_square) == 1)
    real_gram = real_square @ real_square.T
    np.testing.assert_array_equal(real_gram, 2*np.kron(np.eye(2, dtype=int), re))


def test_every_three_summand_repair_at_width_sixty_two_has_one_of_thirty_heads():
    # a=30, h=16, v=2. On three head indices the constant and three pair
    # products have rank four iff the four projective sign patterns appear.
    head = paley_quaternary_donor(29)
    for triple in combinations(range(30), 3):
        outside = [j for j in range(30) if j not in triple]
        x = head[np.ix_(triple, outside)]
        assert not (x % 2).any()
        patterns = ((x[1:] - x[0]) % 4).T
        assert len(np.unique(patterns, axis=0)) == 4
    # A nonzero word on one tail half, in up to six row directions, has
    # support at least ceil(16/6)=3. Equal heads would require at most two.
    assert 16 > 2*3*2


@pytest.mark.parametrize("prime,h", [(11, 8), (23, 16)])
def test_real_sign_square_with_edge_and_triangle_row_components(prime, h):
    a = prime+1
    n = a+2*h
    u, v = 3*a-n, n-2*a
    b = np.where(walsh_exponents(h) == 0, 1, -1)
    rows = []
    for j in range(a):
        head = np.where(_paley_row(prime, j) == 0, 1, -1)
        if j < u:
            tail = b[j//2]
            second_sign = (-1)**(j % 2)
            patterns = [(1, second_sign), (-1, -second_sign)]
        else:
            tail = b[u//2 + j-u]
            patterns = [(1, 1), (1, -1), (-1, 1)]
        rows.extend(np.concatenate([head, z*tail, w*tail]) for z,w in patterns)
    square = np.stack(rows)
    assert square.shape == (n, n) and np.all(np.abs(square) == 1)
    re = square @ square.T
    np.testing.assert_array_equal(np.diag(re), np.full(n, n))
    np.testing.assert_array_equal(np.count_nonzero(re, axis=1)-1, [1]*(2*u)+[2]*(3*v))
    assert np.count_nonzero(re)-n == n+3*v
