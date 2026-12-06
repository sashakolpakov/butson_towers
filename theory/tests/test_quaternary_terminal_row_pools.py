"""Finite checks for compatible quaternary pools, using direct Gaussian-integer Grams."""

from collections import Counter
from itertools import combinations, product
from math import gcd

import numpy as np
from sympy import I, Matrix, eye, simplify

from theory.code.quaternary_fiber_donors import paley_quaternary_donor


# Products and sums of these units below have integral real and imaginary parts.
ROOTS = (1, 1j, -1, -1j)


def inner(a, b):
    return sum(x * y.conjugate() for x, y in zip(a, b))


def test_every_prefix_at_three_and_four_missing_width_six():
    rows = [(1,) + tail for tail in product(ROOTS, repeat=5) if 1 + sum(tail) == 0]
    assert len(rows) == 100
    neighbors = {a: {b for b in rows if inner(a, b) == 0} for a in rows}
    assert Counter(map(len, neighbors.values())) == {0: 10, 16: 90}
    for pool in neighbors.values():
        remaining = set(pool)
        while remaining:
            v = next(iter(remaining))
            component = {v} | (pool & neighbors[v])
            assert len(component) == 4
            assert all((neighbors[w] & pool) == component - {w} for w in component)
            remaining -= component

    count = 0
    for a, b in combinations(rows, 2):
        if b in neighbors[a]:
            pool = neighbors[a] & neighbors[b]
            assert len(pool) == 3
            assert all(inner(v, w) == 0 for v, w in combinations(pool, 2))
            count += 1
    assert count == 720


def test_four_row_odd_prime_ratio_table():
    for prime, imag, expected_reps in [
        (13, 5, [1, 2, 4]), (17, 4, [1, 2, 3, 6]), (29, 12, [1, 2, 3, 4, 6, 8, 11])
    ]:
        assert imag * imag % prime == prime - 1
        units = {1, imag, prime - 1, prime - imag}
        cosets = {min((a * u) % prime for u in units) for a in range(1, prime)}
        assert sorted(cosets) == expected_reps
        accepted = []
        for coeffs in product(cosets, repeat=3):
            columns = [(1, *z) for z in product(units, repeat=3)
                       if (1 + sum(a * b for a, b in zip(coeffs, z))) % prime == 0]
            if all({(z[i] * pow(z[j], -1, prime)) % prime for z in columns} == units
                   for i, j in combinations(range(4), 2)):
                accepted.append(coeffs)
        assert accepted == [(1, 1, 1)]


def test_width_fourteen_pivot_certificate_at_deficiency_six():
    exponents = paley_quaternary_donor(13)
    exponents = (exponents - exponents[:1] - exponents[:, :1] + exponents[0, 0]) % 4
    matrix = Matrix([[(1, I, -1, -I)[e] for e in row] for row in exponents])
    prefix, known = matrix[:8, :], matrix[8:, :]
    q = (14 * eye(14) - prefix.H * prefix).applyfunc(simplify)
    pivot = q[:6, :6]
    assert pivot.det() == 1024 and gcd(7, 1024) == 1
    assert (known[:, :6] * pivot.inv() * known[:, :6].H).applyfunc(simplify) == eye(6)

    # Independent enumeration in the span of the known six rows. Gaussian
    # integer arithmetic on the real and imaginary parts checks every lift.
    small = known[:, :6]
    delta = small.det()
    left = (small.adjugate() * known * delta.conjugate()).applyfunc(simplify)
    scale = int(delta * delta.conjugate())
    real = np.array(left.applyfunc(lambda x: x.as_real_imag()[0]).tolist(), dtype=int)
    imag = np.array(left.applyfunc(lambda x: x.as_real_imag()[1]).tolist(), dtype=int)
    expected = {tuple(complex(z) for z in known.row(i)) for i in range(6)}
    actual = set()
    for tail in product(ROOTS, repeat=5):
        word = (1,) + tail
        a = np.array([z.real for z in word], dtype=int)
        b = np.array([z.imag for z in word], dtype=int)
        r, s = a @ real - b @ imag, a @ imag + b @ real
        if np.all((r == 0) | (s == 0)) and np.all(abs(r) + abs(s) == scale):
            actual.add(tuple(complex(x // scale, y // scale) for x, y in zip(r, s)))
    assert actual == expected


def test_real_roles_complete_without_a_complex_orthogonal_pair():
    from theory.code.quaternary_terminal_row_pools import select_real_roles
    from theory.code.quaternary_tail_candidates import _inner

    def rows(strings):
        return [tuple(map(int, s)) for s in strings]
    prefix = rows(("0000000000", "0211113333", "0132202200", "0123133021"))
    bank = rows(("0320312120", "0300222120", "0321301321", "0323012102"))
    assert all(_inner(x,y) for x,y in combinations(bank,2))
    for count,limit,height in ((4,8,12),(3,9,11),(2,10,10)):
        result = select_real_roles(prefix, bank[:count], terminal_limit=limit)
        assert result.maximum_real_height == height
        square = np.array(result.square)
        assert np.all(abs(square) == 1)
        np.testing.assert_array_equal(square @ square.T, 20*np.eye(20,dtype=int))
        np.testing.assert_array_equal(square[:height], np.array(result.real_prefix))
    assert select_real_roles(prefix,bank[:3]).square is None


def test_maximal_complex_mixtures_can_both_fail_before_a_real_role_exchange():
    from theory.code.quaternary_terminal_row_pools import select_real_roles
    from theory.code.quaternary_two_banks import select_quaternary_two_banks
    row = lambda s: tuple(map(int, s))
    prefix = list(map(row,("0000000000","0211113333","0132202200","0123133021")))
    left = list(map(row,("0321301321","0303121231")))
    right = list(map(row,("0323012102","0301232012")))
    complete_roles = select_quaternary_two_banks(prefix,left,right)
    assert complete_roles.maximum_height == 6 and complete_roles.certificate == "no_certificate"
    for bank in (left,right):
        assert not np.bitwise_xor.reduce(np.array(prefix+bank) % 2).any()
    direct = select_real_roles(prefix,left+right)
    assert direct.maximum_real_height == 12
    square = np.array(direct.square)
    np.testing.assert_array_equal(square @ square.T,20*np.eye(20))


def test_exceptional_roles_against_all_subsets_at_width_six():
    import pytest
    from theory.code.quaternary_terminal_row_pools import select_real_roles
    prefix = [tuple([0]*6)]
    bank = [tuple(map(int,s)) for s in ("000222","002022","020022")]
    with pytest.raises(ValueError,match="bipartite"):
        select_real_roles(prefix,bank)
    for exceptional in ((1,), (0,1,2)):
        result = select_real_roles(prefix,bank+[tuple((v+1)%4 for v in bank[0])],
                                   exceptional_lines=exceptional)
        # Opposite real roles are always perpendicular here. Equal roles
        # of distinct real sign words have nonzero dot product.
        roles = [(line,role) for line in range(3) for role in range(2)]
        maximum = max(len(chosen) for k in range(7) for chosen in combinations(roles,k)
                      if all(a==b or s!=t for (a,s),(b,t) in combinations(chosen,2)))
        assert result.maximum_real_height == 2+maximum == 4
        square = np.array(result.square)
        np.testing.assert_array_equal(square @ square.T,12*np.eye(12))
    with pytest.raises(ValueError,match="exceptional"):
        select_real_roles(prefix,bank,exceptional_lines=(99,))


def test_all_exchange_spaces_include_incomparable_switches_and_drop_neutral_ones():
    from theory.code.quaternary_terminal_row_pools import _maximum_space_mixtures, _sign_mask
    from theory.code.quaternary_two_banks import _maximum_mixture_chain

    walsh = np.array([[1,1,1,1], [1,-1,1,-1], [1,1,-1,-1], [1,-1,-1,1]])
    mask = np.array([1,1,1,-1])
    old = [np.kron(a, walsh[0]) for a in walsh[:2]]
    new = [np.kron(a, mask) for a in walsh[:2]]
    old.extend(np.kron(walsh[2], b) for b in walsh)
    new.extend(np.kron(walsh[2], b*mask) for b in walsh)
    rows = np.array(old+new)
    old_count = len(old)
    conflicts = [[j for j,y in enumerate(new) if x@y] for x in old]
    graph = [{j for j,y in enumerate(rows) if i != j and x@y} for i,x in enumerate(rows)]
    initial, moves = _maximum_mixture_chain(conflicts, len(new))
    mixtures = _maximum_space_mixtures(initial, moves, graph,
                                       tuple(_sign_mask(tuple(map(int,x))) for x in rows), 16)

    def gram(vertices):
        part = rows[sorted(vertices)]
        return (part.T @ part).tobytes()

    exhaustive = [vs for vs in combinations(range(len(rows)),old_count)
                  if all(y not in graph[x] for x,y in combinations(vs,2))]
    assert len(exhaustive) == 8
    represented = [gram(vs) for vs in mixtures]
    assert len(represented) == 4
    assert set(represented) == {gram(vs) for vs in exhaustive}

    # A second graph has genuine precedence relations. On each Walsh block
    # just one column bank label agrees with a row bank label.
    adjacency = ((0,0), (1,1), (2,2), (0,1), (0,2))
    walsh8 = np.array([[(-1)**((a&b).bit_count()) for b in range(8)] for a in range(8)])
    old = [np.tile(walsh8[i],len(adjacency)) for i in range(3)]
    new = [np.concatenate([walsh8[a if b==j else 3+j] for a,b in adjacency]) for j in range(3)]
    rows = np.array(old+new)
    graph = [{j for j,y in enumerate(rows) if i!=j and x@y} for i,x in enumerate(rows)]
    initial,moves = _maximum_mixture_chain([[j for i,j in adjacency if i==a] for a in range(3)],3)
    masks = tuple(_sign_mask(tuple(map(int,x))) for x in rows)
    represented = [gram(vs) for vs in _maximum_space_mixtures(initial,moves,graph,masks,rows.shape[1])]
    exhaustive = [vs for vs in combinations(range(6),3)
                  if all(y not in graph[x] for x,y in combinations(vs,2))]
    assert len(represented) == len(exhaustive) == 5
    assert set(represented) == {gram(vs) for vs in exhaustive}
