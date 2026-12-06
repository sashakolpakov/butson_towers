"""Compare exact catalogue decisions and signed-support pruning with independent enumeration."""

from itertools import combinations
from random import Random

import pytest
from sympy import Matrix

from theory.code.quaternary_donor_column_pools import DonorColumnPools
from theory.code.quaternary_sparse_catalogue import _fractional_core, _probe_zeros, solve_sparse_catalogue
from theory.tests.test_quaternary_four_bank_transfer import SIX


def pool_at_six():
    h = ((0,0), (0,2))
    phased = ((0,1), (0,3))
    fourier = tuple(tuple(i*j % 4 for j in range(4)) for i in range(4))
    shifted = (fourier[0], tuple((x+1) % 4 for x in fourier[2]), fourier[1], fourier[3])
    return DonorColumnPools((h,h,phased,h), ((0,), (1,), (), ()),
                            (fourier,fourier,shifted,fourier), ((0,), (0,), (0,1), (0,1)))


def inner(a,b):
    return sum((1,1j,-1,-1j)[(x-y) % 4] for x,y in zip(a,b))


def bank_counts(pool, labels):
    return [(tuple(j for j,i in enumerate(labels) if pool.patterns[i][g] == key), len(ids))
            for g,table in enumerate(pool.types) for key,ids in table.items()]


def test_empty_core_selects_forced_unit_columns_and_keeps_their_gauges():
    fixed = tuple(zip(*SIX[0]))[:2]
    bank = tuple(zip(*SIX[0]))[2:]
    extra = (0,0,2,3,1,2)
    res = solve_sparse_catalogue(fixed, bank+(extra,))
    assert res.forced_zero == (4,)
    assert res.core == () and res.affine_nullity == 0
    assert res.chosen == (0,1,2,3) and res.square == SIX[0]
    assert solve_sparse_catalogue(fixed,bank+(extra,),counts=[([4],1)]).square is None
    assert solve_sparse_catalogue(tuple(zip(*SIX[0])), ()).square == SIX[0]


def test_nonempty_core_including_a_unique_fractional_solution_with_no_binary_square():
    pool = pool_at_six()
    fixed = tuple(zip(*pool.left))
    positive = (0,2,4,6,10,11,12,15)
    restricted = [pool.columns[i] for i in positive]
    res = solve_sparse_catalogue(fixed, restricted, counts=bank_counts(pool, positive))
    assert res.core == tuple(range(8)) and res.affine_nullity == 0 and res.square is None
    # Half of each of the eight outer products, with these donor counts,
    # gives an exact resolution. This does not supply four usable columns.
    for i,j in combinations(range(6),2):
        native = inner(tuple(col[i] for col in fixed), tuple(col[j] for col in fixed))
        supplied = inner(tuple(col[i] for col in restricted), tuple(col[j] for col in restricted))
        assert 2*native+supplied == 0
    full = solve_sparse_catalogue(fixed,pool.columns,counts=bank_counts(pool,range(16)))
    assert full.affine_nullity == 5 and set(full.free_indices) <= set(full.core)
    assert full.square is not None
    for labels, count in bank_counts(pool,range(16)):
        assert len(set(full.chosen).intersection(labels)) == count


def test_small_catalogues_against_brute_force_and_exact_signed_nullspaces():
    pool = pool_at_six()
    native = tuple(zip(*pool.left))
    rng = Random(7303)
    for trial in range(36):
        ids = rng.sample(range(16), rng.randrange(2,15))
        bank = [pool.columns[i] for i in ids]
        quotas = bank_counts(pool,ids) if trial % 2 else []
        expected = {selection for selection in combinations(range(len(bank)),4)
                    if all(inner(bank[i],bank[j]) == 0 for i,j in combinations(selection,2))
                    and all(len(set(selection).intersection(group)) == q for group,q in quotas)}
        answer = solve_sparse_catalogue(native,bank,counts=quotas)
        assert bool(answer.square) == bool(expected)
        if expected:
            assert answer.chosen in expected
            assert all(not set(answer.forced_zero).intersection(sel) for sel in expected)
            assert answer.square == tuple(zip(*native, *(bank[i] for i in answer.chosen)))
        gram = Matrix([[round(abs(inner(a,b))**2) for a in bank] for b in bank])
        for v in gram.nullspace():
            assert {i for i,x in enumerate(v) if x} <= set(answer.core)


def test_orthogonal_probes_survive_as_probes_after_their_weights_are_zero():
    edges = ((0,1),(0,3),(0,4),(1,2),(1,4),(2,3))
    neighbors = [0]*5
    for i,j in edges:
        neighbors[i] |= 1 << j
        neighbors[j] |= 1 << i
    assert _probe_zeros(neighbors) == 1 << 4
    # The Petersen graph has degree three everywhere but no triangle or
    # square, so the auxiliary triangle rule by itself empties the core.
    neighbors = [0]*10
    for i in range(5):
        for a,b in ((i,(i+1)%5), (i,i+5), (i+5,(i+2)%5+5)):
            neighbors[a] |= 1 << b
            neighbors[b] |= 1 << a
    assert all(mask.bit_count()==3 for mask in neighbors)
    assert _fractional_core(neighbors, (1<<10)-1) == 0


def test_inputs_and_empty_catalogues():
    cols = tuple(zip(*SIX[0]))
    assert solve_sparse_catalogue(cols[:2],()).square is None
    with pytest.raises(ValueError,match="distinct"):
        solve_sparse_catalogue(cols[:1],(cols[1],tuple((e+2)%4 for e in cols[1])))
    with pytest.raises(ValueError,match="perpendicular"):
        solve_sparse_catalogue(cols[:1],cols[:1])
    with pytest.raises(ValueError,match="2 modulo 4"):
        solve_sparse_catalogue(((0,0,0,0),),())
    with pytest.raises(ValueError,match="width"):
        solve_sparse_catalogue(cols[:1],((0,0),))
    with pytest.raises(ValueError,match="count labels"):
        solve_sparse_catalogue(cols[:1],cols[1:],counts=[((0,0),1)])
