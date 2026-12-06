from itertools import combinations, product
from math import prod

import numpy as np
import pytest
from sympy import I, Matrix, Rational

from theory.code.mixed_conference_completion import MixedConferenceFrame, _unit_assignments
from theory.code.quaternary_fiber_donors import paley_quaternary_donor


def fixture(perturb=False):
    full = paley_quaternary_donor(13)
    # In the Paley donor on infinity and F_13, the first six selected axes
    # support a conference of order six. The last eight fall into four pairs.
    indices = [0, 2, 7, 10, 1, 3, 4, 5, 6, 9, 8, 12, 11, 13]
    gauge = np.zeros(14, dtype=int)
    gauge[4] = 2
    full = (full[np.ix_(indices, indices)] + gauge[:,None] + gauge[None,:]) % 4
    re = np.array([1,0,-1,0])[full]
    c = re[:6,:6].copy()
    if perturb:
        c[0,:] *= -1
        c[:,0] *= -1
    h = re[:4,6:10]
    return MixedConferenceFrame(c, h, [3,2]), c, re[:6,6:], full


def all_rows_from_arbitrary_tails(c, b):
    """Independent enumeration: recover a possibly complex head from each physical tail."""
    a = len(c)
    tails = np.array(list(product(range(4), repeat=b.shape[1])))
    real = np.array([1,0,-1,0])[tails] @ b.T
    imag = np.array([0,1,0,-1])[tails] @ b.T
    # x=-y B^T(C+iI)/a.
    xr = imag-real @ c
    xi = -real-imag @ c
    valid = np.all(((xr == 0) & (np.abs(xi) == a)) | ((xi == 0) & (np.abs(xr) == a)),axis=1)
    exponent = {(a,0):0, (0,a):1, (-a,0):2, (0,-a):3}
    lines = set()
    for real_head, imag_head, tail in zip(xr[valid], xi[valid], tails[valid]):
        head = [exponent[r,i] for r,i in zip(real_head,imag_head)]
        row = np.concatenate([head,tail])
        lines.add(tuple((row-row[0]) % 4))
    return lines


@pytest.mark.parametrize("perturb", [False, True])
def test_exhausts_arbitrary_heads_and_tails(perturb):
    plan, c, b, _ = fixture(perturb)
    pools = [list(plan.row_candidates(j)) for j in range(8)]
    assert [len(p) for p in pools] == ([0]*8 if perturb else [2]*8)
    got = {tuple((e-row[0]) % 4 for e in row) for pool in pools for row in pool}
    assert got == all_rows_from_arbitrary_tails(c, b)
    if perturb:
        assert plan.complete() is None


@pytest.mark.parametrize("use_patch", [False, True])
def test_completion_in_each_algorithm(monkeypatch, use_patch):
    plan, _, _, paley = fixture()
    assert plan.partner_score_obstruction is None
    if use_patch:
        monkeypatch.setattr(plan, "_binary_completion", lambda: (False,None))
    square = np.array(plan.complete())
    np.testing.assert_array_equal(square[:6], paley[:6])
    np.testing.assert_array_equal(square[6:,:6], plan.head_lines)
    for j in range(8):
        candidates = set(plan.row_candidates(j))
        assert tuple(paley[6+j]) in candidates and tuple(square[6+j]) in candidates
    re, im = (np.array(table)[square] for table in ([1,0,-1,0], [0,1,0,-1]))
    assert np.array_equal(re @ re.T + im @ im.T, 14*np.eye(14, dtype=int))
    assert np.array_equal(re @ im.T, im @ re.T)


def test_minimum_cost_coordinates_and_marginals():
    plan, _, _, _ = fixture()
    h, v = plan._h, plan._v.rows
    weights = {basis: int(plan._v[:,basis].det())**2
               for basis in combinations(range(h), v)}
    assert sum(weights.values()) == h**v
    assert all(sum(w for basis,w in weights.items() if j in basis) == v*h**(v-1)
               for j in range(h))
    for costs in product(range(3), repeat=h):
        selected = plan._minimum_basis(costs)
        assert weights[tuple(sorted(selected))]
        assert sum(costs[j] for j in selected) == min(
            sum(costs[j] for j in basis) for basis,w in weights.items() if w)


def test_sequential_energy_search_matches_exact_ellipsoid():
    basis = Matrix([[1,1,1], [1,-1,1], [1,1,-1]])
    gram = basis.T*basis/8
    lower, diagonal = gram.LDLdecomposition(hermitian=False)
    precision = gram.inv()
    center = Matrix([Rational(1,2)*(1+I), -I/3, Rational(2,5)])
    options = [(1,I,-1,-I), (I,-1), (-I,1,I)]
    costs = {}
    for choice in product(*options):
        error = Matrix(choice)-center
        costs[choice] = (error.H*precision*error)[0].expand()
    for budget in (0, *set(costs.values())):
        actual = list(_unit_assignments(center, options, lower, diagonal.diagonal(), budget))
        expected = {word for word,cost in costs.items() if cost<=budget}
        assert len(actual) == len(expected) and set(actual) == expected


def test_projection_budgets_for_rows_and_quadrant():
    plan, _, _, full = fixture()
    a, h, v = plan._a, plan._h, plan._v.rows
    roots = (1,I,-1,-I)
    wing = Matrix(2*h, 2*h, lambda i,j: roots[full[a+i,a+j]])
    center = plan._scores*plan._b/(2*h)
    error = (wing-center).expand()
    for j in range(2*h):
        half = error[j,:h]
        assert half == -error[j,h:]
        assert (half*half.H)[0].expand() == Rational(v*(a+2*h),4*h)
    quadrant = error[:h,:h]
    assert sum(z*z.conjugate() for z in quadrant).expand() == Rational(v*(a+2*h),4)
    projection = plan._v.T*plan._v/h
    assert (projection*quadrant*projection-quadrant).expand().is_zero_matrix


def test_rounding_corrects_a_wrong_coordinate_on_second_pass():
    plan, _, _, _ = fixture()
    # This fixture has two possible rows per head. Rounding can repair
    # an error on particular inputs even when uniform uniqueness fails.
    assert not plan.rounding_certified
    true = Matrix([[1,1,1,1]])
    projection = plan._v.T*plan._v/plan._h
    selector = Matrix([[1,0,0,0]])
    # Choose a complex deviation in the free space that places
    # coordinate zero just beyond the bisector between 1 and i.
    center = (true + (I-1)*Rational(11,10)*selector*projection).expand()
    options = [(1,I),(1,),(1,),(1,)]
    assert center[0].as_real_imag()[1] > center[0].as_real_imag()[0]
    assert plan._round_twice(center, options) == true


def test_patch_cost_and_interpolation_on_different_bases():
    plan, _, _, _ = fixture()
    h, v = plan._h, plan._v.rows
    options = plan._cell_options()
    rows, cols = plan._minimum_patch(options)
    assert prod(len(options[i,j]) for i in rows for j in cols) == 4
    assert sum(len(pool) == 1 for (i,j),pool in options.items() if i != j) == 8
    assert sum(z.as_real_imag()[0]**2 for z in plan._sums) == 2*h*(plan._a-1)
    cost = lambda i,j: len(options[i,j]).bit_length()-1
    assert h*h*sum(cost(i,j) for i in rows for j in cols) <= (
        v*v*sum(cost(i,j) for i in range(h) for j in range(h)))

    # Make the cheapest row basis unique and different from the cheapest column basis.
    row_set, col_set = {0,1}, {2,3}
    synthetic = {(i,j): range(1 << ((i not in row_set) + (j not in col_set)))
                 for i in range(h) for j in range(h)}
    rows, cols = plan._minimum_patch(synthetic)
    assert set(rows) == row_set and set(cols) == col_set
    base = Matrix(h,h, lambda i,j: (1+I)*(i+j)**2)
    wing = base + plan._v.T*Matrix([[1,I],[2-I,-1]])*plan._v
    g = wing*plan._k.T
    assert (plan._k*wing-g.T).expand().is_zero_matrix
    offset, slope = plan._interpolate(rows, g[cols,:].T)
    columns = offset + slope*wing[rows,cols]
    assert (columns-wing[:,cols]).expand().is_zero_matrix
    offset, slope = plan._interpolate(cols, g.T)
    assert (offset.T + columns*slope.T-wing).expand().is_zero_matrix


def test_validation():
    plan, c, b, _ = fixture()
    h = b[:4,:4]
    with pytest.raises(ValueError, match="distinct"):
        MixedConferenceFrame(c, h, [0,0])
    with pytest.raises(ValueError, match="conference"):
        MixedConferenceFrame(c+np.eye(6, dtype=int), h, [3,2])
    with pytest.raises(ValueError, match="Hadamard"):
        MixedConferenceFrame(c, np.ones_like(h), [3,2])
    with pytest.raises(ValueError, match="outside"):
        tuple(plan.row_candidates(8))
