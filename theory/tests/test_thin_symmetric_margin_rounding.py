from random import Random

import numpy as np
import pytest
from sympy import Matrix, Rational, diag, eye, ones, zeros


def skew_paley_pair(p, duplicate=False):
    d = p+1
    h = np.eye(d, dtype=int)
    h[0, 1:] = 1
    h[1:, 0] = -1
    for i in range(p):
        for j in range(p):
            if i != j:
                h[i+1, j+1] = 1 if pow((j-i) % p, (p-1)//2, p) == 1 else -1
    assert np.array_equal(h+h.T, 2*np.eye(d))
    assert np.array_equal(h @ h.T, d*np.eye(d))
    raw = np.concatenate((h, -h.T))
    types = (raw*raw[:, :1]).T
    pairs = np.zeros((2*d, d), dtype=int)
    for i in range(d):
        pairs[i, i] = raw[i, 0]
        pairs[d+i, i] = -raw[d+i, 0]
    if duplicate:
        types = np.column_stack((types, types[:, 0]))
        pairs = np.vstack((pairs, np.zeros((1, d), dtype=int)))
    return Matrix(types), Matrix(pairs)


def round_in_congruence(x, residue, stride, rng):
    quotient = (x-residue)/stride
    low = quotient.floor()
    rest = quotient-low
    up = rng.randrange(int(rest.q)) < int(rest.p)
    return residue + stride*(low+int(up))


def integral(m):
    return all(x.is_Integer for x in m)


@pytest.mark.parametrize("p", [3, 7, 11])
def test_disjoint_label_pairs_give_bounded_right_inverse(p):
    v, pairs = skew_paley_pair(p)
    d = v.rows
    assert v*pairs == 2*eye(d)
    assert pairs.T*pairs == 2*eye(d)
    assert v*v.T == 2*d*eye(d)
    assert v[0, :] == ones(1, 2*d)


def test_symmetric_congruences_and_prefix_differences_on_duplicate_types():
    rng = Random(118)
    v, pairs = skew_paley_pair(3, duplicate=True)
    d, g = v.shape
    classes = [list(range(8*i, 8*i+8)) for i in range(g)]
    classes[-1].extend(range(8*g, 8*g+8))
    n = sum(map(len, classes))
    jmat = zeros(n, g)
    for e, labels in enumerate(classes):
        for i in labels:
            jmat[i, e] = 1
    rmat = jmat*diag(*[Rational(1, len(labels)) for labels in classes])
    assert jmat.T*rmat == eye(g)

    # These two vectors have zero weighted class sum, even across labels
    # that carry the same sign pattern. They perturb individual line counts.
    u, z = zeros(n, 1), zeros(n, 1)
    u[classes[0][0]], u[classes[-1][0]] = 1, -1
    z[classes[0][1]], z[classes[-1][1]] = 1, -1
    word = ones(n, 1)
    for i in classes[1][:4]:
        word[i] = -1
    x0 = ones(n)/2 + word*word.T/8 + (u*z.T+z*u.T)/9
    scores = x0*jmat*v.T
    assert scores.row(0) != scores.row(classes[1][0]) and integral(scores)
    assert all((scores[i, a]-scores[i, 0]) % 2 == 0 for i in range(n) for a in range(d))

    select = eye(g)[:, 0]
    mark = eye(d)[0, :]
    l0 = select*mark + pairs*(eye(d)-v[:, 0]*mark)/2
    assert v*l0 == eye(d) and integral(l0*v)
    a = eye(g)-pairs*v/2
    totals0 = jmat.T*x0*jmat
    h = totals0*v.T
    formal = h*l0.T+l0*h.T-l0*v*h*l0.T
    assert formal == formal.T and integral(formal) and formal*v.T == h
    prime = zeros(g)
    for e in range(g):
        for f in range(e, g):
            prime[e, f] = prime[f, e] = round_in_congruence(totals0[e, f], formal[e, f], 4, rng)
    totals = formal+a*(prime-formal)*a.T
    assert integral(totals) and totals*v.T == h and totals == totals.T
    assert totals-totals0 == a*(prime-totals0)*a.T != zeros(g)
    xa = x0+rmat*(totals-totals0)*rmat.T
    assert xa*jmat*v.T == scores and jmat.T*xa*jmat == totals

    raw = zeros(n, g)
    diff = eye(n)
    chosen = zeros(n, g)
    original = xa*jmat
    for e, group in enumerate(classes):
        prefix = zeros(g, 1)
        last = zeros(g, 1)
        for pos, i in enumerate(group):
            prefix += original.row(i).T
            if pos + 1 == len(group):
                rounded = prefix
            else:
                formal_prefix = l0*v*prefix
                trial = Matrix([round_in_congruence(prefix[h], formal_prefix[h], 2, rng)
                                for h in range(g)])
                raw[i, :] = (trial-prefix).T
                rounded = formal_prefix + a*(trial-formal_prefix)
            assert integral(rounded) and v*rounded == v*prefix
            if pos:
                diff[i, group[pos-1]] = -1
            chosen[i, :] = (rounded-last).T
            last = rounded
    dmat = chosen-original
    assert dmat == diff*raw*a.T != zeros(n, g)
    assert jmat.T*dmat == zeros(g) and dmat*v.T == zeros(n, d)
    x1 = xa+dmat*rmat.T+rmat*dmat.T
    assert x1 == x1.T and x1*jmat == chosen and integral(chosen)
    assert x1*jmat*v.T == scores and jmat.T*x1*jmat == totals


def lifted_walsh_bank(d):
    from search.code.dyadic_partial_lift import sylvester
    from theory.code.multiscale_anchors import _library

    # Reuse a whole library as an additional, separately labelled bank.
    v, _, library = _library(d, sylvester(d))
    v = Matrix(v)
    g = v.cols
    scales = sorted(library, reverse=True)
    selectors = [eye(g)] + [Matrix(library[b][0]) for b in scales]
    transforms = [Matrix(library[b][1]) for b in scales]
    transfers = [transforms[0].T*v/(2*d)]
    transfers += [child.T*parent/b for parent, child, b in zip(transforms, transforms[1:], scales[1:])]
    offsets = [0, g] + [g+i*d for i in range(1, len(scales)+1)]
    lift = zeros(offsets[-1], offsets[-2])
    for i, m in enumerate(transfers):
        a, b, c = offsets[i:i+3]
        lift[a:b, a:b] = eye(b-a)
        lift[b:c, a:b] = -m
    synthesis = Matrix.hstack(*selectors)
    assert v*synthesis*lift == zeros(d, lift.cols)
    assert v*selectors[-1] == 2*eye(d)
    gamma = synthesis*lift
    top_rows = [i for i in range(g) if any(selectors[1][i, :])]
    assert max(sum(abs(x) for x in gamma[i, :]) for i in range(g) if i not in top_rows) <= 4
    return v, offsets, transfers, lift, synthesis, gamma


def test_lifted_vector_rounding_and_automatic_terminal_coordinate():
    rng = Random(29)
    v, offsets, transfers, lift, synthesis, gamma = lifted_walsh_bank(4)
    g = v.cols
    x = gamma[:, :g]*Matrix([Rational((7*i+3) % 19, 7) for i in range(g)])
    source = x.col_join(zeros(lift.cols-g, 1))
    rounded = zeros(lift.cols, 1)
    for i in range(len(transfers)):
        a, b = offsets[i:i+2]
        offset = (zeros(b-a, 1) if not i
                  else -transfers[i-1]*rounded[offsets[i-1]:a, :])
        for j in range(b-a):
            rounded[a+j] = round_in_congruence(source[a+j]+offset[j], 0, 2, rng)-offset[j]
    y = lift*rounded
    assert integral(y)
    assert all(t % 2 == 0 for t in y[:lift.cols, :])
    assert all(abs(t)<2 for t in rounded-source)
    assert v*synthesis*y == zeros(v.rows, 1)
    assert synthesis*y-x == gamma*(rounded-source)


def test_lifted_symmetric_total_rounding_has_integral_terminal_corner():
    rng = Random(31)
    v, offsets, transfers, lift, synthesis, gamma = lifted_walsh_bank(4)
    g, d = v.cols, v.rows
    m = len(transfers)
    x = gamma[:, :g]*Matrix([Rational((7*i+1) % 23, 9) for i in range(g)])
    delta = x*x.T/3
    source = zeros(lift.cols)
    source[:g, :g] = delta
    rounded = zeros(lift.cols)
    for level in range(2*m-1):
        for i in range(m):
            j = level-i
            if not i <= j < m:
                continue
            a, b = offsets[i:i+2]
            c, e = offsets[j:j+2]
            offset = zeros(b-a, e-c)
            if i:
                offset -= transfers[i-1]*rounded[offsets[i-1]:a, c:e]
            if j:
                offset -= rounded[a:b, offsets[j-1]:c]*transfers[j-1].T
            if i and j:
                offset += transfers[i-1]*rounded[offsets[i-1]:a, offsets[j-1]:c]*transfers[j-1].T
            for h in range(b-a):
                for k in range(h if i == j else 0, e-c):
                    value = round_in_congruence(source[a+h, c+k]+offset[h, k], 0, 4, rng)-offset[h, k]
                    rounded[a+h, c+k] = rounded[c+k, a+h] = value
    y = lift*rounded*lift.T
    assert y == y.T and integral(y)
    assert all(t % 4 == 0 for t in y[:-d, :-d])
    assert all(t % 2 == 0 for t in y[-d:, :-d])
    assert all(abs(t)<4 for t in rounded-source)
    assert any(not t.is_Integer for t in rounded)
    formal = diag(*range(1, g+1))
    total = formal+synthesis*y*synthesis.T
    assert integral(total) and total*v.T == formal*v.T
    assert total-formal-delta == gamma*(rounded-source)*gamma.T


def test_unbiased_rectangular_cycle_rounding_has_laplacian_second_moments():
    from itertools import permutations

    numerators = Matrix([[2, 2, 1, 1], [1, 1, 1, 3], [0, 3, 1, 2]])
    target = numerators/3
    m, n = target.shape
    law = []

    def visit(y, probability):
        if all(x in (0, 3) for x in y):
            law.append((y/3, probability))
            return
        for count in range(2, min(m, n)+1):
            for rows in permutations(range(m), count):
                for cols in permutations(range(n), count):
                    positive = list(zip(rows, cols))
                    negative = list(zip(rows, cols[1:]+cols[:1]))
                    if not all(0 < y[i, j] < 3 for i, j in positive+negative):
                        continue
                    stride = zeros(m, n)
                    for cell in positive:
                        stride[cell] = 1
                    for cell in negative:
                        stride[cell] = -1
                    up = min([3-y[cell] for cell in positive]+[y[cell] for cell in negative])
                    down = min([y[cell] for cell in positive]+[3-y[cell] for cell in negative])
                    visit(y+up*stride, probability*down/(up+down))
                    visit(y-down*stride, probability*up/(up+down))
                    return
        raise AssertionError("fractional graph has no even cycle")

    visit(numerators, Rational(1))
    assert len(law) > 2 and sum(w for _, w in law) == 1
    assert sum((w*y for y, w in law), zeros(m, n)) == target
    for axis in (0, 1):
        x = target if axis == 0 else target.T
        outcomes = [(y if axis == 0 else y.T, w) for y, w in law]
        for y, _ in outcomes:
            assert y*ones(y.cols, 1) == x*ones(x.cols, 1)
            assert y.T*ones(y.rows, 1) == x.T*ones(x.rows, 1)
        gram = zeros(x.rows)
        for j in range(x.cols):
            col = x[:, j]
            cov = sum((w*(y[:, j]-col)*(y[:, j]-col).T for y, w in outcomes), zeros(x.rows))
            assert all(cov[a, b] <= 0 for a in range(x.rows) for b in range(a))
            gram += cov
        assert gram*ones(x.rows, 1) == zeros(x.rows, 1)
        vars_ = [sum(x[i,j]*(1-x[i,j]) for j in range(x.cols)) for i in range(x.rows)]
        assert list(gram.diagonal()) == vars_
        assert (2*diag(*vars_)-gram).is_positive_semidefinite


def test_bent_walsh_fibres_cancel_in_every_row_of_a_principal_crop():
    from itertools import product
    from math import isqrt

    from search.code.dyadic_partial_lift import sylvester

    def bent_signs(bit_pairs):
        order = 4**bit_pairs
        low_bits = (order-1)//3
        return np.array([(-1)**((u & (u >> 1) & low_bits).bit_count())
                         for u in range(order)], dtype=int)

    # Transform the actual 4096 signs without materializing a 4096-square.
    spectrum = bent_signs(6)
    step = 1
    while step < spectrum.size:
        blocks = spectrum.reshape(-1, 2*step)
        left = blocks[:, :step].copy()
        right = blocks[:, step:].copy()
        blocks[:, :step] = left+right
        blocks[:, step:] = left-right
        step *= 2
    assert np.all(np.abs(spectrum) == 64)

    # Examine all intervals of a crop whose last fibre is incomplete.
    signs = bent_signs(2)
    m = len(signs)
    k = 4*m-4
    crop = np.kron(sylvester(4), sylvester(m))[:k, :k]
    assert crop.trace() == 0
    for switches in product((1, -1), repeat=4):
        eps = np.kron(switches, signs)[:k]
        switched = eps[:, None]*crop*eps[None, :]
        prefix = np.column_stack((np.zeros(k, dtype=int), np.cumsum(switched, axis=1)))
        for start in range(k):
            for stop in range(start+1, k+1):
                length = stop-start
                full_fibres = max(0, stop//m-(start+m-1)//m)
                end_sites = length-m*full_fibres
                sums = prefix[:, stop]-prefix[:, start]
                assert np.max(np.abs(sums)) <= isqrt(m)*full_fibres+end_sites
                if start % m == 0 and length == m:
                    assert np.all(np.abs(sums) == isqrt(m))
