"""Three markers per pivot with a non-dyadic first donor."""

from collections import Counter
from itertools import product

import numpy as np

from theory.code.quaternary_fiber_donors import paley_quaternary_donor


def walsh(n):
    return np.array([[2*((r & c).bit_count() % 2) for c in range(n)] for r in range(n)])


def gram(left, right):
    re = np.array([1, 0, -1, 0], dtype=int)
    im = np.array([0, 1, 0, -1], dtype=int)
    lr, li, rr, ri = re[left], im[left], re[right], im[right]
    return lr @ rr.T + li @ ri.T, li @ rr.T - lr @ ri.T


def test_two_independent_masks_for_each_pivot():
    u, g, v, k = 24, 32, 16, 3
    a, b = 54, u*g*v
    head = paley_quaternary_donor(a-1)
    pivots = [a-2, a-1]
    marks = np.array([0, 1, 2, 4, 8, 16])  # Walsh column labels
    residues = {x*x % 11 for x in range(1, 11)}
    h12 = np.ones((12, 12), dtype=int)
    h12[1:, 0] = -1
    for x, y in product(range(11), repeat=2):
        h12[x+1, y+1] = 1 if x == y or (x-y) % 11 in residues else -1
    h12 *= h12[:, :1].copy()
    hu = 1 - np.kron([[1, 1], [1, -1]], h12)
    wg, hv = walsh(g), walsh(v)
    xi, j, z = np.indices((u, g, v)).reshape(3, -1)
    marker_cells = marks*v
    twists = np.zeros((v, g), dtype=int)
    ordinary = Counter()
    tail = []
    for r in range(a):
        required = (head[r, :2*k]+3) % 4
        if r in pivots:
            owner = pivots.index(r)
            required[owner*k:(owner+1)*k] = head[r, owner*k:(owner+1)*k]
        if r < 2*k or r in pivots:
            alpha = pivots.index(r) if r in pivots else 2
            level = 2*k+alpha if r in pivots else r
            beta, phase = 0, 0
            twists[level, marks] = required
        else:
            phase = int(required[0])
            beta = sum(int((x-phase) % 4 == 2) << t for t, x in enumerate(required[1:]))
            used = ordinary[beta]
            alpha, level = 2 + used//(v-8), 8 + used%(v-8)
            ordinary[beta] += 1
        word = (hu[alpha, xi]+wg[beta, j]+hv[level, z]+twists[level, j]+phase) % 4
        np.testing.assert_array_equal(word[marker_cells], required)
        tail.append(word)
    tail = np.array(tail)
    native = np.hstack((head, (tail+2) % 4))
    real, imag = gram(native, native)
    np.testing.assert_array_equal(real, (a+b)*np.eye(a, dtype=int))
    assert not imag.any()

    m, s = (a+b)//2, (b-a)//2+k
    assert m % u == k and s % u == 0
    free = [f for f in range(g*v) if f not in marker_cells]
    pools = []
    for index, r in enumerate(pivots):
        cols = slice(index*k, (index+1)*k)
        new_head = head[r].copy()
        new_head[cols] = (new_head[cols]+1) % 4
        choices = []
        for offset in (0, index+1):
            selected = list(marker_cells) + free[offset:offset+s//u-len(marks)]
            mask = np.isin(j*v+z, selected)
            assert mask.sum() == s
            multiplier = np.where(mask, 2, 0)
            multiplier[marker_cells[cols]] = 1
            choices.append(np.r_[new_head, (tail[r]+multiplier) % 4])
        assert not np.array_equal(*choices)
        pools.append(choices)
    for selection in product(*pools):
        extra = np.array(selection)
        cross_re, cross_im = gram(extra, native)
        assert not cross_re.any() and not cross_im.any()
        real, imag = gram(extra, extra)
        np.testing.assert_array_equal(real, (a+b)*np.eye(2, dtype=int))
        assert not imag.any()
