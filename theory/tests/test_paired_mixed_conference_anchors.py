"""A literal simultaneous anchor pair at N=14, where the old flip count was odd."""

from itertools import combinations, product

import numpy as np

from theory.code.mixed_conference_completion import MixedConferenceFrame
from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.quaternary_matching_extension import _paley_residual


def test_twins_at_the_odd_flip_residue():
    # A rephased Paley conference of order six. The last two coordinates
    # are the native pivots. Their two altered columns are marked at 0,1.
    c = np.array([[0,1,-1,-1,-1,-1], [1,0,-1,1,1,-1],
                  [-1,-1,0,1,-1,-1], [-1,1,1,0,1,-1],
                  [-1,1,-1,1,0,1], [-1,-1,-1,-1,1,0]])
    h = np.array([[-1,-1,1,1], [1,-1,1,-1], [-1,-1,-1,-1], [1,-1,-1,1]])
    k = h[[1,0]]
    frame = MixedConferenceFrame(c, h, (1,0))
    units = (1, 1j, -1, -1j)
    outside = []
    for j, s in enumerate((1,-1)):
        p, q = 4+j, 5-j
        head = c[:,p].copy()
        head[p], head[q] = s, -c[p,q]
        assert tuple(units.index(x) for x in head) == frame.head_lines[j]
        # The original count (h-k+2)/4=1 becomes 2 after the paired flip.
        real_leg = -k[j].copy()
        real_leg[:2] *= -1
        other_leg = real_leg.astype(complex)
        other_leg[j] += -s+1j
        other_leg[1-j] += 2*c[p,q]
        word = tuple(units.index(x) for x in np.concatenate((head, other_leg, -real_leg)))
        outside.append(word)
        assert word in set(frame.row_candidates(j))
    rows = frame.native_rows + tuple(outside)
    assert len(rows) == 8 and all(len(row) == 14 for row in rows)
    for row, other in combinations(rows,2):
        re = [(x-y)%4 for x,y in zip(row,other)]
        assert re.count(0) == re.count(2) and re.count(1) == re.count(3)
    # These two positions extend the native frame; a separate mandatory
    # head is empty, so these specific native rows do not extend to a square.
    assert not tuple(frame.row_candidates(2))


def test_two_positions_with_five_independent_choices_each_at_width_38():
    c = np.array([1,0,-1,0])[paley_quaternary_donor(13)]
    h = np.array([1,0,-1,0])[_paley_residual(12,12)]
    h *= h[:,:1].copy()
    # Normalize the two lower pivot orientations, then sign the upper
    # conference rows and permute donor rows to match both marked columns.
    gauge = np.ones(14, dtype=int)
    gauge[:12], gauge[13] = c[:12,12], -c[12,13]
    c = gauge[:,None]*c*gauge[None,:]
    unused = {s:list(np.flatnonzero(h[:,1]==s)) for s in (-1,1)}
    h = h[[unused[x].pop() for x in c[:12,13]]]
    selected = [next(i for i in range(12) if h[i,1]==s) for s in (1,-1)]
    k = h[selected]
    frame = MixedConferenceFrame(c,h,selected)
    pair, axis, score, maximum = frame.partner_score_obstruction
    assert axis >= len(h)
    assert score == 2*abs(h[:,pair] @ c[:len(h),axis])
    assert maximum == len(c)-2 and score > maximum
    products = k[0]*k[1]
    assert tuple(products[:2]) == (1,-1)
    rest = [np.flatnonzero(products[2:]==s)+2 for s in (1,-1)]
    site_pairs = list(zip(*rest))
    assert len(site_pairs) == 5
    units = (1,1j,-1,-1j)
    pools = []
    for j,s in enumerate((1,-1)):
        words = []
        p,q = 12+j,13-j
        head = c[:,p].copy()
        head[p],head[q] = s,-c[p,q]
        assert tuple(units.index(x) for x in head) == frame.head_lines[j]
        for site_pair in site_pairs:
            u = -k[j].copy()
            u[[0,1,*site_pair]] *= -1
            assert np.array_equal(k@u, -4*np.eye(2,dtype=int)[:,j])
            y = u.astype(complex)
            y[j] += -s+1j
            y[1-j] += 2*c[p,q]
            words.append(tuple(units.index(x) for x in np.concatenate((head,y,-u))))
        assert len(set(words)) == 5
        pools.append(words)

    for x,y in product(*pools):
        rows = frame.native_rows+(x,y)
        phases = np.asarray(rows)
        re,im = np.array([1,0,-1,0])[phases],np.array([0,1,0,-1])[phases]
        np.testing.assert_array_equal(re@re.T + im@im.T, 38*np.eye(16,dtype=int))
        np.testing.assert_array_equal(re@im.T, im@re.T)
