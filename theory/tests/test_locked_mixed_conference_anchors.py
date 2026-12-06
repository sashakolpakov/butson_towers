"""Exact four-block replay with 28 choices and a certificate for all eligible tails."""

from itertools import combinations

import numpy as np

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.tests.test_mixed_conference_completion import fixture


def real_pair_sum_numerators(c, donor, k, site):
    """The real part of the forced pair sum on the two tail wings, scaled by h."""
    h = len(donor)
    upper = donor[:,site]
    shared = upper@c[:h,:h]@donor
    opposed = upper@c[:h,h:]@k
    return np.concatenate((-shared-opposed,-shared+opposed))


def test_forced_pair_sum_in_an_actual_order_14_square():
    _, c, b, square = fixture()
    h, a = 4, len(c)
    real = np.array([1,0,-1,0])[square]
    imag = np.array([0,1,0,-1])[square]
    for site in range(h):
        forced = real_pair_sum_numerators(c,b[:h,:h],b[h:,:h],site)
        assert not (forced % h).any()
        np.testing.assert_array_equal(forced//h,real[a+site,a:]+real[a+h+site,a:])
        markers = np.tile(np.eye(h,dtype=int)[site],2)
        np.testing.assert_array_equal(markers,imag[a+site,a:]+imag[a+h+site,a:])


def test_all_eligible_tails_freeze_on_three_blocks_at_width_962():
    h, a, q = 256, 450, 16
    walsh = np.array([[1-2*((i&j).bit_count()%2) for j in range(64)]
                      for i in range(64)], dtype=np.int32)
    four = walsh[:4,:4]
    # On the active block the flip set is the annihilator of a binary plane.
    # Every such plane below avoids label 15. It takes exactly 16 of 64 sites.
    planes = {tuple(sorted((0,i,j,i^j))) for i,j in combinations(range(1,16),2)
              if 15 not in (i,j,i^j)}
    protected = set().union(*planes)
    assert len(planes) == 28 and protected == set(range(15))

    # K contains the plus pivot plus 48 entire Walsh quartets and one
    # additional row. The other three copies on each protected direction
    # are excluded. The complete labels determine the locked-block tests.
    complete = tuple(range(15,63))
    selected = [(0,0), *((r,l) for r in complete for l in range(4)), (63,0)]
    assert len(selected) == a-h
    blocks, measured = [walsh], []
    for block in (1,2,3):
        permutation = np.full(64,-1,dtype=int)
        permutation[0] = 0
        # Rows numbered 2j in W64 are W32[j,:] repeated on coordinate pairs.
        labels = np.roll(complete,block)[:31]
        permutation[labels] = np.arange(2,64,2)
        permutation[permutation < 0] = sorted(set(range(64))-set(permutation))
        assert len(set(permutation)) == 64
        blocks.append(walsh[permutation])
        measured.append(labels)
    donor = np.concatenate([np.kron(block, four[:,b:b+1]) for b,block in enumerate(blocks)],
                           axis=1)
    np.testing.assert_array_equal(donor@donor.T, h*np.eye(h,dtype=int))
    k = donor[[4*r+l for r,l in selected]]

    # For every eligible word u, f=(1+u)/2 has total q and takes values
    # 0,1,(1±i)/2. Its marked entry has real part at least 1/2. The
    # complete quartets isolate each block, where their equations see
    # pair sums of f. These 31 independent contrasts force all 32 pair
    # sums equal. A common nonzero value would cost at least q real mass
    # on this block alone. Thus f vanishes on every locked block.
    for b, labels in enumerate(measured,1):
        raw = np.stack([donor[4*r:4*r+4] for r in labels])
        isolated = np.einsum("l,rlj->rj", four[:,b], raw)
        block = isolated[:,64*b:64*(b+1)]//4
        assert np.count_nonzero(isolated) == np.count_nonzero(block)
        np.testing.assert_array_equal(block[:,::2], block[:,1::2])
        contrasts = block[:,::2]
        np.testing.assert_array_equal(contrasts@contrasts.T, 32*np.eye(31,dtype=int))
        assert not contrasts.sum(axis=1).any()
    assert 32/2 + 1/2 > q

    c = np.array([1,0,-1,0],dtype=np.int32)[paley_quaternary_donor(449)]
    order = np.arange(a)
    order[[0,h]] = order[[h,0]]
    c = c[np.ix_(order,order)]
    native = np.block([[donor,donor],[k,-k]])
    head = native[:,0]
    np.testing.assert_array_equal(c@head, head+(a-2)*np.eye(a,dtype=int)[:,h])
    real_rows = []
    for plane in planes:
        support = np.all(walsh[list(plane)] == 1,axis=0)
        assert support[0] and support.sum() == q
        u = -np.ones(h,dtype=np.int32)
        u[np.flatnonzero(support)] = 1
        np.testing.assert_array_equal(k@u, -(a-2)//2*np.eye(a-h,dtype=int)[:,0])
        first = u.copy()
        first[0] = 0
        real_rows.append(np.concatenate((head,first,-u)))
    assert len({r.tobytes() for r in real_rows}) == 28
    re = np.stack(real_rows)
    im = np.zeros_like(re)
    im[:,a] = 1
    assert np.all(re*re+im*im == 1)
    np.testing.assert_array_equal(re[:,:a]@c.T + re[:,a:]@native.T + im[:,:a],
                                  np.zeros((28,a),dtype=int))
    np.testing.assert_array_equal(im[:,a:]@native.T, re[:,:a])
    assert not np.any(np.ptp(re[:,a+h//4:a+h],axis=0))
    assert not np.any(np.ptp(re[:,a+h+h//4:],axis=0))
    # This exact control passes the localization bound, but the sum of the
    # reciprocal pair in a square would have real entry -260/256 off-marker.
    numerators = real_pair_sum_numerators(c,donor,k,0)
    assert numerators[1] == -260 and np.count_nonzero(numerators % h) == 490
