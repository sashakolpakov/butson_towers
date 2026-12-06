from collections import Counter
from itertools import combinations, permutations

import numpy as np
import pytest

from theory.code.mixed_conference_pairs import MixedConferencePairs
from theory.code.mixed_conference_score_alignment import align_opposed_rows
from theory.tests.test_mixed_conference_completion import fixture


def direct_orderings(c, hmat, plus, minus, signs, marker):
    """Brute force axis orders and injections, testing physical Gram products."""
    a,h = len(c),len(hmat)
    c = c*signs[:,None]*signs[None,:]
    donor = hmat*hmat[:,marker:marker+1]
    raw = np.array([1,1j,-1,-1j])
    words = np.vstack((np.r_[np.ones(a),raw[plus]],
                       np.r_[np.ones(h),-np.ones(a-h),raw[minus]]))
    counts = Counter()
    if words[0]@words[1].conj():
        return counts
    for order in permutations(range(a)):
        if order[h:] != tuple(sorted(order[h:])):
            continue
        head = c[np.ix_(order,order)]+1j*np.eye(a)
        for doubled in permutations(range(h),a-h):
            k = donor[list(doubled)]
            b = np.block([[donor,donor],[k,-k]])
            if not np.any(words@np.hstack((head,b)).conj().T):
                counts[tuple(sorted(order[:h]))] += 1
    return counts


def test_joint_matching_reconstructs_and_counts_all_partition_witnesses():
    _, c, b, square = fixture()
    h,a = 4,6
    shuffle = [3,0,4,1,5,2]
    matrix = c[np.ix_(shuffle,shuffle)]
    donor = b[:h,:h]
    marker = 1
    signs = b[shuffle,marker]
    u,v = square[a+marker,a:], square[a+h+marker,a:]
    oracle = direct_orderings(matrix,donor,u,v,signs,marker)
    assert oracle and len(oracle) < 15
    unconstrained = align_opposed_rows(matrix,donor,u,v,marker=marker,switch=signs)
    assert unconstrained is not None
    for axes in combinations(range(a),h):
        found = align_opposed_rows(matrix,donor,u,v,marker=marker,switch=signs,upper_axes=axes)
        if not oracle[axes]:
            assert found is None
            continue
        assert found.orderings_for_partition == oracle[axes]
        assert sorted(found.axis_order[:h]) == list(axes)
        assert len(set(found.doubled)) == a-h
        assert found.frame.head_lines[marker] == found.plus[:a]
        assert found.frame.head_lines[h+marker] == found.minus[:a]
        assert (found.plus,found.minus) in set(MixedConferencePairs(found.frame).row_pairs(marker))


def test_a_pair_conflict_cannot_be_repaired_by_reordering():
    _, c, b, square = fixture()
    u = square[6,6:]
    assert align_opposed_rows(c,b[:4,:4],u,u,switch=b[:,0]) is None
    with pytest.raises(ValueError,match="upper_axes"):
        align_opposed_rows(c,b[:4,:4],u,u,upper_axes=(0,0,1,2))
    with pytest.raises(ValueError,match="switch"):
        align_opposed_rows(c,b[:4,:4],u,u,switch=[1])
