"""Exact three-class quotient and deleted-panel action on a symmetric sign crop."""

import numpy as np


def kron(*factors):
    result = np.ones((1, 1), dtype=int)
    for factor in factors:
        result = np.kron(result, factor)
    return result


def test_single_slab_concentration_and_exact_three_class_restriction():
    walsh = np.array([[1, 1], [1, -1]])
    skew = np.array([[0, 1], [-1, 0]])
    twist = kron(skew, np.eye(8, dtype=int), skew)
    pivots = [kron(np.eye(2**j, dtype=int), skew, *([walsh]*(4-j))) @ twist
              for j in range(3)]
    dense, low_h, low_b = pivots[0] + pivots[1], twist, pivots[2]
    for matrix, weight in zip((dense, low_h, low_b), (24, 1, 4)):
        assert np.array_equal(matrix, matrix.T)
        assert np.array_equal(matrix @ matrix, weight*np.eye(32))
    ones = np.ones((2, 2), dtype=int)
    cross = np.array([[1, -1], [-1, 1]])
    bush = np.block([[ones, cross], [cross, ones]])
    identity = np.eye(4, dtype=int)
    donor = kron(dense, bush, bush) + kron(low_h, bush, identity) + kron(low_b, identity, bush)
    n = 404
    coordinates = list(np.ndindex(32, 4, 4))
    keep = [i for i, (outer, h, b) in enumerate(coordinates)
            if h != 0 or (b == 0 and outer < 20)]
    lost = sorted(set(range(len(donor))) - set(keep))
    assert len(keep) == n and len(lost) == 108
    assert np.array_equal(donor @ donor, n*np.eye(len(donor)))

    phi = bush[:, 0]
    v = np.array([0, 1, -1, 0])
    assert v[0] == (bush @ v)[0] == 0
    outer_holes = (np.abs(dense) + np.abs(low_h) + np.abs(low_b)) == 0
    modes = []
    for j in np.flatnonzero(outer_holes[0]):
        mode = np.kron(np.kron(np.eye(32, dtype=int)[j], phi), v)
        assert not np.any(mode * donor[0])
        modes.append(mode)
    modes = np.array(modes).T
    projected = donor[lost, :] @ modes
    # (1-1/h)*by = (1-1/4)*4*4 = 12.
    assert np.array_equal(projected.T @ projected, (n-12)*(modes.T @ modes))

    fill = kron(outer_holes, np.ones((4, 4), int), np.ones((4, 4), int))
    fill += kron(np.abs(low_h), np.ones((4, 4), int), np.ones((4, 4), int)-identity)
    fill += kron(low_b, np.ones((4, 4), int)-identity, bush-2*identity)
    assert np.array_equal(np.abs(fill), donor == 0)
    z = (donor+fill)[np.ix_(keep, keep)]
    assert np.array_equal(z, z.T) and set(np.unique(z)) == {-1, 1}

    classes = [(outer, (0 if h == 0 else int(phi[h])), b)
               for outer, h, b in (coordinates[i] for i in keep)]
    types, first, inverse = np.unique(classes, axis=0, return_index=True, return_inverse=True)
    indicator = (inverse[:, None] == np.arange(len(types))).astype(int)
    assert len(types) == 3*32*4-len(lost)
    action = z @ indicator
    quotient = action[first]
    assert np.array_equal(action, indicator @ quotient)
    sizes = indicator.sum(axis=0)
    assert np.array_equal(sizes[:, None]*quotient, quotient.T*sizes)
    defect = z @ z - n*np.eye(n, dtype=int)
    # A within-class difference spans each zero-sum class subspace.
    assert np.array_equal(defect, defect[:, first][:, inverse])
    assert np.array_equal(defect @ indicator,
                          indicator @ (quotient @ quotient - n*np.eye(len(types), dtype=int)))
