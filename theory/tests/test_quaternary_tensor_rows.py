from itertools import product

import numpy as np

from theory.code.finite_mod128 import paley_exponents


def cartesian(phases):
    real = np.array([1, 0, -1, 0])[phases]
    imag = np.array([0, 1, 0, -1])[phases]
    return real, imag


def products(left, right):
    real, imag = left
    x, y = right
    return real @ x.T + imag @ y.T, imag @ x.T - real @ y.T


def hermitian_gram(phases):
    parts = cartesian(phases)
    return products(parts, parts)


def test_independent_quarter_turn_rows():
    # A=C+iI at order 18. The field elements 0, 3, 6 in F_17 have
    # pairwise nonsquare differences; row zero is the conference border.
    pivots = [1, 4, 7]
    head = (1 - paley_exponents(17)) % 4
    real_head = np.where(head == 1, 0, head)  # C+I in fourth-root exponents
    anchors = [0, 10, 20]  # (w, alpha, beta)=(0, 0/1/2, 0)
    w, alpha, beta = np.indices((2, 8, 10)).reshape(3, -1)
    tail_paley = (1 - paley_exponents(9)) % 4

    # H_2 x H_8 x (C_10+iI). The low two Walsh bits give the two
    # relative signs at the three anchors, even after rephasing the row.
    def pattern(row):
        s0, s1, s2 = real_head[row, pivots]
        return int(s1 != s0) + 2 * int(s2 != s0)

    def donor_row(r, sigma, tau):
        parity = np.array([(sigma & int(x)).bit_count() % 2 for x in alpha])
        return (2 * (r * w + parity) + tail_paley[tau, beta]) % 4

    pivot_walsh = [pattern(i) for i in pivots]
    assert len(set(pivot_walsh)) == 3
    labels = {
        i: (0, pivot_walsh[k], k) for k, i in enumerate(pivots)
    }
    available = [[] for _ in range(4)]
    for r, sigma, tau in product(range(2), range(8), range(3, 10)):
        if sigma not in pivot_walsh:
            available[sigma % 4].append((r, sigma, tau))
    tail = []
    for i in range(len(head)):
        if i not in labels:
            labels[i] = available[pattern(i)].pop()
        row = donor_row(*labels[i])
        row = (row - row[anchors[0]] + real_head[i, pivots[0]]) % 4
        np.testing.assert_array_equal(row[anchors], real_head[i, pivots])
        tail.append(row)
    prefix = np.column_stack((head, tail))
    unused_labels = set(product(range(2), range(8), range(10))) - set(labels.values())
    unused = np.stack([donor_row(*label) for label in sorted(unused_labels)])
    # The new heads are rows of B*.  On these anchors the omitted
    # donor columns have Gram bI-X_P X_P*, of full rank three.
    np.testing.assert_array_equal((-np.array(tail)[:, anchors].T) % 4, real_head[pivots])
    expected = 160 * np.eye(3, dtype=int) - hermitian_gram(real_head[pivots])[0]
    ref_re, ref_im = hermitian_gram((-unused[:, anchors].T) % 4)
    np.testing.assert_array_equal(ref_re, expected)
    assert not ref_im.any()
    diagonal = np.diag(expected)
    off_diagonal = expected - np.diag(diagonal)
    assert np.all(diagonal > np.abs(off_diagonal).sum(axis=1))

    # Each S contains four complete 8-fibres in slab zero and four
    # complete 10-fibres in slab one, including the common anchor fibre.
    # Their total size is (160-18)/2+1=72.
    pools = []
    for k, i in enumerate(pivots):
        choices = []
        for shift in (2 * k, 2 * k + 1):
            beta_labels = [0, shift + 1, shift + 2, shift + 3]
            alpha_labels = (shift + np.arange(4)) % 8
            mask = ((w == 0) & np.isin(beta, beta_labels)) | (
                (w == 1) & np.isin(alpha, alpha_labels)
            )
            assert mask.sum() == 72 and mask[anchors].all()
            multiplier = np.where(mask, 0, 2)
            multiplier[anchors[k]] = 1  # +i in the new row's tail
            choices.append(np.r_[real_head[i], (tail[i] + multiplier) % 4])
        assert not np.array_equal(*choices)
        pools.append(choices)

    for section in product(*pools):
        rows = np.vstack((prefix, *section))
        re, im = hermitian_gram(rows)
        np.testing.assert_array_equal(re, 178 * np.eye(21, dtype=int))
        assert not im.any()
        # Without dividing by sqrt(N), the recovered coordinates have
        # Gram N times the above donor Gram for every independent choice.
        z = products(cartesian(np.stack(section)[:, len(head):]), cartesian(unused))
        z_re, z_im = products(z, z)
        np.testing.assert_array_equal(z_re, 178 * expected)
        assert not z_im.any()
        # For the symmetric choice E=B.T the marker slice is symmetric
        # and f_i (sqrt(N)*z_j).T has the predicted Gaussian entries.
        marker_square = np.stack(section)[:, len(head) + np.array(anchors)]
        np.testing.assert_array_equal(marker_square, marker_square.T)
        f = cartesian(unused[:, anchors].T)
        kr, ki = products(f, (z[0], -z[1]))
        ident = np.eye(3, dtype=int)
        conference = cartesian(real_head[np.ix_(pivots, pivots)])[0] - ident
        np.testing.assert_array_equal(kr, 178 * conference + 34 * ident)
        np.testing.assert_array_equal(ki, -2 * conference + 142 * ident)

    # Undo the quarter-turn on its own pivot: the zero Gram entry becomes 1+i.
    broken = pools[0][0].copy()
    marker = len(head) + anchors[0]
    broken[marker] = tail[pivots[0]][anchors[0]]
    re, im = hermitian_gram(np.vstack((prefix[pivots[0]], broken)))
    assert (re[0, 1], im[0, 1]) == (1, 1)
