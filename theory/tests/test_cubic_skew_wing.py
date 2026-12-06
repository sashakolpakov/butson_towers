"""Positive and negative controls for the skew native block at order 28."""

import numpy as np


def native_blocks(site_signs):
    # Each 4-site block has a diagonal, two Q entries per row, and
    # one unused edge per row, namely 0--2 or 1--3.
    walsh2 = np.array([[1, 1], [1, -1]], dtype=np.int64)
    skew2 = np.array([[0, 1], [-1, 0]], dtype=np.int64)
    walsh4 = np.kron(walsh2, walsh2)
    identity8 = np.eye(8, dtype=np.int64)
    u = np.kron(skew2, walsh4) + identity8
    v = np.kron(np.eye(2, dtype=np.int64), np.kron(walsh2, skew2))
    w = np.zeros((8, 8), dtype=np.int64)
    for site, (edge_02, edge_13) in enumerate(site_signs):
        start = 4 * site
        w[start, start + 2] = edge_02
        w[start + 1, start + 3] = edge_13
    w -= w.T.copy()
    assert np.all(np.abs(u) + np.abs(v) + np.abs(w) == 1)

    ones3 = np.ones((3, 3), dtype=np.int64)
    core = walsh4[1:, 1:]
    native = (np.kron(u, core)
              + np.kron(v, ones3 - 2 * np.eye(3, dtype=np.int64))
              + np.kron(w, ones3))
    constant = -u + v + 3 * w
    k = constant + identity8
    assert np.array_equal(k.T, -k)
    fibres = np.kron(identity8, np.ones((3, 1), dtype=np.int64))
    assert np.array_equal(native @ fibres, fibres @ constant)
    assert np.array_equal(native.T @ fibres, fibres @ constant.T)
    return native, k, fibres


def test_different_site_signs_give_exact_order_28_skew_wing():
    native, k, fibres = native_blocks([(1, 1), (-1, -1)])
    b = np.array([[1, 1, 1, 1],
                  [1, 1, -1, -1],
                  [1, -1, 1, -1],
                  [-1, 1, 1, -1],
                  [-1, -1, 1, -1],
                  [1, -1, -1, -1],
                  [1, 1, 1, -1],
                  [1, -1, 1, 1]], dtype=np.int64)
    assert np.array_equal(27 * np.eye(8, dtype=int) + k @ k, 3 * (b @ b.T))
    identity4 = np.eye(4, dtype=np.int64)
    assert np.array_equal(b.T @ b, 8 * identity4)
    differences = (b[0] - b) // 2
    basis = np.stack([differences[3] - differences[6], differences[7],
                      differences[1] - differences[6], differences[6]])
    assert np.array_equal(basis, identity4)
    # B^+ = B^T/8 in this example. Check the forced corner using
    # integers throughout, including the divisibility.
    numerator = b.T @ k @ b
    assert np.all(numerator % 8 == 0)
    corner = -identity4 - numerator // 8
    assert np.array_equal(corner, [[-1, -1, 1, 1],
                                   [1, -1, -1, 1],
                                   [-1, 1, -1, 1],
                                   [-1, -1, -1, -1]])
    assert not np.array_equal(corner, corner.T)
    right = fibres @ b
    square = np.block([[native, right], [-right.T, corner]])
    assert square.shape == (28, 28)
    assert np.all(np.abs(square) == 1)
    target = 28 * np.eye(28, dtype=np.int64)
    assert np.array_equal(square @ square.T, target)
    assert np.array_equal(square.T @ square, target)


def test_identical_positive_site_signs_require_an_impossible_rank_eight_wing():
    _, k, _ = native_blocks([(1, 1), (1, 1)])
    # The available four columns cannot have the required row Gram 4 I_8.
    identity8 = np.eye(8, dtype=np.int64)
    assert np.array_equal(27 * identity8 + k @ k, 12 * identity8)


def test_three_sites_recover_the_native_blocks_from_sign_cross_grams():
    conference = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                           [-1, -1, 0, 1], [-1, 1, -1, 0]])
    h = np.array([[1, 1], [1, -1]])
    j2 = np.array([[0, 1], [-1, 0]])
    sites = range(len(conference))
    bank = np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1],
                     [-1, 1, 1, -1], [-1, -1, 1, -1], [1, 1, 1, -1],
                     [1, -1, -1, -1], [1, -1, 1, 1]]).reshape(4, 2, 4)
    cross = {(i, j): -conference[i, j] * (bank[i] @ bank[j].T)
             for i in sites for j in sites if i != j}
    deltas = [np.zeros_like(j2)]
    for i in range(1, len(bank)):
        values = [(cross[i, j] - cross[0, j]) @ h for j in sites
                  if j not in (0, i)]
        assert all(np.array_equal(v, values[0]) for v in values)
        assert np.all(values[0] % 2 == 0)
        deltas.append(values[0] // 2)

    # At the only free edge both signs occur, so its reference value is forced.
    assert deltas[2][0, 1] == -2
    reference = j2
    recovered = [reference + delta for delta in deltas]
    for (i, j), rhs in cross.items():
        assert np.array_equal(recovered[i] @ h + h @ recovered[j], rhs)
    for i, delta in enumerate(deltas):
        assert np.array_equal(reference @ delta + delta @ reference + delta @ delta,
                              bank[i] @ bank[i].T - bank[0] @ bank[0].T)
    assert np.array_equal(reference @ reference,
                          bank[0] @ bank[0].T - 5 * np.eye(2, dtype=bank.dtype))
    native = -np.kron(conference, h)
    for i in sites:
        block = slice(2 * i, 2 * i + 2)
        native[block, block] = recovered[i]
    assert np.array_equal(11 * np.eye(8, dtype=bank.dtype) + native @ native,
                          bank.reshape(8, 4) @ bank.reshape(8, 4).T)
