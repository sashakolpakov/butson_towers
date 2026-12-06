"""Exact border, fibre and singular-space checks for the cubic construction."""

from itertools import combinations

import numpy as np
from flint import fmpz_mat


def test_native_fibers_under_nonconstant_borders():
    # K=1, u=b=0, m=8, t=4. The native square has side 24, the
    # target order is 28, and the compressed border Gram is 4 I_8.
    conference = np.zeros((8, 8), dtype=np.int64)
    conference[0, 1:] = 1
    conference[1:, 0] = -1
    for i in range(7):
        for j in range(7):
            if i != j:
                conference[i + 1, j + 1] = 1 if (j - i) % 7 in (1, 2, 4) else -1
    assert np.array_equal(conference @ conference.T, 7 * np.eye(8, dtype=np.int64))
    walsh = np.array([[1 - 2 * ((i & j).bit_count() % 2) for j in range(4)] for i in range(4)])
    native = np.kron(conference, walsh[1:, 1:]) + np.kron(np.eye(8, dtype=np.int64), np.ones((3, 3), dtype=np.int64))
    expected = 28 * np.eye(24) - 4 * np.kron(np.eye(8), np.ones((3, 3)))
    assert np.array_equal(native @ native.T, expected)
    assert np.array_equal(native.T @ native, expected)

    # Include both repeated words and distinct words in a fiber, using
    # independent borders on the two axes of the literal sign square.
    labels = np.arange(24)
    first = walsh[(labels // 3) % 4]
    second = walsh[((labels // 3) + labels % 3) % 4]
    for phase in range(9):
        mixture = (labels // 3 < phase)[:, None]
        right = np.where(mixture, first, second)
        bottom = np.where(mixture, second, -first).T
        square = np.block([[native, right], [bottom, walsh]])
        assert np.all(abs(square) == 1)
        for gram in (square @ square.T, square.T @ square):
            degree = np.count_nonzero(gram - 28 * np.eye(28), axis=1)
            assert np.count_nonzero(np.all(degree[:24].reshape(8, 3) >= 2, axis=1)) >= 4


def test_distinct_hadamard_border_columns_on_both_axes():
    # The eight Paley sites have three native labels each and four added sites.
    g, size, ell, order = 8, 3, 4, 28
    conference = np.zeros((g, g), dtype=np.int64)
    conference[0, 1:], conference[1:, 0] = 1, -1
    residues = {x*x % 7 for x in range(1, 7)}
    for i in range(7):
        for j in range(7):
            if i != j:
                conference[i+1, j+1] = 1 if (j-i) % 7 in residues else -1
    walsh = np.array([[(-1)**((i & j).bit_count()) for j in range(g)]
                      for i in range(g)], dtype=np.int64)
    corner = walsh[:ell, :ell]
    core = corner[1:, 1:]
    b = walsh[:, [0, 2, 3, 5]]
    assert np.array_equal(b.T @ b, g * np.eye(ell, dtype=int))
    labels = np.kron(np.eye(g, dtype=int), np.ones((size, 1), dtype=int))
    native = np.kron(conference, core) + labels @ labels.T
    right = labels @ b
    square = np.block([[native, right], [right.T, corner]])
    assert np.all(abs(square) == 1)
    assert fmpz_mat(square.tolist()).rank() == order

    leading = size * np.eye(g, dtype=int) - conference
    assert np.array_equal(native @ labels, labels @ leading)
    assert np.array_equal(native.T @ labels, labels @ leading.T)
    assert np.array_equal(leading @ leading.T, 16 * np.eye(g, dtype=int))
    contrasts = np.kron(np.eye(g, dtype=int), [[1, 0], [-1, 1], [0, -1]])
    contrasts = np.vstack((contrasts, np.zeros((ell, contrasts.shape[1]), dtype=int)))
    for gram in (square @ square.T, square.T @ square):
        assert np.array_equal(gram @ contrasts, order * contrasts)

    # Unnormalized fibre coordinates preserve eigenvalues without radicals.
    ideal = np.block([[np.zeros((g, g), dtype=int), b],
                      [size * b.T, np.zeros((ell, ell), dtype=int)]])
    assert np.array_equal(ideal @ ideal @ ideal, size * g * ideal)
    assert fmpz_mat(ideal.tolist()).rank() == 2 * ell


def test_grouped_complement_and_border_on_orthogonal_spaces():
    m, k, v, t = 8, 4, 2, 4
    g, size = m*k, t-1
    ell = g-m*k//v
    n = size*g+ell
    assert n == t*(m-1)*k == 112

    def walsh(order):
        return np.array([[(-1)**((i & j).bit_count()) for j in range(order)]
                         for i in range(order)], dtype=np.int64)

    conf = np.zeros((m, m), dtype=np.int64)
    conf[0, 1:], conf[1:, 0] = 1, -1
    squares = {x*x % 7 for x in range(1, 7)}
    for i in range(7):
        for j in range(7):
            if i != j:
                conf[i+1, j+1] = 1 if (j-i) % 7 in squares else -1
    ed = np.kron(walsh(k//v), np.ones((v, v), dtype=np.int64))
    complement = np.kron(np.eye(m, dtype=np.int64), ed)
    conference = np.kron(conf, walsh(k))
    core = walsh(t)[1:, 1:]
    native = (np.kron(conference, core)
              + np.kron(complement, np.ones((size, size), dtype=np.int64)))
    # Last Walsh character is nonconstant on its two-point group.
    b = np.kron(np.kron(walsh(m), walsh(k//v)), walsh(v)[:, 1:])
    assert np.array_equal(b.T @ b, g*np.eye(ell))
    assert np.all(complement @ b == 0)
    v_projector = np.kron(np.eye(g//v, dtype=np.int64), np.ones((v, v), dtype=np.int64))
    assert fmpz_mat(v_projector.tolist()).rank() == m*k//v
    assert np.array_equal(complement @ complement, k*v_projector)
    assert np.array_equal(v*(b @ b.T), g*(v*np.eye(g)-v_projector))

    right = np.repeat(b, size, axis=0)
    corner = walsh(ell)
    physical = np.block([[native, right], [right.T, corner]])
    assert np.all(np.abs(physical) == 1)
    differences = np.kron(np.eye(g, dtype=np.int64), [[1, 0], [-1, 1], [0, -1]])
    contrasts = np.vstack((differences, np.zeros((ell, differences.shape[1]), dtype=np.int64)))
    assert not np.any(right.T @ differences)
    for gram in (physical @ physical.T, physical.T @ physical):
        assert np.array_equal(gram @ contrasts, n*contrasts)

    # Coordinates send x to the same x on each of the three native
    # labels. The induced norm on x has weight three; no radicals are needed.
    labels = np.kron(np.eye(g, dtype=np.int64), np.ones((size, 1), dtype=np.int64))
    embedding = np.block([[labels, np.zeros((size*g, ell), dtype=np.int64)],
                          [np.zeros((ell, g), dtype=np.int64), np.eye(ell, dtype=np.int64)]])
    actual = np.block([[size*complement-conference, b], [size*b.T, corner]])
    assert np.array_equal(physical @ embedding, embedding @ actual)
    ideal = np.block([[size*complement, b], [size*b.T, np.zeros_like(corner)]])
    v_bulk = ((size**2*k*v)*v_projector
              + size*g*(v*np.eye(g, dtype=np.int64)-v_projector))
    v_border = v*size*g*np.eye(ell, dtype=np.int64)
    assert np.array_equal(v*(ideal @ ideal), np.block([
        [v_bulk, np.zeros((g, ell), dtype=np.int64)],
        [np.zeros((ell, g), dtype=np.int64), v_border]]))
    assert size**2*k*v == 72 and size*g == 96


def test_grouped_walsh_signing_on_two_nonzero_dyadic_masks():
    # The base-four digits of u=b=4 occupy slots 2 and 3. The grouped
    # signing has one Walsh bit, so the dense prefix of slot 3 crosses
    # from a Walsh factor into a constant factor.
    k, v = 128, 64
    f = np.array([[1, 1], [1, -1]], dtype=np.int64)
    j = np.array([[0, 1], [-1, 0]], dtype=np.int64)
    eye = np.eye(2, dtype=np.int64)
    slot2 = np.kron(np.kron(f, j), eye)
    slot3 = np.kron(np.kron(f, f), j)
    b2 = np.kron(np.eye(4, dtype=np.int64), np.kron(f, eye))
    p = np.kron(slot2, b2)
    q = np.kron(slot3, np.eye(16, dtype=np.int64))
    assert np.array_equal(p @ p.T, 4*np.eye(k))
    assert np.array_equal(q @ q.T, 4*np.eye(k))
    assert np.all(p @ q.T + q @ p.T == 0)

    grouped = np.kron(f, np.ones((v, v), dtype=np.int64))
    masked_p = grouped*np.abs(p)
    masked_q = grouped*np.abs(q)
    signing = grouped-masked_p-masked_q
    assert np.array_equal(np.abs(signing), (p == 0) & (q == 0))
    assert np.all(np.abs(p+q+signing) == 1)
    # Squared slot norms are (2 sqrt(2))² for both the weight-2
    # prefix with inner weight 2 and the weight-4 prefix with inner weight 1.
    for masked in (masked_p, masked_q):
        gram = masked @ masked.T
        assert np.any(gram) and np.array_equal(gram @ gram, 8*gram)
    # The triangle bound for their sum is 4 sqrt(2). Check the square
    # exactly via the characteristic polynomial translated by 32.
    from flint import fmpz_poly

    error = grouped-signing
    poly = fmpz_mat((error @ error.T).tolist()).charpoly()
    assert all(c >= 0 for c in poly(fmpz_poly([32, 1])).coeffs())


def test_centered_outer_gram_of_adaptive_product_column_subsets():
    size = 8
    conference = np.zeros((size, size), dtype=np.int64)
    conference[0, 1:], conference[1:, 0] = 1, -1
    for i, j in combinations(range(7), 2):
        conference[i+1, j+1] = 1 if (j-i) % 7 in {1, 2, 4} else -1
        conference[j+1, i+1] = -conference[i+1, j+1]
    identity = np.eye(size, dtype=int)
    assert np.array_equal(conference @ conference, -(size-1) * identity)
    outer = np.array([[(-1)**((i & j).bit_count()) for j in range(size)]
                      for i in range(size)], dtype=np.int64)
    for count in range(size+1):
        for subset in combinations(range(size), count):
            selected = outer[:, list(subset)]
            centered = selected @ selected.T - count * identity
            differences = conference * centered
            potential = differences[:, 0]
            valid = np.array_equal(differences, potential[:, None] - potential[None, :])
            if valid:
                assert np.all(conference @ centered + centered @ conference == 0)
                assert count in (0, size//2, size)
            if count in (0, size):
                assert valid
