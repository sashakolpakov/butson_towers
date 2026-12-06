"""Exact controls for variable-size cells and the rectangular sign border."""

from itertools import product

import numpy as np
import sympy as sp


def walsh(n):
    return np.array([[1 - 2 * ((i & j).bit_count() % 2) for j in range(n)]
                     for i in range(n)], dtype=np.int64)


def test_rectangular_complement_gram_identities_in_unequal_cells():
    # Three cells of size four and four singletons have rational
    # normalized indicators. Compute both identities without rounding.
    sizes = [4, 1, 4, 1, 1, 4, 1]
    g, d = sum(sizes), len(sizes)
    indicators = sp.zeros(g, d)
    start = 0
    for cell, size in enumerate(sizes):
        for i in range(start, start + size):
            indicators[i, cell] = 1 / sp.sqrt(size)
        start += size
    assert indicators.T * indicators == sp.eye(d)
    signs = sp.diag(*[1 if i in {0, 2, 5, 7, 8, 12, 13} else -1
                      for i in range(g)])
    donor = signs * sp.Matrix(walsh(g)) / 4
    r, u = donor[:, :d], donor[:, d:]
    c, h = indicators.T * r, indicators.T * u
    j = sp.diag(1, -1, 1, 1, -1, -1, 1)
    p = indicators * indicators.T
    v = (sp.eye(g) - p) * u + r * j * h
    mixed = h.T * (c * j + j * c.T) * h
    assert mixed != sp.zeros(g - d)
    assert v.T * v == sp.eye(g - d) - mixed
    assert indicators.T * v == c * j * h
    assert v - u == r * j * h - p * u


def test_literal_order_116_has_two_axis_contrasts_and_variable_cell_ranks():
    m, k, t = 8, 4, 4
    size, g = t - 1, m * k
    n = t * ((m - 1) * k + 1)
    d, ell = t * g - n, n - size * g
    assert (n, d, ell) == (116, 12, 20)
    conf = np.zeros((m, m), dtype=np.int64)
    conf[0, 1:], conf[1:, 0] = 1, -1
    residues = {i * i % 7 for i in range(1, 7)}
    for i in range(7):
        for j in range(7):
            if i != j:
                conf[i + 1, j + 1] = 1 if (j - i) % 7 in residues else -1
    assert np.array_equal(conf @ conf.T, 7 * np.eye(m, dtype=int))
    assert np.array_equal(conf.T, -conf)
    perm = [2, 0, 3, 1]
    cells = np.zeros((g, d), dtype=np.int64)
    permuted = np.zeros_like(cells)
    e = np.zeros((g, g), dtype=np.int64)
    offset = 0
    for i in range(m):
        rank = 1 + (i % 2)
        start = i * k
        rows = slice(start, start + k)
        cols = slice(offset, offset + rank)
        indicators = np.repeat(np.eye(rank, dtype=np.int64), k // rank, axis=0)
        cells[rows, cols] = indicators
        permuted[rows, cols] = indicators[perm]
        e[rows, rows] = indicators[perm] @ walsh(rank) @ indicators.T
        offset += rank
    assert offset == d
    assert np.count_nonzero(cells - permuted) > 0
    assert sp.Matrix(e).rank() == d
    # Four times the actual projectors on the two sets of cell indicators.
    weights = np.diag(4 // np.sum(cells, axis=0))
    p_right = cells @ weights @ cells.T
    p_left = permuted @ weights @ permuted.T
    assert not np.array_equal(p_left, p_right)
    assert np.array_equal(p_left @ e, 4 * e)
    assert np.array_equal(e @ p_right, 4 * e)

    # Here the occupied mask is P=I,Q=0. Fill its complement, then
    # attach two independently chosen sign rectangles at the true width.
    ident = np.eye(g, dtype=np.int64)
    holes = e - np.diag(np.diag(e))
    u = np.kron(conf, walsh(k)) + ident
    core = walsh(t)[1:, 1:]
    native = np.kron(u, core) + np.kron(holes, np.ones((size, size), dtype=int))
    left = walsh(g)[:, :ell]
    right = np.roll(walsh(g)[:, -ell:], 1, axis=0)
    corner = walsh(32)[:ell, :ell]
    square = np.block([[native, np.repeat(left, size, axis=0)],
                       [np.repeat(right.T, size, axis=1), corner]])
    assert square.shape == (n, n)
    assert np.all(np.abs(square) == 1)
    diff = np.kron(ident, np.array([[1, 0], [-1, 1], [0, -1]]))
    diffs = np.vstack((diff, np.zeros((ell, diff.shape[1]), dtype=int)))
    assert diffs.shape[1] == 64
    for gram in (square @ square.T, square.T @ square):
        assert np.array_equal(gram @ diffs, n * diffs)
    labels = np.kron(ident, np.ones((size, 1), dtype=np.int64))
    embedding = np.block([[labels, np.zeros((size * g, ell), dtype=int)],
                          [np.zeros((ell, g), dtype=int), np.eye(ell, dtype=int)]])
    compressed = np.block([[-u + size * holes, left], [size * right.T, corner]])
    assert np.array_equal(square @ embedding, embedding @ compressed)
    compressed_transpose = np.block([[-u.T + size * holes.T, right],
                                     [size * left.T, corner.T]])
    assert np.array_equal(square.T @ embedding, embedding @ compressed_transpose)


def test_exact_corner_margins_clean_different_native_fibres_on_both_axes():
    # m=4, K=1, t=4. The fibre constants see I-C, the physical native
    # block has twelve signs per row, and the actual corner has side four.
    ident = np.eye(4, dtype=np.int64)
    conf = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                     [-1, -1, 0, 1], [-1, 1, -1, 0]], dtype=np.int64)
    core = walsh(4)[1:, 1:]
    native = np.kron(conf, core) + np.kron(ident, np.ones((3, 3), dtype=int)
                                          - 2 * np.eye(3, dtype=int))
    l_native = ident - conf
    labels = np.kron(ident, np.ones((3, 1), dtype=int))
    assert np.array_equal(native @ labels, labels @ l_native)
    assert np.array_equal(native.T @ labels, labels @ l_native.T)

    # These initial border banks each require one edit in every
    # nonanchor word to make its native anchor pairs orthogonal.
    i, j = 0, 2
    b = np.array([[1, 1, -1, -1], [-1, 1, 1, 1],
                  [1, 1, -1, 1], [-1, 1, 1, 1]])
    e = np.array([[1, -1, 1, -1], [-1, -1, -1, -1],
                  [-1, 1, -1, -1], [1, 1, 1, 1]])
    for bank, anchor, gram in [(b, i, l_native @ l_native.T),
                               (e, j, l_native.T @ l_native)]:
        for site in range(4):
            if site == anchor:
                continue
            target, remainder = divmod(-int(gram[anchor, site]), 3)
            assert remainder == 0
            products = bank[site] * bank[anchor]
            delta = products.sum() - target
            assert abs(delta) == 2
            coordinate = np.flatnonzero(2 * products == delta)[0]
            bank[site, coordinate] *= -1
        assert np.array_equal((gram + 3 * bank @ bank.T)[anchor],
                              16 * ident[anchor])
        assert not np.array_equal(bank @ bank.T, 4 * ident)

    # Removing the two anchor signs from the corner converts the
    # cross-Gram equations to ordinary row and column sums.
    row_sums = -e[j] * (l_native[i] @ e)
    col_sums = -b[i] * (l_native[:, j] @ b)
    assert row_sums.tolist() == [0, 2, 2, 0]
    assert col_sums.tolist() == [2, 0, 0, 2]
    row_degrees, col_degrees = (4 + row_sums) // 2, (4 + col_sums) // 2
    words = list(product([0, 1], repeat=4))
    choices = [[word for word in words if sum(word) == degree]
               for degree in row_degrees]
    differences = np.kron(ident, np.array([[1, 0], [-1, 1], [0, -1]]))
    contrasts = np.vstack((differences, np.zeros((4, 8), dtype=int)))
    outside = np.eye(16, dtype=int)
    core_identity = np.eye(15, dtype=int)
    count = 0
    for rows in product(*choices):
        counts = np.array(rows)
        if not np.array_equal(counts.sum(axis=0), col_degrees):
            continue
        count += 1
        corner = e[j, :, None] * (2 * counts - 1) * b[i, None, :]
        square = np.block([[native, labels @ b], [e.T @ labels.T, corner]])
        assert np.all(np.abs(square) == 1)
        for anchor, gram in [(i, square @ square.T), (j, square.T @ square)]:
            fibre = slice(3 * anchor, 3 * anchor + 3)
            assert np.array_equal(gram[fibre], 16 * outside[fibre])
            assert np.array_equal(gram @ contrasts, 16 * contrasts)
            assert not np.array_equal(gram, 16 * outside)

        row_order = [3 * i] + [h for h in range(16) if h != 3 * i]
        col_order = [3 * j] + [h for h in range(16) if h != 3 * j]
        normalized = square[np.ix_(row_order, col_order)].copy()
        normalized *= normalized[0].copy()
        normalized *= normalized[:, [0]].copy()
        binary = (normalized[1:, 1:] + 1) // 2
        assert np.all(binary.sum(axis=0) == 7)
        assert np.all(binary.sum(axis=1) == 7)
        for signs, bits in [(normalized, binary), (normalized.T, binary.T)]:
            gram_defect = (signs @ signs.T - 16 * outside)[1:, 1:]
            assert np.array_equal(
                gram_defect, 4 * (bits @ bits.T - 4 * core_identity - 3)
            )
    assert count == 34


def test_exact_native_grams_recover_unique_rectangular_border_completion():
    # In a known square take different row and column cuts, so a misplaced
    # transpose cannot recover the literal missing corner.
    n = 16
    omitted_rows = [0, 3, 7, 9]
    omitted_cols = [1, 2, 8, 13]
    native_rows = [i for i in range(n) if i not in omitted_rows]
    native_cols = [i for i in range(n) if i not in omitted_cols]
    square = sp.Matrix(walsh(n))
    native = square.extract(native_rows, native_cols)
    right = square.extract(native_rows, omitted_cols)
    lower = square.extract(omitted_rows, native_cols).T
    target = n * sp.eye(len(native_rows))
    assert native * native.T + right * right.T == target
    assert native.T * native + lower * lower.T == target
    candidate = -((right.T * right).inv() * right.T * native * lower).T
    assert candidate == square.extract(omitted_rows, omitted_cols)
    assert candidate != candidate.T
