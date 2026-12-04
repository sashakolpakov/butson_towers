from collections import deque

import pytest
from sympy import eye

from theory.code.theta_border import ThetaBorder
from theory.code.theta_kernel import theta_kernel_matrix


def paley_sign(i, j):
    # Paley II with the conference matrix of order 14, dephased at index 27.
    def entry(row, col):
        x, y = row % 14, col % 14
        square = (x - y) % 13 in (1, 3, 4, 9, 10, 12)
        conf = 0 if x == y else (1 if 13 in (x, y) or square else -1)
        if row // 14 != col // 14:
            return conf - (x == y)
        return (conf + (x == y)) * (-1 if row >= 14 else 1)

    return entry(i, j) * entry(i, 27) * entry(27, j) * entry(27, 27)


def border(rows, columns):
    return (
        {i: tuple(paley_sign(i, j) for j in range(28)) for i in rows},
        {j: tuple(paley_sign(i, j) for i in range(28)) for j in columns},
    )


def test_marked_eight_by_eight_border_uses_only_signs_on_the_border():
    rows, cols = border([*range(7), 27], [*range(7), 27])
    source = ThetaBorder(28, rows, cols)
    assert source.residual_dimension == 12
    assert source.label_bits == 12 * 16
    assert source.arf_invariant == 0
    assert all(source.is_nonsingular(v) for v in (3, 12))
    assert not source.is_nonsingular(1)
    candidates = [source.matrix(), source.matrix([3]), source.matrix([3, 12])]
    assert len({tuple(matrix) for matrix in candidates}) == 3
    assert source.matrix_from_label(0) == candidates[0]
    assert source.matrix_from_label(3 | (1 << 12) | (12 << 24)) == candidates[2]
    assert source.matrix([3, 3]) == candidates[0]
    # This fixed six-reflection label recovers every unmarked Paley entry.
    ordinary = source.packed_rows_from_label(0xdce32a4d674afa73bb)
    assert ordinary == source.packed_rows([955, 4007, 1866, 1238, 810, 3534])
    expected = tuple(sum(1 << j for j in range(28) if paley_sign(i, j) < 0) for i in range(28))
    assert ordinary == expected
    assert all((x ^ y).bit_count() == 14 for i, x in enumerate(ordinary) for y in ordinary[:i])
    for matrix in candidates:
        for i, row in rows.items():
            assert tuple(matrix.row(i)) == row
        for j, col in cols.items():
            assert tuple(matrix.col(j)) == col
        for gram in (matrix * matrix.T, matrix.T * matrix):
            assert all(x % 8 == 0 for x in gram - 28 * eye(28))


def test_reflections_and_extra_coset_cover_split_four_space():
    rows, cols = border([5, 7, 8, 15, 16, 17, 18, 20, 24, 25, 26],
                        [2, 9, 10, 13, 14, 15, 16, 18, 20, 21, 25])
    source = ThetaBorder(28, rows, cols)
    assert (source.residual_dimension, source.arf_invariant, source.label_bits) == (4, 0, 33)
    # Enumerate the action independently in canonical hyperbolic coordinates.
    start = (1, 2, 4, 8)
    words = {start: ()}
    todo = deque([start])
    while todo:
        basis = todo.popleft()
        for u in range(16):
            if ((u & (u >> 1) & 5).bit_count() % 2) == 0:
                continue
            dual = ((u & 5) << 1) | ((u & 10) >> 1)
            image = tuple(x ^ u if (x & dual).bit_count() % 2 else x for x in basis)
            if image not in words:
                words[image] = words[basis] + (u,)
                todo.append(image)
    assert len(words) == 36
    results = set()
    for word in words.values():
        label = sum(u << (4 * i) for i, u in enumerate(word))
        for swap in (False, True):
            matrix = source.matrix_from_label(label | (int(swap) << 32))
            assert matrix == source.matrix(word, swap_planes=swap)
            assert all(tuple(matrix.row(i)) == row for i, row in rows.items())
            assert all(tuple(matrix.col(j)) == col for j, col in cols.items())
            results.add(tuple(matrix))
    assert len(results) == 72


def test_empty_and_fully_prescribed_kernel():
    n = 12
    empty = ThetaBorder(n, {}, {})
    assert empty.matrix() == theta_kernel_matrix(n, 0)
    known = theta_kernel_matrix(n, 0b111111, odd_component=True)
    # All nonbase root images have one redundant linear relation.
    full = ThetaBorder(n, {i: tuple(known.row(i)) for i in range(n)}, {})
    assert full.residual_dimension == full.label_bits == 0
    assert full.matrix_from_label(0) == known
    with pytest.raises(ValueError, match="label"):
        full.matrix_from_label(1)


def test_rejects_bad_or_unsupported_border_and_bad_normals():
    rows, cols = border(range(7), range(7))
    with pytest.raises(ValueError, match="singular polar form"):
        ThetaBorder(28, {0: rows[0]}, {})
    damaged = {**rows, 0: tuple(-x if i in (0, 1) else x for i, x in enumerate(rows[0]))}
    with pytest.raises(ValueError, match="intersection"):
        ThetaBorder(28, damaged, cols)
    with pytest.raises(ValueError, match="quadratic form"):
        ThetaBorder(28, {0: (1,) * 28}, {})
    source = ThetaBorder(28, rows, cols)
    with pytest.raises(ValueError, match="nonsingular"):
        source.matrix([1])
    with pytest.raises(ValueError, match="width"):
        source.matrix([1 << source.residual_dimension])
    with pytest.raises(ValueError, match="plane swap"):
        source.matrix(swap_planes=True)


def test_two_dimensional_anisotropic_complement_without_an_ordinary_border():
    n = 12
    rows = {i: tuple(1 if j in (i, n - 1) else -1 for j in range(n)) for i in range(8)}
    source = ThetaBorder(n, rows, {})
    assert (source.residual_dimension, source.arf_invariant) == (2, 1)
    assert all(source.is_nonsingular(v) for v in (1, 2, 3))
    words = [(), (1,), (2,), (3,), (1, 2), (2, 1)]
    assert len({source.packed_rows(word) for word in words}) == 6
    for word in words:
        signs = source.matrix(word)
        assert all(tuple(signs.row(i)) == row for i, row in rows.items())


@pytest.mark.parametrize(("a", "b"), [(8, 12), (16, 20), (16, 44), (32, 44)])
def test_join_with_singular_radical_keeps_all_prescribed_signs(a, b):
    import numpy as np
    from search.code.dyadic_partial_lift import sylvester
    from theory.code.dyadic_modular_orders import symmetric_paley
    from theory.code.theta_border import complete_join_border

    donor = np.array([[2 * (mask >> j & 1) - 1 for j in range(b)]
                      for mask in symmetric_paley(b - 1)])
    rng = np.random.default_rng(20261204)
    n = a + b
    for _ in range(3):
        small = sylvester(a)
        small *= rng.choice((-1, 1), a)[:, None]
        panels = [donor[rng.permutation(b)[:a]] * rng.choice((-1, 1), a)[:, None]
                  for _ in range(2)]
        square = np.block([[small, panels[0]], [panels[1].T, np.zeros((b, b), int)]])
        square = square * square[:, [0]] * square[[0], :] * square[0, 0]
        square = np.roll(square, (-1, -1), axis=(0, 1))
        fixed = [*range(a - 1), n - 1]
        rows = {i: square[i] for i in fixed}
        cols = {j: square[:, j] for j in fixed}
        bits = complete_join_border(n, rows, cols)
        actual = np.array([[1 - 2 * (word >> j & 1) for j in range(n)] for word in bits])
        assert np.array_equal(actual[fixed], square[fixed])
        assert np.array_equal(actual[:, fixed], square[:, fixed])
        for gram in (actual @ actual.T, actual.T @ actual):
            assert not np.any((gram - n * np.eye(n, dtype=int)) % 8)
