from itertools import combinations

import numpy as np


def walsh(order):
    matrix = np.ones((1, 1), dtype=np.int64)
    while len(matrix) < order:
        matrix = np.block([[matrix, matrix], [matrix, -matrix]])
    return matrix


def energy(matrix):
    n = len(matrix)
    gram = matrix @ matrix.T - n*np.eye(n, dtype=np.int64)
    return int((gram**2).sum())


def scores(matrix):
    return (2*len(matrix)-1)*matrix - matrix @ matrix.T @ matrix


def decoded(matrix):
    score = scores(matrix)
    return np.where(score == 0, matrix, np.sign(score))


def test_open_rectangles_equal_score_and_energy_change():
    matrix = np.array([[1, -1, -1, 1], [1, 1, -1, 1],
                       [1, -1, 1, 1], [-1, 1, -1, 1]])
    score = scores(matrix)
    for i, j in np.ndindex(matrix.shape):
        local = sum(matrix[i, t]*matrix[a, t]*matrix[a, j]
                    for a, t in np.ndindex(matrix.shape) if a != i and t != j)
        assert score[i, j] == -local
        edited = matrix.copy()
        edited[i, j] *= -1
        assert energy(edited)-energy(matrix) == 8*matrix[i, j]*score[i, j]


def test_all_multicell_edits_of_a_sign_square():
    matrix = np.array([[1, 1, -1], [1, -1, 1], [1, 1, 1]])
    n = len(matrix)
    diagonal = n*np.eye(n, dtype=int)
    delta = max(np.abs(matrix @ matrix.T-diagonal).max(),
                np.abs(matrix.T @ matrix-diagonal).max())
    signed_score = matrix*scores(matrix)
    cells = list(np.ndindex(matrix.shape))
    for count in range(len(cells)+1):
        for edits in combinations(cells, count):
            edited = matrix.copy()
            for i, j in edits:
                edited[i, j] *= -1
            adjacent = sum(i == a or j == b for (i, j), (a, b) in combinations(edits, 2))
            opposite = count*(count-1)//2-adjacent
            change = energy(edited)-energy(matrix)
            independent = 8*sum(signed_score[i, j] for i, j in edits)
            assert abs(change-independent) <= 16*((delta+1)*adjacent+opposite)


def test_unmarked_noise_on_full_matrix_and_on_strictly_imperfect_crop():
    donor = walsh(128)
    rng = np.random.default_rng(51017)
    damaged = donor.copy()
    errors = rng.random(donor.shape) < 0.006
    assert errors.sum() > len(donor)//2
    damaged[errors] *= -1
    assert np.array_equal(decoded(damaged), donor)

    retained = 124
    a, b = donor[:retained, :retained], donor[:retained, retained:]
    c, d = donor[retained:, :retained], donor[retained:, retained:]
    gap = len(d)
    gram = a @ a.T-retained*np.eye(retained, dtype=int)
    assert np.array_equal(gram @ a, gap*a + b @ d.T @ c)
    assert energy(a) > 0
    assert np.min(a*scores(a)) >= retained-1-gap-gap**2
    assert np.array_equal(decoded(a), a)
    noisy_crop = a.copy()
    noisy_crop[rng.random(a.shape) < 0.003] *= -1
    assert np.array_equal(decoded(noisy_crop), a)


def flow_costs(score, delta):
    """All optimal values for the edit network via exact residual shortest paths."""
    n = len(score)
    source, sink = 2*n, 2*n+1
    nodes = sink+1
    arcs = []

    def add(left, right, cost):
        arcs.append([left, right, int(cost), 1])
        arcs.append([right, left, -int(cost), 0])

    for i in range(n):
        for s in range(n):
            add(source, i, 2*delta*s)
            add(n+i, sink, 2*delta*s)
        for j in range(n):
            add(i, n+j, score[i, j])
    costs = [0]
    while len(costs) <= n*n:
        dist = [None]*nodes
        previous = [None]*nodes
        dist[source] = 0
        for _ in range(nodes-1):
            changed = False
            for index, (left, right, cost, capacity) in enumerate(arcs):
                if capacity == 0 or dist[left] is None:
                    continue
                distance = dist[left]+cost
                if dist[right] is None or distance < dist[right]:
                    dist[right], previous[right] = distance, index
                    changed = True
            if not changed:
                break
        assert dist[sink] is not None
        costs.append(costs[-1]+dist[sink])
        v = sink
        while v != source:
            chosen = previous[v]
            arcs[chosen][3] -= 1
            arcs[chosen ^ 1][3] += 1
            v = arcs[chosen][0]
    return costs


def test_collective_flow_search_matches_all_edit_sets():
    for matrix in [np.ones((3, 3), dtype=int),
                   np.array([[1, 1, -1], [1, -1, 1], [1, 1, 1]])]:
        n = len(matrix)
        score = matrix*scores(matrix)
        diagonal = n*np.eye(n, dtype=int)
        delta = max(np.abs(matrix @ matrix.T-diagonal).max(),
                    np.abs(matrix.T @ matrix-diagonal).max())
        all_costs = flow_costs(score, delta)
        cells = list(np.ndindex(matrix.shape))
        for t in range(n*n+1):
            def edit_cost(edits):
                shared = sum(i == a or j == b for (i, j), (a, b) in combinations(edits, 2))
                return sum(score[e] for e in edits)+2*delta*shared
            assert all_costs[t] == min(edit_cost(es) for es in combinations(cells, t))


def test_shared_rectangle_signs_against_full_determinant_expansion():
    from itertools import product
    from math import prod
    from sympy import Matrix, Rational, diag, zeros

    h, d, size = 32, 4, 6
    full = Matrix(walsh(h).tolist())
    crop = full[d:, d:]
    removed = full[:d, :d]
    n = h - d
    rows, cols = zeros(n, d), zeros(n, d)
    for i in range(d):
        row_bank = [r for r in range(n) if full[r+d, :d] == removed[i, :]]
        col_bank = [c for c in range(n) if full[:d, c+d] == removed[:, i]]
        assert len(row_bank) >= size and len(col_bank) >= size
        for r in row_bank[:size]:
            rows[r, i] = 1
        for c in col_bank[:size]:
            cols[c, i] = 1
    observed = h * cols.T * crop.inv(method="DM") * rows
    assert observed == cols.T * crop.T * rows - size**2 * removed.T

    rate = Rational(h, size**2)
    mean = crop - rate * crop.multiply_elementwise(rows * cols.T)
    scaled_inverse = rate * cols.T * mean.inv(method="DM") * rows
    expected = mean.det(method="domain-ge") * scaled_inverse.det()
    signed_sum = 0
    for bias in product((-1, 1), repeat=d):
        conditional_mean = mean + rate * rows * diag(*bias) * cols.T
        signed_sum += prod(bias) * conditional_mean.det(method="domain-ge")
    assert signed_sum == 2**d * expected
    assert expected != 0


def test_maximum_minor_and_determinant_updates_against_direct_determinants():
    from sympy import Matrix, Rational, eye, ones, zeros

    h = 32
    donor = Matrix(walsh(h).tolist())
    deleted_rows = [0, 3, 5, 26]
    deleted_columns = [12, 14, 15, 26]
    rows = [i for i in range(h) if i not in deleted_rows]
    columns = [j for j in range(h) if j not in deleted_columns]
    a = donor.extract(rows, columns)
    d = donor.extract(deleted_rows, deleted_columns)
    assert abs(d.det()) == 16  # Attains the order-four Hadamard bound.
    initial_determinant = a.det(method="domain-ge")
    assert abs(initial_determinant) == h**(h//2-4)*16

    i = [rows.index(row) for row in [1, 29]]
    j = [columns.index(column) for column in [6, 9, 17, 30]]
    m = a.extract(i, j)
    b = donor.extract(rows, deleted_columns)
    c = donor.extract(deleted_rows, columns)
    assert (b*d.inv()*c).extract(i, j) == 2*ones(len(i), len(j))

    edited = a.copy()
    edits = zeros(len(i), len(j))
    for step in range(3):
        p = eye(len(i))-Rational(2, h)*m*edits.T
        q = eye(len(j))-Rational(2, h)*m.T*edits
        u, v = p.inv()*ones(len(i), 1), q.inv()*ones(len(j), 1)
        denominator = 1+Rational(4, h)*(ones(1, len(j))*edits.T*u)[0]
        expected_inverse = p.inv()*m-2*u*v.T/denominator
        actual_inverse = edited.inv(method="DM").T.extract(i, j)
        assert expected_inverse == h*actual_inverse
        ratio = edited.det(method="domain-ge")/initial_determinant
        assert ratio == p.det()*denominator == 1+Rational(step, 16)
        if step < 2:
            column = [0, 3][step]
            assert edited[i[0], j[column]] == 1
            edits[0, column] = 1
            edited[i[0], j[column]] = -1


def test_full_binary_rank_survives_edits_in_an_asymmetric_rectangle():
    from itertools import product

    def reduce_mod_two(matrix):
        work = matrix.copy().astype(np.uint8) % 2
        pivots = 0
        for column in range(matrix.shape[0]):
            choices = np.flatnonzero(work[pivots:, column])
            if len(choices) == 0:
                continue
            first = pivots + choices[0]
            work[[pivots, first]] = work[[first, pivots]]
            others = np.flatnonzero(work[:, column])
            others = others[others != pivots]
            work[others] ^= work[pivots]
            pivots += 1
        return pivots, work

    n, d = 36, 4
    rng = np.random.default_rng(20261204)
    rows, columns = rng.permutation(n), rng.permutation(n)
    mask = np.zeros((n, n), dtype=np.uint8)
    for row_start, column_start, lengths in [(0, 13, (6, 7)), (13, 0, (7, 6)),
                                             (26, 26, (10,))]:
        for length in lengths:
            count = length - (1 if length % 2 == 0 else 2)
            for i in range(length):
                positions = (i + np.arange(count)) % length
                mask[rows[row_start+i], columns[column_start+positions]] = 1
            row_start += length
            column_start += length

    row_bank, column_bank = rows[:13], columns[:13]
    rectangle = np.ix_(row_bank, column_bank)
    identity = np.eye(n, dtype=np.uint8)
    rank, echelon = reduce_mod_two(np.column_stack((mask, identity)))
    assert rank == n and np.array_equal(echelon[:, :n], identity)
    assert not mask[rectangle].any()
    assert not echelon[:, n:][np.ix_(column_bank, row_bank)].any()
    for axis in (0, 1):
        weights = mask.sum(axis=axis)
        assert weights.min() >= d and weights.max() <= 2*d+3

    cells = [(0, 1), (12, 0), (4, 9), (4, 10), (3, 1), (7, 5)]
    for assignment in product((0, 1), repeat=len(cells)):
        edits = mask.copy()
        for (i, j), bit in zip(cells, assignment):
            edits[row_bank[i], column_bank[j]] = bit
        assert reduce_mod_two(edits)[0] == n
    for extra in [np.ones((13, 13), dtype=np.uint8),
                  rng.integers(0, 2, (13, 13), dtype=np.uint8)]:
        edits = mask.copy()
        edits[rectangle] = extra
        assert reduce_mod_two(edits)[0] == n


def test_bordered_inverse_from_a_crop_with_different_row_and_column_banks():
    from sympy import Matrix, eye, zeros

    h, gap, size = 32, 4, 4
    full = Matrix(walsh(h).tolist())
    deleted_rows, deleted_columns = [2, 0, 3, 1], [1, 2, 0, 3]
    retained = list(range(gap, h))
    n = len(retained)
    crop = full.extract(retained, retained)
    d = full.extract(deleted_rows, deleted_columns)
    b = full.extract(retained, deleted_columns)
    c = full.extract(deleted_rows, retained)
    rows, columns = zeros(n, gap), zeros(n, gap)
    for i in range(gap):
        row_bank = [r for r in range(n) if b[r, :] == d[i, :]]
        col_bank = [j for j in range(n) if c[:, j] == d[:, i]]
        for r in row_bank[:size]:
            rows[r, i] = 1
        for j in col_bank[-size:]:
            columns[j, i] = 1
    assert d != d.T and rows != columns
    bordered = crop.row_join(rows).col_join(columns.T.row_join(zeros(gap)))
    observed = bordered.inv(method="DM")[:n, :n]

    a = crop.T/h
    b_t, c_t = c.T, b.T
    compressed = d.T - h*columns.T*a*rows/size**2
    corrected = compressed.inv()
    predicted = (a + b_t*(corrected - d.T.inv())*c_t/h
                 - (a*rows*corrected*c_t + b_t*corrected*columns.T*a)/size
                 + h*a*rows*corrected*columns.T*a/size**2)
    assert observed == predicted

    perturbation = zeros(n)
    for i, j in [(1, 4), (9, 7), (0, 0)]:
        perturbation[i, j] = -2*crop[i, j]
    updated = bordered.copy()
    updated[:n, :n] = crop + perturbation
    assert (updated.det(method="domain-ge") / bordered.det(method="domain-ge")
            == (eye(n) + predicted*perturbation).det(method="domain-ge"))

    outside = [r for r in range(n) if not any(rows[r, :])]
    outside_crop, outside_tail = crop[outside, :], b[outside, :]
    assert outside_tail.T*outside_tail == h*eye(gap) - (size+1)*d.T*d
    assert outside_crop*outside_crop.T*outside_tail == (size+1)*outside_tail*d.T*d
