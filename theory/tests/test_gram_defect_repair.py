from itertools import combinations_with_replacement, product

from sympy import Matrix, diag, eye, ones, zeros


def symmetric_pivot_repairs(z):
    size = z.rows
    defect = z * z - size * eye(size)
    columns = defect.columnspace()
    if not columns:
        return [z]
    basis = Matrix.hstack(*columns)
    pivots = list(basis.T.rref()[1])
    dimension = len(pivots)
    basis = basis * basis[pivots, :].inv()
    positions = list(combinations_with_replacement(range(dimension), 2))
    repairs = []
    for signs in product((-1, 1), repeat=len(positions)):
        delta = zeros(dimension)
        for (i, j), sign in zip(positions, signs):
            delta[i, j] = delta[j, i] = sign - z[pivots[i], pivots[j]]
        candidate = z + basis * delta * basis.T
        if set(candidate) <= {-1, 1} and candidate * candidate == size * eye(size):
            repairs.append(candidate)
    return repairs


def rational_repair(z, multiplier):
    # Extend the protected isometry with ordinary rational reflections.
    size = z.rows
    defect = z * z - size * eye(size)
    protected = defect.nullspace()
    orthogonal = eye(size)
    for x in protected:
        difference = orthogonal * x - multiplier.T * z * x / size
        if not difference.is_zero_matrix:
            reflection = eye(size) - 2 * difference * difference.T / difference.dot(difference)
            orthogonal = reflection * orthogonal
    extension = multiplier * orthogonal
    domain = list(protected)
    conjugates = list(protected)
    for candidate in defect.columnspace():
        # Subtract the projection onto the cyclic spaces already processed.
        previous = Matrix.hstack(*domain) if domain else zeros(size, 0)
        x = candidate
        if previous.cols:
            x -= previous * (previous.T * previous).inv() * previous.T * candidate
        if x.is_zero_matrix:
            continue
        cycle, reverse = [], []
        forward = backward = x
        while Matrix.hstack(*cycle, forward).rank() > len(cycle):
            cycle.append(forward)
            reverse.append(backward)
            forward = extension * forward
            backward = extension.T * backward
        domain.extend(cycle)
        conjugates.extend(reverse)
    reversing = Matrix.hstack(*conjugates) * Matrix.hstack(*domain).inv()
    assert reversing == reversing.T and reversing * reversing == eye(size)
    return extension * reversing


def test_pivot_repairs_match_unrestricted_enumeration_at_order_four():
    size = 4
    exact = Matrix([[(-1) ** (i & j).bit_count() for j in range(size)] for i in range(size)])
    damaged = exact.copy()
    damaged[0, 0] *= -1
    assert (damaged * damaged - size * eye(size)).rank() == 2
    protected = Matrix.hstack(*(damaged * damaged - size * eye(size)).nullspace())
    positions = list(combinations_with_replacement(range(size), 2))
    independent = set()
    for signs in product((-1, 1), repeat=len(positions)):
        candidate = zeros(size)
        for (i, j), sign in zip(positions, signs):
            candidate[i, j] = candidate[j, i] = sign
        agrees = (candidate - damaged) * protected == zeros(size, protected.cols)
        if candidate * candidate == size * eye(size) and agrees:
            independent.add(tuple(candidate))
    assert tuple(exact) in independent
    assert {tuple(candidate) for candidate in symmetric_pivot_repairs(damaged)} == independent
    assert symmetric_pivot_repairs(exact) == [exact]


def test_rational_repair_with_a_provable_sign_obstruction():
    # Incidences of residues mod 4, and a three-point difference set mod 8.
    groups = Matrix([[int(j == i % 4) for j in range(4)] for i in range(8)])
    triples = Matrix([[int((i + j) % 8 in (0, 1, 3)) for j in range(8)] for i in range(8)])
    missing = Matrix([[int((i + j) % 4 == 2) for j in range(4)] for i in range(4)])
    assert triples * triples == 3 * eye(8) + ones(8) - groups * groups.T
    assert triples * groups + groups * missing == ones(8, 4)
    a, c, b = ones(8) - 2 * triples, ones(8, 4) - 2 * groups, ones(4) - 2 * missing
    z = a.row_join(c).col_join(c.T.row_join(b))
    assert z == z.T
    defect = z * z - 12 * eye(12)
    expected = zeros(12)
    expected[:8, 8:] = 2 * ones(8, 4)
    expected[8:, :8] = 2 * ones(4, 8)
    assert defect == expected and defect.rank() == 2
    assert defect * Matrix([1, -1] * 6) == zeros(12, 1)
    assert list(z * ones(12, 1)) == [4] * 8 + [6] * 4
    assert symmetric_pivot_repairs(z) == []
    # A real sign Hadamard's row sums all agree modulo four. A rational
    # symmetric matrix can keep this protected action exactly.
    quaternion = Matrix([[2, -2, -2, 0], [2, 2, 0, 2],
                         [2, 0, 2, -2], [0, -2, 2, 2]])
    multiplier = diag(quaternion, quaternion, quaternion)
    assert multiplier.T * multiplier == 12 * eye(12)
    repaired = rational_repair(z, multiplier)
    assert repaired == repaired.T
    assert repaired * repaired == 12 * eye(12)
    assert (repaired - z) * Matrix.hstack(*defect.nullspace()) == zeros(12, 10)
    assert (repaired - z).rank() <= 2
    assert any(value.q > 1 for value in repaired)


def test_ordinary_repair_uses_different_row_and_column_pivots():
    exact = Matrix([[(-1) ** (i & j).bit_count() for j in range(4)] for i in range(4)])
    z = exact.copy()
    z[0, 2] *= -1
    left = Matrix.hstack(*(z * z.T - 4 * eye(4)).columnspace())
    right = Matrix.hstack(*(z.T * z - 4 * eye(4)).columnspace())
    rows = list(left.T.rref()[1])
    cols = list(right.T.rref()[1])
    assert rows == [0, 1] and cols == [0, 2]
    left = left * left[rows, :].inv()
    right = right * right[cols, :].inv()
    project = right * (right.T * right).inv() * right.T
    fixed_rows = (z * (eye(4) - project))[rows, :]
    residual_gram = 4 * eye(2) - fixed_rows * fixed_rows.T
    assert residual_gram.det() > 0

    def residual_row(i, signs):
        return (Matrix([signs]) - fixed_rows[i, cols]) * right.T

    pivot_block = z[rows, cols]
    recovered = set()
    for first in product((-1, 1), repeat=2):
        v = residual_row(0, first)
        if v.dot(v) != residual_gram[0, 0]:
            continue
        # The mixed Gram entry is a nonconstant affine function of row two.
        allowed = [second for second in product((-1, 1), repeat=2)
                   if v.dot(residual_row(1, second)) == residual_gram[0, 1]]
        assert len(allowed) <= 2
        for second in allowed:
            w = residual_row(1, second)
            if w.dot(w) != residual_gram[1, 1]:
                continue
            candidate = z + left * (Matrix([first, second]) - pivot_block) * right.T
            if set(candidate) <= {-1, 1}:
                assert candidate.T * candidate == 4 * eye(4)
                recovered.add(tuple(candidate))
    # Enumerate orthogonal sign rows independently of the pivot equations.
    signs = list(product((-1, 1), repeat=4))
    independent = set()
    for a in signs:
        for b in signs:
            if sum(x*y for x, y in zip(a, b)):
                continue
            rest = [u for u in signs if not sum(x*y for x, y in zip(a, u))
                    and not sum(x*y for x, y in zip(b, u))]
            for c, d in product(rest, repeat=2):
                if sum(x*y for x, y in zip(c, d)):
                    continue
                candidate = Matrix([a, b, c, d])
                if ((candidate - z) * (eye(4) - project)).is_zero_matrix:
                    independent.add(tuple(candidate))
    assert tuple(exact) in recovered and recovered == independent
