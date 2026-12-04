"""Recover missing Hadamard rows or borders by a constant-diagonal test."""

from itertools import combinations, combinations_with_replacement
from operator import index

from sympy import Matrix, eye, zeros


def _constant_diagonal_actions(basis, metric):
    """Return the constant-diagonal forms as operators in the basis metric."""
    n, c = basis.shape
    if 1 + c * (c - 1) // 2 > n:
        return None
    pairs = list(combinations_with_replacement(range(c), 2))

    def diagonal_coefficients(row):
        return [
            basis[row, i] * basis[row, j] * (1 if i == j else 2)
            for i, j in pairs
        ]

    first = diagonal_coefficients(0)
    constraints = Matrix(n - 1, len(pairs), [
        value - ref
        for row in range(1, n)
        for value, ref in zip(diagonal_coefficients(row), first)
    ])
    parameters = constraints.nullspace()
    if len(parameters) != c:
        return None

    actions = []
    for vector in parameters:
        coefficients = zeros(c)
        for (i, j), value in zip(pairs, vector):
            coefficients[i, j] = coefficients[j, i] = value
        actions.append(coefficients * metric)
    return actions


def _common_eigenlines(actions):
    """Return rational common lines, or None if the operators do not commute."""
    if any(left * right != right * left for left, right in combinations(actions, 2)):
        return None

    spaces = [eye(actions[0].rows)]
    for action in actions:
        if all(space.cols == 1 for space in spaces):
            break
        refined = []
        for space in spaces:
            if space.cols == 1:
                refined.append(space)
                continue
            # The columns are independent. Commutativity makes their span invariant.
            restricted = (space.T * space).inv() * space.T * action * space
            eigenvalues = restricted.charpoly().as_poly().ground_roots()
            if sum(eigenvalues.values()) != space.cols:
                raise ArithmeticError("accepted space has a nonrational eigenvalue")
            for eigenvalue in sorted(eigenvalues):
                vectors = (restricted - eigenvalue * eye(space.cols)).nullspace()
                refined.append(space * Matrix.hstack(*vectors))
        spaces = refined
    if any(space.cols != 1 for space in spaces) or len(spaces) != actions[0].rows:
        raise ArithmeticError("accepted operators did not separate all common lines")
    return spaces


def _sign_rows_from_basis(basis, metric):
    """Extract canonical sign rows from the common eigenlines of the forms."""
    actions = _constant_diagonal_actions(basis, metric)
    if actions is None:
        return None
    lines = _common_eigenlines(actions)
    if lines is None:
        return None

    recovered = []
    for line in lines:
        vector = basis * line
        if vector[0] == 0:
            raise ArithmeticError("accepted eigenline has a zero coordinate")
        row = tuple(value / vector[0] for value in vector)
        if any(value not in (-1, 1) for value in row):
            raise ArithmeticError("accepted eigenline does not give a sign row")
        recovered.append(row)
    return Matrix(sorted(recovered))


def complete_schur_rows(rows):
    """Return a full SymPy sign matrix, or None for an inconclusive Schur test.

    Input rows must be a nonempty, incomplete orthogonal sign array of width
    divisible by four. Invalid inputs raise ValueError. Retained rows keep
    their signs and order. Recovered rows start with +1 and are sorted.
    """
    try:
        retained = Matrix(rows)
    except (TypeError, ValueError) as error:
        raise ValueError("expected a rectangular matrix of sign rows") from error
    count, n = retained.shape
    if n % 4 or not 0 < count < n:
        raise ValueError("expected between one and n-1 rows of width divisible by four")
    if any(value not in (-1, 1) for value in retained):
        raise ValueError("the input must consist of exact signs -1 and +1")
    if retained * retained.T != n * eye(count):
        raise ValueError("the supplied rows must be mutually orthogonal")

    basis = Matrix.hstack(*retained.nullspace())
    recovered = _sign_rows_from_basis(basis, basis.T * basis)
    if recovered is None:
        return None

    result = retained.col_join(recovered)
    if result * result.T != n * eye(n):
        raise ArithmeticError("the extracted matrix failed its exact Hadamard Gram check")
    return result


def _sign_rows_from_gram(gram, count):
    """Recover count independent sign rows whose Gram is the supplied matrix."""
    pivots = list(gram.rref()[1])
    if len(pivots) != count:
        return None
    basis = gram[:, pivots]
    # G = B K B^T with B the pivot columns and K^-1 their principal submatrix.
    metric = gram.extract(pivots, pivots)
    if not metric.is_positive_definite:
        return None
    try:
        recovered = _sign_rows_from_basis(basis, metric)
    except ArithmeticError:
        return None
    if recovered is None or recovered.T * recovered != gram:
        return None
    return recovered


def complete_schur_core(rows, order):
    """Complete a rectangular sign core at the supplied order, or return None.

    The order must be a positive multiple of four and both core dimensions
    must be between one and order-1. Invalid inputs raise ValueError.
    Inconclusive sign cores, including those outside the Schur criterion,
    return None. A successful matrix retains the core in its upper left.
    Its missing borders are normalized and sorted by their visible entries.
    """
    try:
        n = index(order)
        core = Matrix(rows)
    except (TypeError, ValueError) as error:
        raise ValueError("expected an integer order and a rectangular sign core") from error
    height, width = core.shape
    if n % 4 or not (0 < height < n and 0 < width < n):
        raise ValueError(
            "expected a positive multiple of four and a nonempty proper core on both axes"
        )
    if any(value not in (-1, 1) for value in core):
        raise ValueError("the input must consist of exact signs -1 and +1")
    if n - height > width:
        return None

    bottom = _sign_rows_from_gram(n * eye(width) - core.T * core, n - height)
    if bottom is None:
        return None
    right_rows = _sign_rows_from_gram(n * eye(height) - core * core.T, n - width)
    if right_rows is None:
        return None
    right = right_rows.T
    # Orthogonality to the retained rows fixes the corner, since right has full column rank.
    corner = -bottom * core.T * right * (right.T * right).inv()
    if any(value not in (-1, 1) for value in corner):
        return None
    result = core.row_join(right).col_join(bottom.row_join(corner))
    if result * result.T != n * eye(n):
        return None
    return result
