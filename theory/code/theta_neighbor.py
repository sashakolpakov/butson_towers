"""Exact unit lines and sign recovery for a p-neighbor of the integer lattice."""

from operator import index

from sympy import Matrix, eye, isprime


def _odd_prime(value):
    try:
        p = index(value)
    except TypeError as error:
        raise ValueError("p must be an odd prime") from error
    if p < 3 or not isprime(p):
        raise ValueError("p must be an odd prime")
    return p


def _subsets_of_weight(weights, target):
    """Yield index tuples summing to target, pruning by attainable suffix sums."""
    limit = (1 << (target + 1)) - 1
    suffix = [1] * (len(weights) + 1)
    for i in reversed(range(len(weights))):
        after = suffix[i + 1]
        suffix[i] = after
        if weights[i] <= target:
            suffix[i] |= (after << weights[i]) & limit
    stack = [(0, target, ())]
    while stack:
        i, remaining, chosen = stack.pop()
        if remaining == 0:
            yield chosen
        elif (suffix[i] >> remaining) & 1:
            after = suffix[i + 1]
            if (after >> remaining) & 1:
                stack.append((i + 1, remaining, chosen))
            rest = remaining - weights[i]
            if rest >= 0 and (after >> rest) & 1:
                stack.append((i + 1, rest, chosen + (i,)))


def neighbor_unit_lines(vector, p):
    """Return one integer numerator y per unit line ±y/p of the given neighbor.

    The nonzero isotropic line is specified by any integral representative
    modulo the odd prime p. Each returned tuple has first nonzero entry positive.
    """
    p = _odd_prime(p)
    try:
        line = [index(entry) % p for entry in vector]
    except TypeError as error:
        raise ValueError("the line must be an integer vector") from error
    support = [j for j, entry in enumerate(line) if entry]
    if not support or sum(entry * entry for entry in line) % p:
        raise ValueError("the line must be nonzero and isotropic modulo p")
    inverse = pow(line[support[0]], -1, p)
    residues = [line[j] * inverse % p for j in support]
    n = len(line)
    units = []
    for j, entry in enumerate(line):
        if entry == 0:
            unit = [0] * n
            unit[j] = p
            units.append(tuple(unit))
    if len(support) > p * p:
        return tuple(units)

    for a in range(1, (p + 1) // 2):
        centered = [(a * residue + p // 2) % p - p // 2 for residue in residues]
        target = p - sum(b * b for b in centered) // p
        if target < 0:
            continue
        weights = [p - 2 * abs(b) for b in centered]
        for flipped in _subsets_of_weight(weights, target):
            values = centered.copy()
            for i in flipped:
                values[i] -= p if values[i] > 0 else -p
            sign = 1 if values[0] > 0 else -1
            unit = [0] * n
            for j, b in zip(support, values):
                unit[j] = sign * b
            units.append(tuple(unit))
    return tuple(units)


def recover_neighbor_signs(frame, p):
    """Return a full SymPy sign matrix, or None if this neighbor lacks n unit lines.

    The input is an n-by-n odd integer frame of Gram n*p² I, of rank one
    modulo p, with 4 dividing n and p not dividing n. Invalid inputs raise
    ValueError. The returned ordinary integer Gram is checked in full.
    """
    p = _odd_prime(p)
    try:
        matrix = Matrix(frame)
    except (TypeError, ValueError) as error:
        raise ValueError("expected a square integer frame") from error
    n = matrix.rows
    if not n or matrix.cols != n or n % 4 or n % p == 0:
        raise ValueError("expected a square frame of positive order divisible by 4 and prime to p")
    if any(not entry.is_Integer or entry % 2 != 1 for entry in matrix):
        raise ValueError("the frame must have odd integer entries")
    if matrix * matrix.T != n * p**2 * eye(n):
        raise ValueError("the frame has the wrong integer Gram matrix")
    rows = [[int(entry) % p for entry in row] for row in matrix.tolist()]
    line = next((row for row in rows if any(row)), None)
    if line is None:
        raise ValueError("the frame must have rank one modulo p")
    pivot = next(j for j, entry in enumerate(line) if entry)
    pivot_inverse = pow(line[pivot], -1, p)
    for row in rows:
        scale = row[pivot] * pivot_inverse % p
        if any((entry - scale * base) % p for entry, base in zip(row, line)):
            raise ValueError("the frame must have rank one modulo p")

    units = neighbor_unit_lines(line, p)
    if len(units) != n:
        return None
    result = matrix * Matrix(units).T / p**2
    if any(entry not in (-1, 1) for entry in result) or result * result.T != n * eye(n):
        raise ArithmeticError("the recovered matrix failed its exact Hadamard checks")
    return result
