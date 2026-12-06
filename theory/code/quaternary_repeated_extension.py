"""Find an exact fourth-root row after bounded odd repetition of a prefix."""

from sympy import Matrix, zeros

from .cyclic_support_parity import _affine
from .quaternary_tail_candidates import _prefix_rows


_REAL = (1, 0, -1, 0)
_IMAG = (0, 1, 0, -1)


def repeated_quaternary_extension(prefix):
    """Return (odd repetition, row), or None if every odd repetition fails.

    The repeated prefix rows are tuple(row) * repetition, in their original
    phases.  Returned exponents are 0..3.  For D missing rows and r supplied
    rows the repetition is at most D * sqrt(min(2D,r+1)); it need not be
    minimal.  The input width must equal 2 modulo 4.  All arithmetic is exact.
    """
    rows, n = _prefix_rows(prefix, None, 1)
    if not rows or n % 4 != 2:
        raise ValueError("expected a nonempty prefix at width 2 modulo 4")
    r = len(rows)
    d = n-r
    # Make the first column and row ones, keeping the original column phase.
    normalized = [tuple((x-y-row[0]+rows[0][0]) % 4 for x, y in zip(row, rows[0]))
                  for row in rows]
    masks = [sum((e % 2) << j for j, e in enumerate(row)) for row in normalized[1:]]
    system = _affine(n, [(mask, 1) for mask in masks])
    if system is None:
        return None
    selected = [j for j in range(n) if system.particular & (1 << j)]
    # Variables are the odd real/imaginary components of c mod 2. Column
    # zero sets the constant part so P c = (1-i)e_1 mod 2.
    active = [(j, 0) for j in selected]
    if len(selected) % 2 == 0:
        active.append((0, 0))
    active.append((0, 1))

    # Only the requested columns of K = N I - P*P are needed below.
    vectors = []
    for j, quarter in active:
        column = []
        for k in range(n):
            diff = [(row[j]-row[k]+quarter) % 4 for row in normalized]
            re = (n * _REAL[quarter] if k == j else 0) - sum(_REAL[e] for e in diff)
            im = (n * _IMAG[quarter] if k == j else 0) - sum(_IMAG[e] for e in diff)
            column.extend((re, im))
        vectors.append(Matrix(column))
    matrix = Matrix.hstack(*vectors)
    point = zeros(len(active), 1)
    free = list(range(len(active)))
    while len(free) > 2*d:
        step = matrix[:, free].nullspace()[0]
        # Move to a face without changing Kc.
        distance = min(((1 if x > 0 else -1) - point[j]) / x
                       for j, x in zip(free, step) if x)
        for j, x in zip(free, step):
            point[j] += distance * x
        free = [j for j in free if abs(point[j]) < 1]

    # Conditional expectation of c* K c chooses the remaining signs.
    score = matrix * point
    for j in free:
        column, axis = active[j]
        sign = 1 if score[2*column+axis] <= d * point[j] else -1
        score += (sign-point[j]) * vectors[j]
        point[j] = sign

    imbalances = []
    for j in range(n):
        re, im = map(int, score[2*j:2*j+2])
        # u = -(1+i)Kc/2, the sum of conjugate new phases at each site.
        if (im-re) % 2 or re % 2 == 0:
            raise ArithmeticError("the projected word violates its required parity")
        imbalances.append(((im-re)//2, (-re-im)//2))
    repeat = max(abs(a)+abs(b) for a, b in imbalances)
    result = [0] * (n*repeat)
    for j, (a, b) in enumerate(imbalances):
        values = [0 if a >= 0 else 2] * abs(a) + [3 if b >= 0 else 1] * abs(b)
        values += [0, 2] * ((repeat-len(values))//2)
        for t, e in enumerate(values):
            result[t*n+j] = (e + rows[0][j]) % 4
    return repeat, tuple(result)
