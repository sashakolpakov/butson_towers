"""Complete up to five missing fourth-root rows using exact real coordinates."""

from itertools import product
from math import lcm

from sympy import Matrix, eye, zeros


# Real and imaginary parts of (1+i)*i**e, in exponent order.
_PAIRS = ((1, 1), (-1, 1), (-1, -1), (1, -1))
_EXPONENT = {pair: e for e, pair in enumerate(_PAIRS)}


def _rotate(word):
    return tuple(t for u, v in zip(word[::2], word[1::2]) for t in (-v, u))


def _eligible_rows(gram):
    """Interpolate from complex pivots, fixing the first phase to one."""
    _, pivots = gram.rref()
    pivot_gram = gram.extract(pivots, pivots)
    interpolation = pivot_gram.inv() * gram.extract(pivots, range(gram.cols))
    denominator = lcm(*(int(z.q) for z in interpolation))
    weights = [tuple(int(z * denominator) for z in interpolation.col(j))
               for j in range(interpolation.cols)]
    for suffix in product(_PAIRS, repeat=len(pivots) // 2 - 1):
        values = (1, 1) + tuple(z for pair in suffix for z in pair)
        row = []
        for col in weights:
            value = sum(x * y for x, y in zip(values, col))
            if abs(value) != denominator:
                break
            row.append(1 if value > 0 else -1)
        else:
            yield tuple(row)


def _extend(gram, missing):
    if missing == 0:
        return []
    for row in _eligible_rows(gram):
        pair = Matrix([row, _rotate(row)])
        rest = _extend(gram - pair.T * pair, missing - 1)
        if rest is not None:
            return [[_EXPONENT[p] for p in zip(row[::2], row[1::2])], *rest]
        # With at most four rows missing, any eligible first row works.
        if missing <= 4:
            raise ArithmeticError("eligible row did not extend at deficiency at most four")
    return None


def complete_quaternary_prefix(exponents):
    """Return a completed exponent matrix, or None if ordinary real completion fails.

    Give i**e as an integer e in {0,1,2,3}. The width must be positive
    and even, with at most five complex rows missing. For an empty prefix,
    give a matrix with an explicit width. Invalid inputs raise ValueError.
    """
    try:
        phases = Matrix(exponents)
    except (TypeError, ValueError) as exc:
        raise ValueError("expected a rectangular matrix of phase exponents") from exc
    rows, width = phases.shape
    missing = width - rows
    if width < 2 or width % 2 or not 0 <= missing <= 5:
        raise ValueError("expected even positive width and zero to five missing rows")
    if any(not e.is_Integer or e not in (0, 1, 2, 3) for e in phases):
        raise ValueError("expected integer phase exponents from zero through three")
    expanded = []
    for entries in phases.tolist():
        row = tuple(z for e in entries for z in _PAIRS[int(e)])
        expanded.extend((row, _rotate(row)))
    prefix = Matrix(expanded) if expanded else zeros(0, 2 * width)
    if prefix * prefix.T != 2 * width * eye(2 * rows):
        raise ValueError("the supplied quaternary rows must be mutually orthogonal")
    if not missing:
        return phases
    gram = 2 * width * eye(2 * width) - prefix.T * prefix
    extra = _extend(gram, missing)
    return None if extra is None else phases.col_join(Matrix(extra))
