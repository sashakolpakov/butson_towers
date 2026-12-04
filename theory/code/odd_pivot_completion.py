"""Complete a partial Hadamard matrix from an exact sign Gram factor."""

from functools import cached_property
from operator import index

from sympy import GF, ImmutableMatrix, Matrix, eye, factorint


class UnextendibleRows(ValueError):
    """No further sign row can be orthogonal to the supplied ordinary rows."""


def _sign_matrix(values):
    try:
        signs = Matrix(values)
    except (TypeError, ValueError) as exc:
        raise ValueError("expected a rectangular array of integer signs") from exc
    if any(value not in (-1, 1) or not value.is_Integer for value in signs):
        raise ValueError("expected exact integer signs")
    return signs


def _binary_pivot_columns(star):
    pivots = {}
    chosen = []
    for j in range(star.cols - 1):
        x = sum(int(star[i, j]) << i for i in range(star.rows))
        while x:
            leading = x.bit_length() - 1
            if leading not in pivots:
                pivots[leading] = x
                chosen.append(j)
                break
            x ^= pivots[leading]
        if len(chosen) == star.rows:
            return tuple(chosen)
    raise UnextendibleRows("dependent binary row exponents forbid even one further orthogonal sign row")


def _isotropic_kernel(matrix, prime):
    basis = matrix.to_DM(domain=GF(prime)).nullspace().to_Matrix()
    dim = basis.rows
    if dim == 0:
        return False
    if dim >= 3:
        return True
    gram = basis * basis.T
    if dim == 1:
        return int(gram[0]) % prime == 0
    discriminant = -int(gram.det()) % prime
    return not discriminant or pow(discriminant, (prime - 1) // 2, prime) == 1


class OddPivotCompletion:
    """Prepare S=[A C] from 1 through n-2 orthogonal sign rows, n=4 mod 8.

    Dephase the first supplied row and the last column. The pivot_columns
    index C in the supplied matrix (zero-based); by default they are chosen
    by binary elimination. The remaining columns, in increasing order, form
    A. Sign candidates R use that dephased gauge and column order.
    """

    def __init__(self, rows, *, pivot_columns=None):
        rows = _sign_matrix(rows)
        t, n = rows.shape
        if n % 8 != 4 or not 1 <= t <= n - 2:
            raise ValueError("expected 1 through n-2 rows at an order congruent to 4 modulo 8")
        if rows * rows.T != n * eye(t):
            raise ValueError("the supplied rows must be mutually orthogonal")
        self._rows = rows
        self._column_signs = tuple(rows.row(0))
        dephased = Matrix(t, n, lambda i, j: rows[i, n - 1] * rows[0, n - 1] * rows[i, j] * rows[0, j])
        star = Matrix(t, n, lambda i, j: 1 if i == 0 else (1 - dephased[i, j]) // 2)

        chosen = _binary_pivot_columns(star)
        if pivot_columns is not None:
            chosen = tuple(index(j) for j in pivot_columns)
            if len(chosen) != t or len(set(chosen)) != t or any(not 0 <= j < n - 1 for j in chosen):
                raise ValueError("give t distinct pivot columns away from the last column")
        pivot_set = set(chosen)
        self.pivot_columns = chosen
        self.retained_columns = tuple(j for j in range(n) if j not in pivot_set)
        c_star = star[:, self.pivot_columns]
        self.pivot_determinant = int(c_star.det())
        if self.pivot_determinant % 2 == 0:
            raise ValueError("the chosen exponent pivot must have odd determinant")
        a = dephased[:, self.retained_columns]
        self._c = dephased[:, self.pivot_columns]
        self.gram = ImmutableMatrix(n * eye(n - t) - a.T * a)
        # D = R times this rational map. Use an integer numerator for the
        # local divisibility tests, including prime powers in the determinant.
        adjugate, denominator = c_star.to_DM().inv_den()
        self._map_numerator = -(adjugate.to_Matrix() * star[:, self.retained_columns]).T
        self._map_denominator = int(denominator)

    @cached_property
    def possible_denominator_primes(self):
        """Odd divisors of the pivot determinant with isotropic kernel in C."""
        return tuple(sorted(int(p) for p in factorint(abs(self.pivot_determinant))
                            if _isotropic_kernel(self._c, int(p))))

    def _factor(self, factor):
        r = _sign_matrix(factor)
        if r.shape != self.gram.shape or r.T * r != self.gram:
            raise ValueError("the candidate must be a square sign factor with the prescribed column Gram")
        return r

    def missing_block(self, factor):
        """Return D in dephased coordinates, in pivot_columns order."""
        return self._factor(factor) * self._map_numerator / self._map_denominator

    def is_ordinary(self, factor):
        """Check the possible denominator primes to their full needed powers."""
        r = self._factor(factor)
        primes = self.possible_denominator_primes
        if not primes:
            return True
        numerator = r * self._map_numerator
        for p in primes:
            divisor = 1
            while self._map_denominator % (divisor * p) == 0:
                divisor *= p
            if any(int(value) % divisor for value in numerator):
                return False
        return True

    def recover(self, factor):
        """Return the exact rational full frame, preserving all input rows.

        The bottom rows are returned in original column order and signs.
        They are ordinary signs exactly when is_ordinary(factor) is true.
        """
        r = self._factor(factor)
        d = r * self._map_numerator / self._map_denominator
        mixed = r.row_join(d)
        column_map = {j: i for i, j in enumerate(self.retained_columns + self.pivot_columns)}
        bottom = Matrix(r.rows, self._rows.cols,
                        lambda i, j: mixed[i, column_map[j]] * self._column_signs[j])
        return self._rows.col_join(bottom)
