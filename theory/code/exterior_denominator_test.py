"""Certify a missing Hadamard corner using the two lattices of sign anchors."""

from dataclasses import dataclass
from math import gcd, prod

from sympy import GF, ImmutableMatrix, Matrix, eye, factorint, zeros
from sympy.matrices.normalforms import hermite_normal_form

from .odd_pivot_completion import _isotropic_kernel, _sign_matrix


@dataclass(frozen=True)
class PrimeCheck:
    prime: int
    column_panel_excludes: bool
    row_panel_excludes: bool


@dataclass(frozen=True)
class PanelCertificate:
    """An index is None when its anchor lattice has deficient rational rank."""

    column_index: int | None
    row_index: int | None
    prime_checks: tuple[PrimeCheck, ...]

    @property
    def certified(self):
        return (
            (self.column_index is not None or self.row_index is not None)
            and all(c.column_panel_excludes or c.row_panel_excludes for c in self.prime_checks)
        )


@dataclass(frozen=True)
class ExteriorResult:
    certificate: PanelCertificate
    corner: ImmutableMatrix | None


def _anchor_basis(anchors):
    # The columns of the returned matrix form an integer basis, even for
    # a rank-deficient lattice. Each input row is one complete anchor word.
    if not anchors.rows or not anchors.cols:
        return zeros(anchors.cols, 0)
    first, *others = anchors.tolist()
    generators = [first] + [[(v - u) // 2 for v, u in zip(row, first)] for row in others]
    return hermite_normal_form(Matrix(generators).T)


def _index(basis):
    if basis.rows != basis.cols:
        return None
    return prod(int(basis[i, i]) for i in range(basis.rows))


def _excludes_prime(basis, prime):
    if prime != 2:
        return not _isotropic_kernel(basis.T, prime)
    kernel = basis.T.to_DM(domain=GF(2)).nullspace().to_Matrix()
    if kernel.rows >= 3:
        return False
    words = [kernel.row(i) for i in range(kernel.rows)]
    if len(words) == 2:
        words.append(words[0] + words[1])
    return all(sum(int(x) % 2 for x in word) % 4 != 0 for word in words)


def analyze_anchor_panels(column_anchors, row_anchors):
    """Check two lists of sign words, with one word per row in both arguments.

    The column anchors have length equal to the missing height and the row
    anchors have length equal to the missing width. Both panels constrain the
    denominators of the same halved sign differences. Only primes dividing
    every finite lattice index need a local check. Integer Hermite reduction
    and factorization can be expensive for large panels. We factor common
    divisors of triangular pivots separately instead of factoring a product
    of determinants. No completion or isotropic-vector enumeration is used.
    """
    columns = _anchor_basis(_sign_matrix(column_anchors))
    rows = _anchor_basis(_sign_matrix(row_anchors))
    ci, ri = _index(columns), _index(rows)
    common_index = gcd(ci or 0, ri or 0)
    checks = []
    if common_index > 1:
        # Every common prime divides a pivot on either full-rank side.
        source = columns if ci is not None else rows
        for i in range(source.rows):
            shared = gcd(int(source[i, i]), common_index)
            if shared == 1:
                continue
            for prime in factorint(shared):
                p = int(prime)
                checks.append(PrimeCheck(p, _excludes_prime(columns, p), _excludes_prime(rows, p)))
                while common_index % p == 0:
                    common_index //= p
            if common_index == 1:
                break
    return PanelCertificate(ci, ri, tuple(sorted(checks, key=lambda check: check.prime)))


def complete_exterior(a, b, f):
    """Complete [A B; F ?] when its local lattice tests certify the corner.

    The supplied blocks must give a square of positive order divisible by
    four, with mutually orthogonal complete sign rows and mutually orthogonal
    complete sign columns. Use a dimensioned SymPy matrix for an empty
    block. Invalid input raises ValueError. An inconclusive certificate has
    corner=None, even if the exterior has a sign completion. Success returns
    the exact signed corner in the original row and column gauges.
    """
    a, b, f = map(_sign_matrix, (a, b, f))
    r, s = a.shape
    h, c = f.rows, b.cols
    n = r + h
    if b.rows != r or f.cols != s or n != s + c or not n or n % 4:
        raise ValueError("incompatible block dimensions or order not a positive multiple of four")
    if a * a.T + b * b.T != n * eye(r):
        raise ValueError("the complete sign rows must be mutually orthogonal")
    if a.T * a + f.T * f != n * eye(s):
        raise ValueError("the complete sign columns must be mutually orthogonal")

    certificate = analyze_anchor_panels(f.T, b)
    if not certificate.certified:
        return ExteriorResult(certificate, None)
    if not h or not c:
        corner = zeros(h, c)
    elif certificate.column_index is not None and (certificate.row_index is None or h <= c):
        columns = list(f.rref()[1])
        corner = -f[:, columns].T.inv() * a[:, columns].T * b
    else:
        rows = list(b.T.rref()[1])
        corner = -f * a[rows, :].T * b[rows, :].T.inv()
    full = a.row_join(b).col_join(f.row_join(corner))
    if any(value not in (-1, 1) for value in corner) or full * full.T != n * eye(n):
        raise ArithmeticError("certified exterior did not recover an exact Hadamard matrix")
    return ExteriorResult(certificate, ImmutableMatrix(corner))
