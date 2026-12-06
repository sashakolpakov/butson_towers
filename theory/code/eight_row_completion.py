"""Decide real Hadamard completion when exactly eight rows are missing."""

from sympy import eye, ones
from sympy.matrices.normalforms import hermite_normal_form

from .odd_pivot_completion import _sign_matrix


def can_complete_eight_rows(rows):
    """Return whether the prescribed orthogonal sign rows complete.

    Supply an (n-8)-by-n matrix of exact integer signs, with n at least
    eight and divisible by four. For the empty prefix use a matrix with
    shape (0, 8). Invalid inputs raise ValueError.

    By the eight-row completion theorem, it suffices to decide whether
    the integer kernel contains an all-odd vector 1-2z. This is exactly
    membership of P*1/2 in the integer column lattice of P.
    """
    prefix = _sign_matrix(rows)
    rank, n = prefix.shape
    if n < 8 or n % 4 or rank != n - 8:
        raise ValueError("expected n-8 rows at a width n divisible by four, n >= 8")
    if rank == 0:
        return True
    if prefix * prefix.T != n * eye(rank):
        raise ValueError("the supplied sign rows must be mutually orthogonal")

    target = prefix * ones(n, 1) / 2
    # P has full row rank. By Cauchy-Binet, its lattice index squared
    # divides det(P P^T) = n^rank, so the modular HNF algorithm can use
    # n^(rank/2) as a multiple of the index (rank is divisible by four).
    basis = hermite_normal_form(prefix, D=n ** (rank // 2))
    coordinates = basis.upper_triangular_solve(target)
    return all(value.is_Integer for value in coordinates)
