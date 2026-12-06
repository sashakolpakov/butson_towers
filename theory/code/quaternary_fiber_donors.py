"""Fourth-root donor matrices for the two-factor fiber construction."""

from operator import index

import numpy as np
from sympy import isprime

from .finite_mod128 import paley_exponents


def _divide_by_one_plus_i(real, imag):
    """Encode (real + i*imag)/(1+i) for two sign arrays."""
    return np.where(real > 0, np.where(imag > 0, 0, 3), np.where(imag > 0, 1, 2))


def ternary_power_donor(exponent):
    """Return a quaternary Hadamard matrix of order 2*3**exponent in exponents 0..3."""
    exponent = index(exponent)
    if exponent < 0:
        raise ValueError("the exponent must be nonnegative")
    identity = np.eye(3, dtype=int)
    ones = np.ones((3, 3), dtype=int)
    skew = np.array([[0, 1, -1], [-1, 0, 1], [1, -1, 0]])
    p = t = np.ones((1, 1), dtype=int)
    for _ in range(exponent):
        p, t = np.kron(ones, t), np.kron(identity, p) + np.kron(skew, t)
    real = np.block([[p, t], [-t, p]])
    imag = np.block([[t, t], [t, -t]])
    return _divide_by_one_plus_i(real, imag)


def paley_quaternary_donor(prime):
    """Use order p+1 for p=1 mod 4 and half of order p+1 for p=3 mod 4."""
    prime = index(prime)
    if prime <= 2 or not isprime(prime):
        raise ValueError("an odd prime is required")
    if prime % 4 == 1:
        return (1 - paley_exponents(prime)) % 4

    # Lines are infinity, followed by (x,1) in field order.  At each
    # pair (L,gL) use the signed basis e_L, S e_L for g(x,y)=(-y,x).
    points = [(1, 0), *((x, 1) for x in range(prime))]
    character = np.full(prime, -1, dtype=int)
    character[[x * x % prime for x in range(1, prime)]] = 1
    character[0] = 0
    first, second, partner_sign = [], [], []
    used = set()
    for label, (x, y) in enumerate(points):
        if label in used:
            continue
        if x:
            partner = 1 + (-y * pow(x, -1, prime)) % prime
            scale = x
        else:
            partner, scale = 0, -y
        first.append(label)
        second.append(partner)
        partner_sign.append(character[scale % prime])
        used.update((label, partner))

    coords = np.array(points, dtype=int)

    def paley_block(row_labels):
        x, y = coords[row_labels].T
        u, v = coords[first].T
        det = x[:, None] * v - y[:, None] * u
        return character[det % prime] + np.equal.outer(row_labels, first)

    real = paley_block(first)
    imag = np.asarray(partner_sign)[:, None] * paley_block(second)
    return _divide_by_one_plus_i(real, imag)
