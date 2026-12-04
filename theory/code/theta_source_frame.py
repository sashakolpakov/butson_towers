"""Lift an absolute binary theta-source label to an exact rational frame."""

from itertools import combinations
from operator import index

from sympy import Matrix, Quaternion, diag, eye, isprime
from sympy.solvers.diophantine.diophantine import sum_of_four_squares

from theory.code.theta_kernel import lift_theta_reflections, theta_kernel_matrix


def _quaternion_seed(order, prime):
    """Integer numerator and denominator from the odd-denominator frame theorem."""
    m = order // 4
    denominator = 1
    while denominator < m:
        denominator *= prime
    scale = Quaternion(*sum_of_four_squares(m)).product_matrix_left
    lead = Quaternion(*sum_of_four_squares(denominator - m + 1)).product_matrix_left
    twist = Quaternion(-1, 1, 1, 1).product_matrix_left
    column = Matrix.vstack(lead, *([eye(4)] * (m - 1)))
    scaled_adjoint = Matrix.hstack(lead.T * scale, *([scale] * (m - 1)))
    numerator = 2 * denominator * diag(*([scale] * m)) + column * twist * scaled_adjoint
    return numerator, denominator


def _dephased_rows(numerator):
    """Pack the dephased sign residues with the last bit zero."""
    rows = [sum(1 << j for j, value in enumerate(row) if int(value) % 4 == 3)
            for row in numerator.tolist()]
    # Dividing by an odd denominator can flip all sign residues at once.
    # Subtracting the base row in F₂ cancels that common flip.
    n = numerator.cols
    full = (1 << n) - 1
    differences = [row ^ rows[-1] for row in rows]
    return [row ^ full if row >> (n - 1) else row for row in differences]


def _reducing_normals(current, target, order):
    moved = [x ^ y for x, y in zip(current, target)]
    for u in moved:
        if u.bit_count() % 4 == 2:
            return (u,)
    for u, v in combinations(moved, 2):
        if (u & v).bit_count() % 2:
            return (u ^ v,)

    # im(g-I) is now totally singular. With g sending target to current,
    # the form B(x,(g-I)y) is alternating and nonzero. The associated
    # rank-two shear fixes the two input vectors selected here.
    for i, j in combinations(range(len(target)), 2):
        if (target[i] & moved[j]).bit_count() % 2:
            u, v = moved[i], moved[j]
            break
    else:
        raise ArithmeticError("nonidentity isometry has zero displacement pairing")

    # Two coordinates agree on both u and v, so their weight-two word c
    # is nonsingular and perpendicular to u and v. The four reflections
    # below commute and their product is z -> z + B(z,u)v + B(z,v)u.
    seen = {}
    for j in range(order - 1):
        pair = (u >> j & 1, v >> j & 1)
        if pair in seen:
            c = (1 << seen[pair]) | (1 << j)
            return (c, c ^ u, c ^ v, c ^ u ^ v)
        seen[pair] = j
    raise ArithmeticError("no weight-two word perpendicular to the shear")


def _reflection_word(current, target, order):
    """Transport two ordered bases of the same quadratic space by reflections."""
    current = list(current)
    target = list(target)
    word = []
    while current != target:
        normals = _reducing_normals(current, target, order)
        for normal in normals:
            current = [
                x ^ normal if (x & normal).bit_count() % 2 else x
                for x in current
            ]
        word.extend(normals)
    return word


def theta_source_frame(order, label, p, *, odd_component=False):
    """Return integer M and reduced p-power d with MMᵀ = n d² I.

    The entries of M/d reduce modulo four to theta_kernel_matrix(order,
    label, odd_component=odd_component) in its specified row and column
    order, including its dephasing. If this array is Hadamard, return
    it with denominator one. No sign matrix is needed as input.
    The finite transport uses at most 2(n-2) reflections: each single
    reflection increases the fixed-space dimension by one, and the
    four-reflection shear increases it by two.
    """
    try:
        prime = index(p)
    except TypeError as error:
        raise ValueError("p must be an odd prime") from error
    if prime < 3 or not isprime(prime):
        raise ValueError("p must be an odd prime")
    target = theta_kernel_matrix(order, label, odd_component=odd_component)
    target_rows = _dephased_rows(target)
    if all((x ^ y).bit_count() == order // 2 for x, y in combinations(target_rows, 2)):
        return target, 1
    numerator, denominator = _quaternion_seed(order, prime)
    # The first n-2 dephased root images form a basis.
    word = _reflection_word(_dephased_rows(numerator)[:-2], target_rows[:-2], order)
    return lift_theta_reflections(numerator, denominator, prime, word)
