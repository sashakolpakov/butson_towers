"""Evaluate the binary theta kernels and reduce odd rational frames."""

from functools import reduce
from itertools import chain
from math import gcd
from operator import index

from sympy import Matrix, eye, isprime
from sympy.solvers.diophantine.diophantine import sum_of_four_squares


def _theta_normals(order, label, odd_component):
    if type(order) is not int or order < 12 or order % 8 != 4:
        raise ValueError("order must be at least 12 and congruent to 4 modulo 8")
    if type(label) is not int or label < 0 or label.bit_length() > order**2 - 4:
        raise ValueError("label must be a nonnegative integer fitting n²−4 bits")
    if type(odd_component) is not bool:
        raise ValueError("odd_component must be a boolean")

    d = order - 2
    slot_mask = (1 << d) - 1
    fixed_normal = 3  # e_1 + e_2, using zero-based bit positions 0 and 1.
    normals = []
    for _ in range(d + 4):
        bits = label & slot_mask
        label >>= d
        candidate = bits | ((bits.bit_count() % 2) << d)
        normals.append(candidate if candidate.bit_count() % 4 == 2 else fixed_normal)
    if odd_component:
        normals.append(fixed_normal)
    return normals


def theta_kernel_matrix(order, label, *, odd_component=False):
    """Return the exact normalized sign matrix as a SymPy Matrix.

    The integer label contains n²−4 trace bits, least significant slot first.
    Each (n−2)-bit slot records the first n−2 coordinates of its normal.
    The last two coordinates are their parity and zero. The two values of
    odd_component select the two curves in normalized_theta_kernels.md.
    """
    normals = _theta_normals(order, label, odd_component)
    # With last coordinate zero, [e_i + e_n] is represented by its complement.
    nonbase = (1 << (order - 1)) - 1
    rows = [nonbase ^ (1 << i) for i in range(order - 1)] + [0]
    for normal in normals:
        for i, row in enumerate(rows):
            if (row & normal).bit_count() % 2:
                rows[i] ^= normal
    return Matrix([[-1 if row & (1 << j) else 1 for j in range(order)] for row in rows])


def _odd_frame_data(frame, denominator):
    try:
        p = index(denominator)
    except TypeError as error:
        raise ValueError("the denominator must be a positive odd integer") from error
    if isinstance(denominator, bool) or p <= 0 or p % 2 != 1:
        raise ValueError("the denominator must be a positive odd integer")
    try:
        matrix = Matrix(frame)
    except (TypeError, ValueError) as error:
        raise ValueError("expected a square odd integer numerator matrix") from error
    n = matrix.rows
    if matrix.cols != n or n < 12 or n % 8 != 4:
        raise ValueError("expected a square frame of order at least 12 congruent to 4 modulo 8")
    if any(not entry.is_Integer or entry % 2 != 1 for entry in matrix):
        raise ValueError("the numerator must have odd integer entries")
    if matrix * matrix.T != n * p**2 * eye(n):
        raise ValueError("the frame has the wrong integer Gram matrix")

    return [[int(entry) for entry in row] for row in matrix.tolist()], p


def _dephase_numerators(rows, denominator):
    # Every odd denominator is its own inverse modulo four. These signs make
    # the residues of the last row and column positive, including their corner.
    corner = rows[-1][-1]
    columns = [1 if (entry * corner) % 4 == 1 else -1 for entry in rows[-1]]
    result = []
    for row in rows:
        sign = 1 if (row[-1] * denominator) % 4 == 1 else -1
        result.append([sign * entry * multiplier for entry, multiplier in zip(row, columns)])
    return result


def dephase_odd_frame(frame, denominator):
    """Return the normalized mod-four sign residues of an odd rational frame.

    X = frame / denominator must have odd integer numerators, a positive
    odd denominator and X Xᵀ = n I, where n ≥ 12 and n ≡ 4 modulo eight.
    The resulting SymPy sign matrix has positive last row and column
    and both of its Gram matrices are congruent to n I modulo eight.
    """
    rows, q = _odd_frame_data(frame, denominator)
    return Matrix([[1 if (entry * q) % 4 == 1 else -1 for entry in row]
                   for row in _dephase_numerators(rows, q)])


def _lift_reflection(rows, denominator, prime, normal):
    n = len(rows)
    if 2 * normal.bit_count() > n:
        normal ^= (1 << n) - 1
    support = [i for i in range(n) if normal & (1 << i)]
    h = len(support)
    if h == 2:
        # For u=e_i+e_j the reflection followed by the two sign changes
        # swaps these columns over the integers.
        i, j = support
        for row in rows:
            row[i], row[j] = row[j], row[i]
        return _dephase_numerators(rows, denominator), denominator

    scale = 1
    while 2 * scale < h:
        scale *= prime
    squares = sum_of_four_squares((2 * scale - h) // 4)
    normal_entries = [int(bool(normal & (1 << i))) for i in range(n)]
    outside = (i for i in range(n) if not normal_entries[i])
    for i, z in zip(outside, squares):
        normal_entries[i] = 2 * z
    flip_support = (h // 2 + sum(squares)) % 2
    lifted = []
    for row in rows:
        pairing = sum(x * u for x, u in zip(row, normal_entries))
        new_row = [scale * x - pairing * u for x, u in zip(row, normal_entries)]
        if flip_support:
            for j in support:
                new_row[j] = -new_row[j]
        lifted.append(new_row)
    denominator *= scale
    return _dephase_numerators(lifted, denominator), denominator


def _lift_normals(rows, q, p, normals):
    try:
        prime = index(p)
    except TypeError as error:
        raise ValueError("p must be an odd prime") from error
    if prime < 3 or not isprime(prime):
        raise ValueError("p must be an odd prime")
    rows = _dephase_numerators(rows, q)
    for normal in normals:
        try:
            normal = index(normal)
        except TypeError as error:
            raise ValueError("each normal must be an n-bit support mask of weight 2 modulo 4") from error
        if normal < 0 or normal.bit_length() > len(rows) or normal.bit_count() % 4 != 2:
            raise ValueError("each normal must be an n-bit support mask of weight 2 modulo 4")
        rows, q = _lift_reflection(rows, q, prime, normal)
    common = reduce(gcd, chain.from_iterable(rows), q)
    return Matrix(rows) / common, q // common


def lift_theta_reflections(frame, denominator, p, normals):
    """Lift an ordered sequence of nonsingular binary reflection normals.

    The frame follows dephase_odd_frame. Each n-bit integer mask records the
    support in bits 0 through n−1 and has weight 2 modulo 4. Either of its
    complementary representatives gives the same binary reflection.
    Return the dephased integer numerator and reduced common denominator.
    """
    rows, q = _odd_frame_data(frame, denominator)
    return _lift_normals(rows, q, p, normals)


def lift_theta_reflection(frame, denominator, p, normal):
    """Lift one n-bit support mask, as in lift_theta_reflections."""
    return lift_theta_reflections(frame, denominator, p, (normal,))


def lift_theta_word(frame, denominator, p, label, *, odd_component=False):
    """Lift the binary theta word from a supplied exact odd rational frame.

    Return a SymPy integer numerator and a reduced common denominator. The
    input follows dephase_odd_frame. Each move introduces only powers of the
    odd prime p. The word acts on the dephased residues of this input frame;
    theta_kernel_matrix uses the identity isometry as its starting point.
    As both curves range over their labels, either base gives the same image.
    """
    rows, q = _odd_frame_data(frame, denominator)
    normals = _theta_normals(len(rows), label, odd_component)
    return _lift_normals(rows, q, p, normals)
