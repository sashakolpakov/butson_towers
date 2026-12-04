"""Complete the marked rows and columns of a signed join over the rationals."""

from dataclasses import dataclass
from math import lcm

from sympy import ImmutableMatrix, Matrix, Quaternion, eye, kronecker_product
from sympy.solvers.diophantine.diophantine import sum_of_four_squares

from .partial_sign_absorber import _integer
from .two_axis_score_extension import TwoAxisWitness, _normalized_donor, _signs


@dataclass(frozen=True)
class RationalCompletion:
    residual: ImmutableMatrix
    square: ImmutableMatrix
    common_denominator: int
    denominator_bound: int


def _omitted_rows(donor, labels, panel):
    labels = tuple(_integer(i) for i in labels)
    used = set(labels)
    if (len(labels) != panel.rows or len(used) != panel.rows
            or any(i < 0 or i >= donor.rows for i in used)):
        raise ValueError("invalid donor row labels in the witness")
    for i, label in enumerate(labels):
        if panel[i, :] != panel[i, 0] * donor[label, :]:
            raise ValueError("the donor labels do not reproduce the witness panel")
    return donor[[i for i in range(donor.rows) if i not in used], :]


def _pair_isometry(source, target):
    """Map both source columns to the target by at most two rational reflections."""
    if source.T * source != target.T * target:
        raise ValueError("the two residual vector pairs have different Grams")
    rotation = eye(source.rows)
    for i in range(source.cols):
        difference = rotation * source[:, i] - target[:, i]
        norm_squared = difference.dot(difference)
        if norm_squared:
            # The difference is perpendicular to every target already matched.
            rotation -= 2 * difference * (difference.T * rotation) / norm_squared
    return rotation


def complete_two_axis_witness(witness, h, k) -> RationalCompletion:
    """Preserve the marked sign lines and return a square with exact Gram nI.

    h and k are the two original normalized large donors. The gap b−a must
    be positive and divisible by four. Unmarked corner entries may be rational.
    The common denominator is the least positive denominator for both returned
    matrices. Dimensions, donor maps, marked boundary and Gram are checked.
    """
    if not isinstance(witness, TwoAxisWitness):
        raise ValueError("expected a verified two-axis sign witness")
    row_donor = Matrix(_normalized_donor(h))
    column_donor = row_donor if k is h else Matrix(_normalized_donor(k))
    small, large = _integer(witness.added_index), row_donor.rows
    gap, order = large - small, large + small
    if small < 1 or gap <= 0 or gap % 4 or column_donor.rows != large:
        raise ValueError("expected equal large donor orders and a positive gap divisible by four")
    entries = _signs(witness.matrix)
    if entries.shape != (order, order):
        raise ValueError("the sign witness has the wrong dimensions")
    original = Matrix(entries)
    head = Matrix(_normalized_donor(entries[:small, :small]))
    b = original[:small, small:]
    c = original[small:, :small].T
    d = _omitted_rows(row_donor, witness.row_donors, b)
    e = _omitted_rows(column_donor, witness.column_donors, c)
    y = -original[small, small:].T
    v = -original[small:, small]
    if b * y != head * c[:, 0] or c * v != head.T * b[:, 0]:
        raise ValueError("the marked row or column fails its orthogonality equations")

    quaternion = Quaternion(*sum_of_four_squares(order)).product_matrix_left
    seed = kronecker_product(eye(gap // 4), quaternion)
    source = d[:, 0].row_join(-d * y)
    target = (-seed.T * e * v / order).row_join(seed.T * e[:, 0])
    residual = seed * _pair_isometry(source, target)
    corner = (e.T * residual * d - c.T * head.T * b) / large
    square = head.row_join(b).col_join(c.T.row_join(corner))
    if (square[:small + 1, :] != original[:small + 1, :]
            or square[:, :small + 1] != original[:, :small + 1]
            or residual.T * residual != order * eye(gap)
            or square.T * square != order * eye(order)):
        raise ArithmeticError("rational completion failed its boundary or Gram check")

    # The first reflection has an integral normal of norm² ≤ 4 n² d
    # after scaling by n, so its denominator q is at most 4 n² d. The
    # second normal scaled by q has norm² ≤ 4 q² n d. The corner divides
    # by b once more. This also covers a reflection skipped at zero.
    bound = 256 * large * order**7 * gap**4
    denominator = 1
    for matrix in (residual, square):
        for entry in matrix:
            denominator = lcm(denominator, int(entry.q))
    if denominator > bound:
        raise ArithmeticError("the common denominator exceeds the reflection bound")
    return RationalCompletion(ImmutableMatrix(residual), ImmutableMatrix(square), denominator, bound)
