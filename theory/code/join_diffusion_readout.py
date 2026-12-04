"""Exact sign readout of a real orthogonal completion of a prescribed join."""

from dataclasses import dataclass

from sympy import ImmutableMatrix, Matrix, Rational, eye

from .sign_window_join import _sources


@dataclass(frozen=True)
class OrientationReadout:
    status: str
    rounded_corner: ImmutableMatrix
    completion: ImmutableMatrix | None = None
    excludes_all_completions: bool = False


def _radical_sign(offset, coefficient, square):
    """Sign of offset + coefficient*sqrt(square), choosing +1 at zero."""
    if coefficient == 0:
        return 1 if offset >= 0 else -1
    if coefficient > 0:
        return 1 if offset >= 0 or coefficient**2 * square >= offset**2 else -1
    return 1 if offset >= 0 and offset**2 >= coefficient**2 * square else -1


def decode_join_orientation(a, b, c, d, e, orientation=None):
    """Round a residual orientation and, when needed, correct its signs once.

    The orientation is given up to positive scale by a rational matrix V
    with VᵀV=qI, q>0. The scaled residual is W=V sqrt(n/q). The default is
    the identity orientation. A failed verification excludes the exterior
    only when the interval or coherence bound certifies guaranteed recovery.
    """
    a, b, c, d, e = _sources(a, b, c, d, e)
    small, large = b.shape
    gap, order = large - small, large + small
    basis = eye(gap) if orientation is None else Matrix(orientation)
    if basis.shape != (gap, gap) or any(v.is_Rational is not True for v in basis):
        raise ValueError("expected a rational square residual orientation of the missing dimension")
    gram = basis.T * basis
    scale = gram[0, 0] if gap else 1
    if scale <= 0 or gram != scale * eye(gap):
        raise ValueError("the orientation must have a positive scalar Gram matrix")
    base = -c.T * a.T * b
    residual = e.T * basis * d
    square = Rational(order) / scale
    rounded = ImmutableMatrix(large, large, lambda i, j: _radical_sign(base[i, j], residual[i, j], square))

    def verified(corner):
        result = a.row_join(b).col_join(c.T.row_join(corner))
        if result * result.T == order * eye(order):
            return ImmutableMatrix(result)
        return None

    complete = verified(rounded)
    if complete is not None:
        return OrientationReadout("rounded", rounded, complete)
    if 4 * gap**2 * order < large**2:
        return OrientationReadout("excluded", rounded, excludes_all_completions=True)

    products = d.T * d
    corrected = (base + rounded * (products - gap * eye(large))).applyfunc(lambda v: 1 if v >= 0 else -1)
    complete = verified(corrected)
    if complete is not None:
        return OrientationReadout("corrected", rounded, complete)

    coherence = max((abs(products[i, j]) for i in range(large) for j in range(i)), default=0)
    max_errors = min(large, 4 * order * gap // large)
    # Restrict the tail Gram to the incorrectly rounded cells of one row.
    denominator = large**2 - 4 * order * gap * coherence
    if denominator > 0:
        max_errors = min(max_errors, 4 * order * gap * (gap - coherence) // denominator)
    if 2 * max_errors * coherence < large - gap:
        return OrientationReadout("excluded", rounded, excludes_all_completions=True)
    return OrientationReadout("inconclusive", rounded)
