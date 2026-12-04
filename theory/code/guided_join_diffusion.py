"""Exact deterministic Gram descent on the free corner of a two-axis join."""

from collections import defaultdict
from dataclasses import dataclass

from sympy import ImmutableMatrix, Interval, Matrix, Poly, Rational, S, Symbol, eye, zeros
from sympy.solvers.inequalities import solve_poly_inequality

from .two_axis_score_extension import TwoAxisWitness, _integer, _orthogonal_rows, _signs


@dataclass(frozen=True)
class GuidedJoinDrift:
    """Physical signed corners and the full squared row-Gram energy along the ray."""

    center: ImmutableMatrix
    direction: ImmutableMatrix
    signed_score_bins: tuple
    energy_coefficients: tuple
    step: Rational | None
    reason: str | None

    @property
    def endpoint(self):
        """The verified lower-energy corner, or None on a finite degeneracy."""
        if self.step is None:
            return None
        return self.center + self.step * self.direction

    def energy_at(self, step):
        """Evaluate the exact energy at the indicated rational ray parameter."""
        parameter = Rational(step)
        value = S.Zero
        for coefficient in reversed(self.energy_coefficients):
            value = value * parameter + coefficient
        return value


def _frobenius(first, second):
    return sum(first.multiply_elementwise(second))


def _energy_polynomial(a, b, c, center, direction):
    # The top native Gram defect vanishes. The off-diagonal mixed block
    # occurs twice. The lower block is quadratic in the ray parameter.
    order = a.rows + b.cols
    mixed = a * c + b * center.T
    mixed_direction = b * direction.T
    lower = c.T * c + center * center.T - order * eye(b.cols)
    cross = center * direction.T
    cross = cross + cross.T
    square = direction * direction.T
    return (
        2 * _frobenius(mixed, mixed) + _frobenius(lower, lower),
        4 * _frobenius(mixed, mixed_direction) + 2 * _frobenius(lower, cross),
        2 * _frobenius(mixed_direction, mixed_direction)
        + _frobenius(cross, cross) + 2 * _frobenius(lower, square),
        2 * _frobenius(cross, square),
        _frobenius(square, square),
    )


def _additive_center(b, c, z, w, y, v):
    side = b.cols - 1
    if side == 0:
        return Matrix([[-y[0]]])
    rows = (c.T * z).multiply_elementwise(v)
    columns = (b.T * w).multiply_elementwise(y)
    row_margins = [r + y[0] for r in rows[1:]]
    column_margins = [s + y[0] for s in columns[1:]]
    total = sum(row_margins)
    if total != sum(column_margins):
        raise ValueError("incompatible pivot margins")
    corner = zeros(b.cols)
    corner[0, :] = -y.T
    corner[:, 0] = -v
    for i, r in enumerate(row_margins, 1):
        for j, s in enumerate(column_margins, 1):
            corner[i, j] = v[i] * y[j] * Rational(side * (r + s) - total, side**2)
    return corner


def _projected_direction(a, b, c, z, w, y, v):
    groups = defaultdict(list)
    for i, score in enumerate(a * z):
        groups[int(w[i] * score)].append(i)
    bins = tuple((score, tuple(group)) for score, group in sorted(groups.items()))

    # Undo the row orientations to take each conditional row mean, then
    # apply them again. This is (I-Pi) B for the signed bin projection.
    residual = b.copy()
    for _, group in bins:
        mean = zeros(1, b.cols)
        for i in group:
            mean += w[i] * b[i, :]
        mean /= len(group)
        for i in group:
            residual[i, :] -= w[i] * mean
    k_star = c.T * a.T * residual / b.cols

    # In the signed gauge, P and Q remove the pinned position and the
    # constant direction on its complement. Double-center the free block.
    side = b.cols - 1
    direction = zeros(b.cols)
    if side:
        gauged = Matrix(side, side, lambda i, j: v[i + 1] * k_star[i + 1, j + 1] * y[j + 1])
        row_means = [sum(gauged.row(i)) / side for i in range(side)]
        column_means = [sum(gauged.col(j)) / side for j in range(side)]
        grand_mean = sum(row_means) / side
        for i in range(side):
            for j in range(side):
                entry = gauged[i, j] - row_means[i] - column_means[j] + grand_mean
                direction[i + 1, j + 1] = -v[i + 1] * y[j + 1] * entry
    return direction, bins


def _descending_step(coefficients, limit):
    """Find a rational step on the entire feasible ray, if a decrease exists."""
    first = next((k for k in range(1, 5) if coefficients[k]), None)
    if first is None:
        return None
    if coefficients[first] < 0:
        # After dividing the derivative by s**(first-1), this step bounds
        # its higher terms by half the magnitude of the first nonzero term.
        tail = sum(k * abs(coefficients[k]) for k in range(first + 1, 5))
        step = min(S.One, limit)
        if tail:
            step = min(step, -Rational(first, 2) * coefficients[first] / tail)
        return step

    # At small finite orders the initial slope need not have the asymptotic
    # sign. Check whether a later point on the legal ray still lowers energy.
    s = Symbol("s", real=True)
    quotient = Poly(sum(coefficients[k] * s**(k - 1) for k in range(1, 5)), s)
    for region in solve_poly_inequality(quotient, "<"):
        feasible = region.intersect(Interval.open(0, limit))
        if not isinstance(feasible, Interval):
            continue
        # A nonempty open interval contains a dyadic multiple of the bound.
        left, right = S.Zero, limit
        while True:
            middle = (left + right) / 2
            if middle <= feasible.inf:
                left = middle
            elif middle >= feasible.sup:
                right = middle
            else:
                return middle
    return None


def guided_join_drift(witness):
    """Evaluate the deterministic drift for the fixed boundary in a TwoAxisWitness.

    The returned b-by-b matrices are in the original sign coordinates. A
    positive step lowers the full energy ||XXᵀ−nI||² and the whole segment
    stays in the cube with both pivot lines fixed and globally perpendicular.
    A reason with no step identifies an obstruction for this center or ray.
    The calculation uses exact dense rational linear algebra.
    """
    if not isinstance(witness, TwoAxisWitness):
        raise ValueError("expected a two-axis sign witness")
    entries = _signs(witness.matrix)
    small = _integer(witness.added_index)
    if entries.ndim != 2 or entries.shape[0] != entries.shape[1] or not 0 < small < len(entries):
        raise ValueError("invalid square or added index")
    head = entries[:small, :small]
    rows = entries[:small, small:]
    columns = entries[small:, :small].T
    if not all(_orthogonal_rows(panel) for panel in (head, rows, columns)):
        raise ValueError("the source panels must have orthogonal sign rows")
    a, b, c = Matrix(head), Matrix(rows), Matrix(columns)
    z, w = c[:, 0], b[:, 0]
    y = -Matrix(entries[small, small:])
    v = -Matrix(entries[small:, small])
    if b * y != a * z or c * v != a.T * w:
        raise ValueError("the prescribed pivot lines fail their native equations")

    center = ImmutableMatrix(_additive_center(b, c, z, w, y, v))
    direction, bins = _projected_direction(a, b, c, z, w, y, v)
    direction = ImmutableMatrix(direction)
    coefficients = _energy_polynomial(a, b, c, center, direction)

    step = None
    if any(abs(value) > 1 for value in center):
        reason = "the additive margin center is outside the sign cube"
    elif direction.is_zero_matrix:
        reason = "the projected signed-bin direction vanishes"
    else:
        limit = min(((1 if slope > 0 else -1) - value) / slope
                    for value, slope in zip(center, direction) if slope)
        if not limit:
            reason = "a boundary cell blocks the positive ray at its start"
        else:
            step = _descending_step(coefficients, limit)
            reason = None if step is not None else "energy never drops below its initial value on the legal ray"
    return GuidedJoinDrift(center, direction, bins, coefficients, step, reason)
