"""Exact sign-window replay for the join [A B; Cᵀ Z] of two Hadamard orders."""

from dataclasses import dataclass, replace
from functools import cached_property
from math import isqrt
from numbers import Rational as RationalNumber
from operator import index

from sympy import ImmutableMatrix, Matrix, Rational, eye, zeros
from sympy.solvers.simplex import InfeasibleLPError, UnboundedLPError, _simplex

from .odd_pivot_completion import _sign_matrix


@dataclass(frozen=True)
class WeightedPanelCertificate:
    lower: Rational
    upper: Rational
    max_weight: Rational
    coherence: int
    reason: str | None

    @property
    def accepted(self):
        return self.reason is None


@dataclass(frozen=True)
class RowOptimum:
    coefficients: ImmutableMatrix
    dual: ImmutableMatrix
    objective: Rational


@dataclass(frozen=True)
class WindowResult:
    rows: tuple[int, ...]
    columns: tuple[int, ...]
    status: str
    excludes_all_completions: bool = False
    signs: ImmutableMatrix | None = None
    residual: ImmutableMatrix | None = None
    completion: ImmutableMatrix | None = None
    failure_cell: tuple[int, int] | None = None
    weighted_certificate: WeightedPanelCertificate | None = None
    row_witness: RowOptimum | None = None


def _window_labels(tail, requested, *, require_span=True):
    if requested is None:
        return tuple(tail.rref()[1])
    try:
        labels = tuple(index(i) for i in requested)
    except TypeError as error:
        raise ValueError("window labels must be integer indices") from error
    if len(set(labels)) != len(labels) or any(i < 0 or i >= tail.cols for i in labels):
        raise ValueError("window labels must be distinct and in range")
    if require_span and tail[:, list(labels)].rank() != tail.rows:
        raise ValueError("the selected tail columns must span the residual space")
    return labels


def _sources(a, b, c, d, e):
    a, b, c, d, e = map(_sign_matrix, (a, b, c, d, e))
    small, large = b.shape
    gap = large - small
    if (not small or gap < 0 or a.shape != (small, small) or c.shape != b.shape
            or d.shape != (gap, large) or e.shape != d.shape):
        raise ValueError("incompatible dimensions for the three physical Hadamard sources")
    for source in (a, b.col_join(d), c.col_join(e)):
        if source * source.T != source.rows * eye(source.rows):
            raise ValueError("A, [B;D] and [C;E] must each be a real Hadamard matrix")
    return a, b, c, d, e


@dataclass(frozen=True)
class AbsoluteSumAxis:
    """Excess on each physical line, with a finite upper bound when available."""

    excesses: tuple[int, ...]
    max_disagreements: int | None
    max_excess: int | None
    coherence: int | None

    @property
    def first_bad_line(self):
        return next((i for i, value in enumerate(self.excesses)
                     if value < 0 or (self.max_excess is not None and value > self.max_excess)), None)


@dataclass(frozen=True)
class AbsoluteSumScreen:
    rows: AbsoluteSumAxis
    columns: AbsoluteSumAxis

    @property
    def excludes_all_completions(self):
        return self.rows.first_bad_line is not None or self.columns.first_bad_line is not None


def _absolute_sum_axis(tail, order, excesses):
    gap, large = tail.shape
    if order * gap**2 < large**2:
        return AbsoluteSumAxis(tuple(excesses), 0, 0, None)

    products = tail.T * tail
    mu = max(abs(int(products[i, j])) for i in range(large) for j in range(i))
    nd = order * gap
    denominator = large**2 - nd * mu
    if denominator <= 0:
        return AbsoluteSumAxis(tuple(excesses), None, None, mu)
    limit = min(large, nd * (gap - mu) // denominator)
    upper = 0  # no discrepancies is always among the counts to test
    for count in range(1, limit + 1):
        energy = nd * (gap + (count - 1) * mu)
        upper = max(upper, isqrt(4 * count * energy) - 2 * large * count)
    return AbsoluteSumAxis(tuple(excesses), limit, upper, mu)


def screen_join_absolute_sums(a, b, c, d, e):
    """Test both axes of a validated join before solving for its corner.

    The recorded integer for each line is the absolute sum of CᵀAᵀB on
    that line minus a², where a is the smaller order. A negative excess
    always excludes a completion. At d√n<b every excess must be zero.
    If a row differs from the nearest signs of the baseline at s>0
    positions, then s b²≤nd[d+(s−1)μ]. When b²>ndμ this
    bounds s and hence the excess by maximizing the integer part of
    2√(s nd[d+(s−1)μ])−2bs over those counts and zero. Transposition
    uses E for the column coherence. No upper bound is used when b²≤ndμ.
    Passing is inconclusive. Line indices refer to the physical corner.
    """
    a, b, c, d, e = _sources(a, b, c, d, e)
    small, large = b.shape
    row_excess = [-small**2] * large
    column_excess = [-small**2] * large
    numerators = c.T * a.T * b
    for i in range(large):
        for j, value in enumerate(numerators.row(i)):
            magnitude = abs(int(value))
            row_excess[i] += magnitude
            column_excess[j] += magnitude
    rows = _absolute_sum_axis(d, small + large, row_excess)
    columns = (replace(rows, excesses=tuple(column_excess)) if d == e
               else _absolute_sum_axis(e, small + large, column_excess))
    return AbsoluteSumScreen(rows, columns)


def complete_join_from_window(a, b, c, d, e, *, rows=None, columns=None, signs=None):
    """Determine the residual matrix from forced or supplied corner signs.

    A, [B;D] and [C;E] must be square real Hadamard matrices, with B and C
    having as many rows as A. Indices refer to rows and columns of the corner
    in their original, zero-based order. Each axis defaults to a fixed basis
    of its omitted rows' column space. Extra measurements may be supplied
    by naming spanning lists and giving their rectangular sign array.

    If d*sqrt(n)<b (here d and b are the omitted count and larger order),
    each selected interval allows at most one sign. The same interval tests
    run at every order. Ambiguity without measurements returns
    'measurements_required'. A failure with excludes_all_completions=False
    rejects only the supplied measurements, or asks for measurements.
    A 'nonsign_corner' result supplies a sentinel cell and the unique
    compatible scaled-orthogonal residual matrix. Only 'complete' returns a
    full integer Hadamard matrix. No sign patterns are enumerated.
    """
    a, b, c, d, e = _sources(a, b, c, d, e)
    rows, columns = _window_labels(e, rows), _window_labels(d, columns)
    return _complete_window(a, b, c, d, e, rows, columns, signs)


def _complete_window(a, b, c, d, e, rows, columns, signs):
    large, gap, n = b.cols, d.rows, b.rows + b.cols
    i, j = list(rows), list(columns)
    observed = _sign_matrix(signs) if signs is not None else None
    if observed is not None and observed.shape != (len(i), len(j)):
        raise ValueError("the supplied signs must have the selected window shape")

    left, right = e[:, i].T, d[:, j]
    fixed = c[:, i].T * a.T * b[:, j]
    inferred = Matrix.zeros(len(i), len(j))
    all_forced = True
    bad_observation = None
    for x, label_i in enumerate(i):
        for y, label_j in enumerate(j):
            # |e_iᵀ W d_j| ≤ gap sqrt(n). Compare their squares over the integers.
            possible = [v for v in (-1, 1) if (large * v + fixed[x, y]) ** 2 <= n * gap**2]
            if not possible:
                return WindowResult(rows, columns, "empty_interval", True,
                                    failure_cell=(label_i, label_j))
            if len(possible) == 1:
                inferred[x, y] = possible[0]
            else:
                all_forced = False
            if observed is not None and observed[x, y] not in possible and bad_observation is None:
                bad_observation = (label_i, label_j)
    if bad_observation is not None:
        return WindowResult(rows, columns, "measurement_out_of_range",
                            signs=ImmutableMatrix(observed), failure_cell=bad_observation)
    if observed is None and not all_forced:
        return WindowResult(rows, columns, "measurements_required")

    values = ImmutableMatrix(inferred if observed is None else observed)
    target = large * values + fixed
    pi, pj = list(left.T.rref()[1]), list(right.rref()[1])
    w = ImmutableMatrix(left[pi, :].inv() * target[pi, pj] * right[:, pj].inv())
    reconstructed = left * w * right
    for x, label_i in enumerate(i):
        for y, label_j in enumerate(j):
            if reconstructed[x, y] != target[x, y]:
                return WindowResult(rows, columns, "inconsistent_window", all_forced, values,
                                    failure_cell=(label_i, label_j))
    if w.T * w != n * eye(gap):
        return WindowResult(rows, columns, "wrong_residual_gram", all_forced, values)

    corner = (e.T * w * d - c.T * a.T * b) / large
    for x in range(large):
        for y in range(large):
            if corner[x, y] not in (-1, 1):
                return WindowResult(rows, columns, "nonsign_corner", all_forced, values, w,
                                    failure_cell=(x, y))
    full = a.row_join(b).col_join(c.T.row_join(corner))
    if full * full.T != n * eye(n):
        raise ArithmeticError("recovered sign completion failed its exact Hadamard Gram check")
    return WindowResult(rows, columns, "complete", signs=values, residual=w,
                        completion=ImmutableMatrix(full))


def _positive_rationals(values):
    try:
        values = tuple(values)
    except TypeError as error:
        raise ValueError("expected a sequence of positive rational numbers") from error
    if any(isinstance(x, bool) or not isinstance(x, RationalNumber) or x <= 0 for x in values):
        raise ValueError("weights and spectral bounds must be positive exact rational numbers")
    return tuple(Rational(x) for x in values)


def _is_positive_semidefinite(matrix):
    """Check a symmetric rational matrix by rational Schur complements."""
    while matrix.rows:
        pivot = matrix[0, 0]
        column = matrix[1:, 0]
        if pivot < 0 or (not pivot and any(column)):
            return False
        matrix = matrix[1:, 1:]
        if pivot and any(column):
            matrix -= column * column.T / pivot
    return True


def certify_weighted_panel(panel, weights, donor_order, *, gram_bounds=None):
    """Check the finite weighted ℓ₁ bound for selected omitted-column vectors.

    Columns of panel are the selected sign vectors of length d. With bounds
    L,U, accepted weights q satisfy LI ≤ G ≤ UI and
    4 μ U n d < (L − d max(q)) b², where n=2b−d. Only the selected
    columns enter the coherence μ. The default L=16d, U=32d uses the
    normalization in the sign-window proof. Other positive rational bounds
    accommodate rescaled weights. An unsuccessful bound is inconclusive.
    """
    panel = _sign_matrix(panel)
    gap, count = panel.shape
    try:
        large = index(donor_order)
    except TypeError as error:
        raise ValueError("the donor order must be a positive integer") from error
    if not 0 < gap < large or not 0 < count <= large:
        raise ValueError("expected a nonempty panel at a positive missing dimension")
    weights = _positive_rationals(weights)
    if len(weights) != count:
        raise ValueError("one weight is required per selected column")
    bounds = _positive_rationals(gram_bounds if gram_bounds is not None else (16 * gap, 32 * gap))
    if len(bounds) != 2 or bounds[0] > bounds[1]:
        raise ValueError("expected ordered lower and upper spectral bounds")
    lower, upper = bounds
    gram = Matrix(gap, count, lambda i, j: panel[i, j] * weights[j]) * panel.T
    products = panel.T * panel
    off_diagonal = (abs(int(products[i, j])) for i in range(count) for j in range(i))
    coherence = max(1, max(off_diagonal, default=0))
    largest = max(weights)
    reason = None
    if not _is_positive_semidefinite(gram - lower * eye(gap)):
        reason = "lower_gram_bound"
    elif not _is_positive_semidefinite(upper * eye(gap) - gram):
        reason = "upper_gram_bound"
    elif 4 * coherence * upper * (2 * large - gap) * gap >= (lower - gap * largest) * large**2:
        reason = "error_weight_bound"
    return WeightedPanelCertificate(lower, upper, largest, coherence, reason)


class _WeightedRowDecoder:
    """The window fixes the same constraints and interpolation basis for each row."""

    def __init__(self, panel, weights):
        self.panel, self.weights = panel, weights
        self.pivots = list(panel.rref()[1])
        self.inverse = panel[:, self.pivots].T.inv()

    @cached_property
    def constraints(self):
        # Maximize target·y with panel*y=0 and |y_j|≤q_j. Represent
        # y=y⁺−y⁻, y⁺+y⁻≤q. The origin is feasible and the objective bounded.
        gap, count = self.panel.shape
        equations = self.panel.row_join(-self.panel)
        caps = eye(count).row_join(eye(count))
        inequalities = equations.col_join(-equations).col_join(caps)
        bounds = zeros(2 * gap, 1).col_join(Matrix(self.weights))
        return inequalities, bounds

    def solve(self, target):
        """Minimize Σ q_j |target_j−(panelᵀx)_j| with a checked dual witness."""
        gap, count = self.panel.shape
        direct = self.inverse * target[self.pivots, :]
        if self.panel.T * direct == target:
            return RowOptimum(ImmutableMatrix(direct), ImmutableMatrix.zeros(count, 1), Rational(0))
        objective = (-target.T).row_join(target.T)
        try:
            _, point, multipliers = _simplex(*self.constraints, objective)
        except (InfeasibleLPError, UnboundedLPError) as error:
            raise ArithmeticError("the exact solver failed on a feasible bounded row LP") from error
        dual = Matrix(point[:count]) - Matrix(point[count:])
        row = Matrix(multipliers[:gap]) - Matrix(multipliers[gap:2 * gap])
        value = sum(q * abs(v) for q, v in zip(self.weights, target - self.panel.T * row))
        if (self.panel * dual != zeros(gap, 1) or any(abs(y) > q for y, q in zip(dual, self.weights))
                or value != target.dot(dual)):
            raise ArithmeticError("the row LP failed its exact primal-dual optimality check")
        return RowOptimum(ImmutableMatrix(row), ImmutableMatrix(dual), value)


def complete_weighted_join(a, b, c, d, e, *, columns, weights, rows=None, gram_bounds=None):
    """Decode a fixed weighted sign window; the caller chooses its columns.

    A rejected weight certificate makes no assertion about the join. After
    certification, the LP forces every selected sign on any complete
    solution, so a verified decoding failure excludes the prescribed join.
    A solver error raises ArithmeticError and never excludes a completion.
    Rational simplex can have exponential worst-case running time.
    """
    a, b, c, d, e = _sources(a, b, c, d, e)
    rows = _window_labels(e, rows)
    columns = _window_labels(d, columns, require_span=False)
    panel = d[:, list(columns)]
    weights = _positive_rationals(weights)
    cert = certify_weighted_panel(panel, weights, b.cols, gram_bounds=gram_bounds)
    if not cert.accepted:
        return WindowResult(rows, columns, "weight_certificate_rejected", weighted_certificate=cert)
    decoder = _WeightedRowDecoder(panel, weights)
    base = -c[:, list(rows)].T * a.T * b[:, list(columns)] / b.cols
    signed = zeros(len(rows), len(columns))
    for i, label in enumerate(rows):
        offset = base.row(i).T
        nearest = offset.applyfunc(lambda x: 1 if x >= 0 else -1)
        optimum = decoder.solve(nearest - offset)
        values = offset + panel.T * optimum.coefficients
        for j, value in enumerate(values):
            if value not in (-1, 1):
                return WindowResult(rows, columns, "nonsign_window_optimum", True,
                                    failure_cell=(label, columns[j]), weighted_certificate=cert,
                                    row_witness=optimum)
            signed[i, j] = value
    result = _complete_window(a, b, c, d, e, rows, columns, signed)
    return replace(result, excludes_all_completions=result.status != "complete",
                   weighted_certificate=cert)
