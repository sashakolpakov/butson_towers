"""Exact convex tests for fourth-root tails on a prescribed two-panel frame."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import cached_property
from math import perm

from sympy import Matrix, Rational, eye, ones, zeros
from sympy.solvers.simplex import InfeasibleLPError, UnboundedLPError, _simplex

from .odd_pivot_completion import _sign_matrix
from .quaternary_fiber_selection import _word
from .quaternary_tail_candidates import _UNITS, _inner, _prefix_rows, conference_tail_coherence


_ROOTS = ((1, 0), (0, 1), (-1, 0), (0, -1))


@dataclass(frozen=True)
class TailLPResult:
    status: str
    reason: str
    tail: tuple[int, ...] | None = None


@dataclass(frozen=True)
class ConferenceLPResult:
    status: str
    reason: str
    lower_panel: tuple[tuple[int, ...], ...] | None = None
    failed_row: int | None = None


def _nullspace(matrix):
    basis = matrix.nullspace()
    return Matrix.hstack(*basis) if basis else zeros(matrix.cols, 0)


def _bland_maximum(matrix, bounds, objective):
    """Primal simplex from the slack basis, with Bland's finite pivot rule."""
    rows, cols = matrix.shape
    tableau = matrix.row_join(eye(rows)).row_join(bounds)
    reduced = objective.row_join(zeros(1, rows)).row_join(zeros(1, 1))
    basic = list(range(cols, cols + rows))
    while True:
        entering = next((j for j in range(cols + rows) if reduced[j] > 0), None)
        if entering is None:
            point = zeros(cols, 1)
            for i, j in enumerate(basic):
                if j < cols:
                    point[j] = tableau[i, -1]
            return point, -reduced[0, cols:cols + rows].T
        candidates = [(tableau[i, -1] / tableau[i, entering], basic[i], i)
                      for i in range(rows) if tableau[i, entering] > 0]
        if not candidates:
            raise ArithmeticError("unexpected unbounded norm-fitting dual")
        _, _, leaving = min(candidates)
        pivot = tableau[leaving, :] / tableau[leaving, entering]
        for i in range(rows):
            if i != leaving and tableau[i, entering]:
                tableau[i, :] -= tableau[i, entering] * pivot
        tableau[leaving, :] = pivot
        reduced -= reduced[entering] * pivot
        basic[leaving] = entering


def _box_fit(offset, directions):
    """Fit offset-directions*q in the unit box, or certify infeasibility."""
    if all(abs(v) <= 1 for v in offset):
        return zeros(directions.cols, 1)
    if not directions.cols:
        return None
    # Dual of min ||offset - directions*q||_infinity. Its signed weights
    # have l1 norm at most one, and the origin is feasible.
    k, n = directions.cols, directions.rows
    scores = directions.T.row_join(-directions.T)
    matrix = scores.col_join(-scores).col_join(ones(1, 2 * n))
    bounds = zeros(2 * k, 1).col_join(ones(1, 1))
    objective = offset.T.row_join(-offset.T)

    def certified(point, prices):
        weights = point[:n, :] - point[n:, :]
        fit = prices[:k, :] - prices[k:2*k, :]
        norm = max(abs(v) for v in offset - directions * fit)
        if (directions.T * weights == zeros(k, 1) and sum(abs(v) for v in weights) <= 1
                and offset.dot(weights) == norm):
            return True, fit if norm <= 1 else None
        return False, None

    try:
        _, point, prices = _simplex(matrix, bounds, -objective)
    except (InfeasibleLPError, UnboundedLPError):
        pass
    else:
        ok, fit = certified(Matrix(point), Matrix(prices))
        if ok:
            return fit
    point, prices = _bland_maximum(matrix, bounds, objective)
    ok, fit = certified(point, prices)
    if not ok:
        raise ArithmeticError("invalid exact box-fitting optimality certificate")
    return fit


def _phase_matrix(data):
    if hasattr(data, "tolist"):
        data = data.tolist()
    rows = tuple(_word(row) for row in data)
    if not rows or not rows[0] or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError("expected a nonempty rectangular exponent matrix")
    return Matrix(rows)


def _cartesian(exponents):
    return tuple(exponents.applyfunc(lambda e: _ROOTS[int(e)][axis]) for axis in (0, 1))


def _realified_conjugate(real, imag):
    return real.row_join(imag).col_join((-imag).row_join(real))


def _diamond_coordinates(matrix):
    split = matrix.rows // 2
    return (matrix[:split, :] + matrix[split:, :]).col_join(matrix[:split, :] - matrix[split:, :])


class QuaternaryTailLP:
    """Prepare orthogonal fourth-root panels A and B, both in exponents 0..3.

    A must be square. solve(head) tests one fourth-root head of length A.rows.
    A fractional feasible point excludes all root solutions only when
    unique_by_coherence is true.
    """

    def __init__(self, left, right):
        left, right = _phase_matrix(left), _phase_matrix(right)
        a, b = right.shape
        if left.shape != (a, a) or b < a:
            raise ValueError("expected panels of sizes a by a and a by b with b >= a")
        real, imag = _cartesian(right)
        self._head = _realified_conjugate(*_cartesian(left))
        self._tail = _realified_conjugate(real, imag)
        if self._head * self._head.T != a * eye(2*a) or self._tail * self._tail.T != b * eye(2*a):
            raise ValueError("the rows of each panel must be mutually orthogonal")
        gram_real = real.T * real + imag.T * imag
        gram_imag = real.T * imag - imag.T * real
        self.coherence_squared = int(max((gram_real[i, j]**2 + gram_imag[i, j]**2
                                          for i in range(b) for j in range(i)), default=0))
        self._a, self._b = a, b
        threshold = 2 * (b - Rational(a*a, b)) - 1
        self.unique_by_coherence = bool(threshold <= 0 or self.coherence_squared * threshold**2 < a*a)

        self.exact_by_rounding = bool((4 * (a+b) * (b-a))**2 * self.coherence_squared < (a*b)**2)

    @cached_property
    def _kernel(self):
        return _nullspace(self._tail)

    @cached_property
    def _directions(self):
        return _diamond_coordinates(self._kernel)

    def _target(self, head):
        head = _word(head)
        if len(head) != self._a:
            raise ValueError("the supplied head must have length a")
        real, imag = _cartesian(Matrix(head))
        return -self._head * real.col_join(imag)

    def _rounded_target(self, target):
        def nearest(scaled):
            exponents = []
            for real, imag in zip(scaled[:self._b], scaled[self._b:]):
                products = (real, imag, -real, -imag)
                exponents.append(products.index(max(products)))
            real = Matrix([_ROOTS[e][0] for e in exponents])
            imag = Matrix([_ROOTS[e][1] for e in exponents])
            return tuple(exponents), real.col_join(imag)

        # Scaling by b and a, respectively, leaves each nearest root unchanged.
        # Compare integers, breaking any ties in ascending exponent order.
        _, first = nearest(self._tail.T * target)
        residual = target - self._tail * first
        exponents, second = nearest(self._a * first + self._tail.T * residual)
        if self._tail * second == target:
            return TailLPResult("found", "verified_two_round_tail", exponents)
        if self.exact_by_rounding:
            return TailLPResult("excluded", "two_round_failure_under_coherence")
        return TailLPResult("unresolved", "two_round_failure_outside_coherence")

    def round_tail(self, head):
        """Try two integer rounds. A failed round outside the bound is inconclusive."""
        return self._rounded_target(self._target(head))

    def solve(self, head):
        """Use two rounds when certified, and the rational convex program otherwise."""
        target = self._target(head)
        if self.exact_by_rounding:
            return self._rounded_target(target)
        offset = self._tail.T * target / self._b
        fit = _box_fit(_diamond_coordinates(offset), self._directions)
        if fit is None:
            return TailLPResult("excluded", "infeasible_relaxation")
        point = offset - self._kernel * fit
        if self._tail * point != target or any(abs(x) > 1 for x in _diamond_coordinates(point)):
            raise ArithmeticError("invalid quaternary relaxation witness")
        coordinates = tuple(zip(point[:self._b], point[self._b:]))
        if all(cell in _ROOTS for cell in coordinates):
            return TailLPResult("found", "verified_tail", tuple(_ROOTS.index(cell) for cell in coordinates))
        if self.unique_by_coherence:
            return TailLPResult("excluded", "fractional_point_under_coherence")
        return TailLPResult("unresolved", "fractional_point_outside_coherence")


def complete_conference_tail_lp(conference, real_tail):
    """Decide completion of [C+iI | B] when coherence forces singleton pivots.

    C is a literal symmetric conference matrix, B has literal sign entries.
    The returned lower panel is the real symmetric conference block. If only
    the conference recovery bound holds, a rejection excludes that model
    alone (status excluded_conference).
    """
    cert = conference_tail_coherence(real_tail)
    tail = _sign_matrix(real_tail)
    conf = Matrix(conference)
    a, b = tail.shape
    if (conf.shape != (a, a) or conf != conf.T or any(conf.diagonal())
            or any(conf[i, j] not in (-1, 1) for i in range(a) for j in range(i))
            or conf * conf != (a-1) * eye(a)):
        raise ValueError("expected a symmetric real conference matrix of order a")
    error_budget = Rational((a+b-1)*(b-a), b)
    if cert.coherence and cert.coherence * (error_budget-1) >= a:
        return ConferenceLPResult("unresolved", "conference_recovery_bound_not_met")
    rejected = "excluded" if cert.forces_singleton else "excluded_conference"

    fixed = -tail.T * conf * tail / b
    fast = 2 * cert.coherence * error_budget < a
    kernel = None if fast else _nullspace(tail)
    panel = zeros(b, b)
    for i in range(b):
        if fast:
            target = -conf * tail[:, i]
            first = fixed[:, i].applyfunc(lambda x: 1 if x >= 0 else -1)
            first[i] = 0
            updated = a * first + tail.T * (target - tail * first)
            point = updated.applyfunc(lambda x: 1 if x >= 0 else -1)
            point[i] = 0
            if tail * point != target:
                return ConferenceLPResult(rejected, "two_round_conference_failure", failed_row=i)
            panel[:, i] = point
            continue
        offset, directions = fixed[:, i], kernel
        pivot = next((j for j in range(kernel.cols) if kernel[i, j]), None)
        if pivot is not None:
            correcting = kernel[:, pivot] / kernel[i, pivot]
            offset -= correcting * offset[i]
            columns = [j for j in range(kernel.cols) if j != pivot]
            directions = kernel[:, columns] - correcting * kernel[i, columns]
        elif offset[i]:
            return ConferenceLPResult(rejected, "inconsistent_diagonal", failed_row=i)
        fit = _box_fit(offset, directions)
        if fit is None:
            return ConferenceLPResult(rejected, "infeasible_relaxation", failed_row=i)
        point = offset - directions * fit
        if point[i] or tail * point != -conf * tail[:, i] or any(abs(v) > 1 for v in point):
            raise ArithmeticError("invalid conference relaxation witness")
        if any(point[j] not in (-1, 1) for j in range(b) if j != i):
            return ConferenceLPResult(rejected, "fractional_point_under_coherence", failed_row=i)
        panel[:, i] = point
    whole = conf.row_join(tail).col_join(tail.T.row_join(panel))
    if whole != whole.T or whole * whole.T != (a+b-1) * eye(a+b):
        return ConferenceLPResult(rejected, "failed_conference_gram")
    return ConferenceLPResult("complete", "verified_conference",
                              tuple(tuple(map(int, row)) for row in panel.tolist()))


@dataclass(frozen=True)
class DonorMatch:
    successful_assignments: int
    total_assignments: int
    row_and_phase: tuple[tuple[int, int], ...] | None

    @property
    def probability(self):
        return Fraction(self.successful_assignments, self.total_assignments)


def _signature(values, phase=0):
    rotated = (value * _UNITS[phase] for value in values)
    return tuple((int(value.x), int(value.y)) for value in rotated)


def match_quaternary_donor_rows(left, donor, proposed_rows, *, allowed_phases=(0, 2),
                                counts_only=False, rng=None):
    """Match and rephase distinct donor rows against all proposed rows at once.

    All words and allowed phases use exponents 0..3. The phases can be one
    fixed phase, two opposite phases, or all four. left and donor must each
    have mutually orthogonal rows. proposed_rows must be mutually orthogonal
    words of their combined width. With a supplied random.Random instance
    the witness is uniform over all successful labeled assignments; otherwise
    it is deterministic. counts_only skips witness construction.
    """
    left, head_width = _prefix_rows(left, None)
    donor, tail_width = _prefix_rows(donor, None)
    if not left or not donor or not head_width or not tail_width or len(donor) < len(left):
        raise ValueError("expected nonempty panels and at least one donor row per native row")
    proposed, _ = _prefix_rows(proposed_rows, head_width + tail_width)
    phases = tuple(sorted(set(_word(allowed_phases))))
    if not phases:
        raise ValueError("expected a nonempty phase alphabet")
    shift = phases[0]
    group = tuple((p-shift) % 4 for p in phases)
    if any((p+q) % 4 not in group for p in group for q in group):
        raise ValueError("allowed phases must be a coset: one phase, two opposite phases, or all four")

    heads = [word[:head_width] for word in proposed]
    tails = [word[head_width:] for word in proposed]
    targets = [tuple(-_inner(row, head) for head in heads) for row in left]
    scores = [tuple(_inner(row, tail) for tail in tails) for row in donor]
    demand, supply = defaultdict(list), defaultdict(list)
    for i, target in enumerate(targets):
        key = min(_signature(target, phase) for phase in group)
        demand[key].append(i)
    for j, score in enumerate(scores):
        key = min(_signature(score, phase) for phase in phases)
        supply[key].append(j)

    total = perm(len(donor), len(left)) * len(phases)**len(left)
    successful = 1
    for key, indices in demand.items():
        successful *= perm(len(supply[key]), len(indices))
        if not any(x or y for x, y in key):
            successful *= len(phases)**len(indices)
    if not successful or counts_only:
        return DonorMatch(successful, total, None)

    witness = [None] * len(left)
    for key, indices in demand.items():
        labels = supply[key][:len(indices)] if rng is None else rng.sample(supply[key], len(indices))
        for i, j in zip(indices, labels):
            target = _signature(targets[i])
            possible = [p for p in phases if _signature(scores[j], p) == target]
            phase = possible[0] if rng is None else rng.choice(possible)
            witness[i] = (j, phase)
    return DonorMatch(successful, total, tuple(witness))
