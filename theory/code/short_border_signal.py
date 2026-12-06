"""Square binary signal designs obtained by bordering a real Hadamard donor.

The noise model for the variance factor is additive, mean zero and white. The
factor is the average of the recovered channel variances divided by sigma²/n.
The border acceptance checks and variance factor use integer or rational arithmetic.
The fixed-readout Gaussian comparison is evaluated in double precision.
"""

from dataclasses import dataclass
from fractions import Fraction
from operator import index

import numpy as np
from sympy import Matrix, Rational, eye
from sympy.matrices.exceptions import NonInvertibleMatrixError


def _signs(values, name):
    values = np.asarray(values)
    if (values.ndim != 2 or not np.issubdtype(values.dtype, np.number)
            or np.iscomplexobj(values) or not np.all((values == 1) | (values == -1))):
        raise ValueError(f"{name} must be a matrix of real signs")
    return values.astype(np.int8, copy=True)


def _donor(hadamard, trust_donor_gram):
    donor = _signs(hadamard, "donor")
    h, width = donor.shape
    if not h or h != width:
        raise ValueError("the Hadamard donor must be nonempty and square")
    if not trust_donor_gram:
        words = []
        for row in donor:
            word = int.from_bytes(np.packbits(row < 0).tobytes(), "big")
            if any(2 * (word ^ prev).bit_count() != h for prev in words):
                raise ValueError("the supplied donor fails its exact Hadamard Gram check")
            words.append(word)
    donor.setflags(write=False)
    return donor


def _right_numerator(donor, right):
    # H^T B, accumulated in integers without an int64 copy of the square donor.
    return np.einsum("ij,ik->jk", donor, right, dtype=np.int64)


def _off_diagonal_squared(matrix):
    return sum(int(x)**2 for i, row in enumerate(matrix) for j, x in enumerate(row) if i != j)


def _passes_schur_bound(numerator, h):
    """Use diagonal dominance in operator norm to ensure sigma_min(K) >= sqrt(h/48).

    For N=hK we require min|N_ii| >= sqrt(sum_{i!=j} N_ij²) + sqrt(h³/48).
    Squaring twice, with a sign check between the two operations, is exact.
    """
    minimum = min(abs(int(x)) for x in numerator.diagonal())
    off = _off_diagonal_squared(numerator)
    delta = 48 * (minimum**2 - off) - h**3
    return delta >= 0 and delta**2 >= 192 * off * h**3


class ShortBorderDesign:
    """Donor and three sign blocks, an exact variance factor, and a block decoder."""

    @classmethod
    def from_blocks(cls, hadamard, right, bottom, corner, *, trust_donor_gram=False):
        """Assess any nonsingular sign border, independently of the sampling checks.

        trust_donor_gram=True assumes H H^T = h I was certified elsewhere.
        All entries, block dimensions, Schur invertibility and variance are checked.
        """
        donor = _donor(hadamard, trust_donor_gram)
        right = _signs(right, "right border")
        bottom = _signs(bottom, "bottom border")
        corner = _signs(corner, "corner")
        h, gap = right.shape
        if not gap or h != len(donor) or bottom.shape != (gap, h) or corner.shape != (gap, gap):
            raise ValueError("border dimensions must be h by d, d by h, and d by d, with d positive")
        return cls._checked_blocks(donor, right, bottom, corner, _right_numerator(donor, right))

    def __init__(self):
        raise TypeError("use build_short_border() or ShortBorderDesign.from_blocks()")

    @classmethod
    def _checked_blocks(cls, donor, right, bottom, corner, right_numerator):
        self = cls.__new__(cls)
        self.donor = donor
        self.right = right
        self.bottom = bottom
        self.corner = corner
        for block in (right, bottom, corner):
            block.setflags(write=False)
        h, gap = right.shape
        self.order = h + gap
        f_numerator = bottom @ right_numerator
        k_numerator = h * corner.astype(np.int64) - f_numerator
        self._right_factor = right_numerator / h
        self._schur = k_numerator / h
        try:
            small_inverse = Matrix(k_numerator.tolist()).inv()
        except NonInvertibleMatrixError as exc:
            raise ValueError("the supplied border has a singular Schur complement") from exc

        # N = h(D - C H^{-1} B). The trace expression below equals ||M^{-1}||_F^2.
        gram_right = np.einsum("ij,ik->jk", right, right, dtype=np.int64)
        gram_bottom = np.einsum("ij,kj->ik", bottom, bottom, dtype=np.int64)
        left_weight = h * eye(gap) + Matrix(gram_right.tolist())
        right_weight = h * eye(gap) + Matrix(gram_bottom.tolist())
        cross = (Matrix(f_numerator.tolist()) * small_inverse).trace()
        squared = (small_inverse.T * left_weight * small_inverse * right_weight).trace()
        value = 1 + Rational(2, h) * cross + squared
        self.relative_mean_variance = Fraction(int(value.p), int(value.q))
        return self

    def _vector(self, values):
        array = np.asarray(values, dtype=np.float64)
        if array.ndim not in (1, 2) or len(array) != self.order:
            raise ValueError("supply one signal column or a matrix of columns of the design order")
        return array

    def forward(self, signal):
        """Apply the square sign matrix to one signal or multiple column signals."""
        signal = self._vector(signal)
        h = len(self.donor)
        upper = np.einsum("ij,j...->i...", self.donor, signal[:h]) + self.right @ signal[h:]
        lower = self.bottom @ signal[:h] + self.corner @ signal[h:]
        return np.concatenate((upper, lower))

    def solve(self, measurements):
        """Recover signals from all measurements by solving the d-dimensional Schur system."""
        measurements = self._vector(measurements)
        h = len(self.donor)
        base = np.einsum("ij,i...->j...", self.donor, measurements[:h]) / h
        tail = np.linalg.solve(self._schur, measurements[h:] - self.bottom @ base)
        return np.concatenate((base - self._right_factor @ tail, tail))

    def randomized_scan(self, *, seed=None):
        """Draw a fresh signed permutation for one acquisition; a seed replays the draw."""
        return RandomizedShortBorderScan(self, seed=seed)


class RandomizedShortBorderScan:
    """A square sign scan with one key for the physical masks and their inverse."""

    def __init__(self, design, *, seed=None):
        self.design = design
        rng = np.random.default_rng(seed)
        self.permutation = rng.permutation(design.order)
        self.signs = rng.choice([-1, 1], design.order).astype(np.int8)
        self.permutation.setflags(write=False)
        self.signs.setflags(write=False)

    def mask(self, row):
        """Return a physical sign mask in the original signal-coordinate order."""
        row = index(row)
        h = len(self.design.donor)
        if not 0 <= row < self.design.order:
            raise IndexError("mask row is outside the design")
        if row < h:
            data = np.concatenate((self.design.donor[row], self.design.right[row]))
        else:
            data = np.concatenate((self.design.bottom[row - h], self.design.corner[row - h]))
        result = np.empty_like(data)
        result[self.permutation] = self.signs * data
        return result

    def encode(self, signal):
        """Apply the physical masks to a signal or to columns under this same key."""
        signal = self.design._vector(signal)
        signs = self.signs if signal.ndim == 1 else self.signs[:, None]
        return self.design.forward(signs * signal[self.permutation])

    def decode(self, measurements):
        """Apply the ordinary inverse and return signals in the original coordinates.

        The single-signal Gaussian comparison averages over a fresh acquisition
        key and uses the returned signal alone.
        """
        estimate = self.design.solve(measurements)
        signs = self.signs if estimate.ndim == 1 else self.signs[:, None]
        result = np.empty_like(estimate)
        result[self.permutation] = signs * estimate
        return result


def _draw_retained_pair(donor, rng, max_draws):
    h = len(donor)
    for _ in range(max_draws):
        column = 2 * rng.integers(0, 2, h, dtype=np.int8) - 1
        score = _right_numerator(donor, column[:, None])[:, 0]
        if 12 * int(np.abs(score).sum())**2 < h**3:
            continue
        signs = np.sign(score).astype(np.int8)
        ties = signs == 0
        signs[ties] = 2 * rng.integers(0, 2, int(ties.sum()), dtype=np.int8) - 1
        return column, signs, score
    return None


def build_short_border(hadamard, gap, *, seed=0, max_borders=64, max_draws_per_pair=32,
                       trust_donor_gram=False):
    """Sample a theorem-checked square sign design with a finite retry budget.

    Pass trust_donor_gram=True only for a previously certified sign donor.
    Each of at most max_borders proposals draws up to max_draws_per_pair
    candidates per pair. Exhaustion raises RuntimeError and makes no existence claim.
    """
    donor = _donor(hadamard, trust_donor_gram)
    h = len(donor)
    gap, max_borders, max_draws_per_pair = map(index, (gap, max_borders, max_draws_per_pair))
    if min(gap, max_borders, max_draws_per_pair) < 1:
        raise ValueError("gap and both retry limits must be positive")
    rng = np.random.default_rng(seed)
    for _ in range(max_borders):
        pairs = [_draw_retained_pair(donor, rng, max_draws_per_pair) for _ in range(gap)]
        if any(pair is None for pair in pairs):
            continue
        columns, signs, scores = zip(*pairs)
        right, bottom = np.column_stack(columns), np.stack(signs)
        right_numerator = np.column_stack(scores)
        right_gram = np.einsum("ij,ik->jk", right, right, dtype=np.int64)
        bottom_gram = np.einsum("ij,kj->ik", bottom, bottom, dtype=np.int64)
        f_numerator = bottom @ right_numerator
        if (_off_diagonal_squared(right_gram) > h**2
                or _off_diagonal_squared(bottom_gram) > h**2
                or 192 * _off_diagonal_squared(f_numerator) > h**3):
            continue
        # The theorem permits every sign corner. Use the nearest sign off the
        # diagonal and -1 on the diagonal to strengthen the finite Schur bound.
        corner = np.where(f_numerator >= 0, 1, -1).astype(np.int8)
        np.fill_diagonal(corner, -1)
        if _passes_schur_bound(h * corner.astype(np.int64) - f_numerator, h):
            return ShortBorderDesign._checked_blocks(donor, right, bottom, corner, right_numerator)
    raise RuntimeError(f"no certified border in {max_borders} proposals for h={h}, d={gap}")


@dataclass(frozen=True)
class FixedReadoutAssignment:
    """Column assignment and numerical Gaussian comparison for one subspace."""

    permutation: np.ndarray
    signs: np.ndarray
    trace_contraction: float
    mean_trace_target: float
    gaussian_tv_bound: float


def fixed_readout_assignment(matrix, readout):
    """Choose one signed input assignment for the specified orthonormal readout.

    M is a square invertible sign matrix and U is an n-by-k real matrix with
    orthonormal columns. With the returned arrays, acquire M @ (signs *
    x[permutation]); for a column array replace signs by signs[:, None].
    Ordinary inversion and undoing the assignment recover U.T @ x with
    additive Gaussian readout noise. The bound compares that law with the
    ideal readout at the same white Gaussian measurement noise and energy.

    With G=M.T @ M/n, D=G+inv(G)-2I, and P[j, permutation[j]]=signs[j],
    trace_contraction is tr((PU).T @ D @ PU). It is at most mean_trace_target,
    k*tr(D)/n; gaussian_tv_bound is min(1, sqrt(trace_contraction/8)).
    The traces and bound are floating-point estimates of the mathematical
    quantities. Dense setup needs O(n^3) work and O(n^2) storage.
    """
    signs_matrix = _signs(matrix, "design")
    n, width = signs_matrix.shape
    if n == 0 or width != n:
        raise ValueError("the design must be nonempty and square")
    u = np.asarray(readout)
    if u.ndim != 2 or len(u) != n or u.shape[1] > n or u.dtype.kind not in "iuf":
        raise ValueError("supply a real n-by-k readout with orthonormal columns")
    u = u.astype(np.float64, copy=False)
    k = u.shape[1]
    eps = np.finfo(np.float64).eps
    tolerance = max(1e-12, 32 * n * eps)
    if not np.isfinite(u).all() or not np.allclose(u.T @ u, np.eye(k), rtol=0, atol=tolerance):
        raise ValueError("readout columns must be finite and orthonormal")

    m = signs_matrix.astype(np.float64)
    root = np.sqrt(n)
    _, singular, right = np.linalg.svd(m, full_matrices=False)
    if singular[-1] <= n * eps * singular[0]:
        # Binary entries permit an exact rank decision even when a positive
        # singular value and a roundoff artifact are numerically inseparable.
        exact = Matrix(signs_matrix.tolist())
        try:
            difference = exact - n * exact.inv().T
        except NonInvertibleMatrixError as exc:
            raise ValueError("the sign design must be invertible") from exc
        factor = np.asarray(difference, dtype=np.float64) / root
    else:
        # The row-scaled right singular vectors have Gram D; no inverse and
        # no subtraction of nearly equal positive matrices are required.
        scaled = singular / root
        factor = (scaled - 1 / scaled)[:, None] * right
        if (np.max(abs(scaled - 1)) < 8*n*eps
                and np.array_equal(m.T @ m, n*np.eye(n))):
            factor.fill(0)

    weights = np.einsum("ij,ij->j", factor, factor)
    leverage = np.einsum("ij,ij->i", u, u)
    permutation = np.empty(n, dtype=np.intp)
    permutation[np.argsort(-weights, kind="stable")] = np.argsort(leverage, kind="stable")
    assigned = u[permutation]
    signs = np.ones(n, dtype=np.int8)
    partial = np.zeros((n, k))
    for i in range(n):
        column = factor[:, i]
        row = assigned[i]
        # Keep the cross term in the squared Frobenius norm nonpositive.
        if column @ (partial @ row) > 0:
            signs[i] = -1
        partial += np.outer(column, signs[i] * row)

    actual = float(np.linalg.norm(factor @ (signs[:, None] * assigned), "fro")**2)
    target = float((k/n) * weights.sum())
    if not np.isfinite(target) or not np.isfinite(actual):
        raise ArithmeticError("the fixed-readout diagnostic exceeded floating-point range")
    if actual > target * (1 + 8*tolerance):
        raise ArithmeticError("the recomputed trace missed the conditional-expectation bound")
    permutation.setflags(write=False)
    signs.setflags(write=False)
    return FixedReadoutAssignment(permutation, signs, actual, target,
                                  min(1.0, np.sqrt(actual/8)))
