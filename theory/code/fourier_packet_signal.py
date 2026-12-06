"""Fourier application of a short-interval packet donor and a supplied sign border.

Coordinates are (outer Walsh label, time, channel), flattened in that order.
For a period q the block at output time t and input time u is H[(t-u) % q].
All signal calculations are numerical, in double precision.
"""

from operator import index

import numpy as np

from search.code.dyadic_partial_lift import sylvester
from .complementary_matrix_entries import IndexedHadamard
from .short_border_signal import _signs


def _signal_columns(values, order):
    data = np.asarray(values)
    if data.ndim not in (1, 2) or len(data) != order:
        raise ValueError("expected a vector or a matrix of signal columns of the transform order")
    if data.dtype.kind not in "biufc":
        raise ValueError("signal entries must be numeric")
    return np.asarray(data, dtype=np.complex128 if np.iscomplexobj(data) else np.float64)


def _outer_walsh(array):
    """Unnormalized Sylvester transform along the first axis, in-place."""
    outer = array.shape[0]
    step = 1
    while step < outer:
        grouped = array.reshape(outer // (2 * step), 2, step, *array.shape[1:])
        lower, upper = grouped[:, 0], grouped[:, 1]
        saved = lower.copy()
        np.add(saved, upper, out=lower)
        np.subtract(saved, upper, out=upper)
        step *= 2


class FourierPacketTransform:
    """Use sign taps of a known, externally certified Hadamard donor.

    A (q,k,k) input takes O(q k² log(2q)) setup time and O(q k²) storage.
    With total order h, one vector costs O(h (log(2h) + k)). No h-by-h
    donor is expanded. The constructor checks the tap alphabet, not its Gram.
    forward and transpose work for any such taps; solve assumes H.T H = h I.
    """

    def __init__(self, coefficients, *, extra_doublings=0):
        taps = np.asarray(coefficients)
        if (taps.ndim != 3 or min(taps.shape) < 1 or taps.shape[1] != taps.shape[2]
                or taps.dtype.kind not in "iuf" or not np.all((taps == 1) | (taps == -1))):
            raise ValueError("expected real sign coefficients with shape (period, width, width)")
        extra_doublings = index(extra_doublings)
        if extra_doublings < 0:
            raise ValueError("extra_doublings must be nonnegative")
        self.period, self.width, _ = taps.shape
        self._outer = 1 << extra_doublings
        self.order = self._outer * self.period * self.width
        self._symbols = np.fft.rfft(taps, axis=0)

    @classmethod
    def from_plan(cls, plan, *, extra_doublings=0):
        """Form spread taps from a planner certificate, without a dense packet tree.

        Each (time,row) uses two sparse-neighbour queries. Filling the tap
        signs takes O(q k²) further work. Outer Walsh padding is applied by a
        butterfly and does not enlarge the stored coefficients.
        """
        donor = IndexedHadamard(plan)
        q, k = donor.length, donor.width
        # At time zero every column occurs, and its neighbour query identifies
        # its colour. The spread uses the original label order within a colour.
        labels = [sorted({donor.neighbour(0, row, colour)[0] for row in range(k)})
                  for colour in (0, 1)]
        rank = np.empty(k, dtype=np.intp)
        indices = []
        for group in labels:
            group = np.asarray(group, dtype=np.intp)
            rank[group] = np.arange(len(group))
            indices.append(group)
        walsh = sylvester(k // 2)
        taps = np.empty((q, k, k), dtype=np.int8)
        for time in range(q):
            for row in range(k):
                for colour, columns in enumerate(indices):
                    other, sign = donor.neighbour(time, row, colour)
                    taps[time, row, columns] = sign * walsh[rank[other]]
        return cls(taps, extra_doublings=extra_doublings)

    def _apply_real(self, columns, transpose):
        shaped = columns.reshape(self._outer, self.period, self.width, -1)
        freq = np.fft.rfft(shaped, axis=1)
        if transpose:
            # H(f)^* x = conjugate(H(f)^T conjugate(x)).
            result = np.einsum("fji,ofjb->ofib", self._symbols, freq.conj()).conj()
        else:
            result = np.einsum("fij,ofjb->ofib", self._symbols, freq)
        result = np.fft.irfft(result, n=self.period, axis=1)
        if self._outer > 1:
            result = np.ascontiguousarray(result)
            _outer_walsh(result)
        return result.reshape(columns.shape)

    def _apply(self, values, transpose):
        columns = _signal_columns(values, self.order)
        if columns.size == 0:
            return columns.copy()
        if np.iscomplexobj(columns):
            return (self._apply_real(columns.real, transpose)
                    + 1j * self._apply_real(columns.imag, transpose))
        return self._apply_real(columns, transpose)

    def forward(self, signal):
        """Multiply one signal or columns of signals by the packet donor."""
        return self._apply(signal, False)

    def transpose(self, measurements):
        """Multiply by the real donor's transpose, including for complex data."""
        return self._apply(measurements, True)

    def solve(self, measurements):
        """Invert the certified order-h Hadamard donor as H.T / h."""
        return self.transpose(measurements) / self.order

    @property
    def has_outer_walsh_factor(self):
        """Whether the donor explicitly has a leading order-two Walsh factor."""
        return self._outer > 1

    def calibrated(self, width, *, tolerance):
        """Crop a certified upper donor to fixed-energy, finite-level measurements.

        The first h-width coordinates are removed. The Gaussian total-variation
        tolerance must lie in (0, 1/4]. The gap must be less than sqrt(h),
        or at most h/2 when the donor has an explicit outer Walsh factor.
        """
        from .calibrated_packet_signal import CalibratedPacketTransform

        return CalibratedPacketTransform(self, width, tolerance=tolerance)

    def with_border(self, right, bottom, corner):
        """Attach supplied real sign blocks to this certified Hadamard donor."""
        return BorderedPacketTransform(self, right, bottom, corner)


class BorderedPacketTransform:
    """Forward, transpose and Schur inverse for [[H,B],[C,D]] with a short border.

    The numerical rank check rejects a singular or unresolved Schur complement.
    It does not certify the statistical quality of an arbitrary supplied border.
    Setup uses a batch of d donor transposes, O(h d² + d³) other work, and
    O(h d + d²) additional storage. After setup a scan adds O(h d + d²)
    work to one donor application.
    """

    def __init__(self, donor, right, bottom, corner):
        self.donor = donor
        self.right = _signs(right, "right border")
        self.bottom = _signs(bottom, "bottom border")
        self.corner = _signs(corner, "corner")
        h, gap = self.right.shape
        if h != donor.order or not gap or self.bottom.shape != (gap, h) or self.corner.shape != (gap, gap):
            raise ValueError("expected sign blocks of sizes h by d, d by h and d by d, with d positive")
        self.order = h + gap
        for block in (self.right, self.bottom, self.corner):
            block.setflags(write=False)
        self._right_factor = donor.solve(self.right)
        schur = self.corner - self.bottom @ self._right_factor
        left, singular, right_t = np.linalg.svd(schur, full_matrices=False)
        # The floor accounts for cancellation when D and C H^-1 B nearly agree.
        scale = (np.linalg.norm(self.corner, np.inf)
                 + np.linalg.norm(self.bottom, np.inf) * np.linalg.norm(self._right_factor, np.inf))
        if singular[-1] <= np.finfo(float).eps * self.order * scale:
            raise ValueError("the border has a singular or numerically unresolved Schur complement")
        self._schur_inverse = (right_t.T / singular) @ left.T

    def forward(self, signal):
        values = _signal_columns(signal, self.order)
        split = self.donor.order
        head, tail = values[:split], values[split:]
        return np.concatenate((self.donor.forward(head) + self.right @ tail,
                               self.bottom @ head + self.corner @ tail))

    def transpose(self, measurements):
        values = _signal_columns(measurements, self.order)
        split = self.donor.order
        head, tail = values[:split], values[split:]
        return np.concatenate((self.donor.transpose(head) + self.bottom.T @ tail,
                               self.right.T @ head + self.corner.T @ tail))

    def solve(self, measurements):
        values = _signal_columns(measurements, self.order)
        split = self.donor.order
        base = self.donor.solve(values[:split])
        tail = self._schur_inverse @ (values[split:] - self.bottom @ base)
        return np.concatenate((base - self._right_factor @ tail, tail))
