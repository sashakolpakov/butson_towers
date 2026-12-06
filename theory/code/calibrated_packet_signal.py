"""A finite-level, fixed-energy transform from an upper Hadamard packet donor."""

from fractions import Fraction
from math import sqrt
from operator import index
from random import Random

import numpy as np

from .doubling_block_packets import theorem_order_above
from .fourier_packet_signal import FourierPacketTransform, _signal_columns


def _tolerance(value):
    eta = float(value)
    if not 0 < eta <= 0.25:
        raise ValueError("tolerance must be positive and no larger than 1/4")
    return eta


def calibrated_transform_for_width(n, *, tolerance, seed=0):
    """Select a fixed-energy real transform with peak at most sqrt(2).

    Use exact Sylvester signs at powers of two. At other widths, take a
    short-gap packet crop when its global coefficient bound meets the peak
    limit, and otherwise use the real Hartley transform. donor_source
    identifies the choice. The prepared masks and inverse are fixed across
    signals. Numerical values are evaluated in double precision.
    """
    n = index(n)
    if n < 1:
        raise ValueError("the signal width must be positive")
    eta = _tolerance(tolerance)
    if (n & (n - 1)) == 0:
        donor = FourierPacketTransform(np.ones((1, 1, 1), dtype=np.int8),
                                       extra_doublings=(n - 1).bit_length())
        transform = donor.calibrated(n, tolerance=eta)
        transform.donor_source = "sylvester"
        return transform
    order, plan, padding = theorem_order_above(n - 1, rng=Random(seed))
    if (order - n)**2 < order:
        donor = FourierPacketTransform.from_plan(plan, extra_doublings=padding)
        transform = donor.calibrated(n, tolerance=eta)
        if transform.peak_bound <= sqrt(2):
            transform.donor_source = "packet"
            return transform
    return HartleyTransform(n, tolerance=eta)


class HartleyTransform:
    """Classical real cos+sin transform, in unnormalized measurement units.

    Its symmetric matrix has Gram n I; inverse multiplication divides the
    same transform by n. The FFT applies it in O(n log n) work per signal.
    Row construction reuses n tabulated coefficients indexed modulo n.
    """

    donor_source = "hartley"
    donor = None
    gap = 0
    feedback_mode = "hartley"
    gaussian_tv_bound = 0.0
    peak_bound = sqrt(2)
    gain = 1.0

    def __init__(self, n, *, tolerance):
        self.order = index(n)
        if self.order < 1:
            raise ValueError("the signal width must be positive")
        self.tolerance = _tolerance(tolerance)
        self.magnitude_count_bound = self.order
        self._indices = np.arange(self.order)
        angles = (2*np.pi / self.order) * self._indices
        self._coefficients = np.clip(np.cos(angles) + np.sin(angles),
                                     -self.peak_bound, self.peak_bound)

    def forward(self, signal):
        """Apply real physical masks, extended linearly to complex signals."""
        values = _signal_columns(signal, self.order)
        spectrum = np.fft.fft(values, axis=0)
        if np.iscomplexobj(values):
            # cos+sin = (1+i)exp(-it)/2 + (1-i)exp(it)/2.
            positive = np.concatenate((spectrum[:1], spectrum[:0:-1]))
            return (0.5+0.5j)*spectrum + (0.5-0.5j)*positive
        return spectrum.real - spectrum.imag

    def transpose(self, measurements):
        return self.forward(measurements)

    def solve(self, measurements):
        return self.forward(measurements) / self.order

    def mask(self, row):
        row = index(row)
        if not 0 <= row < self.order:
            raise IndexError("mask row is outside the transform")
        if row * (self.order - 1) <= np.iinfo(np.intp).max:
            phases = (row*self._indices) % self.order
        else:
            phases = np.fromiter((row*j % self.order for j in range(self.order)), dtype=np.intp)
        return self._coefficients[phases]


def _sign_probes(data):
    rounded = np.rint(data)
    if not np.all(np.abs(rounded) == 1):
        raise ValueError("the donor probes did not recover sign entries")
    return rounded.astype(np.int8)


class CalibratedPacketTransform:
    """Fixed real masks for n measurements and n channels.

    Use calibrated_transform_for_width(n, tolerance=eta), or H.calibrated
    with an already certified FourierPacketTransform of order h. A gap less
    than sqrt(h) suffices. An explicitly Walsh-doubled donor also permits a
    gap at most h/2. The tolerance ranges from 0 (exclusive) to 1/4. The first h-n
    rows and columns are removed. The physical square has coefficient energy
    n². In the ideal arithmetic model its decoded white Gaussian noise law
    differs from the order-n Hadamard reference by at most eta in total
    variation. All signal operations use double precision.

    feedback_mode records whether the donor, identity feedback, or a calibrated
    grid was used. magnitude_count_bound counts magnitudes before polarity.
    Each forward, transpose or inverse uses one donor transform and O(nd+d²)
    operations for d=h-n. Apart from the donor it stores O(nd+d²) numbers.
    gaussian_tv_bound evaluates the finite Pinsker bound in floating point.
    At tolerances near machine precision, implementation roundoff matters.
    """

    def __init__(self, donor, width, *, tolerance):
        self.donor = donor
        self.order = n = index(width)
        h = donor.order
        self.gap = d = h - n
        self.donor_source = "supplied"
        self.tolerance = eta = _tolerance(tolerance)
        # W_2 tensor H' has leading half-block H' / sqrt(h), of norm
        # 1/sqrt(2). Restricting this block to any leading corner cannot
        # increase that norm, so the same feedback inverse exists there.
        wide_walsh_corner = donor.has_outer_walsh_factor and 2*d <= h
        if not 1 <= n <= h or (d*d >= h and not wide_walsh_corner):
            raise ValueError("expected a positive width with gap < sqrt(h), or gap <= h/2 "
                             "for an explicitly Walsh-doubled donor")
        self.gain = 1.0
        self.gaussian_tv_bound = 0.0
        self.magnitude_count_bound = 1
        self.peak_bound = 1.0
        self.feedback_mode = "donor"
        if d == 0:
            return

        probes = np.zeros((h, d))
        probes[:d] = np.eye(d)
        columns = _sign_probes(donor.forward(probes))
        rows = _sign_probes(donor.transpose(probes))
        self._inv_root_h = 1 / sqrt(h)
        self._root_n = sqrt(n)
        a = columns[:d] * self._inv_root_h
        self._c = columns[d:]
        self._b = rows[d:].T
        identity = np.eye(d)
        resolvent_base = identity - a
        kernel = np.linalg.solve(resolvent_base, identity)
        self._exact_feedback = kernel
        if np.linalg.norm(kernel - identity, "fro") <= eta/2:
            self.feedback_mode = "identity"
            self._step = Fraction(1)
            integer_weights = np.eye(d, dtype=np.int64)
        else:
            self.feedback_mode = "quantized"
            # Rational grid spacing keeps the level labels defined even below
            # the resolution of a machine integer. Signal evaluation is float64.
            self._step = Fraction.from_float(eta) / d
            integer_weights = np.array(
                [round(Fraction.from_float(float(value)) / self._step) for value in kernel.flat],
                dtype=object).reshape(d, d)
        total_weight = sum(abs(int(value)) for value in integer_weights.flat)
        self.magnitude_count_bound = min(total_weight + 1, 1 << (2*d - 1))
        self._integer_weights = integer_weights.astype(
            np.int64 if total_weight <= np.iinfo(np.int64).max else object)
        self._feedback = np.array([float(self._step * int(i)) for i in integer_weights.flat]).reshape(d, d)

        delta = self._feedback - kernel
        gram_b = identity - a @ a.T
        gram_c = identity - a.T @ a
        # U.T C = B.T J for U=D+C K B, where A,B,C,D use normalized signs.
        j = kernel.T @ resolvent_base
        overlap = gram_b @ j
        error_sq = np.trace(delta.T @ gram_c @ delta @ gram_b)
        cross = np.trace(delta @ overlap)
        norm_sq = n + 2 * cross + error_sq
        self.gain = sqrt(n / norm_sq)
        # Absolute correction is bounded by d ||Kq||_2 / h (or by the
        # entrywise l1 norm / h) on all pairs of boundary sign patterns.
        correction = min(d * np.linalg.norm(self._feedback, 2), np.abs(self._feedback).sum())
        self.peak_bound = np.nextafter(self.gain * self._root_n
                                       * (self._inv_root_h + correction/h), np.inf)
        # Frobenius displacement of the normalized calibrated matrix from U.
        gain_shift = self.gain - 1
        distance_sq = n*gain_shift**2 + 2*gain_shift*self.gain*cross + self.gain**2*error_sq
        distance = sqrt(max(0.0, distance_sq))
        self.gaussian_tv_bound = (1 + 1/(1-distance)) * distance / sqrt(8)
        self._woodbury = j @ np.linalg.solve(identity + delta @ overlap, delta)

    def _apply_feedback(self, values, *, transpose, feedback):
        """Apply D + C feedback B, or its transpose, in normalized units."""
        d, h = self.gap, self.donor.order
        padded = np.zeros((h, *values.shape[1:]), dtype=values.dtype)
        padded[d:] = values
        if transpose:
            core = self.donor.transpose(padded)[d:] * self._inv_root_h
            return core + self._b.T @ (feedback.T @ (self._c.T @ values)) / h
        core = self.donor.forward(padded)[d:] * self._inv_root_h
        return core + self._c @ (feedback @ (self._b @ values)) / h

    def forward(self, signal):
        if self.gap == 0:
            return self.donor.forward(signal)
        signal = _signal_columns(signal, self.order)
        return (self.gain * self._root_n
                * self._apply_feedback(signal, transpose=False, feedback=self._feedback))

    def transpose(self, measurements):
        if self.gap == 0:
            return self.donor.transpose(measurements)
        measurements = _signal_columns(measurements, self.order)
        return (self.gain * self._root_n
                * self._apply_feedback(measurements, transpose=True, feedback=self._feedback))

    def solve(self, measurements):
        if self.gap == 0:
            return self.donor.solve(measurements)
        values = _signal_columns(measurements, self.order) / (self.gain * self._root_n)
        base = self._apply_feedback(values, transpose=True, feedback=self._exact_feedback)
        return base - self._b.T @ (self._woodbury @ (self._b @ base)) / self.donor.order

    def mask(self, row):
        """Return one physical row, evaluating equal grid labels at the same level."""
        row = index(row)
        if not 0 <= row < self.order:
            raise IndexError("mask row is outside the transform")
        probe = np.zeros(self.donor.order)
        probe[self.gap + row] = 1
        signs = _sign_probes(self.donor.transpose(probe)[self.gap:])
        if self.gap == 0:
            return signs
        labels = (self._c[row] @ self._integer_weights) @ self._b
        if self._integer_weights.dtype == object:
            feedback = np.fromiter((float(self._step * int(v)) for v in labels), float)
        else:
            feedback = labels.astype(float) * float(self._step)
        return self.gain * self._root_n * (self._inv_root_h * signs + feedback / self.donor.order)
