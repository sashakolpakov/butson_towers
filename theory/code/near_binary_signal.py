"""Real square signal transforms at a chosen width from a nearby Hadamard donor."""

from operator import index

import numpy as np

from theory.code.full_scan_masks import FullScan


def gaussian_decision_gap_bounds(singular_values):
    """Estimate lower and upper bounds on the one-sided Gaussian decision gap.

    Pass np.linalg.svd(A, compute_uv=False) for a fixed real square design A.
    The gap is the smallest worst-signal total variation error when simulating
    a gain-sqrt(n) ideal scan from A with the same white Gaussian read noise
    and unrestricted signals. The returned pair evaluates Hellinger bounds in
    floating point. Any uncertainty in the supplied spectrum is additional.
    """
    values = np.asarray(singular_values)
    if values.ndim != 1 or values.size == 0 or values.dtype.kind not in "iuf":
        raise ValueError("singular values must be a nonempty vector of real numbers")
    if not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError("singular values must be finite and nonnegative")
    if np.any(values == 0):
        return 1.0, 1.0

    ideal = np.sqrt(values.size)
    weak = values[values < ideal].astype(np.result_type(values.dtype, np.float64), copy=False)
    near = weak[weak >= ideal / 2]
    far = weak[weak < ideal / 2]

    # If q = s / sqrt(n), each weak direction contributes log((1+q²)/(2q)).
    # Near one, (1-q)² gives the leading term without cancellation. For tiny
    # positive s, taking its logarithm before scaling avoids a reciprocal overflow.
    deficit = (ideal - near) / ideal
    near_terms = np.log1p(deficit**2 / (2 * (near / ideal)))
    far_terms = np.log(ideal / 2) - np.log(far) + np.log1p((far / ideal)**2)
    total = near_terms.sum() + far_terms.sum()
    return float(-np.expm1(-total / 2)), float(np.sqrt(-np.expm1(-total)))


def transform_blocks(packed_donor, width, *, batch_rows=64, sign_rng=None):
    """Yield (row slice, coefficient block) from a verified square sign donor.

    Pack donor signs row by row with np.packbits(H < 0, axis=1, bitorder="little").
    The donor order h must satisfy 0 <= h - width < sqrt(h). With no generator,
    the returned real transform has column Gram width*I, up to floating point.
    With a NumPy random generator, independently round the peak-bounded transform
    to +/-1. The quality of one such binary draw must be assessed separately.
    """
    width = index(width)
    order = len(packed_donor)
    if width == order:
        mode = "binary"
    elif width == order - 1:
        mode = "two-level"
    else:
        mode = "grayscale"
    transform = FullScan(packed_donor, width, mode, batch_rows=batch_rows)
    energy_scale = np.sqrt(width / transform.gram_scale)
    for rows, block in transform.batches(batch_rows):
        if sign_rng is None:
            yield rows, block * energy_scale
        else:
            positive_probability = (1 + block) * 0.5
            yield rows, np.where(sign_rng.random(block.shape) < positive_probability,
                                 np.int8(1), np.int8(-1))
