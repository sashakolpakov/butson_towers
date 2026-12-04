"""Literal four-sheet construction with selected groups enlarged on both axes."""

from math import isqrt

import numpy as np

from search.code.ambient_field_candidates import _quaternion
from search.code.dyadic_partial_lift import sylvester


def _rotation_numerator(weighing, q):
    """Return t times the spatial orthogonal change, t=q²."""
    t = q*q
    if (not q or q & (q - 1) or weighing.shape != (t + q + 1, t + q + 1)
            or np.any(np.abs(weighing) > 1)
            or not np.array_equal(weighing @ weighing.T, t * np.eye(len(weighing), dtype=np.int64))):
        raise ValueError("expected a weighing matrix of order q²+q+1 and weight q² for dyadic q")
    return np.column_stack((weighing[:, :t] @ sylvester(t), q * weighing[:, t:]))


def every_line_integral_frame(conference, involution, fixed, donor, weighing, x, z,
                              *, quarter_weighing=None, quarter_groups=0):
    """Construct the integral square from its skew conference and integer sources."""
    conference, involution, donor, weighing, x, z = (
        np.asarray(a, dtype=np.int64) for a in (conference, involution, donor, weighing, x, z)
    )
    c, k = len(conference), len(donor)
    identity = np.eye(c, dtype=np.int64)
    if (not np.array_equal(conference, -conference.T)
            or not np.array_equal(np.abs(conference), 1 - identity)
            or not np.array_equal(conference @ conference.T, (c - 1) * identity)):
        raise ValueError("expected a skew conference matrix")
    if (not np.array_equal(np.abs(involution).sum(axis=0), np.ones(c))
            or not np.array_equal(involution, involution.T)
            or not np.array_equal(involution @ involution, identity)
            or not np.array_equal(involution @ conference, -conference @ involution)
            or not np.array_equal(involution[fixed], identity[fixed])):
        raise ValueError("the signed involution must reverse the conference and fix the selected site positively")
    if (not np.array_equal(donor, donor.T) or not np.all(np.abs(donor) == 1)
            or not np.array_equal(donor @ donor.T, k * np.eye(k, dtype=np.int64))):
        raise ValueError("expected a symmetric Hadamard donor")

    t = int(weighing[0] @ weighing[0])
    q = isqrt(t)
    ell = q + 1
    full_rotation = _rotation_numerator(weighing, q)
    if x.shape != (4,) or z.shape != (4,) or np.any((x-z) % t):
        raise ValueError("the two four-square vectors must agree modulo t")
    m = int(z @ z)
    b = c * k * t
    g = m - b
    weight = (c - 1) * k * t
    short_ell = q // 2 + 1
    full_growth = g - quarter_groups * short_ell
    if (quarter_groups < 0 or full_growth < 0 or full_growth % ell
            or full_growth // ell + quarter_groups > k or weight + int(x @ x) != m):
        raise ValueError("the squared norms and the number of enlarged groups are incompatible")
    full_groups = full_growth // ell

    walsh = sylvester(t)
    spatial = np.zeros((m, m), dtype=np.int64)
    spatial[:b, :b] = np.kron(involution @ conference, np.kron(donor, walsh))
    spatial[:b, :b] += x[0] * np.kron(involution, np.eye(k*t, dtype=np.int64))
    spatial[b:, b:] = z[0] * np.eye(g, dtype=np.int64)
    sign_block = _quaternion(1, 1, 1, 1)
    frame = np.kron(sign_block, spatial)
    sites = np.arange(m)
    units = np.eye(4, dtype=np.int64)
    for j in range(1, 4):
        coefficient = sign_block @ _quaternion(*units[j])
        local = np.where(sites < b, x[j], z[j])
        for row in range(4):
            for col in range(4):
                frame[row*m+sites, col*m+sites] += coefficient[row, col] * local

    changes = [(t, ell, full_rotation)] * full_groups
    if quarter_groups:
        if quarter_weighing is None or q < 4:
            raise ValueError("quarter-sized changes require their own weighing matrix and q at least four")
        short_rotation = _rotation_numerator(np.asarray(quarter_weighing, dtype=np.int64), q // 2)
        changes.extend([(t // 4, short_ell, 4 * short_rotation)] * quarter_groups)
    groups = []
    extra = b
    for s, (length, growth, rotation) in enumerate(changes):
        start = (fixed*k+s) * t
        group = np.r_[start:start+length, extra:extra+growth]
        groups.extend((sheet*m + group, rotation) for sheet in range(4))
        extra += growth
    row_numerators = t * frame
    for group, rotation in groups:
        row_numerators[group] = rotation @ frame[group]
    numerators = t * row_numerators
    for group, rotation in groups:
        numerators[:, group] = row_numerators[:, group] @ rotation.T
    if np.any(numerators % (t*t)):
        raise ArithmeticError("the simultaneous change of rows and columns was not integral")
    return numerators // (t*t)
