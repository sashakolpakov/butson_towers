"""Finite exact controls for theory/proofs/singleton_wrap_correlations.md."""

import numpy as np
import pytest

from theory.code.singleton_wrap_readout import build


QUARTET_37 = [0x8DC597204, 0xEDBA68A1C, 0x1723A17204, 0x1245E8A1E]


def physical_columns(length, packed_rows):
    return np.array([[1 - 2 * ((row >> t) & 1) for row in packed_rows]
                     for t in range(length)], dtype=np.int64)


def laurent_coefficients(word, pivot):
    """Recover Y directly from the physical columns, in centre-relative axes."""
    r = len(word) // 2
    times = np.arange(-pivot, r + 1)
    coefficients = np.zeros((len(times), 4), dtype=np.int64)
    coefficients[pivot, ::2] = word[0, ::2]
    centre_axes = word[0, ::2] != word[0, 1::2]
    for t in range(1, r + 1):
        signs = word[t, ::2]
        axes = np.logical_xor(centre_axes, signs != word[t, 1::2]).astype(int)
        plane = int(word[-t, 0] != word[t, 0])
        assert signs[0] == signs[1] and (axes[0] != axes[1]) == (t == pivot)
        coefficients[t + pivot, 2 * plane + axes[plane]] += 2 * signs[plane]
        if t == pivot:
            assert plane == 0
            delta = np.zeros(4, dtype=np.int64)
            delta[axes[1]] += signs[1]
            delta[axes[0]] -= signs[0]
            coefficients[2 * pivot] += delta
            coefficients[0] -= delta
    return times, coefficients


@pytest.mark.parametrize("sums,pivot", [((29, 21, 17, 39), 1), ((29, 17, 21, 39), 2)])
def test_unwrapped_norm_coefficient_by_coefficient(sums, pivot):
    m = sum(s * s for s in sums) // 4
    readout = build(m, sums, first_parity=1, seed=811)
    assert readout.pivot == pivot
    word = physical_columns(m, readout.rows)
    _, y = laurent_coefficients(word, pivot)
    ordinary = sum(np.correlate(axis, axis, mode="full") for axis in y.T)
    physical = np.array([np.sum(word * np.roll(word, lag, axis=0)) for lag in range(m // 2 + 1)])
    # The two outer strips test absence of wraparound; the zero-lag coefficient is 2m.
    expected_twice = np.pad(np.r_[physical[:0:-1], physical], pivot)
    np.testing.assert_array_equal(2 * ordinary, expected_twice)


def test_five_root_orders_and_two_zero_intervals_on_one_physical_quartet():
    # A finite sign search with positive mask on 1..5 and 8..9, and pivot 1.
    m = 37
    word = physical_columns(m, QUARTET_37)
    np.testing.assert_array_equal(word.sum(axis=0), [7, -1, 7, 7])
    physical = [int(np.sum(word * np.roll(word, t, axis=0))) for t in range(1, m // 2 + 1)]
    assert {t: value for t, value in enumerate(physical, 1) if value} == {5: -24, 7: 24}
    times, y = laurent_coefficients(word, 1)
    phases = np.where(times % 2 == 0, 1, -1)
    for sign in (np.ones_like(times), phases):
        signed = sign[:, None] * y
        real = signed.sum(axis=0)  # 1 or -1
        assert real @ real == 2 * m
        bins = [signed[times % 3 == i].sum(axis=0) for i in range(3)]
        a, b = bins[0] - bins[2], bins[1] - bins[2]  # omega or -omega
        assert a @ a - a @ b + b @ b == 2 * m
    bins = [y[times % 4 == i].sum(axis=0) for i in range(4)]
    real, imaginary = bins[0] - bins[2], bins[1] - bins[3]
    assert real @ real + imaginary @ imaginary == 2 * m


def test_synthesize_twelve_signed_residues_with_given_parities_and_two_margins():
    rng = np.random.default_rng(1204)
    capacities = rng.integers(60, 80, size=(4, 12))
    original = capacities % 2 + 2 * rng.integers(-3, 4, size=(4, 12))
    four = np.stack([original[:, r::4].sum(axis=1) for r in range(4)], axis=1)
    six = np.stack([original[:, r::6].sum(axis=1) for r in range(6)], axis=1)
    restored = np.zeros_like(original)
    for axis in range(4):
        for parity in (0, 1):
            # Rows select a residue mod 4 and columns select a residue mod 6.
            indices = parity + np.array([[0, 8, 4], [6, 2, 10]])
            bits = capacities[axis, indices] % 2
            rows = four[axis, parity::2] - bits.sum(axis=1)
            cols = six[axis, parity::2] - bits.sum(axis=0)
            assert not np.any(rows % 2) and not np.any(cols % 2) and rows.sum() == cols.sum()
            adjustments = np.zeros((2, 3), dtype=np.int64)
            adjustments[0, -1] = rows[0] // 2
            adjustments[-1] = cols // 2 - adjustments[0]
            restored[axis, indices] = bits + 2 * adjustments
    np.testing.assert_array_equal(restored % 2, capacities % 2)
    assert np.all(abs(restored) <= capacities) and np.any(restored != original)
    for modulus, margins in [(4, four), (6, six)]:
        for r in range(modulus):
            np.testing.assert_array_equal(restored[:, r::modulus].sum(axis=1), margins[:, r])


@pytest.mark.parametrize("pivot,periods", [(1, (1, 2, 7, 8, 10, 12, 37)), (2, (9, 16, 18))])
def test_dyadic_flattening_at_cyclic_periods_preserves_augmentation(pivot, periods):
    precision = 20
    modulus = 1 << precision
    if pivot == 1:
        m, packed = 37, QUARTET_37
    else:
        sums = (29, 17, 21, 39)
        m = sum(s * s for s in sums) // 4
        readout = build(m, sums, first_parity=1, seed=811)
        assert readout.pivot == pivot
        packed = readout.rows
    word = physical_columns(m, packed)
    times, coefficients = laurent_coefficients(word, pivot)
    lags = np.arange(1, m // 2 + 1)
    correlations = np.array([np.sum(word * np.roll(word, lag, axis=0)) for lag in lags])
    assert not np.any(correlations % 8) and correlations.sum() == 0

    def star(poly):
        return np.roll(poly[::-1], 1)

    def multiply(left, right):
        # All coefficients are reduced, so the int64 convolution is exact at these periods.
        q = len(left)
        product = np.convolve(left % modulus, right % modulus)
        folded = product[:q].copy()
        folded[:q - 1] += product[q:]
        return folded % modulus

    for q in periods:
        one = np.zeros(q, dtype=np.int64)
        one[0] = 1
        target = 2 * m * one
        y = np.zeros((q, 4), dtype=np.int64)
        np.add.at(y, times % q, coefficients)
        original = y.copy()
        half_trace = np.zeros(q, dtype=np.int64)
        np.add.at(half_trace, lags % q, -(correlations // 8))
        exponent = 2
        while True:
            error = (target - sum(multiply(star(axis), axis) for axis in y.T)) % modulus
            if pivot == 1 and q in (8, 37) and exponent == 2:
                assert np.any(error)
            trace = half_trace + star(half_trace)
            np.testing.assert_array_equal(error, ((1 << exponent) * trace) % modulus)
            np.testing.assert_array_equal(y % 4, original % 4)
            np.testing.assert_array_equal(y.sum(axis=0) % modulus, original.sum(axis=0) % modulus)
            if exponent >= precision:
                assert not np.any(error)
                break

            unit = star(y[:, 2])
            np.testing.assert_array_equal(unit % 2, one)
            inverse = one
            bits = 1
            while bits < precision:
                inverse = multiply(inverse, 2 * one - multiply(unit, inverse))
                bits *= 2
            correction = multiply(inverse, half_trace)
            np.testing.assert_array_equal(multiply(unit, correction), half_trace % modulus)
            assert correction.sum() % modulus == 0
            y[:, 2] = (y[:, 2] + (1 << exponent) * correction) % modulus
            half_trace = -multiply(star(correction), correction)
            exponent = 2 * exponent - 1


@pytest.mark.parametrize("m,prime,flat", [(3, 7, True), (37, 23, False)])
def test_moving_prime_cyclotomic_gluing_and_sign_recovery(m, prime, flat):
    if m == 3:
        word = np.array([[1, 1, 1, 1], [1, -1, 1, 1], [1, -1, -1, -1]])
    else:
        word = physical_columns(m, QUARTET_37)
    r = m // 2
    assert prime > r + 4
    times, y = laurent_coefficients(word, 1)
    group = np.zeros((prime, 4), dtype=np.int64)
    group[times % prime] = y
    for axis in y.T:
        support = times[axis != 0]
        assert len(support) < 2 or 2 * (support[-1] - support[0]) < prime

    def cyclotomic(coeffs):
        # At a primitive p-th root, subtract the last coefficient times Phi_p.
        return coeffs[:-1] - coeffs[-1]

    b = cyclotomic(group)
    reference = group.copy()
    if m == 37:
        # Exchange two opposite ordinary signs on the same axis, preserving its sum.
        np.testing.assert_array_equal(reference[[11, 12], 3], [2, -2])
        reference[[11, 12], 3] *= -1
    sums = reference.sum(axis=0)
    assert sums @ sums == 2 * m
    assert not np.any((b.sum(axis=0) - sums) % prime)
    difference = b - cyclotomic(reference)
    assert not np.any(difference % 4)

    f = np.zeros_like(group)
    f[:-1] = difference // 4
    f += np.array([2, -3, 0, 1])  # Another polynomial representative, adding Phi_p multiples.
    total = f.sum(axis=0)
    assert np.any(total) and not np.any(total % prime)
    f -= total // prime
    glued = reference + 4 * f
    np.testing.assert_array_equal(cyclotomic(glued), b)
    np.testing.assert_array_equal(glued.sum(axis=0), sums)
    np.testing.assert_array_equal(glued, group)
    residues = reference % 4
    np.testing.assert_array_equal(abs(glued), np.minimum(residues, 4 - residues))
    assert np.sum(glued * glued) == 2 * m

    # Compute the primitive-root norm from b in its own degree-(p-2) basis.
    representative = np.vstack((b, np.zeros(4, dtype=np.int64)))
    norm = np.array([np.sum(representative * np.roll(representative, lag, axis=0))
                     for lag in range(prime)])
    physical = np.array([np.sum(word * np.roll(word, lag, axis=0)) for lag in range(1, r + 1)])
    through_rows = np.zeros(prime, dtype=np.int64)
    through_rows[0] = 2 * m
    lags = np.arange(1, r + 1)
    assert not np.any(physical % 2)
    for direction in (-1, 1):
        np.add.at(through_rows, direction * lags % prime, physical // 2)
    np.testing.assert_array_equal(cyclotomic(norm), cyclotomic(through_rows))
    target = np.zeros(prime - 1, dtype=np.int64)
    target[0] = 2 * m
    assert np.array_equal(cyclotomic(norm), target) == flat
    assert (not np.any(physical)) == flat
