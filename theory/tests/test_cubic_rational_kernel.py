"""Integer checks for the two directions of the cubic native packet."""

import numpy as np


def packet_matrix(coefficients):
    side = 1 << (len(coefficients) - 1)
    labels = np.arange(side)
    result = coefficients[0] * np.eye(side, dtype=np.int64)
    for bit, coefficient in enumerate(coefficients[1:]):
        mask = 1 << bit
        for col in labels.tolist():
            parity = (col & (mask - 1)).bit_count() + bool(col & mask)
            result[col ^ mask, col] = coefficient * (-1) ** parity
    return result


def test_two_bank_native_gram_and_odd_divisor():
    # At this scale the two banks use 512 coordinates each at each site.
    m, K, t, q = 32, 4096, 4, 512
    w = np.array([89, 1, 2, 0, 147, 47, 0, 0, 0, 0])
    y = np.array([0, 0, 0, 0, 0, 0, 2, 0, 0, 0])
    T = t - 1
    x = y + T * w
    weight = (m - 1) * K
    E = y @ y
    n = t * weight + E
    g, h = m * K, m * q
    d = t * g - n
    ell = g - d
    partner = E + weight - T * (w @ w)
    assert 2 * (y @ w) == weight - t * (w @ w)
    assert (n, h - d) == (507908, 4)

    X = packet_matrix(x)
    Y = packet_matrix(y)
    eye = np.eye(q, dtype=np.int64)
    for symbol, norm in [(X, x @ x), (Y, E), (X - Y, T * T * (w @ w))]:
        assert np.array_equal(symbol @ symbol.T, norm * eye)
        assert np.array_equal(symbol.T @ symbol, norm * eye)

    # Check the native and transpose operators on the actual Paley sites.
    squares = {j * j % 31 for j in range(1, 31)}
    C = np.zeros((m, m), dtype=np.int64)
    C[0, 1:], C[1:, 0] = 1, -1
    for i in range(31):
        for j in range(31):
            C[i + 1, j + 1] = 0 if i == j else (1 if (j - i) % 31 in squares else -1)
    assert np.array_equal(C @ C.T, 31 * np.eye(m, dtype=np.int64))
    S = -64 * C

    def apply(vector, transpose=False):
        a, b = vector
        if transpose:
            return np.array([S.T @ a + b @ Y.T, S.T @ b + a @ X])
        return np.array([S @ a + b @ X.T, S @ b + a @ Y])

    probe = np.random.default_rng(104).integers(-2, 3, size=(2, m, q), dtype=np.int64)
    for transpose in [False, True]:
        gram = apply(apply(probe, transpose), not transpose)
        square = apply(apply(gram, transpose), not transpose)
        assert np.array_equal(square - (n + partner) * gram + n * partner * probe,
                              np.zeros_like(probe))
        assert np.all((gram - n * probe) % T == 0)

    # 128 low and 256 high eight-dimensional weights restore the trace.
    weights = np.array([1522] * 128 + [1525] * 256)
    assert np.all((weights - E) % T == 0)
    assert 8 * len(weights) == K - 2 * q
    local_trace = q * (x @ x + E) + 8 * sum(weights)
    assert local_trace == K * (n - T * ell - weight)
    gap = n - weight - max(weights)
    assert gap > 0 and gap**2 > 4 * weight * max(weights)


def test_dyadic_physical_reservoir_trace_and_residue():
    K, t, m, q, E = 2**20, 2**10, 2**21, 512, 4
    T, weight = t - 1, (m - 1) * K
    n, d = t * weight + E, t * K - E
    ell = m * K - d
    j = weight // t
    assert t * j == weight
    norm_x = n - weight - T * j
    required = K * (n - T * ell - weight) - q * (norm_x + E)
    slots = (K - 2 * q) // 64
    needed = (K * (d - K) - q * (weight - j)) // 64
    active = needed // T
    active += (needed - active) % 2
    signed = (needed - T * active) // 2
    assert (slots, active, signed) == (16368, 8128, -32)
    z = np.array([1, 0, 1, 1, 1, 0])
    baseline = packet_matrix(z)
    weights = []
    for increment, count in [(np.zeros(6, dtype=int), slots - active),
                             (np.array([0, T, 0, 0, 0, 0]), active - abs(signed)),
                             (np.array([-T, 0, 0, 0, 0, 0]), abs(signed))]:
        symbol = packet_matrix(z + increment)
        quotient = (symbol - baseline) // T
        assert np.array_equal(baseline + T * quotient, symbol)
        value = int((z + increment) @ (z + increment))
        assert np.array_equal(symbol @ symbol.T, value * np.eye(32, dtype=np.int64))
        weights.append(count * value)
    assert 64 * sum(weights) == required
