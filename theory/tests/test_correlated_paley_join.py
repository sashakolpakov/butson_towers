import numpy as np
import pytest

from theory.code.scarpis_extension import paley_core


@pytest.mark.parametrize(("q", "permuted"), [(3, False), (3, True), (7, True), (11, True)])
def test_row_and_column_certificates_and_missing_border(q, permuted):
    d = q + 1
    a, b = q * d, d * d
    core, _ = paley_core(q)
    small_identity = np.eye(q, dtype=np.int64)
    skew = np.zeros((d, d), dtype=np.int64)
    skew[0, 1:], skew[1:, 0] = 1, -1
    skew[1:, 1:] = core + small_identity
    identity = np.eye(d, dtype=np.int64)
    paley = identity + skew
    small = np.kron(identity, np.ones((q, q), dtype=np.int64))
    small += np.kron(skew, small_identity + skew[1:, 1:])
    other = np.kron(paley.T, paley.T[1:])
    rng = np.random.default_rng(208)
    omitted = rng.integers(d, size=d) if permuted else np.zeros(d, dtype=int)
    retained = []
    for r, missing in enumerate(omitted):
        labels = np.delete(np.arange(d), missing)
        if permuted:
            rng.shuffle(labels)
        for k in labels:
            retained.append(np.kron(paley[r], paley[k] * paley[k, r]))
    rows = np.stack(retained)
    assert np.array_equal(small @ small.T, a * np.eye(a, dtype=int))
    assert np.array_equal(rows @ rows.T, b * np.eye(a, dtype=int))
    assert np.array_equal(other @ other.T, b * np.eye(a, dtype=int))

    g = (q * identity + skew) @ paley.T
    numerator = other.T @ small.T @ rows
    border = np.arange(b) % d == 0
    witness = np.empty((b, b), dtype=np.int64)
    witness[~border] = rows
    witness[border] = np.einsum("vt,vu->tuv", np.sign(g), paley).reshape(d, b)
    products = witness * numerator
    assert np.all(products[border].sum(axis=1) == b * q**2)
    assert np.all(products[~border].sum(axis=1) == b * (q**2 + 1))
    line = np.einsum("rv,ru,r,rv,vu->uv", skew, paley, paley[omitted, np.arange(d)],
                     paley[omitted], paley)
    expected_columns = b * q**2 + d * (q - line)
    assert np.array_equal(products.sum(axis=0).reshape(d, d), expected_columns)
    assert np.all(expected_columns >= b * q**2)

    if q == 3:
        prescribed = -(small @ other[:, border])
        for start in range(0, 1 << b, 4096):
            labels = np.arange(start, start + 4096)[:, None]
            possible = 1 - 2 * ((labels >> np.arange(b)) & 1)
            dots = possible @ rows.T
            for target in prescribed.T:
                assert not np.any(np.all(dots == target, axis=1))
