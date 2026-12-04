import numpy as np

from search.code.williamson_scalar_endpoints import ScalarEndpoint, verify_orthogonal_design
from theory.code.fourth_power_orders import checked_fibres, order_204444, shifted_williamson_blocks
from theory.code.square_field_orders import square_field_blocks


def test_complete_small_endpoint_and_large_entry_recipe():
    coefficients, _ = verify_orthogonal_design(np.array([[1], [0], [0], [0]]))
    control = ScalarEndpoint(coefficients, checked_fibres())
    signs = np.array([control.row(i) for i in range(control.order)], dtype=np.int64)
    identity = 324*np.eye(324, dtype=np.int64)
    assert set(np.unique(signs)) == {-1, 1}
    assert np.array_equal(signs @ signs.T, identity)
    assert np.array_equal(signs.T @ signs, identity)

    large, _ = order_204444()
    assert large.order == 204444
    a = large.row(81).astype(np.int64)
    b = large.row(large.order-1).astype(np.int64)
    assert int(a @ a) == int(b @ b) == large.order
    assert int(a @ b) == 0
    for j in (0, 1, 80, 81, 931, large.order-1):
        assert large.entry(81, j) == a[j]
        assert large.entry(large.order-1, j) == b[j]


def test_shifted_menon_fibres_and_complete_order_652():
    blocks = shifted_williamson_blocks(checked_fibres()).astype(np.int64)
    assert blocks.shape == (4, 163, 163)
    assert set(np.unique(blocks)) == {-1, 1}
    assert np.array_equal(blocks, blocks.transpose(0, 2, 1))
    for index, block in enumerate(blocks):
        for other in blocks[:index]:
            assert np.array_equal(block @ other, other @ block)
    assert np.array_equal(sum(x @ x for x in blocks), 652 * np.eye(163, dtype=np.int64))

    a, b, c, d = blocks
    hadamard = np.block([[a, b, c, d], [-b, a, -d, c],
                         [-c, d, a, -b], [-d, -c, b, a]])
    gram = 652 * np.eye(652, dtype=np.int64)
    assert np.array_equal(hadamard @ hadamard.T, gram)
    assert np.array_equal(hadamard.T @ hadamard, gram)


def test_shifted_order_nine_line_donor():
    points = np.array([(x, y) for x in range(3) for y in range(3)])
    dx, dy = ((points[None, :, :] - points[:, None, :]) % 3).transpose(2, 0, 1)
    lines = [dy == 0, dy == dx, dy == (-dx) % 3, dx == 0]
    fibres = np.array([np.where(line, -1, 1) for line in lines])
    fibres[-1] *= -1
    for direction in range(4):
        gram = sum(fibres[i] @ fibres[i ^ direction] for i in range(4))
        expected = (36 if direction == 0 else 0) * np.eye(9, dtype=np.int64)
        assert np.array_equal(gram, expected)

    blocks = shifted_williamson_blocks(fibres).astype(np.int64)
    assert blocks.shape == (4, 19, 19)
    assert set(np.unique(blocks)) == {-1, 1}
    assert np.array_equal(blocks, blocks.transpose(0, 2, 1))
    assert all(np.array_equal(x @ y, y @ x) for i, x in enumerate(blocks) for y in blocks[:i])
    assert np.array_equal(sum(x @ x for x in blocks), 76 * np.eye(19, dtype=np.int64))


def test_shifted_square_field_with_independent_paley_core():
    fibres, certificate = square_field_blocks(5)
    fibres = fibres.astype(np.int64)
    assert np.array_equal(fibres[0] @ fibres[2] + fibres[1] @ fibres[3],
                          2 * np.ones((25, 25), dtype=np.int64))
    a, b = np.divmod(np.arange(25), 5)
    dx = a[None, :] - a[:, None]
    dy = b[None, :] - b[:, None]
    norm = (dx**2 - certificate["alpha_squared"] * dy**2) % 5
    core = np.array([0, 1, -1, -1, 1], dtype=np.int64)[norm]
    assert np.array_equal(core @ core, 25 * np.eye(25, dtype=np.int64) - 1)
    blocks = shifted_williamson_blocks(fibres[[0, 2, 1, 3]], core).astype(np.int64)
    assert blocks.shape == (4, 51, 51)
    assert set(np.unique(blocks)) == {-1, 1}
    assert np.array_equal(blocks, blocks.transpose(0, 2, 1))
    assert all(np.array_equal(x @ y, y @ x) for i, x in enumerate(blocks) for y in blocks[:i])
    assert np.array_equal(sum(x @ x for x in blocks), 204 * np.eye(51, dtype=np.int64))
