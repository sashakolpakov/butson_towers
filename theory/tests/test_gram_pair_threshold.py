import numpy as np
import pytest


@pytest.mark.parametrize("n", [3, 4, 5])
def test_all_dephased_sign_squares(n):
    # Row and column sign changes preserve both defect graphs.
    bits = (n - 1) ** 2
    for start in range(0, 1 << bits, 512):
        words = np.arange(start, min(start + 512, 1 << bits))
        signs = 1 - 2 * ((words[:, None] >> np.arange(bits)) & 1)
        matrices = np.ones((len(words), n, n), dtype=np.int64)
        matrices[:, 1:, 1:] = signs.reshape(-1, n - 1, n - 1)
        transposes = matrices.swapaxes(1, 2)
        row_degrees, col_degrees = [
            np.count_nonzero(gram, axis=2) - 1
            for gram in (matrices @ transposes, transposes @ matrices)
        ]
        rows = np.count_nonzero(row_degrees, axis=1)
        cols = np.count_nonzero(col_degrees, axis=1)
        for degrees, opposite_count in ((row_degrees, cols), (col_degrees, rows)):
            assert np.all((degrees == 0) | (degrees * opposite_count[:, None] >= n))
        row_edges = row_degrees.sum(axis=1) // 2
        col_edges = col_degrees.sum(axis=1) // 2
        assert np.all((row_edges == 0) == (col_edges == 0))
        assert np.all((row_edges == 0) | (4 * row_edges * col_edges >= n**2))


def test_adaptive_rectangle_count_bound():
    rng = np.random.default_rng(241)
    for n in (12, 20):
        original = rng.choice([-1, 1], (n, n))
        for _ in range(50):
            rows = np.flatnonzero(rng.integers(0, 2, n))
            cols = np.flatnonzero(rng.integers(0, 2, n))
            if not len(rows) or not len(cols):
                continue
            flipped = original.copy()
            flipped[np.ix_(rows, cols)] *= -1
            for matrix, new, active, coordinates in (
                (original, flipped, rows, cols), (original.T, flipped.T, cols, rows)
            ):
                gram = matrix @ matrix.T
                new_gram = new @ new.T
                difference = np.count_nonzero(np.triu(new_gram, 1)) - np.count_nonzero(np.triu(gram, 1))
                degrees = np.count_nonzero(gram[active], axis=1) - 1
                restricted = matrix[:, coordinates]
                scores = restricted @ restricted[active].T
                squared_width = len(coordinates) ** 2
                lower = np.sum(scores**2) - squared_width * (len(active) ** 2 + 2 * degrees.sum())
                assert difference * squared_width >= lower


def test_single_cell_attains_rectangle_bound_on_both_axes():
    n = 32
    hadamard = np.array([[(-1) ** (i & j).bit_count() for j in range(n)] for i in range(n)])
    damaged = hadamard.copy()
    damaged[3, 5] *= -1
    for gram in (damaged @ damaged.T, damaged.T @ damaged):
        assert np.count_nonzero(np.triu(gram, 1)) == n - 1
