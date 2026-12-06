from itertools import combinations

import numpy as np
import pytest
from sympy import I, Matrix, eye, zeros

from theory.code.quaternary_prefix_completion import complete_quaternary_prefix


def paley_six():
    # C+iI for the symmetric conference matrix on infinity and F_5.
    def exponent(i, j):
        if i == j:
            return 1
        if 0 in (i, j) or (i - j) % 5 in (1, 4):
            return 0
        return 2

    return Matrix(6, 6, exponent)


def gram(phases):
    units = phases.applyfunc(lambda e: I ** e)
    return units * units.H


@pytest.mark.parametrize("missing", range(6))
def test_each_deficiency_keeps_the_prescribed_rows(missing):
    prefix = paley_six()[:6 - missing, :]
    full = complete_quaternary_prefix(prefix)
    assert full[:prefix.rows, :] == prefix
    assert gram(full) == 6 * eye(6)


def test_negative_four_and_five_rows():
    seed = Matrix([[0] * 6, [0, 0, 0, 2, 2, 2]])
    assert gram(seed) == 6 * eye(2)
    assert complete_quaternary_prefix(seed) is None
    donor = paley_six()[1:, :]
    negative = seed.applyfunc(lambda e: (e + 2) % 4)
    prefix = donor.row_join(donor).col_join(seed.row_join(negative))
    assert gram(prefix) == 12 * eye(7)
    assert complete_quaternary_prefix(prefix) is None


def test_switched_donor_and_empty_prefix():
    donor = paley_six()
    negative = donor.applyfunc(lambda e: (e + 2) % 4)
    doubled = donor.row_join(donor).col_join(donor.row_join(negative))
    switched = Matrix(7, 12, lambda i, j: (doubled[11 - i, 11 - j] + 2 * i + j) % 4)
    full = complete_quaternary_prefix(switched)
    assert full[:7, :] == switched
    assert gram(full) == 12 * eye(12)
    assert gram(complete_quaternary_prefix(zeros(0, 4))) == 4 * eye(4)


def test_width_ten_eligible_lines_and_their_neighbors():
    # Direct search, independent of the solver's nullspace interpolation.
    real = np.array([1, 0, -1, 0], dtype=np.int8)
    imag = np.array([0, 1, 0, -1], dtype=np.int8)
    words = np.zeros((4**9, 10), dtype=np.uint8)
    labels = np.arange(len(words), dtype=np.uint32)
    for j in range(1, 10):
        words[:, j] = (labels >> (2 * (j - 1))) & 3

    def restrict(candidates, row):
        differences = (candidates - row) % 4
        keep = (real[differences].sum(1) == 0) & (imag[differences].sum(1) == 0)
        return candidates[keep]

    def phase_row(entries):
        return np.array(list(map(int, entries)), dtype=np.uint8)

    common = [phase_row(s) for s in ("0000000000", "0211113333", "0132202200")]
    for row in common:
        words = restrict(words, row)

    dead = phase_row("0320022210")
    live = phase_row("0323012120")
    leaf = phase_row("0123133012")
    failed_rows = [*common, live, leaf]
    for prefix in ([*common, dead], [*common, live], failed_rows):
        phases = Matrix([row.tolist() for row in prefix])
        assert gram(phases) == 10 * eye(len(prefix))
        masks = np.array(prefix[1:]) % 2
        for size in range(1, len(masks) + 1):
            for subset in combinations(masks, size):
                assert np.bitwise_xor.reduce(subset).any()

    assert len(restrict(words, dead)) == 0
    vertices = restrict(words, live)
    assert len(vertices) == 14
    neighbors = restrict(vertices, leaf)
    assert neighbors.tolist() == [phase_row("0301232021").tolist()]
    assert np.array_equal(neighbors[0] % 2, np.sum(failed_rows, axis=0) % 2)
    failed = Matrix([row.tolist() for row in failed_rows])
    assert complete_quaternary_prefix(failed) is None

    clique = ["0301232021", "0122030321", "0120322002", "0302021202",
              "0320200212", "0103220123"]
    full = Matrix([row.tolist() for row in [*common, live, *map(phase_row, clique)]])
    assert gram(full) == 10 * eye(10)


@pytest.mark.parametrize(
    "invalid",
    [[], [[0, 0, 0]], zeros(0, 6), [[0, 4]], [[0.0, 2.0]], [[0, 0], [0, 0]]],
)
def test_invalid_input(invalid):
    with pytest.raises(ValueError):
        complete_quaternary_prefix(invalid)
