"""Exact controls for simultaneous row proposals on one quaternion donor."""

from itertools import product

import numpy as np
import pytest

from theory.tests.test_quaternary_scalar_group_frames import (
    LEFT, check_quaternion_blocks_and_gram, paley_quaternion_blocks,
)
from theory.tests.test_quaternion_scalar_group_extra_row import (
    fine_design, group_matrix, spatial_matrices,
)


def test_common_flip_characterization():
    symbols = np.array(list(product((-1, 1), repeat=4)))
    matrices = np.einsum("sq,qij->sij", symbols, LEFT)
    reflected = matrices - 2 * symbols[:, 0, None, None] * np.eye(4, dtype=int)
    for i, first in enumerate(symbols):
        for j, second in enumerate(symbols):
            original = matrices[i] @ matrices[j].T
            after = reflected[i] @ reflected[j].T
            same_line = np.array_equal(first, second) or np.array_equal(first, -second)
            assert np.array_equal(original, after) == same_line


@pytest.mark.parametrize("prime", [19, 83])
def test_shared_and_distinct_donor_flips(prime):
    donor = paley_quaternion_blocks(prime)
    size = len(donor)
    eye = np.eye(size, dtype=int)
    diagonal_flips = donor - 2 * eye
    np.testing.assert_array_equal(diagonal_flips @ diagonal_flips.T, size * eye)
    np.testing.assert_array_equal(donor @ diagonal_flips.T, size * eye - 2 * donor)
    check_quaternion_blocks_and_gram(diagonal_flips)

    rows_by_orbit = {}
    for group in donor.reshape(size // 4, 4, size):
        symbol = group[:, 0]
        rotations = [sign * unit for unit in LEFT for sign in (-1, 1)]
        orientation = min(rotations, key=lambda rot: tuple(rot @ symbol))
        oriented = orientation @ group
        rows_by_orbit.setdefault(tuple(oriented[:, 0]), []).append(oriented)
    assert len(rows_by_orbit) <= 2
    largest = max(rows_by_orbit.values(), key=len)
    assert len(largest) >= (size // 4 + 1) // 2
    common_flips = np.vstack(largest)
    for start in range(0, len(common_flips), 4):
        symbol_real = common_flips[start, 0]
        common_flips[start:start + 4, :4] -= 2 * symbol_real * np.eye(4, dtype=int)
    check_quaternion_blocks_and_gram(common_flips)


def test_infinity_residue_for_arbitrary_coarse_and_spatial_signs():
    weights, suffix, t, h = (4, 1, 3), 8, 12, 12
    u, v, w, character = fine_design(weights, suffix)
    conf, spatial = spatial_matrices(h - 1)
    infinity_rows = group_matrix(u, v, w, t, conf, spatial)[::h]
    random = np.random.default_rng(3131)
    words = random.choice((-1, 1), size=(20, sum(weights), h))
    expanded = (words[:, :, None, :] * character[None, None, :, None]).reshape(20, -1)
    residues = (infinity_rows @ expanded.T) % 8
    np.testing.assert_array_equal(residues, np.full_like(residues, 4))
