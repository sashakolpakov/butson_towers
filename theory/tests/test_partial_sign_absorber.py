from itertools import product

import numpy as np
import pytest

from theory.code.partial_sign_absorber import (
    FlatSignAbsorber, SignAbsorber, _spectrum_frequency, _spectrum_sign,
    absorber_row_count, complete_sign_prefix, flat_absorber_row_count,
)


def check_gram(matrix, off_diagonal):
    height, width = matrix.shape
    assert np.all((matrix == 1) | (matrix == -1))
    assert np.array_equal(matrix.T @ matrix, height * np.eye(width, dtype=int) + off_diagonal)


def test_all_small_deficits_have_the_same_reserve():
    for a, b, c in product(range(-8, 9, 4), repeat=3):
        deficit = np.array([[0, a, b], [a, 0, c], [b, c, 0]])
        absorber = SignAbsorber(deficit, 8)
        assert absorber.row_count == absorber_row_count(3, 8) == 2 * (16 + 32)
        check_gram(absorber.materialize(), deficit)


def test_character_extension_and_simultaneous_digits():
    # Width 11 needs extra character bits. The first star must encode both
    # signs, and 28 uses three active digits in the same pair of columns.
    width = 11
    deficit = np.zeros((width, width), dtype=int)
    for i in range(width):
        for j in range(i):
            deficit[i, j] = deficit[j, i] = 4 * ((3*i + 5*j) % 15 - 7)
    deficit[0, 10] = deficit[10, 0] = 28
    absorber = SignAbsorber(deficit, 31)
    assert absorber.row_count == 10 * (64 + 64 + 128)
    check_gram(absorber.materialize(), deficit)


@pytest.mark.parametrize('width,bound', [(1, 128), (4, 0), (5, 3)])
def test_empty_absorber(width, bound):
    deficit = np.zeros((width, width), dtype=int)
    matrix = SignAbsorber(deficit, bound).materialize()
    assert matrix.shape == (0, width)
    check_gram(matrix, deficit)


def test_end_to_end_parity_correction_and_fixed_reserve():
    prefix = np.array([[1, 1, 1, -1], [-1, 1, 1, 1], [1, -1, -1, 1],
                       [-1, 1, 1, -1], [1, 1, 1, -1]])
    for height in range(1, len(prefix) + 1):
        frame = complete_sign_prefix(prefix[:height], 160, bound=8)
        assert np.array_equal(frame[:height], prefix[:height])
        assert frame.shape == (160, 4)
        check_gram(frame, np.zeros((4, 4), dtype=int))
        short = complete_sign_prefix(prefix[:height])
        assert np.array_equal(short[:height], prefix[:height])
        check_gram(short, np.zeros((4, 4), dtype=int))


def test_target_walsh_remainder_and_zero_length_prefix():
    prefix = [[1] * 9] * 6
    frame = complete_sign_prefix(prefix, 2060)
    assert np.array_equal(frame[:6], prefix)
    check_gram(frame, np.zeros((9, 9), dtype=int))
    for empty in ([], np.empty((0, 9), dtype=int)):
        frame = complete_sign_prefix(empty, 128, width=9)
        check_gram(frame, np.zeros((9, 9), dtype=int))


def test_invalid_inputs_and_capacity():
    for deficit in ([], [[1]], [[0, 4]], [[0, 4], [0, 0]], [[0, 2], [2, 0]],
                    [[0, 8], [8, 0]], [[False]]):
        with pytest.raises(ValueError):
            SignAbsorber(deficit, 4)
    for width, bound in [(0, 4), (4, -1), (True, 4)]:
        with pytest.raises(ValueError):
            absorber_row_count(width, bound)
    for prefix, target in [([[1, 0]], 32), ([[1, 1]], 6), ([[1], [1]], 1)]:
        with pytest.raises(ValueError):
            complete_sign_prefix(prefix, target)
    with pytest.raises(ValueError, match='reserve'):
        complete_sign_prefix([[1, 1]] * 3, 4)
    with pytest.raises(ValueError, match='bounded'):
        complete_sign_prefix([[1, 1]] * 3, 32, bound=0)


@pytest.mark.parametrize('side', [4, 8, 16])
def test_whole_low_spectrum_and_inverse_labels(side):
    pivot = np.array([_spectrum_sign(x, side) for x in range(side**2)])
    seen = set()
    for level in range(side):
        for copy in range(side // 2):
            mask = _spectrum_frequency(level, copy, side)
            assert mask not in seen and mask & (side**2 // 2)
            seen.add(mask)
            character = [1 - 2*((mask & x).bit_count() % 2) for x in range(side**2)]
            assert pivot @ character == -2*(side - 1) + 4*level


def test_flat_signed_fibers_residues_and_column_replay():
    width, side = 8, 16
    deficit = np.zeros((width, width), dtype=int)
    deficit[0, 1:] = [68, -52, 44, -28, 12, -8, 0]
    deficit[1, 2:] = [-36, 28, 28, -12, 8, -4]
    deficit += deficit.T.copy()
    absorber = FlatSignAbsorber(deficit, side=side)
    assert absorber.row_count == flat_absorber_row_count(width, side=side) == 5376
    frame = absorber.materialize()
    check_gram(frame, deficit)
    for j in (0, 4, 7):
        assert np.array_equal(np.fromiter(absorber.column(j), dtype=int), frame[:, j])
    # Large repeated quotients need several distinct fibers with the same size.
    repeated = np.full((12, 12), 36)
    np.fill_diagonal(repeated, 0)
    check_gram(FlatSignAbsorber(repeated, side=16).materialize(), repeated)


def test_flat_prefix_completion_and_width_only_reserve():
    width = 5
    prefix = np.array([[1, 1, 1, 1, -1], [1, -1, 1, -1, 1], [1, 1, 1, 1, 1]] * 5)
    reserve = flat_absorber_row_count(width, side=8)
    for target in (None, reserve + 32, reserve + 44):
        frame = complete_sign_prefix(prefix, target, method='flat', side=8)
        if target is not None:
            assert frame.shape == (target, width)
        assert np.array_equal(frame[:len(prefix)], prefix)
        check_gram(frame, np.zeros((width, width), dtype=int))
        recipe = complete_sign_prefix(prefix, target, method='flat', side=8, materialize=False)
        assert recipe.row_count == len(frame)
        assert np.array_equal(np.fromiter(recipe.column(2), dtype=int), frame[:, 2])
    default = FlatSignAbsorber(np.zeros((width, width), dtype=int), constant=2)
    assert default.side == 128
    assert default.row_count == flat_absorber_row_count(width, constant=2)


def test_flat_rejects_insufficient_explicit_capacities():
    with pytest.raises(ValueError, match='power of two'):
        flat_absorber_row_count(8, side=6)
    with pytest.raises(ValueError, match='magnitude'):
        FlatSignAbsorber([[0, 36], [36, 0]], side=4).materialize()
    with pytest.raises(ValueError, match='spectrum capacity'):
        FlatSignAbsorber(np.zeros((11, 11), dtype=int), side=4).materialize()
    with pytest.raises(ValueError, match='column index'):
        FlatSignAbsorber([[0]], side=4).column(1)
