import numpy as np
import pytest

from search.code.dyadic_partial_lift import sylvester
from theory.code.complementary_matrix_packets import cyclic_evaluation, dyadic_packet, packet_sum
from theory.code.dyadic_modular_orders import symmetric_paley
from theory.code.fourth_power_orders import checked_fibres


def spread(packet, blocks, odd_factor=1):
    taps = np.kron(packet.taps, np.eye(odd_factor, dtype=np.int64))
    colours = np.repeat(packet.colours, odd_factor)
    change = np.zeros_like(taps[0])
    for colour, block in enumerate(blocks):
        indices = np.flatnonzero(colours == colour)
        assert block.shape == (len(indices), len(indices))
        change[np.ix_(indices, indices)] = block
    return cyclic_evaluation(taps @ change)


def assert_hadamard(matrix):
    assert np.isin(matrix, (-1, 1)).all()
    gram = len(matrix) * np.eye(len(matrix), dtype=np.int64)
    assert np.array_equal(matrix @ matrix.T, gram)
    assert np.array_equal(matrix.T @ matrix, gram)


@pytest.mark.parametrize("width", [2, 4, 8, 16])
def test_arbitrary_completed_tail_and_literal_cyclic_signs(width):
    if width < 8:
        packet = dyadic_packet(2, width)
        b = 1
        donor = sylvester(width // 2)
    else:
        packet = packet_sum(1, dyadic_packet(1, width // 4))
        assert packet.length == 3 and packet.width == width
        b = 3
        paley = np.array([[2 * ((row >> j) & 1) - 1 for j in range(12)]
                          for row in symmetric_paley(11)], dtype=np.int64)
        donor = np.kron(sylvester(width // 8), paley)
    # Independent row/column permutations and signs on the second colour.
    second = np.roll(donor, 1, axis=1).copy()
    second[::2, :] *= -1
    result = spread(packet, (donor, second), b)
    assert len(result) == width * packet.length * b
    assert_hadamard(result)


def design_coefficients(packet):
    pattern = np.array([[1, 2, 3, 4], [-2, 1, -4, 3],
                        [-3, 4, 1, -2], [-4, -3, 2, 1]])
    result = []
    for j in range(1, 5):
        coefficient = np.where(abs(pattern) == j, np.sign(pattern), 0)
        block = np.kron(sylvester(packet.width // 8), coefficient)
        result.append(spread(packet, (block, block)))
    return result


@pytest.mark.parametrize("width", [8, 16])
def test_full_four_variable_design_and_nonsymmetric_substitution(width):
    packet = packet_sum(2, dyadic_packet(1, width // 4))
    coeffs = design_coefficients(packet)
    order = 5 * width
    assert np.array_equal(sum(abs(e) for e in coeffs), np.ones((order, order)))
    gram = (order // 4) * np.eye(order, dtype=np.int64)
    for i, a in enumerate(coeffs):
        assert np.array_equal(a @ a.T, gram) and np.array_equal(a.T @ a, gram)
        for b in coeffs[:i]:
            assert not np.any(a @ b.T + b @ a.T)
            assert not np.any(a.T @ b + b.T @ a)

    ones = np.ones((3, 3), dtype=np.int64)
    other = ones - 2 * np.eye(3, dtype=np.int64)
    blocks = [np.roll(w, 1, axis=1) for w in (ones, other, other, other)]
    assert not np.array_equal(blocks[1], blocks[1].T)
    matrix = sum(np.kron(a, w) for a, w in zip(coeffs, blocks, strict=True))
    assert_hadamard(matrix)


def test_actual_reversible_fourth_power_donor():
    coeffs = design_coefficients(dyadic_packet(1, width=8))
    blocks = checked_fibres()
    assert blocks.shape == (4, 3**4, 3**4)
    matrix = sum(np.kron(a, w) for a, w in zip(coeffs, blocks, strict=True))
    assert_hadamard(matrix)
