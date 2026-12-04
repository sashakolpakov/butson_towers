from itertools import product
from math import prod

import pytest
from sympy import Matrix, eye, ones

from theory.code.scarpis_extension import paley_core
from theory.code.theta_kernel import (
    dephase_odd_frame, lift_theta_reflection, lift_theta_reflections, lift_theta_word, theta_kernel_matrix,
)


def test_zero_label_and_singular_slots_use_the_fixed_reflection():
    n = 12
    identity = Matrix(n, n, lambda i, j: 1 if n - 1 in (i, j) or i == j else -1)
    assert theta_kernel_matrix(n, 0) == identity
    # Each slot below has a weight-four representative.
    assert theta_kernel_matrix(n, 15 | (15 << 20)) == identity
    odd = identity.copy()
    odd.col_swap(0, 1)
    assert theta_kernel_matrix(n, 0, odd_component=True) == odd


@pytest.mark.parametrize("support", [(0, 2, 4, 6, 8, 10), (1, 3, 6, 7, 10, 11)])
def test_six_columns_are_replaced_by_the_products_of_the_other_five(support):
    n = 12
    expected = theta_kernel_matrix(n, 0).tolist()
    for row in expected:
        original = row.copy()
        for j in support:
            row[j] = prod(original[k] for k in support if k != j)
        last = row[-1]
        row[:] = [value * last for value in row]
    normal = sum(1 << j for j in support)
    if n - 1 in support:
        normal ^= (1 << n) - 1
    label = normal & ((1 << (n - 2)) - 1)
    # After the first slot, the remaining odd number of z's cancels the final z.
    assert theta_kernel_matrix(n, label, odd_component=True) == Matrix(expected)


@pytest.mark.parametrize("n", [12, 20])
@pytest.mark.parametrize("odd", [False, True])
def test_normalization_and_both_gram_congruences(n, odd):
    bits = n - 2
    slots = [(slot**3 + 37 * slot + 421) % (1 << bits) for slot in range(bits + 4)]
    label = sum(value << (bits * index) for index, value in enumerate(slots))
    matrix = theta_kernel_matrix(n, label, odd_component=odd)
    assert set(matrix) == {-1, 1}
    assert matrix[-1, :] == ones(1, n)
    assert matrix[:, -1] == ones(n, 1)
    for gram in (matrix * matrix.T, matrix.T * matrix):
        assert gram.diagonal() == ones(1, n) * n
        assert all(entry % 8 == 0 for entry in gram - n * eye(n))


def test_function_field_specialization_gives_the_paley_matrix_of_order_twelve():
    # These normals factor the normalized Paley isometry. Successively removing
    # them in reverse order decreases rank(g-I) from ten to zero.
    slots = [738, 858, 619, 576, 183, 95, 17, 12, 6, 3]
    label = sum(value << (10 * index) for index, value in enumerate(slots))
    matrix = theta_kernel_matrix(12, label)
    core, _ = paley_core(11)
    paley = Matrix(core.tolist()).row_join(ones(11, 1)).col_join(ones(1, 12))
    assert matrix == paley
    assert matrix * matrix.T == 12 * eye(12)


def eighth_root_sum(terms):
    """Coefficients in the power basis of exp(-πi/4), whose fourth power is -1."""
    coefficients = [0] * 4
    for weight, power in terms:
        residue = power % 8
        coefficients[residue % 4] += weight if residue < 4 else -weight
    return coefficients


def test_level_eight_fourier_transform_on_all_residues():
    for bit in (0, 1):
        sign = (-1) ** bit
        for residue in range(8):
            # Multiply both sides by sqrt(8). With this eighth root, i has power -2.
            actual = [(1, sign * residue), (-1, (sign + 4) * residue)]
            expected = []
            for other in (0, 1):
                other_sign = (-1) ** other
                weight = int(residue == other_sign % 8) - int(residue == (other_sign + 4) % 8)
                expected.append((2 * weight * (-1) ** (bit * other), 1 - 2 * (bit + other)))
            assert eighth_root_sum(actual) == eighth_root_sum(expected)


@pytest.mark.parametrize(("degree", "count"), [(3, 384), (4, 768)])
def test_transformed_shortest_orthogonal_coefficient(degree, count):
    # Count the unnormalized phases in the eight residue classes before
    # applying the scalar Fourier normalization for each entry.
    rows = list(product((-1, 1), repeat=4))
    prefixes = [()]
    for _ in range(degree):
        prefixes = [
            prefix + (row,)
            for prefix in prefixes for row in rows
            if all(sum(x * y for x, y in zip(row, old)) == 0 for old in prefix)
        ]
    phase_counts = [0] * 8
    for prefix in prefixes:
        phase_counts[sum(sum(row) for row in prefix) % 8] += 1
    phase_sum = eighth_root_sum((number, phase) for phase, number in enumerate(phase_counts))
    assert len(prefixes) == count
    # The normalized coefficient is -3/2 in either degree.
    assert phase_sum == [-3 * 2 ** (2 * degree - 1), 0, 0, 0]


@pytest.mark.parametrize(("order", "label", "odd"), [
    (4, 0, False), (16, 0, False), (12, -1, False),
    (12, 1 << 140, False), (12, 0.0, False), (12, 0, "yes"),
])
def test_rejects_inputs_outside_the_source(order, label, odd):
    with pytest.raises(ValueError):
        theta_kernel_matrix(order, label, odd_component=odd)


def test_odd_frame_reduction_preserves_the_dephased_hadamard_matrix():
    core, _ = paley_core(11)
    hadamard = Matrix(core.tolist()).row_join(ones(11, 1)).col_join(ones(1, 12))
    raw = Matrix(12, 12, lambda i, j: (-1)**(i + j // 2) * hadamard[i, j])
    assert dephase_odd_frame(9 * raw, 9) == hadamard


def test_nonintegral_odd_frame_reduces_to_a_six_column_theta_move():
    core, _ = paley_core(11)
    hadamard = Matrix(core.tolist()).row_join(ones(11, 1)).col_join(ones(1, 12))
    normal = Matrix([1, 1, 1, -1, -1, -1] + [0] * 6)
    numerator = hadamard * (3 * eye(12) - normal * normal.T)
    signs = dephase_odd_frame(numerator, 3)
    # Individual entry defects can be odd even though their row and column
    # sums are even. This input is a nonintegral rational isometry of a frame.
    assert any(entry % 3 for entry in numerator)
    defects = (numerator - 3 * signs) / 4
    assert any(entry % 2 for entry in defects)
    assert all(total % 2 == 0 for total in defects * ones(12, 1))
    assert all(total % 2 == 0 for total in ones(1, 12) * defects)
    for raw, reduced in ((numerator, signs), (numerator.T, signs.T)):
        marked = [i for i in range(12) if all(abs(x) == 3 for x in raw.row(i))]
        assert len(marked) > 1
        for i in marked:
            assert raw.row(i) == 3 * reduced.row(i)
        gram_error = reduced * reduced.T - 12 * eye(12)
        assert set(gram_error) == {-8, 0, 8}
    # Append the support of the rational reflection to the Paley word.
    slots = [738, 858, 619, 576, 183, 95, 17, 12, 6, 3, 63]
    label = sum(value << (10 * index) for index, value in enumerate(slots))
    assert signs == theta_kernel_matrix(12, label, odd_component=True)
    assert dephase_odd_frame(3 * numerator, 9) == signs

    # Rotate the last two coordinates on both sides. The rational rotation
    # equals the identity modulo four and removes the sign row and column.
    rotation = 25 * eye(12)
    rotation[-2:, -2:] = Matrix([[-7, 24], [-24, -7]])
    unmarked = rotation * numerator * rotation
    denominator = 3 * 25**2
    assert any(abs(x) != denominator for x in unmarked[-1, :])
    assert any(abs(x) != denominator for x in unmarked[:, -1])
    assert dephase_odd_frame(unmarked, denominator) == signs


def test_odd_frame_reduction_rejects_invalid_frames():
    core, _ = paley_core(11)
    hadamard = Matrix(core.tolist()).row_join(ones(11, 1)).col_join(ones(1, 12))
    for denominator in (0, 2, -3, 1.5, True):
        with pytest.raises(ValueError, match="denominator"):
            dephase_odd_frame(hadamard, denominator)
    for matrix in (ones(4, 4), ones(16, 16), ones(12, 11)):
        with pytest.raises(ValueError, match="order"):
            dephase_odd_frame(matrix, 1)
    with pytest.raises(ValueError, match="odd integer"):
        dephase_odd_frame(hadamard / 3, 1)
    damaged = hadamard.copy()
    damaged[0, -1] = 0
    with pytest.raises(ValueError, match="odd integer"):
        dephase_odd_frame(damaged, 1)
    with pytest.raises(ValueError, match="Gram"):
        dephase_odd_frame(ones(12, 12), 1)


@pytest.mark.parametrize("p", [3, 5])
def test_rational_word_and_its_reverse_start_from_the_supplied_group_point(p):
    core, _ = paley_core(11)
    hadamard = Matrix(core.tolist()).row_join(ones(11, 1)).col_join(ones(1, 12))
    raw = Matrix(12, 12, lambda i, j: (-1)**(i + j // 2) * hadamard[i, j])
    slots = [738, 858, 619, 576, 183, 95, 17, 12, 6, 3]
    inverse = sum(slot << (10 * i) for i, slot in enumerate(reversed(slots)))
    numerator, denominator = lift_theta_word(9 * raw, 9, p, inverse)
    assert numerator * numerator.T == 12 * denominator**2 * eye(12)
    assert dephase_odd_frame(numerator, denominator) == theta_kernel_matrix(12, 0)

    label = sum(slot << (10 * i) for i, slot in enumerate(slots))
    recovered, q = lift_theta_word(numerator, denominator, p, label)
    assert recovered * recovered.T == 12 * q**2 * eye(12)
    assert dephase_odd_frame(recovered, q) == hadamard


@pytest.mark.parametrize("p", [3, 5])
@pytest.mark.parametrize("support", [(3, 5, 8, 12, 17, 19), tuple(range(10))])
def test_lifting_one_reflection_matches_the_sign_product_and_its_denominator_bound(p, support):
    n = 20
    core, _ = paley_core(19)
    hadamard = Matrix(core.tolist()).row_join(ones(19, 1)).col_join(ones(1, n))
    expected = hadamard.tolist()
    for row in expected:
        factor = prod(row[j] for j in support)
        for j in support:
            row[j] *= factor
        last = row[-1]
        row[:] = [last * entry for entry in row]
    support_mask = sum(1 << j for j in support)
    normal = support_mask
    if n - 1 in support:
        normal ^= (1 << n) - 1
    label = normal & ((1 << (n - 2)) - 1)
    numerator, q = lift_theta_word(hadamard, 1, p, label, odd_component=True)
    assert lift_theta_reflection(hadamard, 1, p, support_mask) == (numerator, q)
    assert dephase_odd_frame(numerator, q) == Matrix(expected)
    assert numerator * numerator.T == n * q**2 * eye(n)
    assert numerator.T * numerator == n * q**2 * eye(n)
    bound = 1
    while 2 * bound < len(support):
        bound *= p
    assert bound % q == 0
    assert all(entry % 2 for entry in numerator)


def test_lift_rejects_bad_prime_and_word():
    core, _ = paley_core(11)
    hadamard = Matrix(core.tolist()).row_join(ones(11, 1)).col_join(ones(1, 12))
    assert lift_theta_reflections(hadamard, 1, 3, []) == (hadamard, 1)
    for p in (2, 9, -3, 3.0):
        with pytest.raises(ValueError, match="odd prime"):
            lift_theta_word(hadamard, 1, p, 0)
    for normal in (-3, 0, 15, 3 << 11, 3.0):
        with pytest.raises(ValueError, match="support mask"):
            lift_theta_reflection(hadamard, 1, 3, normal)
    with pytest.raises(ValueError, match="label"):
        lift_theta_word(hadamard, 1, 3, 1 << 140)
