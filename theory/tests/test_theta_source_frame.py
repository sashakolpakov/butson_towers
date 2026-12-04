import pytest
from sympy import eye

from theory.code.theta_kernel import theta_kernel_matrix
from theory.code.theta_source_frame import _reflection_word, theta_source_frame


@pytest.mark.parametrize(("n", "prime", "label", "odd"), [
    (12, 3, 0, False),
    (12, 5, 0, True),
    (20, 3, 421 | (85103 << 18), False),
    (36, 5, (1 << 107) + 31, True),
    (12, 101, 63 | (661 << 10), False),
])
def test_absolute_source_label_without_a_hadamard_seed(n, prime, label, odd):
    numerator, denominator = theta_source_frame(n, label, prime, odd_component=odd)
    residual = denominator
    while residual % prime == 0:
        residual //= prime
    assert residual == 1
    if denominator > 1:
        assert any(int(value) % prime for value in numerator)
    assert all(int(value) % 2 for value in numerator)
    expected_gram = n * denominator**2 * eye(n)
    assert numerator * numerator.T == expected_gram
    assert numerator.T * numerator == expected_gram
    # Compare the actual signs in their requested order without dephasing
    # the answer a second time.
    signs = numerator.applyfunc(lambda x: 1 if x * denominator % 4 == 1 else -1)
    assert signs == theta_kernel_matrix(n, label, odd_component=odd)


def test_factorization_of_a_totally_singular_shear():
    n = 12
    d = n - 2
    basis = [(1 << i) | (1 << d) for i in range(d)]
    u, v = 0b1111, 0b11110000
    target = [
        x ^ (v if (u & x).bit_count() % 2 else 0)
        ^ (u if (v & x).bit_count() % 2 else 0)
        for x in basis
    ]
    word = _reflection_word(basis, target, n)
    assert len(word) == 4
    assert all(w.bit_count() % 4 == 2 for w in word)
    for normal in word:
        basis = [x ^ normal if (x & normal).bit_count() % 2 else x for x in basis]
    assert basis == target


def test_paley_source_label_returns_its_integral_endpoint():
    # The order-12 Paley source label verified in test_theta_kernel.py.
    slots = [738, 858, 619, 576, 183, 95, 17, 12, 6, 3]
    label = sum(value << (10 * i) for i, value in enumerate(slots))
    numerator, denominator = theta_source_frame(12, label, 5)
    assert denominator == 1
    assert numerator == theta_kernel_matrix(12, label)
    assert numerator * numerator.T == 12 * eye(12)
    with pytest.raises(ValueError, match="odd prime"):
        theta_source_frame(12, label, 9)


@pytest.mark.parametrize(("n", "label", "p"), [(16, 0, 3), (12, -1, 3), (12, 0, 2), (12, 0, 9)])
def test_invalid_source_frame_input(n, label, p):
    with pytest.raises(ValueError):
        theta_source_frame(n, label, p)
