import numpy as np
import pytest

from theory.code.quaternary_fiber_donors import paley_quaternary_donor, ternary_power_donor


def check_donor(exponents, order):
    assert exponents.shape == (order, order)
    assert set(np.unique(exponents)) <= {0, 1, 2, 3}
    real = np.array([1, 0, -1, 0])[exponents]
    imag = np.array([0, 1, 0, -1])[exponents]
    np.testing.assert_array_equal(real @ real.T + imag @ imag.T, order * np.eye(order, dtype=int))
    np.testing.assert_array_equal(real @ imag.T, imag @ real.T)


@pytest.mark.parametrize("exponent", range(5))
def test_ternary_powers(exponent):
    check_donor(ternary_power_donor(exponent), 2 * 3**exponent)


@pytest.mark.parametrize(("prime", "order"), [(3, 2), (5, 6), (7, 4), (11, 6), (17, 18), (43, 22)])
def test_distinct_paley_branches(prime, order):
    check_donor(paley_quaternary_donor(prime), order)


def test_invalid_orders():
    with pytest.raises(ValueError):
        paley_quaternary_donor(9)
    with pytest.raises(ValueError):
        paley_quaternary_donor(2)
    with pytest.raises(ValueError):
        ternary_power_donor(-1)
