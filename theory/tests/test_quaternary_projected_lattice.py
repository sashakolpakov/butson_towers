from math import comb, lcm

import numpy as np
import pytest
from sympy import GF, Matrix, Rational, ZZ_I, binomial
from sympy.matrices.normalforms import hermite_normal_form
from sympy.polys.matrices import DomainMatrix

from theory.code.finite_mod128 import paley_exponents
from theory.code.quaternary_fiber_donors import paley_quaternary_donor


def residue_rank(matrix, prime):
    return DomainMatrix.from_Matrix(Matrix(matrix)).convert_to(GF(prime)).rank()


@pytest.mark.parametrize(("width", "rows", "expected_ranks", "index", "unit_positions"), [
    (6, 3, (3,), 1, [0, 1, 2]),
    (6, 4, (3,), 9, []),
    (10, 3, (3, 3), 1, [0, 1, 2]),
    (10, 4, (3, 4), 5, []),
    (10, 5, (4, 5), 5, [4]),
    (18, 9, (9,), 1, list(range(9))),
    (18, 10, (9,), 81, []),
])
def test_local_ranks_against_actual_projected_gaussian_lattice(
        width, rows, expected_ranks, index, unit_positions):
    # The width-ten Paley conference matrix uses F_9. The other two
    # widths use prime fields. Exponents throughout encode powers of i.
    full = (1 - paley_exponents(9)) % 4 if width == 10 else paley_quaternary_donor(width - 1)
    phases = full[:rows]
    real = np.array([1, 0, -1, 0])[phases]
    imag = np.array([0, 1, 0, -1])[phases]
    if width == 10:
        # The two roots of x²+1 in F_5 give the two split residue maps.
        ranks = tuple(residue_rank(real + root * imag, 5) for root in (2, -2))
    else:
        # At the inert prime 3, restriction from F_9 doubles the rank.
        restricted = np.block([[real, -imag], [imag, real]])
        rank = residue_rank(restricted, 3)
        assert rank % 2 == 0
        ranks = (rank // 2,)
    assert ranks == expected_ranks

    # Use the actual Gaussian generators H e_0 and H(e_j-e_0)/(1+i).
    delta_re = real[:, 1:] - real[:, :1]
    delta_im = imag[:, 1:] - imag[:, :1]
    assert not np.any((delta_re + delta_im) % 2)
    gen_re = np.column_stack((real[:, 0], (delta_re + delta_im) // 2))
    gen_im = np.column_stack((imag[:, 0], (delta_im - delta_re) // 2))
    generators = np.block([[gen_re, -gen_im], [gen_im, gen_re]])
    basis = hermite_normal_form(Matrix(generators))
    assert abs(basis.det()) == index
    assert (index == 1) == all(r == rows for r in ranks)

    # In the ambient Gaussian lattice the unit shell consists of the
    # signed coordinate vectors and their i multiples. Membership in
    # the actual image is integrality in this full-rank column basis.
    inverse = basis.inv()
    present = [all(entry.q == 1 for entry in inverse.col(j)) for j in range(2 * rows)]
    expected = [j in unit_positions for j in range(rows)]
    assert present == expected + expected


@pytest.mark.parametrize("precision", [2, 3, 4])
def test_binary_interpolant_lifts_zero_and_one(precision):
    degree = 2 * precision - 1
    for prime in (2, 3, 5):
        for bit in (0, 1):
            for offset in (-4, -1, 1, 5):
                z = bit + offset * prime
                lifted = sum(comb(degree, j) * z**j * (1 - z)**(degree - j)
                             for j in range(precision, degree + 1))
                assert (lifted - bit) % prime**precision == 0


@pytest.mark.parametrize("precision", [2, 3, 4])
def test_fourth_root_interpolants_at_split_and_inert_primes(precision):
    for power in (1, 3):
        coefficients = [binomial(Rational(-power, 4), j) for j in range(precision)]
        denominator = lcm(*(int(c.q) for c in coefficients))
        scaled = [int(denominator * c) for c in coefficients]
        assert denominator & (denominator - 1) == 0
        for prime in (ZZ_I(2, 1), ZZ_I(2, -1), ZZ_I(3)):
            for exponent in range(4):
                unit = ZZ_I(0, 1)**exponent
                for offset in (ZZ_I(-1, 2), ZZ_I(1, 1), ZZ_I(2, -1)):
                    z = unit + prime * offset
                    scaled_value = z**power * sum(
                        (coefficient * (z**4 - 1)**j for j, coefficient in enumerate(scaled)),
                        ZZ_I.zero)
                    assert (scaled_value - denominator * unit**power) % prime**precision == ZZ_I.zero
