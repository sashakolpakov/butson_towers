"""Check the full ramified residue rectangle by exact Gaussian elimination."""

import numpy as np
import pytest
from sympy import I, Matrix, eye

from theory.code.quaternary_panel_parity import saturated_panel_parity
from theory.tests.test_quaternary_four_bank_profiles import ORDER_TEN, ORDER_FOURTEEN


def exponents(rows):
    return np.array([list(map(int, row)) for row in rows])


def units(rows):
    return Matrix([[(1, I, -1, -I)[e] for e in row] for row in rows])


def split(square, columns, omit):
    keep = [g for g in range(len(square)) if g not in omit]
    rest = [j for j in range(len(square)) if j not in columns]
    return (square[np.ix_(omit, columns)], square[np.ix_(keep, columns)],
            square[np.ix_(keep, rest)])


def check_elimination(d, a, b):
    result = saturated_panel_parity(d, a, b)
    left, kept, right = map(units, (d, a, b))
    forced = -left.H.inv() * kept.H * right
    full = left.row_join(forced).col_join(kept.row_join(right))
    assert (full.H * full).applyfunc(lambda z: z.expand()) == full.rows*eye(full.rows)
    for r in range(forced.rows):
        for j in range(forced.cols):
            x, y = forced[r, j].expand().as_real_imag()
            assert x.q % 2 and y.q % 2
            assert (x.p + y.p) % 2 == 1 ^ (result.missing_mask[r] * result.column_residues[j])
    return result


def test_a_genuine_retained_frame_forces_nonconstant_failure():
    d = exponents(['00', '02'])
    a = exponents(['03', '01', '02', '00'])
    b = exponents(['3333', '1320', '3110', '2201'])
    result = check_elimination(d, a, b)
    assert result.missing_mask == (1, 1)
    assert result.retained_weights == (1, 1, 0, 0)
    assert result.right_relation == result.column_residues == (1, 1, 0, 0)
    assert result.phase_components == ((0, 1, 2, 3),)
    assert result.component_bits == (0,)
    assert not result.passes and not result.feasible_after_phasing
    # All row gauges must be carried into the join. The common column gauges
    # can be independent on each side, including permutations of right columns.
    native_phases = np.array([3, 1, 0, 0, 1, 2])[:, None]
    d = (d + native_phases[:2] + [3, 1]) % 4
    a = (a + native_phases[2:] + [3, 1]) % 4
    b = ((b + native_phases[2:] + [3, 0, 2, 0]) % 4)[:, ::-1]
    assert check_elimination(d, a, b).column_residues == (0, 0, 1, 1)


def test_constant_failure_can_persist_or_be_corrected_by_a_component():
    a = exponents(['00', '02', '02', '00'])
    b = exponents(['1022', '0102', '2010', '2201'])
    fixed = check_elimination(exponents(['00', '02']), a, b)
    assert fixed.column_residues == (1, 1, 1, 1)
    assert not any(fixed.component_bits) and not fixed.feasible_after_phasing

    d, a, b = split(exponents(ORDER_TEN), (0, 1, 2, 7), (1, 3, 4, 8))
    original = check_elimination(d, a, b)
    assert original.passes and original.right_relation == (1,)*6
    assert original.phase_components == ((0,), (1, 2, 3, 4, 5))
    assert original.component_bits == (1, 1)
    b[0] = (b[0]+1) % 4
    altered = check_elimination(d, a, b)
    assert not altered.passes and altered.feasible_after_phasing
    assert altered.column_residues == (1,)*6
    b[1:] = (b[1:]+1) % 4
    assert check_elimination(d, a, b).passes


def test_mixed_odd_prime_determinant_and_ramified_valuation_hypothesis():
    d, a, b = split(exponents(ORDER_FOURTEEN), range(6), range(6))
    z = units(d).det().expand()
    assert (z*z.conjugate()).expand() == 14400
    assert check_elimination(d, a, b).passes
    # Both interiors have binary corank one. The next valuation digit differs.
    for omit in ((0, 1, 3, 4), (0, 1, 3, 6)):
        d, a, b = split(exponents(ORDER_TEN), range(4), omit)
        z = units(d).det().expand()
        assert (z*z.conjugate()).expand() in (32, 64)
        with pytest.raises(ValueError, match='valuation'):
            saturated_panel_parity(d, a, b)


def test_hypotheses_are_checked_before_the_congruence():
    d = exponents(['00', '02'])
    a = exponents(['03', '01', '02', '00'])
    b = exponents(['3333', '1320', '3110', '2201'])
    with pytest.raises(ValueError, match='width'):
        saturated_panel_parity(d, a[:-1], b[:-1])
    b[0, 0] = 0
    with pytest.raises(ValueError, match='orthogonal'):
        saturated_panel_parity(d, a, b)
