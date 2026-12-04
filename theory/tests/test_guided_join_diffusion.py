from dataclasses import replace
from random import Random

import numpy as np
import pytest
from sympy import Matrix, Rational, S, eye, zeros

from search.code.dyadic_partial_lift import sylvester
from theory.code.guided_join_diffusion import _descending_step, guided_join_drift
from theory.code.two_axis_score_extension import TwoAxisWitness, build_two_axis_extension, sample_two_axis_extension
from theory.tests.test_two_axis_score_extension import example


def frobenius_squared(matrix):
    return sum(entry**2 for entry in matrix)


@pytest.mark.parametrize("first_sign", (-1, 1))
def test_exact_energy_and_pivots_on_the_fixed_witness(first_sign):
    a, h, k, z, w, y, v = example()
    y = first_sign * np.array(y)
    v = first_sign * np.array(v)
    witness = build_two_axis_extension(a, h, k, z, w, y, v)
    before = witness.matrix.copy()
    result = guided_join_drift(witness)
    assert result.reason is None and result.step > 0 and result.step.is_Rational
    assert result.energy_at(result.step) < result.energy_at(0)
    assert result.energy_coefficients == (Rational(1609184, 2401), -256, 64, 0, 32)
    assert result.signed_score_bins == ((-2, (1, 3)), (2, (0, 2)))
    assert result.center[:, 0] == -Matrix(v)
    assert result.center[0, :] == -Matrix(y).T
    assert result.direction[:, 0] == zeros(8, 1)
    assert result.direction[0, :] == zeros(1, 8)
    assert result.direction * Matrix(y) == zeros(8, 1)
    assert result.direction.T * Matrix(v) == zeros(8, 1)
    full = Matrix(witness.matrix)
    small = witness.added_index
    target = zeros(full.rows, 1)
    target[small] = full.rows
    for step in (S.Zero, result.step / 2, result.step):
        corner = result.center + step * result.direction
        assert all(abs(x) <= 1 for x in corner)
        candidate = full.copy()
        candidate[small:, small:] = corner
        assert candidate * candidate[small, :].T == target
        assert candidate.T * candidate[:, small] == target
        assert candidate[:small + 1, :] == full[:small + 1, :]
        assert candidate[:, :small + 1] == full[:, :small + 1]
        assert result.energy_at(step) == frobenius_squared(candidate * candidate.T - full.rows * eye(full.rows))
    assert result.endpoint == result.center + result.step * result.direction
    np.testing.assert_array_equal(witness.matrix, before)
    with pytest.raises(TypeError):
        result.center[0, 0] = 1


def test_signed_bin_projection_and_analytic_corner_energy():
    witness = build_two_axis_extension(*example())
    result = guided_join_drift(witness)
    full, a = Matrix(witness.matrix), witness.added_index
    head, b, c = full[:a, :a], full[:a, a:], full[a:, :a].T
    large = b.cols
    w = b[:, 0]
    v, y = -full[a:, a], -full[a, a:].T
    pi = zeros(a)
    for _, members in result.signed_score_bins:
        indicator = Matrix([w[i] if i in members else 0 for i in range(a)])
        pi += indicator * indicator.T / len(members)
    k_star = c.T * head.T * (eye(a) - pi) * b / large
    pin = eye(large)[:, 0]
    left, right = pin.row_join(v), pin.row_join(y)
    p = eye(large) - left * (left.T * left).inv() * left.T
    q = eye(large) - right * (right.T * right).inv() * right.T
    assert result.direction == -p * k_star * q

    k = c.T * head.T * b / large
    def variable_energy(z):
        return (4 * large * sum(k.multiply_elementwise(z))
                + 2 * frobenius_squared(z * b.T) + 2 * frobenius_squared(c * z)
                - 2 * full.rows * frobenius_squared(z) + frobenius_squared(z * z.T))
    for s in (Rational(1, 7), result.step, 2):
        expected_difference = variable_energy(result.center + s * result.direction) - variable_energy(result.center)
        assert result.energy_at(s) - result.energy_at(0) == expected_difference


def test_normal_sampler_entry_and_independence_from_the_old_corner_fill():
    small, large = sylvester(4), sylvester(8)
    witness = sample_two_axis_extension(small, large, large, planting_energy=1, rng=Random(0))
    assert isinstance(witness, TwoAxisWitness)
    result = guided_join_drift(witness)
    assert result.step is not None
    changed = witness.matrix.copy()
    changed[5:, 5:] *= -1
    assert guided_join_drift(replace(witness, matrix=changed)) == result


def test_zero_direction_and_additive_center_outside_cube_are_distinguished():
    h = sylvester(2)
    witness = build_two_axis_extension(h, h, h, (1, 1), (1, 1), (1, 1), (1, 1))
    assert isinstance(witness, TwoAxisWitness)
    result = guided_join_drift(witness)
    assert result.step is None and result.endpoint is None
    assert result.reason == "the projected signed-bin direction vanishes"
    assert result.direction == zeros(2)
    assert result.energy_at(0) == 0

    h = sylvester(8)
    witness = build_two_axis_extension(sylvester(4), h, h, (-1, -1, -1, 1), (-1, -1, -1, 1),
                                       (1, 1, -1, -1, 1, -1, 1, 1), (1, -1, 1, 1, 1, 1, 1, 1))
    assert isinstance(witness, TwoAxisWitness)
    result = guided_join_drift(witness)
    assert result.step is None and any(abs(x) > 1 for x in result.center)
    assert result.reason == "the additive margin center is outside the sign cube"


def test_ray_search_distinguishes_late_decrease_from_tangency():
    # E(s)-E(0)=s(1-s)(1-2s) first grows and then dips below zero.
    step = _descending_step((4, 1, -3, 2, 0), S(2))
    assert step.is_Rational and Rational(1, 2) < step < 1
    assert _descending_step((4, 1, -3, 2, 0), Rational(1, 2)) is None
    assert _descending_step((4, 1, -2, 1, 0), S(2)) is None
    assert _descending_step((4, 0, 0, 0, 0), S(2)) is None
    assert _descending_step((4, 0, -1, 0, 1), S(2)) == Rational(1, 4)


def test_malformed_witness_and_modified_native_data_are_rejected():
    with pytest.raises(ValueError, match="two-axis sign witness"):
        guided_join_drift(np.ones((4, 4), dtype=int))
    witness = build_two_axis_extension(*example())
    damaged = witness.matrix.copy()
    damaged[0, 1] *= -1
    with pytest.raises(ValueError, match="source panels"):
        guided_join_drift(replace(witness, matrix=damaged))
    damaged = witness.matrix.copy()
    damaged[4, 5] *= -1
    with pytest.raises(ValueError, match="native equations"):
        guided_join_drift(replace(witness, matrix=damaged))
