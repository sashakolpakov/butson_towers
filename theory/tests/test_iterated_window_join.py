from itertools import product

import pytest
from sympy import Matrix, Rational, eye, kronecker_product, zeros

from search.code.dyadic_partial_lift import sylvester
from theory.code.dyadic_modular_orders import symmetric_paley
from theory.code.iterated_window_join import (
    _iterate_row,
    _update_budget,
    _weighted_fit_map,
    certify_iterated_panel,
    complete_iterated_join,
)
from theory.tests.test_local_join_criterion import unpack
from theory.tests.test_sign_window_join import correlated_join


def test_tied_initial_sign_is_corrected_by_the_second_rational_fit():
    columns = [(1,) + s for s in product((-1, 1), repeat=5)]
    panel = Matrix(columns).T
    weights = [Rational(1, 3)] * panel.cols
    fit_map = _weighted_fit_map(panel, weights)
    coefficients = Matrix([-Rational(1, 6)] * 6)
    signs = Matrix([1] * (panel.cols - 1) + [-1])
    baseline = signs - panel.T * coefficients
    assert baseline[-1] == 0
    wrong_first_fit, used = _iterate_row(panel, fit_map, baseline, 1)
    assert used == 1 and wrong_first_fit != signs
    values, used = _iterate_row(panel, fit_map, baseline, 5)
    assert used == 2 and values == signs
    assert fit_map * (values - baseline) == coefficients


def test_finite_budget_handles_strict_threshold_and_nearly_unit_contraction():
    near_one = 1 - Rational(1, 10**60)
    assert _update_budget(Rational(7, 8), 1, 3) == 1
    assert _update_budget(Rational(1), 1, Rational(1)) is None
    assert _update_budget(Rational(8), 1, near_one) == 4 * 10**60 + 1
    for numerator in range(1, 13):
        q = Rational(numerator, 13)
        energy = Rational(41, 5)
        steps = _update_budget(energy, 2, q)
        assert energy * q ** (steps - 1) < 2


def test_spectral_checks_and_immediate_recovery_do_not_require_lp_error_bound():
    panel = Matrix.ones(1, 16)
    # A loose upper bound fails the LP inequality, but H0 < L/d still
    # certifies that initial nearest signs are exact if a solution exists.
    cert = certify_iterated_panel(panel, [1] * 16, 64, gram_bounds=(16, 200))
    assert cert.accepted and cert.max_updates == 1 and cert.contraction_bound >= 1
    assert certify_iterated_panel(panel, [1] * 16, 64, gram_bounds=(17, 200)).reason == "lower_gram_bound"
    assert certify_iterated_panel(panel, [1] * 16, 64, gram_bounds=(8, 15)).reason == "upper_gram_bound"
    with pytest.raises(ValueError, match="rational"):
        certify_iterated_panel(panel, [1.0] * 16, 64)


def test_unavailable_contraction_is_inconclusive_on_a_completable_join():
    args = correlated_join()
    result = complete_iterated_join(*args, columns=range(12), weights=[1] * 12, gram_bounds=(12, 12))
    assert result.status == "iteration_certificate_rejected"
    assert result.weighted_certificate.reason == "iteration_contraction_bound"
    assert result.weighted_certificate.max_updates is None and not result.excludes_all_completions
    with pytest.raises(ValueError, match="per selected"):
        complete_iterated_join(*args, columns=range(12), weights=[1])


def test_verified_nonzero_gap_window_excludes_the_join_with_exact_coordinates():
    a = Matrix(unpack(symmetric_paley(139)))
    factor = Matrix(unpack(symmetric_paley(11)))
    big = kronecker_product(factor, factor)
    b, d = big[:140, :], big[140:, :]
    columns = list(range(36))
    result = complete_iterated_join(a, b, b, d, d, columns=columns, weights=[1] * 36,
                                    gram_bounds=(36, 36))
    assert result.status == "nonsign_window_iterate" and result.excludes_all_completions
    assert result.weighted_certificate.accepted and result.weighted_certificate.max_updates == 1
    i, j = result.failure_cell
    p = -(b[:, i].T * a.T * b[:, columns]).T / 144
    panel = d[:, columns]
    y = p.applyfunc(lambda x: 1 if x >= 0 else -1)
    check = p + panel.T * (panel * panel.T).inv() * panel * (y - p)
    assert check[columns.index(j)] not in (-1, 1)


def test_equal_order_join_verifies_success_and_optional_sentinel():
    a = Matrix(sylvester(4))
    empty = zeros(0, 4)
    result = complete_iterated_join(a, a, a, empty, empty, columns=(), weights=())
    assert result.status == "complete" and result.completion * result.completion.T == 8 * eye(8)
    changed = a.copy()
    changed.row_op(0, lambda x, _: -x)
    changed.col_op(0, lambda x, _: -x)
    result = complete_iterated_join(changed, a, a, empty, empty, columns=(), weights=())
    assert result.status == "nonsign_corner" and result.excludes_all_completions
    assert result.failure_cell == (0, 0)
