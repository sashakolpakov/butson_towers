import pytest
from sympy import Matrix, Rational, eye, kronecker_product, zeros

from search.code.dyadic_partial_lift import sylvester
from theory.code.dyadic_modular_orders import symmetric_paley, symmetric_paley_ii
from theory.code.sign_window_join import (
    _WeightedRowDecoder, certify_weighted_panel, complete_join_from_window, complete_weighted_join,
    screen_join_absolute_sums,
)
from theory.tests.test_local_join_criterion import CORRELATED_ROWS, unpack


def correlated_join():
    a = Matrix(sylvester(8))
    a.row_op(6, lambda x, _: -x)
    first = Matrix(unpack(symmetric_paley(11)))
    second = Matrix(unpack(CORRELATED_ROWS))
    return a, first[:8, :], second[:8, :], first[8:, :], second[8:, :]


def test_direct_nonzero_gap_excludes_every_completion():
    a = Matrix(unpack(symmetric_paley_ii(13)))
    big = Matrix(sylvester(32))
    top, tail = big[:28, :], big[28:, :]
    report = complete_join_from_window(a, top, top, tail, tail)
    assert 4**2 * 60 < 32**2
    assert len(report.rows) == len(report.columns) == 4
    assert report.status == "empty_interval" and report.excludes_all_completions
    i, j = report.failure_cell
    numerator = (top[:, i].T * a.T * top[:, j])[0]
    assert all((32 * v + numerator) ** 2 > 60 * 4**2 for v in (-1, 1))


def test_supplied_rectangular_window_picks_its_unique_order_twenty_completion():
    a, b, c, d, e = correlated_join()
    request = complete_join_from_window(a, b, c, d, e)
    assert request.status == "measurements_required" and not request.excludes_all_completions
    w = Matrix([[3, 3, -1, 1], [3, -3, 1, 1], [1, -1, -3, -3], [1, 1, 3, -3]])
    expected = (e.T * w * d - c.T * a.T * b) / 12
    i, j = list(reversed(request.rows)), [5, *request.columns]
    signs = expected[i, j]
    result = complete_join_from_window(a, b, c, d, e, rows=i, columns=j, signs=signs)
    assert result.rows == tuple(i) and result.columns == tuple(j)
    assert result.status == "complete" and result.residual == w and result.signs == signs
    assert result.completion == a.row_join(b).col_join(c.T.row_join(expected))
    assert result.completion * result.completion.T == 20 * eye(20)
    signs[0, 0] *= -1
    mismatch = complete_join_from_window(a, b, c, d, e, rows=i, columns=j, signs=signs)
    assert mismatch.status in ("inconsistent_window", "measurement_out_of_range")
    assert not mismatch.excludes_all_completions and mismatch.failure_cell is not None


def test_equal_orders_and_an_extra_sentinel_cell():
    h = Matrix(sylvester(4))
    tail = zeros(0, 4)
    success = complete_join_from_window(h, h, h, tail, tail)
    assert success.status == "complete" and success.completion[4:, 4:] == -h
    switched = h.copy()
    switched.row_op(0, lambda x, _: -x)
    switched.col_op(0, lambda x, _: -x)
    failure = complete_join_from_window(switched, h, h, tail, tail)
    assert failure.status == "nonsign_corner" and failure.excludes_all_completions
    assert failure.failure_cell == (0, 0) and failure.residual == zeros(0, 0)


def test_invalid_sources_labels_and_measurements():
    a, b, c, d, e = correlated_join()
    with pytest.raises(ValueError, match="dimensions"):
        complete_join_from_window(a, b, c, d[:, :-1], e)
    with pytest.raises(ValueError, match="distinct"):
        complete_join_from_window(a, b, c, d, e, columns=[1, 1, 2, 3])
    with pytest.raises(ValueError, match="span"):
        complete_join_from_window(a, b, c, d, e, rows=[0])
    with pytest.raises(ValueError, match="shape"):
        complete_join_from_window(a, b, c, d, e, signs=[[1]])
    a[0, 0] *= -1
    with pytest.raises(ValueError, match="Hadamard"):
        complete_join_from_window(a, b, c, d, e)


def test_exact_weight_certificate_and_strict_threshold():
    panel = Matrix.ones(1, 16)
    assert certify_weighted_panel(panel, [1] * 16, 64).accepted
    equality = Rational(15 * 64**2, 4 * 127)
    assert certify_weighted_panel(panel, [1] * 16, 64, gram_bounds=(16, equality - 1)).accepted
    assert certify_weighted_panel(panel, [1] * 16, 64, gram_bounds=(16, equality)).reason == "error_weight_bound"
    assert certify_weighted_panel(panel, [1] * 16, 64, gram_bounds=(17, 20)).reason == "lower_gram_bound"
    assert certify_weighted_panel(panel, [1] * 16, 64, gram_bounds=(10, 15)).reason == "upper_gram_bound"
    with pytest.raises(ValueError, match="rational"):
        certify_weighted_panel(panel, [1.0] * 16, 64)
    with pytest.raises(ValueError, match="per selected"):
        certify_weighted_panel(panel, [1], 64)


def test_weighted_decoder_corrects_corrupted_observations_and_checks_its_dual(monkeypatch):
    from theory.code import sign_window_join

    panel = Matrix([[1, 1, 1, 1], [1, -1, 1, -1]])
    weights = [1, 2, 3, 4]
    target = Matrix([2, 2, -2, 1])
    decoder = _WeightedRowDecoder(panel, weights)
    fit = decoder.solve(target)
    assert fit.coefficients == Matrix([Rational(-1, 2), Rational(-3, 2)])
    assert fit.objective == target.dot(fit.dual) == 6 and panel * fit.dual == zeros(2, 1)
    assert all(abs(y) <= q for y, q in zip(fit.dual, weights))
    assert decoder.solve(panel.T * fit.coefficients).objective == 0
    monkeypatch.setattr(sign_window_join, "_simplex", lambda *args: (0, [0] * 8, [0] * 8))
    with pytest.raises(ArithmeticError, match="primal-dual"):
        decoder.solve(target)

    def infeasible(*args):
        raise sign_window_join.InfeasibleLPError("infeasible")

    monkeypatch.setattr(sign_window_join, "_simplex", infeasible)
    with pytest.raises(ArithmeticError, match="feasible bounded"):
        decoder.solve(target)


def test_rejected_weights_leave_a_completable_join_inconclusive():
    result = complete_weighted_join(*correlated_join(), columns=range(12), weights=[1] * 12)
    assert result.status == "weight_certificate_rejected"
    assert result.weighted_certificate.reason == "lower_gram_bound"
    assert not result.excludes_all_completions
    deficient = complete_weighted_join(*correlated_join(), columns=[0], weights=[1])
    assert deficient.status == "weight_certificate_rejected" and not deficient.excludes_all_completions


def test_weighted_join_has_an_independently_checkable_nonsign_row_witness():
    a = Matrix(unpack(symmetric_paley(139)))
    factor = Matrix(unpack(symmetric_paley(11)))
    big = kronecker_product(factor, factor)
    b, d = big[:140, :], big[140:, :]
    columns = list(range(36))
    result = complete_weighted_join(a, b, b, d, d, columns=columns, weights=[1] * 36,
                                    gram_bounds=(36, 36))
    assert result.weighted_certificate.accepted
    assert result.status == "nonsign_window_optimum" and result.excludes_all_completions
    i, j = result.failure_cell
    panel = d[:, columns]
    offset = -(b[:, i].T * a.T * b[:, columns]).T / 144
    target = offset.applyfunc(lambda x: 1 if x >= 0 else -1) - offset
    fit = result.row_witness
    assert (offset + panel.T * fit.coefficients)[columns.index(j)] not in (-1, 1)
    assert panel * fit.dual == zeros(4, 1) and max(abs(y) for y in fit.dual) <= 1
    assert sum(map(abs, target - panel.T * fit.coefficients)) == target.dot(fit.dual) == fit.objective


def test_absolute_sums_pass_a_compatible_join():
    a, b, c, d, e = correlated_join()
    result = screen_join_absolute_sums(a, b, c, d, e)
    assert not result.excludes_all_completions
    assert result.rows.coherence == result.columns.coherence == 4
    assert result.rows.max_excess is None and result.columns.max_excess is None
    assert min(result.rows.excesses) == min(result.columns.excesses) == 0


def test_direct_absolute_sum_limit_rejects_an_excess_above_zero():
    a = Matrix(unpack(symmetric_paley_ii(13)))
    v = Matrix(sylvester(32))
    result = screen_join_absolute_sums(a, v[:28, :], v[:28, :], v[28:, :], v[28:, :])
    assert result.excludes_all_completions
    assert result.rows.max_disagreements == result.rows.max_excess == 0
    assert result.rows.first_bad_line == 0 and result.rows.excesses[0] == 112
    assert result.rows.coherence is None


def test_finite_coherence_limit_uses_the_correct_donor_on_each_axis():
    a = kronecker_product(Matrix(sylvester(2)), Matrix(unpack(symmetric_paley_ii(13))))
    donor = Matrix(sylvester(64))
    omitted = [0, 1, 2, 4, 8, 16, 32, 63]
    keep = [i for i in range(64) if i not in omitted]
    b, d = donor[keep, :], donor[omitted, :]
    c, e = donor[8:, :], donor[:8, :]
    result = screen_join_absolute_sums(a, b, c, d, e)
    assert result.rows.coherence == 4 and result.rows.max_disagreements == 15
    assert result.rows.max_excess == 47 and max(result.rows.excesses) == 448
    assert result.columns.coherence == 8 and result.columns.max_disagreements is None
    assert result.columns.max_excess is None
    j = result.columns.first_bad_line
    assert result.excludes_all_completions and result.columns.excesses[j] < 0
    assert result.columns.excesses[j] == sum(map(abs, c.T * a.T * b[:, j])) - 56**2
    transpose = screen_join_absolute_sums(a.T, c, b, e, d)
    assert transpose.rows == result.columns and transpose.columns == result.rows
