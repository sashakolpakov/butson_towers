import numpy as np

from theory.code.finite_mod128 import (
    core_parameters, finite_report, gaussian_core_recipe, paley_exponents, published_reals, realified_substitution, survey_open,
)


def test_real_core_tail_proof_inputs_cover_every_maintenance_interval():
    last = 0
    for k in (8, 16, 32, 64, 128):
        for r in range(4, k, 8):
            a, first, stride = core_parameters(k, r)
            assert 4 <= a <= 124 and a % 4 == 0 and r+k <= 252
            assert first == a * (r-1) and first % k == r
            assert (first-r) == stride*k and 1 <= stride < a
            for j in range(a+1):
                assert (a-j)*(r-1) + j*(r+k-1) == first+j*k
            last = max(last, (128 // k)*(first-k))
    assert last == 7516


def test_finite_provenance_and_quaternary_certificate():
    raw = survey_open()
    assert len(raw) == 95 and min(raw) == 2396
    assert {2676, 2876, 3004} <= raw
    assert {2676, 2876, 3004}.isdisjoint(published_reals())
    report = finite_report()
    recipe = gaussian_core_recipe(2676, 128)
    assert sum(recipe['core_source_multiplicities'].values()) == 10
    assert sum((n-1)*m for n, m in recipe['core_source_multiplicities'].items()) == 1338
    assert 2676 in report['gaussian_recipes']
    assert set(report['independent_recipes_for_postsurvey_orders']) == {3436, 3820, 4204, 7516}
    assert set(report['independent_recipes_for_postsurvey_orders']) <= set(published_reals())
    assert report['largest_order_outside_uniform_tail'] == 7516
    assert report['uncovered_by_these_rules'] == []
    assert list(report['remaining_after_each_stage'].values()) == [731, 36, 36, 11, 6, 3, 1, 0]
    assert report['final_certificates'][5756]['row_column_pairs'] == 33125780
    assert report['final_certificates'][5756]['row_peak'] == report['final_certificates'][5756]['column_peak'] == 5632
    assert report['hierarchical_certificates'][2876]['row_column_pairs'] == 8268500
    assert report['hierarchical_certificates'][6268]['row_column_pairs'] == 39281556


def test_mixed_gaussian_cores_after_realification_check_both_literal_grams():
    outer = paley_exponents(5)
    inner = [paley_exponents(q) for q in (5, 5, 5, 5, 5, 13)]
    real = realified_substitution(outer, inner).astype(np.int64)
    assert set(np.unique(real)) == {-1,1}
    for g in (real @ real.T, real.T @ real):
        assert np.array_equal(g % 16, 76*np.eye(76, dtype=np.int64) % 16)
        assert np.any(g != 76*np.eye(76, dtype=np.int64))
