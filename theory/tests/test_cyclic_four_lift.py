from theory.code.cyclic_four_lift import audit, build


def test_exact_sums_and_all_lag_congruences():
    for h in range(3, 140, 2):
        word = build(h)
        totals, correlations = audit(word)
        assert len(word) == 2 * h + 1
        assert sum(c * c for c in totals) == len(word)
        assert len(correlations) == h
        assert sum(correlations) == 0
        assert all(c % 4 == 0 for c in correlations)
        central_length = sum(axis == 2 for axis, _ in word)
        tail = (h - central_length) // 2
        assert all(c == 0 for c in correlations[h - tail - 1:])


def test_random_pair_orientations_preserve_norm_and_lag_congruences():
    first, second = (build(101, seed) for seed in (3, 19))
    sum1, corr1 = audit(first)
    sum2, corr2 = audit(second)
    assert sum1 == sum2
    assert corr1 != corr2
    assert all(c % 4 == 0 for c in corr1 + corr2)
