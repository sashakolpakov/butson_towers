"""Burnside, literal positive controls and differential native quotient checks."""
from itertools import product
import json
import shutil

import numpy as np
import pytest

from experiments.scalar_lift import williamson_quotient as quotient
from experiments.scalar_lift import williamson_symmetry as symmetry


@pytest.mark.parametrize('p,m', [(7, 6), (19, 6), (31, 6)])
def test_burnside_matches_explicit_orbits_and_literal_scaling(p, m):
    data = symmetry.chart(p, m, 'C3')
    group = quotient.transformations(data)
    words = list(product(range(4), repeat=data['N']))
    representatives = {min(quotient.transform(a, g) for g in group) for a in words}
    assert quotient.orbit_count(data)['axis_orbits'] == len(representatives)
    for axes in words:
        _, _, _, signs = symmetry.coefficients(axes, data)
        rows = symmetry.expand(axes, signs, data)
        for k, g in enumerate(group):
            mapped = quotient.transform(axes, g)
            _, _, _, mapped_signs = symmetry.coefficients(mapped, data)
            assert mapped_signs.tolist() == [int(signs[i]) for i, _ in g]
            actual = symmetry.expand(mapped, mapped_signs, data)
            scale, rotation = data['orbits'][k//3][0], k % 3
            permutation = [0] + [1+(j-1-rotation) % 3 for j in range(1, 4)]
            assert np.array_equal(actual, rows[permutation][:, (scale*np.arange(p)) % p])


@pytest.mark.skipif(shutil.which('c++') is None, reason='C++17 compiler unavailable')
def test_native_quotient_preserves_every_W19_literal_solution(tmp_path):
    data = symmetry.chart(19, 6, 'C3')
    group = quotient.transformations(data)
    expected = set()
    for axes in product(range(4), repeat=3):
        for signs in product((-1, 1), repeat=3):
            rows = np.ones((4, 19), dtype=np.int64)
            for i, orbit in enumerate(data['orbits']):
                for k, x in enumerate(orbit):
                    a = axes[i] if not axes[i] else 1+(axes[i]-1+k) % 3
                    rows[:, x] = signs[i]
                    rows[a, x] *= -1
            if all(np.sum(rows*np.roll(rows, -s, axis=1)) == 0 for s in range(1, 19)):
                expected.add(min(quotient.transform(axes, g) for g in group))
    report = quotient.run(19, 6, tmp_path/'control', mode='enumerate', seconds=20)
    actual = {min(quotient.transform(r['axes'], g) for g in group)
              for r in report['independent_source_checks']}
    assert actual == expected and len(expected) == 2
    assert report['chart_exhausted'] and report['phase'] == 'exhausted'
    assert report['axis_words_visited'] == report['legacy_oracle_comparisons'] == 16
    assert not report['endpoint_constructed'] and not report['new_order_claimed']
    with pytest.raises(FileExistsError):
        quotient.run(19, 6, tmp_path/'control')


@pytest.mark.skipif(shutil.which('c++') is None, reason='C++17 compiler unavailable')
def test_native_empty_chart_and_partial_completion_flags(tmp_path):
    full = quotient.run(31, 6, tmp_path/'full', mode='enumerate', seconds=20)
    assert full['chart_exhausted'] and full['verified_sources'] == 0
    assert full['axis_words_visited'] == full['legacy_oracle_comparisons'] == 256
    partial = quotient.run(31, 6, tmp_path/'partial', mode='enumerate', seconds=20, max_patterns=7)
    assert not partial['chart_exhausted'] and partial['phase'] == 'pattern_limit'


def test_invalid_pilot_budget(tmp_path):
    for budget in (0, float('nan'), float('inf')):
        with pytest.raises(ValueError):
            quotient.run(19, 6, tmp_path/'bad', seconds=budget)
