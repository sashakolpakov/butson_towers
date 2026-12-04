from search.code.layout_provenance import assert_relocated_report
"""Independent counterexample and common-ledger selection regressions."""
from itertools import product
import json

import numpy as np
import pytest

from search.code import echelon_preflight as preflight
from search.code import williamson_symmetry as symmetry


def test_weaker_chart_is_retained_despite_passing_stronger_charts():
    charts = preflight.dense_charts([31], 15)
    assert {(r['m'], r['coordinate_action']) for r in charts} == {
        (2, 'identity'), (6, 'identity'), (6, 'C3')}
    entries = json.loads((preflight.ROOT/'search/code/williamson_inputs.json').read_text())['entries']
    entry = next(r for r in entries if r['order'] == 31)
    rows = np.array([[1 if ch == '+' else -1 for ch in row] for row in entry['first_rows_pm']])
    rows *= rows[:, 0, None]
    assert symmetry.verify_source(rows, symmetry.chart(31, 2, 'identity'))['component_order'] == 31
    # Independent literal census: no coefficient tables or forced-sign formula.
    for action in ('identity', 'C3'):
        seen, orbits = {0}, []
        for r in range(1, 31):
            if r in seen:
                continue
            orbit = [r*pow(6, k, 31) % 31 for k in range(6)]
            seen.update(orbit)
            orbits.append(orbit)
        zeros = 0
        for start in range(0, 8**5, 512):
            states = (np.arange(start, start+512)[:, None] >> (3*np.arange(5))) & 7
            axes, signs = states//2, 1-2*(states % 2)
            rows = np.ones((512, 4, 31), dtype=np.int64)
            for i, orbit in enumerate(orbits):
                for k, x in enumerate(orbit):
                    a = axes[:, i]
                    if action == 'C3':
                        a = np.where(a == 0, 0, 1+(a-1+k) % 3)
                    rows[:, :, x] = signs[:, i, None]
                    rows[np.arange(512), a, x] *= -1
            correlations = np.stack([np.sum(rows*np.roll(rows, -s, axis=2), axis=(1, 2))
                                     for s in range(1, 31)], axis=1)
            zeros += np.count_nonzero(np.all(correlations == 0, axis=1))
        assert zeros == 0


@pytest.fixture(scope='module')
def report():
    return preflight.build_report()


def test_common_ledger_includes_daughters_and_exact_routes(report):
    sources = {r['id']: r for r in report['sources']}
    assert {25732, 40436, 51464, 80872} <= set(sources['Williamson:919']['candidate_orders'])
    assert {9260, 18520, 40744} <= set(sources['Williamson:463']['candidate_orders'])
    # Applying the formerly T-only gates also removes 16668 and its double:
    # T3 times Turyn's W1389, since 2*1389-1=2777 is prime.
    assert {16668, 33336} <= set(sources['Williamson:463']['all_compatible_orders'])
    assert not {16668, 33336} & set(sources['Williamson:463']['candidate_orders'])
    assert any(r['m'] == 18 for r in sources['Williamson:919']['charts'])
    assert any(r['m'] == 7 for r in sources['T:463']['charts'])
    for endpoint in report['endpoint_ledger']:
        assert len({json.dumps(r, sort_keys=True) for r in endpoint['routes']}) == len(endpoint['routes'])
        assert (endpoint['positive_recipe'] is not None) == (endpoint['status'] == 'known_construction')
        for route in endpoint['routes']:
            source = sources[route['missing_source']]
            assert endpoint['order'] == 4*source['p']*route['partner_size']*2**route['tensor_H2_exponent']
            assert endpoint['order'] in source['all_compatible_orders']
    assert not report['largest_multiplier_pruning']
    assert not report['interpretation']['new_orders_claimed']


def test_snapshot_replay(report):
    assert_relocated_report(report, json.loads((preflight.ROOT/preflight.CERTIFICATE).read_text()),
        implementations=tuple('experiments/scalar_lift/'+name+'.py' for name in (
            'echelon_preflight', 'echelon_multiplier_scan', 'echelon_frontier', 'williamson_symmetry')))


def test_endpoint_duplicates_keep_distinct_recipes():
    partners = [{'id': 'a', 'size': 3}, {'id': 'b', 'size': 6}]
    routes = preflight.endpoint_routes(7, partners, 336)
    assert set(routes) == {84, 168, 336}
    assert len(routes[168]) == len(routes[336]) == 2


def test_bad_chart_bounds():
    for bound in (0, True, 2.0):
        with pytest.raises(ValueError):
            preflight.dense_charts([31], bound)
