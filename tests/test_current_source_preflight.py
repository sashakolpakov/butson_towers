"""Current knownness gates must preserve historical evidence and scope."""
import json
from pathlib import Path
import pytest
from experiments.scalar_lift import current_source_preflight as current

@pytest.fixture(scope='module')
def report():return current.build_report()

def test_published_463_products_cannot_be_announced_as_new(report):
    assert report['published_T463_check']['all_integer_shifts_checked']==463
    known=set(report['external_T463_product_orders'])
    assert {9260,20372,40744}<=known
    assert not known.intersection(report['unique_candidate_orders'])
    assert not any(s['p']==463 for s in report['sources'])
    assert not report['published_T463_check']['new_ingredient_claimed']

def test_latest_frontier_and_selected_chart_exclusion_are_scoped(report):
    gaps=set(report['current_Explorer_source_listed_gaps'])
    assert len(gaps)==79 and {2396,2676,2876,5752}<=gaps
    assert not {4792,9260}.intersection(gaps)
    w919=next(s for s in report['sources'] if s['kind']=='Williamson' and s['p']==919)
    assert any(c['m']==18 for c in w919['charts'])
    assert not any(c['m']==54 for c in w919['charts'])
    assert not report['claims']['chart_omission_proves_matrix_nonexistence']

def test_literal_source_corruption_is_rejected(tmp_path):
    target=tmp_path/current.T463;target.parent.mkdir(parents=True)
    source=json.loads((current.ROOT/current.T463).read_text())
    source['literal_rows'][0][0]=-1
    target.write_text(json.dumps(source))
    with pytest.raises(ValueError,match='cyclic correlations'):
        current.published_source_check(tmp_path)

def test_older_eightfold_constructions_exclude_apparent_pairing_targets():
    known,lengths=current.additional_positive_gates(50000)
    assert known[43768]['construction']=='Miyamoto-III-prime-pair'
    assert known[43768]['second_prime']==10939
    assert {11608,12568,37528}<=known.keys()
    assert {1440,1560,4680}<=lengths.keys()
    assert 5752 not in known
    # Replay the length DAG instead of trusting a smooth-number condition.
    binary=lambda n: any(n==2**a*10**b*26**c
        for a in range(13) for b in range(5) for c in range(4))
    proven=set()
    for n,recipe in sorted(lengths.items()):
        if recipe['rule']=='published-small-complex-Golay':
            assert n in {1,3,5,11,13}|(set(range(2,27,2))-{14})
        elif recipe['rule']=='complex-times-binary':
            a,b=recipe['complex_length'],recipe['binary_length']
            assert a in proven and binary(b) and n==a*b
        else:
            a,b=recipe['complex_lengths']
            assert {a,b}<=proven and n==2*a*b
        proven.add(n)

def test_agaian_uses_existing_endpoints_without_waiting_for_new_T_source(report):
    # H3676 and H28 already give H51464; a new T919 is unnecessary for it.
    assert 51464 not in report['unique_candidate_orders']
    proof=next(r['positive_recipe'] for r in report['positive_removals_from_historical_candidates']
               if r['order']==51464)
    assert proof['construction']=='Agaian'
    assert sorted(proof['input_orders'])==[28,3676]


def test_actual_williamson_input_gate_catches_the_three_known_extension_orders():
    known,_=current.additional_positive_gates(100000)
    for n,p,w in [(54968,6869,3435),(88568,11069,5535),(91928,11489,5745)]:
        proof=known[n]
        assert proof['construction']=='Seberry-Yamada-Turyn-Williamson-input'
        assert proof['Turyn_prime_power']==p and proof['Williamson_width']==w
        assert 2*w-1==p and 8*(p+2)==n
