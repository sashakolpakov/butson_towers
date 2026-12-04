"""Current completions bind exact witnesses without rewriting dated inputs."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pytest
from search.code import paired_completed_orders as paired
from search.code.layout_provenance import read_bound, relocated_path

ROOT=Path(__file__).resolve().parents[2]


def test_current_union_preserves_historical_ledger_and_binds_every_positive_source():
    current=json.loads((ROOT/paired.CURRENT_LEDGER).read_text())
    historical=json.loads((ROOT/current['base_ledger']['path']).read_text())
    assert hashlib.sha256((ROOT/current['base_ledger']['path']).read_bytes()).hexdigest()==current['base_ledger']['sha256']
    assert historical['summary']['completed_distinct_real_orders']==65
    assert historical['summary']['new_orders_to_best_of_authors_knowledge']==34
    results=json.loads((ROOT/paired.CERTIFICATE).read_text())['orders']
    added={r['endpoint_order'] for r in results}
    added_new={r['endpoint_order'] for r in results if r['status']=='new_to_best_of_authors_knowledge'}
    added_known={r['endpoint_order'] for r in results if r['status']=='known'}
    assert {26968,42808}<=added_new and not {41368,43768}.intersection(added)
    assert {54968,88568,91928}<=added_known
    assert len(added)==len(results)
    assert current['completed_new_real_orders']==sorted(set(historical['completed_new_real_orders'])|added_new)
    assert current['completed_known_real_orders']==sorted(set(historical['completed_known_real_orders'])|added_known)
    assert current['summary']['completed_distinct_real_orders']==65+len(added)
    assert current['summary']['new_orders_to_best_of_authors_knowledge']==34+len(added_new)
    assert current['proof_scope']['Lean_finite_orders']==34
    assert current['proof_scope']['Lean_all_parameter_families']==9
    assert set(current['proof_scope']['additional_exact_executable_orders'])==added
    for name,digest in current['source_certificate_sha256'].items():
        assert hashlib.sha256(read_bound(ROOT,{'path':name,'sha256':digest})).hexdigest()==digest


def test_all_completed_paired_endpoints_have_complete_exact_replays():
    records=paired.replay()
    assert records
    assert all(r['complete_algebraic_endpoint_Gram_verified'] and
               not r['dense_final_Gram_replayed'] and not r['proof_assistant_checked']
               for r in records)


def test_payload_hash_rejects_corruption_before_any_gram_claim(tmp_path):
    source=json.loads((ROOT/paired.CERTIFICATE).read_text())
    source['literature_audits']=[]
    record=source['orders'][0];source['orders']=[record]
    certificate=tmp_path/paired.CERTIFICATE
    certificate.parent.mkdir(parents=True);certificate.write_text(json.dumps(source))
    ref=source['proof_backend'];dest=tmp_path/relocated_path(ref['path'])
    dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(read_bound(ROOT,ref))
    ref=record['construction_certificate'];dest=tmp_path/ref['path']
    dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes((ROOT/ref['path']).read_bytes())
    ref=record['compact_payload'];dest=tmp_path/ref['path']
    dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(b'corrupt compact witness')
    with pytest.raises(ValueError,match='Input hash mismatch'):
        paired.replay(tmp_path)
