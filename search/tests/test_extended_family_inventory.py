"""Versioned finite admissions bind sources, status evidence and proof scopes."""
from pathlib import Path
import json
import shutil
import pytest
from search.code import extended_family_inventory as inventory
from search.code.layout_provenance import relocated_path


def test_current_inventory_replays_with_exact_sources_and_preserves_old_ledger():
    result=inventory.replay()
    assert result['all_checks_passed']
    assert result['completed_orders']==86 and result['known_orders']==37
    assert result['additional_finite_orders']==[820300,6817324,31305172,41572804,47251804,68806764]
    assert result['Lean_finite_orders']==34 and result['Lean_families']==9


def copy_inventory_inputs(destination):
    root=inventory.ROOT
    ledger=json.loads((root/inventory.LEDGER).read_text())
    paths={str(inventory.LEDGER),str(inventory.STATUS),str(inventory.CERTIFICATE),
           ledger['base_ledger']['path']}|set(ledger['source_certificate_sha256'])
    status=json.loads((root/inventory.STATUS).read_text())
    paths|={status['primary_audit']['path'],status['independent_audit']['path']}
    for name in paths:
        target=destination/relocated_path(name);target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(root/relocated_path(name),target)


def test_dated_status_corruption_is_rejected_before_replaying_sources(tmp_path):
    copy_inventory_inputs(tmp_path)
    path=tmp_path/inventory.STATUS
    value=json.loads(path.read_text());value['orders'][0]['status']='new_to_best_of_authors_knowledge'
    path.write_text(json.dumps(value))
    with pytest.raises(ValueError,match='Input hash mismatch'):
        inventory.replay(tmp_path)


def test_duplicate_finite_admission_is_rejected(tmp_path):
    copy_inventory_inputs(tmp_path)
    path=tmp_path/inventory.LEDGER
    value=json.loads(path.read_text());value['orders'][-1]=value['orders'][0]
    path.write_text(json.dumps(value))
    with pytest.raises(ValueError,match='duplicate or missing'):
        inventory.replay(tmp_path)
