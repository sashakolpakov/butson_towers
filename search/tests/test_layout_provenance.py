"""Relocation preserves all mathematical and source integrity checks."""
import hashlib
from pathlib import Path

import pytest

from search.code import layout_provenance as provenance
from scripts.historical_source import create_snapshot


def setup_source(tmp_path):
    old_name = 'experiments/scalar_lift/example.py'
    original = b"INPUT = 'experiments/scalar_lift/input.json'\n"
    old = tmp_path / old_name
    old.parent.mkdir(parents=True)
    old.write_bytes(original)
    create_snapshot(tmp_path, tmp_path / provenance.ARCHIVE.parent)
    current = tmp_path / provenance.relocated_path(old_name)
    current.parent.mkdir(parents=True)
    current.write_text(provenance.relocate_text(original.decode()))
    return old_name, original, current


def test_exact_relocation_checks_both_source_digests_and_every_witness_field(tmp_path):
    old_name, original, current = setup_source(tmp_path)
    saved = {'implementation': old_name, 'implementation_sha256': hashlib.sha256(original).hexdigest(),
             'witness_sha256': 'a' * 64, 'Gram_scale': 2524}
    actual = dict(saved, implementation=provenance.relocated_path(old_name),
                  implementation_sha256=hashlib.sha256(current.read_bytes()).hexdigest())
    provenance.assert_relocated_report(actual, saved, (old_name,), tmp_path)
    for change in ({'witness_sha256': 'b' * 64}, {'Gram_scale': 2525},
                   {'implementation_sha256': '0' * 64}):
        with pytest.raises(ValueError, match='differs beyond declared relocation'):
            provenance.assert_relocated_report(dict(actual, **change), saved, (old_name,), tmp_path)
    assert provenance.snapshot(tmp_path).read_bytes(old_name) == original


def test_executable_change_cannot_be_disguised_as_a_relocated_source_hash(tmp_path):
    old_name, original, current = setup_source(tmp_path)
    current.write_text(current.read_text() + 'wrong_result = True\n')
    expected = hashlib.sha256(original).hexdigest()
    with pytest.raises(ValueError, match='beyond declared relocation'):
        provenance.read_bound(tmp_path, {'path': old_name, 'sha256': expected})


def test_moved_input_corruption_is_rejected_without_archival_fallback(tmp_path):
    old_name = 'experiments/scalar_lift/input.json'
    path = tmp_path / provenance.relocated_path(old_name)
    path.parent.mkdir(parents=True)
    original = b'{"signs":[1,-1]}'
    path.write_bytes(original)
    ref = {'path': old_name, 'sha256': hashlib.sha256(original).hexdigest()}
    assert provenance.read_bound(tmp_path, ref) == original
    path.write_bytes(b'{"signs":[1,1]}')
    with pytest.raises(ValueError, match='Input hash mismatch'):
        provenance.read_bound(tmp_path, ref)


@pytest.mark.parametrize('actual,saved', [({'proved': 1}, {'proved': True}),
    ({'order': 4.0}, {'order': 4}), ({'nested': [False]}, {'nested': [0]})])
def test_json_type_changes_cannot_pass_through_python_numeric_equality(actual, saved):
    with pytest.raises(ValueError, match='JSON types differ'):
        provenance.assert_relocated_report(actual, saved)
