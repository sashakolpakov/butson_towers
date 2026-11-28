"""Failure-path protection for finite one-head pilot source candidates."""
import json
import subprocess
from pathlib import Path

import pytest

from experiments.scalar_lift import onehead_pilot as pilot


def positive_result():
    return dict(p=7, m=3, mu=2, states=[0, 1, 2], T_sequence_verified=True)


@pytest.mark.parametrize('failure', ['nonzero', 'timeout'])
def test_positive_native_snapshot_is_queued_before_child_failure(tmp_path, monkeypatch, failure):
    def native(command, **kwargs):
        (tmp_path/'result.json').write_text(json.dumps(positive_result()))
        if failure == 'nonzero':
            raise subprocess.CalledProcessError(1, command)
        raise subprocess.TimeoutExpired(command, 1)
    monkeypatch.setattr(pilot.subprocess, 'run', native)
    requests = []
    error = subprocess.CalledProcessError if failure == 'nonzero' else subprocess.TimeoutExpired
    with pytest.raises(error):
        pilot.native_segment(['native'], tmp_path, env={}, timeout=1,
                             config=pilot.CONTROL7, profile=dict(p=7, mode='onehead', heads=[1]),
                             requests=requests)
    assert requests == [tmp_path/'source-request.json']
    record = json.loads(requests[0].read_text())
    assert record['native'] == positive_result()
    assert record['config'] == pilot.CONTROL7


def test_positive_snapshot_survives_a_later_metrics_failure(tmp_path, monkeypatch):
    def native(command, **kwargs):
        (tmp_path/'result.json').write_text(json.dumps(positive_result()))
    monkeypatch.setattr(pilot.subprocess, 'run', native)
    requests = []
    result, _wall, _cpu = pilot.native_segment(['native'], tmp_path, env={}, timeout=1,
            config=pilot.CONTROL7, profile=dict(p=7, mode='onehead', heads=[1]), requests=requests)
    # This positive fixture deliberately lacks timing/counter fields. The
    # later reporting failure must not be able to discard its source request.
    with pytest.raises(KeyError):
        pilot.metrics(result)
    assert requests == [tmp_path/'source-request.json'] and requests[0].is_file()


def test_pending_source_is_verified_even_when_throughput_gate_fails(tmp_path, monkeypatch):
    request = tmp_path/'source-request.json'
    request.write_text(json.dumps(dict(native=positive_result(), config=pilot.CONTROL7,
                                      profile=dict(p=7, mode='onehead', heads=[1]))))
    calls = []
    def verify(path, output, *, ceiling):
        calls.append((path, output, ceiling))
        return {'verification_complete': True}
    monkeypatch.setattr(pilot.campaign, 'verify_candidate', verify)
    with pytest.raises(ArithmeticError, match='throughput gate'):
        with pilot.verify_pending_on_exit([request]) as verified:
            raise ArithmeticError('throughput gate failed')
    assert calls == [(request, tmp_path/'verified', 100000)]
    assert verified == [{'verification_complete': True}]
    assert request.is_file()


def test_verification_failure_retains_request_and_original_gate_error(tmp_path, monkeypatch):
    requests = [tmp_path/'first.json', tmp_path/'second.json']
    for request in requests:
        request.write_text('{}')
    calls = []
    def verify(path, output, *, ceiling):
        calls.append(path)
        if path == requests[0]:
            raise ValueError('bad source')
        return {'verification_complete': True}
    monkeypatch.setattr(pilot.campaign, 'verify_candidate', verify)
    with pytest.raises(ArithmeticError, match='original gate failure'):
        with pilot.verify_pending_on_exit(requests) as verified:
            raise ArithmeticError('original gate failure')
    assert calls == requests
    assert verified == [{'verification_complete': True}]
    failure = json.loads((tmp_path/'verification-failure.json').read_text())
    assert failure['request_retained'] and not failure['verification_complete']
    assert all(path.is_file() for path in requests)


def test_verification_failure_is_reported_when_search_succeeds(tmp_path, monkeypatch):
    request = tmp_path/'source-request.json'
    request.write_text('{}')
    def verify(*args, **kwargs):
        raise ValueError('bad source')
    monkeypatch.setattr(pilot.campaign, 'verify_candidate', verify)
    with pytest.raises(RuntimeError, match='requests and failure records retained'):
        with pilot.verify_pending_on_exit([request]):
            pass
    assert request.is_file()
    assert (tmp_path/'verification-failure.json').is_file()
