"""Independent source acceptance and durable continuing-campaign controls."""
from copy import deepcopy
import json
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys

import numpy as np
import pytest

from experiments.scalar_lift import source_campaign as campaign


def fixture_data():
    root = campaign.frame.ROOT
    path = root/'certificates/scalar-lift/hadamard-frame-p127.json'
    config = json.loads(path.read_text())
    states = config['completed_T_matrices']['states']
    native = {'p': 127, 'm': config['m'], 'mu': config['mu'], 'states': states,
              'T_sequence_verified': True, 'new_order_claimed': False}
    profile = {'p': 127, 'mode': 'search', 'heads': None, 'config_path': str(path)}
    return config, native, profile


def independent_rows(states, p, m, mu):
    """Expand actual residue values without using any search-module geometry."""
    rows = np.zeros((4, p), dtype=np.int64)
    rows[0, 0] = 1
    seen, index = {0}, 1
    for representative in range(1, p):
        if representative in seen:
            continue
        x = representative
        for phase in range(m):
            assert x not in seen
            seen.add(x)
            axis = states[index]//2
            coordinate = 0 if axis == 0 else 1+(axis-1+phase) % 3
            rows[coordinate, x] = 1-2*(states[index] % 2)
            x = x*mu % p
        assert x == representative
        index += 1
    assert len(seen) == p and index == len(states)
    return rows


def correlations(rows):
    return [int(np.sum(rows*np.roll(rows, -s, axis=1))) for s in range(rows.shape[1])]


def test_literal_source_is_checked_against_independent_actual_sequences():
    config, native, profile = fixture_data()
    expected = independent_rows(native['states'], 127, config['m'], config['mu'])
    assert expected.sum(axis=1).tolist() == [10, 3, 3, 3]
    assert correlations(expected) == [127]+[0]*126
    actual, proof = campaign.literal_source(native, config, profile)
    assert np.array_equal(actual, expected)
    assert np.all(np.sum(np.abs(actual), axis=0) == 1)
    assert proof.get('new_order_claimed', False) is False


def test_literal_source_rejects_corruption_despite_native_verified_flag():
    config, native, profile = fixture_data()
    for i in range(2, len(native['states'])):
        bad = deepcopy(native)
        bad['states'][i] ^= 1
        rows = independent_rows(bad['states'], 127, config['m'], config['mu'])
        if correlations(rows) != [127]+[0]*126:
            break
    else:
        raise AssertionError('the independent corruption control found no invalid word')
    assert bad['T_sequence_verified'] is True
    with pytest.raises((ValueError, ArithmeticError)):
        campaign.literal_source(bad, config, profile)


def test_all_shift_check_rejects_corruption_preserving_counts_and_gauge():
    config, native, profile = fixture_data()
    expected = independent_rows(native['states'], 127, config['m'], config['mu'])
    bad = None
    for i in range(2, len(native['states'])):
        for j in range(i+1, len(native['states'])):
            a, b = native['states'][i], native['states'][j]
            if a//2 != b//2 or a % 2 == b % 2:
                continue
            candidate = deepcopy(native)
            candidate['states'][i] ^= 1
            candidate['states'][j] ^= 1
            rows = independent_rows(candidate['states'], 127, config['m'], config['mu'])
            assert rows.sum(axis=1).tolist() == expected.sum(axis=1).tolist()
            assert candidate['states'][:2] == native['states'][:2]
            assert [s//2 for s in candidate['states']] == [s//2 for s in native['states']]
            if correlations(rows) != [127]+[0]*126:
                bad = candidate
                break
        if bad is not None:
            break
    assert bad is not None and bad['T_sequence_verified'] is True
    # Origin, first-head sign, axis-support counts, row sums and covariance
    # all survive. Only the actual integer cyclic correlations reject this.
    with pytest.raises(ValueError, match='Gram|correlation'):
        campaign.literal_source(bad, config, profile)


def test_literal_source_binds_the_declared_profile_and_exact_states():
    config, native, profile = fixture_data()
    head_count = sum(s//2 == 0 for s in native['states'][1:])
    wrong_filter = {**profile, 'heads': [head_count+2]}
    with pytest.raises((ValueError, ArithmeticError)):
        campaign.literal_source(native, config, wrong_filter)
    with pytest.raises((ValueError, ArithmeticError)):
        campaign.literal_source(native, config, {**profile, 'mode': 'headless'})
    with pytest.raises((ValueError, ArithmeticError)):
        campaign.literal_source(native, config, {**profile, 'p': 129})
    bad = deepcopy(native)
    bad['states'][2] = float(bad['states'][2])
    with pytest.raises((ValueError, ArithmeticError, TypeError)):
        campaign.literal_source(bad, config, profile)


def test_literal_source_rejects_conflicting_native_chart_metadata():
    config, native, profile = fixture_data()
    for key, value in [('p', 129), ('m', 3), ('mu', 1)]:
        with pytest.raises((ValueError, ArithmeticError)):
            campaign.literal_source({**native, key: value}, config, profile)


@pytest.mark.skipif(shutil.which('c++') is None, reason='C++17 compiler unavailable')
def test_real_positive_control_continues_to_a_second_segment(tmp_path):
    _, _, profile = fixture_data()
    output = tmp_path/'continuing-positive-control'
    campaign.initialize(output, profiles=[profile], segment_seconds=.25,
                        base_seed=20261128000127, workers=1, ceiling=1600)
    campaign.serve(output, max_jobs=2, poll_seconds=.01)
    # Detailed durable database assertions are added against the campaign's
    # explicit schema below. These literal native files also prove that two
    # separately seeded engine segments actually ran, rather than only having
    # two planned records in the scheduler.
    results = sorted((output/'jobs').glob('*/result.json'))
    assert len(results) == 2
    records = [json.loads(p.read_text()) for p in results]
    assert any('states' in r for r in records)
    assert all(not r.get('new_order_claimed', False) for r in records)
    db = campaign.open_database(output)
    try:
        assert db.execute('SELECT count(*) FROM jobs').fetchone()[0] == 2
        assert db.execute('SELECT count(*) FROM observations').fetchone()[0] >= 1
        verified = db.execute("SELECT report_json FROM sources WHERE state='verified'").fetchall()
        assert verified
        for row in verified:
            report = json.loads(row['report_json'])
            assert report['verification_complete'] and report['source']['source_verified']
            assert report['endpoints']
            assert not report['new_order_claimed']
            assert all(not endpoint['new_order_claimed'] for endpoint in report['endpoints'])
    finally:
        db.close()


def table_counts(db):
    """Observe durable record counts without coupling tests to table columns."""
    names = [r[0] for r in db.execute("SELECT name FROM sqlite_master WHERE type='table'")]
    return {name: db.execute('SELECT count(*) FROM "'+name.replace('"', '""')+'"').fetchone()[0]
            for name in names if not name.startswith('sqlite_') and name not in ('events', 'log', 'logs')}


@pytest.fixture
def queue_case(tmp_path):
    config, native, profile = fixture_data()
    output = tmp_path/'queue-case'
    for name in ('frozen', 'jobs', 'sources'):
        (output/name).mkdir(parents=True, exist_ok=True)
    profile = {**profile, 'config_file': 'config-0.json'}
    plan = {'profiles': [profile], 'base_seed': 20261128000127}
    (output/'plan.json').write_text(json.dumps(plan))
    (output/'frozen/config-0.json').write_text(json.dumps(config))
    db = campaign.open_database(output)
    with db:
        db.execute('INSERT INTO meta VALUES (?,?)', ('next_profile', '0'))
    try:
        yield db, output, plan, native
    finally:
        db.close()


def write_job_result(db, output, plan, native):
    job = campaign.allocate_job(db, plan)
    folder = output/'jobs'/f"{job['id']:08d}"
    folder.mkdir()
    (folder/'result.json').write_text(json.dumps(native))
    return job


def test_positive_is_durably_queued_before_the_next_job_and_deduplicated(queue_case):
    db, output, plan, native = queue_case
    first = write_job_result(db, output, plan, native)
    campaign.ingest_result(db, output, first['id'])
    assert db.execute('SELECT state FROM jobs WHERE id=?', (first['id'],)).fetchone()[0] == 'candidate'
    assert db.execute('SELECT count(*) FROM observations').fetchone()[0] == 1
    assert db.execute("SELECT count(*) FROM sources WHERE state='pending'").fetchone()[0] == 1
    before = table_counts(db)
    campaign.ingest_result(db, output, first['id'])
    campaign.ingest_result(db, output, first['id'])
    assert table_counts(db) == before
    second = write_job_result(db, output, plan, native)
    assert second['id'] != first['id'] and second['seed'] != first['seed']
    campaign.ingest_result(db, output, second['id'])
    assert db.execute('SELECT count(*) FROM observations').fetchone()[0] == 2
    assert db.execute('SELECT count(*) FROM sources').fetchone()[0] == 1
    request = db.execute('SELECT request_path FROM sources').fetchone()[0]
    assert json.loads((output/request).read_text())['native']['states'] == native['states']


def test_candidate_queue_and_job_state_commit_atomically(queue_case):
    db, output, plan, native = queue_case
    job = write_job_result(db, output, plan, native)
    # Fail after the source row is inserted, before its observation/job update.
    db.execute("CREATE TRIGGER fail_observation BEFORE INSERT ON observations BEGIN SELECT RAISE(ABORT, 'simulated interrupted commit'); END")
    with pytest.raises(sqlite3.IntegrityError):
        campaign.ingest_result(db, output, job['id'])
    assert db.execute('SELECT count(*) FROM observations').fetchone()[0] == 0
    assert db.execute('SELECT count(*) FROM sources').fetchone()[0] == 0
    assert db.execute('SELECT state FROM jobs WHERE id=?', (job['id'],)).fetchone()[0] == 'planned'
    db.execute('DROP TRIGGER fail_observation')
    campaign.recover(db, output)
    assert db.execute('SELECT count(*) FROM observations').fetchone()[0] == 1
    assert db.execute("SELECT count(*) FROM sources WHERE state='pending'").fetchone()[0] == 1


def test_recover_result_created_before_ingestion_and_preserve_interrupted_directory(queue_case):
    db, output, plan, native = queue_case
    first = write_job_result(db, output, plan, native)
    # This is the real crash window: result exists, while the durable job is
    # still planned/running and no source has been enqueued.
    assert db.execute('SELECT count(*) FROM observations').fetchone()[0] == 0
    campaign.recover(db, output)
    before = table_counts(db)
    assert db.execute('SELECT count(*) FROM observations').fetchone()[0] == 1
    assert db.execute("SELECT count(*) FROM sources WHERE state='pending'").fetchone()[0] == 1
    campaign.recover(db, output)
    assert table_counts(db) == before
    second = campaign.allocate_job(db, plan)
    folder = output/'jobs'/f"{second['id']:08d}"
    folder.mkdir()
    marker = folder/'native.log'
    marker.write_text('interrupted attempt\n')
    campaign.recover(db, output)
    assert db.execute('SELECT state FROM jobs WHERE id=?', (second['id'],)).fetchone()[0] == 'interrupted'
    third = campaign.allocate_job(db, plan)
    assert third['id'] > second['id'] > first['id']
    assert marker.read_text() == 'interrupted attempt\n'


def test_supervisor_lock_rejects_a_duplicate_owner(tmp_path):
    with campaign.campaign_lock(tmp_path):
        with pytest.raises(RuntimeError):
            with campaign.campaign_lock(tmp_path):
                raise AssertionError('a duplicate supervisor acquired the same campaign')


def test_inherited_lock_keeps_orphan_workers_from_being_duplicated(tmp_path):
    child = None
    try:
        with campaign.campaign_lock(tmp_path) as lock_fd:
            child = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(30)'],
                                     pass_fds=(lock_fd,), stdin=subprocess.DEVNULL,
                                     stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        # Closing the supervisor's handle must leave the same flock held by
        # its child, preventing a replacement supervisor launching more work.
        with pytest.raises(RuntimeError):
            with campaign.campaign_lock(tmp_path):
                raise AssertionError('campaign lock vanished while the native child remained alive')
    finally:
        if child is not None:
            child.terminate()
            child.wait(timeout=10)
    with campaign.campaign_lock(tmp_path):
        pass


def test_recovery_distinguishes_partial_negative_snapshot_from_terminal_result(queue_case):
    db, output, plan, native = queue_case
    negative = {k: v for k, v in native.items() if k != 'states'}
    negative['T_sequence_verified'] = False
    partial = write_job_result(db, output, plan, negative)
    terminal = write_job_result(db, output, plan, negative)
    folder = output/'jobs'/f"{terminal['id']:08d}"
    (folder/'native-exit.json').write_text(json.dumps({'returncode': 0}))
    campaign.recover(db, output)
    assert db.execute('SELECT state FROM jobs WHERE id=?', (partial['id'],)).fetchone()[0] == 'interrupted'
    assert db.execute('SELECT state FROM jobs WHERE id=?', (terminal['id'],)).fetchone()[0] == 'bounded'
    assert db.execute('SELECT count(*) FROM sources').fetchone()[0] == 0


def test_recovery_reconstructs_a_lost_or_modified_candidate_sidecar(queue_case):
    db, output, plan, native = queue_case
    job = write_job_result(db, output, plan, native)
    campaign.ingest_result(db, output, job['id'])
    relative = db.execute('SELECT request_path FROM sources').fetchone()[0]
    path = output/relative
    expected = json.loads(path.read_text())
    path.unlink()
    campaign.recover(db, output)
    assert json.loads(path.read_text()) == expected
    path.write_text('{"native":"tampered"}')
    campaign.recover(db, output)
    assert json.loads(path.read_text()) == expected
    assert db.execute('SELECT count(*) FROM observations').fetchone()[0] == 1
    assert db.execute('SELECT count(*) FROM sources').fetchone()[0] == 1


@pytest.mark.skipif(shutil.which('c++') is None, reason='C++17 compiler unavailable')
def test_existing_stop_marker_prevents_new_segments(tmp_path):
    _, _, profile = fixture_data()
    output = tmp_path/'stopped-control'
    campaign.initialize(output, profiles=[profile], segment_seconds=.25,
                        base_seed=20261128000127, workers=1, ceiling=1600)
    (output/'STOP').write_text('stop requested\n')
    campaign.serve(output, max_jobs=1, poll_seconds=.01)
    assert not list((output/'jobs').glob('*/result.json'))
    (output/'STOP').unlink()
    campaign.serve(output, max_jobs=1, poll_seconds=.01)
    assert len(list((output/'jobs').glob('*/result.json'))) == 1



def test_frozen_manifest_rejects_source_and_plan_tampering(tmp_path):
    import hashlib
    frozen=tmp_path/'frozen';frozen.mkdir()
    source=frozen/'source.py';source.write_text('original exact verifier\n')
    plan={'frozen_sha256':{'source.py':hashlib.sha256(source.read_bytes()).hexdigest()}}
    path=tmp_path/'plan.json';path.write_text(json.dumps(plan))
    db=campaign.open_database(tmp_path)
    try:
        with db:db.execute('INSERT INTO meta VALUES (?,?)',('plan_sha256',hashlib.sha256(path.read_bytes()).hexdigest()))
        assert campaign.validate_frozen(tmp_path,db)==plan
        source.write_text('altered verifier\n')
        with pytest.raises(ValueError,match='hash differs'):campaign.validate_frozen(tmp_path,db)
        source.write_text('original exact verifier\n')
        path.write_text(json.dumps({**plan,'different_plan':True}))
        with pytest.raises(ValueError,match='plan differs'):campaign.validate_frozen(tmp_path,db)
    finally:db.close()


def test_recovery_preserves_a_positive_snapshot_after_nonzero_native_exit(queue_case):
    db,output,plan,native=queue_case
    job=write_job_result(db,output,plan,native)
    with db:db.execute('UPDATE jobs SET state=?,error=? WHERE id=?',('failed','native exit-15',job['id']))
    campaign.recover(db,output)
    assert db.execute('SELECT state FROM jobs WHERE id=?',(job['id'],)).fetchone()[0]=='candidate'
    assert db.execute('SELECT COUNT(*) FROM observations').fetchone()[0]==1
    assert db.execute("SELECT COUNT(*) FROM sources WHERE state='pending'").fetchone()[0]==1
    campaign.recover(db,output)
    assert db.execute('SELECT COUNT(*) FROM observations').fetchone()[0]==1


@pytest.mark.skipif(shutil.which('c++') is None, reason='C++17 compiler unavailable')
def test_onehead_positive_control_continues_and_checks_literal_sources(tmp_path):
    from experiments.scalar_lift.onehead_pilot import CONTROL7
    config_path = tmp_path/'config7.json'
    config_path.write_text(json.dumps(CONTROL7))
    profile = {'p': 7, 'mode': 'onehead', 'heads': [1], 'config_path': str(config_path)}
    output = tmp_path/'onehead-positive'
    plan = campaign.initialize(output, profiles=[profile], segment_seconds=.02,
        base_seed=20261128020007, workers=1, ceiling=100)
    campaign.serve(output, max_jobs=2, poll_seconds=.01)
    results = [json.loads(p.read_text()) for p in sorted((output/'jobs').glob('*/result.json'))]
    assert len(results) == 2 and all(r['T_sequence_verified'] for r in results)
    for native in results:
        _, proof = campaign.literal_source(native, CONTROL7, profile)
        assert proof['nonorigin_head_count'] == 1
        assert proof['row_sums'] == [-2, 1, 1, 1]
        assert proof['all_integer_correlations'] == [7]+[0]*6
    db = campaign.open_database(output)
    try:
        assert db.execute('SELECT count(*) FROM observations').fetchone()[0] == 2
        verified = db.execute("SELECT report_json FROM sources WHERE state='verified'").fetchall()
        assert verified and all(json.loads(r['report_json'])['verification_complete'] for r in verified)
    finally:
        db.close()
    command = campaign.native_command(output, plan, {'id': 3, 'profile_index': 0, 'seed': 123})
    assert command[1] == 'onehead' and command[-1] == 'search'


def test_onehead_literal_verifier_enforces_unique_head():
    from experiments.scalar_lift.onehead_pilot import CONTROL7
    native = dict(p=7, m=3, mu=2, states=[0, 1, 2])
    profile = dict(p=7, mode='onehead', heads=[1])
    _, proof = campaign.literal_source(native, CONTROL7, profile)
    assert proof['source_verified']
    with pytest.raises(ValueError):
        campaign.literal_source({**native, 'states': [0, 1, 1]}, CONTROL7, profile)
