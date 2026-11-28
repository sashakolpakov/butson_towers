"""Continuing, frozen T-source campaigns with durable verification queues.

Successful native segments enqueue literal sources and immediately make room
for further searches. Exact source and endpoint checks run in a separate
serial verifier. STOP interrupts the campaign; a later serve resumes its
ledger using new segment seeds, without claiming native RNG-state resume.
"""
from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import hashlib
import json
from math import isfinite
import os
from pathlib import Path
import shutil
import signal
import sqlite3
import subprocess
import sys
import time

from . import hadamard_frame_search as frame

DEFAULT_PROFILES = [
    {'p': 919, 'mode': 'search', 'heads': [5, 7, 9]},
    {'p': 1453, 'mode': 'search', 'heads': [6, 8, 10, 12]},
    {'p': 919, 'mode': 'search', 'heads': [11, 13, 15]},
    {'p': 1951, 'mode': 'search', 'heads': None},
    {'p': 1453, 'mode': 'headless', 'heads': None},
]
SOURCE_FILES = ('source_campaign.py', 'hadamard_frame_search.py',
                'hadamard_frame_search.cpp', 'williamson_scalar_endpoints.py',
                'williamson_inputs.json')


def utc():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def atomic_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + '.tmp')
    with temporary.open('w') as stream:
        json.dump(value, stream, indent=2)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def open_database(output):
    db = sqlite3.connect(Path(output)/'campaign.sqlite3')
    db.row_factory = sqlite3.Row
    db.execute('PRAGMA journal_mode=WAL')
    db.execute('PRAGMA synchronous=FULL')
    db.executescript('''
      CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY,value TEXT NOT NULL);
      CREATE TABLE IF NOT EXISTS jobs(
        id INTEGER PRIMARY KEY,profile_index INTEGER NOT NULL,seed INTEGER UNIQUE NOT NULL,
        state TEXT NOT NULL,pid INTEGER,started TEXT,finished TEXT,error TEXT);
      CREATE TABLE IF NOT EXISTS observations(
        job_id INTEGER PRIMARY KEY,source_key TEXT NOT NULL,native_json TEXT NOT NULL);
      CREATE TABLE IF NOT EXISTS sources(
        source_key TEXT PRIMARY KEY,p INTEGER NOT NULL,request_path TEXT NOT NULL,
        state TEXT NOT NULL,verifier_pid INTEGER,report_json TEXT,error TEXT);
    ''')
    return db


def initialize(output, profiles=None, segment_seconds=600, base_seed=20261128000000,
               workers=2, ceiling=100000):
    if not isfinite(segment_seconds) or segment_seconds <= 0:
        raise ValueError('finite positive segment duration required')
    if type(workers) is not int or not 1 <= workers <= 2:
        raise ValueError('one or two native workers required')
    if type(base_seed) is not int or not 0 <= base_seed < 2**62:
        raise ValueError('base seed must be a nonnegative integer below2^62')
    if type(ceiling) is not int or not 4 <= ceiling <= 100000:
        raise ValueError('endpoint ceiling must be an integer4..100000')
    profiles = [dict(p) for p in (DEFAULT_PROFILES if profiles is None else profiles)]
    if not profiles:
        raise ValueError('at least one source profile required')
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    project = output/'frozen/project'
    module = project/'experiments/scalar_lift'
    module.mkdir(parents=True)
    (project/'experiments/__init__.py').write_text('')
    (module/'__init__.py').write_text('')
    for name in SOURCE_FILES:
        shutil.copy2(Path(__file__).with_name(name), module/name)
    audits = {}
    for index, profile in enumerate(profiles):
        p = profile['p']
        original = Path(profile.pop('config_path', frame.ROOT/f'certificates/scalar-lift/hadamard-frame-p{p}.json'))
        config = json.loads(original.read_text())
        if config['p'] != p or profile['mode'] not in ('search', 'headless', 'onehead'):
            raise ValueError('profile and exact map disagree')
        data = frame.chart(p, config['m'], config['mu'])
        audits[str(index)] = frame.validate_parity_map(data, config)
        if profile['mode'] == 'headless':
            if config['head_net'] != 0 or config['tail_net'] <= 0 or config['fixed_first_head_negative']:
                raise ValueError('zero-head profile has incompatible gauge')
            if profile.get('heads') is not None:
                raise ValueError('headless profile fixes the head count to zero')
        elif profile['mode'] == 'onehead':
            if config['head_net'] != -1 or config['tail_net'] <= 0 or not config['fixed_first_head_negative']:
                raise ValueError('one-head profile has incompatible gauge')
            if profile.get('heads') not in (None, [1]):
                raise ValueError('onehead profile fixes the head count to one')
        elif profile.get('heads') is not None:
            n = data['n']-1
            for h in profile['heads']:
                if (type(h) is not int or h < max(1, abs(config['head_net'])) or
                    n-h < abs(config['tail_net']) or (h-config['head_net']) % 2 or
                    (n-h-config['tail_net']) % 2):
                    raise ValueError('infeasible ordinary head count')
            if not profile['heads']:
                raise ValueError('empty ordinary head-count list')
        relative = f'config-{index}.json'
        atomic_json(output/'frozen'/relative, config)
        frame.write_tables(output/'frozen'/f'table-{index}.bin', data, config['head_net'], config['tail_net'])
        frame.write_parity_map(output/'frozen'/f'columns-{index}.bin', config)
        profile['config_file'] = relative
        profile['id'] = f'length{p}-{profile["mode"]}-{index}'
    compiler = shutil.which('c++')
    if compiler is None:
        raise RuntimeError('C++17 compiler required')
    subprocess.run([compiler, '-O3', '-std=c++17', str(module/'hadamard_frame_search.cpp'),
                    '-o', str(output/'frozen/engine')], check=True)
    hashes = {str(p.relative_to(output/'frozen')): digest(p)
              for p in sorted((output/'frozen').rglob('*')) if p.is_file()}
    plan = {'schema': 'continuing-T-source-campaign-v1', 'profiles': profiles,
            'segment_seconds': segment_seconds, 'base_seed': base_seed, 'workers': workers,
            'endpoint_ceiling': ceiling, 'parity_audits': audits, 'frozen_sha256': hashes,
            'continue_after_source': True, 'within_segment_rng_resume': False,
            'novelty_policy': 'Literal sources and endpoint existence only; class and order novelty require review.',
            'created_utc': utc()}
    atomic_json(output/'plan.json', plan)
    db = open_database(output)
    with db:
        db.execute('INSERT INTO meta VALUES (?,?)', ('plan_sha256', digest(output/'plan.json')))
        db.execute('INSERT INTO meta VALUES (?,?)', ('next_profile', '0'))
    db.close()
    (output/'jobs').mkdir()
    (output/'sources').mkdir()
    for path in (output/'frozen').rglob('*'):
        if path.is_file():
            path.chmod(0o555 if path.name == 'engine' else 0o444)
    (output/'plan.json').chmod(0o444)
    return plan


def validate_frozen(output, db):
    output = Path(output)
    bound = db.execute('SELECT value FROM meta WHERE key=?', ('plan_sha256',)).fetchone()
    if bound is None or digest(output/'plan.json') != bound['value']:
        raise ValueError('immutable campaign plan differs')
    plan = json.loads((output/'plan.json').read_text())
    root = output/'frozen'
    actual = {str(p.relative_to(root)) for p in root.rglob('*') if p.is_file()}
    if actual != set(plan['frozen_sha256']):
        raise ValueError('frozen file set differs')
    for name, expected in plan['frozen_sha256'].items():
        path = root/name
        if path.is_symlink() or digest(path) != expected:
            raise ValueError('frozen source hash differs: '+name)
    return plan


def literal_source(native, config, profile):
    """Rebuild actual residues and check all integer source correlations."""
    import numpy as np
    p, m, mu = config['p'], config['m'], config['mu']
    if profile.get('p') != p or profile.get('mode') not in ('search', 'headless', 'onehead'):
        raise ValueError('profile and source identity differ')
    if any(native.get(k) != config[k] for k in ('p', 'm', 'mu')):
        raise ValueError('native candidate and map identity differ')
    states = native.get('states')
    if (not isinstance(states, list) or len(states) != 1+(p-1)//m or
        any(type(s) is not int or not 0 <= s < 8 for s in states) or states[0] != 0):
        raise ValueError('invalid literal orbit states')
    rows = np.zeros((4, p), dtype=np.int64)
    rows[0, 0] = 1
    seen, orbit = {0}, 1
    for representative in range(1, p):
        if representative in seen:
            continue
        axis, negative = divmod(states[orbit], 2)
        x = representative
        for k in range(m):
            if x in seen:
                raise ValueError('overlapping literal orbits')
            seen.add(x)
            a = 0 if axis == 0 else 1+(axis-1+k) % 3
            rows[a, x] = 1-2*negative
            x = x*mu % p
        if x != representative:
            raise ValueError('literal orbit did not close')
        orbit += 1
    if len(seen) != p or orbit != len(states) or not np.all(np.sum(abs(rows), axis=0) == 1):
        raise ValueError('literal disjoint-support partition failed')
    expected = [1+m*config['head_net']] + [(m//3)*config['tail_net']]*3
    if rows.sum(axis=1).tolist() != expected:
        raise ValueError('literal row sums differ')
    heads = sum(s//2 == 0 for s in states[1:])
    if profile['mode'] == 'headless':
        if heads or states[1] != 2:
            raise ValueError('zero-head gauge failed')
    else:
        if profile['mode'] == 'onehead' and (heads != 1 or config['head_net'] != -1 or
                config['tail_net'] <= 0 or not config['fixed_first_head_negative']):
            raise ValueError('one-head gauge failed')
        if states[1] != int(config['fixed_first_head_negative']):
            raise ValueError('first-head/sign gauge failed')
        if profile.get('heads') is not None and heads not in profile['heads']:
            raise ValueError('head-count stratum failed')
    # The actual multiplier action fixes channel0 and cycles channels1,2,3.
    if not np.array_equal(rows[:, (mu*np.arange(p)) % p], rows[[0, 3, 1, 2]]):
        raise ValueError('literal multiplier covariance failed')
    correlations = [int(np.sum(rows*np.roll(rows, -s, axis=1))) for s in range(p)]
    if correlations != [p]+[0]*(p-1):
        raise ValueError('complete integer T-source Gram failed')
    return rows, {'p': p, 'm': m, 'mu': mu, 'states': states,
        'literal_rows': rows.tolist(), 'literal_int8_sha256': hashlib.sha256(rows.astype(np.int8).tobytes()).hexdigest(),
        'all_cyclic_shifts_checked': p, 'all_integer_correlations': correlations,
        'row_sums': expected, 'nonorigin_head_count': heads,
        'entry_alphabet': [-1, 0, 1], 'one_sign_per_position': True,
        'multiplier_covariance_checked': True, 'source_verified': True,
        'equivalence_class_novelty': 'unassessed', 'new_order_claimed': False}


def verify_candidate(request_path, output, ceiling=100000):
    from . import williamson_scalar_endpoints as scalar
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    request = json.loads(Path(request_path).read_text())
    rows, source = literal_source(request['native'], request['config'], request['profile'])
    atomic_json(output/'source.json', source)
    coefficients, od = scalar.verify_orthogonal_design(rows)
    inputs = json.loads(scalar.INPUTS.read_text())
    endpoints = []
    for entry in inputs['entries']:
        width = entry['order']
        order = 4*source['p']*width
        if order > ceiling:
            continue
        matrices, proof = scalar.verified_williamson(width)
        endpoint = scalar.ScalarEndpoint(coefficients, matrices)
        controls = scalar.row_controls(endpoint)
        power = 0
        while order <= ceiling:
            endpoints.append({'order': order, 'Williamson_width': width, 'tensor_H2_exponent': power,
                'source': proof, 'base_row_controls': controls,
                'algebra': scalar.algebra_description(width),
                'weighted_source_order': 4*source['p'], 'weighted_Gram_scale': 4*source['p']*width,
                'normalized_trace_metric': f'I_{width}', 'conjugation_action': 'transpose',
                'actual_endpoint_alphabet': [-1, 1], 'endpoint_Gram_scale': order,
                'complete_algebraic_Gram_proof': True,
                'literal_recipe': 'sum_j X_j tensor A_j, then tensor with the recorded number of H2 factors',
                'novelty': 'unassessed', 'Lean_status': 'not added', 'new_order_claimed': False})
            power += 1
            order *= 2
    result = {'source': source, 'orthogonal_design': od, 'endpoints': endpoints,
              'verification_complete': True, 'novelty': 'unassessed', 'new_order_claimed': False}
    atomic_json(output/'endpoints.json', result)
    return result


def ingest_result(db, output, job_id):
    """Commit candidate observation, verification queue and job outcome atomically."""
    output = Path(output)
    job = db.execute('SELECT * FROM jobs WHERE id=?', (job_id,)).fetchone()
    if job is None:
        raise ValueError('unknown job')
    if job['state'] not in ('running', 'planned', 'failed', 'interrupted'):
        return
    plan = json.loads((output/'plan.json').read_text())
    profile = plan['profiles'][job['profile_index']]
    folder = output/'jobs'/f'{job_id:08d}'
    native = json.loads((folder/'result.json').read_text())
    if job['state'] in ('failed', 'interrupted') and 'states' not in native:
        return
    config = json.loads((output/'frozen'/profile['config_file']).read_text())
    if any(native.get(k) != config[k] for k in ('p', 'm', 'mu')):
        raise ValueError('result belongs to another chart')
    with db:
        if 'states' in native:
            key_data = {'p': config['p'], 'm': config['m'], 'mu': config['mu'], 'states': native['states']}
            key = hashlib.sha256(json.dumps(key_data, sort_keys=True).encode()).hexdigest()
            candidate_dir = output/'sources'/key
            candidate_dir.mkdir(exist_ok=True)
            request_path = candidate_dir/'request.json'
            if not request_path.exists():
                atomic_json(request_path, {'native': native, 'config': config, 'profile': profile})
            db.execute('INSERT OR IGNORE INTO sources(source_key,p,request_path,state) VALUES (?,?,?,?)',
                       (key, config['p'], str(request_path.relative_to(output)), 'pending'))
            db.execute('INSERT OR IGNORE INTO observations VALUES (?,?,?)',
                       (job_id, key, json.dumps(native)))
        db.execute('UPDATE jobs SET state=?,finished=? WHERE id=?',
                   ('candidate' if 'states' in native else 'bounded', utc(), job_id))


def recover(db, output):
    """Reconcile terminal files; interrupted segments retain unique directories."""
    output = Path(output)
    for job in db.execute("SELECT * FROM jobs WHERE state IN ('planned','running','failed','interrupted')").fetchall():
        result = output/'jobs'/f'{job["id"]:08d}'/'result.json'
        if result.exists():
            try:
                native = json.loads(result.read_text())
                if job['state'] in ('failed', 'interrupted') and 'states' not in native:
                    continue
                terminal = result.with_name('native-exit.json')
                if 'states' not in native and (not terminal.exists() or
                        json.loads(terminal.read_text()).get('returncode') != 0):
                    raise ValueError('Only a partial native snapshot survived the interruption')
                ingest_result(db, output, job['id'])
                continue
            except (ValueError, OSError, json.JSONDecodeError) as exc:
                error = str(exc)
        else:
            if job['state'] in ('failed', 'interrupted'):
                continue
            error = 'Supervisor interrupted; no terminal native result. Within-segment RNG resume is unavailable.'
        with db:
            db.execute('UPDATE jobs SET state=?,finished=?,error=? WHERE id=?',
                       ('interrupted', utc(), error, job['id']))
    for source in db.execute("SELECT * FROM sources WHERE state='verifying'").fetchall():
        result = output/'sources'/source['source_key']/'verification/endpoints.json'
        with db:
            if result.exists():
                db.execute('UPDATE sources SET state=?,report_json=?,verifier_pid=NULL WHERE source_key=?',
                           ('verified', result.read_text(), source['source_key']))
            else:
                db.execute('UPDATE sources SET state=?,verifier_pid=NULL WHERE source_key=?',
                           ('pending', source['source_key']))
    for source in db.execute("SELECT * FROM sources WHERE state='pending'").fetchall():
        restore_request(db, output, source)


def restore_request(db, output, source):
    """The transaction's observation can restore any lost queue sidecar."""
    output = Path(output)
    observation = db.execute('''SELECT observations.native_json,jobs.profile_index
        FROM observations JOIN jobs ON jobs.id=observations.job_id
        WHERE source_key=? ORDER BY job_id LIMIT 1''', (source['source_key'],)).fetchone()
    if observation is None:
        raise ValueError('source has no durable observation')
    plan = json.loads((output/'plan.json').read_text())
    profile = plan['profiles'][observation['profile_index']]
    config = json.loads((output/'frozen'/profile['config_file']).read_text())
    native = json.loads(observation['native_json'])
    key_data = {'p': config['p'], 'm': config['m'], 'mu': config['mu'], 'states': native['states']}
    if hashlib.sha256(json.dumps(key_data, sort_keys=True).encode()).hexdigest() != source['source_key']:
        raise ValueError('durable observation identity differs')
    path = output/source['request_path']
    path.parent.mkdir(parents=True, exist_ok=True)
    atomic_json(path, {'native': native, 'config': config, 'profile': profile})


def allocate_job(db, plan):
    next_profile = int(db.execute("SELECT value FROM meta WHERE key='next_profile'").fetchone()['value'])
    verified = {r['p'] for r in db.execute("SELECT p FROM sources WHERE state='verified'")}
    profiles = plan['profiles']
    eligible = [i for i, p in enumerate(profiles) if p['p'] not in verified] or list(range(len(profiles)))
    index = next((next_profile+j) % len(profiles) for j in range(len(profiles))
                 if (next_profile+j) % len(profiles) in eligible)
    job_id = db.execute('SELECT COALESCE(MAX(id),0)+1 FROM jobs').fetchone()[0]
    with db:
        db.execute('INSERT INTO jobs(id,profile_index,seed,state) VALUES (?,?,?,?)',
                   (job_id, index, plan['base_seed']+job_id, 'planned'))
        db.execute("UPDATE meta SET value=? WHERE key='next_profile'", (str((index+1) % len(profiles)),))
    return db.execute('SELECT * FROM jobs WHERE id=?', (job_id,)).fetchone()


def native_command(output, plan, job):
    output = Path(output)
    index = job['profile_index']
    profile = plan['profiles'][index]
    folder = output/'jobs'/f'{job["id"]:08d}'
    command = [str(output/'frozen/engine'), profile['mode'], str(output/'frozen'/f'table-{index}.bin'),
               str(output/'frozen'/f'columns-{index}.bin'), str(folder/'result.json'),
               str(plan['segment_seconds']), str(job['seed'])]
    if profile['mode'] in ('headless', 'onehead'):
        command.append('search')
    elif profile.get('heads') is not None:
        command.extend(['0', ','.join(map(str, profile['heads']))])
    return command


def runtime_env(output):
    env = dict(os.environ)
    env.update(PYTHONPATH=str(Path(output)/'frozen/project'), PYTHONDONTWRITEBYTECODE='1',
               OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    return env


def write_status(db, output, plan, phase):
    job_counts = {r['state']: r['n'] for r in db.execute('SELECT state,COUNT(*) n FROM jobs GROUP BY state')}
    source_counts = {r['state']: r['n'] for r in db.execute('SELECT state,COUNT(*) n FROM sources GROUP BY state')}
    running = []
    for job in db.execute("SELECT * FROM jobs WHERE state='running'"):
        result = Path(output)/'jobs'/f'{job["id"]:08d}'/'result.json'
        snapshot = None
        try:
            snapshot = json.loads(result.read_text())
            snapshot = {k: v for k, v in snapshot.items() if k not in ('parameter_examples', 'records', 'states')}
        except (OSError, ValueError):
            pass
        running.append({'job': dict(job), 'profile': plan['profiles'][job['profile_index']],
                        'native_snapshot': snapshot})
    endpoint_orders = set()
    verified_literals = 0
    for source in db.execute('SELECT source_key,state,report_json FROM sources'):
        proof = Path(output)/'sources'/source['source_key']/'verification/source.json'
        verified_literals += proof.exists() and source['state'] != 'rejected'
        if source['state'] == 'verified':
            endpoint_orders.update(e['order'] for e in json.loads(source['report_json'])['endpoints'])
    status = {'schema': plan['schema'], 'phase': phase, 'supervisor_pid': os.getpid(),
        'updated_utc': utc(), 'job_counts': job_counts, 'source_counts': source_counts,
        'candidate_observations': db.execute('SELECT COUNT(*) FROM observations').fetchone()[0],
        'active_searches': running, 'verification_queue': source_counts.get('pending', 0),
        'independently_verified_literal_sources': verified_literals,
        'verified_endpoint_orders': sorted(endpoint_orders),
        'continue_after_source': True, 'all_searches_complete': False, 'new_order_claimed': False,
        'novelty_review_required': True}
    atomic_json(Path(output)/'status.json', status)
    return status


@contextmanager
def campaign_lock(output):
    with (Path(output)/'supervisor.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError('another supervisor owns this campaign') from exc
        yield lock.fileno()


def serve(output, max_jobs=None, poll_seconds=.5):
    output = Path(output).resolve()
    if max_jobs is not None and (type(max_jobs) is not int or max_jobs < 0):
        raise ValueError('max_jobs must be a nonnegative integer')
    if not isfinite(poll_seconds) or poll_seconds <= 0:
        raise ValueError('positive polling interval required')
    with campaign_lock(output) as lock_fd:
        db = open_database(output)
        plan = validate_frozen(output, db)
        recover(db, output)
        children, verifier = {}, None
        launched, stop = 0, False
        previous_handlers = {}
        def stopping(_sig, _frame):
            nonlocal stop
            stop = True
        for sig in (signal.SIGTERM, signal.SIGINT):
            previous_handlers[sig] = signal.signal(sig, stopping)
        env = runtime_env(output)
        project = output/'frozen/project'
        last_status = 0.
        try:
            while True:
                stop = stop or (output/'STOP').exists()
                for job_id, (process, log) in list(children.items()):
                    if process.poll() is None:
                        continue
                    log.close()
                    atomic_json(output/'jobs'/f'{job_id:08d}'/'native-exit.json',
                                {'returncode': process.returncode, 'finished_utc': utc()})
                    if process.returncode == 0:
                        try:
                            ingest_result(db, output, job_id)
                            outcome = db.execute('SELECT state FROM jobs WHERE id=?', (job_id,)).fetchone()['state']
                            print(json.dumps({'event': 'native_segment_recorded', 'job': job_id,
                                              'outcome': outcome, 'utc': utc()}), flush=True)
                        except Exception as exc:
                            with db:
                                db.execute('UPDATE jobs SET state=?,finished=?,error=? WHERE id=?',
                                           ('failed', utc(), repr(exc), job_id))
                    else:
                        positive = False
                        result = output/'jobs'/f'{job_id:08d}'/'result.json'
                        try:
                            if result.exists() and 'states' in json.loads(result.read_text()):
                                ingest_result(db, output, job_id)
                                positive = True
                        except (ValueError, OSError) as exc:
                            print(json.dumps({'event': 'interrupted_result_needs_review',
                                              'job': job_id, 'error': repr(exc)}), flush=True)
                        with db:
                            db.execute('UPDATE jobs SET state=?,finished=?,error=? WHERE id=?',
                                       ('candidate' if positive else 'interrupted' if stop else 'failed', utc(),
                                        f'native process exit{process.returncode}', job_id))
                    del children[job_id]
                if verifier is not None and verifier[1].poll() is not None:
                    key, process, log = verifier
                    log.close()
                    folder = output/'sources'/key/'verification'
                    if process.returncode == 0 and (folder/'endpoints.json').exists():
                        state, report, error = 'verified', (folder/'endpoints.json').read_text(), None
                    else:
                        state = ('pending' if stop else
                                 'endpoint_failed' if (folder/'source.json').exists() else 'rejected')
                        report, error = None, f'verification process exit{process.returncode}; see verification.log'
                    with db:
                        db.execute('UPDATE sources SET state=?,report_json=?,error=?,verifier_pid=NULL WHERE source_key=?',
                                   (state, report, error, key))
                    print(json.dumps({'event': 'verification_recorded', 'source_key': key,
                                      'state': state, 'utc': utc()}), flush=True)
                    verifier = None
                if stop:
                    for process, _log in children.values():
                        if process.poll() is None:
                            process.terminate()
                    if verifier is not None and verifier[1].poll() is None:
                        verifier[1].terminate()
                    if not children and verifier is None:
                        break
                else:
                    while len(children) < plan['workers'] and (max_jobs is None or launched < max_jobs):
                        validate_frozen(output, db)
                        job = allocate_job(db, plan)
                        folder = output/'jobs'/f'{job["id"]:08d}'
                        folder.mkdir(exist_ok=False)
                        command = native_command(output, plan, job)
                        atomic_json(folder/'command.json', command)
                        log = (folder/'native.log').open('ab', buffering=0)
                        process = subprocess.Popen(command, cwd=project, env=env, stdout=log,
                                                   stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                                   pass_fds=(lock_fd,))
                        with db:
                            db.execute('UPDATE jobs SET state=?,pid=?,started=? WHERE id=?',
                                       ('running', process.pid, utc(), job['id']))
                        children[job['id']] = (process, log)
                        launched += 1
                    if verifier is None:
                        source = db.execute("SELECT * FROM sources WHERE state='pending' ORDER BY rowid LIMIT 1").fetchone()
                        if source is not None:
                            restore_request(db, output, source)
                            folder = output/'sources'/source['source_key']
                            command = [sys.executable, '-B', '-m', 'experiments.scalar_lift.source_campaign',
                                '_verify', '--request', str(output/source['request_path']),
                                '--output', str(folder/'verification'), '--ceiling', str(plan['endpoint_ceiling'])]
                            log = (folder/'verification.log').open('ab', buffering=0)
                            process = subprocess.Popen(command, cwd=project, env=env, stdout=log,
                                                       stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                                       pass_fds=(lock_fd,))
                            with db:
                                db.execute("UPDATE sources SET state='verifying',verifier_pid=? WHERE source_key=?",
                                           (process.pid, source['source_key']))
                            verifier = (source['source_key'], process, log)
                    if max_jobs is not None and launched >= max_jobs and not children and verifier is None:
                        break
                if time.monotonic()-last_status >= 5:
                    write_status(db, output, plan, 'stopping' if stop else 'running')
                    last_status = time.monotonic()
                time.sleep(poll_seconds)
            return write_status(db, output, plan, 'stopped' if stop else 'bounded_control_finished')
        except BaseException as exc:
            status = write_status(db, output, plan, 'supervisor_failed')
            status['error'] = repr(exc)
            atomic_json(output/'status.json', status)
            raise
        finally:
            for process, log in children.values():
                if process.poll() is None:
                    process.terminate()
                process.wait()
                log.close()
            if verifier is not None:
                if verifier[1].poll() is None:
                    verifier[1].terminate()
                verifier[1].wait()
                verifier[2].close()
            for sig, handler in previous_handlers.items():
                signal.signal(sig, handler)
            db.close()


def start(output):
    """Detach the frozen supervisor; its lock rejects any duplicate launcher."""
    output = Path(output).resolve()
    db = open_database(output)
    validate_frozen(output, db)
    db.close()
    command = [sys.executable, '-B', '-m', 'experiments.scalar_lift.source_campaign',
               'serve', '--output', str(output)]
    with (output/'supervisor.log').open('ab', buffering=0) as log:
        process = subprocess.Popen(command, cwd=output/'frozen/project', env=runtime_env(output),
            stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
    atomic_json(output/'launch.json', {'pid': process.pid, 'command': command, 'launched_utc': utc()})
    return process.pid


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    init = commands.add_parser('init')
    init.add_argument('--output', type=Path, required=True)
    init.add_argument('--segment-seconds', type=float, default=600)
    init.add_argument('--workers', type=int, default=2)
    init.add_argument('--seed-base', type=int, default=20261128000000)
    init.add_argument('--ceiling', type=int, default=100000)
    init.add_argument('--onehead919', action='store_true', help='use only the conditional T919 H1 profile')
    for name in ('start', 'serve', 'status', 'stop'):
        sub = commands.add_parser(name)
        sub.add_argument('--output', type=Path, required=True)
        if name == 'serve':
            sub.add_argument('--max-jobs', type=int)
            sub.add_argument('--nice', type=int, default=10)
    check = commands.add_parser('_verify')
    check.add_argument('--request', type=Path, required=True)
    check.add_argument('--output', type=Path, required=True)
    check.add_argument('--ceiling', type=int, default=100000)
    args = parser.parse_args(argv)
    if args.command == 'init':
        profiles = [{'p': 919, 'mode': 'onehead', 'heads': [1]}] if args.onehead919 else None
        initialize(args.output, profiles=profiles, segment_seconds=args.segment_seconds, base_seed=args.seed_base,
                   workers=args.workers, ceiling=args.ceiling)
        print(args.output)
    elif args.command == 'start':
        print(json.dumps({'supervisor_pid': start(args.output)}))
    elif args.command == 'serve':
        if not 0 <= args.nice <= 19:
            parser.error('nice must be0..19')
        if args.nice:
            os.nice(args.nice)
        print(json.dumps(serve(args.output, max_jobs=args.max_jobs)))
    elif args.command == '_verify':
        verify_candidate(args.request, args.output, args.ceiling)
    elif args.command == 'stop':
        (args.output/'STOP').touch()
        print('Stop requested; candidate records and interrupted segments are retained.')
    else:
        print((args.output/'status.json').read_text())


if __name__ == '__main__':
    main()
