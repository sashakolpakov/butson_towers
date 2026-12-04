"""Continuous quotient-guided source search with frozen code and witness queues.

Each seeded native batch samples a broader four-free-row source model. Negative
batches are bounded evidence. An empty fully enumerated single-row population
can retire compatible profiles; discoveries are independently replayed without
stopping the search. A verified core still needs a border and novelty review.
"""
from __future__ import annotations
import argparse
from datetime import datetime,timezone
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import signal
import sqlite3
import subprocess
import sys
import time

def utc():return datetime.now(timezone.utc).isoformat()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def atomic(p,data):
    p=Path(p);temp=p.with_name(p.name+'.tmp')
    temp.write_text(json.dumps(data,indent=2)+'\n');temp.replace(p)
def optional(p):
    try:return read(p)
    except (OSError,ValueError):return None
def row_key(p,r,row):
    variants=[tuple(sign*row[(j+t)%6]for j in range(6))for sign in(-1,1)for t in range(6)]
    return json.dumps([p,r,min(variants)],separators=(',',':'))
def database(out):
    db=sqlite3.connect(out/'ledger.sqlite3');db.row_factory=sqlite3.Row
    db.execute('PRAGMA journal_mode=WAL');db.execute('PRAGMA synchronous=FULL')
    db.executescript('''
      CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY,value TEXT);
      CREATE TABLE IF NOT EXISTS jobs(id INTEGER PRIMARY KEY,model TEXT,seed INTEGER UNIQUE,state TEXT,pid INTEGER,started TEXT,finished TEXT,result TEXT,error TEXT);
      CREATE TABLE IF NOT EXISTS models(id TEXT PRIMARY KEY,state TEXT,reason TEXT);
      CREATE TABLE IF NOT EXISTS exclusions(row_key TEXT PRIMARY KEY,job INTEGER,evidence TEXT);
      CREATE TABLE IF NOT EXISTS candidates(key TEXT PRIMARY KEY,state TEXT,request_path TEXT,verification_path TEXT,error TEXT);
    ''');return db

def initialize(out,bundle,manifest,workers=2,seconds=300,pool_cap=2000,draw_cap=1000000,pair_cap=2000000,seed=2026112900000000):
    if workers not in (1,2)or not math.isfinite(seconds)or seconds<=0:raise ValueError('Use one or two workers and a positive finite batch budget')
    if not(1<=pool_cap<=10000 and 1<=draw_cap<=2000000 and 1<=pair_cap<=2000000 and 0<=seed<2**62):raise ValueError('Invalid resource limits or seed')
    manifest=Path(manifest).resolve();bundle=Path(bundle).resolve();models=[m for m in read(manifest)['models']if m['projection_feasible']]
    if not models:raise ValueError('No projection-feasible models')
    out=Path(out).resolve();out.mkdir(parents=True,exist_ok=False);frozen=out/'frozen';frozen.mkdir()
    names=['continuous.cpp','audited_search_full.cpp','verify_candidate.py','finitefield_helpers.py']
    for name in names:shutil.copy2(bundle/name,frozen/name)
    shutil.copy2(Path(__file__),frozen/'quotient_campaign.py');shutil.copy2(manifest,frozen/'selection.json')
    for model in models:
        if model['modes']!='FFFF' or len(model['rows'])!=4 or any(len(row)!=6 for row in model['rows']):raise ValueError('Expected four-free-row C6 model')
        (frozen/(model['id']+'.txt')).write_text(''.join(' '.join(map(str,row))+'\n'for row in model['rows']))
    subprocess.run(['c++','-O3','-std=c++17',str(frozen/'continuous.cpp'),'-o',str(frozen/'continuous')],check=True)
    hashes={str(p.relative_to(frozen)):sha(p)for p in sorted(frozen.iterdir())if p.is_file()}
    plan=dict(schema='continuous-quotient-source-campaign-v1',created_utc=utc(),models=models,workers=workers,
      segment_seconds=seconds,pool_cap=pool_cap,draw_cap_per_row=draw_cap,stored_pair_cap=pair_cap,base_seed=seed,
      frozen_sha256=hashes,continue_after_source=True,whole_model_complete=False,
      source_scope='C6 x additive(F_p) x additive(F_r), independent QR multipliers, all six quotient fibres free in every row.',
      coverage_policy='Distinct raw indices within each row/batch; fresh seeds across batches may overlap. No exhaustive source or matrix classification.',
      discovery_policy='Persist all exact-key candidates, replay literal full source correlations, retain verified cores for border completion and dated novelty audit; continue searching.',
      diagnostic_pool_policy='Record SHA256 and byte count of regenerable sampled-pools.jsonl, then remove that derived file after the batch. Preserve seeds, counters, fingerprints, progress, all matches and replay evidence.')
    atomic(out/'plan.json',plan);db=database(out)
    with db:
        db.execute('INSERT INTO meta VALUES (?,?)',('plan_sha256',sha(out/'plan.json')))
        db.executemany('INSERT INTO models VALUES (?,?,?)',[(m['id'],'active',None)for m in models])
    db.close();atomic(out/'status.json',dict(schema=plan['schema'],phase='initialized',updated_utc=utc(),active_workers=0,continue_after_source=True))
    return plan

def validate(out,db):
    plan=read(out/'plan.json');row=db.execute('SELECT value FROM meta WHERE key=?',('plan_sha256',)).fetchone()
    if row is None or sha(out/'plan.json')!=row[0]:raise ValueError('Campaign plan hash mismatch')
    for name,digest in plan['frozen_sha256'].items():
        if sha(out/'frozen'/name)!=digest:raise ValueError('Frozen file changed: '+name)
    return plan

def ingest(out,db,job,model):
    folder=out/'jobs'/f'{job["id"]:08d}'
    progress=optional(folder/'result.json')or optional(folder/'progress.json')or{}
    permutation=progress.get('join_pool_permutation')
    file=folder/'matches.jsonl'
    if not permutation or not file.exists():return
    for line in file.read_text().splitlines():
        try:hit=json.loads(line)
        except ValueError:continue
        words=hit.get('words')
        if not isinstance(words,list)or len(words)!=4:continue
        canonical=[None]*4
        for i,original in enumerate(permutation):canonical[original]=words[i]
        key=hashlib.sha256(json.dumps([model['p'],model['r'],canonical],separators=(',',':')).encode()).hexdigest()
        if db.execute('SELECT 1 FROM candidates WHERE key=?',(key,)).fetchone():continue
        dest=out/'candidates'/key;dest.mkdir(parents=True,exist_ok=True)
        request=dict(p=model['p'],r=model['r'],rows=model['rows'],words=words,join_pool_permutation=permutation,source_job=job['id'],seed=job['seed'],model_id=model['id'],native_hit=hit,new_matrix_claimed=False)
        atomic(dest/'request.json',request)
        with db:db.execute('INSERT INTO candidates VALUES (?,?,?,?,?)',(key,'pending',str((dest/'request.json').relative_to(out)),None,None))

def finish(out,db,job,model,returncode):
    folder=out/'jobs'/f'{job["id"]:08d}';ingest(out,db,job,model);result=optional(folder/'result.json')
    with db:
        db.execute('UPDATE jobs SET state=?,finished=?,result=?,error=? WHERE id=?',('bounded'if returncode==0 and result else'failed',utc(),json.dumps(result)if result else None,None if returncode==0 and result else f'exit={returncode}; missing result={result is None}',job['id']))
        if result and result.get('empty_complete_row_excludes_model'):
            for i,(n,drawn,accepted)in enumerate(zip(result['raw_population_per_row'],result['drawn_per_row'],result['accepted_per_row'])):
                if n>0 and drawn==n and accepted==0:
                    key=row_key(model['p'],model['r'],model['rows'][i])
                    db.execute('INSERT OR IGNORE INTO exclusions VALUES (?,?,?)',(key,job['id'],str((folder/'result.json').relative_to(out))))
        excluded={r[0]for r in db.execute('SELECT row_key FROM exclusions')}
        for other in read(out/'plan.json')['models']:
            if any(row_key(other['p'],other['r'],row)in excluded for row in other['rows']):
                db.execute('UPDATE models SET state=?,reason=? WHERE id=?',('excluded','A whole raw row population is empty; row negation/translation preserves its individual spectrum.',other['id']))
    derived=folder/'sampled-pools.jsonl'
    if derived.exists():
        atomic(folder/'sampled-pool-receipt.json',dict(sha256=sha(derived),bytes=derived.stat().st_size,regenerable_diagnostic_removed=True,preserve_all_matches=True))
        derived.unlink()

def status(out,db,plan,children,phase):
    counts=lambda table:dict(db.execute(f'SELECT state,count(*) FROM {table} GROUP BY state').fetchall())
    active=[]
    for ident,(process,log,job,model)in children.items():
        progress=optional(out/'jobs'/f'{ident:08d}'/'progress.json')
        active.append(dict(job_id=ident,pid=process.pid,model_id=model['id'],candidate_order=model['order'],seed=job['seed'],native_progress=progress))
    data=dict(schema=plan['schema'],phase=phase,updated_utc=utc(),supervisor_pid=os.getpid(),active_workers=len(children),
      configured_workers=plan['workers'],candidate_orders=sorted({m['order']for m in plan['models']}),model_counts=counts('models'),job_counts=counts('jobs'),candidate_counts=counts('candidates'),active_searches=active,
      continue_after_source=True,new_matrix_claimed=False,scope=plan['source_scope'])
    atomic(out/'status.json',data);return data

def serve(out,max_jobs=None,poll=1):
    out=Path(out).resolve();lock=(out/'supervisor.lock').open('a+')
    try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:raise RuntimeError('Campaign already has a supervisor or a surviving worker')
    db=database(out);plan=validate(out,db);children={};verifier=None;stop=False;launched=0;last=0
    def request_stop(*unused):
        nonlocal stop;stop=True
    for sig in(signal.SIGTERM,signal.SIGINT):signal.signal(sig,request_stop)
    model_by_id={model['id']:model for model in plan['models']}
    # A worker can have written a witness after an interrupted supervisor's
    # last poll. Replaying all folders is idempotent and recovers that queue.
    for old_job in db.execute('SELECT * FROM jobs ORDER BY id').fetchall():
        ingest(out,db,old_job,model_by_id[old_job['model']])
    with db:
        db.execute("UPDATE jobs SET state='interrupted',finished=? WHERE state='running'",(utc(),))
        db.execute("UPDATE candidates SET state='pending' WHERE state='verifying'")
    try:
        while True:
            stop=stop or(out/'STOP').exists()
            for ident,(process,log,job,model)in list(children.items()):
                ingest(out,db,job,model)
                if process.poll()is not None:
                    finish(out,db,job,model,process.returncode);log.close();del children[ident]
            if verifier and verifier[1].poll()is not None:
                candidate,process,log=verifier;log.close();path=out/'candidates'/candidate['key']/'verification.json';report=optional(path)
                valid=process.returncode==0 and report and report.get('source_valid')
                with db:db.execute('UPDATE candidates SET state=?,verification_path=?,error=? WHERE key=?',('core_verified_border_pending'if valid else'rejected'if report else'verification_failed',str(path.relative_to(out)),None if report else f'verifier exit={process.returncode}',candidate['key']))
                verifier=None
            if stop:
                for process,log,job,model in children.values():
                    if process.poll()is None:process.terminate()
                if not children and verifier is None:break
            else:
                while len(children)<plan['workers']and(max_jobs is None or launched<max_jobs):
                    active={r[0]for r in db.execute("SELECT id FROM models WHERE state='active'")}
                    busy={m['id']for _,_,_,m in children.values()}
                    ident=db.execute('SELECT COALESCE(MAX(id),0)+1 FROM jobs').fetchone()[0]
                    cursor_row=db.execute("SELECT value FROM meta WHERE key='model_cursor'").fetchone()
                    cursor=int(cursor_row[0])if cursor_row else 0
                    options=[((cursor+k)%len(plan['models']),plan['models'][(cursor+k)%len(plan['models'])])for k in range(len(plan['models']))]
                    selected=next(((index,m)for index,m in options if m['id']in active and(m['id']not in busy or len(active)<plan['workers'])),None)
                    if selected is None:break
                    model_index,model=selected
                    seed=plan['base_seed']+ident;folder=out/'jobs'/f'{ident:08d}';folder.mkdir(parents=True)
                    command=[str(out/'frozen/continuous'),str(model['p']),str(model['r']),model['modes'],str(out/'frozen'/(model['id']+'.txt')),str(folder),str(seed),str(plan['segment_seconds']),str(plan['pool_cap']),str(plan['draw_cap_per_row']),str(plan['stored_pair_cap'])]
                    atomic(folder/'request.json',dict(model_id=model['id'],seed=seed,command=command,started_utc=utc()))
                    log=(folder/'native.log').open('ab',buffering=0)
                    environment=dict(os.environ);environment['HADAMARD_SAMPLE_POOL_LOG']='0'
                    process=subprocess.Popen(command,stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,pass_fds=(lock.fileno(),),env=environment)
                    with db:
                        db.execute('INSERT INTO jobs VALUES (?,?,?,?,?,?,?,?,?)',(ident,model['id'],seed,'running',process.pid,utc(),None,None,None))
                        db.execute('INSERT OR REPLACE INTO meta VALUES (?,?)',('model_cursor',str((model_index+1)%len(plan['models']))))
                    job=dict(id=ident,seed=seed);children[ident]=(process,log,job,model);launched+=1
                if verifier is None:
                    candidate=db.execute("SELECT * FROM candidates WHERE state='pending' ORDER BY rowid LIMIT 1").fetchone()
                    if candidate:
                        dest=out/'candidates'/candidate['key'];log=(dest/'verification.log').open('ab',buffering=0)
                        command=[sys.executable,'-B',str(out/'frozen/verify_candidate.py'),'--request',str(out/candidate['request_path']),'--output',str(dest/'verification.json')]
                        process=subprocess.Popen(command,stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,pass_fds=(lock.fileno(),))
                        with db:db.execute("UPDATE candidates SET state='verifying' WHERE key=?",(candidate['key'],))
                        verifier=(candidate,process,log)
                if not children and verifier is None:
                    if max_jobs is not None and launched>=max_jobs:break
                    if not db.execute("SELECT 1 FROM models WHERE state='active'").fetchone():
                        return status(out,db,plan,children,'models_excluded_expansion_required')
            if time.monotonic()-last>=5:
                status(out,db,plan,children,'stopping'if stop else'running');last=time.monotonic()
            time.sleep(poll)
        return status(out,db,plan,children,'stopped'if stop else'bounded_control_finished')
    except BaseException as exc:
        report=status(out,db,plan,children,'supervisor_failed');report['error']=repr(exc);atomic(out/'status.json',report);raise
    finally:
        for process,log,job,model in children.values():
            if process.poll()is None:process.terminate()
            process.wait();log.close()
        if verifier:
            if verifier[1].poll()is None:verifier[1].terminate()
            verifier[1].wait();verifier[2].close()
        db.close();lock.close()

def start(out):
    out=Path(out).resolve();db=database(out);validate(out,db);db.close()
    with(out/'supervisor.lock').open('a+')as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise RuntimeError('Campaign already has a supervisor or a surviving worker')
        # Calling start on an idle stopped campaign is an explicit resume.
        (out/'STOP').unlink(missing_ok=True)
    command=[sys.executable,'-B',str(out/'frozen/quotient_campaign.py'),'serve','--output',str(out)]
    with(out/'supervisor.log').open('ab',buffering=0)as log:
        process=subprocess.Popen(command,stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,start_new_session=True)
    atomic(out/'launch.json',dict(pid=process.pid,command=command,started_utc=utc()));return process.pid

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    init=sub.add_parser('init');init.add_argument('--output',type=Path,required=True);init.add_argument('--bundle',type=Path,required=True);init.add_argument('--manifest',type=Path,required=True)
    init.add_argument('--workers',type=int,default=2);init.add_argument('--seconds',type=float,default=300);init.add_argument('--pool-cap',type=int,default=2000);init.add_argument('--draw-cap',type=int,default=1000000);init.add_argument('--pair-cap',type=int,default=2000000);init.add_argument('--seed',type=int,default=2026112900000000)
    for name in('start','serve','status','stop'):
        p=sub.add_parser(name);p.add_argument('--output',type=Path,required=True)
        if name=='serve':p.add_argument('--max-jobs',type=int)
    args=parser.parse_args(argv)
    if args.command=='init':initialize(args.output,args.bundle,args.manifest,args.workers,args.seconds,args.pool_cap,args.draw_cap,args.pair_cap,args.seed);print(args.output)
    elif args.command=='start':print(json.dumps(dict(supervisor_pid=start(args.output))))
    elif args.command=='serve':
        os.nice(10);print(json.dumps(serve(args.output,args.max_jobs)))
    elif args.command=='stop':(args.output/'STOP').touch();print('Stop requested; all witnesses and progress will be retained.')
    else:print((args.output/'status.json').read_text())
if __name__=='__main__':main()
