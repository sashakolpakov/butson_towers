"""Validated, bounded T919 H1 comparison and fresh conditional pilots.

Native wall budgets exclude compilation and exact controls. The old live
campaign is untouched. Counts and endpoints carry no automatic novelty claim.
"""
from __future__ import annotations
import argparse
from contextlib import contextmanager
import hashlib
import json
import os
import numpy as np
from math import isfinite
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import time
from . import hadamard_frame_search as frame
from . import source_campaign as campaign

CONTROL7 = dict(p=7,m=3,mu=2,field_degree=1,field_modulus=3,
                inverse_columns=[5,10,11,13],head_net=-1,tail_net=1,
                fixed_first_head_negative=True)
PAIR_ROWS = [(0,1),(1,0),(1,2),(1,44642),(2,72539),(1,128134)]


def write(path,value):
    campaign.atomic_json(path,value)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def metrics(result):
    axes=result.get('onehead_axes',result.get('axis_patterns_sign_lifted',0))
    mod8=result.get('mod8',result.get('mod8_passed',0))
    dc=result.get('DC',result.get('DC_passed_after_mod8',0))
    seconds=result['seconds']
    return dict(axis_lifts=axes,mod8_roots=mod8,exact_count_survivors=dc,
        native_seconds=seconds,axis_lifts_per_second=axes/seconds,
        mod8_roots_per_second=mod8/seconds,exact_count_survivors_per_second=dc/seconds,
        mod4_inconsistent=result['mod4_inconsistent'],rank_limit_skipped=result['rank_limit_skipped'])



def preserve_candidate(folder, config, profile, requests):
    """Queue a readable positive native snapshot before child/metric failures."""
    folder = Path(folder)
    try:
        native = json.loads((folder/'result.json').read_text())
    except (FileNotFoundError, json.JSONDecodeError):
        return
    if isinstance(native, dict) and 'states' in native:
        path = folder/'source-request.json'
        write(path, dict(native=native, config=config, profile=profile))
        if path not in requests:
            requests.append(path)


def native_segment(command, folder, *, env, timeout, config, profile, requests):
    """Keep candidate snapshots even if the child exits unsuccessfully."""
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    started = time.monotonic()
    try:
        with (folder/'native.log').open('w') as log:
            subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT,
                           env=env, timeout=timeout)
    finally:
        elapsed = time.monotonic()-started
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        # Capture before propagating a nonzero exit, timeout or interruption;
        # keep its I/O outside the native subprocess wall measurement.
        preserve_candidate(folder, config, profile, requests)
    native = json.loads((folder/'result.json').read_text())
    cpu = (after.ru_utime-before.ru_utime)+(after.ru_stime-before.ru_stime)
    return native, elapsed, cpu


@contextmanager
def verify_pending_on_exit(requests):
    """Replay queued sources even when a search or throughput gate fails."""
    verified = []
    try:
        yield verified
    finally:
        active_error = sys.exc_info()[0] is not None
        errors = []
        for request in requests:
            try:
                verified.append(campaign.verify_candidate(request, request.parent/'verified', ceiling=100000))
            except Exception as exc:
                errors.append(exc)
                write(request.parent/'verification-failure.json',
                      dict(error=repr(exc), request_retained=True, verification_complete=False))
        if errors and not active_error:
            raise RuntimeError('Candidate verification failed; requests and failure records retained') from errors[0]


def run(output,*,seconds=120,benchmark_seconds=10,replicates=2,pilot_runs=2,seed=20261128010000):
    if any(not isfinite(x) or x<=0 for x in [seconds,benchmark_seconds]):
        raise ValueError('finite positive native budgets required')
    if any(type(x) is not int or x<1 for x in [replicates,pilot_runs]):
        raise ValueError('positive integer repetition counts required')
    if type(seed) is not int or not 0<=seed<2**62:
        raise ValueError('nonnegative seed below2^62 required')
    output=Path(output).resolve();output.mkdir(parents=True,exist_ok=False)
    frozen=output/'frozen';frozen.mkdir()
    inputs=[Path(__file__),Path(frame.__file__),frame.NATIVE_SOURCE,Path(campaign.__file__),
            Path(campaign.__file__).with_name('williamson_scalar_endpoints.py'),
            Path(campaign.__file__).with_name('williamson_inputs.json'),
            frame.ROOT/'certificates/scalar-lift/hadamard-frame-p919.json']
    for p in inputs:shutil.copy2(p,frozen/p.name)
    hashes={p.name:sha(p) for p in frozen.iterdir()}
    write(output/'specification.json',dict(seed=seed,benchmark_seconds=benchmark_seconds,
        benchmark_repetitions=replicates,pilot_seconds=seconds,pilot_runs=pilot_runs,
        captured_source_sha256=hashes,source_capture_phase='before native compilation and controls',
        scope='Bounded H1 construction pilots; no chart-wide completeness or novelty claim.'))
    binary=frozen/'engine'
    subprocess.run(['c++','-O3','-std=c++17',str(frozen/frame.NATIVE_SOURCE.name),'-o',str(binary)],check=True)
    hashes['engine']=sha(binary)
    config=json.loads((frozen/'hadamard-frame-p919.json').read_text())
    data=frame.chart(config['p'],config['m'],config['mu'])
    audits={'T919':frame.validate_parity_map(data,config),'T7':frame.validate_parity_map(config=CONTROL7,
              data=frame.chart(7,3,2))}
    table,columns=frozen/'table919.bin',frozen/'columns919.bin'
    frame.write_tables(table,data,-1,1);frame.write_parity_map(columns,config)
    control=output/'controls';control.mkdir()
    small=frame.chart(7,3,2)
    frame.write_tables(control/'table7.bin',small,-1,1)
    frame.write_parity_map(control/'columns7.bin',CONTROL7)
    subprocess.run([str(binary),'onehead',str(control/'table7.bin'),str(control/'columns7.bin'),
                    str(control/'complete7.json'),'0','0','exhaustive'],check=True,stdout=subprocess.DEVNULL)
    complete=json.loads((control/'complete7.json').read_text())
    got={tuple(2*a+((mask>>i)&1) for i,a in enumerate([0,0,(row['colors']>>2)&3]))
         for row in complete['records'] for mask in row['negative_masks']}
    expected={(0,1,2),(0,1,4),(0,1,6)}
    if got!=expected or len(complete['records'])!=3:
        raise ArithmeticError('complete positive one-head T7 control differs')
    for states in expected:
        literal=frame.expand(list(states),small)
        if any(int((literal*np.roll(literal,-s,axis=1)).sum()) for s in range(1,7)):
            raise ArithmeticError('literal T7 control failed')
    endpoint=frame.verify_endpoint(list(sorted(expected)[0]),small,control/'H84')
    if endpoint['endpoint_order']!=84:raise ArithmeticError('small endpoint changed')
    pair_checks=[]
    for p,q in PAIR_ROWS:
        path=control/f'pair-{p}-{q}.json'
        subprocess.run([str(binary),'onehead',str(table),str(columns),str(path),'0','0','checkpair',str(p),str(q)],
                       check=True,stdout=subprocess.DEVNULL)
        pair_checks.append(json.loads(path.read_text()))
    write(control/'summary.json',dict(parity_audits=audits,complete_T7_sources=len(got),
        complete_T7_axis_words=len(complete['records']),full_H84_integer_Gram_verified=True,
        pair_checks=pair_checks,
        independence_scope='Native full-w versus packed controls; additional external Python full-set and literal-parity controls are retained in test_onehead_search.py.'))
    reports=[];requests=[]
    env=os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    def native_run(label,mode,budget,run_seed):
        folder=output/label;folder.mkdir()
        command=[str(binary),mode,str(table),str(columns),str(folder/'result.json'),str(budget),str(run_seed)]
        command+=['search'] if mode=='onehead' else ['0','1']
        write(folder/'command.json',command)
        r,elapsed,cpu=native_segment(command,folder,env=env,timeout=budget+60,
            config=config,profile=dict(p=919,mode=mode,heads=[1]),requests=requests)
        m=metrics(r)
        item=dict(label=label,mode=mode,seed=run_seed,requested_native_seconds=budget,
                  subprocess_wall_seconds=elapsed,native_child_cpu_seconds=cpu,
                  axis_lifts_per_child_cpu_second=m['axis_lifts']/cpu,**m)
        reports.append(item);write(folder/'metrics.json',item)
        write(output/'progress.json',dict(runs=reports,candidate_observations=len(requests),search_complete=False))
        print(json.dumps(item),flush=True)
    with verify_pending_on_exit(requests) as verified:
        for i in range(replicates):
            # Reverse the order on alternate repetitions to reduce temporal bias.
            modes=['search','onehead'] if i%2==0 else ['onehead','search']
            for j,mode in enumerate(modes):native_run(f'benchmark-{i}-{mode}',mode,benchmark_seconds,seed+2*i+j)
        aggregate={}
        for mode in ['search','onehead']:
            selected=[r for r in reports if r['mode']==mode]
            wall=sum(r['native_seconds'] for r in selected);cpu=sum(r['native_child_cpu_seconds'] for r in selected)
            aggregate[mode]={key:sum(r[key] for r in selected) for key in ['axis_lifts','mod8_roots','exact_count_survivors']}
            aggregate[mode].update(native_wall_seconds=wall,native_child_cpu_seconds=cpu)
            for key in ['axis_lifts','mod8_roots','exact_count_survivors']:
                aggregate[mode][key+'_per_second']=aggregate[mode][key]/wall
                aggregate[mode][key+'_per_cpu_second']=aggregate[mode][key]/cpu
        ratios={key:aggregate['onehead'][key]/aggregate['search'][key] if aggregate['search'][key] else None
                for key in ['axis_lifts_per_second','mod8_roots_per_second','exact_count_survivors_per_second','axis_lifts_per_cpu_second']}
        write(output/'benchmark.json',dict(aggregate=aggregate,conditional_to_ordinary=ratios,
            scope='Same-host H1 end-to-end rates. Different dependent streams; no solution-density comparison. Host contention is retained in both wall and child CPU measurements.'))
        if aggregate['onehead']['axis_lifts_per_cpu_second'] < aggregate['search']['axis_lifts_per_cpu_second']:
            raise ArithmeticError('conditional pilot did not pass the useful-throughput gate; no extended pilots launched')
        for i in range(pilot_runs):native_run(f'pilot-{i}','onehead',seconds,seed+100+i)
    for original in inputs:
        if sha(original)!=hashes[original.name]:raise RuntimeError('source changed during pilot: '+str(original))
    for path in frozen.iterdir():
        if path.is_file():hashes[path.name]=sha(path)
    summary=dict(schema='T919-onehead-validated-pilot-v1',runs=reports,benchmark=aggregate,
        conditional_to_ordinary=ratios,candidate_observations=len(requests),
        independently_verified_sources=len(verified),source_sha256=hashes,
        search_complete=False,new_order_claimed=False,
        scope='H1 source construction in the fixed p919/m27/mu207 chart only.')
    write(output/'summary.json',summary)
    print(json.dumps({'output':str(output),'speed_ratios':ratios,'candidate_observations':len(requests)}),flush=True)
    return summary


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=120)
    p.add_argument('--benchmark-seconds',type=float,default=10)
    p.add_argument('--replicates',type=int,default=2)
    p.add_argument('--pilot-runs',type=int,default=2)
    p.add_argument('--seed',type=int,default=20261128010000)
    a=p.parse_args(argv)
    run(a.output,seconds=a.seconds,benchmark_seconds=a.benchmark_seconds,
        replicates=a.replicates,pilot_runs=a.pilot_runs,seed=a.seed)
if __name__=='__main__':main()
