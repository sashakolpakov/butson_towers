"""Bounded final-correlation audit. Run from the butson_towers project root.

Requires the diagnostic engine built by build_diagnostics.py in --output.
Writes all observed exact-DC survivor rows; no completeness or hit-rate claim.
"""
import argparse, collections, hashlib, json, math, os
from pathlib import Path
import subprocess, sys, time
import numpy as np
sys.path.insert(0,str(Path.cwd()))
from experiments.scalar_lift import hadamard_frame_search as frame

def write(path,x): path.write_text(json.dumps(x,indent=2)+'\n')
def rank_and_membership(vectors,target):
    piv={}
    for v in vectors:
        while v:
            b=v.bit_length()-1
            if b not in piv: piv[b]=v; break
            v^=piv[b]
    v=target
    while v:
        b=v.bit_length()-1
        if b not in piv: return len(piv),False
        v^=piv[b]
    return len(piv),True

def analyze(folder,data):
    rows=[json.loads(s) for s in (folder/'residuals.jsonl').read_text().splitlines()]
    c=np.array([r['correlations'] for r in rows],dtype=np.int64)
    assert len(rows) and np.all(c%8==0)
    # Independent literal reconstruction: no compressed native table or frame.expand.
    for r in rows[:8]:
        b=np.zeros((4,data['p']),dtype=np.int64)
        for j,orbit in enumerate(data['orbits']):
            a,neg=divmod(r['states'][j],2)
            for x,phase in orbit:
                coordinate=0 if a==0 else 1+(a-1+phase)%3
                b[coordinate,x]=1-2*neg
        got=[int(np.sum(b*np.roll(b,-s,axis=1))) for s in data['shifts']]
        assert got==r['correlations']
        assert int(np.sum(b.sum(axis=1)**2))==data['p']
    # Every compressed shift has 2m positions in these odd-multiplier charts.
    assert np.all(c.sum(axis=1)==0)
    words=[sum((int(v//8)%2)<<j for j,v in enumerate(row)) for row in c]
    rank,contains=rank_and_membership([w^words[0] for w in words[1:]],words[0])
    energies=np.sum(c*c,axis=1)
    return {'records':len(rows),'compressed_shifts':len(data['shifts']),
        'literal_replay_records':min(8,len(rows)),'all_correlations_divisible_by_8':True,
        'all_compressed_correlation_sums_zero':True,
        'all_zero_residual_records':int(np.sum(np.all(c==0,axis=1))),
        'nonzero_coordinate_histogram':dict(sorted(collections.Counter(map(int,np.count_nonzero(c,axis=1))).items())),
        'squared_residual_energy_min':int(energies.min()),'squared_residual_energy_median':float(np.median(energies)),
        'squared_residual_energy_max':int(energies.max()),
        'entry_gcd':math.gcd(*map(int,c.ravel())),
        'all_zero_modulus_record_counts':{str(q):int(np.sum(np.all(c%q==0,axis=1))) for q in [3,5,16,32]},
        'C_div_8_mod_2_sample_affine_dimension':rank,
        'zero_in_C_div_8_mod_2_sample_affine_hull':contains,
        'raw_sha256':hashlib.sha256((folder/'residuals.jsonl').read_bytes()).hexdigest(),
        'sampling_scope':'Sequential exact-DC survivors from a bounded seeded run; signs within an axis are dependent. Empirical diagnostics, not random independent source trials.'}

def run(output):
    output=output.resolve(); engine=output/'engine'
    control=output/'control'; control.mkdir(exist_ok=True)
    controls=frame.self_test(control,engine)
    write(output/'positive-controls.json',controls)
    cases=[('T631',frame.builtin_parity_map(),'search',[5,7,9]),
        ('T919',json.loads(Path('.local/source-campaigns/continuing-20261127-v1/frozen/config-0.json').read_text()),'search',[5,7,9]),
        ('T1453',json.loads(Path('.local/source-campaigns/continuing-20261127-v1/frozen/config-1.json').read_text()),'search',[6,8,10,12]),
        ('T1951',json.loads(Path('.local/source-campaigns/continuing-20261127-v1/frozen/config-3.json').read_text()),'search',None),
        ('T1453-headless',json.loads(Path('.local/source-campaigns/continuing-20261127-v1/frozen/config-4.json').read_text()),'headless',None)]
    report={}
    for k,(name,cfg,mode,heads) in enumerate(cases):
        folder=output/name
        if (folder/'summary.json').exists():
            report[name]=json.loads((folder/'summary.json').read_text());continue
        folder.mkdir(exist_ok=True)
        write(folder/'config.json',cfg)
        data=frame.chart(cfg['p'],cfg['m'],cfg['mu'])
        write(folder/'parity-validation.json',frame.validate_parity_map(data,cfg))
        frame.write_tables(folder/'table.bin',data,cfg['head_net'],cfg['tail_net'])
        frame.write_parity_map(folder/'columns.bin',cfg)
        command=[str(engine),mode,str(folder/'table.bin'),str(folder/'columns.bin'),str(folder/'native.json'),'60',str(20261128001200+k)]
        if mode=='headless': command+=['search']
        elif heads is not None: command+=['0',','.join(map(str,heads))]
        env=dict(os.environ,HADAMARD_RESIDUAL_LIMIT='512',HADAMARD_RESIDUAL_OUTPUT=str(folder/'residuals.jsonl'))
        write(folder/'invocation.json',{'command':command,'environment':{k:env[k] for k in ['HADAMARD_RESIDUAL_LIMIT','HADAMARD_RESIDUAL_OUTPUT']}})
        start=time.monotonic()
        proc=subprocess.run(command,env=env,capture_output=True,text=True,timeout=90)
        (folder/'native.stdout').write_text(proc.stdout);(folder/'native.stderr').write_text(proc.stderr)
        result=analyze(folder,data);result['diagnostic_seconds']=time.monotonic()-start
        result['native_returncode']=proc.returncode
        if result['records']==512:
            assert proc.returncode==1 and proc.stderr.strip()=='bounded residual diagnostic complete'
        else: assert proc.returncode==0
        write(folder/'summary.json',result);report[name]=result
        write(output/'residual-summary.json',report)
        print(name,json.dumps(result),flush=True)
    # Re-run planted successful 631 axis with diagnostics enabled. It must record zero.
    folder=output/'planted631';folder.mkdir(exist_ok=True)
    data=frame.chart(631,21,458)
    planted=json.loads(Path('artifacts/hadamard-7572/t631.json').read_text())['states']
    frame.write_tables(folder/'table.bin',data)
    frame.write_pool(folder/'pool.bin',data,[[s//2 for s in planted]])
    env=dict(os.environ,HADAMARD_RESIDUAL_LIMIT='1000000',HADAMARD_RESIDUAL_OUTPUT=str(folder/'residuals.jsonl'))
    proc=subprocess.run([str(engine),'lift',str(folder/'table.bin'),str(folder/'pool.bin'),str(folder/'native.json'),'0','1','1','1'],env=env,capture_output=True,text=True,check=True)
    result=analyze(folder,data)
    records=[json.loads(s) for s in (folder/'residuals.jsonl').read_text().splitlines()]
    assert any(r['states']==planted and not any(r['correlations']) for r in records)
    result['planted_exact_source_recovered']=True
    write(folder/'summary.json',result);report['planted631']=result
    write(output/'residual-summary.json',report)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
