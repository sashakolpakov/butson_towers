"""Rebuild and check a restricted C6/2876 lifting pilot in a fresh directory.

Needs a C++17 compiler and NumPy in the running Python environment.
This is a finite source-cell check, not Hadamard nonexistence or existence.
"""
from pathlib import Path
import argparse,hashlib,json,shutil,struct,subprocess,sys,time

def require(ok,message):
    if not ok:raise ValueError(message)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--workdir',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=30);p.add_argument('--compiler',default='c++');a=p.parse_args()
    require(not a.workdir.exists(),'Use a fresh work directory')
    require(a.seconds>0,'A positive matching budget is required')
    work=a.workdir.resolve();work.mkdir(parents=True);here=Path(__file__).resolve().parent
    start=time.perf_counter();commands=[]
    def run(argv):
        commands.append(list(map(str,argv)))
        subprocess.run(argv,check=True)
    for source,name in [('q6_2876_preflight.cpp','baseline'),('asymmetric_coarse_preflight.cpp','asymmetric'),('q6_mitm.cpp','match')]:
        run([a.compiler,'-O2','-std=c++17',str(here/source),'-o',str(work/name)])
    run([str(work/'baseline'),str(work/'baseline-pools')])
    baseline=json.loads((work/'baseline-pools/preflight.json').read_text())
    require([x['single_block_PSD_passed']for x in baseline['profiles']]==[26984,22824,780,368],'Baseline pool reconstruction changed')
    for i in range(2):run([str(work/'asymmetric'),str(i),str(work/f'orientation-{i+1}')])
    run([sys.executable,str(here/'replay_asymmetric_coarse.py'),'--workdir',str(work)])
    replay=json.loads((work/'asymmetric-literal-replay.json').read_text())
    require(replay['all_complete_independent_checks_passed'],'Independent literal replay failed')
    entry=struct.Struct('<Q20i');keys=[]
    for i in (1,2):
        blob=(work/f'orientation-{i}/pool-3.bin').read_bytes()
        require(len(blob)%entry.size==0,'Malformed pool')
        keys.append(sorted(tuple(v[1:])for v in entry.iter_unpack(blob)))
    require(keys[0]==keys[1],'The two orientation spectral pools differ')
    inputs=work/'matching-input';inputs.mkdir()
    for i in range(3):(inputs/f'pool-{i}.bin').symlink_to(work/f'baseline-pools/pool-{i}.bin')
    (inputs/'pool-3.bin').symlink_to(work/'orientation-1/pool-3.bin')
    run([str(work/'match'),str(inputs),str(work/'matching'),str(a.seconds),'0'])
    match=json.loads((work/'matching/status.json').read_text())
    record=dict(schema='nonreflective-C6-coarse-cell-pilot-v1',
        scope='Retained C7/C17 multiplier action; three original reflection-invariant row pools and one unrestricted-Q row with the newly admitted nonreflective coarse profile. Other reflection assignments, two-or-more released fine rows, other multipliers and all other construction models are outside this check.',
        source_class_only=True,new_matrix_claimed=False,whole_Hadamard_order_exhausted=False,
        single_row_independent_replay=replay,orientation_spectral_multisets_identical=True,
        matching=match,restricted_cell_exhausted=match['finite_pool_search_complete'],
        full_border_for_new_profile_established=False,
        source_hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest()for p in here.iterdir()if p.suffix in ('.cpp','.py')},
        seconds=time.perf_counter()-start)
    (work/'result.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps({'restricted_cell_exhausted':record['restricted_cell_exhausted'],'matches':match['exact_20_coordinate_matches'],'seconds':record['seconds']}))
if __name__=='__main__':main()
