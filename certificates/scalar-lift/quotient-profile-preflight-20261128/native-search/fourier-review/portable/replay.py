"""Replay the archived row-level Q6 diagnostics in a fresh work directory."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def require(ok,message):
    if not ok:raise ValueError(message)

def stable(value):
    if isinstance(value,dict):return {k:stable(v)for k,v in value.items()if k!='seconds'}
    if isinstance(value,list):return [stable(v)for v in value]
    return value

def stable_sha(value):
    return hashlib.sha256(json.dumps(stable(value),sort_keys=True,separators=(',',':')).encode()).hexdigest()

def run(command,workdir,stdin=None):
    result=subprocess.run(command,cwd=workdir,input=stdin,text=True,capture_output=True,check=True)
    return result.stdout

def native_index(values):
    # Independent Python helpers use basis bits(w,v,u); native uses(u,v,w).
    out=[0]*8
    for i,v in enumerate(values):out[((i&1)<<2)|(i&2)|((i&4)>>2)]=v
    return out

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workdir',type=Path,required=True,help='fresh or empty output directory')
    parser.add_argument('--engine',type=Path,default=HERE/'../../search_full.cpp',help='archived full-Q engine source')
    parser.add_argument('--twisted-engine',type=Path,default=HERE/'../search_twisted_reviewed.cpp',help='frozen source containing twist_word')
    parser.add_argument('--cxx',default='c++',help='C++17 compiler executable')
    args=parser.parse_args()
    start=perf_counter();workdir=args.workdir.resolve()
    workdir.mkdir(parents=True,exist_ok=True)
    require(not any(workdir.iterdir()),'--workdir must be fresh or empty')
    provenance=json.loads((HERE/'PROVENANCE.json').read_text())
    engine=args.engine.resolve();twisted=args.twisted_engine.resolve()
    for kind,path in (('full',engine),('twisted',twisted)):
        require(path.is_file(),'Missing '+kind+' engine source: '+str(path))
        require(sha(path)==provenance['engine_bindings'][kind]['sha256'],kind+' engine differs from reviewed source')
    manifest_path=HERE/'MANIFEST.json'
    if manifest_path.exists():
        manifest=json.loads(manifest_path.read_text())
        for f in manifest['files']:
            require(sha(HERE/f['path'])==f['sha256'],'Portable source changed: '+f['path'])
    original_source_hashes={p.name:sha(p)for p in HERE.iterdir()if p.is_file()}
    # Guarded imports must produce no reports or console output.
    imports="import sys;sys.path.insert(0,"+repr(str(HERE))+");import check_fourier_keys,check_full_q_fourier,check_twisted_rows,finitefield_helpers"
    require(run([sys.executable,'-B','-c',imports],workdir)=='','Import produced output')
    require(not any(workdir.iterdir()),'Import wrote files in the work directory')
    reports={}
    for checker,name in (('check_fourier_keys.py','literal-symbolic-check.json'),
                         ('check_full_q_fourier.py','full-q-literal-symbolic-check.json'),
                         ('check_twisted_rows.py','twisted-literal-check.json')):
        stdout=run([sys.executable,'-B',str(HERE/checker),'--workdir',str(workdir)],workdir)
        (workdir/(checker+'.stdout')).write_text(stdout)
        reports[name]=json.loads((workdir/name).read_text())
        require(reports[name]['success'],'Diagnostic checker failed: '+checker)
    ref=reports['literal-symbolic-check.json'];full=reports['full-q-literal-symbolic-check.json'];twist=reports['twisted-literal-check.json']
    require((ref['literal_rows'],ref['literal_shifts_checked'],ref['formal_frequency_cases_checked'])==(10,10092,160),'Reflected diagnostic scope changed')
    require((full['literal_rows'],full['literal_shifts_checked'],full['formal_frequency_cases_checked'])==(12,10272,288),'Full-Q diagnostic scope changed')
    require((twist['literal_rows'],twist['literal_points_checked'],twist['all512_mask_projected_energy_checks'])==(15,15138,7680),'Twisted diagnostic scope changed')
    require(twist['fixed_mask_counts']=={'P':64,'S':64,'B':32},'Twist fixed-mask counts changed')

    probe=workdir/'native_full_probe'
    compile_command=[args.cxx,'-O2','-std=c++17','-DQ6_FULL_ENGINE='+json.dumps(str(engine)),str(HERE/'native_full_probe.cpp'),'-o',str(probe)]
    run(compile_command,workdir)
    source_input=''.join(' '.join(map(str,[r['p'],r['r'],*r['words']]))+'\n'for r in full['records'])
    (workdir/'native_full_input.txt').write_text(source_input)
    native_output=run([str(probe)],workdir,source_input)
    (workdir/'native_full_output.txt').write_text(native_output)
    expected=[(r,c)for r in full['records']for c in r['expected_native']]
    lines=native_output.splitlines();require(len(lines)==len(expected)==288,'Native frequency count changed')
    for line,(r,e)in zip(lines,expected):
        values=list(map(int,line.split()))
        require(values[:5]==[r['p'],r['r'],e['q_frequency'],e['p_nontrivial'],e['r_nontrivial']],'Native frequency label mismatch')
        require(values[5:13]==native_index(e['eight_transform']),'Native transform coefficient mismatch')
        require(values[13:21]==native_index(e['norm_coefficients']),'Native norm coefficient mismatch')

    probe=workdir/'native_twist_probe'
    run([args.cxx,'-O2','-std=c++17','-DQ6_TWIST_ENGINE='+json.dumps(str(twisted)),str(HERE/'native_twist_probe.cpp'),'-o',str(probe)],workdir)
    native_output=run([str(probe)],workdir)
    (workdir/'native_twist_output.txt').write_text(native_output)
    lines=native_output.splitlines();require(len(lines)==1536,'Native twist count changed')
    from check_twisted_rows import twist as twist_word
    for line in lines:
        mode,a,b=line.split()
        require(int(b)==twist_word(int(a),mode),'Native twist permutation mismatch')

    require({p.name:sha(p)for p in HERE.iterdir()if p.is_file()}==original_source_hashes,'Portable sources changed during replay')
    for kind,path in (('full',engine),('twisted',twisted)):
        require(sha(path)==provenance['engine_bindings'][kind]['sha256'],'Engine source changed during replay')
    receipt=dict(schema='portable-exact-Q6-row-diagnostic-replay-v1',success=True,
        scope='Exact diagnostic row spectra and coupled-action checks only. No source search, binary core, border, Hadamard matrix/order existence or Lean kernel check.',
        engine_sha256=sha(engine),twisted_engine_sha256=sha(twisted),
        import_side_effect_check_passed=True,source_files_unchanged=True,
        diagnostic_rows=37,literal_PAF_shifts=35502,largest_literal_group_order=1782,
        native_frequency_cases=288,native_twist_mask_cases=1536,
        projected_energy_mask_cases=7680,
        reports=[dict(path=name,sha256=sha(workdir/name),mathematical_payload_sha256_ignoring_timing=stable_sha(value))for name,value in reports.items()],
        portable_source_files=[dict(path=name,sha256=digest)for name,digest in sorted(original_source_hashes.items())],
        python=sys.version,seconds=perf_counter()-start)
    (workdir/'replay-receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({k:receipt[k]for k in ('success','diagnostic_rows','literal_PAF_shifts','native_frequency_cases','native_twist_mask_cases','source_files_unchanged')}))

if __name__=='__main__':
    try:main()
    except (ValueError,OSError,subprocess.CalledProcessError)as error:
        print(str(error),file=sys.stderr)
        raise SystemExit(1)
