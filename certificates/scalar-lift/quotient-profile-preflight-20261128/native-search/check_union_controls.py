"""Literal checks of retained union rows and synthetic native matching witnesses.
These diagnostics do not construct a Hadamard source or matrix.
"""
from pathlib import Path
from itertools import product
import argparse, ast, hashlib, json, time
import numpy as np
ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,default=Path(__file__).resolve().parent);ap.add_argument('--review-dir',type=Path);ap.add_argument('--output',type=Path);args=ap.parse_args()
root=args.root;review=args.review_dir or(root/'verification');start=time.monotonic()
def extract(path,names):
 tree=ast.parse(path.read_text());nodes=[n for n in tree.body if isinstance(n,(ast.ClassDef,ast.FunctionDef))and n.name in names]
 assert len(nodes)==len(names);exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),'exec'),globals())
extract(review/'check_fourier_keys.py',{'Field'})
PHASE=((2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1))
extract(review/'check_full_q_fourier.py',{'ring_mul','star_sign','norm','eight_transform','literal_check'})
selected={}
for folder in sorted(root.glob('union-H*-c*')):
 result=json.loads((folder/'result.json').read_text());p,r=result['p'],result['r']
 profile=[[int(v)for v in line.split()]for line in(folder/'input.txt').read_text().splitlines()]
 for line in(folder/'pool-samples.jsonl').read_text().splitlines():
  sample=json.loads(line);identity=(p,r,sample['origin'])
  if identity not in selected:selected[identity]=(sample,profile[sample['pool']])
reports=[]
for(p,r,mode),(sample,coarse)in selected.items():
 word=sample['word'];words=[(word>>(9*q))&511 for q in range(6)];F,R=Field(p),Field(r)
 row=np.array([[[1-2*((words[q]>>(3*F.classes[a]+R.classes[b]))&1)for b in range(r)]for a in range(p)]for q in range(6)],dtype=np.int64)
 assert list(row.sum(axis=(1,2)))==coarse
 hp=F.representatives[2]if mode in('P','B')else 1;hr=R.representatives[2]if mode in('S','B')else 1
 moved=row[np.ix_((-np.arange(6))%6,[F.mul(hp,a)for a in range(p)],[R.mul(hr,b)for b in range(r)])]
 assert np.array_equal(row,moved)
 record=literal_check(p,r,words);byfreq={(x['q_frequency'],x['p_nontrivial'],x['r_nontrivial']):x for x in record['expected_native']}
 packed=[]
 for q,b,c in product(range(4),range(2),range(2)):
  if not b and not c:continue
  own=byfreq[q,b,c]['norm_coefficients'];native=[0]*8
  for i,x in enumerate(own):native[((i&4)>>2)|(i&2)|((i&1)<<2)]=x
  active=(1 if b else 0)|(2 if c else 0)|(4 if q in(1,2)else 0)
  for j in range(8):
   ep=-1 if p%4==3 else 1;er=-1 if r%4==3 else 1
   star=(ep if j&1 else 1)*(er if j&2 else 1)*(-1 if j&4 else 1)
   if not(j&~active)and star==1:packed.append(native[j])
 assert packed==sample['key'],(p,r,mode)
 reports.append(dict(p=p,r=r,origin_mode=mode,word=word,literal_coarse_row_and_generator_checked=True,
  complete_native_PAF_key_matches_literal_correlations=True,literal_shifts_checked=record['literal_shifts_checked']))
fixtures=json.loads((root/'actual_join_fixtures.json').read_text());probe=json.loads((root/'actual-join-control'/'probe-results.json').read_text());perm=probe['join_pool_permutation']
expected_words=[row[0]['word']for row in fixtures['selected']];expected_modes=[row[0]['origin']for row in fixtures['selected']]
for hb in(1,64):
 positive=[json.loads(s)for s in(root/'actual-join-control'/f'positive-{hb}.jsonl').read_text().splitlines()]
 assert len(positive)==1
 observed=positive[0];words=[None]*4;modes=[None]*4
 for j,i in enumerate(perm):words[i]=observed['words'][j];modes[i]=observed['source_modes'][j]
 assert words==expected_words and modes==expected_modes
 assert not(root/'actual-join-control'/f'negative-{hb}.jsonl').read_text().strip()
report=dict(success=True,scope=__doc__.strip(),retained_union_row_controls=reports,
 total_literal_shifts_checked=sum(x['literal_shifts_checked']for x in reports),
 native_matcher_probe=probe,planted_actual_words_unpermuted_exactly=True,planted_modes_unpermuted_exactly=True,
 full_hash_and_one_bit_collision_positive_and_negative_controls_passed=True,
 source_sha256=hashlib.sha256((root/'search_union.cpp').read_bytes()).hexdigest(),
 checker_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),seconds=time.monotonic()-start)
output=args.output or(root/'union-literal-and-join-controls.json')
output.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items()if k not in('retained_union_row_controls','native_matcher_probe')},indent=2))
