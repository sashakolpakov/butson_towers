"""Independent raw-index/coarse replay for sampled pools, plus selected literal PAF keys."""
from pathlib import Path
from itertools import product
import argparse,ast,hashlib,json,time
import numpy as np
PHASE=((2,0),(1,1),(-1,1),(-2,0),(-1,-1),(1,-1))
def extract(path,names):
 tree=ast.parse(path.read_text());nodes=[n for n in tree.body if isinstance(n,(ast.ClassDef,ast.FunctionDef))and n.name in names];assert len(nodes)==len(names);exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),'exec'),globals())
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--workdir',type=Path,required=True);ap.add_argument('--input',type=Path,required=True);ap.add_argument('--review-dir',type=Path,required=True);ap.add_argument('--output',type=Path);ap.add_argument('--literal-per-pool',type=int,default=2);a=ap.parse_args();start=time.perf_counter()
 result=json.loads((a.workdir/'result.json').read_text());p,r=result['p'],result['r'];rows=[list(map(int,l.split()))for l in a.input.read_text().splitlines()];assert len(rows)==4 and all(len(row)==6 for row in rows)
 weights=[x*y for x in(1,(p-1)//2,(p-1)//2)for y in(1,(r-1)//2,(r-1)//2)];choice={}
 for word in range(512):choice.setdefault(sum(w*(1-2*((word>>j)&1))for j,w in enumerate(weights)),[]).append(word)
 saved=[json.loads(line)for line in(a.workdir/'sampled-pools.jsonl').read_text().splitlines()];seen=[set()for _ in range(4)];selected={}
 for record in saved:
  i=record['pool'];mode=record['mode'];index=record['raw_index'];assert index not in seen[i];seen[i].add(index);cursor=index;words=[]
  for q in range(6 if mode=='F'else 4):
   bucket=choice[rows[i][q]];words.append(bucket[cursor%len(bucket)]);cursor//=len(bucket)
  assert cursor==0
  if mode=='R':words.extend((words[2],words[1]))
  assert record['word']==sum(word<<(9*q)for q,word in enumerate(words))
  assert[sum(w*(1-2*((word>>j)&1))for j,w in enumerate(weights))for word in words]==rows[i]
  if len(selected.get(i,[]))<a.literal_per_pool:selected.setdefault(i,[]).append((record,words))
 assert[len(v)for v in seen]==result['pool_sizes']
 extract(a.review_dir/'check_fourier_keys.py',{'Field'});extract(a.review_dir/'check_full_q_fourier.py',{'ring_mul','star_sign','norm','eight_transform','literal_check'})
 reports=[]
 for i,entries in selected.items():
  for sample,words in entries:
   record=literal_check(p,r,words);byfreq={(x['q_frequency'],x['p_nontrivial'],x['r_nontrivial']):x for x in record['expected_native']};packed=[]
   for q,b,c in product(range(4),range(2),range(2)):
    if not b and not c:continue
    own=byfreq[q,b,c]['norm_coefficients'];native=[0]*8
    for j,x in enumerate(own):native[((j&4)>>2)|(j&2)|((j&1)<<2)]=x
    active=(1 if b else 0)|(2 if c else 0)|(4 if q in(1,2)else 0)
    for j in range(8):
     ep=-1 if p%4==3 else 1;er=-1 if r%4==3 else 1;star=(ep if j&1 else 1)*(er if j&2 else 1)*(-1 if j&4 else 1)
     if not(j&~active)and star==1:packed.append(native[j])
   assert packed==sample['key']
   reports.append(dict(pool=i,raw_index=sample['raw_index'],word=sample['word'],all_key_coordinates_match_literal_correlations=True,literal_shifts_checked=record['literal_shifts_checked']))
 report=dict(success=True,scope='All saved sampled row indices, packed words and coarse sums replayed; literal correlations and full exact keys checked only for the explicitly listed sample. No source or Hadamard existence claim.',p=p,r=r,saved_rows_replayed=len(saved),saved_rows_per_pool=[len(v)for v in seen],selected_literal_rows=reports,total_literal_shifts_checked=sum(v['literal_shifts_checked']for v in reports),sampled_pool_sha256=digest(a.workdir/'sampled-pools.jsonl'),input_sha256=digest(a.input),checker_sha256=digest(Path(__file__)),seconds=time.perf_counter()-start)
 output=a.output or a.workdir/'independent-sampled-row-replay.json';output.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
if __name__=='__main__':main()
