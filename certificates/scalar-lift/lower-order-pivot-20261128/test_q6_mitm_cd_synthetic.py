"""Complete tiny controls of expanded odd-PAF matching and hash collisions."""
from pathlib import Path
import itertools,json,random,struct,subprocess
import numpy as np
base=Path('/tmp/q6-mitm-CD-synthetic-controls');base.mkdir(exist_ok=True)
engine=Path('/tmp/lower-order-pivot-20261128/q6-mitm-cd')
target=np.array([46016,0,46016,46016,0]*4,dtype=np.int64);rng=random.Random(202611282876)
def randomkey():return np.array([rng.randrange(7000,11000) if i%5 not in[1,4] else rng.randrange(-500,501) for i in range(20)],dtype=np.int64)
a,b,c=randomkey(),randomkey(),randomkey();d=target-a-b-c
zero=(0,)*6;odd=(2,-4,6,8,0,12);opposite=tuple(-x for x in odd)
pools=[[(a,zero),(a,zero),(randomkey(),zero)],[(b,zero),(randomkey(),zero),(randomkey(),zero)],[(c,odd),(c,odd),(randomkey(),zero),(c,(9,)*6)],[(d,opposite),(d,opposite),(randomkey(),zero)]]
def allowed(e,f):return 46016-e>=0 and(46016-e)**2>=17*f*f
def pairallowed(a,b):
 k=a+b
 return all(allowed(int(k[i]),int(k[i+1])) and k[i+2]<=46016 and allowed(int(k[i+3]),int(k[i+4])) for i in range(0,20,5))
def check(name,pp,hbits,start=0,budget=10):
 folder=base/name;folder.mkdir(exist_ok=True);inputs=folder/'inputs';inputs.mkdir(exist_ok=True)
 for i,p in enumerate(pp):
  with (inputs/f'pool-{i}.bin').open('wb') as f:
   for j,(k,o) in enumerate(p):f.write(struct.pack('<Q20i'+('6h' if i>=2 else ''),100*i+j,*map(int,k),*(o if i>=2 else ())))
 expected=set()
 for indices in itertools.product(*[range(len(p)) for p in pp]):
  if indices[0]*len(pp[1])+indices[1]<start:continue
  x=[pp[i][j] for i,j in enumerate(indices)]
  if any(u+v for u,v in zip(x[2][1],x[3][1])):continue
  if pairallowed(x[2][0],x[3][0]) and np.array_equal(sum(k for k,o in x),target):expected.add(indices)
 out=folder/'output';subprocess.run([str(engine),str(inputs),str(out),str(budget),str(start),str(hbits)],check=True,capture_output=True,text=True)
 status=json.loads((out/'status.json').read_text());got={tuple(json.loads(s)['pool_indices']) for s in(out/'spectral-matches.jsonl').read_text().splitlines()}
 if budget>1:
  assert got==expected,(name,got,expected)
  assert status['exact_20_coordinate_matches']==len(expected)
  assert status['suffix_search_complete']
  assert status['finite_pool_search_complete']==(start==0)
 else:
  assert status['next_cursor']==start and not status['suffix_search_complete'] and not status['finite_pool_search_complete']
 assert status['conservative_memory_estimate_bytes']<=status['memory_budget_bytes']
 return dict(name=name,hash_bits=hbits,brute_force_matches=len(expected),native_matches=len(got),hash_coordinate_hits=status['hash_coordinate_hits'],native_status=status)
rows=[check('positive-fullhash',pools,64),check('positive-collisionhash',pools,1)]
empty=[[(k.copy(),o) for k,o in p] for p in pools]
for k,o in empty[3]:k[0]+=1
rows.append(check('negative-collisionhash',empty,1))
wrongodd=[[(k.copy(),o) for k,o in p] for p in pools];wrongodd[3]=[(k,(17,)*6) for k,o in wrongodd[3]]
rows.append(check('odd-mismatch-excluded',wrongodd,1))
rows.append(check('suffix-not-full-proof',pools,1,start=1))
rows.append(check('bounded-empty-prefix',pools,1,budget=1e-12))
assert rows[0]['native_matches']==rows[1]['native_matches']==8 and rows[2]['native_matches']==rows[3]['native_matches']==0
assert rows[1]['hash_coordinate_hits']>8
report=dict(all_tiny_full_comparisons_passed=True,controls=rows,scope='Synthetic finite coordinate/odd cancellation tests only; no literal core or matrix claim.')
Path('/tmp/q6-mitm-CD-synthetic-controls.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k!='controls'},indent=2))
