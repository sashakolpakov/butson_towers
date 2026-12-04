"""Tiny full brute-force controls, including deliberate one-bit hash collisions."""
from pathlib import Path
import itertools,json,random,struct,subprocess
import numpy as np
base=Path('/tmp/q6-mitm-synthetic-controls');base.mkdir(exist_ok=True)
engine=Path('/tmp/lower-order-pivot-20261128/q6-mitm')
if not engine.exists():
 engine=base/'engine';subprocess.run(['c++','-O3','-std=c++17','/tmp/lower-order-pivot-20261128/q6_mitm.cpp','-o',str(engine)],check=True)
target=np.array([46016,0,46016,46016,0]*4,dtype=np.int64)
rng=random.Random(202611282876)
def randomkey():return np.array([rng.randrange(7000,11000) if i%5 not in[1,4] else rng.randrange(-500,501) for i in range(20)],dtype=np.int64)
a,b,c=randomkey(),randomkey(),randomkey();d=target-a-b-c
pools=[[a,a,randomkey()],[b,randomkey(),randomkey()],[c,c,randomkey()],[d,d,randomkey()]]

def allowed(e,f):return 46016-e>=0 and(46016-e)**2>=17*f*f
def pairallowed(a,b):
 k=a+b
 return all(allowed(int(k[i]),int(k[i+1])) and k[i+2]<=46016 and allowed(int(k[i+3]),int(k[i+4])) for i in range(0,20,5))

def check(name,pools,hbits):
 folder=base/name;folder.mkdir(exist_ok=True);inputs=folder/'inputs';inputs.mkdir(exist_ok=True)
 for i,p in enumerate(pools):
  with (inputs/f'pool-{i}.bin').open('wb') as f:
   for j,k in enumerate(p):f.write(struct.pack('<Q20i',100*i+j,*map(int,k)))
 expected=set()
 for idx in itertools.product(*[range(len(p)) for p in pools]):
  x=[pools[i][j] for i,j in enumerate(idx)]
  if pairallowed(x[2],x[3]) and np.array_equal(sum(x),target):expected.add(idx)
 out=folder/'output'
 subprocess.run([str(engine),str(inputs),str(out),'10','0',str(hbits)],check=True,capture_output=True,text=True)
 status=json.loads((out/'status.json').read_text());got={tuple(json.loads(s)['pool_indices']) for s in(out/'spectral-matches.jsonl').read_text().splitlines()}
 assert got==expected,(name,got,expected)
 assert status['exact_20_coordinate_matches']==len(expected) and status['finite_pool_search_complete']
 return dict(name=name,hash_bits=hbits,brute_force_matches=len(expected),native_matches=len(got),hash_coordinate_hits=status['hash_coordinate_hits'])
rows=[check('positive-fullhash',pools,64),check('positive-collisionhash',pools,1)]
empty=[[k.copy() for k in p] for p in pools]
for k in empty[3]:k[0]+=1
rows.append(check('negative-collisionhash',empty,1))
assert rows[0]['native_matches']==rows[1]['native_matches']==8 and rows[2]['native_matches']==0
assert rows[1]['hash_coordinate_hits']>8
out=dict(all_tiny_full_comparisons_passed=True,controls=rows,scope='Synthetic exact-coordinate matching only; no literal core or matrix claim.')
Path('/tmp/q6-mitm-synthetic-controls.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
