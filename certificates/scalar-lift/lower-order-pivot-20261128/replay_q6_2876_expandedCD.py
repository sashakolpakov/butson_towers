"""Independent literal integer PAF replay of packed100-byte expanded pools."""
from pathlib import Path
import hashlib,json,random,runpy
import numpy as np
ctx=runpy.run_path('/tmp/replay_q6_2876_expandedD.py');embed=ctx['embed'];rotate=ctx['rotate'];lookup=ctx['lookup714'];Q=ctx['qcoef'];full=(1<<714)-1
folder=Path('/tmp/q6-2876-profile0-expandedCD');dtype=np.dtype([('word','<u8'),('key','<i4',(20,)),('odd','<i2',(6,))]);assert dtype.itemsize==100
rng=random.Random(202611282876);results=[]
for role in [2,3]:
 path=folder/f'pool-{role}.bin';pool=np.fromfile(path,dtype=dtype);selected=sorted({0,len(pool)-1,*[rng.randrange(len(pool)) for _ in range(62)]})
 for i in selected:
  r=pool[i];word=int(r['word']);mask=0
  for q in range(6):mask|=embed[q][(word>>(9*q))&511]
  paf=[714-2*(mask^rotate(mask,s,714,full)).bit_count() for s in range(714)]
  odd=[paf[lookup[q,1,v]]-paf[lookup[q,3,v]] for q in [1,2] for v in [0,1,3]]
  assert r['odd'].tolist()==[-x for x in odd]
  key=[]
  for a in range(4):
   for b in range(2):
    g=[]
    for v in [0,1,3]:
     total=0
     for q in range(4):
      mean=(paf[lookup[q,1,v]]+paf[lookup[q,3,v]])//2
      assert (paf[lookup[q,1,v]]+paf[lookup[q,3,v]])%2==0
      total+=Q[a][q]*(paf[lookup[q,0,v]]+(6 if b==0 else -1)*mean)
     g.append(total)
    E=8*(2*g[0]-g[1]-g[2]);F=8*(g[1]-g[2])
    if b==0:key.extend([E,F])
    else:key.extend([16*(g[0]+8*g[1]+8*g[2]),E,F])
  assert key==r['key'].tolist()
  assert ctx['allowed'](key)
 results.append(dict(role=role,records=len(pool),literal_records_replayed=len(selected),all_cyclic_shifts_per_record=714,pool_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
out=dict(schema='q6-2876-expanded-CD-independent-literal-v1',all_checks_passed=True,cases=results,
 stored_odd_convention='PAF(Qshift,C7NQR,C17class)-PAF(Qshift,C7QR,C17class); Qshifts1,2 andC17classes0,QR,NQR',
 scope='Finite full-integer literal replay samples of averages and odd parts; no source or matrix claimed.')
(folder/'literal-replay.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
