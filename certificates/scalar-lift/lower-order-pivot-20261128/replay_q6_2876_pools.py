"""Independent literal integer PAF replay of exact quadratic-spectrum pool keys."""
from pathlib import Path
import hashlib,json,random
import numpy as np
out=Path('/tmp/q6-2876-preflight');n=714;full=(1<<n)-1
qmap=[0,1,2,3,2,1];r7={1,2,4};r17={pow(2,i,17) for i in range(8)}
lookup={(x%6,x%7,x%17):x for x in range(n)}
Q=[[1,2,2,1],[1,1,-1,-1],[1,-1,-1,1],[1,-2,2,-1]]
dtype=np.dtype([('word','<u8'),('key','<i4',(20,))]);assert dtype.itemsize==88

def literal(word):
 mask=0
 for x in range(n):
  q,u,v=x%6,x%7,x%17;i=0 if not u else 1 if u in r7 else 2;j=0 if not v else 1 if v in r17 else 2
  bit=(word>>(9*qmap[q]+3*i+j))&1;mask|=bit<<x
 paf=[n-2*(mask^(((mask<<s)&full)|(mask>>(n-s)))).bit_count() for s in range(n)]
 key=[]
 for a in range(4):
  for b in range(2):
   g=[]
   for v in [0,1,3]:
    value=0
    for q in range(4):
     value+=Q[a][q]*(paf[lookup[q,0,v]]+(6 if b==0 else -1)*paf[lookup[q,1,v]])
    g.append(value)
   if b==0:
    E=8*(2*g[0]-g[1]-g[2]);F=8*(g[1]-g[2]);key.extend([E,F])
   else:
    key.append(16*(g[0]+8*g[1]+8*g[2]));key.extend([8*(2*g[0]-g[1]-g[2]),8*(g[1]-g[2])])
 assert len(key)==20
 for a in range(4):
  k=5*a
  for E,F in [key[k:k+2],(key[k+2],0),key[k+3:k+5]]:
   assert E<=46016 and(46016-E)**2>=17*F**2
 return key,paf
r=random.Random(20261128);checks=[]
for f in range(4):
 path=out/f'pool-{f}.bin';pool=np.fromfile(path,dtype=dtype)
 selected=sorted({0,len(pool)-1,*[r.randrange(len(pool)) for _ in range(30)]})
 for i in selected:
  key,paf=literal(int(pool[i]['word']))
  assert key==pool[i]['key'].tolist(),(f,i,key,pool[i]['key'].tolist())
 checks.append(dict(pool=f,pool_records=len(pool),literal_records_checked=len(selected),all_cyclic_shifts_per_record=n,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
print(json.dumps(dict(all_literal_integer_PAF_keys_match=True,checks=checks),indent=2))
Path('/tmp/q6-2876-literal-replay.json').write_text(json.dumps(dict(all_literal_integer_PAF_keys_match=True,checks=checks),indent=2)+'\n')
