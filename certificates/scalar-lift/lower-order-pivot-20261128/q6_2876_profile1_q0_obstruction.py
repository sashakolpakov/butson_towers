"""Independent complete q-frequency0 spectral obstruction for expanded D."""
from pathlib import Path
import collections,hashlib,itertools,json,random,time
import numpy as np
weights=[1,8,8,3,24,24,3,24,24];choices=collections.defaultdict(list)
for bits in range(512):choices[sum((1-2*((bits>>i)&1))*w for i,w in enumerate(weights))].append(bits)
period7=[[(2,0),(6,0),(6,0)],[(2,0),(-1,1),(-1,-1)]]
period17=[[(2,0),(16,0),(16,0)],[(2,0),(-1,1),(-1,-1)]]
F={}
for p in sorted(set(choices[7]+choices[9])):
 table={}
 for b,c in [(0,1),(1,0),(1,1)]:
  coef=[0,0,0,0]
  for i in range(3):
   for j in range(3):
    sign=1-2*((p>>(3*i+j))&1);u,v=period7[b][i];s,t=period17[c][j]
    for k,x in enumerate([u*s,u*t,v*s,v*t]):coef[k]+=sign*x
  table[b,c]=tuple(coef)
 F[p]=table

def norm(z):
 A,B,C,D=z;return A*A+17*B*B+7*C*C+119*D*D,2*A*B+14*C*D
def allowed(E,F):return E<=46016 and(46016-E)**2>=17*F*F
started=time.monotonic();fails=collections.Counter();passed=[];aggregates=set();count=0;samples=[]
for ps in itertools.product(choices[7],*([choices[9]]*5)):
 count+=1;keys=[]
 for bc in [(0,1),(1,0),(1,1)]:
  z=tuple(sum(F[p][bc][i] for p in ps) for i in range(4));keys.append(norm(z))
 aggregates.add(tuple(keys))
 bad=next((i for i,k in enumerate(keys) if not allowed(*k)),None)
 if bad is None:passed.append(ps)
 else:fails[str([(0,1),(1,0),(1,1)][bad])]+=1
 if len(samples)<32 or count%1379==0:samples.append((ps,keys))
assert count==93312 and not passed
# Independent integer length119 PAF check of representative aggregates.
qr7={1,2,4};qr17={pow(2,i,17) for i in range(8)}
classes=[3*(0 if x%7==0 else 1 if x%7 in qr7 else 2)+(0 if x%17==0 else 1 if x%17 in qr17 else 2) for x in range(119)]
lookup={(x%7,x%17):x for x in range(119)}
for ps,expected in samples:
 row=np.array([sum(1-2*((p>>i)&1) for p in ps) for i in classes],dtype=np.int64)
 paf=[int(np.sum(row*np.roll(row,-s))) for s in range(119)]
 got=[]
 for b in [0,1]:
  g=[paf[lookup[0,v]]+(6 if b==0 else -1)*paf[lookup[1,v]] for v in [0,1,3]]
  if b==0:got.append((8*(2*g[0]-g[1]-g[2]),8*(g[1]-g[2])))
  else:got.extend([(16*(g[0]+8*g[1]+8*g[2]),0),(8*(2*g[0]-g[1]-g[2]),8*(g[1]-g[2]))])
 assert got==expected,(ps,got,expected)
out=dict(schema='q6-2876-profile1-expanded-D-q0-obstruction-v1',all_ordered_raw_words_checked=count,
 distinct_Qfrequency0_power_aggregates=len(aggregates),Qfrequency0_survivors=0,first_failed_Nfrequency_class_counts=dict(fails),
 independent_integer_length119_PAF_controls=len(samples),all_q0_aggregate_controls_match=True,
 seconds=time.monotonic()-started,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 scope='Complete D-block exclusion for fixed coset profile[7,9,9,9,9,9] under N=C3xC8 symmetry; no Q-reflection assumption. No other profiles or Hadamard orders excluded.')
Path('/tmp/q6-2876-profile1-expandedD-q0-proof.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
