from pathlib import Path
import json,sys
import numpy as np
OUT=Path(__file__).resolve().parent;data=[dict(t=int(k),rows=v) for k,v in json.loads((OUT/'T-seeds.json').read_text()).items()]
in_idx=[[0,1,2,3],[1,0,3,2],[2,3,0,1],[3,2,1,0]];in_sign=[[1,1,1,1],[1,-1,1,-1],[1,-1,-1,1],[1,1,-1,-1]]
slots=[[(0,False,False,1),(1,False,True,1),(2,False,True,1),(3,False,True,1)],[(1,False,True,-1),(0,False,False,1),(3,True,True,-1),(2,True,True,1)],[(2,False,True,-1),(3,True,True,1),(0,False,False,1),(1,True,True,-1)],[(3,False,True,-1),(2,True,True,-1),(1,True,True,1),(0,False,False,1)]]
def sageOD(T):
 t=T.shape[1];n=4*t;L=np.zeros((n,n),dtype=np.int64)
 for r in range(n):
  for c in range(n):
   bi,i=divmod(r,t);bj,j=divmod(c,t);k,tr,rev,sign=slots[bi][bj]
   if rev:j=t-1-j
   if tr:i,j=j,i
   for v in range(4):
    a=sign*in_sign[v][k]*int(T[in_idx[v][k],(j-i)%t])
    if a:assert L[r,c]==0;L[r,c]=a*(v+1)
 assert np.all(L)
 return L
proof=[]
for t in [3,5,7,9,13]:
 T=np.array(next(x['rows'] for x in data if x['t']==t),dtype=np.int64)
 if t==3:T=np.array([[1,0,0],[0,1,0],[0,0,1],[0,0,0]])
 L=sageOD(T);E=[(abs(L)==k+1)*np.sign(L) for k in range(4)];I=t*np.eye(4*t,dtype=np.int64)
 for i in range(4):
  assert np.array_equal(E[i]@E[i].T,I)
  for j in range(i):assert np.all(E[i]@E[j].T+E[j]@E[i].T==0)
 path=OUT/f'OD{4*t}.txt';path.write_text(str(4*t)+'\n'+'\n'.join(' '.join(map(str,row)) for row in L)+'\n');np.save(OUT/f'OD{4*t}.npy',L)
 proof.append(dict(t=t,order=4*t,formal_OD_Gram_verified=True))
 if t==3:
  rows=[(0,4),(1,10),(2,7),(3,5),(6,8),(9,11)];cols=[(1,10),(3,2),(4,7),(6,9),(8,0),(11,5)]
  for rr in rows:
   for cc in cols:
    v=L[np.ix_(rr,cc)].ravel();assert np.prod(np.sign(v))==-1 and all(np.sum(abs(v)==k)%2==0 for k in range(1,5))
  proof[-1]['primary_pairing_verified']=True
(OUT/'template-Gram-controls.json').write_text(json.dumps(proof,indent=2)+'\n');print(proof)
