"""Bounded exact search for q6 quotient frames; no lifted-core claim."""
import sys,time,json,itertools,hashlib,argparse
from pathlib import Path
import numpy as np
from rebuild_bordered_controls import DATA1388,signs_hex,geometry,gs
BASE=Path(__file__).resolve().parent
q=6;b=20;_,_,qd,qr=geometry((6,))
B=[]
for I in itertools.combinations(range(q),q//2):
 a=np.ones(q,dtype=np.int16);a[list(I)]=-1;B.append(a)
B=np.array(B)
W=np.array([np.concatenate(x) for x in itertools.product(*([B]*4))],dtype=np.int16)
W=W[W[:,0]==1].copy()
D0=np.array([signs_hex(s,24) for s in DATA1388['D'].split()],dtype=np.int16).T
parser=argparse.ArgumentParser();parser.add_argument('--trials',type=int,default=200);parser.add_argument('--profile',choices=['0','1','1388'],default='0');parser.add_argument('--mode',choices=['random','halfturn'],default='random');args=parser.parse_args()
if args.profile=='0': beta=np.array(json.loads(Path('/tmp/q6-2876-coarse.json').read_text())['solution_coset_rows'],dtype=np.int16)
elif args.profile=='1':beta=np.array([[1]*6,[1]*6,[1,1,1,5,1,1],[7,9,9,9,9,9]],dtype=np.int16)
else:beta=np.array([signs_hex(s,342).reshape(6,57).sum(axis=1) for s in DATA1388['a']],dtype=np.int16)
runid='q6-'+('1388-control' if args.profile=='1388' else '2876-profile'+args.profile)+'-'+args.mode

K=gs(beta,qd,qr).astype(np.int16)
P=np.kron(np.eye(4,dtype=np.int16),6*np.eye(6,dtype=np.int16)-np.ones((6,6),dtype=np.int16))
assert np.array_equal(K@K.T@P,20*P)
rng=np.random.default_rng(1192876)
start=time.monotonic();hist={};trials=args.trials

def clique20(E):
 m=len(E)
 if m<20:return None
 orth=(E@E.T==0)
 def dfs(chosen,possible):
  if len(chosen)==20:return chosen
  if len(possible)+len(chosen)<20:return None
  while len(possible)+len(chosen)>=20:
   i=possible[0];new=possible[1:];out=dfs(chosen+[i],new[orth[i,new]])
   if out is not None:return out
   possible=new
  return None
 return dfs([],np.arange(m,dtype=np.int64))

for trial in range(trials):
 if trial==0:perm=np.arange(24)
 elif args.mode=='random':perm=np.concatenate([6*f+rng.permutation(6) for f in range(4)])
 else:
  perm=[]
  for f in range(4):
   a=rng.permutation(3);swap=rng.integers(0,2,size=3);p=a+3*swap
   perm.extend(6*f+np.concatenate([p,(p+3)%6]))
  perm=np.array(perm)

 D=D0[perm]
 numer=W@(K.T@D)
 good=np.all(abs(numer)==24,axis=1);E=W[good]
 hist[str(len(E))]=hist.get(str(len(E)),0)+1
 if len(E)>=20:
  inds=clique20(E)
  if inds is not None:
   E=E[inds];C=-(E@K.T@D)//24
   assert np.array_equal(E@E.T,24*np.eye(20,dtype=np.int16))
   assert np.all(abs(C)==1) and np.array_equal(C@C.T,20*np.eye(20,dtype=np.int16))
   out=dict(schema='q6-2876-new-frame-exact-v1',beta=beta.tolist(),DQ=D.tolist(),EQ=E.tolist(),corner=C.tolist(),trials=trial+1,seed=1192876,coordinate_perm=perm.tolist(),candidate_E_histogram=hist,seconds=time.monotonic()-start,
    scope='Exact flat-corner and frame certificate for quotient profile only; no lifted core or H2876 claim.')
   (BASE/(runid+'-new-frame.json')).write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k not in ['DQ','EQ','corner']},indent=2));break
 if trial%25==0:print('progress',trial,hist,round(time.monotonic()-start,3),flush=True)
else:
 out=dict(trials=trials,seed=1192876,candidate_E_histogram=hist,seconds=time.monotonic()-start,scope='Bounded random coordinate permutations of knownq6Dframe only; negative does not exclude profile or otherframes.')
 (BASE/(runid+'-bounded-negative.json')).write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
