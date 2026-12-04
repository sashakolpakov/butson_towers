from pathlib import Path
import sys,hashlib,json,time,signal
import numpy as np
from sympy import isprime,factorint
REPO=Path('/Users/sasha/butson_towers');sys.path.insert(0,str(REPO))
from experiments.scalar_lift.paired_od import PairedOD,PaleyPairedTransfer,turyn_rows
OUT=Path(__file__).resolve().parent;OUT.mkdir(exist_ok=True)
L=np.array([[1,2,3,4],[-2,1,-4,3],[-3,4,1,-2],[-4,-3,2,1]],dtype=np.int64);pairs=[[0,1],[2,3]]
start=time.process_time();completed=[]
class Budget(Exception):pass
def timeout(*args):raise Budget
signal.signal(signal.SIGPROF,timeout);signal.setitimer(signal.ITIMER_PROF,30)
def field(r):
 d=next(x for x in range(2,r)if pow(x,(r-1)//2,r)==r-1);primes=list(map(int,factorint(r*r-1)))
 def mul(a,b):return((a[0]*b[0]+d*a[1]*b[1])%r,(a[0]*b[1]+a[1]*b[0])%r)
 def power(g,n):
  a=(1,0)
  while n:
   if n&1:a=mul(a,g)
   g=mul(g,g);n//=2
  return a
 g=next((i,1)for i in [2,0,1]+list(range(3,r))if all(power((i,1),(r*r-1)//p)!=(1,0)for p in primes))
 return d,g
try:
 for q in [6871,11071,11491]:
  began=time.process_time();N=8*q;r=q-2;d,g=field(r);W,f=turyn_rows(r,g,d)
  F=PairedOD(L,W,pairs,pairs);fp=F.verify();T=PaleyPairedTransfer(F,q);tp=T.verify()
  np.savez_compressed(OUT/f'H{N}-classical.npz',template=L,WT_rows=W,row_pairs=F.row_pairs,column_pairs=F.column_pairs)
  with np.load(Path('/tmp/paired-more-orders-stage/evidence')/f'H{N}-compact.npz',allow_pickle=False)as data:newF=PairedOD(data['template'],data['WT_rows'],data['row_pairs'],data['column_pairs'])
  newT=PaleyPairedTransfer(newF,q)
  rng=np.random.default_rng(20261128);i=rng.integers(N,size=4096);j=rng.integers(N,size=4096)
  def normalized(M):return M.entries(i,j)*M.entries(i,0)*M.entries(0,j)*M.entries(0,0)
  old_values=normalized(T);new_values=normalized(newT);where=np.flatnonzero(old_values!=new_values)
  difference=None
  if len(where):
   k=int(where[0]);difference={'row':int(i[k]),'column':int(j[k]),'classical_normalized_entry':int(old_values[k]),'new_paired20_normalized_entry':int(new_values[k])}
  assert difference is not None
  # UniversalquaternionOD4 pairings haveconstantpositive determinant sign.
  assert all(np.sign(np.prod(L[np.ix_(rp,cp)][[0,1],[0,1]]))==1 for rp in pairs for cp in pairs)
  record={'schema':'explicit-classical-Turyn-WT-Seberry-Yamada-control-v1','order':N,'Paley_q':q,'classical_Turyn_parameter':r,'field_recipe':f,'WT_width':W.shape[1],'WT_rows_int8_sha256':hashlib.sha256(W.astype(np.int8).tobytes()).hexdigest(),'paired_input_verification':fp,'transfer_verification':tp,'source_url':'https://arxiv.org/html/2610.27175v2#S4.T4','recipe_scope':'Universal4-coefficient quaterniondesign+classicalTurynWT((q-1)/2), a quaternary-input case ofthe olderSeberry-Yamada/Miyamoto transfer.','compact_payload':f'H{N}-classical.npz','compact_payload_sha256':hashlib.sha256((OUT/f'H{N}-classical.npz').read_bytes()).hexdigest(),'literal_normalized_difference_witness':difference,'Hadamard_monomial_inequivalence_claimed':False,'matrix_identity_claimed':False,'dense_final_Gram_replayed':False,'cpu_seconds':time.process_time()-began}
  (OUT/f'H{N}-classical.json').write_text(json.dumps(record,indent=2)+'\n');completed.append(record);print({'known_classical_control':N,'cpu_seconds':record['cpu_seconds'],'normalized_difference':difference},flush=True)
  if time.process_time()-start>22:break
 status='finished'if len(completed)==3 else'bounded-budget-stop'
except Budget:status='bounded-budget-stop'
finally:
 signal.setitimer(signal.ITIMER_PROF,0)
 (OUT/'status.json').write_text(json.dumps({'phase':status,'complete_classical_controls':[r['order']for r in completed],'cpu_seconds':time.process_time()-start,'cpu_cap':30,'inequivalence_claimed':False},indent=2)+'\n')
 print((OUT/'status.json').read_text())
