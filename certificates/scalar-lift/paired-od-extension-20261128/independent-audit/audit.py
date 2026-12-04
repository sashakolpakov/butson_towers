from pathlib import Path
import hashlib,json,time,sys
import numpy as np
from sympy import isprime,factorint,divisors
ROOT=Path('/tmp/paired-more-orders-stage');OUT=Path(__file__).resolve().parent
REPO=Path('/Users/sasha/butson_towers');sys.path.insert(0,str(REPO))
from experiments.scalar_lift.paired_od import PairedOD,PaleyPairedTransfer,verify_transfer_algebra
start=time.process_time()
def gatebudget():assert time.process_time()-start<60,'independent audit CPU cap'
def pp(n):return n>1 and len(factorint(n))==1
def cgp(n):
 if n<1:return None
 fac=factorint(n)
 if set(fac)-{2,3,5,11,13}:return None
 A,b,c,d,e=[int(fac.get(p,0))for p in [2,3,5,11,13]]
 for u in range(min(A,c+e)+1):
  if b+c+d+e<=A+u+1:return dict(a=A-u,u=u,b=b,c=c,d=d,e=e)
 return None
def spence(w):
 hits=[]
 for p in set([2*w-1]+list(map(int,divisors(w)))):
  if p<3 or p%4!=1 or not pp(p):continue
  base=(p+1)//2;k=0
  while base<=w:
   if base==w:hits.append({'p':p,'k':k})
   base*=p;k+=1
 return hits
literal=set();equal=set()
for fn in ['williamson_inputs.json','near_williamson_inputs.json']:
 for x in json.loads((REPO/'experiments/scalar_lift'/fn).read_text())['entries']:
  w=x.get('order',x.get('width'));literal.add(w);rows=x['first_rows_pm']
  if any(rows[i]==rows[j]or rows[i]==rows[j].translate(str.maketrans('+-','-+')) for i in range(4)for j in range(i)):equal.add(w)
BG=sorted({2**a*10**b*26**c for a in range(14)for b in range(5)for c in range(4)if 2**a*10**b*26**c<=12500});B=set(BG)
pre=json.loads((OUT/'audited-cohort.json').read_text());cohort=[r for r in pre['cohort']if r['state']=='candidate after sufficient gates'];checks=[]
release_odd=[167,179,223,283,311,347,359,419,443,479,487,491]
for row in cohort:
 N,q,r,w=[row[k]for k in ['order','q','r','w']]
 assert isprime(q)and isprime(r)and r%4==1 and q==5*r+6 and N==8*q and w==(r+1)//2
 hits=[]
 if pp(N-1):hits.append('PaleyI')
 if pp(N//2-1):hits.append('PaleyI-doubling-or-PaleyII')
 if pp(q-2):hits.append('TurynWT-plus-Miyamoto')
 if pp(2*q-3):hits.append('PaleyQH-plus-Miyamoto')
 cg=[(x,q-x)for x in [1,3,5,11,13]if cgp(q-x)]
 assert not cg
 dg=[(d,a,q-d*a)for d in [7,9,15,19]for a in BG if q-d*a in B]
 assert not dg
 wt12=(q-1)//6 if(q-1)%6==0 else None
 wt52=(q-1)//26 if(q-1)%26==0 else None
 known12=bool(wt12 in literal or(wt12 is not None and spence(wt12)))
 known52=bool(wt52 in equal or(wt52 is not None and pp(2*wt52-1)and(2*wt52-1)%4==1))
 print('GATE',N,'hits',hits,'12',wt12,spence(wt12)if wt12 else[],known12,'52',wt52,known52,flush=True)
 if known12:hits.append('Kline12-with-actual-knownWT')
 if known52:hits.append('Kline52-with-actual-knownEqualWT')
 # Every q is a new prime odd part relative to the12 released witnesses.
 assert q not in release_odd
 # Published conference-power family4(2n^s+1),s>=2 cannot hit4q:
 # (q-1)/2=5w has5-adic valuation1 in this candidate cohort.
 f=factorint((q-1)//2);assert int(f.get(5,0))==1
 checks.append({'order':N,'r':r,'w':w,'Paley_q':q,'prior_positive_gate_hits':hits,'Kline12_required_WT':wt12,'Kline12_actual_available_input_found':known12,'Kline52_required_equal_WT':wt52,'Kline52_actual_available_input_found':known52,'all_primepower_Spence_WT_parameters_checked':True,'CGP_sufficient_family_hit':False,'dihedral_Golay_7_9_15_19_hit':False,'Alpoge_release_product_hit':False,'conference_power_exponent_at_least2_excluded_by_v5':1})

def independent_rows(rec):
 f=rec['field_recipe'];p=f['q'];d=f['quadratic_field_nonsquare'];g=tuple(f['primitive_generator']);w=(p+1)//2;degree=p*p-1
 assert isprime(p)and p%4==1 and pow(d,(p-1)//2,p)==p-1
 def mult(x,y):return((x[0]*y[0]+d*x[1]*y[1])%p,(x[0]*y[1]+x[1]*y[0])%p)
 def power(x,k):
  value=(1,0)
  while k:
   if k&1:value=mult(value,x)
   x=mult(x,x);k//=2
  return value
 assert power(g,degree)==(1,0)
 assert all(power(g,degree//int(prime))!=(1,0)for prime in factorint(degree))
 denominator=power(g,w);assert denominator[0]==0 and denominator[1]
 inverse=pow(denominator[1],-1,p);z=(1,0);b=[]
 for j in range(p+1):
  value=(-2*z[1]*inverse)%p;leg=pow(value,(p-1)//2,p)if value else 0
  b.append(-1 if leg==p-1 else leg);z=mult(z,g)
 rr=np.array([(-1)**j*b[2*j]for j in range(w)],dtype=np.int64)
 odd=np.array([(-1)**j*b[2*j+1]for j in range(w)],dtype=np.int64)
 s=odd[(np.arange(w)+(w-1)//2)%w];e=np.zeros(w,dtype=np.int64);e[0]=1
 return np.array([s,s,rr+e,rr-e])

witnesses=[]
for N in (26168,91288,91928):
 gatebudget();rec=json.loads((ROOT/'evidence'/f'H{N}-compact.json').read_text());p=ROOT/'evidence'/rec['compact_payload']
 assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['compact_payload_sha256']
 with np.load(p,allow_pickle=False)as data:
  L=data['template'].astype(np.int64);W=data['WT_rows'].astype(np.int64);rp=data['row_pairs'];cp=data['column_pairs']
 assert np.array_equal(W,independent_rows(rec))
 d=len(L);w=W.shape[1];q=N//8
 assert d==20 and W.shape==(4,w)and d*w==2*(q-1)and np.all(abs(W)==1)
 assert sorted(rp.ravel().tolist())==list(range(d))==sorted(cp.ravel().tolist())
 assert np.array_equal(W[:,(-np.arange(w))%w],W)and np.array_equal(W[0],W[1])
 corr=np.array([[[sum(W[a]*W[b,(np.arange(w)+s)%w])for s in range(w)]for b in range(4)]for a in range(4)],dtype=np.int64)
 assert np.array_equal(sum(corr[a,a]for a in range(4)),np.r_[4*w,np.zeros(w-1,dtype=np.int64)])
 assert np.array_equal(corr,corr.swapaxes(0,1))
 E=[(abs(L)==i)*np.sign(L)for i in range(1,5)]
 for i in range(4):
  assert np.array_equal(E[i]@E[i].T,5*np.eye(d,dtype=np.int64))
  for j in range(i):assert np.all(E[i]@E[j].T+E[j]@E[i].T==0)
 for a in range(d):
  for b in range(d):
   gram=sum(np.sign(L[a,c]*L[b,c])*corr[abs(L[a,c])-1,abs(L[b,c])-1]for c in range(d))
   want=np.zeros(w,dtype=np.int64)
   if a==b:want[0]=d*w
   assert np.array_equal(gram,want)
 classes=[next(i for i in range(4)if np.array_equal(W[j],W[i]))for j in range(4)]
 for rows in rp:
  for cols in cp:
   block=L[np.ix_(rows,cols)].ravel();assert np.prod(np.sign(block))==-1
   assert all(sum(classes[abs(x)-1]==c for x in block)%2==0 for c in set(classes))
 gatebudget()
 chi=np.array([0]+[1 if pow(x,(q-1)//2,q)==1 else-1 for x in range(1,q)],dtype=np.int64)
 for s in range(q):assert int(chi@chi[(np.arange(q)+s)%q])==(q-1 if s==0 else-1)
 qr=np.flatnonzero(chi==1);nqr=np.flatnonzero(chi==-1)
 for a in range(1,q):
  u=int(sum(chi[(qr-a)%q]));v=int(sum(chi[(nqr-a)%q]));assert[u,v]==([0,1]if chi[a]==1 else[-1,0])
 F=PairedOD(L,W,rp,cp);T=PaleyPairedTransfer(F,q);verify_transfer_algebra(q)
 rng=np.random.default_rng(1093);coords=np.r_[np.arange(8),8+np.arange(8)*(2*T.n),np.array([T.order-1])];grid=T.entries(coords[:,None],coords[None,:]);ri=rng.integers(T.order,size=10000);ci=rng.integers(T.order,size=10000);vals=T.entries(ri,ci)
 assert hashlib.sha256(grid.astype(np.int8).tobytes()+vals.astype(np.int8).tobytes()).hexdigest()==rec['entry_replay_sha256']
 assert rec['paired_input_verification']['all_block_circulant_Gram_coefficients_checked']==d*d*w
 witnesses.append({'order':N,'independent_literal_WT_match':True,'WT_summed_Gram_coefficients':w,'WT_amicability_coefficients':6*w,'all_input_Gram_coefficients':d*d*w,'outer_symbolic_paired_blocks':100,'all_Paley_Gram_coefficients':q,'all_Paley_halfrow_sums':q-1,'entry_hash_matched':True,'dense_final_Gram_replayed':False})
 gatebudget()
result={'schema':'independent-paired20-extension-audit-v1','audited_cohort_sha256':hashlib.sha256((OUT/'audited-cohort.json').read_bytes()).hexdigest(),'candidate_count':len(checks),'candidate_gate_audit':checks,'witnesses_independently_replayed':witnesses,'fixed_transfer_backend_sha256':hashlib.sha256((REPO/'experiments/scalar_lift/paired_od.py').read_bytes()).hexdigest(),'fixed_transfer_algebra_scope':'Uses independently reviewed generic proof from prior pilot; new exact finite assumptions verified separately above.','cpu_seconds':time.process_time()-start,'budget_cpu_seconds':60,'prior_claim_found_in_checked_sources':any(r['prior_positive_gate_hits'] for r in checks),'prior_positive_constructions_found':[{'order':r['order'],'q':r['Paley_q'],'WT_width':(r['Paley_q']-1)//2,'Turyn_prime':r['Paley_q']-2,'construction':'Seberry-Yamada H8q with classical Turyn WT((q-1)/2)','source_url':'https://arxiv.org/html/2610.27175v2#S4.T4'} for r in checks if r['prior_positive_gate_hits']],'priority_status_convention':"new to the best of the author's knowledge after dated checks; not absolute priority"}
(OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'gate_candidates':len(checks),'independent_witnesses':witnesses,'CPU_seconds':result['cpu_seconds']},indent=2))
