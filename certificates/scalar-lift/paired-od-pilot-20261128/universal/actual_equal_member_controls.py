from pathlib import Path
import json, hashlib
import numpy as np
P=Path(__file__).resolve().parent

def gram_proof(H):
 H=np.asarray(H,dtype=np.int8);n=H.shape[0]
 assert H.shape==(n,n) and np.all(abs(H)==1)
 packed=np.packbits(H>0,axis=1); pc=np.array([int(i).bit_count() for i in range(256)],dtype=np.uint8)
 checked=0
 for i in range(n):
  d=pc[np.bitwise_xor(packed[i+1:],packed[i])].sum(axis=1)
  assert np.all(d==n//2),(i,d.min(initial=n),d.max(initial=0))
  checked+=len(d)
 return dict(order=n,all_distinct_row_pairs_checked=checked,distance=n//2,full_integer_Gram_verified=True)

def endpoint(L,W,rows,cols):
 n=len(L);w=len(W[0]);F=np.zeros((n*w,n*w),dtype=np.int8)
 for k,M in enumerate(W,1): F+=np.kron(((abs(L)==k)*np.sign(L)).astype(np.int8),M)
 rp=[(r*w+i,s*w+i) for r,s in rows for i in range(w)]
 cp=[(c*w+j,d*w+j) for c,d in cols for j in range(w)]
 rr=np.array(rp);cc=np.array(cp)
 a=F[np.ix_(rr[:,0],cc[:,0])];b=F[np.ix_(rr[:,0],cc[:,1])]
 c=F[np.ix_(rr[:,1],cc[:,0])];d=F[np.ix_(rr[:,1],cc[:,1])]
 assert np.all(a*b*c*d==-1)
 det_sign=a*d
 defects=np.count_nonzero(det_sign!=det_sign[:,0,None]*det_sign[0,None,:]*det_sign[0,0])
 proof=gram_proof(F)
 proof.update(paired_blocks_checked=len(rp)*len(cp),all_paired_block_products_minus_one=True,determinant_sign_rank_one=(int(defects)==0),determinant_sign_rank_one_cycle_defects=int(defects),matrix_sha256=hashlib.sha256(F.tobytes()).hexdigest())
 return proof

S=np.ones((3,3),dtype=np.int64);B=2*np.eye(3,dtype=np.int64)-S
base3=[S,B,B,B]
wtpath=P/'wt23.txt'
if not wtpath.exists(): wtpath=Path('/tmp/paired-hadamard-primary/4792/evidence/wt23.txt')
lines=[s.strip() for s in wtpath.read_text().splitlines() if s and not s.startswith('#')]
assert len(lines)==46
m=np.array([[{'+':1,'-':-1,'0':0}[c] for c in s] for s in lines],dtype=np.int64)
S,R=m[:23],m[23:];I=np.eye(23,dtype=np.int64);base23=[S,S,I+R,R-I]
wtproof=[]
for name,W in [('WT3',base3),('primary-WT23',base23)]:
 w=len(W[0]);assert all(np.all(abs(M)==1) for M in W)
 assert np.array_equal(sum(M@M.T for M in W),4*w*np.eye(w,dtype=np.int64))
 assert all(np.array_equal(W[i]@W[j].T,W[j]@W[i].T) for i in range(4) for j in range(i))
 wtproof.append(dict(source=name,width=w,alphabet=[-1,1],summed_Gram_verified=True,pairwise_amicability_verified=True))
proof=[]
for n,merges in [(20,['12','14','23','34']),(36,['14','23'])]:
 L=np.load(P/f'OD{n}.npy')
 for merge in merges:
  data=json.loads((P/f'search{n}-merge{merge}.json').read_text());a,b=[int(x)-1 for x in merge]
  for name,base in [('WT3',base3),('primary-WT23',base23)]:
   rem=[k for k in range(4) if k not in (a,b)]
   W=[None]*4
   # These source slots are literally equal; every label assignment is explicit.
   eq=(1,2) if name=='WT3' else (0,1)
   rest=[k for k in range(4) if k not in eq]
   W[a],W[b]=base[eq[0]],base[eq[1]]
   for slot,src in zip(rem,rest):W[slot]=base[src]
   out=endpoint(L,W,data['row_pairs'],data['column_pairs'])
   out.update(template_order=n,variable_identification=f'x{a+1}=x{b+1}',input=name,input_width=len(W[0]),input_source_slot_for_template_variable=[next(k for k,M in enumerate(base) if M is z) for z in W],new_order_claimed=False)
   proof.append(out)
result=dict(scope='Explicit equal-member WT substitution into the six retained-seed conditional paired ODs; no new order claim.',WT_controls=wtproof,endpoint_controls=proof,new_order_claimed=False)
(P/'actual-equal-member-controls.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps([dict(order=x['order'],merge=x['variable_identification'],source=x['input'],det_rank1=x['determinant_sign_rank_one'],cycle_defects=x['determinant_sign_rank_one_cycle_defects']) for x in proof],indent=2))
