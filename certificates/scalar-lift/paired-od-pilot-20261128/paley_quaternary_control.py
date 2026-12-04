"""Independent finite controls for the classical Paley quaternary gate.
Uses signed projective involution x -> -1/x, including infinity.
This certifies only the finite prime controls; the symbolic argument is
recorded in CONDITIONAL_PAIRING_PRIMARY_AUDIT.md.
"""
import json,hashlib
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
out=[]
for p in [3,7,11,19,43,59]:
 chi=np.array([0]+[1 if pow(x,(p-1)//2,p)==1 else -1 for x in range(1,p)],dtype=np.int64)
 C=np.zeros((p+1,p+1),dtype=np.int64);C[0,1:]=1;C[1:,0]=-1
 C[1:,1:]=chi[(np.arange(p)[None,:]-np.arange(p)[:,None])%p]
 assert np.array_equal(C.T,-C) and np.array_equal(C@C.T,p*np.eye(p+1,dtype=np.int64))
 # Index infinity as0 and fieldx asx+1; S e_i=sign_i e_g(i).
 g=np.array([1,0]+[(-pow(x,-1,p))%p+1 for x in range(1,p)],dtype=np.int64)
 signs=np.array([-1,1]+chi[1:].tolist(),dtype=np.int64)
 S=np.zeros_like(C);S[g,np.arange(p+1)]=signs
 assert np.array_equal(S@S,-np.eye(p+1,dtype=np.int64)) and np.array_equal(S@C,C@S)
 chosen=[];seen=set()
 for i in range(p+1):
  if i not in seen:chosen.append(i);seen.update([i,int(g[i])])
 d=len(chosen);I=np.eye(p+1,dtype=np.int64)
 P=np.column_stack([I[:,i]for i in chosen]+[S[:,i]for i in chosen]);H0=P.T@(I+C)@P
 A=H0[:d,:d];B=H0[d:,:d]
 assert np.array_equal(H0,np.block([[A,-B],[B,A]]))
 X=(A+B)//2;Y=(B-A)//2
 assert np.all(X*X+Y*Y==1)
 assert np.array_equal(X@X.T+Y@Y.T,d*np.eye(d,dtype=np.int64))
 assert np.array_equal(Y@X.T-X@Y.T,np.zeros((d,d),dtype=np.int64))
 out.append(dict(Paley_parameter=p,quaternary_order=d,all_entries_gaussian_units=True,full_Gaussian_integer_Gram_verified=True,signed_Mobius_commutation_verified=True,
 literal_real_imag_sha256=hashlib.sha256(np.stack([X,Y]).astype(np.int8).tobytes()).hexdigest()))
print(json.dumps(out,indent=2))
(ROOT/'paley-quaternary-positive-controls.json').write_text(json.dumps(dict(schema='Paley-quaternary-signed-Mobius-positive-controls-v1',controls=out,scope='Known classical construction controls; no new order or general theorem priority claim.'),indent=2)+'\n')
