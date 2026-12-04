"""Independent implementation of Kline's paired-block transfer, Paley case.

Input F must have consecutive row/column pairs, every2x2block product-1,
and FF^T=2(q-1)I. The returned sign matrix hasorder8q. GeneralFGram
verification is external; positive-control replay below checksallrowpairs.
"""
from pathlib import Path
import argparse,gzip,hashlib,json,time,signal
import numpy as np

def transfer(F,q):
    assert q%4==3 and all(q%d for d in range(2,int(q**.5)+1))
    k=q-1;n=k//2;L=4*k
    assert F.shape==(2*k,2*k) and np.all(abs(F)==1)
    assert np.all(np.prod(F.reshape(k,2,k,2).astype(np.int16),axis=(1,3))==-1)
    H2=np.array([[1,1],[1,-1]],dtype=np.int8)
    chi=np.full(q,-1,dtype=np.int8);chi[0]=0
    for x in range(1,q):chi[x*x%q]=1
    assert all(int(np.sum(chi*np.roll(chi,-s)))==(q-1 if s==0 else -1) for s in range(q))
    order=np.r_[np.flatnonzero(chi==1),np.flatnonzero(chi==-1)]
    Q=chi[(order[None,:]-order[:,None])%q]
    D=np.kron(np.eye(k,dtype=np.int8),H2)
    calQ=np.kron(Q,H2)
    U=np.kron(np.eye(2,dtype=np.int8),calQ)
    tile=np.einsum('ax,ixjy,yb->iajb',H2.astype(np.int16),F.reshape(k,2,k,2).astype(np.int16),H2.astype(np.int16))
    assert np.all(tile%2==0)
    Fprime=-(tile.reshape(2*k,2*k)//2).T.astype(np.int8)
    V=np.block([[D,F],[Fprime,D]])
    perm=np.arange(L).reshape(2,2,n,2).transpose(1,3,0,2).ravel()
    U=U[np.ix_(perm,perm)];V=V[np.ix_(perm,perm)]
    assert np.all((U!=0)^(V!=0)) and np.all(abs(U+V)==1)
    Sigma=U.reshape(8,n,8,n).sum(axis=3)
    assert np.all(Sigma==Sigma[:,0:1,:])
    Sigma=Sigma[:,0,:]
    Z=np.empty((8,8),dtype=np.int16)
    for u in range(2):
     for a in range(4):
      for s in range(2):
       for h in range(2):
        for c in range(2):Z[4*u+a,4*s+2*h+c]=H2[u,h]*(1-2*(a==2*s+c))
    K=np.kron(np.kron(H2,np.eye(2,dtype=np.int16)),H2)
    assert np.all((Z@K)%2==0)
    B=(Z@K)//2;Zprime=-(Sigma@K)
    assert np.all(abs(B)==1) and np.all(abs(Zprime)==1)
    J2=np.ones((2,2),dtype=np.int8);Pi=np.array([[1,-1],[-1,1]],dtype=np.int8)
    core=np.kron(U,J2)+np.kron(V,Pi)
    H=np.block([[B,np.kron(Z,np.ones((1,2*n),dtype=np.int8))],[np.kron(Zprime,np.ones((2*n,1),dtype=np.int8)),core]]).astype(np.int8)
    assert H.shape==(8*q,8*q) and np.all(abs(H)==1)
    return H

def verify_integer_gram(H):
    N=len(H);words=[int.from_bytes(r.tobytes(),'little') for r in np.packbits(H<0,axis=1,bitorder='little')]
    count=0
    for i in range(N):
     for j in range(i):
      assert (words[i]^words[j]).bit_count()==N//2,(i,j)
      count+=1
    return count

if __name__=='__main__':
    signal.signal(signal.SIGALRM,lambda *_:(_ for _ in ()).throw(TimeoutError('60-second control bound')));signal.alarm(60)
    base=Path(__file__).resolve().parent;started=time.monotonic()
    F=np.load(base/'F1196.npy');H=transfer(F,599)
    packed=np.packbits(H<0,axis=1,bitorder='big').tobytes()
    expected=gzip.decompress((base/'4792/evidence/H4792.packed.gz').read_bytes())
    assert packed==expected,'Independent paper construction differs from released bytes'
    pairs=verify_integer_gram(H)
    proof=dict(q=599,conference_order=600,paired_input_order=1196,output_order=len(H),
      source='https://github.com/jeff-kline/hadamard-order-4792',
      independent_transfer_matches_released_matrix_bytes=True,all_distinct_row_pairs_checked=pairs,
      every_rowpair_distance=2396,all_entries_signs=True,full_integer_Gram_verified=True,
      packed_MSB_sha256=hashlib.sha256(packed).hexdigest(),seconds=time.monotonic()-started,
      scope='KnownH4792positivecontrolonly. H5752conditionalonacquiredvalidpairedH1436.')
    (base/'positive4792-independent-transfer-proof.json').write_text(json.dumps(proof,indent=2)+'\n')
    print(json.dumps(proof,indent=2))
