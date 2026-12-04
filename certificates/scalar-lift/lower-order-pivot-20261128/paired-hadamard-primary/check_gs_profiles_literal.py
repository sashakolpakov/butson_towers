"""Independent literal rectangle checks of the GS profile reduction."""
from pathlib import Path
import itertools,json,hashlib,time
import numpy as np
B=Path('/tmp/paired-hadamard-primary');H=np.load(B/'H1436-tableA2.npy');bits=(H<0).astype(np.uint8);G=352;offset=28
coords=np.array(list(itertools.product(range(2),range(2),range(8),range(11))),dtype=np.int64);mods=np.array([2,2,8,11]);weights=np.array([176,88,11,1]);idx=lambda x:np.sum((x%mods)*weights,axis=-1)
neg=idx(-coords);add=idx(coords[:,None,:]+coords[None,:,:]);sub=idx(coords[:,None,:]-coords[None,:,:]);rev=idx(-coords[:,None,:]-coords[None,:,:])
A=bits[offset,offset:offset+G];f=[bits[offset,offset+j*G+neg] for j in [1,2,3]]
seqs=[(0,1,f[0]),(0,2,f[1]),(0,3,f[2]),(1,2,f[2][neg]),(1,3,f[1][neg]),(2,3,f[0][neg])]
for i in range(4):assert np.array_equal(bits[offset+i*G:offset+(i+1)*G,offset+i*G:offset+(i+1)*G],A[sub.T])
for i,j,F in seqs:
 top=bits[offset+i*G:offset+(i+1)*G,offset+j*G:offset+(j+1)*G];bottom=bits[offset+j*G:offset+(j+1)*G,offset+i*G:offset+(i+1)*G]
 assert np.all(top^bottom==1)
 assert np.all(top==F[rev]) or np.all(top==(F[rev]^1))
count=positive=0;start=time.monotonic()
for r0 in [1,2,3]:
 for r1 in [1,2,3]:
  if r0==r1:continue
  M=np.array([[(r0>>0)&1,(r0>>1)&1],[(r1>>0)&1,(r1>>1)&1]])
  if not np.array_equal(M@M%2,np.eye(2,dtype=int)):continue
  for u in [1,3,5,7]:
   for v in [1,-1]:
    cc=coords.copy();cc[:,:2]=coords[:,:2]@M.T%2;cc[:,2]=u*coords[:,2]%8;cc[:,3]=v*coords[:,3]%11;alpha=idx(cc)
    kgens=[int(add[e,alpha[e]]) for e in [176,88,11,1]]
    for bi,bj,F in seqs:
     for s,t in [(0,0),(17,17),(31,193)]:
      c=int(sub[t,s]);d=int(sub[alpha[s],t]);PA=A^A[add[c,alpha]];PF=F^F[add[d,alpha]]
      profile=all(np.array_equal(PF,PF[add[k]]) for k in kgens) and np.array_equal(PA,PF[rev[s]])
      x=np.arange(G);y=np.arange(G);rx=add[s,alpha];cy=add[t,alpha]
      quad=bits[offset+bi*G+x[:,None],offset+bi*G+y[None,:]]^bits[offset+bi*G+x[:,None],offset+bj*G+cy[None,:]]^bits[offset+bj*G+rx[:,None],offset+bi*G+y[None,:]]^bits[offset+bj*G+rx[:,None],offset+bj*G+cy[None,:]]
      actual=bool(np.all(quad==1));assert actual==profile,(r0,r1,u,v,bi,bj,s,t,actual,profile)
      count+=1;positive+=actual
report={'exact_literal_GS_rectangle_profile_comparisons':count,'positive_rectangle_controls':positive,'all_comparisons_agreed':True,'seconds':time.monotonic()-start,'literal_tableA2_sha256':hashlib.sha256((B/'H1436-tableA2.npy').read_bytes()).hexdigest(),'scope':'Exact profile-equivalence controls on selected literal rectangles, not an arbitrary-pairing impossibility proof.'}
(B/'gs-profile-literal-controls.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
