"""Exact GS diagonal profile filters for structured paired-block templates.

Rows pair through alpha*x+s, columns alpha*y+t, with the SAME involutive
block-diagonal automorphism alpha. This is a restricted family, not all pairings.
"""
from pathlib import Path
import itertools,json,sys,time
import numpy as np
sys.path.insert(0,'/tmp/paired-hadamard-primary');from pairing_probe import pairing
BASE=Path('/tmp/paired-hadamard-primary');H=np.load(BASE/'H1436-tableA2.npy');bits=(H<0).astype(np.uint8)
coords=np.array(list(itertools.product(range(2),range(2),range(8),range(11))),dtype=np.int64);mod=np.array([2,2,8,11]);weights=np.array([176,88,11,1]);G=352
idx=lambda a:np.sum((a%mod)*weights,axis=-1)
neg=idx(-coords);add=idx(coords[:,None,:]+coords[None,:,:]);rev=idx(-coords[:,None,:]-coords[None,:,:]);sub=idx(coords[:,None,:]-coords[None,:,:])
A=(H[28,28:28+352]<0).astype(np.uint8)
F=[]
for j in [1,2,3]:F.append((H[28,28+j*352+neg]<0).astype(np.uint8))
# Verify actual diagonal and offdiagonal group conventions on every core entry.
assert np.array_equal((H[28:380,28:380]<0),A[sub.T])
assert np.array_equal((H[28:380,380:732]<0),F[0][rev])
matrices=[]
for r0 in [1,2,3]:
 for r1 in [1,2,3]:
  if r0==r1:continue
  # Rows of a binary2x2matrix; retain exactly the involutions.
  M=np.array([[(r0>>0)&1,(r0>>1)&1],[(r1>>0)&1,(r1>>1)&1]])
  if np.array_equal(M@M%2,np.eye(2,dtype=int)):matrices.append((r0,r1,M))
assert len(matrices)==4
cases=[(0,1,F[0],'B'),(0,2,F[1],'C'),(0,3,F[2],'D'),(1,2,F[2][neg],'Dinv'),(1,3,F[1][neg],'Cinv'),(2,3,F[0][neg],'Binv')]
started=time.monotonic();report={'source':'H1436-tableA2.npy independently reconstructed and matched to primary PNG up sign gauges','scope':'Diagonal GS pairing templates with same involutive block-diagonal alpha for rows and columns, all two translations; necessary profile filter. Other pairings and automorphisms remain outside scope.','automorphisms':[],'profile_matches':0,'match_examples':[],'partial_column_pairing_checks':[],'complete':True}
checkedP=set();abort=False
for r0,r1,M in matrices:
 for u in [1,3,5,7]:
  for v in [1,-1]:
   transformed=coords.copy();transformed[:,:2]=(coords[:,:2]@M.T)%2;transformed[:,2]=u*coords[:,2]%8;transformed[:,3]=v*coords[:,3]%11;alpha=idx(transformed)
   assert np.array_equal(alpha[alpha],np.arange(G))
   kgens=[]
   for e in [176,88,11,1]:
    k=int(add[e,alpha[e]])
    if k and k not in kgens:kgens.append(k)
   # Profile rowc contains A(z)A(alpha*z+c).
   AP=A[None,:]^A[add[:,alpha]]
   Akeys=[row.tobytes() for row in np.packbits(AP,axis=1)]
   linearShift=idx(transformed-coords) # (alpha-I)*s
   item={'M_rows':[r0,r1],'C8_unit':u,'C11_sign':v,'K_generators':kgens,'core_pairs':[]}
   for bi,bj,B,name in cases:
    BP=B[None,:]^B[add[:,alpha]];good=np.ones(G,dtype=bool)
    for k in kgens:good &= np.all(BP==BP[:,add[k]],axis=1)
    ds=np.flatnonzero(good);matches=0
    for s in range(G):
     if not len(ds):break
     shifted=BP[ds[:,None],rev[s][None,:]]
     packed=np.packbits(shifted,axis=1)
     cs=sub[linearShift[s],ds]
     for d,c,row in zip(ds,cs,packed):
      if row.tobytes()!=Akeys[int(c)]:continue
      matches+=1;report['profile_matches']+=1;t=int(add[c,s])
      example=dict(blocks=[bi,bj],source_function=name,M_rows=[r0,r1],C8_unit=u,C11_sign=v,row_translation=int(s),column_translation=t)
      if len(report['match_examples'])<64:report['match_examples'].append(example)
      key=(bi,bj,r0,r1,u,v,t)
      if key not in checkedP and len(checkedP)<128:
       checkedP.add(key);perm=add[t,alpha]
       p=[(28+bi*G+x,28+bj*G+int(y)) for x,y in enumerate(perm)]
       result=pairing(bits,p);report['partial_column_pairing_checks'].append(dict(template=example,**result))
    item['core_pairs'].append(dict(blocks=[bi,bj],source_function=name,K_invariant_B_profiles=len(ds),row_column_translation_profile_matches=matches))
    if time.monotonic()-started>30:report['complete']=False;abort=True;break
   report['automorphisms'].append(item)
   if abort:break
  if abort:break
 if abort:break
report['seconds']=time.monotonic()-started
(BASE/'gs-profile-proof.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'complete':report['complete'],'automorphisms':len(report['automorphisms']),'profile_matches':report['profile_matches'],'exact_partial_P_checked':len(checkedP),'partial_P_feasible':sum(r['all_rows_pairable'] for r in report['partial_column_pairing_checks']),'seconds':report['seconds']},indent=2))
