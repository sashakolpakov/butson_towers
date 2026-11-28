"""Profile pruning over every involution of Aut(C2^2 x C8) x Aut(C11).

The family retains the SAME involution for rows and columns and the same
GS row/column block pair; arbitrary pairings remain outside scope.
"""
from pathlib import Path
import itertools,json,sys,time,hashlib
import numpy as np
sys.path.insert(0,'/tmp/paired-hadamard-primary');from pairing_probe import pairing
BASE=Path('/tmp/paired-hadamard-primary');H=np.load(BASE/'H1436-tableA2.npy');bits=(H<0).astype(np.uint8)
coords=np.array(list(itertools.product(range(2),range(2),range(8),range(11))),dtype=np.int64);mod=np.array([2,2,8,11]);weights=np.array([176,88,11,1]);G=352
idx=lambda a:np.sum((a%mod)*weights,axis=-1)
neg=idx(-coords);add=idx(coords[:,None,:]+coords[None,:,:]);rev=idx(-coords[:,None,:]-coords[None,:,:]);sub=idx(coords[:,None,:]-coords[None,:,:])
A=(H[28,28:28+G]<0).astype(np.uint8);F=[(H[28,28+j*G+neg]<0).astype(np.uint8) for j in [1,2,3]]
cases=[(0,1,F[0],'B'),(0,2,F[1],'C'),(0,3,F[2],'D'),(1,2,F[2][neg],'Dinv'),(1,3,F[1][neg],'Cinv'),(2,3,F[0][neg],'Binv')]
# This gives all384 automorphisms of C2^2 x C8: GL2 map on the order2
# generators; optional order2 additions to the C8 generator; and optional
# C8-halfturn additions to the two order2 generators. C11 contributes ten.
autos=[];seen=set();all_count=0
for r0 in [1,2,3]:
 for r1 in [1,2,3]:
  if r0==r1:continue
  M=np.array([[(r0>>0)&1,(r0>>1)&1],[(r1>>0)&1,(r1>>1)&1]])
  for l in range(4):
   for v in range(4):
    for u in [1,3,5,7]:
     for w in range(1,11):
      cc=coords.copy();cc[:,:2]=(coords[:,:2]@M.T + (coords[:,2:3]%2)*np.array([v&1,(v>>1)&1]))%2
      cc[:,2]=(u*coords[:,2]+4*((l&1)*coords[:,0]+((l>>1)&1)*coords[:,1]))%8;cc[:,3]=w*coords[:,3]%11
      alpha=idx(cc);assert len(set(map(int,alpha)))==G
      key=alpha.tobytes();assert key not in seen;seen.add(key);all_count+=1
      if np.array_equal(alpha[alpha],np.arange(G)):
       autos.append((dict(M_rows=[r0,r1],C8_halfturn_shear=l,C8_to_F2_shear=v,C8_unit=u,C11_unit=w),alpha))
assert all_count==3840 and len(autos)==176
start=time.monotonic();report={'automorphisms_enumerated':all_count,'involutions_total':len(autos),'scope':'Same involution for rows and columns across the same GS block pair, all row and column translations; necessary diagonal profile filter only. No arbitrary-pairing classification.','automorphisms':[],'profile_matches':0,'new_profile_match_examples':[],'complete':True,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
for number,(description,alpha) in enumerate(autos):
 kgens=list(dict.fromkeys(int(add[e,alpha[e]]) for e in [176,88,11,1] if add[e,alpha[e]]))
 AP=A[None,:]^A[add[:,alpha]];Akeys=[r.tobytes() for r in np.packbits(AP,axis=1)];linearShift=idx(coords[alpha]-coords)
 item=dict(index=number,**description,K_generators=kgens,core_pairs=[])
 for bi,bj,B,name in cases:
  BP=B[None,:]^B[add[:,alpha]];good=np.ones(G,dtype=bool)
  for k in kgens:good &= np.all(BP==BP[:,add[k]],axis=1)
  ds=np.flatnonzero(good);matches=0;examples=[]
  if len(ds):
   for s in range(G):
    packed=np.packbits(BP[ds[:,None],rev[s][None,:]],axis=1);cs=sub[linearShift[s],ds]
    for d,c,row in zip(ds,cs,packed):
     if row.tobytes()!=Akeys[int(c)]:continue
     matches+=1;report['profile_matches']+=1
     if len(examples)<4:examples.append(dict(row_translation=int(s),column_translation=int(add[c,s])))
  item['core_pairs'].append(dict(blocks=[bi,bj],source_function=name,K_invariant_B_profiles=len(ds),row_column_translation_profile_matches=matches,examples=examples))
  if matches and not np.array_equal(alpha,np.arange(G)):
   report['new_profile_match_examples'].append(dict(automorphism=description,blocks=[bi,bj],matches=matches,examples=examples))
 report['automorphisms'].append(item)
 if time.monotonic()-start>40:
  report['complete']=number+1==len(autos);break
report['seconds']=time.monotonic()-start;report['covered_parameter_templates']=len(report['automorphisms'])*6*G*G
(BASE/'gs-all-involution-profile-proof.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'complete':report['complete'],'involutions_checked':len(report['automorphisms']),'profile_matches':report['profile_matches'],'nonidentity_match_families':len(report['new_profile_match_examples']),'covered_parameter_templates':report['covered_parameter_templates'],'seconds':report['seconds']},indent=2))
