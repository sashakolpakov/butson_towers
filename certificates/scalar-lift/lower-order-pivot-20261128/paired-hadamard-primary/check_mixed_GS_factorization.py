"""Literal controls for the odd-factor obstruction to mixed GS block pairings."""
from pathlib import Path
import itertools,json,time
import numpy as np
B=Path('/tmp/paired-hadamard-primary');H=np.load(B/'H1436-tableA2.npy');bits=(H<0).astype(np.uint8);G=352;off=28
coords=np.array(list(itertools.product(range(2),range(2),range(8),range(11))),dtype=np.int64);mods=np.array([2,2,8,11]);weights=np.array([176,88,11,1]);idx=lambda a:np.sum((a%mods)*weights,axis=-1)
proof=json.loads((B/'gs-all-involution-profile-proof.json').read_text())
def action(desc,points):
 r0,r1=desc['M_rows'];M=np.array([[(r0>>0)&1,(r0>>1)&1],[(r1>>0)&1,(r1>>1)&1]]);l=desc['C8_halfturn_shear'];v=desc['C8_to_F2_shear'];u=desc['C8_unit'];w=desc['C11_unit']
 p=points.copy();p[...,:2]=(points[...,:2]@M.T+(points[...,2:3]%2)*np.array([v&1,(v>>1)&1]))%2;p[...,2]=(u*points[...,2]+4*((l&1)*points[...,0]+((l>>1)&1)*points[...,1]))%8;p[...,3]=w*points[...,3]%11
 return p
bySign={e:[a for a in proof['automorphisms'] if a['C11_unit']==(1 if e==1 else 10)] for e in [1,-1]}
q,z=np.meshgrid(np.arange(11),np.arange(11),indexing='ij');x11=6*(q-z)%11;y11=6*(q+z)%11
count=nonconstant=constant=0;start=time.monotonic()
for a,b,c in itertools.permutations(range(4),3):
 for er,ec in itertools.product([1,-1],repeat=2):
  for test,(xp,yp) in enumerate([((0,0,0),(0,0,0)),((1,1,3),(1,0,5))]):
   descR=bySign[er][(13*a+7*b+test)%len(bySign[er])];descC=bySign[ec][(17*c+3*a+test+23)%len(bySign[ec])]
   x=np.zeros((11,11,4),dtype=np.int64);y=x.copy();x[...,:3]=xp;y[...,:3]=yp;x[...,3]=x11;y[...,3]=y11
   psi=action(descR,x)+coords[31+test];phi=action(descC,y)+coords[103+test]
   xi,yi,pi,fi=map(idx,[x,y,psi,phi])
   TL=bits[off+a*G+xi,off+a*G+yi];TR=bits[off+a*G+xi,off+c*G+fi];BL=bits[off+b*G+pi,off+a*G+yi];BR=bits[off+b*G+pi,off+c*G+fi]
   Q=TL^TR^BL^BR
   if er==ec==1:
    singleton=TL;assert np.all(singleton==singleton[0:1,:]);rest=Q^singleton;assert np.all(rest==rest[:,0:1]);variable=bool(np.any(singleton!=singleton[:,0:1]))
   else:
    singleton=BR if er==ec==-1 else BL if er==1 else TR
    assert np.all(singleton==singleton[:,0:1]);rest=Q^singleton;assert np.all(rest==rest[0:1,:]);variable=bool(np.any(singleton!=singleton[0:1,:]))
   if variable:assert not np.all(Q==1);nonconstant+=1
   else:constant+=1
   count+=1
report={'literal_odd_factor_factorizations_checked':count,'controls_with_nonconstant_singleton':nonconstant,'controls_with_constant_singleton':constant,'all_factorizations_agreed':True,'row_and_column_automorphisms_can_differ':True,'seconds':time.monotonic()-start,'scope':'Literal controls for the algebraic factorization lemma; not an arbitrary-pairing classification.'}
(B/'mixed-GS-factorization-controls.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
