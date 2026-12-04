from pathlib import Path
import runpy,json
import numpy as np
D=Path(__file__).resolve().parent;ctx=runpy.run_path(str(D/'make_templates.py'));make=ctx['sageOD']
T=np.array([[1,1,0,-1,0,1,0,0,0,0,0,0,0],[0,0,1,0,1,0,1,0,0,0,0,0,0],[0,0,0,0,0,0,0,1,1,-1,1,-1,-1],[0]*13])
L=make(T);E=[(abs(L)==k+1)*np.sign(L) for k in range(4)]
for i in range(4):
 assert np.array_equal(E[i]@E[i].T,13*np.eye(52,dtype=np.int64))
 for j in range(i):assert np.all(E[i]@E[j].T+E[j]@E[i].T==0)
rows=[(x,26+(6-x)%13) for x in range(13)]+[(13+x,39+(1-x)%13) for x in range(13)]
cols=[(y,26+(10-y)%13) for y in range(13)]+[(13+y,39+(5-y)%13) for y in range(13)]
for rr in rows:
 for cc in cols:
  vals=L[np.ix_(rr,cc)].ravel();assert np.prod(np.sign(vals))==-1;labels=abs(vals);labels=np.where(labels==2,1,labels);assert all(np.sum(labels==k)%2==0 for k in[1,3,4])
(D/'OD52-primary.txt').write_text('52\n'+'\n'.join(' '.join(map(str,r)) for r in L)+'\n');np.save(D/'OD52-primary.npy',L)
(D/'primary52-symbolic-control.json').write_text(json.dumps({'formal_OD_Gram_verified':True,'published_merged12_pairing_verified':True,'row_pairs':rows,'column_pairs':cols,'symbolic_blocks_checked':676},indent=2)+'\n')
print('Exact primary52 formal Gram and conditional676-block pairing passed.')
