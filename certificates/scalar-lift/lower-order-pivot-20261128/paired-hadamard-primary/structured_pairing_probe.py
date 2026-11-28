from pathlib import Path
import itertools,json,sys,time
import numpy as np
sys.path.insert(0,'/tmp/paired-hadamard-primary')
from pairing_probe import pairing
BASE=Path('/tmp/paired-hadamard-primary');H=np.load(BASE/'H1436.npy');bits=(H<0).astype(np.uint8)
coords=np.array(list(itertools.product(range(2),range(2),range(8),range(11))),dtype=np.int64)
mod=np.array([2,2,8,11]);weights=np.array([176,88,11,1])
def idx(g):return np.sum(g*weights,axis=1)
start=time.monotonic();report={'source':'H1436.npy from independently verified PNG','scope':'Fixed partial core column-pairings, assuming first28 border and four352-block group-lex core. Failure excludes only each prescribed partial pairing; core-border mixed pairs and other automorphisms remain unsearched.','within_core_order2':[],'cross_core_best':[],'cross_core_feasible':[]}
best=[];cases=0
for a,b,c in itertools.product(range(2),range(2),[0,4]):
 g=np.array([a,b,c,0]);
 if not np.any(g):continue
 perm=idx((coords+g)%mod);pairs=[(28+k*352+i,28+k*352+int(j)) for k in range(4) for i,j in enumerate(perm) if i<j]
 r=pairing(bits,pairs);report['within_core_order2'].append(dict(group_translation=g.tolist(),**r));cases+=1
for bi in range(4):
 for bj in range(bi+1,4):
  for sign in [1,-1]:
   for delta in coords:
    perm=idx((sign*coords+delta)%mod)
    pairs=[(28+bi*352+i,28+bj*352+int(j)) for i,j in enumerate(perm)]
    r=pairing(bits,pairs);item=dict(blocks=[bi,bj],linear_sign=sign,translation=delta.tolist(),**r);cases+=1
    if r['all_rows_pairable']:report['cross_core_feasible'].append(item)
    else:
     best.append(item)
     if len(best)>30:best=sorted(best,key=lambda x:x['max_matched_row_pairs'],reverse=True)[:10]
report['cross_core_best']=sorted(best,key=lambda x:x['max_matched_row_pairs'],reverse=True)[:10]
report['cases_checked']=cases;report['seconds']=time.monotonic()-start
(BASE/'structured-pairing-proof.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'cases':cases,'within_core':[{k:r[k] for k in ['group_translation','max_matched_row_pairs','all_rows_pairable']} for r in report['within_core_order2']], 'cross_feasible':len(report['cross_core_feasible']),'best_cross':[{k:r[k] for k in ['blocks','linear_sign','translation','max_matched_row_pairs']} for r in report['cross_core_best'][:4]],'seconds':report['seconds']},indent=2))
