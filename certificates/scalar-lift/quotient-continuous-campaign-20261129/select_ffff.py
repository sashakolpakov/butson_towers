"""Select fresh fully-Q-free QR-invariant C6 source charts, without sign search."""
from pathlib import Path
from collections import defaultdict,Counter
from itertools import product
from math import prod,isqrt
import argparse,hashlib,importlib.util,json,time

def prime_power(n):
 if n<3 or n%2==0:return False
 for p in range(3,isqrt(n)+1,2):
  if n%p==0:
   while n%p==0:n//=p
   return n==1
 return True

def pairs(n):
 return [(p,n//p)for p in range(3,isqrt(n)+1,2)if n%p==0 and prime_power(p)and prime_power(n//p)]

def reachable(target,slots):
 bits=1;mask=(1<<(target+1))-1
 for vals in slots:
  nxt=0
  for v in vals:
   if v<=target:nxt|=bits<<v
  bits=nxt&mask
  if not bits:return False
 return bool((bits>>target)&1)

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def run():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--repo',type=Path,default=Path.cwd());ap.add_argument('--out',type=Path,default=Path.cwd()/'q6-continuous-selection');a=ap.parse_args()
 root=a.repo.resolve();out=a.out.resolve();out.mkdir(exist_ok=True,parents=True);start=time.perf_counter()
 module=root/'experiments/scalar_lift/quotient_profiles.py';spec=importlib.util.spec_from_file_location('qp',module);qp=importlib.util.module_from_spec(spec);spec.loader.exec_module(qp)
 ledgerpath=root/'certificates/scalar-lift/current-source-preflight-v3-20261128.json';ledger=json.loads(ledgerpath.read_text())
 orders=sorted(set(ledger['current_Explorer_source_listed_gaps'])|{2876})
 models=[];cells=[];counter=Counter()
 for order in orders:
  if(order-20)%24:continue
  s=(order-20)//24
  for p,r in pairs(s):
   wp=(1,(p-1)//2,(p-1)//2);wr=(1,(r-1)//2,(r-1)//2);weights=tuple(x*y for x in wp for y in wr);buckets=defaultdict(list)
   for word in range(512):
    signs=tuple(1-2*((word>>j)&1)for j in range(9));c=sum(w*z for w,z in zip(weights,signs))
    ep=sum(wr[j]*sum(wp[i]*signs[3*i+j]for i in range(3))**2 for j in range(3))
    er=sum(wp[i]*sum(wr[j]*signs[3*i+j]for j in range(3))**2 for i in range(3))
    buckets[c].append((word,ep,er))
   tp=24*s-20*(p-1);tr=24*s-20*(r-1);cat=qp.build_catalogue(s,orbit_weights=weights)
   cell=dict(order=order,s=s,p=p,r=r,orbit_weights=weights,weighted_coarse_profile_count=len(cat['profiles']),
       p_projection_energy_target=tp,r_projection_energy_target=tr,coarse_entry_counts={str(c):len(v)for c,v in sorted(buckets.items())},
       word_buckets={str(c):[x[0]for x in v]for c,v in sorted(buckets.items())},profile_ids=[])
   for idx,entry in enumerate(cat['profiles']):
    rows=entry['rows'];raw=[prod(len(buckets[c])for c in row)for row in rows]
    pp=reachable(tp,({v[1]for v in buckets[c]}for row in rows for c in row));pr=reachable(tr,({v[2]for v in buckets[c]}for row in rows for c in row))
    vertex=[qp.has_vertex_reflection(row)for row in rows];pid=f'H{order}-p{p}-r{r}-full-c{idx}'
    model=dict(id=pid,order=order,s=s,p=p,r=r,coarse_profile_index=idx,rows=rows,modes='FFFF',orbit_weights=weights,
       counts_per_coarse_entry=[[len(buckets[c])for c in row]for row in rows],raw_row_pool_sizes=raw,total_raw_rows=sum(raw),
       exact_unfiltered_quartet_box=prod(raw),minimum_raw_row_pool=min(raw),maximum_raw_row_pool=max(raw),
       coarse_rows_have_vertex_reflection=vertex,nonvertex_coarse_row_count=4-sum(vertex),
       p_projection_energy_target=tp,r_projection_energy_target=tr,p_projection_energy_feasible=pp,r_projection_energy_feasible=pr,
       projection_feasible=pp and pr,previous_FFFF_exhaustion=False,
       previous_completed_work='Narrower R/F and/or coupled R/P/S/B row modes only; proper subsets may overlap this FFFF chart.'if order in(2396,3452,4124,5036,2876)else 'No recorded native search in this factor cell.',
       source_listed_gap=order in ledger['current_Explorer_source_listed_gaps'])
    models.append(model);cell['profile_ids'].append(pid);counter['coarse_profiles']+=1
    counter['projection_feasible'if pp and pr else 'projection_excluded']+=1
    if pp and pr and not all(vertex):counter['feasible_with_nonvertex_coarse_rows']+=1
   cells.append(cell)
 # Rank feasible charts with genuinely nonvertex coarse rows first, then manageable raw row diversity.
 models.sort(key=lambda m:(not m['projection_feasible'],m['maximum_raw_row_pool'],m['total_raw_rows'],m['order'],m['coarse_profile_index']))
 for rank,m in enumerate((m for m in models if m['projection_feasible']),1):m['sampling_priority_rank']=rank
 result=dict(schema='C6-FFFF-continuous-chart-manifest-v1',scope='Exact necessary coarse catalogue and separate factor-energy gates; all six Q fibres independent in every row. No binary-source or Hadamard existence/nonexistence claim. No FFFF chart is excluded by prior narrower searches.',
     source_ledger_sha256=digest(ledgerpath),quotient_generator_sha256=digest(module),selector_sha256=digest(Path(__file__)),
     word_encoding='Nine bits at cell3*i+j, i=0,QR,NQR in F_p; j=0,QR,NQR in F_r. Bit1 means sign-1. Qword is six such nine-bit words at shifts9*q.',
     source_group='C6 x (F_p,+) x (F_r,+); independent quadratic-residue multipliers on each finite-field factor; no Q symmetry.',
     previous_frozen_model_records=56,previous_frozen_models_are_proper_subsets=True,counts=dict(counter),cells=cells,models=models,
     seconds=time.perf_counter()-start)
 (out/'manifest.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({'counts':result['counts'],'factor_cells':len(cells),'seconds':result['seconds'],'best':[ {k:m[k]for k in('id','rows','raw_row_pool_sizes','nonvertex_coarse_row_count')}for m in models if m['projection_feasible']][:20]},indent=2))
if __name__=='__main__':run()
