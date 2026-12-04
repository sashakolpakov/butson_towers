"""Exact arithmetic and raw-pool work selection for mixed/free C6 field-product cells.

This enumerates necessary quotient data and projected energies only. It runs
no binary core matching and makes no Hadamard existence/nonexistence claim.
"""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product
from math import prod,isqrt
import hashlib,importlib.util,json,time

import argparse
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--repo',type=Path,default=Path.cwd(),help='Butson Towers repository root; default current directory')
parser.add_argument('--out',type=Path,default=Path.cwd()/'quotient-chart-selection-output',help='output directory; use a fresh directory for a new record')
args=parser.parse_args()
ROOT=args.repo.resolve()
OUT=args.out.resolve();OUT.mkdir(parents=True,exist_ok=True)
spec=importlib.util.spec_from_file_location('qp',ROOT/'experiments/scalar_lift/quotient_profiles.py')
qp=importlib.util.module_from_spec(spec);spec.loader.exec_module(qp)
ledger_path=ROOT/'certificates/scalar-lift/current-source-preflight-v3-20261128.json'
ledger=json.loads(ledger_path.read_text())

def prime_power(n):
 if n<3 or n%2==0:return False
 for p in range(3,isqrt(n)+1,2):
  if n%p==0:
   while n%p==0:n//=p
   return n==1
 return True

def pairs(n):
 return [(p,n//p)for p in range(3,isqrt(n)+1,2)
         if n%p==0 and prime_power(p)and prime_power(n//p)]

def reflected_templates(row):
 # Only half-turns and signs preserve the fine inversion-origin convention.
 # Retain every centered template modulo those safe operations.
 rows=[]
 for t in range(6):
  v=tuple(row[(j+t)%6]for j in range(6))
  if all(v[j]==v[-j%6]for j in range(6)):
   rows.append(min(tuple(sign*v[(j+h)%6]for j in range(6))
                   for h in (0,3)for sign in (-1,1)))
 return sorted(set(rows))

def reachable(target,slots):
 """Independent-slot necessary weighted-energy DP, exact integers only."""
 bits=1;mask=(1<<(target+1))-1
 for options in slots:
  if not options:return False
  nxt=0
  for v in options:
   if v<=target:nxt|=bits<<v
  bits=nxt&mask
  if not bits:return False
 return bool((bits>>target)&1)

def run():
 from itertools import combinations
 records=[];start=time.perf_counter()
 totals=Counter();seen=set()
 for order in ledger['current_Explorer_source_listed_gaps']:
  if (order-20)%24:continue
  s=(order-20)//24
  for p,r in pairs(s):
   if s==119:continue
   wp=(1,(p-1)//2,(p-1)//2);wr=(1,(r-1)//2,(r-1)//2)
   weights=tuple(a*b for a in wp for b in wr)
   masks=defaultdict(list)
   for signs in product((-1,1),repeat=9):
    total=sum(w*v for w,v in zip(weights,signs))
    ep=sum(wr[j]*sum(wp[i]*signs[3*i+j]for i in range(3))**2 for j in range(3))
    er=sum(wp[i]*sum(wr[j]*signs[3*i+j]for j in range(3))**2 for i in range(3))
    masks[total].append((ep,er))
   counts={c:len(v)for c,v in masks.items()}
   cat=qp.build_catalogue(s,orbit_weights=weights)
   for number,entry in enumerate(cat['profiles']):
    for howmany in (1,4):
     for free_indices in combinations(range(4),howmany):
      choices=[([tuple(row)]if i in free_indices else reflected_templates(row))
               for i,row in enumerate(entry['rows'])]
      if any(not v for v in choices):continue
      for rows in product(*choices):
       # Row permutations are safe for the source sum; retain role flags.
       model=tuple(sorted((tuple(row),i in free_indices)for i,row in enumerate(rows)))
       key=(p,r,model)
       if key in seen:continue
       seen.add(key);totals['complete_mixed_coarse_models']+=1
       rows=tuple(v[0]for v in model);free=tuple(v[1]for v in model)
       raw=[prod(counts[row[j]]for j in(range(6)if f else range(4)))
            for row,f in zip(rows,free)]
       if max(raw)>2_000_000 or sum(raw)>5_000_000:
        totals['models_not_selected_by_raw_work_cap']+=1;continue
       targetp=24*s-20*(p-1);targetr=24*s-20*(r-1)
       eps=[];ers=[]
       for row,f in zip(rows,free):
        for j,w in enumerate((1,)*6 if f else (1,2,2,1)):
         eps.append({w*v[0]for v in masks[row[j]]})
         ers.append({w*v[1]for v in masks[row[j]]})
       passp=reachable(targetp,eps);passr=reachable(targetr,ers)
       if not(passp and passr):
        totals['models_excluded_by_projected_energy']+=1;continue
       totals['models_selected_for_exact_binary_pool_generation']+=1
       records.append(dict(order=order,s=s,p=p,r=r,
        coarse_profile_index=number,rows=rows,free_rows=free,
        free_row_count=sum(free),raw_row_pool_sizes=raw,total_raw_rows=sum(raw),
        orbit_weights=weights,
        p_projection_energy_target=targetp,r_projection_energy_target=targetr,
        p_projection_energy_feasible=True,r_projection_energy_feasible=True,
        scope='Necessary mixed-symmetry feasibility only. Free rows have all six Q fibres independent; other rows use quotient inversion.'))
 records.sort(key=lambda d:(d['total_raw_rows'],d['order'],d['free_row_count'],d['rows'],d['free_rows']))
 result=dict(schema='C6-mixed-field-product-work-selection-v1',
  scope=__doc__.strip(),caps=dict(max_raw_row_pool=2_000_000,max_total_raw_rows=5_000_000),
  source_capture=ledger['primary_capture'],counts=dict(totals),models=records,
  seconds=time.perf_counter()-start)
 (OUT/'mixed-selection.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(dict(counts=result['counts'],seconds=result['seconds'],
  selected=[{k:v[k]for k in('order','p','r','free_row_count','raw_row_pool_sizes','total_raw_rows')}for v in records]),indent=2))

if __name__=='__main__':run()

