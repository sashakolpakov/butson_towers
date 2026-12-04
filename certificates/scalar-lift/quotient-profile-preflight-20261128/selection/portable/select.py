"""Exact arithmetic and raw-pool work selection for reflected C6 field-product cells.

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

all_records=[];start=time.perf_counter()
for order in ledger['current_Explorer_source_listed_gaps']:
 if (order-20)%24:continue
 s=(order-20)//24
 for p,r in pairs(s):
  if s==119:continue # retain the separately exhausted historical cells.
  wp=(1,(p-1)//2,(p-1)//2);wr=(1,(r-1)//2,(r-1)//2)
  weights=tuple(a*b for a in wp for b in wr)
  masks=defaultdict(list)
  for signs in product((-1,1),repeat=9):
   total=sum(w*v for w,v in zip(weights,signs))
   # Compress p, retaining the r coordinate; and conversely.
   ep=sum(wr[j]*sum(wp[i]*signs[3*i+j]for i in range(3))**2 for j in range(3))
   er=sum(wp[i]*sum(wr[j]*signs[3*i+j]for j in range(3))**2 for i in range(3))
   masks[total].append((ep,er))
  counts={c:len(v)for c,v in masks.items()}
  cat=qp.build_catalogue(s,orbit_weights=weights)
  record=dict(order=order,s=s,p=p,r=r,orbit_weights=weights,
              weighted_coarse_profiles=cat['statistics']['profiles'],profiles=[],
              projected_p_energy_target=24*s-20*(p-1),
              projected_r_energy_target=24*s-20*(r-1),
              source_group=f'C6 x (F_{p},+) x (F_{r},+)',
              scope='Fixed rows under independent quadratic-residue multipliers; all four fine rows have Q inversion symmetry after selecting their origins.')
  for number,entry in enumerate(cat['profiles']):
   choices=[reflected_templates(row)for row in entry['rows']]
   if any(not v for v in choices):continue
   for rows in product(*choices):
    raw=[prod(counts[row[j]]for j in (0,1,2,3))for row in rows]
    e_slots=[];f_slots=[]
    for row in rows:
     for j,wq in enumerate((1,2,2,1)):
      e_slots.append({wq*v[0]for v in masks[row[j]]})
      f_slots.append({wq*v[1]for v in masks[row[j]]})
    pass_p=reachable(record['projected_p_energy_target'],e_slots)
    pass_r=reachable(record['projected_r_energy_target'],f_slots)
    possible_pair_work=min(max(raw[a]*raw[b],raw[c]*raw[d])
      for a,b,c,d in ((0,1,2,3),(0,2,1,3),(0,3,1,2)))
    record['profiles'].append(dict(coarse_profile_index=number,centered_rows=rows,
      raw_row_pool_sizes=raw,total_raw_rows=sum(raw),
      best_balanced_raw_pair_box=possible_pair_work,
      p_projection_energy_feasible=pass_p,r_projection_energy_feasible=pass_r))
  record['all_reflected_coarse_profiles']=len(record['profiles'])
  record['projection_energy_surviving_profiles']=sum(v['p_projection_energy_feasible']and v['r_projection_energy_feasible']for v in record['profiles'])
  good=[v for v in record['profiles']if v['p_projection_energy_feasible']and v['r_projection_energy_feasible']]
  record['cheapest_raw_row_generation_total']=min((v['total_raw_rows']for v in good),default=None)
  all_records.append(record)
result=dict(schema='q6-odd-field-product-chart-selection-v1',
 scope=__doc__.strip(),source_capture=ledger['primary_capture'],
 source_ledger_sha256=hashlib.sha256(ledger_path.read_bytes()).hexdigest(),
 generator_sha256=hashlib.sha256((ROOT/'experiments/scalar_lift/quotient_profiles.py').read_bytes()).hexdigest(),
 source_listed_C6_compatible_orders=sum((n-20)%24==0 for n in ledger['current_Explorer_source_listed_gaps']),
 elapsed_seconds=time.perf_counter()-start,cells=all_records)
(OUT/'selection.json').write_text(json.dumps(result,indent=2)+'\n')
for v in sorted(all_records,key=lambda c:(c['cheapest_raw_row_generation_total']is None,c['cheapest_raw_row_generation_total']or 0,c['order'])):
 print(json.dumps({k:v[k]for k in ('order','p','r','weighted_coarse_profiles','all_reflected_coarse_profiles','projection_energy_surviving_profiles','cheapest_raw_row_generation_total')}),flush=True)
