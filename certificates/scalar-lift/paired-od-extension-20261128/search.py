"""Bounded, positive-gated paired-OD20 extension. No production mutations."""
from pathlib import Path
import datetime,hashlib,json,time,sys,signal,math
import numpy as np
from sympy import isprime,factorint,divisors
REPO=Path('/Users/sasha/butson_towers');sys.path.insert(0,str(REPO))
from experiments.scalar_lift import current_source_preflight as current,echelon_frontier as frontier,echelon_preflight as historical
from experiments.scalar_lift.paired_od import PairedOD,PaleyPairedTransfer,turyn_rows
ROOT=Path(__file__).resolve().parent
CEILING=100000
SURVEY='https://arxiv.org/html/2610.27175v2#S4.T4'

def pp(n):
 if n<2:return False
 return len(factorint(n))==1

def cgp(n):
 if n<1:return None
 f=factorint(n)
 if set(f)-{2,3,5,11,13}:return None
 A,b,c,d,e=[int(f.get(p,0))for p in [2,3,5,11,13]]
 for u in range(min(A,c+e)+1):
  a=A-u
  if b+c+d+e<=a+2*u+1:return dict(a=a,u=u,b=b,c=c,d=d,e=e)
 return None

def prior_positive_orders():
 primary=json.loads((REPO/current.PRIMARY).read_text());old=json.loads((REPO/historical.CERTIFICATE).read_text());ledger=json.loads((REPO/frontier.COMPLETED).read_text())
 base=frontier.positive_known_orders(primary['current_unknown_orders'],ledger['completed_new_real_orders']+ledger['completed_known_real_orders'],CEILING)
 widths={p['size']for p in old['partners']['T']if p['id'].startswith(('Williamson:','near-Williamson:'))}
 known=historical.positive_orders(base,widths,CEILING);extra,_=current.additional_positive_gates(CEILING)
 for n,r in extra.items():known.setdefault(n,r)
 for width in widths:
  if math.gcd(463,width)!=1:continue
  n=4*463*width
  while n<=CEILING:known.setdefault(n,{'construction':'published-T463-Williamson product','width':width});n*=2
 for n in range(4,CEILING+1,4):
  if n in known:continue
  if n%8==0:
   for a in divisors(n//8):
    a=int(a);b=n//8//a
    if a>b:break
    if 4*a in known and 4*b in known:known[n]={'construction':'Agaian','input_orders':[4*a,4*b]};break
  if n in known:continue
  for a in divisors(n):
   a=int(a)
   if a<=1 or a*a>n:continue
   if a in known and n//a in known:known[n]={'construction':'Kronecker','input_orders':[a,n//a]};break
 return known,widths

def literal_widths():
 allwidths=set();equal=set()
 for filename in ['williamson_inputs.json','near_williamson_inputs.json']:
  for e in json.loads((REPO/'experiments/scalar_lift'/filename).read_text())['entries']:
   w=e.get('order',e.get('width'));allwidths.add(w);rows=e['first_rows_pm']
   if any(rows[i]==rows[j]or rows[i]==rows[j].translate(str.maketrans('+-','-+'))for i in range(4)for j in range(i)):equal.add(w)
 return allwidths,equal

def wt_proof(w,equal=False):
 lit,eq=literal_widths()
 if w in(eq if equal else lit):return {'construction':'retained exact equal-member WT'if equal else 'retained exact WT','width':w}
 if (2*w-1)%4==1 and pp(2*w-1):return {'construction':'classical Turyn equal-member WT','width':w,'prime_power':2*w-1}
 if not equal:
  if w in{193,241,397,433,761,883}:return {'construction':'published WT width retained in current preflight','width':w}
  for p in [5,13,17,53,61,97,101,109,113,121,137]:
   n=(p+1)//2;k=0
   while n<=w:
    if n==w:return {'construction':'classical Spence WT recurrence','width':w,'parameter':p,'iteration':k}
    n*=p;k+=1
 return None

def cohort():
 known,_=prior_positive_orders();BG=[]
 for n in range(1,CEILING//8+1):
  f=factorint(n)
  if not set(f)-{2,5,13} and int(f.get(2,0))>=int(f.get(5,0))+int(f.get(13,0)):BG.append(n)
 bset=set(BG);rows=[]
 for r in range(5,(CEILING//8-6)//5+1,4):
  q=5*r+6
  if not isprime(r)or not isprime(q):continue
  w=(r+1)//2;N=8*q;reason=known.get(N)
  if reason is None:
   for x in [1,3,5,11,13]:
    proof=cgp(q-x)
    if proof is not None:reason={'construction':'CHK complex Golay full sufficient family','lengths':[x,q-x],'second_length_parameters':proof,'primary':'https://arxiv.org/pdf/2401.15381'};break
  if reason is None:
   for d in[7,9,15]:
    for b in BG:
     a=q-d*b
     if a in bset:reason={'construction':'Kamali-Kharaghani dihedral Golay','dihedral_parameter':d,'binary_lengths':[b,a],'primary':'https://ajc.maths.uq.edu.au/pdf/18/ajc-v18-p139.pdf'};break
    if reason:break
  if reason is None and pp(2*q-3):reason={'construction':'Paley quaternary input plus Miyamoto','Paley_parameter':2*q-3,'conference_prime':q}
  if reason is None:
   proof=wt_proof((q-1)//2)
   if proof is not None:reason={'construction':'Seberry-Yamada H8q from Williamson-type input','WT_input':proof,'q':q,'primary':SURVEY}
  if reason is None and(q-1)%6==0:
   proof=wt_proof((q-1)//6)
   if proof is not None:reason={'construction':'published Kline paired12w transfer','WT_input':proof,'primary':'https://github.com/jeff-kline/hadamard-order-15896'}
  if reason is None and(q-1)%26==0:
   proof=wt_proof((q-1)//26,equal=True)
   if proof is not None:reason={'construction':'published Kline paired52w transfer','equal_WT_input':proof,'primary':'https://github.com/jeff-kline/hadamard-order-4792'}
  state='positive prior/retained construction'if reason else 'candidate after sufficient gates'
  if N in[26968,42808]:state='already constructed in preceding pilot';reason={'construction':'existing exact compact witness','order':N}
  if N==41368:state='prior historical claim; old recipe unresolved';reason={'source':'Thomas Pender, Balanced Group Matrices: Theory and Applications, printed p79','literal_entry':'5171(3)','scope':'Positive historical claim only; not an independently replayed old recipe.'}
  rows.append({'r':r,'w':w,'q':q,'order':N,'state':state,'positive_exclusion':reason})
 return rows

def generator(r):
 d=next(d for d in range(2,r)if pow(d,(r-1)//2,r)==r-1);N=r*r-1;factors=list(map(int,factorint(N)))
 def mul(x,y):return((x[0]*y[0]+d*x[1]*y[1])%r,(x[0]*y[1]+x[1]*y[0])%r)
 def power(x,n):
  a=(1,0)
  while n:
   if n&1:a=mul(a,x)
   x=mul(x,x);n//=2
  return a
 g=next((a,1)for a in[2,0,1]+list(range(3,r))if all(power((a,1),N//p)!=(1,0)for p in factors))
 return d,g

if __name__=='__main__':
 rows=cohort()
 for row in rows:
  if row['state']=='candidate after sufficient gates':d,g=generator(row['r']);row.update(nonsquare=d,primitive_generator=list(g))
 result={'schema':'bounded-paired20-extension-v1','checked_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'ceiling':CEILING,'prime_r_scope':'r prime, r=1 mod4; q=5r+6 prime; final order8q','cohort':rows,'constructed':[],'status':'preflight','cpu_budget_seconds':60,'complete_full_Gram_scope':'Exact compact cyclic input Gram and structural transfer; no dense final replay or Lean claim.','new_order_labels':'Pending exact construction and dated primary checks; absence from a sufficient gate is not a global priority proof.'}
 (ROOT/'preflight.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({'cohort':len(rows),'positive_or_existing_exclusions':sum(r['state']!='candidate after sufficient gates'for r in rows),'candidates':[r for r in rows if r['state']=='candidate after sufficient gates']},indent=2))
