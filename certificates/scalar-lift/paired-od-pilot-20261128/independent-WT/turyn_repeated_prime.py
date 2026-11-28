"""Literal repeated-member Turyn rows, independently checked.
Recipe: Kline, hadamard-order-15896, Appendix A, general q prime=1 mod4.
Only the returned finite witnesses are certified by this executable.
"""
from pathlib import Path
import json,hashlib,time
import numpy as np
from sympy import factorint,isprime
ROOT=Path(__file__).resolve().parent

def construct(q):
 started=time.monotonic();assert isprime(q) and q%4==1;w=(q+1)//2;order=q*q-1;d=next(a for a in range(2,q) if pow(a,(q-1)//2,q)==q-1)
 def mul(x,y):return ((x[0]*y[0]+d*x[1]*y[1])%q,(x[0]*y[1]+x[1]*y[0])%q)
 def power(x,n):
  a=(1,0)
  while n:
   if n&1:a=mul(a,x)
   x=mul(x,x);n//=2
  return a
 factors=list(map(int,factorint(order)))
 choices=[(2,1)]+[(a,1) for a in range(q) if a!=2]
 g=next(x for x in choices if power(x,order)==(1,0) and all(power(x,order//p)!=(1,0) for p in factors))
 denominator=power(g,w);assert denominator[0]==0 and denominator[1]
 deninv=pow(denominator[1],-1,q);b=[];current=(1,0)
 for j in range(q+1):
  value=(-2*current[1]*deninv)%q
  e=pow(value,(q-1)//2,q) if value else 0;b.append(-1 if e==q-1 else e)
  current=mul(current,g)
 b=np.array(b,dtype=np.int64);r=np.array([(-1)**k*b[2*k] for k in range(w)]);o=np.array([(-1)**k*b[2*k+1] for k in range(w)]);s=o[(np.arange(w)+(w-1)//2)%w];e=np.zeros(w,dtype=np.int64);e[0]=1
 rows=np.array([s,s,r+e,r-e]);assert np.all(abs(rows)==1)
 assert all(np.array_equal(row,row[(-np.arange(w))%w])for row in rows)
 paf=[int(np.sum(rows*np.roll(rows,k,axis=1)))for k in range(w)]
 assert paf==[4*w]+[0]*(w-1)
 # Symmetric circulants commute, so all six amicability identities follow;
 # also check each cyclic product coefficient against its adjoint explicitly.
 amicable=[]
 for i in range(4):
  for j in range(i):
   c=[int(np.sum(rows[i]*np.roll(rows[j],k)))for k in range(w)]
   assert c==[c[-k%w]for k in range(w)];amicable.append([i,j])
 rec=dict(schema='literal-Turyn-repeated-member-finite-witness-v1',q=q,w=w,field='Fq[alpha]/(alpha^2-d)',nonresidue=d,primitive_generator=list(g),generator_order=order,generator_order_prime_factors=factors,
  generator_power_w=list(denominator),b=b.tolist(),r=r.tolist(),o=o.tolist(),s=s.tolist(),literal_rows=rows.tolist(),
  row_sums=rows.sum(axis=1).tolist(),all_entries_signs=True,all_rows_symmetric=True,equal_members=[0,1],all_summed_cyclic_PAFs=paf,
  all_pairwise_amicability_coefficients_checked=6*w,full_Williamson_Gram_identity_verified=True,
  rows_int8_sha256=hashlib.sha256(rows.astype(np.int8).tobytes()).hexdigest(),seconds=time.monotonic()-started,
  primary_formula_url='https://github.com/jeff-kline/hadamard-order-15896/blob/v0.1.0/paper/main.tex',primary_formula_location='Appendix A, Four circulant rows and their paired tiles',
  classical_attribution='R.J.Turyn, An infinite class of Williamson matrices, J.Combin.TheoryA12(1972),319-321',
  scope='Known finite WT input with two equal members; not a new ingredient or endpoint claim.')
 p=ROOT/f'Turyn-WT{w}-repeated-verified.json';p.write_text(json.dumps(rec,indent=2)+'\n')
 print({k:v for k,v in rec.items() if k not in ['b','r','o','s','literal_rows','all_summed_cyclic_PAFs']})
 return rows
if __name__=='__main__':
 for q in [661,1093,313,673,937,1033,1069]:construct(q)
