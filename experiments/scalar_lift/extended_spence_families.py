"""Eight additional exact Spence-source/T631 families.

The recurrence is classical. These source proofs certify every nonnegative
stage by the displayed strong-norm induction. Family/order novelty is a
separate dated primary-source decision. Existing family modules are unchanged.
"""
from dataclasses import dataclass
from functools import cache
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from experiments.scalar_lift import williamson_spence_family as old
from experiments.scalar_lift.paired_od import turyn_rows
from experiments.scalar_lift.williamson_scalar_endpoints import verified_t_design,ImplicitScalarEndpoint,group_algebra_description

PARAMETERS={25:(5,2),73:(73,1),157:(157,1),181:(181,1),193:(193,1),233:(233,1),10301:(10301,1),30757:(30757,1)}
SMALL_REPLAY_PARAMETERS=(25,73,157,181,193,233)
ROOT=old.ROOT
require=old.require
integer=old.integer

def sha(data):return hashlib.sha256(data).hexdigest()

def _prime_factors(n):
 result=[];d=2
 while d*d<=n:
  if n%d==0:
   result.append(d)
   while n%d==0:n//=d
  d+=1
 if n>1:result.append(n)
 return result

def _prime_recipe(q):
 d=next(a for a in range(2,q)if pow(a,(q-1)//2,q)==q-1)
 def mul(x,y):return((x[0]*y[0]+d*x[1]*y[1])%q,(x[0]*y[1]+x[1]*y[0])%q)
 def power(x,n):
  a=(1,0)
  while n:
   if n&1:a=mul(a,x)
   x=mul(x,x);n//=2
  return a
 factors=_prime_factors(q*q-1)
 g=next((a,1)for a in [2,0,1]+list(range(3,q))if all(power((a,1),(q*q-1)//p)!=(1,0)for p in factors))
 rows,field=turyn_rows(q,g,d)
 return rows,dict(recipe='Classical repeated-member Turyn quadruple (s,s,h+e,h-e)',field=field,primary='https://doi.org/10.1016/0097-3165(72)90095-7',literal_recipe_reference='https://github.com/jeff-kline/hadamard-order-15896/blob/v0.1.0/paper/main.tex')

def cyclic_square_sum(rows,expected,residual_bound):
 """All cyclic Gram coefficients, exact integer NTT with a strict bound."""
 rows=np.asarray(rows,dtype=np.int64);expected=np.asarray(expected,dtype=np.int64)
 require(rows.ndim==2 and rows.shape[1]==len(expected),'cyclic norm dimensions differ')
 n=rows.shape[1];require(np.array_equal(rows,rows[:,(-np.arange(n))%n]),'cyclic source is not self-adjoint')
 require(0<residual_bound<old.MODULUS,'integer residual bound exceeds exact modulus')
 length=1<<(2*n-2).bit_length();require(length<=1<<23,'cyclic NTT size bound')
 padded=np.zeros((len(rows),length),dtype=np.int64);padded[:,:n]=rows
 transformed=old.ntt(padded)
 frequency=np.sum(transformed*transformed%old.MODULUS,axis=0)%old.MODULUS
 coefficients=old.ntt(frequency[None,:],inverse=True)[0]
 require(not np.any(coefficients[2*n-1:]),'linear-convolution padding alias')
 folded=coefficients[:n].copy()
 folded[:n-1]=(folded[:n-1]+coefficients[n:2*n-1])%old.MODULUS
 require(np.array_equal(folded,expected%old.MODULUS),'complete exact cyclic Gram failed')
 return dict(cyclic_coefficients_checked=n,method='Exact integer NTT then cyclic folding',modulus=old.MODULUS,NTT_length=length,strict_absolute_integer_residual_bound=residual_bound,integer_Gram_identity_verified=True)

@cache
def starter(q):
 q=integer(q,'q');require(q in PARAMETERS,'unsupported additional family parameter')
 if q==25:
  source=ROOT/'experiments/scalar_lift/williamson_inputs.json'
  record=next(r for r in json.loads(source.read_text())['entries']if r['order']==13)
  raw=np.array([[1 if c=='+' else -1 for c in word]for word in record['first_rows_pm']],dtype=np.int64)
  rows=raw*np.array([-1,1,-1,-1],dtype=np.int64)[:,None]
  origin=dict(recipe='Signed retained WT13 strong starter',path=str(source.relative_to(ROOT)),source_sha256=sha(source.read_bytes()),channel_permutation=[0,1,2,3],channel_signs=[-1,1,-1,-1])
 else:rows,origin=_prime_recipe(q)
 w=rows.shape[1]
 require(w==(q+1)//2 and np.all(abs(rows)==1) and np.array_equal(rows,rows[:,(-np.arange(w))%w]),'symmetric sign starter failed')
 expected=np.zeros(w,dtype=np.int64);expected[0]=4*w
 wt=cyclic_square_sum(rows,expected,8*w)
 minus=np.array([rows[0]-rows[1],rows[2]-rows[3]],dtype=np.int64)
 require(not np.any(minus[:,1:]) and int(np.sum(minus[:,0]**2))==4,'strong identity-supported minus norm failed')
 # All components are symmetric circulants, hence commute. M0=4I by the
 # literal difference above; P0=2*sum(Aj^2)-M0=(8w-4)I=4qI exactly.
 require(8*w-4==4*q,'strong plus scale failed')
 proof=dict(q=q,order=w,origin=origin,WT_exact=wt,literal_first_rows_pm=[''.join('+' if int(c)==1 else '-' for c in row)for row in rows],literal_int8_sha256=sha(rows.astype(np.int8).tobytes()),strong_minus_Gram_scale=4,strong_plus_Gram_scale=4*q,identity_supported_difference_coefficients=minus[:,0].tolist(),full_starter_Grams_verified_by_exact_cyclic_reduction=True,commutation_proof='All four components are circulants; literal inverse symmetry makes them self-adjoint.',dense_starter_allocation_performed=False)
 rows.setflags(write=False)
 return rows,proof

def field_subtract(q,a,b):
 p,e=PARAMETERS[q]
 if e==1:return(a-b)%p
 return(a%p-b%p)%p+p*((a//p-b//p)%p)

def character(q,a):
 if a==0:return 0
 p,e=PARAMETERS[q]
 norm=a if e==1 else((a%p)**2-2*(a//p)**2)%p
 v=pow(int(norm),(p-1)//2,p)
 require(v in(1,p-1),'quadratic character left signs')
 return 1 if v==1 else -1

@cache
def paley_data(q):
 require(q in PARAMETERS,'unsupported finite field')
 p,e=PARAMETERS[q]
 require(e==1 or (p,e)==(5,2),'unverified field model')
 if e==2:require(pow(2,(p-1)//2,p)==p-1,'quadratic modulus reducible')
 row=np.array([character(q,a)for a in range(q)],dtype=np.int64)
 require(not np.any(row.sum()) and row[0]==0 and np.all(abs(row[1:])==1),'Paley character palette/sum failed')
 if e==1:
  expected=np.full(q,-1,dtype=np.int64);expected[0]=q-1
  proof=cyclic_square_sum(row[None,:],expected,2*q)
  proof.update(full_Paley_Gram_verified=True,dense_Paley_allocation_performed=False,full_Paley_Gram_entries_implied=q*q)
 else:
  Q=np.array([[row[field_subtract(q,j,i)]for j in range(q)]for i in range(q)],dtype=np.int64)
  require(np.array_equal(Q,Q.T) and not np.any(Q.sum(axis=1)) and np.array_equal(Q@Q,q*np.eye(q,dtype=np.int64)-np.ones((q,q),dtype=np.int64)),'full GF25 Paley identities failed')
  proof=dict(method='Direct complete GF25 matrix identities over the two-coordinate additive group',full_Paley_Gram_verified=True,dense_Paley_allocation_performed=True,dense_Paley_order=q,full_Paley_Gram_entries_checked=q*q)
 row.setflags(write=False)
 return row,proof

def paley(q):return paley_data(q)[0]

@dataclass(frozen=True)
class ExtendedSpenceSource:
 q:int
 r:int
 def __post_init__(self):
  q,r=integer(self.q,'q'),integer(self.r,'r');require(q in PARAMETERS and r>=0,'supported q and nonnegative stage required')
  object.__setattr__(self,'q',q);object.__setattr__(self,'r',r);starter(q);paley(q)
 @property
 def order(self):return(self.q+1)//2*self.q**self.r
 @property
 def group_dimensions(self):
  p,e=PARAMETERS[self.q];return((self.q+1)//2,)+(p,)*(e*self.r)
 def entries(self,i,j):
  i,j=integer(i,'row'),integer(j,'column');require(0<=i<self.order and 0<=j<self.order,'source index out of range')
  labels=[]
  for _ in range(self.r):
   i,a=divmod(i,self.q);j,b=divmod(j,self.q);labels.append((field_subtract(self.q,b,a),a==b))
  rows,_=starter(self.q);v=tuple(map(int,rows[:,(j-i)%rows.shape[1]]))
  for delta,diagonal in reversed(labels):
   chi=int(paley(self.q)[delta]);out=[]
   for a,b in(v[:2],v[2:]):
    u,t=(a-b)//2,(a+b)//2;out.extend((u+t*(chi+diagonal),u+t*(chi-diagonal)))
   v=tuple(out)
  require(all(x in(-1,1)for x in v),'recursive entry left signs');return v
 def entry(self,channel,i,j):
  channel=integer(channel,'channel');require(0<=channel<4,'bad source channel');return self.entries(i,j)[channel]
 def row(self,channel,i):return np.fromiter((self.entry(channel,i,j)for j in range(self.order)),dtype=np.int8,count=self.order)
 def coefficient_rows(self):return np.array([self.entries(0,j)for j in range(self.order)],dtype=np.int64).T

def endpoint(q,r=0):
 coefficients,_=verified_t_design(631);return ImplicitScalarEndpoint(coefficients,ExtendedSpenceSource(q,r))

def finite_member(q,r=1):
 s=ExtendedSpenceSource(q,r);volume=math.prod(2*n-1 for n in s.group_dimensions)
 require(volume<=1<<23 and 8*s.order<old.MODULUS,'finite NTT replay bound exceeded')
 rows=s.coefficient_rows();norms=old.exact_group_norms(rows,s.group_dimensions,q,r)
 indices=sorted({0,1,s.order//2,s.order-1})
 for i in indices:
  for j in indices:
   a,b=np.unravel_index(i,s.group_dimensions),np.unravel_index(j,s.group_dimensions);difference=0
   for x,y,n in zip(a,b,s.group_dimensions,strict=True):difference=difference*n+int((y-x)%n)
   require(s.entries(i,j)==tuple(map(int,rows[:,difference]))and s.entries(i,j)==s.entries(j,i),'source group-index convention failed')
 # Full endpoint norm follows from the unchanged complete T631 design and
 # the exact self-adjoint group source norm. Entry controls are supplementary.
 h=endpoint(q,r);samples=[0,1,s.order,h.order//2,h.order-1]
 values=[[h.entry(i,j)for j in samples]for i in samples]
 require(all(v in(-1,1)for row in values for v in row),'endpoint sign entry failed')
 return dict(q=q,r=r,source_order=s.order,source_group_dimensions=list(s.group_dimensions),source_coefficient_rows_int8_sha256=sha(rows.astype(np.int8).tobytes()),complete_source_norm_checks=norms,endpoint_order=h.order,endpoint_Gram_scale=h.order,full_endpoint_Gram_verified_algebraically=True,endpoint_Gram_proof='The full exact T631 coefficient-design identities, complete commuting self-adjoint group-source norm and disjoint signed supports give H H^T=2524*w I and sign entries.',endpoint_entry_indices=samples,endpoint_entry_values=values,dense_endpoint_allocated=False,finite_order_novelty_inferred=False)

def certificate():
 return dict(schema='eight-additional-Spence-source-families-v1',implementation_sha256=sha(Path(__file__).read_bytes()),original_recurrence_implementation_sha256=sha(Path(old.__file__).read_bytes()),prime_Turyn_implementation_sha256=sha(Path(__import__(turyn_rows.__module__,fromlist=['x']).__file__).read_bytes()),primary_recurrence='https://doi.org/10.1017/S1446788700020255',uniform_mathematical_theorem={'order':'1262*(q+1)*q^r','domain':'Every odd prime power q congruent1mod4 and every integer r>=0','input_theorem':'Classical Turyn supplies symmetric circulants X+I,X-I,Y,Y of order(q+1)/2; reorder to(Y,Y,X+I,X-I).','strong_base_proof':'The classical WT norm gives X^2+Y^2=qI; hence M0=4I,P0=4qI.','primary_input_reference':'https://ajc.maths.uq.edu.au/pdf/69/ajc_v69_p349.pdf','primary_input_location':'Theorem2 and Lemma1, printedp352','executable_scope':'Eight fixed q values; uniform theorem is a mathematical consequence of the cited general input theorem and the exact recurrence, not a finite-census inference.','counting_scope':'The uniform umbrella subsumes all Spence specializations; it is not an additional explicitly counted family.'},all_parameter_proof={'range':'every integer r>=0','base':'M0=4I,P0=4qI','step':'Mnext=P tensor I; Pnext=qP tensor I+(qM-P) tensor J','inductive_identity':'Mr=4q^r I,Pr=4q^(r+1) I','source_norm':'sum A_j^2=(Mr+Pr)/2=4*((q+1)/2)*q^r I','flatness':'For each paired sign entry, exactly one half-sum/half-difference is nonzero; I and Q have disjoint diagonal supports.','commutation':'Inherited from commuting symmetric source components and the commuting symmetric matrices I,J,Q.','final_order':'2524*((q+1)/2)*q^r','recurrence_priority':'Classical Spence source recurrence; novelty of output families assessed separately.'},families=[dict(q=q,base_order=1262*(q+1),endpoint_order_formula=f'{1262*(q+1)}*{q}^r',parameter_range='all integers r>=0',proof_assistant_checked=False)for q in PARAMETERS],starters=[starter(q)[1]for q in PARAMETERS],Paley_fields=[dict(q=q,p=PARAMETERS[q][0],degree=PARAMETERS[q][1],field='GF(5)[u]/(u^2-2)'if q==25 else f'GF({q})',character_first_row=paley(q).tolist(),complete_exact_Paley_verification=paley_data(q)[1])for q in PARAMETERS],first_expanded_members=[finite_member(q)for q in SMALL_REPLAY_PARAMETERS],large_parameter_implicit_controls=[dict(q=q,stage=12,source_order=ExtendedSpenceSource(q,12).order,entry_indices=[0,ExtendedSpenceSource(q,12).order-1],entry_values=list(ExtendedSpenceSource(q,12).entries(0,ExtendedSpenceSource(q,12).order-1)),finite_expansion_materialized=False,finite_group_census_claimed=False,all_parameter_structural_Gram_proof=True)for q in (10301,30757)])

def main(argv=None):
 import argparse
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--output',type=Path)
 parser.add_argument('--q',type=int,choices=PARAMETERS)
 parser.add_argument('--r',type=int,default=1)
 parser.add_argument('--entry',nargs=3,type=int,metavar=('CHANNEL','ROW','COLUMN'))
 args=parser.parse_args(argv)
 if args.entry is not None:
  require(args.q is not None,'--entry requires --q')
  print(ExtendedSpenceSource(args.q,args.r).entry(*args.entry));return
 result=certificate()
 if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({'families':result['families'],'first_expanded_orders':[x['endpoint_order']for x in result['first_expanded_members']],'large_first_expansions_materialized':False}))

if __name__=='__main__':main()
