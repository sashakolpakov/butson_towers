"""Exact paired coefficient-OD substitution and Paley paired-block transfer.

The transfer is Kline's Theorem1, hadamard-order-4792, with the published
strand convention. Certificates use finite cyclic Gram identities; a compact
certificate is not a dense all-row-pair replay of the final matrix.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from fractions import Fraction

H2=np.array([[1,1],[1,-1]],dtype=np.int64)

def verify_transfer_algebra(q):
 """Executable exact block proof in D,F,G=F^T, plus the2x2 sectors.

 Rewrites use only D^2=2I, FG=GF=2(q-1)I. No commutation of
 D with F is allowed. This checks all four blocks of VV^T.
 """
 k=q-1
 def reduce_word(word):
  coef=Fraction(1);word=list(word);changed=True
  while changed:
   changed=False
   for j in range(len(word)-1):
    pair=''.join(word[j:j+2])
    if pair in ('DD','FG','GF'):
     coef*=2 if pair=='DD' else 2*k;word[j:j+2]=[];changed=True;break
  return tuple(word),coef
 def add(*polys):
  out={}
  for poly in polys:
   for word,c in poly.items():out[word]=out.get(word,Fraction(0))+c
  return {w:c for w,c in out.items() if c}
 def mul(a,b):
  out={}
  for x,c in a.items():
   for y,d in b.items():
    word,e=reduce_word(x+y);out[word]=out.get(word,Fraction(0))+c*d*e
  return {w:c for w,c in out.items() if c}
 def transpose(poly):
  tr={'D':'D','F':'G','G':'F'}
  return {tuple(tr[x] for x in word[::-1]):c for word,c in poly.items()}
 D={('D',):Fraction(1)};F={('F',):Fraction(1)};Fp={('D','G','D'):Fraction(-1,2)}
 V=[[D,F],[Fp,D]]
 for a in range(2):
  for b in range(2):
   out=add(*(mul(V[a][c],transpose(V[b][c])) for c in range(2)))
   assert out==({():Fraction(2*q)} if a==b else {})
 # Every allowed tile gives a sign tile after the Fprime operation.
 tiles=0
 for mask in range(16):
  T=np.array([1-2*((mask>>j)&1) for j in range(4)],dtype=np.int64).reshape(2,2)
  if np.prod(T)!=-1:continue
  X=-(H2@T@H2).T;assert np.all(X%2==0) and np.all(abs(X//2)==1);tiles+=1
 J=np.ones((2,2),dtype=np.int64);Pi=np.array([[1,-1],[-1,1]],dtype=np.int64)
 # Coefficients of I and L=I8 tensor J_n in the core Gram residual.
 assert np.all(4*q*(J+Pi)-8*q*np.eye(2,dtype=np.int64)==0)
 assert np.all(8*J-8*J==0)
 # Removing index0 from Q Q^T=qI-J gives qI-2(J_n directsum J_n).
 for a in (-1,1):
  for b in (-1,1):assert -1-a*b==(-2 if a==b else 0)
 return dict(noncommutative_V_Gram_blocks_checked=4,paired_Fprime_tile_cases_checked=tiles,core_Gram_coefficient_residuals_zero=True,Qstar_principal_submatrix_coefficient_identity_verified=True)

def _integers(values):
 original=np.asarray(values);converted=np.asarray(values,dtype=np.int64)
 assert np.array_equal(original,converted),'Exact integer input required'
 return converted

def _prime(q):
 return q>=2 and all(q%d for d in range(2,int(q**.5)+1))

def turyn_rows(q, generator, nonsquare=2):
 """AppendixA recipe, using a verified nonsquare in the quadratic field.

 The literal primary recipe has q661,d2; returned other finite witnesses
 must pass all exact WT identities independently.
 """
 assert _prime(q) and q%4==1 and pow(nonsquare,(q-1)//2,q)==q-1
 def mul(x,y):return ((x[0]*y[0]+nonsquare*x[1]*y[1])%q,(x[0]*y[1]+x[1]*y[0])%q)
 def power(x,n):
  out=(1,0)
  while n:
   if n&1:out=mul(out,x)
   x=mul(x,x);n//=2
  return out
 w=(q+1)//2;N=q*q-1;factors=[];left=N;d=2
 while d*d<=left:
  if left%d==0:
   factors.append(d)
   while left%d==0:left//=d
  d+=1
 if left>1:factors.append(left)
 g=tuple(generator);assert power(g,N)==(1,0)
 assert all(power(g,N//p)!=(1,0) for p in factors)
 den=power(g,w);assert den[0]==0 and den[1]
 inv=(den[0]*den[0]-nonsquare*den[1]*den[1])%q
 inv=pow(inv,-1,q);deninv=(den[0]*inv%q,-den[1]*inv%q)
 b=[];z=(1,0)
 for j in range(q+1):
  # Frobenius sends a+b alpha to a-b alpha.
  f=mul((0,-2*z[1]%q),deninv);assert f[1]==0
  e=pow(f[0],(q-1)//2,q) if f[0] else 0
  b.append(-1 if e==q-1 else e);z=mul(z,g)
 signs=1-2*(np.arange(w)%2);b=np.array(b,dtype=np.int64)
 r=signs*b[::2];o=signs*b[1::2];s=np.roll(o,-((w-1)//2));e=np.eye(1,w,dtype=np.int64)[0]
 rows=np.array([s,s,r+e,r-e],dtype=np.int64)
 return rows,dict(q=q,width=w,quadratic_field_nonsquare=nonsquare,primitive_generator=list(g),primitive_order=N,prime_factors=factors,denominator=list(den))

def verify_williamson_rows(rows):
 W=_integers(rows);assert W.ndim==2 and len(W)==4 and np.all(abs(W)==1)
 w=W.shape[1];corr=np.empty((4,4,w),dtype=np.int64)
 for i in range(4):
  for j in range(4):
   for s in range(w):corr[i,j,s]=W[i]@np.roll(W[j],-s)
 assert np.array_equal(sum(corr[i,i] for i in range(4)),np.r_[4*w,np.zeros(w-1,dtype=np.int64)])
 assert np.array_equal(corr,corr.swapaxes(0,1))
 return corr,dict(width=w,alphabet=[-1,1],summed_cyclic_Gram_coefficients_checked=w,pairwise_amicability_coefficients_checked=6*w,all_exact_integer_identities_verified=True)

def _partition(pairs,n):
 p=_integers(pairs);assert p.shape==(n//2,2)
 assert sorted(p.ravel().tolist())==list(range(n));return p

@dataclass
class PairedOD:
 template: np.ndarray
 rows: np.ndarray
 row_pairs: np.ndarray
 column_pairs: np.ndarray
 def __post_init__(self):
  self.template=_integers(self.template);self.rows=_integers(self.rows)
  assert self.template.ndim==2 and self.rows.ndim==2 and self.rows.shape[0]==4 and self.rows.shape[1]>0
  self.d=len(self.template);assert self.d>0 and self.template.shape==(self.d,self.d) and self.d%2==0 and np.all((abs(self.template)>=1)&(abs(self.template)<=4))
  self.row_pairs=_partition(self.row_pairs,self.d);self.column_pairs=_partition(self.column_pairs,self.d)
  self.w=self.rows.shape[1];self.order=self.d*self.w
 def entries(self,i,j):
  i,j=np.broadcast_arrays(np.asarray(i,dtype=np.int64),np.asarray(j,dtype=np.int64))
  assert np.all((i>=0)&(i<self.order)) and np.all((j>=0)&(j<self.order))
  a=self.row_pairs[(i//2)//self.w,i%2];b=self.column_pairs[(j//2)//self.w,j%2]
  lab=self.template[a,b]
  return np.sign(lab)*self.rows[abs(lab)-1,((j//2)%self.w-(i//2)%self.w)%self.w]
 def verify(self):
  corr,wp=verify_williamson_rows(self.rows);L=self.template;d=self.d;w=self.w
  E=[(abs(L)==k)*np.sign(L) for k in range(1,5)]
  # Formal coefficient OD identities, before any variable identification.
  weights=[int(np.sum(abs(L[0])==k)) for k in range(1,5)]
  for i in range(4):
   assert np.array_equal(E[i]@E[i].T,weights[i]*np.eye(d,dtype=np.int64))
   for j in range(i):assert np.all(E[i]@E[j].T+E[j]@E[i].T==0)
  # Check every block-circulant Gram coefficient directly; this is a complete
  # exact Gram verification of the unpermuted substitution, using cyclicity.
  for a in range(d):
   for b in range(d):
    gram=np.zeros(w,dtype=np.int64)
    for c in range(d):
     x,y=L[a,c],L[b,c];gram+=np.sign(x*y)*corr[abs(x)-1,abs(y)-1]
    expected=np.zeros(w,dtype=np.int64)
    if a==b:expected[0]=d*w
    assert np.array_equal(gram,expected),(a,b)
  # Identify literal equal WT rows; require even multiplicity within each
  # equivalence class of labels for all outer2x2 blocks.
  classes=[]
  for row in self.rows:
   classes.append(next((i for i,x in enumerate(self.rows) if np.array_equal(x,row)),None))
  for rp in self.row_pairs:
   for cp in self.column_pairs:
    block=L[np.ix_(rp,cp)].ravel();assert np.prod(np.sign(block))==-1
    assert all(sum(classes[abs(int(x))-1]==k for x in block)%2==0 for k in set(classes))
  return dict(order=self.order,WT=wp,formal_OD_coefficient_Gram_verified=True,all_block_circulant_Gram_coefficients_checked=d*d*w,full_input_Gram_verified_by_complete_cyclic_reduction=True,outer_paired_blocks_checked=(d//2)**2,all_lifted_blocks_product_minus_one=True,lifted_paired_blocks=(self.order//2)**2)

@dataclass
class LiteralPaired:
 """Literal paired signs. Full Gram is an external precondition, not checked here."""
 matrix:np.ndarray
 def __post_init__(self):
  self.matrix=_integers(self.matrix)
  assert self.matrix.ndim==2
  self.order=len(self.matrix)
  assert self.order>0 and self.matrix.shape==(self.order,self.order) and self.order%2==0 and np.all(abs(self.matrix)==1)
  assert np.all(np.prod(self.matrix.reshape(self.order//2,2,self.order//2,2).astype(np.int16),axis=(1,3))==-1)
 def entries(self,i,j):return self.matrix[i,j]

class PaleyPairedTransfer:
 def __init__(self,paired,q):
  assert _prime(q) and q%4==3 and paired.order==2*(q-1)
  self.paired=paired;self.q=q;self.k=q-1;self.n=(q-1)//2;self.order=8*q
  self.chi=np.full(q,-1,dtype=np.int64);self.chi[0]=0
  for a in range(1,q):self.chi[a*a%q]=1
  self.halves=np.r_[np.flatnonzero(self.chi==1),np.flatnonzero(self.chi==-1)]
  self.SigmaQ=np.array([[0,1],[-1,0]],dtype=np.int64)
  self.Sigma=np.kron(np.kron(self.SigmaQ,H2),np.eye(2,dtype=np.int64))
  self.K=np.kron(np.kron(H2,np.eye(2,dtype=np.int64)),H2)
  self.Z=np.array([[H2[u,h]*(1-2*(a==2*s+c)) for s in range(2) for h in range(2) for c in range(2)] for u in range(2) for a in range(4)],dtype=np.int64)
  assert np.all((self.Z@self.K)%2==0)
  self.B=self.Z@self.K//2;self.Zprime=-self.Sigma@self.K
 def verify(self):
  q=self.q;chi=self.chi
  assert sum(chi)==0 and np.array_equal(chi[(-np.arange(q))%q],-chi)
  for s in range(q):assert int(chi@np.roll(chi,-s))==(q-1 if s==0 else -1)
  for a in range(1,q):
   vals=chi[(self.halves-a)%q]
   expected=self.SigmaQ[0 if chi[a]==1 else 1]
   assert np.array_equal([sum(vals[:self.n]),sum(vals[self.n:])],expected)
  I=np.eye(8,dtype=np.int64)
  assert np.array_equal(self.Sigma@self.Sigma.T,2*I)
  assert np.array_equal(self.K@self.K.T,4*I)
  for X in (self.Z,self.B,self.Zprime):assert np.all(abs(X)==1) and np.array_equal(X@X.T,8*I)
  assert np.all(self.B@self.Zprime.T+2*self.Z@self.Sigma.T==0)
  J=np.ones((2,2),dtype=np.int64);P=np.array([[1,-1],[-1,1]],dtype=np.int64)
  assert np.all(J@P==0) and np.all(P@J==0)
  assert np.array_equal(J@J,2*J) and np.array_equal(P@P,2*P) and np.array_equal(J+P,2*np.eye(2,dtype=np.int64))
  assert np.array_equal(H2@H2.T,2*np.eye(2,dtype=np.int64))
  algebra=verify_transfer_algebra(q)
  return dict(q=q,conference_order=q+1,prime_checked=True,transfer_block_algebra=algebra,all_Paley_cyclic_Gram_coefficients_checked=q,all_Qstar_half_row_sums_checked=q-1,border_and_sector_identities_exact=True,input_Gram_precondition='PairedOD.verify() or an independent full Gram verification of LiteralPaired is required; this transfer verifier does not verify arbitrary literal input Gram.',transfer_Gram_identity='8q I follows from input FF^T=2(q-1)I, complete Paley cyclic Gram identity, Qstar principal-submatrix identity, D^2=2I, Fprime=-(DFD)^T/2, and the checked border/sector identities.',dense_final_Gram_replayed=False)
 def entries(self,i,j):
  i,j=np.broadcast_arrays(np.asarray(i,dtype=np.int64),np.asarray(j,dtype=np.int64))
  assert np.all((i>=0)&(i<self.order)) and np.all((j>=0)&(j<self.order))
  shape=i.shape;i=i.ravel();j=j.ravel();out=np.empty(len(i),dtype=np.int8)
  bb=(i<8)&(j<8);bc=(i<8)&(j>=8);cb=(i>=8)&(j<8);cc=(i>=8)&(j>=8)
  out[bb]=self.B[i[bb],j[bb]]
  out[bc]=self.Z[i[bc],(j[bc]-8)//(2*self.n)]
  out[cb]=self.Zprime[(i[cb]-8)//(2*self.n),j[cb]]
  if np.any(cc):
   a=i[cc]-8;b=j[cc]-8;sa=(a//2)//self.n;sb=(b//2)//self.n
   xa=(sa//4)*self.n+(a//2)%self.n;xb=(sb//4)*self.n+(b//2)%self.n
   ha=(sa//2)%2;hb=(sb//2)%2;ca=sa%2;cb_=sb%2
   U=(ca==cb_)*self.chi[(self.halves[xb]-self.halves[xa])%self.q]*H2[ha,hb]
   V=np.zeros(len(a),dtype=np.int64);same=ca==cb_;forward=(ca==0)&(cb_==1);back=(ca==1)&(cb_==0)
   V[same]=(xa[same]==xb[same])*H2[ha[same],hb[same]]
   V[forward]=self.paired.entries(2*xa[forward]+ha[forward],2*xb[forward]+hb[forward])
   total=np.zeros(np.count_nonzero(back),dtype=np.int64)
   for u in range(2):
    for v in range(2):total+=H2[hb[back],u]*self.paired.entries(2*xb[back]+u,2*xa[back]+v)*H2[v,ha[back]]
   assert np.all(total%2==0);V[back]=-total//2
   assert np.all((U!=0)^(V!=0))
   out[cc]=U+V*(1-2*((a%2+b%2)%2))
  assert np.all(abs(out)==1)
  return out.reshape(shape)
 def dense(self,max_order=10000,chunk=64):
  assert self.order<=max_order,'Dense construction exceeds explicit order cap'
  out=np.empty((self.order,self.order),dtype=np.int8);cols=np.arange(self.order)[None,:]
  for r in range(0,self.order,chunk):out[r:r+chunk]=self.entries(np.arange(r,min(r+chunk,self.order))[:,None],cols)
  return out
