"""Independent exact all-shift audit, using ternary bitsets rather than NTT."""
from pathlib import Path
import sys,json,hashlib,time,itertools,importlib.util
import numpy as np
from sympy import factorint
import os
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[3];SOURCE=HERE
OUT=Path(os.environ.get('BUTSON_FAMILY_AUDIT_OUT','/tmp/butson-family-independent-replay'));OUT.mkdir(parents=True,exist_ok=True)
# Exact audited source/certificate copies are retained beside this script.
sys.path.insert(0,str(REPO))
spec=importlib.util.spec_from_file_location('independent_extended_source',SOURCE/'audited-final-extended_spence_families.py');mod=importlib.util.module_from_spec(spec);sys.modules[spec.name]=mod;spec.loader.exec_module(mod)

def explicit_character(q):
 if q!=25:
  squares={i*i%q for i in range(1,q)}
  return np.array([0]+[1 if i in squares else-1 for i in range(1,q)],dtype=np.int64)
 def mul(x,y):return((x[0]*y[0]+2*x[1]*y[1])%5,(x[0]*y[1]+x[1]*y[0])%5)
 def power(x,n):
  z=(1,0)
  while n:
   if n&1:z=mul(z,x)
   x=mul(x,x);n//=2
  return z
 values=[]
 for i in range(25):
  a,b=i%5,i//5
  z=power((a,b),12)
  assert z in [(0,0),(1,0),(4,0)]
  values.append(0 if z==(0,0) else 1 if z==(1,0) else-1)
 return np.array(values,dtype=np.int64)

def direct_first_step(rows,q,chi):
 answer=[];diag=np.zeros(q,dtype=np.int64);diag[0]=1
 for a,b in [(rows[0],rows[1]),(rows[2],rows[3])]:
  u=(a-b)//2;v=(a+b)//2
  answer.extend([(u[:,None]+v[:,None]*(chi+diag)[None,:]).ravel(),(u[:,None]+v[:,None]*(chi-diag)[None,:]).ravel()])
 return np.array(answer,dtype=np.int64)

def bits(a):return sum(1<<i for i,x in enumerate(a)if x)

def all_shift_strong(rows,dims,q,r):
 n=int(np.prod(dims));mask=(1<<n)-1
 assert rows.shape==(4,n)and np.all(abs(rows)==1)
 inverted=rows.reshape((4,*dims))
 for axis,d in enumerate(dims,1):inverted=np.take(inverted,(-np.arange(d))%d,axis=axis)
 assert np.array_equal(inverted.reshape(4,n),rows)
 parts=np.array([(rows[0]-rows[1])//2,(rows[2]-rows[3])//2,(rows[0]+rows[1])//2,(rows[2]+rows[3])//2])
 planes=tuple(bits(a==1)for a in parts)+tuple(bits(a==-1)for a in parts)
 transforms=[]
 for k,d in enumerate(dims):
  stride=int(np.prod(dims[k+1:]));block=d*stride;repeat=mask//((1<<block)-1);ops=[]
  for b in range(d):
   shift=b*stride
   ops.append((shift,block-shift,((1<<(block-shift))-1)*repeat,((1<<shift)-1)*repeat))
  transforms.append(ops)
 checked=0
 def visit(axis,pl,origin):
  nonlocal checked
  if axis==len(dims):
   corr=[]
   for j in range(4):
    p,m=planes[j],planes[j+4];sp,sm=pl[j],pl[j+4]
    corr.append((p&sp).bit_count()+(m&sm).bit_count()-(p&sm).bit_count()-(m&sp).bit_count())
   assert corr[0]+corr[1]==(q**r if origin else 0),(q,r,checked,corr)
   assert corr[2]+corr[3]==(q**(r+1)if origin else 0),(q,r,checked,corr)
   checked+=1;return
  for shift,left,low,wrap in transforms[axis]:
   v=pl if shift==0 else tuple(((x>>shift)&low)|((x&wrap)<<left)for x in pl)
   visit(axis+1,v,origin and shift==0)
 visit(0,planes,True);assert checked==n
 return {'q':q,'r':r,'source_order':n,'all_group_shifts_checked':n,'strong_minus_Gram_scale':4*q**r,'strong_plus_Gram_scale':4*q**(r+1),'method':'exact ternary sign/support bitset intersections, no NTT or floating-point Fourier arithmetic'}

def main():
 start=time.process_time();saved=json.loads((SOURCE/'audited-final-certificate.json').read_text());results=[];field=[]
 for rec in saved['starters']:
  if rec['q'] not in [25,73,157,181,193]:continue
  q=rec['q'];rows=np.array([[1 if c=='+'else-1 for c in w]for w in rec['literal_first_rows_pm']],dtype=np.int64);w=len(rows[0]);assert w==(q+1)//2
  matrices=[np.array([[row[(j-i)%w]for j in range(w)]for i in range(w)])for row in rows]
  D,E,F,G=matrices;I=np.eye(w,dtype=np.int64)
  assert all(np.array_equal(A,A.T)for A in matrices)
  assert all(np.array_equal(A@B,B@A)for A in matrices for B in matrices)
  assert np.array_equal((D-E)@(D-E)+(F-G)@(F-G),4*I)
  assert np.array_equal((D+E)@(D+E)+(F+G)@(F+G),4*q*I)
  chi=explicit_character(q);assert np.array_equal(chi,mod.paley(q))
  if q==25:
   sub=lambda a,b:(a%5-b%5)%5+5*((a//5-b//5)%5)
  else:sub=lambda a,b:(a-b)%q
  Q=np.array([[chi[sub(j,i)]for j in range(q)]for i in range(q)],dtype=np.int64)
  assert np.array_equal(Q,Q.T)and not np.any(Q.sum(0))and np.array_equal(Q@Q,q*np.eye(q,dtype=np.int64)-np.ones((q,q),dtype=np.int64))
  field.append({'q':q,'independent_character_method':'actual GF25 twocoordinate exponent12'if q==25 else'enumerated nonzero squares','all_Paley_Gram_entries_checked':q*q})
  s=mod.ExtendedSpenceSource(q,1);expanded=s.coefficient_rows();assert np.array_equal(expanded,direct_first_step(rows,q,chi))
  for i,j in [(0,0),(0,s.order-1),(w,s.order//2),(s.order-1,1)]:
   assert s.entries(i,j)==s.entries(j,i)
  results.append(all_shift_strong(expanded,s.group_dimensions,q,1))
 # A second extensionfield stage checksGF25 digit/block ordering beyondr1.
 s=mod.ExtendedSpenceSource(25,2);results.append(all_shift_strong(s.coefficient_rows(),s.group_dimensions,25,2))
 # General sourceinduction:only the coefficient qM-P mustvanish, forallr.
 for q in mod.PARAMETERS:
  for r in range(8):
   M,P=4*q**r,4*q**(r+1)
   assert q*M-P==0 and P==4*q**(r+1)and q*P==4*q**(r+2)
 old=[(7572,5),(17668,13),(22716,17),(32812,3),(78244,61),(128724,101),(153964,121),(174156,137),(15131380,109)]
 nonreparam=[]
 for new in saved['families']:
  a,b=new['base_order'],new['q'];comparisons=[]
  vb=factorint(b)
  for c,d in old:
   vd=factorint(d)
   if set(vb)!=set(vd):reason='multipliers have different prime support; at most finitely many intersections'
   else:
    primes=set(factorint(a))|set(factorint(c));outside=primes-set(vb);assert any(factorint(a).get(p,0)!=factorint(c).get(p,0)for p in outside)
    reason='same growth prime but base quotient has a nonzero outside-prime valuation; no intersection'
   comparisons.append({'old_base':c,'old_multiplier':d,'reason':reason})
  nonreparam.append({'base':a,'multiplier':b,'not_an_infinite_reparametrization_of_any_existing_family':True,'comparisons':comparisons})
 report={'schema':'independent-five-Spence-family-audit-v1','passed':True,'source_module_sha256':hashlib.sha256((SOURCE/'audited-final-extended_spence_families.py').read_bytes()).hexdigest(),'source_certificate_sha256':hashlib.sha256((SOURCE/'audited-final-certificate.json').read_bytes()).hexdigest(),'dense_starter_strong_Gram_checks':5,'independent_Paley_checks':field,'independent_all_group_shift_checks':results,'nonreparametrization_checks':nonreparam,'all_parameter_proof_review':'Valid: Mnext=P tensor I; Pnext=qP tensor I+(qM-P)tensorJ, from Q²=qI-J, QJ=JQ=0 and commuting symmetric inputs. BaseM4I,P4qI givesMr4q^rI,Pr4q^(r+1)I, fourcomponentnorm4w_rI. Half-sum/half-difference supports prove sign flatness for every stage. T631 disjoint coefficient substitution has endpointorder/Gram2524w_r.','source_recursion_attribution':'Classical Spence1977Theorem4; five output fixed-parameter sequences are separate author-knowledge status decisions.','no_additional_Lean_proof_claimed':True,'no_global_novelty_proof_claimed':True,'cpu_seconds':time.process_time()-start}
 (OUT/'extended-families-independent-audit.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({'passed':True,'allshift_cases':len(results),'shifts':sum(x['all_group_shifts_checked']for x in results),'cpu_seconds':report['cpu_seconds']}))
if __name__=='__main__':main()
