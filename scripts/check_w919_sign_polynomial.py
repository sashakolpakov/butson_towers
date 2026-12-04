"""Literal unsigned equality counts; no search engine imports."""
from pathlib import Path
import argparse
import json
import random
import numpy as np
p,m,mu,n=919,54,148,17
index=np.full(p,-1,dtype=np.int64); phase=np.zeros(p,dtype=np.int64)
seen={0};orbits=[]
for r in range(1,p):
 if r in seen:continue
 orbit=[];x=r
 for k in range(m):
  assert x not in seen
  seen.add(x);index[x]=len(orbits);phase[x]=k%3;orbit.append(x);x=x*mu%p
 assert x==r
 orbits.append(orbit)
assert len(orbits)==n and len(seen)==p
shifts=[o[0] for o in orbits]
def literal(bits):
 axes=np.array([1]+[(bits>>(2*i))&3 for i in range(16)],dtype=np.int64)
 aa=axes[index];aa=np.where(aa==0,0,1+(aa-1+phase)%3)
 aa[0]=-99
 mask=0
 for i,s in enumerate(shifts):
  E=int(np.count_nonzero(aa==np.roll(aa,-s)))
  assert E%2==1
  mask|=(((E+1)//2)&1)<<i
 return mask
C=literal(0);L=[literal(1<<i)^C for i in range(32)];Q=[[0]*32 for _ in range(32)]
for i in range(32):
 for j in range(i):Q[i][j]=Q[j][i]=literal((1<<i)|(1<<j))^C^L[i]^L[j]
rng=random.Random(271919);samples=[]
for _ in range(1024):
 value=rng.getrandbits(32);got=C
 for i in range(32):
  if value>>i&1:
   got^=L[i]
   for j in range(i):
    if value>>j&1:got^=Q[i][j]
 assert got==literal(value)
 j=rng.randrange(32);deriv=L[j]
 for k in range(32):
  if value>>k&1:deriv^=Q[j][k]
 assert literal(value)^literal(value^(1<<j))==deriv
 if len(samples)<16:samples.append({'bits':value,'negative_mask':got})
report={'p':p,'m':m,'mu':mu,'first_axis':1,'free_bit_order':'bits2i,2i+1 give axis i+1','constant':C,'linear':L,'quadratic':Q,'literal_high_bit_samples_and_derivatives_checked':1024,'samples':samples,'scope':'Literal all-residue unsigned equality counts, independent of compressed search engines. Equality is quadratic, so 529 coefficient probes determine the forced-sign map.'}
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--check',type=Path)
parser.add_argument('--output',type=Path)
args=parser.parse_args()
if args.check:
 saved=json.loads(args.check.read_text())
 for key in ('p','m','mu','constant','linear','quadratic'):
  assert saved[key]==report[key], key+' differs from literal reconstruction'
if args.output:
 args.output.write_text(json.dumps(report,indent=2)+'\n')
print('529 literal coefficient probes and 1024 spread high-bit values/derivatives agree.')
