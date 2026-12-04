"""All coarse profiles for the stated q6/C2xC3xC8 H2876 cell.

Completeness only at quotient-Q coset sums. Each block is symmetric onQ.
Equivalences used: block negation, shiftby3, and permutationof4blocks.
"""
from pathlib import Path
import hashlib,itertools,json,math
from collections import defaultdict,Counter
n=2876;weights=[1,8,8,3,24,24,3,24,24]
choices=Counter(sum((1-2*((bits>>i)&1))*w for i,w in enumerate(weights)) for bits in range(512))
B=sorted(s for s in choices if abs(s)<=11)

def roll(t,k):return tuple(t[(j-k)%6] for j in range(6))
def canonical(t):
 options=[]
 for s in [t,tuple(-x for x in t)]:
  if sum(s)<0:continue
  options.extend([tuple(s),roll(s,3)])
 return min(options)
def spectrum(t):
 a,b,c,d,e,f=t;assert b==f and c==e
 u=a-d+b-c;v=a+d-b-c;w=a-d-2*b+2*c
 return sum(t)**2,u*u,v*v,w*w
rows={}
for a,b,c,d in itertools.product(B,repeat=4):
 t=(a,b,c,d,c,b)
 key=spectrum(t)
 if all(x<=y for x,y in zip(key,[n,20,20,20])):
  c=canonical(t);rows[c]=spectrum(c)
profiles=[];allrows=sorted(rows)
for ids in itertools.combinations_with_replacement(range(len(allrows)),4):
 ts=[allrows[i] for i in ids]
 if tuple(sum(rows[t][i] for t in ts) for i in range(4))!=(n,20,20,20):continue
 pools=[math.prod(choices[t[i]] for i in [0,1,2,3]) for t in ts]
 splits=[]
 for js in [(0,1,2,3),(0,2,1,3),(0,3,1,2)]:
  a,b,c,d=js;splits.append(dict(pairs=[[a,b],[c,d]],unfiltered_pair_caps=[pools[a]*pools[b],pools[c]*pools[d]]))
 profiles.append(dict(coset_profiles=ts,Q_orbit_profiles=[[t[i] for i in [0,1,2,3]] for t in ts],
  spectra=[rows[t] for t in ts],unfiltered_block_pool_sizes=pools,pair_splits=splits))
first=[(1,-1,1,1,1,-1),(1,1,1,1,1,1),(5,5,5,5,5,5),(5,7,9,7,9,7)]
firstcanonical=tuple(sorted(canonical(t) for t in first))
for i,p in enumerate(profiles):p['profile_id']=i;p['matches_initial_pilot']=tuple(p['coset_profiles'])==firstcanonical
out=dict(schema='q6-2876-complete-coarse-profile-orbits-v1',source_cell=dict(G='C6 x C7 x C17',N='C7 x C17',
 multiplier_group='independent quotient inversion, order3 onC7,order8 onC17'),
 B=B,N_orbit_weights=weights,coset_sign_assignment_counts=dict(choices),canonical_single_block_coset_profiles=len(rows),
 canonical_four_block_profile_count=len(profiles),profiles=profiles,
 equivalence_scope='IndependentblocknegationandQshift3;fourblockpermutations. No otherquotienttranslation orHadamardequivalence.',
 scope='Complete quotient-only necessary profiles for the specified cell; no lifted core, no matrix existence or nonexistence.',
 script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
Path('/tmp/q6-2876-all-coarse-profiles.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'single_block_orbits':len(rows),'four_block_profile_orbits':len(profiles),'initial_profile_id':[p['profile_id'] for p in profiles if p['matches_initial_pilot']],
 'unfiltered_pool_shapes':dict(Counter(str(sorted(p['unfiltered_block_pool_sizes'])) for p in profiles))},indent=2))
