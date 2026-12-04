#!/usr/bin/env python3
"""Independent bounded replay of exact universal paired-OD primitives."""
from pathlib import Path
from itertools import product
import hashlib, json, random, subprocess, time
import numpy as np

ROOT=Path('/tmp/universal-paired-OD')
OUT=Path('/tmp/universal-paired-OD-independent-audit')
OUT.mkdir(exist_ok=True)
started=time.monotonic()
report={'scope':'Independent bounded audit of signed-unit cyclic T5/T7 counts, specified-template universal row/column pairing, and literal positive controls. No general OD nonexistence claim.'}

# This tests the 2x2 condition independently by all scalar substitutions.
values=(-4,-3,-2,-1,1,2,3,4)
assignments=list(product((-1,1),repeat=4))
tested=0
for block in product(values,repeat=4):
    criterion=np.prod(np.sign(block))==-1 and all(sum(abs(v)==k for v in block)%2==0 for k in range(1,5))
    literal=all(np.prod([(-1 if e<0 else 1)*s[abs(e)-1] for e in block])==-1 for s in assignments)
    assert criterion==literal
    tested+=1
report['universal_2x2']={'signed_label_blocks_checked':tested,'scalar_substitutions_per_block':16,'passed':True}

# Decode the full unquotiented alphabet and check EVERY nonzero cyclic lag.
# The implementation under audit checks only half of these, using PAF symmetry.
census=[]
for t in (5,7):
    count=0;examples=[];begin=time.monotonic()
    for start in range(0,8**t,65536):
        words=np.arange(start,min(start+65536,8**t),dtype=np.uint64)
        e=((words[:,None]>>(3*np.arange(t,dtype=np.uint64)))&7).astype(np.int16)
        axes=e//2;signs=1-2*(e%2);good=np.ones(len(words),dtype=bool)
        for lag in range(1,t):
            sums=np.sum((axes==np.roll(axes,-lag,axis=1))*signs*np.roll(signs,-lag,axis=1),axis=1)
            good &= sums==0
        count+=int(good.sum())
        for i in np.flatnonzero(good)[:max(0,16-len(examples))]:
            T=np.zeros((4,t),dtype=np.int64)
            T[axes[i],np.arange(t)]=signs[i]
            examples.append(T)
    expected=json.loads((ROOT/f'all-T{t}/status.json').read_text())
    assert count==expected['literal_periodic_T_sources']
    assert expected['seed_census_complete'] and expected['raw_words_checked']==8**t
    assert expected['templates_completely_searched']==count
    census.append({'t':t,'raw_words':8**t,'all_nonzero_lag_valid_T_count':count,'seconds':time.monotonic()-begin})
report['independent_full_T_census']=census

def matchings(indices):
    if not indices:
        yield ()
        return
    first=indices[0]
    for k in range(1,len(indices)):
        for tail in matchings(indices[1:k]+indices[k+1:]):
            yield ((first,indices[k]),)+tail

def brute(L,merge=None):
    n=len(L);labels=np.abs(L)
    if merge:
        labels=np.where(labels==merge[1],merge[0],labels)
    def ok(rr,cc):
        cells=[L[r,c] for r in rr for c in cc]
        labs=[labels[r,c] for r in rr for c in cc]
        return np.prod(np.sign(cells))==-1 and all(labs.count(k)%2==0 for k in range(1,5))
    ms=list(matchings(tuple(range(n))))
    # Explicitly enumerate ALL column matchings for each row matching, with no
    # signature pruning. This checks existence only, independently of native.
    for rows in ms:
        for cols in ms:
            if all(ok(rr,cc) for rr in rows for cc in cols):
                return True
    return False

binary=OUT/'search-fresh'
subprocess.run(['c++','-std=c++17','-O2',str(ROOT/'search.cpp'),'-o',str(binary)],check=True)
rng=random.Random(841769)
cases=[]
for n in (2,4,6,8):
    # Raw random matrices and deliberate positive block pairings exercise both
    # branches. Designs are not required to test the pairing subroutine itself.
    for i in range(4 if n<8 else 2):
        L=np.array([[rng.choice(values) for c in range(n)] for r in range(n)],dtype=int)
        cases.append((f'random-{n}-{i}',L,None))
    L=np.zeros((n,n),dtype=int)
    for r in range(0,n,2):
        for c in range(0,n,2):
            v=rng.randint(1,4)
            L[r:r+2,c:c+2]=v*np.array([[1,1],[1,-1]])
    cases.append((f'planted-{n}',L,None))
    # A merge can admit pairings that independent variables rule out.
    M=L.copy();M[0,0]=1;M[0,1]=2;M[1,0]=1;M[1,1]=-2
    cases.append((f'merged-{n}',M,(1,2)))

pairing=[]
for name,L,merge in cases:
    p=OUT/(name+'.txt');q=OUT/(name+'.json')
    p.write_text(str(len(L))+'\n'+'\n'.join(' '.join(map(str,row)) for row in L)+'\n')
    cmd=[str(binary),str(p),str(q),'5']
    if merge:cmd+=list(map(str,merge))
    subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)
    result=json.loads(q.read_text());b=brute(L,merge)
    assert result['search_complete'] and result['found']==b,(name,result,b)
    pairing.append({'case':name,'found':b})
report['complete_naive_pairing_comparisons']=pairing

controls=[]
for stem,proof,merge in [('OD12','control12.json',None),('OD52-primary','control52-primary-merged.json',(1,2))]:
    L=np.load(ROOT/(stem+'.npy')).astype(np.int64)
    n=len(L);t=n//4
    coeff=[np.where(np.abs(L)==k,np.sign(L),0) for k in range(1,5)]
    for i in range(4):
        assert np.array_equal(coeff[i]@coeff[i].T,t*np.eye(n,dtype=np.int64))
        for j in range(i):assert np.all(coeff[i]@coeff[j].T+coeff[j]@coeff[i].T==0)
    p=json.loads((ROOT/proof).read_text());rows=p['row_pairs'];cols=p['column_pairs']
    assert sorted(v for rr in rows for v in rr)==list(range(n))
    assert sorted(v for cc in cols for v in cc)==list(range(n))
    allowed=list(product((-1,1),repeat=3 if merge else 4))
    for signvars in allowed:
        signs=(signvars[0],signvars[0],signvars[1],signvars[2]) if merge else signvars
        H=np.sign(L)*np.take(signs,np.abs(L)-1)
        assert np.array_equal(H@H.T,n*np.eye(n,dtype=np.int64))
        for rr in rows:
            for cc in cols:
                block=H[np.ix_(rr,cc)]
                assert np.array_equal(block@block.T,2*np.eye(2,dtype=np.int64))
    controls.append({'template':stem,'formal_coefficient_Gram_verified':True,'pairing_scalar_substitutions':len(allowed),'blocks_per_substitution':(n//2)**2})
report['literal_positive_controls']=controls
report['source_hashes']={str(ROOT/name):hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in ('search.cpp','all_seed_search.cpp','make_templates.py','all-T5/status.json','all-T7/status.json')}
report['passed']=True
report['seconds']=time.monotonic()-started
(OUT/'audit.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'passed':True,'seconds':report['seconds'],'report':str(OUT/'audit.json'),'census':census,'pairing_cases':len(pairing),'literal_controls':controls},indent=2))
