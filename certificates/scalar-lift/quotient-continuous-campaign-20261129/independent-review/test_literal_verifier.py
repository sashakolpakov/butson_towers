"""Meaningful positive, damaged-source, permutation and prime-power controls."""
from pathlib import Path
import hashlib,json,random
import numpy as np
from verify_candidate import ExactField,known_control_arrays,verify_arrays,verify_request

HERE=Path(__file__).resolve().parent
fixture=Path('/tmp/quotient-profile-benchmark/known1388-tableA2.json')
rows,coarse,f=known_control_arrays(fixture)
positive=verify_arrays(3,19,rows,coarse,metadata={'control':'published known-order H1388 core'})
assert positive['source_valid']and positive['literal_shifts_checked']==342
(HERE/'positive1388.json').write_text(json.dumps(positive,indent=2)+'\n')
damaged=rows.copy();plus=np.argwhere(damaged[0,0]==1)[0];minus=np.argwhere(damaged[0,0]==-1)[0]
damaged[0,0,plus[0],plus[1]]=-1;damaged[0,0,minus[0],minus[1]]=1
negative=verify_arrays(3,19,damaged,coarse,metadata={'control':'two opposite signs flipped in one coset; coarse unchanged'})
assert not negative['source_valid']and negative['coarse_matches_declared']and negative['mismatch_count']>0
(HERE/'damaged1388.json').write_text(json.dumps(negative,indent=2)+'\n')
fields=[]
for q in (9,27,25,49,81):
    F=ExactField(q)
    assert len(F.squares)==(q-1)//2
    assert all(len({F.mul(a,b)for b in range(q)})==q for a in range(1,q))
    fields.append(F.description())
rng=random.Random(2026112906);diagnostics=[]
for p,r in ((9,11),(27,11)):
    F,R=ExactField(p),ExactField(r);weights=[a*b for a in (1,(p-1)//2,(p-1)//2)for b in(1,(r-1)//2,(r-1)//2)]
    masks=[[rng.randrange(512)for q in range(6)]for i in range(4)]
    words=[sum(mask<<(9*q)for q,mask in enumerate(row))for row in masks]
    beta=[[sum(w*(1-2*((mask>>j)&1))for j,w in enumerate(weights))for mask in row]for row in masks]
    perm=[2,0,3,1]
    request=dict(p=p,r=r,rows=beta,words=[words[i]for i in perm],join_pool_permutation=perm,modes='FFFF',source_job='diagnostic only: not a spectral key hit or source witness')
    good=verify_request(request)
    assert good['coarse_matches_declared']and not good['source_valid']and good['mismatch_count']>0
    wrong=verify_request({**request,'join_pool_permutation':[0,1,2,3]})
    assert not wrong['coarse_matches_declared']and not wrong['source_valid']
    diagnostics.append(dict(p=p,r=r,shifts_checked=good['literal_shifts_checked'],correct_permutation_coarse_matches=True,wrong_permutation_rejected=True,source_valid=False))
    (HERE/f'diagnostic-{p}-{r}-request.json').write_text(json.dumps(request,indent=2)+'\n')
    (HERE/f'diagnostic-{p}-{r}-verification.json').write_text(json.dumps(good,indent=2)+'\n')
report=dict(success=True,positive_control=dict(order=1388,literal_core_shifts=342,source_valid=True,border_checked_here=False),
    damaged_control=dict(coarse_unchanged=True,mismatches=negative['mismatch_count'],source_rejected=True),
    field_models_checked=fields,native_encoding_diagnostics=diagnostics,
    verifier_sha256=hashlib.sha256((HERE/'verify_candidate.py').read_bytes()).hexdigest(),
    finitefield_helpers_sha256=hashlib.sha256((HERE/'finitefield_helpers.py').read_bytes()).hexdigest(),
    hadamard_existence_claimed=False)
(HERE/'verifier-controls.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:report[k]for k in('success','positive_control','damaged_control','native_encoding_diagnostics')}))
