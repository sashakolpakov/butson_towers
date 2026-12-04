"""Current positive exclusions over the immutable version-two source selection.

This starts no searches and asserts no unassessed order is globally unknown.
The dated v2 certificate and its --check replay remain unchanged.
"""
from __future__ import annotations
import argparse
from copy import deepcopy
import hashlib
import json
from math import gcd
from pathlib import Path
import numpy as np
from sympy import divisors, isprime, factorint
from . import echelon_frontier as frontier
from . import echelon_preflight as historical

ROOT=Path(__file__).resolve().parents[2]
PRIMARY=Path('certificates/scalar-lift/explorer-v63-primary-20261128.json')
T463=Path('artifacts/published-t463/source.json')
CURRENT_COMPLETED=Path('certificates/scalar-lift/completed-order-inventory-v2.json')
SURVEY='https://arxiv.org/html/2610.27175v2#S4.T4'


def additional_positive_gates(ceiling):
    """Sufficient Miyamoto-III and complex-Golay existence recipes.

    The finite Golay ledger uses only the published small complex lengths,
    binary lengths 2^a 10^b 26^c, complex-times-binary multiplication, and
    the 2mn complex multiplication. It does not classify Golay lengths.
    """
    if type(ceiling) is not int or not 1<=ceiling<=100000:
        raise ValueError('positive integer ceiling at most100000 required')
    known={}
    for q in range(3,ceiling//8+1,4):
        if not isprime(q):continue
        if isprime(2*q-3):
            known[8*q]={'construction':'Miyamoto-III-prime-pair',
                'q':q,'second_prime':2*q-3,'source_url':SURVEY}
        elif q>3 and len(factorint(q-2))==1:
            known[8*q]={'construction':'Seberry-Yamada-Turyn-Williamson-input',
                'q':q,'Williamson_width':(q-1)//2,'Turyn_prime_power':q-2,
                'source_url':SURVEY}
    limit=ceiling//8
    binary={1}
    for factor in (2,10,26):
        for original in tuple(binary):
            n=original*factor
            while n<=limit:
                binary.add(n);n*=factor
    seeds={1,3,5,11,13}|(set(range(2,27,2))-{14})
    complex_lengths={n:{'rule':'published-small-complex-Golay','length':n}
                     for n in sorted(seeds) if n<=limit}
    # Multiplication by a binary Golay pair preserves complex complementarity.
    # Together with 2mn, these operations give a finite monotone closure.
    while True:
        previous=len(complex_lengths)
        lengths=tuple(sorted(complex_lengths))
        for a in lengths:
            for b in sorted(binary):
                n=a*b
                if n>limit:break
                complex_lengths.setdefault(n,{'rule':'complex-times-binary',
                    'complex_length':a,'binary_length':b})
            for b in lengths:
                n=2*a*b
                if n>limit:break
                complex_lengths.setdefault(n,{'rule':'complex-2mn',
                    'complex_lengths':[a,b]})
        if len(complex_lengths)==previous:break
    lengths=tuple(sorted(complex_lengths))
    for a in lengths:
        for b in lengths:
            if b<a:continue
            n=8*(a+b)
            if n>ceiling:break
            known.setdefault(n,{'construction':'Craigen-Holzmann-Kharaghani',
                'complex_Golay_lengths':[a,b],'source_url':SURVEY})
    return known,complex_lengths


def published_source_check(root=ROOT):
    path=Path(root)/T463
    record=json.loads(path.read_text())
    rows=np.asarray(record['literal_rows'])
    if (rows.shape!=(4,463) or not np.issubdtype(rows.dtype,np.integer) or
        not np.all(np.isin(rows,[-1,0,1])) or not np.all(np.sum(abs(rows),axis=0)==1)):
        raise ValueError('invalid published T463 literal alphabet/support')
    correlations=[int(np.sum(rows*np.roll(rows,-s,axis=1))) for s in range(463)]
    if correlations!=[463]+[0]*462:
        raise ValueError('published T463 fails exact cyclic correlations')
    return {'source_length':463,'all_integer_shifts_checked':463,
        'source_record_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
        'source_url':record['source_url'],'source_png_sha256':record['source_png_sha256'],
        'ingredient_status':'externally published; independently acquired and verified',
        'new_ingredient_claimed':False}


def build_report(root=ROOT,ceiling=100000):
    root=Path(root)
    if type(ceiling) is not int or not 10000<=ceiling<=100000:
        raise ValueError('ceiling must be an integer10000..100000')
    old=json.loads((root/historical.CERTIFICATE).read_text())
    for name,expected in old['input_sha256'].items():
        if hashlib.sha256((root/name).read_bytes()).hexdigest()!=expected:
            raise ValueError('historical selector input changed: '+name)
    primary=json.loads((root/PRIMARY).read_text())
    gaps=primary['current_unknown_orders']
    if len(gaps)!=79 or len(set(gaps))!=79 or any(type(n)is not int or n%4 or not 4<=n<=10000 for n in gaps):
        raise ValueError('invalid captured v63 frontier')
    empty_path=root/'certificates/scalar-lift/williamson-919-m54-C3-exhaustion.json'
    empty=json.loads(empty_path.read_text())
    if not (empty['p']==919 and empty['m']==54 and empty['chart_exhausted'] and
            empty['axis_words_visited']==empty['gauge_box_size'] and empty['verified_sources']==0 and
            empty['row_targets_from_frozen_input'].split()==['-53','-17','-17','-17']):
        raise ValueError('completed-chart exclusion evidence disagrees')
    source=published_source_check(root)
    ledger=json.loads((root/CURRENT_COMPLETED).read_text())
    base=frontier.positive_known_orders(gaps,ledger['completed_new_real_orders']+ledger['completed_known_real_orders'],ceiling)
    widths={p['size'] for p in old['partners']['T'] if p['id'].startswith(('Williamson:','near-Williamson:'))}
    known=historical.positive_orders(base,widths,ceiling)
    extra,golay_lengths=additional_positive_gates(ceiling)
    for n,recipe in extra.items():known.setdefault(n,recipe)
    external=[]
    for width in sorted(widths):
        if gcd(463,width)!=1:continue
        n=4*463*width;power=0
        while n<=ceiling:
            recipe={'construction':'published-T463-times-retained-Williamson-type','T_length':463,
                'Williamson_width':width,'tensor_H2_exponent':power,'source_url':source['source_url'],
                'new_order_claimed':False}
            external.append({'order':n,'recipe':recipe});known.setdefault(n,recipe)
            n*=2;power+=1
    for n in range(4,ceiling+1,4):
        if n in known:continue
        if n%8==0:
            for a in divisors(n//8):
                a=int(a);b=n//8//a
                if a>b:break
                if 4*a in known and 4*b in known:
                    known[n]={'construction':'Agaian',
                        'input_orders':[4*a,4*b],'source_url':SURVEY}
                    break
            if n in known:continue
        for a in divisors(n):
            a=int(a)
            if a<=1 or a*a>n:continue
            if a in known and n//a in known:
                known[n]={'construction':'Kronecker','factors':[a,n//a]};break
    sources=[];removed=[]
    for original in old['sources']:
        s=deepcopy(original)
        s['charts']=[c for c in s['charts'] if not(s['kind']=='Williamson' and s['p']==919
                       and c['m']==54 and c['coordinate_action']=='C3')]
        candidates=[n for n in s['candidate_orders'] if n<=ceiling and n not in known]
        for n in original['candidate_orders']:
            if n<=ceiling and n in known:
                removed.append({'missing_source':s['id'],'order':n,'positive_recipe':known[n]})
        if not candidates or not s['charts']:continue
        s['candidate_orders']=candidates
        s['candidate_counts_by_evidence']={
            'current_Explorer_source_listed':sum(n in gaps for n in candidates),
            'larger_order_unassessed':sum(n>10000 for n in candidates)}
        sources.append(s)
    orders=sorted({n for s in sources for n in s['candidate_orders']})
    return {'schema':'current-source-positive-preflight-v1','primary_capture':primary['retrieved_utc'],
        'completed_ledger':str(CURRENT_COMPLETED),
        'completed_ledger_sha256':hashlib.sha256((root/CURRENT_COMPLETED).read_bytes()).hexdigest(),
        'current_Explorer_source_listed_gaps':gaps,'current_Explorer_gap_count':79,
        'historical_selector_unchanged':str(historical.CERTIFICATE),
        'historical_selector_sha256':hashlib.sha256((root/historical.CERTIFICATE).read_bytes()).hexdigest(),
        'published_T463_check':source,'external_T463_product_orders':sorted({r['order'] for r in external}),
        'additional_positive_gates':{'order_count':len(extra),
            'complex_Golay_length_count':len(golay_lengths),
            'source_url':SURVEY,
            'Agaian_closure_applied':True,
            'scope':'Sufficient published construction rules only; no completeness claim.'},
        'positive_removals_from_historical_candidates':removed,'sources':sources,
        'unique_candidate_orders':orders,'completed_empty_chart_excluded':{'kind':'Williamson','p':919,'m':54,'action':'C3','evidence_sha256':hashlib.sha256(empty_path.read_bytes()).hexdigest()},
        'scope':'Current positive exclusions on the earlier bounded prime identity/C3 chart inventory. Other source classes are not selected by this module.',
        'claims':{'search_started':False,'new_orders_claimed':False,'unassessed_candidates_are_known_gaps':False,
                  'chart_omission_proves_matrix_nonexistence':False}}


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path)
    p.add_argument('--ceiling',type=int,default=100000);a=p.parse_args(argv)
    r=build_report(ceiling=a.ceiling)
    if a.output:a.output.write_text(json.dumps(r,indent=2)+'\n')
    print(json.dumps({'captured_Explorer_gaps':r['current_Explorer_gap_count'],'source_models':len(r['sources']),
        'candidate_orders':len(r['unique_candidate_orders']),'published_T463_products_known':len(r['external_T463_product_orders']),
        'minimum_candidate_order':min(r['unique_candidate_orders'])},indent=2))
if __name__=='__main__':main()
