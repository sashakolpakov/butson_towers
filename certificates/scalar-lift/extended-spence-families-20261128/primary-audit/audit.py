"""Read-only, exact arithmetic and bounded primary-source replay.

Run with the butson_towers Python environment. Absence from these positive
gates is not a nonexistence result or an exhaustive priority proof.
"""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from math import isqrt
import datetime, hashlib, json, re, sys, zipfile
from sympy import divisors, factorint, isprime

ROOT = Path(__file__).resolve().parents[4]
import os, tarfile, tempfile
OUT = Path(os.environ.get('BUTSON_FAMILY_PRIMARY_OUT', '/tmp/butson-family-primary-replay'))
OUT.mkdir(parents=True, exist_ok=True)
_extraction = tempfile.TemporaryDirectory(prefix='butson-family-primary-')
with tarfile.open(Path(__file__).with_name('hexagon-primary-sources.tar.gz')) as archive:
    archive.extractall(_extraction.name, filter='data')
HEX = Path(_extraction.name)/'hexagon-primary-audit'
sys.path.insert(0, str(ROOT))
from experiments.scalar_lift.echelon_multiplier_scan import known_t_lengths

OLD = [(7572,5),(17668,13),(22716,17),(32812,3),(78244,61),
       (128724,101),(153964,121),(174156,137),(15131380,109)]
NEW = [(32812,25),(93388,73),(199396,157),(229684,181),(244828,193),
       (295308,233),(13001124,10301),(38816596,30757)]
# The last two all-parameter existence families are theorem outputs only;
# their very large first expanded orders are not finite materialized outputs.
TARGETS = [a*q for a,q in NEW[:6]]

def factors(n):
    return {int(p): int(e) for p,e in factorint(n).items()}

@lru_cache(None)
def pp(n):
    return n > 1 and len(factorint(n)) == 1

def primepower_exponent(n, p):
    k=0
    while n > 1 and n % p == 0:
        n //= p
        k += 1
    return k if n == 1 else None

def intersection(f, g):
    """Exact solution to a*p^r=b*q^s for single-prime-power p and q."""
    a, ratio1=f; b, ratio2=g
    fa,fb,fp,fq=map(factors,[a,b,ratio1,ratio2])
    assert len(fp)==len(fq)==1
    p,e=next(iter(fp.items())); q,h=next(iter(fq.items()))
    for ell in (set(fa)|set(fb))-{p,q}:
        if fa.get(ell,0)!=fb.get(ell,0):
            return {'kind':'disjoint','obstructing_prime':ell}
    if p==q:
        # e*r-h*s=v_p(b)-v_p(a); only need detect no solution here.
        from math import gcd
        delta=fb.get(p,0)-fa.get(p,0)
        if delta % gcd(e,h):
            return {'kind':'disjoint','obstructing_prime':p,'valuation_congruence':True}
        return {'kind':'infinite_intersection','equation':[e,-h,delta]}
    rr=fb.get(p,0)-fa.get(p,0)
    ss=fa.get(q,0)-fb.get(q,0)
    if rr<0 or ss<0 or rr%e or ss%h:
        return {'kind':'disjoint','valuation_constraints':[rr,ss,e,h]}
    r,s=rr//e,ss//h
    assert a*ratio1**r==b*ratio2**s
    return {'kind':'one_intersection','r':r,'s':s,'order':a*ratio1**r}

widths=set()
for filename,key in [('williamson_inputs.json','order'),('near_williamson_inputs.json','width')]:
    record=json.loads((ROOT/'experiments/scalar_lift'/filename).read_text())
    widths.update(row[key] for row in record['entries'])
widths |= {193,241,397,433,761,883}
maxquarter=max(TARGETS)//4
# Explicitly exclude own new T inputs to avoid circular prior-art deductions.
knownT=(known_t_lengths(maxquarter)-{127,271,547,631})|{463}

def spence_width(s):
    out=[]
    for d in divisors(s):
        d=int(d); q=2*d-1
        if q%4!=1 or not pp(q): continue
        k=primepower_exponent(s//d,q)
        if k is not None: out.append({'q':q,'r':k})
    return out

def prior_gates(n):
    assert n%8==4
    out=[]
    if pp(n-1): out.append({'construction':'Paley-I','q':n-1})
    if pp(n//2-1): out.append({'construction':'Paley-II','q':n//2-1})
    quarter=n//4
    for t in divisors(quarter):
        t=int(t)
        if t not in knownT: continue
        s=quarter//t
        if s in widths:
            out.append({'construction':'Cooper-Wallis-literal-WT','t':t,'s':s})
        for witness in spence_width(s):
            out.append({'construction':'Cooper-Wallis-Turyn-Spence','t':t,'s':s,**witness})
        if t>1 and (4*s-1)%8==3 and pp(4*s-1):
            out.append({'construction':'Paley-sixteen-block-T-product','t':t,'s':s,'q':4*s-1})
        if t>1 and s in {269,509,613,809}:
            out.append({'construction':'Miyamoto-commuting-block-T-product','t':t,'s':s})
    # Necessary parameter tests for direct Spence, Mathon, SW and Yamada.
    disc=4*quarter-3
    d=isqrt(disc)
    if d*d==disc and (d-1)%2==0:
        out.append({'construction':'Spence-quadratic-shape-needs-condition','q':(d-1)//2})
    m=n//2-1
    for q in divisors(m):
        q=int(q)
        if q*q*(q+2)==m and q%4==3 and pp(q) and pp(q+2):
            out.append({'construction':'Mathon','q':q})
    sw=m//5
    if m%5==0:
        k=primepower_exponent(sw,9)
        if k is not None and k%2==1:
            out.append({'construction':'Seberry-Whiteman','exponent':k})
    y=quarter-2
    params={'N_minus1':factors(n-1),'N_over2_minus1':factors(n//2-1),
            'Yamada_q':y,'Yamada_q_factorization':factors(y),
            'Yamada_q_mod8':y%8,'Yamada_q_prime_power':pp(y),
            'Yamada_auxiliary_order':(quarter+1)//2,
            'Yamada_auxiliary_order_factorization':factors((quarter+1)//2)}
    return {'order':n,'factorization':factors(n),'positive_recipes':out,'direct_parameters':params}

source_manifest=json.loads((HEX/'source-fetch-manifest.json').read_text())
source_checks=[]
for record in source_manifest['sources']:
    if 'error' in record: continue
    p=HEX/record['file']
    assert hashlib.sha256(p.read_bytes()).hexdigest()==record['sha256']
    with zipfile.ZipFile(p) as z:
        texfiles=[x for x in z.namelist() if x.endswith('.tex')]
        hits={str(n):[] for n in TARGETS}
        for name in texfiles:
            body=z.read(name).decode('utf8','replace')
            for n in TARGETS:
                pattern=r'(?<!\d)'+r'(?:\s|\\[,!; ]|[{},])*'.join(map(re.escape,str(n)))+r'(?!\d)'
                for m in re.finditer(pattern,body):
                    hits[str(n)].append({'file':name,'offset':m.start()})
        source_checks.append({'source_url':record['url'],'sha256':record['sha256'],
            'tex_files':texfiles,'literal_or_grouped_order_hits':hits})

comparisons=[{'new':f,'old':g,'intersection':intersection(f,g)} for f in NEW for g in OLD]
assert all(x['intersection']['kind']!='infinite_intersection' for x in comparisons)
new_comparisons=[{'left':f,'right':g,'intersection':intersection(f,g)} for f,g in combinations(NEW,2)]
assert all(x['intersection']['kind']!='infinite_intersection' for x in new_comparisons)
finite=[prior_gates(n) for n in TARGETS]
report={'schema':'eight-new-spence-families-primary-audit-v1',
    'checked_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
    'new_families':[{'base':a,'ratio':q,'prime_power':factors(q),'base_equals_1262_times_qplus1':a==1262*(q+1)} for a,q in NEW],
    'old_nine_families':OLD,'exact_new_old_intersections':comparisons,'exact_new_new_intersections':new_comparisons,
    'finite_r1_positive_gates':finite,
    'positive_gate_scope':'Direct Paley I/II; published inventory T inputs excluding own127/271/547/631, including external463, times literal WT, all Turyn-Spence prime-power WT widths, Paley sixteen-block sources, and explicit commuting Miyamoto widths269/509/613/809; direct Spence quadratic/Mathon/SW parameter shapes and Yamada necessary prime-power parameters. Finite gates, not exhaustive literature coverage.',
    'hexagon_source_capture_utc':source_manifest['retrieved_utc'],
    'hexagon_sources_checked':source_checks,
    'fresh_api_attempt':'2026-11-28 read-only API attempt returned HTTP403. No new full-index result is inferred. Retained13 primary archives were captured in this session; fresh exact site web searches returned no relevant target result.',
    'applicable_claim_review':{'Alpoge_announcement':'The twelve announced orders below2000 and the subsequent finite examples in Hexagon2611.00637 do not equal these r1 orders. Their factors do not include631. The general bordered theorem requires actual correlation/frame inputs; none for the targets was supplied. Ordinary Kronecker/Agaian cannot directly produce an order4mod8 from smaller nontrivial real Hadamard inputs.',
        'own_hexagon_2611.01070':'Existing own nine family formulas are handled by the exact intersection proof; own publication is not independent prior art.',
        'Kline_paired':'Final outputs8m are divisible8, whereas these families are4mod8. The12w and52w paired input families give final8m only with a separate conference hypothesis, and cannot be used to infer an unconditional real-order family.'},
    'primary_sources':{
        'Spence1977':{'url':'https://doi.org/10.1017/S1446788700020255','location':'Theorem4 and Corollary5, printedp254; symmetric conference recurrenceTheorem9 printedp256','domain':'q any primepower congruent1mod4; WT component orderq^r(q+1)/2 for every integerr>=0'},
        'Turyn_restatement':{'url':'https://ajc.maths.uq.edu.au/pdf/69/ajc_v69_p349.pdf','location':'Theorem2 and Lemma1, printedp352','domain':'q any primepower congruent1mod4; symmetric commuting R+I,R-I,S,S with R^2+S^2=qI'},
        'CooperWallis':{'url':'https://doi.org/10.1017/S0004972700045019','location':'Theorem3 and Corollary4, printedp274','domain':'T(t) plus WT(w) givesH(4tw)'},
        'Kline15896':{'url':'https://github.com/jeff-kline/hadamard-order-15896/blob/v0.1.0/paper/main.tex','location':'Theorem1 and paragraphfollowing; localprimarysourceinspected'},
        'Kline4792':{'url':'https://github.com/jeff-kline/hadamard-order-4792/blob/v0.1.0/paper/main.tex','location':'Theorem1 and pairedOD52corollary; localprimarysourceinspected'},
        'HexagonAlpoge':{'url':'https://hexagonmath.org/2611.00637v1','location':'Abstract, relatedwork and Theoremborder; fullsourcehashinchecks'},
        'survey_gate_conditions':{'url':'https://arxiv.org/html/2610.27175v2#S4.T4','location':'Table4 and paragraphsafter; browsed2026-11-28'}}}
(OUT/'audit.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'eight_families':NEW,'r1_positive_recipes':[{k:x[k] for k in ('order','positive_recipes')} for x in finite],
    'old_family_intersections':[x for x in comparisons if x['intersection']['kind']!='disjoint'],
    'source_archives_checked':len(source_checks),'target_hits':[x for x in source_checks if any(x['literal_or_grouped_order_hits'].values())]},indent=2))
