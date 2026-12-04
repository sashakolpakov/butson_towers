from pathlib import Path
import hashlib,json,re,math
from sympy import factorint,divisors,isprime

OUT=Path(__file__).resolve().parent
inventory=Path('/Users/sasha/butson_towers/certificates/scalar-lift/completed-order-inventory.json')
orders=json.loads(inventory.read_text())['completed_new_real_orders']
frontier=Path('/tmp/paired-hadamard-primary/current-FRONTIER.md')
notes=Path('/tmp/paired-OD-primary-audit-20261128/Kumar-search-NOTES.md')
inputs=[inventory,frontier,notes,Path('/tmp/cati-pasechnik-v2.txt')]
bound=463
records=[]
for N in orders:
    assert N%8==4 and N%2524==0
    tested=[];conditional=[]
    for t in divisors(N//4):
        s=N//(4*t)
        cases=[('Paley-circulant-blocks',4*s-1,True),
               ('Paley-quaternary-blocks-or-Turyn-Williamson',2*s-1,(2*s-1)%4==1),
               ('Miyamoto-bordered-blocks',s,s%4==1)]
        for name,q,congruence in cases:
            pp=q>2 and len(factorint(q))==1
            if int(t)<=bound:
                tested.append(dict(family=name,t=int(t),s=int(s),q=int(q),prime_power=pp,congruence=congruence))
                assert not (pp and congruence),(N,name,t,s,q)
            elif name=='Paley-circulant-blocks' and pp:
                conditional.append(dict(t=int(t),s=int(s),q=int(q),T_source_supplied=False))
    records.append(dict(order=N,mod8=N%8,t631_partner=N//2524,
                        all_divisors_t_at_most_463_tested=len(tested)//3,
                        positive_formula_exclusion_found=False,
                        larger_T_Paley_block_conditional_parameters=conditional))
endpoints=[]
for N in (14968,21688,43768):
    q=N//8;r=2*q-3
    assert N==8*q and q%4==3 and isprime(q) and isprime(r)
    endpoints.append(dict(order=N,status='Known',construction='Miyamoto III, Theorem 7',
                          formula='H(8q), q and 2q-3 prime, q = 3 mod 4',q=q,
                          q_prime=True,two_q_minus_three=r,two_q_minus_three_prime=True,
                          primary_summary_url='https://arxiv.org/html/2610.27175v2#S4.T4'))
def mentions(p,N):
    return [i for i,line in enumerate(p.read_text().splitlines(),1) if re.search(r'(?<!\d)'+str(N)+r'(?!\d)',line)]
report=dict(scope='Positive-source gate audit only. No absence is interpreted as a new-order proof. No manuscript labels changed.',
            source_urls={'frontier':'https://raw.githubusercontent.com/vatskishan03/Hadamard/main/FRONTIER.md',
                         'notes106':'https://raw.githubusercontent.com/vatskishan03/Hadamard/main/search/NOTES.md#106-what-multiplication-theorems-can-still-reach-n--2027-and-turyns-conference-matrix-of-order-2026',
                         'Paley_blocks':'https://raw.githubusercontent.com/vatskishan03/Hadamard/main/hadamard/PALEY_BLOCKS.md'},
            source_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
            snapshot_times={'frontier':'2026-11-28T01:27:36Z','notes':'2026-11-28T02:00:12Z'},
            announced_new_orders=orders,announced_order_count=len(orders),
            frontier_literal_mentions={str(N):mentions(frontier,N) for N in orders if mentions(frontier,N)},
            notes_literal_mentions={str(N):mentions(notes,N) for N in orders if mentions(notes,N)},
            arithmetic_audit_t_bound=bound,arithmetic_scope='Every divisor t <= 463 is allowed, even without a known T source; thus this is an upper envelope over bounded T partners, not a claim that all such T sources exist.',
            modulus_gate='All 34 announced orders are 4 mod 8, excluding the order-8(x+y), order-8ab, and doubled consequences of section106 as equal-order overlaps.',
            bounded_Paley_Turyn_Miyamoto_positive_matches=0,per_order=records,
            paired20w_endpoints=endpoints,
            frontier_caution='FRONTIER still says 4792 is open although a later public construction is independently verified; retain its positive constructions rather than importing its complete target-status counts.',
            literature_limit='No claim that all larger T sources, other WT families, conditional quaternary/conference inputs, or every recursive theorem have been excluded.')
(OUT/'audit.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(dict(announced=len(orders),bounded_positive_matches=0,known_paired_endpoints=endpoints,output=str(OUT/'audit.json')),indent=2))
