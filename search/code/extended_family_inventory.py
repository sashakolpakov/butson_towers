"""Replay the current finite inventory without altering its dated predecessors."""
from pathlib import Path
import hashlib
import json
from sympy import isprime
from . import extended_spence_families as family
from .layout_provenance import read_bound as read_dated_bytes, assert_relocated_report

ROOT=Path(__file__).resolve().parents[2]
LEDGER=Path('certificates/scalar-lift/completed-order-inventory-v3.json')
CERTIFICATE=Path('certificates/scalar-lift/extended-spence-families-20261128.json')
STATUS=Path('certificates/scalar-lift/extended-spence-order-status-20261128.json')


def require(condition,message):
    if not condition:
        raise ValueError(message)


def read_bound(root,reference):
    data=read_dated_bytes(root,reference)
    return json.loads(data)


def replay(root=ROOT):
    root=Path(root)
    ledger=json.loads((root/LEDGER).read_text())
    for name,digest in ledger['source_certificate_sha256'].items():
        read_bound(root,{'path':name,'sha256':digest})
    base=read_bound(root,ledger['base_ledger'])
    require(base['summary']['completed_distinct_real_orders']==80,
            'Expected the frozen eighty-order base ledger')
    status=json.loads((root/STATUS).read_text())
    audit=read_bound(root,status['primary_audit'])
    independent=read_bound(root,status['independent_audit'])
    require(independent['passed'] and independent['all_eight_nonreparametrization_checks_passed'],
            'Independent source audit is not positive')
    source=json.loads((root/CERTIFICATE).read_text())
    assert_relocated_report(family.certificate(),source,
        implementations=('experiments/scalar_lift/extended_spence_families.py',
                         'experiments/scalar_lift/williamson_spence_family.py',
                         'experiments/scalar_lift/paired_od.py'), root=ROOT)
    require(status['status_convention']=="new to the best of the author's knowledge" and
            not status['uniform_theorem_counted_as_additional_family'],
            'Family status or counting convention differs')
    require([x['q']for x in status['families']]==list(family.PARAMETERS) and
            all(not x['proof_assistant_checked'] and not x['every_member_order_claimed_new']
                for x in status['families']), 'Additional family proof/priority scope differs')
    old={r['order']:r for r in base['orders']}
    current={r['order']:r for r in ledger['orders']}
    require(len(current)==len(ledger['orders'])==86,'Current finite union has duplicate or missing orders')
    require(all(current.get(n)==row for n,row in old.items()),'Historical finite record was changed')
    added={r['order']:r for r in status['orders']}
    require(set(current)-set(old)==set(added),'Finite admission union differs')
    require(len(added)==len(source['first_expanded_members'])==6,'Expected six finite admissions')
    for i,proof in enumerate(source['first_expanded_members']):
        n=proof['endpoint_order'];record=added[n];row=current[n]
        require(proof['full_endpoint_Gram_verified_algebraically'] and
                proof['endpoint_Gram_scale']==n==1262*(record['q']+1)*record['q'] and
                record['q']==proof['q'] and record['r']==proof['r']==1,
                'Finite order/Gram/source differs')
        require(row['construction_complete'] and row['status']==record['status'] and
                row['positive_certificates']==[{'path':str(CERTIFICATE),'selector':f'first_expanded_members[{i}]'}] and
                row['status_sources']==[{'path':str(STATUS),'selector':f'orders[{i}]'}],
                'Finite source/status selector differs')
        require(record['positive_gate_record']==audit['finite_r1_positive_gates'][i],
                'Dated literature gate record differs')
        if record['status']=='known':
            prior=record['positive_prior_construction']
            require(row['positive_prior_construction']==prior,'Positive prior record differs')
            if prior['construction']=='Paley II':
                p=prior['q']
                require(isprime(p) and p%4==1 and 2*(p+1)==n,'Invalid positive Paley recipe')
            else:
                p,w,t=prior['Turyn_prime_power'],prior['Williamson_order'],prior['T_order']
                require(isprime(p) and p%4==1 and w==(p+1)//2 and t==13 and n==4*t*w,
                        'Invalid positive Cooper-Wallis/Turyn recipe')
        else:
            require(record['status']=='new_to_best_of_authors_knowledge' and
                    not record['positive_gate_record']['positive_recipes'],
                    'Prior construction contradicts author-knowledge label')
    new=sorted(n for n,row in current.items() if row['status']=='new_to_best_of_authors_knowledge')
    known=sorted(n for n,row in current.items() if row['status']=='known')
    require(ledger['completed_new_real_orders']==new and len(new)==49 and
            ledger['completed_known_real_orders']==known and len(known)==37,
            'Current new/known finite partition differs')
    require(ledger['summary']==dict(completed_distinct_real_orders=86,
            new_orders_to_best_of_authors_knowledge=49,known_recovered_orders=37),
            'Current finite summary differs')
    scope=ledger['proof_scope']
    require(scope['Lean_finite_orders']==34 and scope['Lean_all_parameter_families']==9 and
            scope['additional_mathematical_and_exact_executable_families']==8 and
            scope['explicitly_announced_families']==17 and
            not scope['large_first_expansions_separately_admitted'],
            'Current formal/finite scope differs')
    return dict(all_checks_passed=True,completed_orders=86,new_orders_to_best_of_authors_knowledge=49,
                known_orders=37,explicit_families=17,additional_families=8,
                additional_finite_orders=sorted(added),Lean_finite_orders=34,Lean_families=9)


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))
