"""Exact formal closure of Hadamard existence under specified classical rules.

Input leaves certify H(4*a_i). Output H(2**E*product(a_i)). E is minimal
only among trees built from the 2-, 4-, and 12-input rules listed here.
No matrix, source witness, global order novelty, or new theorem is claimed.
"""
from __future__ import annotations
import argparse,json
from math import prod

RULES={2:3,4:4,12:9}

def exponent_catalogue(limit=64,rules=RULES):
    if type(limit)is not int or not 1<=limit<=256:raise ValueError('limit must be1..256')
    exponents={1:2};plans={1:None}
    for n in range(2,limit+1):
        best=None
        for arity,output_exponent in sorted(rules.items()):
            if n<arity:continue
            dp={(0,0):(0,())}
            for used in range(1,arity+1):
                for total in range(used,n-(arity-used)+1):
                    candidates=[]
                    for width in range(1,min(n-arity+1,total-used+1)+1):
                        earlier=dp.get((used-1,total-width))
                        if earlier is not None:
                            candidates.append((earlier[0]+exponents[width],earlier[1]+(width,)))
                    if candidates:dp[used,total]=min(candidates)
            subtotal,parts=dp[arity,n]
            candidate=(subtotal+output_exponent-2*arity,arity,parts)
            if best is None or candidate<best:best=candidate
        if best is None:raise ValueError('rules cannot build the requested leaf count')
        exponents[n]=best[0];plans[n]=dict(arity=best[1],parts=best[2])
    return exponents,plans

def proof_tree(n,plans,start=0):
    if n==1:return dict(rule='input',input_index=start)
    p=plans[n];children=[];cursor=start
    for width in p['parts']:
        children.append(proof_tree(width,plans,cursor));cursor+=width
    return dict(rule=f'product_{p["arity"]}',arity=p['arity'],children=children)

def verify_tree(tree,input_orders,rules=RULES):
    if tree['rule']=='input':
        index=tree['input_index']
        if type(index)is not int or not 0<=index<len(input_orders):raise ValueError('invalid input index')
        n=input_orders[index]
        if type(n)is not int or n<=0 or n%4:raise ValueError('input orders must bepositive multiplesof4')
        return n,[tree['input_index']]
    k=tree['arity']
    if type(k)is not int or k not in rules or tree['rule']!=f'product_{k}':raise ValueError('invalid product-rule arity or label')
    children=[verify_tree(child,input_orders,rules)for child in tree['children']]
    if len(children)!=k:raise ValueError('invalid product-rule arity')
    # Every child is an existing H(4*b); apply the stated old theorem.
    if any(order%4 for order,indices in children):raise ValueError('nonmultipleof4 intermediate')
    return 2**rules[k]*prod(order//4 for order,indices in children),sum((indices for order,indices in children),[])

def verify_certificate(tree,input_orders,target_order,rules=RULES):
    """Check rule arithmetic and leaf use, conditional on H(input_orders[i]).

    This does not verify that any input Hadamard matrix exists. The caller
    must supply those existence hypotheses independently; divisibility by
    four is only an arithmetic well-formedness check.
    """
    if type(target_order)is not int or target_order<=0:raise ValueError('invalid target order')
    value,indices=verify_tree(tree,input_orders,rules)
    if sorted(indices)!=list(range(len(input_orders))):raise ValueError('inputs missing or duplicated')
    if value!=target_order:raise ValueError('target order disagrees with product proof')
    return True

def count_enumeration(n):
    """Independent integer enumeration: n-1=u2+3*u4+11*u12."""
    if type(n)is not int or n<1:raise ValueError('positive input count required')
    possibilities=[]
    for u12 in range((n-1)//11+1):
        for u4 in range((n-1-11*u12)//3+1):
            u2=n-1-11*u12-3*u4
            possibilities.append((u2+2*u4+7*u12,u2,u4,u12))
    c,u2,u4,u12=min(possibilities)
    return dict(exponent=2+c,normalized_exponent=c,
                rule_counts={'2':u2,'4':u4,'12':u12})

def caterpillar_exponents(limit):
    c={1:0}
    for n in range(2,limit+1):
        c[n]=min(c[n-step]+cost for step,cost in[(1,1),(3,2),(11,7)]if n-step>=1)
    return c

def prime_power(q):
    if type(q)is not int or q<2:return None
    p=2
    while p*p<=q and q%p:p+=1
    if p*p>q:return(q,1)
    remaining=q;power=0
    while remaining%p==0:remaining//=p;power+=1
    return(p,power)if remaining==1 else None

def specialize_uniform(q_values,r_values):
    if len(q_values)!=len(r_values)or not q_values:raise ValueError('paired nonempty parameters required')
    for q,r in zip(q_values,r_values):
        if q%4!=1 or not prime_power(q)or type(r)is not int or r<0:raise ValueError('q=1mod4 prime powers and r>=0 required')
    orders=[1262*(q+1)*q**r for q,r in zip(q_values,r_values)]
    e,plans=exponent_catalogue(len(orders));tree=proof_tree(len(orders),plans)
    target=2**e[len(orders)]*prod(order//4 for order in orders)
    verify_certificate(tree,orders,target)
    provenance=dict(
        status='Previously established all-parameter mathematical construction theorem; not proved by the generic arithmetic checker.',
        formula='H(1262*(q+1)*q^r), q=1mod4 a prime power, r>=0',
        proof_paths=['search/docs/EXTENDED_SPENCE_FAMILIES.md','search/docs/SPENCE_SCALAR_FAMILIES.md'],
        retained_source_record='certificates/scalar-lift/extended-spence-families-20261128.json',
        components='Turyn strong starters, Spence recurrence and the verified T631 orthogonal design',
        matrix_entry_replay_performed_here=False,new_Lean_claim=False)
    hypotheses=[dict(order=order,q=q,r=r,existence_source='retained uniform T631/Spence theorem')for order,q,r in zip(orders,q_values,r_values)]
    return dict(parameters=[dict(q=q,r=r,prime_power=prime_power(q))for q,r in zip(q_values,r_values)],
                input_orders=orders,input_existence_hypotheses=hypotheses,
                input_source_theorem_provenance=provenance,
                conclusion_status='Existence follows from the retained uniform source theorem and the cited classical product rules; no new source matrix is asserted.',
                target_order=target,power_of_two=e[len(orders)],tree=tree)

def tamper_controls():
    from copy import deepcopy
    orders=[4,12,28,52];e,p=exponent_catalogue(4);tree=proof_tree(4,p)
    target=16*prod(n//4 for n in orders);verify_certificate(tree,orders,target)
    cases=[]
    tests=[]
    bad=deepcopy(tree);bad['children'][1]=deepcopy(bad['children'][0]);tests.append(('duplicate_input',bad,orders,target))
    bad=deepcopy(tree);bad['rule']='product_2';tests.append(('wrong_rule_label',bad,orders,target))
    bad=deepcopy(tree);bad['arity']=12;tests.append(('wrong_arity',bad,orders,target))
    bad=deepcopy(tree);bad['children'][0]['input_index']=True;tests.append(('boolean_input_index',bad,orders,target))
    tests.append(('wrong_target',tree,orders,target*2));tests.append(('invalid_input_order',tree,[4,12,28,51],target))
    for label,t,inputs,value in tests:
        try:verify_certificate(t,inputs,value)
        except (ValueError,KeyError,IndexError):cases.append(dict(tamper=label,rejected=True))
        else:raise AssertionError('tamper accepted: '+label)
    return cases

def report(limit=64):
    e,p=exponent_catalogue(limit)
    controls=[]
    for n in range(1,limit+1):
        values=[4*(1+(17*i)%29)for i in range(n)]
        actual,leaves=verify_tree(proof_tree(n,p),values)
        assert sorted(leaves)==list(range(n))
        assert actual==2**e[n]*prod(value//4 for value in values)
        controls.append(dict(leaves=n,exponent=e[n],arithmetic_tree_verified=True,
                             input_existence_assumed_not_verified_here=True))
    # Twelve improves a closure that includes the binary and four-input rules.
    old,_=exponent_catalogue(limit,{2:3,4:4})
    if limit>=12:assert e[12]==9 and old[12]==10
    recurrence=caterpillar_exponents(limit)
    independent=[dict(leaves=n,**count_enumeration(n))for n in range(1,limit+1)]
    for entry in independent:
        assert e[entry['leaves']]==entry['exponent']==2+recurrence[entry['leaves']]
    return dict(schema='scoped-Hadamard-existence-product-closure-v1',
      scope='Formal existence certificates only. Minimal exponent within the declared product-tree rules; no global optimality or matrix/order novelty claim.',
      input_existence_hypotheses=dict(generic_rule='For each i, assume a real Hadamard matrix H(input_orders[i]) has separately been established.',
          generic_checker_scope='Rule arithmetic, positive multiples of four and exact once-only leaf usage; no input matrix-existence verification.',
          uniform_specializations='Input existence is supplied by the separately retained all-parameter T631/Spence theorem, whose provenance accompanies every specialization.'),
      rules=[dict(inputs=k,each_input_order='4*a_i',output_order=f'2^{v} * product(a_i)',output_power_of_two=v)for k,v in RULES.items()],
      source_urls=['https://ajc.maths.uq.edu.au/pdf/7/ocr-ajc-v7-p123.pdf'],
      exponents={str(n):e[n]for n in range(1,limit+1)},
      exponent_with_only_binary_and_four_input={str(n):old[n]for n in range(1,limit+1)},
      proof_trees={str(n):proof_tree(n,p)for n in[4,12]if n<=limit},
      numeric_tree_controls=controls,
      independent_rule_count_enumeration=independent,
      caterpillar_recurrence='c(1)=0; c(r)=min(1+c(r-1),2+c(r-3),7+c(r-11)), omitting invalid indices; E(r)=2+c(r)',
      tamper_rejection_controls=tamper_controls(),
      uniform_numeric_specializations=[specialize_uniform([5,13,17,25],[0,1,0,2]),specialize_uniform([5]*12,[0]*12)],
      uniform_source_substitution=dict(input_order='1262*(q_i+1)*q_i^r_i',hypotheses='q_i odd prime powers congruent1mod4; r_i>=0',
        general_output='2^(E(s)-s) * 631^s * product((q_i+1)*q_i^r_i)',
        integrality='Each q_i+1 is even, so the rational-looking prefactor always gives the integer2^E(s)*product(631*(q_i+1)/2*q_i^r_i).',
        four_input_output='631^4 * product_{i=1}^4((q_i+1)*q_i^r_i)',
        twelve_input_output='631^12/8 * product_{i=1}^12((q_i+1)*q_i^r_i)',
        status='Classical-product corollaries of the existing uniform source theorem, not additional counted new families.'),
      all_checks_passed=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--limit',type=int,default=64);ap.add_argument('--output');a=ap.parse_args()
    result=report(a.limit);text=json.dumps(result,indent=2)+'\n'
    if a.output:open(a.output,'w').write(text)
    print(json.dumps(dict(all_checks_passed=True,limit=a.limit,E12=result['exponents'].get('12'),E64=result['exponents'].get('64'))))
