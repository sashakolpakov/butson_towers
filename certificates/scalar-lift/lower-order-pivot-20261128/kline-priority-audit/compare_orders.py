from pathlib import Path
import datetime,hashlib,json
from sympy import isprime,factorint,integer_nthroot
root=Path(__file__).resolve().parent
inventory_path=Path('/Users/sasha/butson_towers/certificates/scalar-lift/completed-order-inventory.json')
inv=json.loads(inventory_path.read_text());ours=inv['completed_new_real_orders']
finite={
 'new-hadamard-orders-above-10000':[159052,824332,22425772,25072,46192,47968],
 'hadamard-orders-7516-14556-16012':[7516,14556,16012,30068,58228,64012,80092],
 'hadamard-order-15896':[15896,18008,18296,23096],
 'hadamard-order-4792':[4792],
 'hadamard-orders-5164-and-8332':[5164,8332]}
rows=[]
for N in ours:
 odd=N//4;q=odd-2
 r=dict(order=N,odd_part=odd,source_multiplier=N//2524,mod8=N%8,
   explicit_finite_output_matches=[k for k,v in finite.items() if N in v],
   paired_final_family_8_26w_plus_1_possible=N%8==0,
   paired_final_family_8_6w_plus_1_possible=N%8==0,
   Golay_16_times_m_plus_n_possible=N%16==0,
   weighing_transfer_q=q,weighing_transfer_q_prime=bool(isprime(q)),
   weighing_transfer_q_mod4=q%4,
   ordinary_Miyamoto_I_prime_power_parameter=odd,
   ordinary_Miyamoto_I_factorization={str(k):int(v) for k,v in factorint(odd).items()})
 if N%16==12:
  base=(odd-1)//2;powers=[]
  for exponent in range(2,base.bit_length()+1):
   candidate,exact=integer_nthroot(base,exponent)
   if exact:powers.append([int(candidate),exponent])
  r.update(conference_power_candidate_n_to_r=base,conference_power_r_ge_2_solutions=powers,
    Golay_g_first=(N-12)//16,Golay_g_second=(N-44)//16)
  if isprime(q):
   r.update(conference_power_r1_required_QC_order=base+1,
    binary_Golay_g_first_factorization={str(k):int(v) for k,v in factorint((N-12)//16).items()},
    binary_Golay_g_second_factorization={str(k):int(v) for k,v in factorint((N-44)//16).items()})
 if (N-28)%64==0:
  n=(N-28)//64;r['conference_core_7516_candidate_n']=n;r['conference_core_7516_prime_required']=16*n+5
 rows.append(r)
assert all(not r['explicit_finite_output_matches'] for r in rows)
assert all(r['mod8']==4 for r in rows)
assert all(not r.get('conference_power_r_ge_2_solutions') for r in rows)
assert [r['order'] for r in rows if r['weighing_transfer_q_prime'] and r['weighing_transfer_q_mod4']==1]==[184252,275116]
meta=[]
for name in finite:
 repo=json.loads((root/name/'repository.json').read_text());releases=json.loads((root/name/'releases.json').read_text());commits=json.loads((root/name/'paper-commits.json').read_text())
 meta.append(dict(repository=name,url='https://github.com/jeff-kline/'+name,repo_created_at=repo['created_at'],
  releases=[dict(tag=x['tag_name'],published_at=x['published_at'],url=x['html_url']) for x in releases],
  oldest_paper_commit=dict(sha=commits[-1]['sha'],author_date=commits[-1]['commit']['author']['date'],committer_date=commits[-1]['commit']['committer']['date']),
  latest_paper_commit=commits[0]['sha']))
oldwork=json.loads(Path('/tmp/hexagon-2611-01070-work.json').read_text())['work']
public_v1_orders=[7572,17668,22716,32812,42908,58052,73196,78244,93388,98436,108532,128724,153964,229684,295308,386172,4772884,13001124]
record=dict(schema='dated-kline-primary-34-order-overlap-audit-v1',checked_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
 source_inventory=str(inventory_path),source_inventory_sha256=hashlib.sha256(inventory_path.read_bytes()).hexdigest(),
 our_announced_order_count=len(ours),external_explicit_finite_claims=finite,exact_finite_intersection=[],
 our_cached_public_v1=dict(identifier=oldwork['identifier'],version_id=oldwork['versionId'],published_at=oldwork['publishedAt'],orders=public_v1_orders,
   caveat='Cached public primary response; no public timestamp for the additional16 inferred from localgit or under-review submission.'),
 external_primary_metadata=meta,order_parameter_audit=rows,
 interpretation='No overlap found with these explicit external orders or their paired final/conference-power r>=2/Golay output formulas. This is not a comprehensive novelty proof. No existence certificate, Lean proof, frozen package or live status record was modified.')
(root/'34-order-overlap-audit.json').write_text(json.dumps(record,indent=2)+'\n')
print('Explicit intersection',record['exact_finite_intersection'])
print('General weighing transfer prime-eligible',[(r['order'],r['weighing_transfer_q'],r['conference_power_r1_required_QC_order'],r['binary_Golay_g_first_factorization'],r['binary_Golay_g_second_factorization']) for r in rows if r['weighing_transfer_q_prime'] and r['weighing_transfer_q_mod4']==1])
print('7516 core formula candidates',[(r['order'],r['conference_core_7516_candidate_n'],factorint(r['conference_core_7516_prime_required'])) for r in rows if 'conference_core_7516_candidate_n'in r])
print('JSON',root/'34-order-overlap-audit.json')
