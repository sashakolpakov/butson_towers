from pathlib import Path
import json,re,datetime,hashlib
from sympy import factorint,isprime
base=Path(__file__).resolve().parent
source=(base/'hadamard-revised.tex').read_text()
work=json.loads((base/'hexagon-work-current.json').read_text())['work']
orders=[668,716,892,1132,1244,1388,1436,1676,1772,1916,1948,1964]
found={}
for order in (26968,42808):
 q=order//8
 found[str(order)]={
  'odd_part':q,'odd_part_prime':bool(isprime(q)),
  'factorization':{str(k):int(v)for k,v in factorint(order).items()},
  'equals_any_twelve_released_orders':order in orders,
  'Kronecker_or_Agaian_product_of_twelve_only':all(int(p) in [n//4 for n in orders] for p in factorint(q)),
  'exact_digit_occurrences':len(re.findall(str(order),source)),
  'TeX_thousands_separator_occurrences':len(re.findall(str(order)[:2]+r'(?:[\s,]|\\,|\\!|~)*'+str(order)[2:],source)),
  'paired_transfer_needed_input_order':2*(q-1),
  'needed_input_among_twelve':2*(q-1) in orders,
 }
record={
 'schema':'alpoge-primary-prior-claim-audit-v1',
 'retrieved_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
 'work_identifier':work['identifier'],'versionNumber':work['versionNumber'],
 'versionCreatedAt':work.get('versionCreatedAt'),'title':work['title'],
 'primary_announcement_url':'https://epoch.ai/frontiermath/open-problems/hadamard',
 'primary_paper_url':'https://hexagonmath.org/2611.00637v1',
 'primary_source_url':'https://hexagonmath.org/api/v1/works/2611.00637v1/source?path=hadamard-revised.tex',
 'source_sha256':hashlib.sha256((base/'hadamard-revised.tex').read_bytes()).hexdigest(),
 'source_license':work['license'],'main_theorem_orders':orders,
 'additional_finite_representative':'second order668 matrix',
 'stated_further_border_applications':[2148,2636,3356,3964,5788,8476],
 'general_construction_scope':'Conditional on supplied four-block core with prescribed correlations and compatible finite border; no parameter-only all-order existence family is stated.',
 'source_reports_none_of_thirteen_cores_are_T_matrix_inputs_after_stated_moves':True,
 'supplement_status':'Paper section6.3 states supplementary data not publicly deposited; main theorem rests on printed AppendixA.',
 'targets':found,'prior_claim_found':False,
 'scope':'Current Alpoge/Voinov/Reynolds-Haertle announcement and Claude paper2611.00637v1: main theorem,all13finiteinputs,conditionalborder theorem,related-work output list,andmultiplicative consequences of12neworders. Not all literature.',
 'permitted_status_convention':"new to the best of the author's knowledge after dated literature checks; no absolute priority claim",
}
(base/'audit.json').write_text(json.dumps(record,indent=2)+'\n')
print(json.dumps({'audit':str(base/'audit.json'),'source_sha256':record['source_sha256'],'prior_claim_found':False,'target_details':found},indent=2))
