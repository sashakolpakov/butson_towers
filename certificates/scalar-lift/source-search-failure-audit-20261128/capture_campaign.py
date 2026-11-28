from pathlib import Path
from collections import Counter
import datetime, hashlib,json,sqlite3
ROOT=Path('/Users/sasha/butson_towers')
out=Path('/tmp/hadamard-failure-analysis-20261128-v1')
campaign=ROOT/'.local/source-campaigns/continuing-20261127-v1'
plan=json.loads((campaign/'plan.json').read_text())
con=sqlite3.connect(f'file:{campaign}/campaign.sqlite3?mode=ro',uri=True);con.row_factory=sqlite3.Row
jobs=[dict(r) for r in con.execute('select * from jobs order by id')];con.close()
profiles=[];inputs=[]
cache=out/'campaign-results';cache.mkdir(exist_ok=True)
for i,p in enumerate(plan['profiles']):
    totals=Counter(); states=Counter();records=0
    for j in jobs:
        if j['profile_index']!=i:continue
        states[j['state']]+=1
        result=campaign/'jobs'/f'{j["id"]:08d}'/'result.json'
        if not result.exists():continue
        raw=result.read_bytes();r=json.loads(raw);records+=1
        (cache/f'{j["id"]:08d}.json').write_bytes(raw)
        inputs.append({'job_id':j['id'],'state':j['state'],'result_sha256':hashlib.sha256(raw).hexdigest()})
        for key in ['field_parameters_sampled','axis_patterns_sign_lifted','affine_sign_assignments_covered','mod8_passed','DC_passed_after_mod8','mod4_inconsistent','rank_limit_skipped','seconds','headless_axes','sign_kernel_cardinality_sum','mod8','DC']:
            if key in r:totals[key]+=r[key]
    profiles.append({'profile':p,'job_states':dict(states),'jobs_with_result_snapshot':records,'totals':dict(totals)})
report={'captured_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'campaign':str(campaign),'profiles':profiles,'job_states':dict(Counter(j['state'] for j in jobs)),'inputs':inputs,'live_status':json.loads((campaign/'status.json').read_text()),'scope':'Read-only capture: cumulative result per job counted once. Running snapshots are partial; running headless jobs may lack result. Sum of wall durations is not elapsed time or CPU time.'}
(out/'campaign-snapshot.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:report[k] for k in ['captured_utc','job_states','profiles']},indent=2))
