"""Recompute all captured campaign totals from retained per-job raw results."""
from pathlib import Path
from collections import Counter
import hashlib,json
b=Path(__file__).resolve().parent
snap=json.loads((b/'campaign-snapshot.json').read_text())
results={}
for item in snap['inputs']:
    raw=(b/'campaign-results'/f'{item["job_id"]:08d}.json').read_bytes()
    assert hashlib.sha256(raw).hexdigest()==item['result_sha256']
    results[item['job_id']]=json.loads(raw)
# Each captured native output identifies p and mode unambiguously; split the
# two ordinary T919 profiles by their retained explicit head_filter.
for profile in snap['profiles']:
    spec=profile['profile'];totals=Counter();n=0
    for r in results.values():
        if r['p']!=spec['p']:continue
        if ('headless_axes' in r)!=(spec['mode']=='headless'):continue
        if spec['mode']=='search' and spec['heads'] is not None and r['head_filter']!=spec['heads']:continue
        n+=1
        for key in profile['totals']:
            if key in r:totals[key]+=r[key]
    assert n==profile['jobs_with_result_snapshot']
    for key,value in profile['totals'].items():assert totals[key]==value,(key,totals[key],value)
assert not any(r.get('T_sequence_verified',False) for r in results.values())
print(json.dumps({'all_captured_totals_replayed':True,'native_results':len(results),'profiles':len(snap['profiles']),'captured_utc':snap['captured_utc']},indent=2))
