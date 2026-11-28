from pathlib import Path
import hashlib, importlib.util, itertools, json, struct, sys, time
import numpy as np
ROOT=Path('/Users/sasha/butson_towers')
spec=importlib.util.spec_from_file_location('frame', ROOT/'experiments/scalar_lift/hadamard_frame_search.py')
f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)
OUT=Path('/tmp/hadamard-extreme-head-audit-20261127');OUT.mkdir(exist_ok=True)
FROZEN=ROOT/'.local/source-campaigns/continuing-20261127-v1/frozen'

def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()

reports=[]
for idx,H in [(3,49),(1,42)]:
    started=time.monotonic()
    cfg=json.loads((FROZEN/f'config-{idx}.json').read_text())
    data=f.chart(cfg['p'],cfg['m'],cfg['mu']);n=data['n'];tails=n-1-H
    raw=[]
    for positions in itertools.combinations(range(2,n),tails):
        for colors in itertools.product((1,2,3),repeat=tails):
            a=[0]*n
            for pos,color in zip(positions,colors):a[pos]=color
            raw.append(a)
    arr=np.array(raw,dtype=np.uint8)
    parity=np.zeros((len(raw),len(data['rows'])),dtype=np.uint8)
    for ell,row in enumerate(data['rows']):
        for (i,j,delta),count in row.items():
            if not count%2:continue
            rotated=np.where(arr[:,j]==0,0,1+(arr[:,j]-1+delta)%3)
            parity[:,ell]^=(arr[:,i]==rotated)
    selected=np.where(~np.any(parity,axis=1))[0].tolist()
    survivors=[raw[i] for i in selected]
    # Independent check: literal one-hot support expansion plus exact cyclic bit intersections.
    # Check every raw pattern, with all nonzero shift representatives; compression has separate tests.
    mask=(1<<data['p'])-1
    mismatch=[];literal_survivors=[]
    for rid,a in enumerate(raw):
        b=f.expand([int(2*x) for x in a],data)
        bits=[sum(1<<int(i) for i in np.flatnonzero(row)) for row in b]
        passed=True
        for s in data['shifts']:
            corr=sum((v&(((v>>s)|(v<<(data['p']-s)))&mask)).bit_count() for v in bits)
            if corr%2:
                passed=False;break
        if passed:literal_survivors.append(rid)
        if passed != (rid in selected):mismatch.append(rid)
    assert not mismatch and literal_survivors==selected
    tag=f'p{data["p"]}-H{H}'
    rawpath=OUT/f'{tag}-raw-axes.json';rawpath.write_text(json.dumps(raw,separators=(',',':'))+'\n')
    survivorpath=OUT/f'{tag}-survivors.json';survivorpath.write_text(json.dumps(survivors,separators=(',',':'))+'\n')
    ranks=[];statuses={}
    for a in survivors:
        try:
            sys=f.affine_sign_system(a,data,cfg['head_net'],cfg['tail_net'],int(cfg['fixed_first_head_negative']))
            d=len(sys['basis']);ranks.append(d);st=f'nullity_{d}'
        except ValueError as exc:st=str(exc)
        statuses[st]=statuses.get(st,0)+1
    if survivors:
        f.write_pool(OUT/f'{tag}-pool.bin',data,survivors,cfg['head_net'],cfg['tail_net'],int(cfg['fixed_first_head_negative']))
    report=dict(p=data['p'],m=data['m'],mu=data['mu'],n=n,nonorigin_head_count=H,tail_count=tails,
      first_head_axis_fixed=True,first_head_negative=bool(cfg['fixed_first_head_negative']),
      head_net=cfg['head_net'],tail_net=cfg['tail_net'],raw_axis_words=len(raw),parity_survivors=len(survivors),
      literal_parity_survivor_ids=literal_survivors,compressed_and_literal_parity_agree=True,
      sign_system_status=statuses,raw_axes_sha256=digest(rawpath),survivors_sha256=digest(survivorpath),
      scope='Complete raw first-head-axis gauge extreme-head stratum; parity is sign independent. Source-orbit exclusion needs first-sign gauge and complete subsequent finite sign enumeration.',
      seconds=time.monotonic()-started)
    (OUT/f'{tag}-census.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report),flush=True);reports.append(report)
(OUT/'summary.json').write_text(json.dumps(reports,indent=2)+'\n')
