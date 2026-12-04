from pathlib import Path
import json,subprocess,time,hashlib
root=Path('/tmp/q6-targeted-search');selection=json.loads(Path('/tmp/q6-targeted-search/multiple-free-selection.json').read_text())
results=[];start=time.monotonic()
for chart in selection['models']:
 p,r=chart['p'],chart['r']
 if p%4==1 and r%4==3:p,r=r,p
 mode=''.join('F'if free else'R'for free in chart['free_rows'])
 out=root/f'dedup-multiple-H{chart["order"]}-p{p}-r{r}-c{chart["coarse_profile_index"]}-{mode}';out.mkdir(exist_ok=True)
 inp=out/'input.txt';inp.write_text('\n'.join(' '.join(map(str,row))for row in chart['rows'])+'\n')
 subprocess.run([str(root/'search_dedup'),str(p),str(r),mode,str(inp),str(out),'30','5000000'],check=True)
 result=json.loads((out/'result.json').read_text());result['selection_chart']=chart
 results.append(result)
 (root/'dedup-multiple-results.json').write_text(json.dumps(dict(scope='Only specified independent-QR finite-field product cells; two or three fine rows loseQinversion,others retain it. Not full source/order exhaustion.',source_sha256=hashlib.sha256((root/'search_dedup.cpp').read_bytes()).hexdigest(),seconds=time.monotonic()-start,results=results),indent=2)+'\n')
 if result['exact_matches']:print('MATCH',out,flush=True)
