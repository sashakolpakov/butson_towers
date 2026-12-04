from pathlib import Path
import json,subprocess,time,hashlib
root=Path('/tmp/q6-targeted-search')
s=json.loads(Path('/tmp/q6-chart-selection/selection.json').read_text())
results=[];start=time.monotonic()
for case in s['cells']:
 for chart in case['profiles']:
  if not(chart['p_projection_energy_feasible']and chart['r_projection_energy_feasible']):continue
  p,r=case['p'],case['r']
  if p%4==1 and r%4==3:p,r=r,p
  if p%4!=3:continue
  out=root/f'H{case["order"]}-p{p}-r{r}-c{chart["coarse_profile_index"]}'
  out.mkdir(exist_ok=True)
  inp=out/'input.txt';inp.write_text('\n'.join(' '.join(map(str,row[:4]))for row in chart['centered_rows'])+'\n')
  subprocess.run([str(root/'search'),str(p),str(r),str(inp),str(out),'10','2000000'],check=True)
  result=json.loads((out/'result.json').read_text())
  result['original_chart']=chart;result['field_factors']=[p,r];result['original_group']='C6 x additive(F_p) x additive(F_r); multiplicative quadratic-residue orbits on each field factor'
  results.append(result)
  (root/'results.json').write_text(json.dumps(dict(scope='Only the specified full-Q-reflection field-product QR multiplier cells; no whole-order exclusion or new matrix claim',elapsed_seconds=time.monotonic()-start,native_source_sha256=hashlib.sha256((root/'search.cpp').read_bytes()).hexdigest(),results=results),indent=2)+'\n')
  if result['exact_matches']:
   print('MATCH',out,flush=True)
