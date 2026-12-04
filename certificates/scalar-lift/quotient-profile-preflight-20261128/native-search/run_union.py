from pathlib import Path
import json,subprocess,time,hashlib
root=Path(__file__).resolve().parent
selection=json.loads(Path('/tmp/q6-chart-selection/selection.json').read_text())
results=[];start=time.monotonic();native_total=0
for cell in selection['cells']:
 for chart in cell['profiles']:
  if not(chart['p_projection_energy_feasible']and chart['r_projection_energy_feasible']):continue
  if native_total>=120:break
  p,r=cell['p'],cell['r']
  if p%4==1 and r%4==3:p,r=r,p
  out=root/f'union-H{cell["order"]}-c{chart["coarse_profile_index"]}';out.mkdir(exist_ok=True)
  inp=out/'input.txt';inp.write_text('\n'.join(' '.join(map(str,row))for row in chart['centered_rows'])+'\n')
  subprocess.run([str(root/'search_union'),str(p),str(r),'UUUU',str(inp),str(out),str(min(20,120-native_total)),'5000000'],check=True)
  result=json.loads((out/'result.json').read_text());native_total+=result['seconds'];result['selection_chart']=chart;results.append(result)
  (root/'union-results.json').write_text(json.dumps(dict(scope='Each independent sign row lies in the union of R/P/S/B coupled-action models at a fixed coarse row. Full-key PAF dedup inside that union preserves existence only. No Hadamard order exclusion or matrix equivalence classification.',source_sha256=hashlib.sha256((root/'search_union.cpp').read_bytes()).hexdigest(),seconds=time.monotonic()-start,native_seconds=native_total,results=results),indent=2)+'\n')
  if result['exact_matches']:print('MATCH',out,flush=True)
