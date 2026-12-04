from pathlib import Path
import json,subprocess,time,hashlib
root=Path('/tmp/q6-targeted-search');selection=json.loads(Path('/tmp/q6-chart-selection/selection.json').read_text())
results=[];start=time.monotonic()
for cell in selection['cells']:
 for chart in cell['profiles']:
  if not(chart['p_projection_energy_feasible']and chart['r_projection_energy_feasible']):continue
  p,r=cell['p'],cell['r']
  if p%4==1 and r%4==3:p,r=r,p
  for twist in ('P','S','B'):
   if time.monotonic()-start>40:break
   mode=twist*4;out=root/f'twist-H{cell["order"]}-c{chart["coarse_profile_index"]}-{mode}';out.mkdir(exist_ok=True)
   inp=out/'input.txt';inp.write_text('\n'.join(' '.join(map(str,row))for row in chart['centered_rows'])+'\n')
   subprocess.run([str(root/'search_twisted'),str(p),str(r),mode,str(inp),str(out),'3','2000000'],check=True)
   result=json.loads((out/'result.json').read_text());result['selection_chart']=chart;results.append(result)
   (root/'twisted-results.json').write_text(json.dumps(dict(scope='Common all-row Q-inversion coupled to nonsquare class-swap on first/second/both finite-field factors. Only selected independentQRfield-product models; no fullHadamardorderexhaustion.',source_sha256=hashlib.sha256((root/'search_twisted.cpp').read_bytes()).hexdigest(),seconds=time.monotonic()-start,results=results),indent=2)+'\n')
   if result['exact_matches']:print('MATCH',out,flush=True)
