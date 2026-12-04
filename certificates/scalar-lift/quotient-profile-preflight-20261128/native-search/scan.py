from pathlib import Path
from itertools import product
from collections import Counter
import importlib.util,json,math
p=Path('/Users/sasha/butson_towers/experiments/scalar_lift/quotient_profiles.py');s=importlib.util.spec_from_file_location('qp',p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
cases=[(9,11),(11,13),(7,23),(9,19),(3,61),(5,37),(7,29),(11,19),(3,73),(3,79),(13,19),(3,83),(7,37),(27,11),(7,47),(3,113),(19,19),(9,43),(13,31)]
def centered(row):
 ans=[]
 for t in range(6):
  r=tuple(row[(j+t)%6]for j in range(6))
  if all(r[j]==r[-j%6]for j in range(6)):
   ans.extend((r,tuple(-v for v in r)))
 return min(ans)
allcharts=[]
for p,r in cases:
 if p%4==1 and r%4==3:p,r=r,p
 weights=[a*b for a in (1,(p-1)//2,(p-1)//2)for b in (1,(r-1)//2,(r-1)//2)]
 counts=Counter(sum(w*z for w,z in zip(weights,ss))for ss in product((-1,1),repeat=9))
 data=m.build_catalogue(p*r,orbit_weights=weights)
 charts=[]
 for i,v in enumerate(data['profiles']):
  if not all(v['vertex_reflective_rows']):continue
  rs=[centered(tuple(row))for row in v['rows']]
  costs=[math.prod(counts[row[j]]for j in range(4))for row in rs]
  chart=dict(p=p,r=r,order=24*p*r+20,coarse_id=i,profiles=rs,pool_raw_costs=costs,
   sum_raw_pool_words=sum(costs),max_raw_pool_words=max(costs))
  charts.append(chart);allcharts.append(chart)
 print(json.dumps(dict(order=24*p*r+20,p=p,r=r,profiles=data['statistics']['profiles'],reflected_profiles=len(charts),
   cheapest=min((x['sum_raw_pool_words']for x in charts),default=None))))
allcharts.sort(key=lambda c:(c['sum_raw_pool_words'],c['order']))
Path('/tmp/q6-targeted-search/charts.json').write_text(json.dumps(dict(scope='Complete coarse profile charts; no binary sources or endpoint existence claimed',charts=allcharts),indent=2)+'\n')
