import json,sys,time
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
import numpy as np
from experiments.scalar_lift import williamson_axis_cp as cp
from experiments.scalar_lift import williamson_symmetry as w
out=Path('/tmp/lower-order-pivot-20261128')
results=[]
for p,m,target,budget in [(13,4,[5,-3,-3,-3],2),(463,22,[23,-21,-21,-21],20)]:
 data=w.chart(p,m,'identity');model,axes,negative,info=cp.build(data,target,gauge=True)
 # S3 on equal-net tail labels: each new tail color appears in order1,2,3.
 # Every tail-label orbit has a representative accepted by this automaton.
 transitions=[]
 for k in range(4):
  for label in range(k+1):transitions.append((k,label,k))
  if k<3:transitions.append((k,k+1,k+1))
 model.add_automaton(axes,0,[0,1,2,3],transitions)
 solver=cp._solver_module().CpSolver();solver.parameters.num_search_workers=1
 solver.parameters.max_time_in_seconds=budget;solver.parameters.random_seed=20261128
 status=solver.solve(model)
 r=dict(p=p,m=m,mu=data['mu'],action='identity',target=target,status=solver.status_name(status),
        model=info,wall_seconds=solver.wall_time,branches=solver.num_branches,conflicts=solver.num_conflicts,
        additional_symmetry='S3 tail-label first-occurrence precedence',new_order_claimed=False)
 if status in (cp._solver_module().OPTIMAL,cp._solver_module().FEASIBLE):
  a=[solver.value(v) for v in axes];s=[1-2*solver.value(v) for v in negative]
  rows=w.expand(a,s,data);r.update(axes=a,signs=s,rows=rows.tolist(),independent_verification=w.verify_source(rows,data))
 results.append(r);(out/'cp-identity-results.json').write_text(json.dumps(results,indent=2)+'\n')
 print(json.dumps({k:v for k,v in r.items() if k not in ['axes','signs','rows','independent_verification']}),flush=True)
 if p==13:assert 'rows' in r
