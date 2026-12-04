"""Independent literal C7xC17 energy gate and printed H1388 symmetry check."""
from pathlib import Path
import argparse,hashlib,importlib.util,json,time

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--repo',type=Path,default=Path.cwd());ap.add_argument('--manifest',type=Path,default=Path(__file__).with_name('manifest.json'));ap.add_argument('--output',type=Path,default=Path(__file__).with_name('independent-preflight-check.json'));a=ap.parse_args();start=time.perf_counter()
 manifest=json.loads(a.manifest.read_text());qr7={1,2,4};qr17={pow(t,2,17)for t in range(1,17)}
 def cl(x,qr):return 0 if x==0 else 1 if x in qr else 2
 energies={};wordcounts={}
 for word in range(512):
  # Expand actual seven by seventeen binary array; no spectral formulas.
  values=[[1-2*((word>>(3*cl(x,qr7)+cl(y,qr17)))&1)for y in range(17)]for x in range(7)]
  coarse=sum(map(sum,values));e17=sum(sum(row)**2 for row in values);e7=sum(sum(values[x][y]for x in range(7))**2 for y in range(17))
  energies.setdefault(coarse,set()).add((e7,e17));wordcounts[coarse]=wordcounts.get(coarse,0)+1
 results=[]
 for m in manifest['models']:
  if m['order']!=2876:continue
  flags=[];rr=[]
  for axis,k in(('p',0),('r',1)):
   target=m[axis+'_projection_energy_target'];reach={0};minimum=0
   for row in m['rows']:
    for coarse in row:
     options={e[k]for e in energies[coarse]};minimum+=min(options)
     reach={v+e for v in reach for e in options if v+e<=target+2048}
   flag=target in reach;flags.append(flag)
   assert flag==m[axis+'_projection_energy_feasible']
   rr.append(dict(axis=axis,target=target,minimum_energy=minimum,target_reachable=flag,nearest_below=max((e for e in reach if e<target),default=None),nearest_above=min((e for e in reach if e>target),default=None)))
  assert not all(flags)
  assert m['counts_per_coarse_entry']==[[wordcounts[c]for c in row]for row in m['rows']]
  results.append(dict(id=m['id'],rows=m['rows'],gates=rr))
 assert len(results)==4
 # Check the retained printed literal H1388 control without building a matrix.
 ctrl=a.repo/'certificates/scalar-lift/lower-order-pivot-20261128/paired-hadamard-primary/rebuild_bordered_controls.py'
 spec=importlib.util.spec_from_file_location('printed_control',ctrl);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
 rows=[mod.signs_hex(s,342).reshape(6,57)for s in mod.DATA1388['a']]
 h=4;assert len({pow(h,k,19)for k in range(9)})==9 and pow(h,9,19)==1
 perm=[next(y for y in range(57)if y%3==x%3 and y%19==h*x%19)for x in range(57)]
 origins=[];paf=[0]*342
 for row in rows:
  origins.append([t for t in range(57)if all(row[q,(x+t)%57]==row[q,(perm[x]+t)%57]for q in range(6)for x in range(57))])
  for dq in range(6):
   for dn in range(57):paf[57*dq+dn]+=sum(int(row[q,x])*int(row[(q+dq)%6,(x+dn)%57])for q in range(6)for x in range(57))
 assert paf==[1368]+[-20]*56+[4]*(5*57)
 result=dict(schema='C6-FFFF-independent-preflight-check-v1',success=True,
   scope='Literal finite C7xC17 projected energy and ordinary-set DP, independent of selector bitset DP. This excludes the fixed independent-QR7xQR17 source model, not the Hadamard order or other symmetry actions.',
   N119_all512_literal_fibres_expanded=True,N119_complete_weighted_coarse_profiles_checked=4,N119_FFFF_models_excluded_by_projection_energy=True,N119=results,
   H1388=dict(known_printed_core_PAF_all342_shifts_verified=True,QR19_generator=h,all57_N_translation_origins_checked_for_each_row=True,row_origins_with_QR19_invariance=origins,supported_in_same_independent_QR_model=False,recommended_sampler_control='Injected positive collision drawn from the sampler word domain; label synthetic, not a Hadamard source.'),
   manifest_sha256=digest(a.manifest),printed_control_source_sha256=digest(ctrl),checker_sha256=digest(Path(__file__)),seconds=time.perf_counter()-start)
 a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
