from pathlib import Path
import json,shutil,hashlib,tarfile
import numpy as np
P=Path(__file__).resolve().parent; O=Path('/tmp/universal-paired-OD-packet');O.mkdir(exist_ok=True)
for x in P.iterdir():
 if x.is_file() and (x.suffix in ('.py','.cpp','.json','.txt','.npy')):shutil.copy2(x,O/x.name)
for name in ['all-T5','all-T7']:
 shutil.copytree(P/name,O/name,dirs_exist_ok=True)
shutil.copy2('/tmp/paired-hadamard-primary/4792/evidence/wt23.txt',O/'wt23.txt')
reg=json.loads(Path('/Users/sasha/butson_towers/certificates/scalar-lift/williamson-symmetry-controls.json').read_text())['known_T_inputs']
seeds={str(t):next(x['rows'] for x in reg if x['t']==t) for t in [3,5,7,9,13]}
seeds['3']=[[1,0,0],[0,1,0],[0,0,1],[0,0,0]]
(O/'T-seeds.json').write_text(json.dumps(seeds,indent=2)+'\n')
s=(O/'make_templates.py').read_text();start=s.index('ROOT=');end=s.index('in_idx=')
s=s[:start]+"OUT=Path(__file__).resolve().parent;data=[dict(t=int(k),rows=v) for k,v in json.loads((OUT/'T-seeds.json').read_text()).items()]\n"+s[end:]
(O/'make_templates.py').write_text(s)
s=(O/'primary52_control.py').read_text().replace("Path('/tmp/universal-paired-OD')","Path(__file__).resolve().parent")
(O/'primary52_control.py').write_text(s)
conditional=[]
for n,merges in [(20,['12','14','23','34']),(36,['14','23'])]:
 for m in merges:
  d=json.loads((P/f'search{n}-merge{m}.json').read_text())
  conditional.append(dict(template_order=n,equation=f'x{m[0]}=x{m[1]}',indices='zero-based',row_pairs=d['row_pairs'],column_pairs=d['column_pairs'],template_file=f'OD{n}.txt'))
(O/'conditional-pairings.json').write_text(json.dumps(conditional,indent=2)+'\n')
(O/'README.md').write_text('''# Paired orthogonal-design finite search packet

This packet preserves exact finite results for a selected Sage Goethals-Seidel / Cooper-Wallis construction. It makes no new Hadamard-order claim and no global nonexistence claim for orthogonal designs or pairings of other matrices.

`all-T5/status.json` exhausts all 8^5 = 32768 signed-unit cyclic words, checks summed literal periodic autocorrelation, and completely searches row/column pair partitions for all 3840 T sources. No universal paired OD20 occurs in this selected construction. `all-T7/status.json` analogously exhausts all 8^7 = 2097152 words and all 37632 T sources; no universal paired OD28 occurs. No source normalization or equivalence quotient was used.

Universal means all four variables are independent. A valid block has odd sign parity and even occurrence of each variable. The row-pair backtracking computes per-column signatures; equal multiplicities between each signature and its required complement are necessary and sufficient for a compatible column pairing. It is an exact partial-state prune. Every found solution is rechecked with all four original variable labels. See the independent audit supplied separately by another process.

Conditional positive retained-seed templates and exact zero-based pair lists are in `conditional-pairings.json`: OD20 with x1=x2, x1=x4, x2=x3, or x3=x4; OD36 with x1=x4 or x2=x3. The corresponding other single-pair identifications and retained OD28 are fully negative as individual result JSONs state. This is not a classification over all T sources with variable identifications.

The primary universal OD12 and conditional OD52 controls pass. The latter uses the author's exact T13 source and x1=x2, not the different retained T13. `template-Gram-controls.json` and `primary52-symbolic-control.json` verify the coefficient OD identities. `actual-equal-member-controls.json` substitutes explicit WT3 and primary WT23 into each of the six conditional positives, verifies full integer Gram and every paired block, and tests determinant-sign rank one. All 12 determinant-sign patterns fail that rank-one test. This is a property of these pairings, not proof that no other pairing is a complex realification.

Rebuild with a C++17 compiler:

    c++ -O3 -std=c++17 search.cpp -o search
    c++ -O3 -std=c++17 all_seed_search.cpp -o all-seeds
    ./search OD12.txt control12-replay.json 5
    ./search OD52-primary.txt control52-replay.json 5 1 2
    ./all-seeds 5 replay-all-T5 60
    ./all-seeds 7 replay-all-T7 60

Python replay uses NumPy only: `python3 make_templates.py`, `python3 primary52_control.py`, `python3 actual_equal_member_controls.py`. The coefficient templates and all source rows are included, so no production repository is needed. The source files contain their literal enumeration conventions and finite completeness flags. Runtime flags are preserved as originally measured and may differ on replay.

The WT23 input is a primary published control from https://github.com/jeff-kline/hadamard-order-4792, evidence/wt23.txt. The universal12 and conditional52 controls are from the author's primary repositories hadamard-order-15896 and hadamard-order-4792. This packet is exploratory evidence, not an author-independent mathematical priority claim.
''')
manifest=[]
for x in sorted(O.rglob('*')):
 if x.is_file() and x.name!='manifest-sha256.json':manifest.append(dict(path=str(x.relative_to(O)),bytes=x.stat().st_size,sha256=hashlib.sha256(x.read_bytes()).hexdigest()))
(O/'manifest-sha256.json').write_text(json.dumps(manifest,indent=2)+'\n')
archive=O.with_suffix('.tar.gz')
with tarfile.open(archive,'w:gz') as tf:tf.add(O,arcname=O.name)
print(json.dumps(dict(path=str(O),files=len(manifest),archive=str(archive),bytes=archive.stat().st_size,sha256=hashlib.sha256(archive.read_bytes()).hexdigest())))
