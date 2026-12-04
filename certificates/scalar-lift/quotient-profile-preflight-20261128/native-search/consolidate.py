from pathlib import Path
import json, hashlib, shutil
p=Path('/tmp/q6-targeted-search')
def read(n): return json.loads((p/n).read_text())
def sha(n): return hashlib.sha256((p/n).read_bytes()).hexdigest()
s=read('final-summary.json')
s['schema']='bounded-qr-c6-search-summary-v2'
s['scope']='Exact bounded existence searches inside specified QR-invariant C6-times-finite-fields source models. Each exhausted model record is complete at its stated coarse profile and row modes. These overlapping models do not exclude any Hadamard order or classify matrices or phases. No new matrix found in this batch.'
s['native_source_hashes'].update({n:sha(n) for n in ['search-v1.cpp','search.cpp','search_full.cpp','search_dedup.cpp','search_twisted.cpp']})
raw=read('multiple-results.json'); done=read('dedup-multiple-results.json'); twists=read('twisted-results.json')
for cell,attempt in zip(done['results'],raw['results']):
 assert cell['order']==attempt['order'] and cell['modes']==attempt['modes']
 cell['source_variant']='search_dedup.cpp'
 cell['source_sha256']=done['source_sha256']
 cell['earlier_capped_attempt']={'source_variant':'search_full.cpp','source_sha256':raw['source_sha256'],'result':attempt}
for cell in twists['results']:
 cell['source_variant']='search_twisted.cpp';cell['source_sha256']=twists['source_sha256']
s['two_free_cells']=done['results'];s['twisted_common_action_cells']=twists['results']
s['total_completed_two_free_cells']=len(done['results'])
s['total_completed_twisted_cells']=len(twists['results'])
core=s['reflected_cells']+s['mixed_cells']+s['two_free_cells']
allcells=core+s['twisted_common_action_cells']
assert all(x['cell_exhausted'] and x['exact_matches']==0 for x in allcells)
s['total_completed_matching_model_cells']=len(core)
s['total_completed_model_cells_including_empty_row_gates']=len(allcells)
s['model_regions_overlap']=True
s['exact_coordinate_matches']=sum(x['exact_matches'] for x in allcells)
s['final_cell_native_seconds']=sum(x['seconds'] for x in allcells)
s['earlier_two_free_capped_native_seconds']=sum(x['seconds'] for x in raw['results'])
s['source_scope_notes']={
 'field_groups':'N is the additive group of F_p x F_r. Prime powers 9 and 27 are finite fields, not cyclic rings.',
 'R':'Each row independently satisfies f(-q,n)=f(q,n).',
 'F':'Six Q fibres independent in that row; existing independent field-QR invariance retained.',
 'P':'Common source action (-q,h_p*x,y), with h_p a field nonsquare; q=0,3 fibres fixed by the resulting p-QR/NQR class swap.',
 'S':'Common source action (-q,x,h_r*y), with h_r a field nonsquare; q=0,3 fibres fixed by the resulting r-QR/NQR class swap.',
 'B':'Common source action (-q,h_p*x,h_r*y), both field multipliers nonsquare; q=0,3 fibres fixed by both class swaps.',
 'PAF_key_dedup':'Existence-only. Within each fixed coarse row and fixed row mode, retain one actual word per exact complete PAF key; full key equality is tested after hashing. No dedup across rows or modes; not a matrix equivalence classification.',
 'constant_subspace':'N-trivial frequencies omitted from matching keys because prescribed coarse row fixes them exactly; the exceptional N-trivial nonzero-Q total energy is 20.',
 'word_order':'Saved witness words are in join_pool_permutation order and must be unpermuted before independent core replay.',
 'pending':'No match occurred, so no binary core or border completion was asserted.'}
# Bind unchanged Fourier implementation in derivative variants to independently reviewed native source.
def model(n):
 t=(p/n).read_text();return t[t.index('class Model{'):t.index('JoinResult join(')]
assert model('search_full.cpp')==model('search_dedup.cpp')==model('search_twisted.cpp')
s['native_derivative_Fourier_model_checks']={'exact_source_text_equal':True,'base':'search_full.cpp','derivatives':['search_dedup.cpp','search_twisted.cpp'],'Model_source_sha256':hashlib.sha256(model('search_full.cpp').encode()).hexdigest()}
s['literal_dedup_and_twist_verification']=read('literal-dedup-twist-checks.json')
s['dedup_source_limit_note']='The retained run checks its 150000-distinct-class cap before testing whether the next accepted row duplicates an existing class. This can stop a future capped search early, but cannot create a false exhausted record. Neither completed two-free case reached that cap.'
s['selection_manifests']={n:sha(n) for n in ['multiple-free-selection.json']}
s['script_hashes']={n:sha(n) for n in ['scan.py','run.py','run_mixed.py','select_multiple.py','run_multiple.py','run_multiple_dedup.py','run_twists.py','check_dedup_and_twists.py']}
s['existing_programme_context']="The parent Butson Towers programme has 49 orders claimed new to the best of the author's knowledge and 17 explicit infinite families. This batch searches for additional matrices."
u=read('union-results.json')
s['union_cells']=u['results']
s['total_completed_union_cells']=len(u['results'])
s['union_added_PAF_signatures']=sum(sum(sum(a[1:])for a in x['retained_origins_per_row_mode'])for x in u['results'])
s['union_added_PAF_signature_scope']='R is generated first. Counts sum signatures whose retained representative originated in P, S or B beyond the exact R pool at the same fixed coarse row. Counts are per tested row occurrence, and coarse rows can repeat across cells. This is not a matrix count or a count of inequivalent PAFs across different rows or cells.'
s['union_native_seconds']=sum(x['seconds']for x in u['results'])
s['union_cells_overlap_previous_cells']=True
s['total_completed_model_cells_including_empty_row_gates']+=len(u['results'])
s['final_cell_native_seconds']+=s['union_native_seconds']
s['native_source_hashes']['search_union.cpp']=sha('search_union.cpp')
assert model('search_full.cpp')==model('search_union.cpp')
s['native_derivative_Fourier_model_checks']['derivatives'].append('search_union.cpp')
s['union_literal_and_join_controls']=read('union-literal-and-join-controls.json')
s['native_matcher_positive_negative_scope']='Synthetic target made from an actual accepted four-row sum. Three accepted native row keys per pool, permutation [2,0,3,1], scalar partial-sum bound deliberately relaxed. 1-bit hash: 81 hits and one exact planted match; unreachable negative coordinate: 81 hits and zero exact matches. 64-bit controls agree. Not a Hadamard source.'
s['source_scope_notes']['U']='Each independent row belongs to the union of R/P/S/B at its fixed coarse row. Cross-mode full-key dedup retains an actual literal representative and its originating mode.'
s['source_scope_notes']['PAF_key_dedup']='Existence only. Full exact PAF signatures identify homometric rows at the same fixed coarse profile. U permits retaining a representative from any permitted R/P/S/B mode; earlier fixed-mode runs dedup only within their mode. No matrix equivalence classification is claimed.'
# Portable arguments for final native runs, preserving their field-factor order.
cases=[]
for x in s['reflected_cells']:
 c=x['original_chart']['coarse_profile_index'];folder=f"H{x['order']}-p{x['p']}-r{x['r']}-c{c}"
 if x['order']==3452 and c in(0,8):folder=f"H3452-c{c}-extended"
 cases.append(dict(source=x['native_source_variant'],p=x['p'],r=x['r'],modes=None,input=folder+'/input.txt',result=folder+'/result.json',seconds=30,raw_cap=2000000))
for group,prefix,source in [('mixed_cells','mixed','search_full.cpp'),('two_free_cells','dedup-multiple','search_dedup.cpp')]:
 for x in s[group]:
  c=x['selection_chart']['coarse_profile_index'];folder=f"{prefix}-H{x['order']}-p{x['p']}-r{x['r']}-c{c}-{x['modes']}"
  cases.append(dict(source=source,p=x['p'],r=x['r'],modes=x['modes'],input=folder+'/input.txt',result=folder+'/result.json',seconds=40,raw_cap=5000000))
for group,prefix,source in [('twisted_common_action_cells','twist','search_twisted.cpp'),('union_cells','union','search_union.cpp')]:
 for x in s[group]:
  c=x['selection_chart']['coarse_profile_index'];folder=f"{prefix}-H{x['order']}-c{c}"+(('-'+x['modes'])if prefix=='twist'else'')
  cases.append(dict(source=source,p=x['p'],r=x['r'],modes=x['modes'],input=folder+'/input.txt',result=folder+'/result.json',seconds=20,raw_cap=5000000))
for c in cases:assert(p/c['input']).exists()and(p/c['result']).exists()
(p/'replay-cases.json').write_text(json.dumps(dict(scope='Portable replay arguments for final bounded source-model cells; regions overlap.',cases=cases),indent=2)+'\n')
s['script_hashes']['check_union_controls.py']=sha('check_union_controls.py')
s['union_controls_checker_provenance']={
 'original_checker':'verification/check_union_controls_as_run.py',
 'original_checker_sha256':sha('verification/check_union_controls_as_run.py'),
 'original_receipt':'union-literal-and-join-controls.json',
 'original_receipt_sha256':sha('union-literal-and-join-controls.json'),
 'current_checker':'check_union_controls.py',
 'current_checker_sha256':sha('check_union_controls.py'),
 'change':'Add optional --output PATH and preserve the previous default output path; mathematical code unchanged.'}
s['portable_union_controls_replay']=read('verification/portable-union-controls-replay.json')
(p/'final-summary.json').write_text(json.dumps(s,indent=2)+'\n')
shutil.copyfile(p/'check_dedup_and_twists.py',p/'verification'/'check_dedup_and_twists.py')
shutil.copyfile(p/'literal-dedup-twist-checks.json',p/'verification'/'literal-dedup-twist-checks.json')
files=['search-v1.cpp','search.cpp','search_full.cpp','search_dedup.cpp','search_twisted.cpp','final-summary.json','results.json','mixed-results.json','multiple-results.json','dedup-multiple-results.json','twisted-results.json','multiple-free-selection.json','check_dedup_and_twists.py','literal-dedup-twist-checks.json','consolidate.py','search_union.cpp','search_union-v1.cpp','union-results.json','union-results-v1.json','replay-cases.json','replay-native.sh','REPLAY.md','actual_join_probe.cpp','actual_join_fixtures.json','make_actual_join_probe.py','check_union_controls.py','union-literal-and-join-controls.json','verification/check_union_controls_as_run.py','verification/portable-union-controls-replay.json']
(p/'SHA256SUMS').write_text(''.join(sha(n)+'  '+n+'\n' for n in files))
print(json.dumps({k:s[k] for k in ['total_completed_matching_model_cells','total_completed_twisted_cells','total_completed_model_cells_including_empty_row_gates','exact_coordinate_matches','final_cell_native_seconds','earlier_two_free_capped_native_seconds']},indent=2))
