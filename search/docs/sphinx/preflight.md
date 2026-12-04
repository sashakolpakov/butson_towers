(preflight-v2)=
# Revised preflight and bounded comparison

The dated {repo-file}`27 November ingredient runs and terminology <search/docs/PROMISING_SOURCE_RUNS_20261127.md>`
record five additional bounded searches and three calibrations at sequence
lengths 919, 1453 and 1951. They found no source. The report explains the
earlier Williamson shorthand and preserves every run's finite scope. The
subsequent {ref}`source-coverage` analysis and conditional T919 one-head
pilot address coverage omitted by those profiles.

The {repo-file}`continued search and efficiency audit <search/docs/SEARCH_CONTINUATION_20261127.md>`
closes the dense W919/m54 C3 chart. Exact incremental Gray updates checked
all 4,294,967,296 gauge words in 95.402 seconds with zero sources. Its weaker
symmetry charts remain open. This replaces the earlier runtime estimate
below with a completed computation of explicitly bounded scope.

The reviewed implementation retains weaker symmetry charts and applies
one endpoint ledger to both T-input and dense Williamson sources. It keeps
117 charts for 85 candidate sources and 468 distinct candidate orders
through 100,000. Most of these candidates still need individual literature
checks. The {repo-file}`full proof and scope <search/docs/SYMMETRY_PREFLIGHT_V2.md>`
explain the exact bounds and the independent length-31 regression.

The dense C3 pilot uses packed forced signs and an exact residue-scaling
quotient. At W919, 51 symmetry operations give 336,860,182 axis orbits.
The implemented enumerator visits the 4^16 first-tail gauge box and rejects
noncanonical words before full correlation tests; it does not directly
generate only the symmetry-orbit representatives.

Each target engine received a sequential 30-second native budget:

| Route | Native work | Verified target sources |
|---|---:|---:|
| Original W919 | 1,416,866 raw words | 0 |
| Packed W919 quotient | 108,064,920 gauge-box words | 0 |
| T919 | 796,733 axis sign lifts | 0 |

These are different work units. All 64 patterns in the finite T919 rank
sample had 15 free signs. The controls preserve all W19 source orbits,
exhaust the selected empty W31 chart, and replay the complete T19,
planted T631 and known T271 controls. Neither target pilot was exhaustive.
No completed order or manuscript result was added.

The {repo-file}`preflight certificate <certificates/scalar-lift/echelon-preflight-v2.json>`
and {repo-file}`pilot record <certificates/scalar-lift/symmetry-pilot-919-v1.json>`
retain source hashes, scope and counters. The full runtime archive remains
private; the public pilot record binds its losslessly checked member archive.

```sh
python scripts/replay_historical.py experiments.scalar_lift.echelon_preflight --check
python -m search.code.symmetry_pilot \
  --output /tmp/symmetry-comparison-fresh --seconds 30 --seed 20261127
```

The comparison requires a fresh directory. Its budgets exclude compilation
and exact controls. Its original roughly-20-minute estimate was superseded
by the later measured 95.402-second complete Gray enumeration described
above; neither timing predicts source existence. The archived campaigns
remain paused. The separately authorized
{repo-file}`continuing campaign <search/docs/CONTINUING_SOURCE_CAMPAIGN.md>` is active
and continues after discoveries.
