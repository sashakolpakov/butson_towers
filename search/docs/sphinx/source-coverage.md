(source-coverage)=
# Source coverage and conditional one-head searches

The {repo-file}`source-search analysis <search/docs/SOURCE_SEARCH_FAILURE_ANALYSIS.md>`
distinguishes a missing source from a failed scalar reduction. The original
34 new orders reuse T631; the twelve paired-design additions use a separate
order-20 coefficient design. The original completed endpoint proofs do not
predict how often another T-source appears in a new symmetry chart.

The original continuing profiles search fixed cyclic C3-coordinate-action
models at lengths 919, 1453 and 1951. These are sufficient construction
routes, not classifications of T-inputs or Hadamard matrices. Modular roots
and exact coordinate sums remain necessary conditions; only complete integer
correlations establish a source. The independent residual and degree-25
replays are retained with the analysis.

## Why target exactly one nonorigin head orbit?

At length 919 the chart has multiplier order 27, multiplier 207 and required
coordinate sums `(-26,9,9,9)`. The original profiles select H=5,7,9,11,13,15,
where H counts nonorigin multiplier orbits in coordinate zero. H=1 is an
omitted, arithmetically feasible range. Its unique head must be negative.
Residue scaling moves it to the first orbit while preserving the source
conditions, so its colour is fixed to zero and every other nonorigin
colour must be nonzero. The origin remains positive coordinate zero.

The determinant-one parametrization uses a first field row and one free
parameter over the field of size 131072. For each sampled nonzero first row,
the conditional sampler solves the first-colour affine equations and
enumerates every allowed remaining parameter, unless the segment returns
early with an exact source. It filters the other colours
in packed blocks before invoking the existing exact sign lift. Actual
deficient-rank and inconsistent first-colour systems are covered by the
controls; the generic rank is not a completeness assumption.

```sh
python -m search.code.hadamard_frame_search \
  --onehead --parity-map certificates/scalar-lift/hadamard-frame-p919.json \
  --workdir /tmp/t919-onehead-example --seconds 60 --seed 20261128010100
```

The output path should be fresh. A native success still requires independent
literal reconstruction and endpoint verification. Without an early source, the stream visits all
allowed parameters within each sampled row. Its emitted axes are
dependent and do not exhaust the whole chart in a bounded run.

## Compare useful throughput and retain exact controls

The {repo-file}`one-head pilot record <search/docs/ONEHEAD_T919_PILOT.md>` separates
controls, benchmark budgets, fresh source runs and their actual outcomes.
`onehead_pilot` compares ordinary H=1 sampling against conditional H=1
sampling on the same host, reporting native wall and child CPU rates for
axis lifts, modular roots and exact-count survivors. It also verifies all
three normalized length-7 one-head sources and a complete H84 endpoint.
These controls are successful known-order constructions, not new results.

```sh
python -m search.code.onehead_pilot \
  --output /tmp/t919-onehead-comparison --benchmark-seconds 10 \
  --replicates 2 --seconds 120 --pilot-runs 2
```

The benchmark includes coordinate generation and sign lifting; compilation
and exact controls have separate scope. Additional bounded pilots are
launched only after the conditional route passes the useful-throughput gate.
Neither measured speed nor a necessary-condition survivor predicts the
existence or density of complete sources.

For continuing generation, `source_campaign init --onehead919` creates a
separate frozen H=1 profile. It does not change an existing campaign. The
{repo-file}`campaign guide <search/docs/CONTINUING_SOURCE_CAMPAIGN.md>` gives the
worker limits, durable queue, exact source/endpoint verification and
stop/resume commands. Discovery, endpoint existence, order novelty and
Hadamard equivalence remain separate statuses.

## Lower-order source models and current positive gates

The {repo-file}`lower-order pivot <search/docs/LOWER_ORDER_SEARCH_PIVOT.md>` records
new bounded experiments toward 2876 and 5752. They use composite-group
bordered cores and pairing tests of a known matrix, rather than only new
seeds in the earlier T-source charts. Their finite exclusions do not prove
Hadamard nonexistence at either order.

The current Explorer version 63 snapshot lists 79 gaps; positive 4792 and 9260
are removed. Published T463 data were independently acquired and verified,
so their ordinary partner products are known construction consequences.
`current_source_preflight` applies these positive gates to the earlier
bounded prime-chart inventory. Its larger survivors remain unassessed, and
the dated version-two replay remains unchanged.

Additional Miyamoto-III, complex-Golay and Agaian gates first reduced the earlier
451 unassessed candidates through100000 to330. The corrected actual-WT-input
gate and current completed ledger leave327 candidates. The
{repo-file}`conditional pairing pilot <certificates/scalar-lift/paired-od-pilot-20261128/README.md>`
retains the dated compact constructions at26968,41368 and42808. Subsequent
Hexagon/Alpoge checks qualify26968 and42808 as new to the best of the author's
knowledge; thirteen further exact paired outputs are included in the current
version-two checkpoint ledger; the current version-three ledger also includes
six extended-family first expansions. The earlier41368 claim is cited and its representative
comparison remains unresolved. Exact structural Gram proofs and dense replay are recorded separately;
the current 86-order inventory contains 49 author-knowledge new and 37 known orders.
The 34 finite Lean proofs and original 9 family proofs retain their existing scope;
the eight added Spence families have mathematical induction and exact executable
proofs. Nineteen fixed-q Spence recurrences support sixteen selected Spence
families, alongside the cubic family.
