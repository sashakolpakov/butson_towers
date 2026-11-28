# Conditional T919 one-head search

28 November 2026 UTC. The conditional route is implemented, validated and
running in its own continuing campaign. The original two frozen workers
continue independently. The bounded pilots found **no T919 source** and
establish neither nonexistence nor a new Hadamard order.

The [failure analysis](SOURCE_SEARCH_FAILURE_ANALYSIS.md) identified H=1 as
an omitted coordinate-count range. H counts nonorigin multiplier orbits in
coordinate zero. The active source model has length 919, multiplier 207 of
order 27, origin state0, coordinate action fixing zero and cycling 1,2,3,
and required coordinate sums `(-26,9,9,9)`. Its entries are one signed unit
coordinate at each residue. It is a restricted periodic T-source search,
not a classification of T-inputs or Hadamard matrices.

## What changed

With H=1 the unique nonorigin head is negative. Multiplicative residue
reindexing moves it to the first orbit, so the first nonorigin colour is0
and its sign is negative; all 33 other colours must be nonzero. This gauge
preserves source existence within the specified H=1 chart.

For each uniformly sampled nonzero first row of a determinant-one matrix
over GF(2^17), the remaining row is affine in one field parameter w. The
new native `onehead` mode solves the first-colour binary equations and
uses packed filters to enumerate the remaining admissible w values. It
then applies the existing exact sign lift, modulo-eight test, exact counts
and complete integer correlations. A native source ends that segment;
the continuing supervisor queues it and starts another seeded segment.
Otherwise every admissible w in that row is visited before the next row.
The emitted stream is dependent and does not exhaust the whole chart.

Actual first-colour systems can have rank 1, including consistent and
inconsistent cases. The implementation handles those cases rather than
assuming rank 2. Sampled H=1 **sign** systems have 16 free bits, compared with
15 in the ordinary T919 count profiles: the unique-head parity condition
is redundant with the fixed negative head. This is a measured sample
statement, not a universal rank theorem.

The Python entrypoint now accepts `--onehead`; the continuing supervisor
accepts an isolated `--onehead919` profile. Search snapshots expose
first-colour ranks, inconsistent rows, sign-lift inconsistencies and
rank-limit skips. The existing frozen five-profile campaign was unchanged.

## Complete controls

- The p7/m3/mu2 one-head chart was exhausted. Its three normalized literal
  sources are `[0,1,2]`, `[0,1,4]` and `[0,1,6]`, using state encoding
  `2*axis+negative_bit`. Independent literal correlations and the complete
  H84 endpoint integer Gram passed. These are known-order controls.
- External Python tests compare complete native w sets against all 131072
  parameters for five genuine length-919 field rows, including a zero
  first field coordinate, a rank 1 consistent row and a rank 1 inconsistent
  row. Every emitted axis receives literal parity checks at all 918
  nonzero shifts. The pilot itself also retains six native complete-pair
  differential checks.
- A separate standard-library replay exhausts 17 first rows, recovering 62
  axes and checking all 56916 literal nonzero-shift parities. It imports no
  project or native search modules. Its retained complete sets agree with
  the native control points.
- The complete parity-map identity was rechecked through all 2347 quadratic
  coefficients. The small positive map has 11 checked coefficients.
- A real one-head source was run through two continuing segments; both
  observations were retained and independently verified. Separate pilot
  recovery tests protect positive snapshots after a child error, timeout,
  later metrics failure or failed throughput gate.

## Same-range benchmark

Two ten-second ordinary H=1 runs and two ten-second conditional H=1 runs
used fresh seeds on the same host. The order was reversed on the second
pair. Compilation and controls were outside native budgets. Existing
workers and the repository test suite remained active; child CPU time is
recorded alongside native and subprocess wall times.

| Work reaching each stage, per native search second | Ordinary rejection sampler | Conditional sampler | Ratio |
|---|---:|---:|---:|
| Axis lift calls | 95.90 | 10655.28 | 111.11 |
| Modulo-eight sign roots | 50.25 | 5364.34 | 106.76 |
| Exact-count survivors | 27.30 | 2916.61 | 106.84 |

Axis throughput per child CPU second improved by 114.69 times. Both routes
searched the same H=1 range; this comparison includes coordinate generation
and sign lifting. Native search time excludes startup, while subprocess
wall and CPU records also retain startup costs. The speedup is not just a
microbenchmark of the packed generator.

These are processing rates, not rates of distinct axes, independent trials
or complete matrices. The streams differ, so their filter yields do not
establish relative source densities. No rank-limit skip occurred.

## Fresh bounded pilots

After the throughput gate passed, two further conditional runs used
120-second native budgets and seeds 20261128010100 and 20261128010101.

| Seed suffix | Axis lift calls | Modulo-eight roots | Exact-count survivors | Sources |
|---|---:|---:|---:|---:|
| 10100 | 1398413 | 697998 | 378830 | 0 |
| 10101 | 1383477 | 692617 | 375776 | 0 |
| Total | 2781890 | 1390615 | 754606 | 0 |

Both finished their budgets and reported zero skipped sign lifts. They
reported 9 and 11 inconsistent modulo-four sign systems respectively; those
were counted rather than silently omitted. The two conditional benchmark
runs add 213112 lift calls, giving 2995002 conditional calls across the
recorded benchmark and fresh pilots. Counts may include repeated axes.
Affine-kernel cardinality sums are offered search spaces, not numbers of
full integer correlation checks.

## Continuing generation and replay

The separate campaign lives at
`.local/source-campaigns/onehead919-20261128-v1`. It has one lower-priority
native worker, ten-minute segments, base seed 20261128030000 and its own
frozen code, exact map, partner inputs, ledger and independent verification
queue. Together with the original campaign this is three native search
workers. A discovered source is durably queued and generation continues;
endpoint existence, order novelty, inequivalence and Lean status remain
separate checks. Consult the campaign's `status.json` for live counts.

Run a bounded one-head search into a fresh directory:

```sh
python -m experiments.scalar_lift.hadamard_frame_search \
  --onehead --parity-map certificates/scalar-lift/hadamard-frame-p919.json \
  --workdir /tmp/t919-onehead-fresh --seconds 60 --seed 20261128020100
```

Repeat the validated benchmark and pilots:

```sh
python -m experiments.scalar_lift.onehead_pilot \
  --output /tmp/t919-onehead-pilot-fresh --benchmark-seconds 10 \
  --replicates 2 --seconds 120 --pilot-runs 2 --seed 20261128010000
```

The [machine-readable certificate](../certificates/scalar-lift/t919-onehead-pilot-20261128.json)
retains all run counters, commands, timings, source hashes, exact controls
and archive hash. The completed runtime is preserved at
`.local/search-archives/length 919-H1-20261128-v1.tar.gz`, with 58 members.
Its frozen pilot driver is the executed version. The current driver also
has subsequently tested source-request recovery and dependency-capture
improvements; the native search and recorded seed streams were unchanged.

The [independent control bundle](../certificates/scalar-lift/t919-onehead-controls-20261128/README.md)
can be replayed with Python's standard library. The original feasibility
script and its hashes remain alongside the portable derivative.

The full repository suite passed **501 tests and four subtests** in 299.59
seconds after the native and campaign changes. Following the pilot-only
recovery patch, all 36 focused native, campaign and failure-path checks
passed in 8.75 seconds. The strict Sphinx HTML build passed with warnings treated as errors, using
the existing Sphinx environment. The documentation refresh also checked
198 local links with no missing targets. No new order or Lean theorem is claimed.
