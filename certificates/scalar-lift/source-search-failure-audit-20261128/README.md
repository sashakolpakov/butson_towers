# Source-search failure audit, 27–28 November 2026

This is a diagnostic bundle, not a source-existence or nonexistence certificate.
The [analysis](../../../docs/SOURCE_SEARCH_FAILURE_ANALYSIS.md) gives the scope
and interpretation of each result. The production search and its frozen
inputs were unchanged.

- `campaign-snapshot.json` and `campaign-results/`: immutable read-only
  snapshot, one cumulative result per job, with input hashes. Running results
  are partial. These are not independent trials or distinct-coverage counts.
- `T631/`, `T919/`, `T1453/`, `T1453-headless/`, `T1951/`: 512 exact-count
  survivors per stream, full compressed integer residuals, exact configs,
  seed/command records, map checks and summaries. No sources found.
- `planted631/`: retained successful control, all integer residuals zero.
- `original.cpp`, `diagnostic.cpp`, `source-manifest.json`: captured production
  source and scratch observer. The observer records after exact counts and
  before the usual early integer rejection. Its requested stop after512
  records deliberately returns1 with `bounded residual diagnostic complete`.
  No modified binary was installed in the live campaign. The executable
  hash is recorded, but platform binaries and regenerable large tables are
  excluded from this bundle.
- `positive-controls.json`: complete T19 solution-set, full H228 Gram,
  planted T631 full mod8 set and independent T271/H3252 checks.
- `degree25-empty/`, `degree25-nonempty/`, `config1951.json`: two complete
  8388608-sign comparisons. Both native survivor sets match independent
  literal-derived truth tables; the nonempty set contains one sign mask.
- `extreme-head-censuses/`: all155685 raw gauge-axis words in the four
  explicitly listed strata fail necessary unsigned parity. The historical
  summary's generic caution about subsequent sign enumeration is inapplicable
  to these empty parity sets: no sign enumeration is needed to exclude them.
- Original generation scripts retain their executed workspace/scratch paths.
  The portable replays below do not depend on the private campaign.

From the project root, using its NumPy environment:

```sh
BUNDLE=certificates/scalar-lift/source-search-failure-audit-20261128
.venv/bin/python "$BUNDLE/replay_campaign_snapshot.py"
.venv/bin/python "$BUNDLE/replay_residuals.py" --bundle "$BUNDLE"
.venv/bin/python "$BUNDLE/replay_degree25_controls.py" --bundle "$BUNDLE"
.venv/bin/python "$BUNDLE/replay_extreme_head_censuses.py" --bundle "$BUNDLE"
```

The literal-residual replay imports no project/search modules and recomputes
all2561 records. It also checks every nonzero cyclic shift of the planted
zero. The degree-25 replay needs only Python's standard library. It rebuilds
the entire mod4 affine space independently, proves the retained basis spans
it, reconstructs mod8 quadratic coefficients from literal integer
correlations, and compares both complete truth tables with retained native
results. Its scope is two axis words, not all axes in that chart.

To rerun the bounded residual experiment into a fresh directory, first
compile the captured observer, then run the supplied driver from the current
project root. This also repeats the positive controls. Compilation and
control verification are outside each stream's60-second native cap; the
512-record limit usually ends a stream sooner. Diagnostic timing includes
observer overhead and host contention and is unsuitable as a production
speed benchmark. The driver reads the archived configs, while its imported
chart/helper module is the current project version; the original executed
module's hashes are retained for comparison.

```sh
mkdir /tmp/fresh-source-residual-audit
c++ -O3 -std=c++17 "$BUNDLE/diagnostic.cpp" -o /tmp/fresh-source-residual-audit/engine
.venv/bin/python "$BUNDLE/rerun_residual_streams.py" --output /tmp/fresh-source-residual-audit
```

The portable extreme-head replay needs only Python's standard library. It
exhausts every one of the155685 words with independently constructed literal
support bitmaps, without the project modules or parity map.

The original exact census scripts retain their executed invocation paths and input
hashes. `audit_rare_head_coverage.py` checks both T919 strata using the full
quadratic-map identity and inverse basis checks. `hadamard_extreme_head_audit.py`
checks literal support parity on every retained T1453/T1951 axis word. The
JSON records and raw axes bind the completed counts. They exclude only the
specified C3 multiplier strata, not arbitrary sources or Hadamard matrices.
