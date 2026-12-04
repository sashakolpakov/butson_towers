# Revised symmetry selection and bounded pilots

The [continued search and efficiency audit](SEARCH_CONTINUATION_20261127.md)
now closes the dense W919/m54 C3 chart: all 4^16 gauge words were checked in
95.402 seconds, with zero sources. Incremental exact sign updates remove
the original per-word pair recomputation. The weaker W919 charts remain open.

The 27 November review is implemented in three operations:
`echelon_preflight` retains weaker charts and a common endpoint ledger;
`williamson_quotient` supplies a proved C3 quotient and packed sign filter;
`symmetry_pilot` compares the dense and T-input routes with bounded native
budgets and exact controls. These operations add no completed matrix order,
family, or Lean existence theorem. A separate
[continuing campaign](CONTINUING_SOURCE_CAMPAIGN.md) is now active and keeps
generating after discoveries.

## Selection and endpoint scope

The default preflight retains **117 charts for 85 source lengths/types**.
They give **468 distinct candidate orders** through 100,000, with the
source-listed and unassessed evidence classes kept separate. The complete
endpoint ledger has 1,627 orders including known constructions and all
H2 descendants of the retained partner products.

The bounds are 74 nonzero orbits for prime-length T-inputs and 80 for dense
prime-length Williamson sources, using the identity and C3 coordinate
actions. All row-norm/count-admissible charts for a source with at least one
candidate endpoint are retained. Charts outside these bounds, other source
classes and coordinate actions, and partners not in the finite inventory
remain outside the audit. There is no cost ranking inferred from orbit count.

The literal length-31 regression explains the change. Both multiplier-order-six
charts pass the arithmetic gates. Direct expansion exhausts 32,768 signed
words for each action, checking all 30 nonzero shifts, and finds no source.
The retained Williamson31 source verifies in the multiplier-order-two chart.
Stronger symmetry restricts solutions; it does not dominate every weaker chart.

Both source types now use the same positive construction tests and subsequent
bounded Kronecker closure. This removes 16,668 and 33,336 from the old dense
shortlist: Turyn supplies width 1389 from the prime 2777, and known T3/T6
partners supply those endpoints. The W919 row retains 25,732 and 40,436 plus
the previously omitted doubles 51,464 and 80,872. These four remain unassessed
candidates, not claims of unknown orders.

Every route names its missing source, retained partner, literal input or
certificate, product scale and H2 exponent. Source/endpoint identities are
deduplicated without collapsing distinct recipes. The source files and
positive-gate provenance are bound in the new
[preflight certificate](../../certificates/scalar-lift/echelon-preflight-v2.json).
The earlier v1 source-selection modules and certificates still replay unchanged.

```sh
python scripts/replay_historical.py experiments.scalar_lift.echelon_preflight --check
python scripts/replay_historical.py experiments.scalar_lift.echelon_frontier --check
python scripts/replay_historical.py experiments.scalar_lift.echelon_multiplier_scan --check
```

## The exact dense C3 quotient

Let r_i be the chosen residue representatives and a_i their coordinate axes.
For a residue scaling u and a global coordinate rotation k, the transformed
axis is

\[
 a'_i = \Pi^{\operatorname{phase}(u r_i)+k}
              a_{\operatorname{index}(u r_i)}.
\]

Orbit signs are permuted by the same index map. Both operations preserve
the literal integer correlations and the multiplier covariance. Multipliers
inside the original subgroup act as global coordinate rotations, so the
effective action consists of **3r** distinct operations, not 3(p-1).
This equivalence is only residue scaling and C3 coordinate rotation; it is
not full Hadamard monomial equivalence.

Burnside counting is exact. On a position cycle, the net coordinate rotation
fixes four colors when it is zero modulo three and only color zero otherwise.
Multiply those counts over cycles, sum over the operations, and divide by
3r. For W919 this gives

\[
4^{17}=17,179,869,184\quad\longrightarrow\quad336,860,182
\]

axis orbits under 51 operations. This is an axis count before imposing the
source equations; it does not assert a nonempty source class.

Every source has a nonzero tail axis: otherwise three literal sign rows
coincide. Scaling and coordinate rotation therefore permit a_0=1. When all
allowed row targets have a strictly negative (or positive) signed tail count,
a tail with that sign can be chosen as well. W919 has tail count -1, so its
first tail sign can be fixed negative. The code retains the lexicographically
smallest word among transforms satisfying those gauges. Because the signs
are forced by the axes and transform covariantly, each source orbit has one
retained representative.

The enumerator still visits the **4^16 gauge box**, using canonical rejection;
it does not directly generate only the 336,860,182 unrestricted axis orbits.
A complete run applies only to the selected multiplier chart and recorded
row targets. Random-mode counters may include repeated words and have no
exhaustion meaning. Quotient representatives are not sampled uniformly.

## Packed forced signs

For each shift, write E=D+sum c_ij [a_i=Pi^delta a_j]. Off-diagonal
coefficients c_ij are even; the constant diagonal is odd, and rotated
diagonal contributions are even. The forced negative-sign bit is
(E+1)/2 modulo two. Each pair/color state therefore contributes a fixed
bit mask over all shifts. XOR those masks and the diagonal masks to obtain
every forced sign simultaneously, then apply exact row counts and canonical
rejection before the full integer correlation test.

The native pilot reuses the original expanded geometry audit and literal
witness guard. Its bounded run prefix is compared with the original evaluator;
small complete controls compare every visited word. Python independently
rechecks every accepted source, including its literal signs, symmetry,
all correlations and amicability.

Complete controls retain all 18 W19 labeled sources in two residual-symmetry
orbits. They also reproduce the empty selected W31 chart. Exhaustive small
axis enumerations independently agree with the Burnside counts, and literal
matrix transformations agree with every generated symmetry operation.

## Completed bounded comparison

Each native target engine received 30 seconds, sequentially, with seed
20261127. Compilation, exact controls and rank probes are outside those
budgets. The
[pilot record](../../certificates/scalar-lift/symmetry-pilot-919-v1.json)
binds the source hashes, platform, controls, counters and private archive.

| Route | Native work completed | Measured rate | Verified target sources |
|---|---:|---:|---:|
| Original W919 sampler | 1,416,866 raw axis words | 47,229 words/s | 0 |
| Packed W919 quotient pilot | 108,064,920 gauge-box words | 3,602,123 words/s | 0 |
| T919 field/sign pilot | 796,733 axis sign lifts | 26,556 lifts/s | 0 |

These are different work units. The dense quotient pilot retained 4,871,351
exact row-count survivors and 693,289 canonical survivors for full correlation
testing. T919 presented affine spaces with total cardinality 26,110,820,352
to the packed sign filters; 199,450 masks passed modulo eight and 69,179
passed the exact DC counts. This does not count that many full integer
correlation tests. Twelve T patterns had inconsistent modulo-four systems,
and no patterns were skipped for the native rank limit.

All 64 patterns in the separately saved
[finite rank sample](../../certificates/scalar-lift/symmetry-pilot-919-affine-ranks.json)
had 15 free sign bits. Tests reconstruct literal length-919 sequences and
derive the binary sign equations directly from correlation differences to
independently check sampled ranks. The T controls also replay complete T19
lifting, retain the planted T631 source, and recover the exact known T271
endpoint under its recorded seed.

At the measured random-mode gauge-word rate, scanning 4^16 words corresponds
to about **1,192 seconds (20 minutes)**. This is a coarse workload estimate,
not a prediction of time to a witness or a measured enumeration runtime.
The pilot did not exhaust W919 and gives no nonexistence conclusion. A fresh,
bounded exhaustive W919 run is now a plausible next experiment; no such run
or automatic restart was launched as part of this comparison.

Replay into a fresh directory:

```sh
python -m search.code.symmetry_pilot \
  --output /tmp/symmetry-comparison-fresh --seconds 30 --seed 20261127
```

The standalone dense pilot supports explicit finite enumeration:

```sh
python -m search.code.williamson_quotient \
  --p 919 --m 54 --mode enumerate --seconds 1800 \
  --output /tmp/w919-enumeration-fresh
```

The current automatic kernel uses incremental Gray enumeration. Use
`--kernel reference` to replay the earlier full pair-recomputation engine.

Only `chart_exhausted: true` certifies completion of that selected chart.
The command has a time cap and may stop incomplete. Every run uses a fresh
directory; the pilot records its cursor and full RNG state, but implements
no automatic resume. Successful sources still require separate endpoint
construction and knownness audits. A packed-source witness is not a new
matrix-order claim.

The runtime archive is retained privately at
`.local/search-archives/symmetry-pilot-20261127-v2.tar.gz`. Its 57 payload files
were hash-checked against their originals, with a separate member manifest;
the public record contains the archive hash and size. Earlier search archives
and frozen construction bundles were preserved.

Validation completed with `./scripts/run_tests.sh`: **465 tests and four
subtests passed**. Both historical inventory certificates and the version-two
preflight replayed exactly. The Sphinx HTML build passed with warnings treated
as errors. The manuscript and completed-order ledger retain their prior scope.
