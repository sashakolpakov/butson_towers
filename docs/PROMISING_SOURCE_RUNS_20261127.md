# Fresh source searches on 27 November 2026

Five fresh construction runs and three short calibrations checked periodic
T-sequence ingredients at lengths 919, 1453 and 1951. **No verified source
was found.** All results remain bounded searches; none proves nonexistence
of a source or a Hadamard matrix.

## What the earlier labels mean

`W919/m54 C3` names a particular Williamson source chart. It seeks four
symmetric circulant sign matrices of size 919 by 919 whose Gram matrices sum
to 3676 I. The imposed residue multiplier has order 54 modulo 919, and its
coordinate action cycles three of the four components while fixing the
fourth. This leaves 17 nonzero residue orbits. The [previous complete
search](SEARCH_CONTINUATION_20261127.md) exhausted that chart with no source.
Weaker Williamson charts and unrestricted sources of length 919 remain open.

The fresh runs in this record use a different ingredient: four periodic
T-sequences with disjoint supports, one sign at each position, and a
summed autocorrelation that vanishes at every nonzero shift. A complete
ingredient combines with verified partners to construct Hadamard matrices.
The sequence length is different from the eventual matrix order.

## Selection and short calibrations

The candidates have retained exact parity parametrizations and compatible
scalar-source partners. The previous completed empty Williamson chart was
not retried. The selected coordinate-count strata diversify earlier runs;
no success probability is inferred from their cost or from a prior witness
at another length.

Three 20-second calibrations completed:

| Ingredient length | Coordinate-count choice | Sign-lift calls | Source found |
|---:|---|---:|---|
| 1453 | First sequence has zero nonorigin orbits | 19,023 | No |
| 1951 | All admitted counts | 4,832 | No |
| 1453 | First sequence has 6, 8, 10 or 12 nonorigin orbits | 44,252 | No |

The length-1951 calibration reported no skipped patterns at the native sign
dimension cap. Its sampled affine systems had 23 free signs. The sampled
ordinary length-1453 systems had 20 free signs, compared with the 21-bit
systems recorded in the zero-head route. These are finite sample statements,
not universal rank formulas.

The positive even counts at 1453 are valid. If H>0 orbits occupy the first
sequence and their required signed net is zero, exactly H/2 have positive
signs. Residue scaling can move one positive orbit to residue 1 while fixing
the origin and preserving the multiplier covariance, correlations and row
sums. The exact negative counts are H/2 in the first sequence and (42-H)/2
in the other three combined.

An independent audit reconstructs literal residue sequences and sign-flip
correlation differences at all 22 shift representatives. It imports no search
engine. Independent binary elimination gives rank 25 and 20 free sign bits for
each of the eight retained patterns, whose counts are 8, 10 and 12. The sample
contains no count 6 pattern, so no empirical rank claim is made for that count.

## Five fresh runs

Each job used a fresh seed and output directory. At most two single-thread
native workers ran concurrently. Budgets below are native wall durations;
validation and setup are outside those budgets.

| Ingredient length | Count strata | Seed | Budget | Sign-lift calls | Source found |
|---:|---|---:|---:|---:|---|
| 919 | 5,7,9 | 202611273201 | 180s | 3,039,756 | No |
| 1453 | 6,8,10,12 | 202611273202 | 180s | 357,694 | No |
| 919 | 11,13,15 | 202611273203 | 120s | 1,874,859 | No |
| 1951 | All admitted counts | 202611273204 | 120s | 29,693 | No |
| 1453 | Zero first-sequence nonorigin count | 202611273205 | 120s | 137,505 | No |

The five runs submitted **5,439,507** axis patterns to sign lifting. Including
calibrations, the count is **5,507,614** and the sum of recorded native wall
durations is 780.2738 seconds. That sum is not CPU time or elapsed batch time.

Every ordinary run reported zero rank-limit skips. Lift-call counters include
inconsistent or otherwise rejected sign systems. Axis words can repeat,
including between distinct seeded streams. Affine-space cardinality sums
describe work offered to packed filters rather than full integer correlation
checks. The native head-count histograms are taken before gauge and count
filtering, so they are not histograms of the sign-lifted words.

The zero-head implementation does not emit a rank-limit skip counter. Its
axis stream is correlated within sampled field-row batches, and its deadline
is checked between batches. Its outcome is therefore stated only as no
verified source in the recorded bounded run.

## Cheap reuse check

The already completed ingredients at lengths 127, 271 and 547 were also paired
with all 48 retained partner sizes and powers of two through order 100,000.
The union contains 266 distinct endpoint orders. All have positive recipes
under construction gates excluding the project's T127/T271/T547/T631 inputs
and completed project outputs as explicit seeds. The baseline Explorer
positive seeds remain; this check is not an independent literature audit.
It found no missed candidate endpoint in that bounded product inventory.

## Evidence and replay

The [batch record](../certificates/scalar-lift/promising-source-runs-20261127.json)
binds every seed, budget, command, exact map audit, counter and source hash.
The complete runtime bundle is retained privately at
`.local/search-archives/promising-source-runs-20261127-v1.tar.gz`; its hash,
size and verified member count are recorded in the public certificate.
Earlier run archives and frozen construction bundles were preserved.

The three parity maps were rechecked through all their quadratic coefficients:
2,347 at length 919, 3,917 at 1453 and 5,051 at 1951. The batch reused the previously
tested native executable after matching its captured C++ source hash. It
introduced no search-engine changes. All frozen-input hashes were checked
again after the runs.

The public totals and all eight outcomes were replayed against the saved
results, the archived bundle hash matched, and the documentation build passed
with warnings treated as errors.

For example, replay the additional ordinary length-1453 stratum in a fresh
directory:

```sh
python -m experiments.scalar_lift.hadamard_frame_search \
  --parity-map certificates/scalar-lift/hadamard-frame-p1453.json \
  --heads 6,8,10,12 --seconds 180 --seed 202611273202 \
  --workdir /tmp/length1453-positive-counts-fresh
```

For the zero-count route use `--headless`, rather than passing zero to the
ordinary first-head sampler. Every accepted candidate still requires the
literal source, frame, cross and endpoint integer checks. No manuscript,
new-order or new-family claim follows from this negative bounded batch.
