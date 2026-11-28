# Efficient continuation on 27 November 2026

The subsequent [fresh ingredient runs](PROMISING_SOURCE_RUNS_20261127.md)
add five bounded streams at lengths 919, 1453 and 1951, plus three calibrations.
They found no new source and retain their exact seeds, counters and scopes.

The continued search closes the normalized dense Williamson chart
`p=919, m=54, mu=148`, with the C3 coordinate action. The complete scan
visited all **4,294,967,296** first-tail-gauged words in **95.402 seconds**
and found **zero sources**. The weaker multiplier-order-18 charts and
unrestricted Williamson919 remain open. No Hadamard endpoint is excluded.

The [chart record](../certificates/scalar-lift/williamson-919-m54-C3-exhaustion.json)
retains its precise object, normalization, row targets, source hashes,
full cursor bound and independent polynomial check. The original larger
source selection is preserved; this result applies only to its specific chart.

## Efficiency before allocating a long run

The initial reference enumeration checked 279,086,563 words in 62.539 seconds.
It was stopped and retained as incomplete after identifying avoidable work.
It recomputed all pair masks, allocated an axis vector, computed row sums
entry by entry and read the clock on every word.

The replacement keeps those exact equations and uses:

- a binary reflected Gray traversal, changing one free axis bit per step;
- a verified quadratic sign polynomial with byte tables for its derivatives;
- axis/head masks and population counts for exact row-count rejection;
- the existing residual-symmetry canonical test;
- early rejection at the first nonzero integer correlation;
- periodic wall-clock checks, with the time budget checked every 65,536 words.

There are no allocations or full pair recomputations per axis word. The
W919 derivative table occupies 262,144 bytes. Its sign update uses four
table reads and XORs, instead of visiting all 136 orbit pairs. The complete
scan averaged approximately **45 million words per second**, roughly ten
times the stopped reference run. Rates differ between enumeration regions;
the completed count, rather than the pilot projection, establishes its cost.

For two-bit axis coordinates, a C3 rotation is an invertible binary linear
map and equality is a quadratic Boolean polynomial. The off-diagonal
coefficient parity therefore makes the forced-sign map quadratic as well.
With 32 free bits, its 529 constant, linear and quadratic probes determine
the entire map. The derivative for flipping bit j is

\[
D_j(x)=L_j+\sum_{i\ne j}Q_{ij}x_i\quad\text{over }\mathbb F_2.
\]

It is independent of x_j. Byte tables evaluate that expression, and the
Gray ordering visits every free word exactly once. The final transition
avoids a trailing-zero operation at zero.

An independent script reconstructs literal length-919 residue assignments
and unsigned equality counts, importing no search engine. All its polynomial
coefficients match the actual native coefficients. It also checks 1,024
spread assignments and derivatives. Native checks additionally compare the
incremental state with the pair-mask and original sign evaluators across
the run, including high-bit positions. Full small-chart differential censuses
at p=7,19,31,37 preserve the complete source sets and all rejection counts.

Replay the independent arithmetic:

```sh
python scripts/check_w919_sign_polynomial.py \
  --check certificates/scalar-lift/w919-literal-sign-polynomial.json
```

The complete target scan retained 193,537,079 row-count survivors and
27,583,568 canonical survivors for the integer correlation filter. The source
count is zero. Source acceptance still calls the original full evaluator,
literal native witness guard and independent Python verifier.

## Larger complete controls

The same engine exhausted these additional selected dense C3 charts:

| p | Multiplier order | Nonzero orbits | Gauge words | Sources |
|---:|---:|---:|---:|---:|
| 127 | 18 | 7 | 4,096 | 0 |
| 271 | 30 | 9 | 65,536 | 0 |
| 547 | 42 | 13 | 16,777,216 | 0 |
| 631 | 42 | 15 | 268,435,456 | 0 |

The first two also agree with independent literal ungauged axis censuses.
These controls concern dense symmetric sign quadruples. They are different
objects from the completed periodic T127, T271, T547 and T631 sources.
Their emptiness illustrates that a short arithmetic chart may still contain
no sources, even though the corresponding T-input exists.

The [control record](../certificates/scalar-lift/gray-C3-complete-controls.json)
keeps these finite scopes. There is no unrestricted Williamson nonexistence
claim at any of these lengths.

## Further search allocation

Automatic enumeration now selects the incremental Gray kernel. The original
kernel remains available for exact differential checks:

```sh
python -m experiments.scalar_lift.williamson_quotient \
  --p 919 --m 54 --mode enumerate --seconds 300 \
  --output /tmp/w919-complete-fresh
```

Only `chart_exhausted: true` establishes completion. A time cap can still
leave a larger chart incomplete. The engine records the cursor and frozen
inputs but does not implement automatic resume.

The next p1801/p1951 C3 gauge boxes have **65,536 times** as many words as
W919. A complete scan of those boxes is not justified by this result. The
identity-action W463 chart remains interesting for the listed order9260,
but its full color symmetry and additional pruning need attention before
allocating an exhaustive run. A bounded T919 continuation uses the existing
verified parity map and exact sign filters. With seed 2026112702 and a 120-second
budget it sign-lifted **2,129,277 axis patterns**, presented affine spaces
with total cardinality **69,783,060,480** to the packed filters, and found no
source. This cardinality is not a count of full integer correlation checks.
This run remains incomplete. Concurrent controls and suite validation shared
the machine, so its rate is not an isolated performance comparison.

The [continuation ledger](../certificates/scalar-lift/symmetry-search-continuation-v1.json)
marks `Williamson:919:m54:C3` closed empty and retains both m18 alternatives
as unresolved. Check that ledger before selecting another chart to avoid
rerunning a completed exclusion. No new source or matrix order was found in
this batch. All frozen inputs, cursors, code and exact audit evidence are
preserved in a losslessly hash-verified private archive whose digest is
recorded in each public certificate.

Further choices must retain weaker charts, compare actual measured work
with the intended budget, and count only endpoint evidence of the stated
class. A failed chart does not imply failure of the source or target order.

Validation: `./scripts/run_tests.sh` completed with **471 tests and four
subtests passed**. The version-two preflight and historical multiplier
certificate replayed exactly. The Sphinx HTML build passed with warnings
treated as errors. Earlier frozen bundles and completed matrix claims were
preserved.
