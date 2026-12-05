# Butson Towers

The three papers are in [manuscripts/](manuscripts/README.md). Each PDF sits beside its title-named LaTeX source. The index gives the build commands, proof and reproduction guides, and Hexagon editions.

| Paper | PDF | LaTeX source |
|---|---|---|
| Hadamard orders in short intervals | [9 pages](manuscripts/hadamard_orders_in_short_intervals.pdf) | [Source](manuscripts/hadamard_orders_in_short_intervals.tex) |
| New Hadamard orders via multiplicative functions | [20 pages](manuscripts/new_hadamard_orders_via_multiplicative_functions.pdf) | [Source](manuscripts/new_hadamard_orders_via_multiplicative_functions.tex) |
| Butson towers and high-rank Hadamard matrices | [45 pages](manuscripts/butson_towers_and_high_rank_hadamard_matrices.pdf) | [Source](manuscripts/butson_towers_and_high_rank_hadamard_matrices.tex) |

The [search guide](search/README.md) covers explicit matrices, source families and computational verification. The [theory guide](theory/README.md) covers existence proofs, counts of orders and short intervals. The [project history](theory/docs/PROJECT_STATUS_20261204.md) records results and searches through 4 December 2026.

The constructive ledger contains 86 completed orders: 49 new to the best of
the author's knowledge and 37 with earlier existence constructions. Its
manuscript gives seventeen selected infinite families. The original Lean
formalization covers 34 orders and nine families; the theory work adds no
Lean claims. [Exact scopes and qualifications](search/docs/RESULTS_SCOPE.md)
remain part of the result statements.

The theory area separates proven existence formulas, asymptotic counting
arguments and finite computational replays. Its source families, mixed products and classical shifted-prime products
supply stronger interval counts. A separate block construction bootstraps
rank-distinguished matrices at doubled orders. The [theory guide](theory/README.md)
separates order counts, matrix-class guarantees and finite replays;
individual-order priority remains in the constructive ledger.

The [Paley pair estimates](theory/proofs/ordinary_paley_pair_sampler.md)
and the [restricted pair test](theory/proofs/parity_pair_window.md)
give criteria for a probabilistic existence proof. The required failure
probability at every sufficiently large order remains open.

Run commands from this directory:

```sh
python -m pip install -e '.[dev,native,search]'
./scripts/run_tests.sh             # both areas
make test-search                  # constructive tests
make test-theory                  # existence and counting tests
make papers                       # build the three PDFs with latexmk
```

The [construction manual](search/docs/sphinx/index.md) explains the
mathematics, search campaigns and individual checks. Build it with
`./scripts/build_docs.sh html` after installing the dependencies in
[search/docs/requirements.txt](search/docs/requirements.txt).

Shared infrastructure remains at the repository root:

- [src/hadamard](src/hadamard/) supplies exact arithmetic.
- [scripts](scripts/) contains common build and verification commands.
- [formal](formal/) contains the existing Lean development.
- [artifacts](artifacts/) and [certificates](certificates/) contain literal inputs and dated evidence.
- [release](release/README.md) lists submitted editions and verification packages.
- [archive](archive/README.md) lists earlier local drafts, editorial audits and the code snapshot from before the directory split.

The directory split changes active imports and commands. Historical
certificates retain their original paths and digests. The
[pre-split source archive](archive/layout-before-split-20261129/manifest.json)
preserves the actual working source bytes, including uncommitted research
work; replay checks distinguish these bytes from current implementations.
Frozen campaign workers keep their own source snapshots.

The construction article's [version-four submission packet](release/hexagon_2611_01070_v4/README.md)
and its earlier releases remain historical records. Code is released under
the [MIT license](LICENSE).
