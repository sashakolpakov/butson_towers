# Butson Towers

This repository has two research areas. The constructive work builds and
checks particular Hadamard matrices and source families. The theoretical
work studies which orders occur and how far apart they can be. Each
area has its own manuscripts, proofs, code and tests.

[Project history, current results and searches as of 4 December 2026](theory/docs/PROJECT_STATUS_20261204.md)

Version 0.2.0 brings the constructive search and the existence theory
into separate directories. The three manuscript PDFs are available here.

- [Butson towers and high-rank Hadamard matrices](release/hexagon_2611_01070_v4/manuscript.pdf), the 86-order construction paper.
- [New Hadamard orders via multiplicative functions](release/hexagon_theory_20261129/manuscript.pdf), on the orders obtained from a fixed design and products.
- [Hadamard orders in short intervals](release/hexagon_short_intervals_20261204/manuscript.pdf), on the gap above every sufficiently large real number. [Hexagon submission history](release/hexagon_short_intervals_20261204/README.md)

| Area | Start here | Manuscript | Python package |
|---|---|---|---|
| Constructive search | [Results and reproduction guide](search/README.md) | [Butson towers and high-rank Hadamard matrices](search/manuscript/main.tex) | `search.code` |
| Existence theory | [Scope and replay guide](theory/README.md) | [New Hadamard orders via multiplicative functions](theory/manuscript/main.tex) · [Hadamard orders in short intervals](theory/manuscript/friable_orders.tex) | `theory.code` |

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
make paper-search                 # requires latexmk
make paper-theory
make paper-theory-intervals
```

The [construction manual](search/docs/sphinx/index.md) explains the
mathematics, search campaigns and individual checks. Build it with
`./scripts/build_docs.sh html` after installing the dependencies in
[search/docs/requirements.txt](search/docs/requirements.txt).

Shared infrastructure remains at the repository root:

- [src/hadamard](src/hadamard/) supplies exact arithmetic.
- [scripts](scripts/) contains common build and verification commands.
- [formal](formal/) contains the existing Lean development.
- [artifacts](artifacts/), [certificates](certificates/) and [release](release/)
  retain literal inputs, dated evidence and frozen submission packets.

The directory split changes active imports and commands. Historical
certificates retain their original paths and digests. The
[pre-split source archive](archive/layout-before-split-20261129/manifest.json)
preserves the actual working source bytes, including uncommitted research
work; replay checks distinguish these bytes from current implementations.
Frozen campaign workers keep their own source snapshots.

The construction article's [version-four submission packet](release/hexagon_2611_01070_v4/README.md)
and its earlier releases remain historical records. Code is released under
the [MIT license](LICENSE).
