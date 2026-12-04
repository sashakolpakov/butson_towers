# Butson Towers

This repository has two research areas. The constructive work builds and
checks particular Hadamard matrices and source families. The theoretical
work studies the orders implied by those constructions and by classical
product rules. Each area has its own manuscript, proofs, code and tests.

| Area | Start here | Manuscript | Python package |
|---|---|---|---|
| Constructive search | [Results and reproduction guide](search/README.md) | [Butson towers and high-rank Hadamard matrices](search/manuscript/main.tex) | `search.code` |
| Existence theory | [Scope and replay guide](theory/README.md) | [Existence and interval coverage](theory/manuscript/main.tex) | `theory.code` |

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

Run commands from this directory:

```sh
python -m pip install -e '.[dev,native,search]'
./scripts/run_tests.sh             # both areas
make test-search                  # constructive tests
make test-theory                  # existence and counting tests
make paper-search                 # requires latexmk
make paper-theory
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
and its earlier releases remain historical records. The two active
manuscripts above are separate working sources. Code is released under
the [MIT license](LICENSE).
