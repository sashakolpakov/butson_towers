# Manuscripts

Each current paper has a LaTeX source and a PDF with the same title-based filename. Edit the source here. The Hexagon column links to the files and receipts for that particular submission.

| Paper | Read | Edit | Hexagon edition |
|---|---|---|---|
| Hadamard orders in short intervals | [9-page PDF](hadamard_orders_in_short_intervals.pdf) | [LaTeX](hadamard_orders_in_short_intervals.tex) | [2612.00445v1, submitted](../release/hexagon_short_intervals_20261204/README.md) |
| New Hadamard orders via multiplicative functions | [20-page PDF](new_hadamard_orders_via_multiplicative_functions.pdf) | [LaTeX](new_hadamard_orders_via_multiplicative_functions.tex) | [2611.01381v1, published](../release/hexagon_theory_20261129/README.md) |
| Butson towers and high-rank Hadamard matrices | [45-page PDF](butson_towers_and_high_rank_hadamard_matrices.pdf) | [LaTeX](butson_towers_and_high_rank_hadamard_matrices.tex) | [2611.01070v4, published](../release/hexagon_2611_01070_v4/README.md) |

The [Lean proof inventory](../search/docs/FORMALIZATION.md) identifies the results checked for each paper, the hypotheses of the theory theorems, and the commands that reproduce the checks.

Run `make papers` at the repository root to build all three PDFs with `latexmk`. The individual targets are listed below. The [release index](../release/README.md) distinguishes Hexagon versions from earlier local revisions. The 4 December [project history](../theory/docs/PROJECT_STATUS_20261204.md) records the publication checks. The [short-interval submission log](../release/hexagon_short_intervals_20261204/README.md) records Hexagon's compilation hold.

## Hadamard orders in short intervals

For every sufficiently large real number $x$, there is a Hadamard order in $(x,x+2^{C3^{\log^* x}}]$. The proof constructs a matrix of order $2^e q$ for every positive odd $q$ with an upper bound on the exponent needed. The final sections treat symmetric and inequivalent matrices. A separate note compares this construction with the product rules of the multiplicative-functions paper. [Proof and finite checks](../theory/proofs/friable_packet_orders.md) · [Comparison note](../theory/proofs/interval_coverage.md#a-power-saving-for-the-completed-matrix-products)

To build this paper and replay its finite examples from the repository root, run

```sh
make paper-theory-intervals
./scripts/run_tests.sh theory/tests/test_doubling_block_packets.py \
  theory/tests/test_friable_packet_lengths.py \
  theory/tests/test_normalized_friable_packets.py \
  theory/tests/test_symmetric_hadamard_orders.py
env PYTHONPATH=src:. .venv/bin/python -m theory.code.doubling_block_packets 18 --verify
env PYTHONPATH=src:. .venv/bin/python -m theory.code.symmetric_hadamard_orders --q 47 --compact --verify
```

## New Hadamard orders via multiplicative functions

This paper starts with a fixed design of length 631. It constructs two families, uses the design in products, and counts the distinct orders those products give. The main text ends on page 11. The appendices give the block calculations, the application of Ford's theorem, bounds for the specified products, a result on inequivalent matrices and reproduction instructions. [Proof guide](../theory/docs/manuscript_review.md) · [Validation record](../theory/docs/manuscript_validation.json) · [Earlier 19-page draft](../archive/theory-before-editorial-20261129/SNAPSHOT.md)

Build this paper with `make paper-theory`. Run `make test-theory` for the repository's theory tests. The [submitted replay package](../release/hexagon_theory_20261129/README.md) also runs separately.

## Butson towers and high-rank Hadamard matrices

The construction paper gives 86 finite orders, including 49 new to the best of the author's knowledge, and seventeen selected infinite families. The main text takes ten pages. Eight appendices give the constructions, comparisons and verification details. [Construction ledger](../search/docs/RESULTS_SCOPE.md) · [Editorial audits](../archive/README.md)

Build this paper with `make paper-search`. For a quick check of the printed data, run `python3 scripts/verify_manuscript_data.py`. The paper's appendix uses the v4 code tag and its original Python module names. The [construction guide](../search/README.md) gives the corresponding commands for the current checkout. The submission history includes [v1](../release/butson_towers_v3/submission-status.json), the [cancellation of v2](../release/hexagon_2611_01070_v2/cancellation-status.json), the [28-page v3](../release/hexagon_2611_01070_manuscript/README.md) and the [45-page v4](../release/hexagon_2611_01070_v4/README.md).
