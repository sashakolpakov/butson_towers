# Manuscripts

Each current paper has a LaTeX source and a PDF with the same title-based filename. Edit the source here. Hexagon status was checked on 10 December 2026 UTC against the [author catalogue](https://hexagonmath.org/users/user_8ffb4c55-5940-4e7c-a6c6-85262a3a11e5) and the [submission receipts](../release/hexagon_manuscripts_20261210/README.md).

| Paper | Read | Edit | Hexagon edition |
|---|---|---|---|
| Butson Hadamard matrices of order 8q from finite fields | [11-page PDF](butson_hadamard_matrices_of_order_8q_from_finite_fields.pdf) | [LaTeX](butson_hadamard_matrices_of_order_8q_from_finite_fields.tex) | First submission under review |
| Hadamard sections of Paley matrices | [17-page PDF](hadamard_sections_of_paley_matrices.pdf) | [LaTeX](hadamard_sections_of_paley_matrices.tex) | First submission under review |
| Hadamard orders in short intervals | [9-page PDF](hadamard_orders_in_short_intervals.pdf) | [LaTeX](hadamard_orders_in_short_intervals.tex) | [2612.00445v2](https://hexagonmath.org/2612.00445v2) · [Manual upload](../release/README.md#preparing-the-next-hexagon-revision). The API may not work for this paper. |
| New Hadamard orders via multiplicative functions | [20-page PDF](new_hadamard_orders_via_multiplicative_functions.pdf) | [LaTeX](new_hadamard_orders_via_multiplicative_functions.tex) | [2611.01381v1, published](https://hexagonmath.org/2611.01381v1) · Revision under review |
| Butson towers and high-rank Hadamard matrices | [45-page PDF](butson_towers_and_high_rank_hadamard_matrices.pdf) | [LaTeX](butson_towers_and_high_rank_hadamard_matrices.tex) | [2611.01070v3, published](https://hexagonmath.org/2611.01070v3) · Revision under review |

The [Lean proof inventory](../search/docs/FORMALIZATION.md) gives formalization details for the construction, multiplicative-functions and short-interval papers. The Paley-sections paper uses mathematical proofs and exact executable certificates.

The [current Hexagon source packages](../release/manuscript_sources/README.md) contain one file each, `main.tex`. The separately linked submission records preserve earlier editions.

Run `make papers` at the repository root to build all five PDFs with `latexmk`. The individual targets are listed below. The [release index](../release/README.md) distinguishes Hexagon versions from earlier local revisions. The [4 December submission log](../release/hexagon_short_intervals_20261204/README.md) records the short-interval paper’s initial compilation hold. Hexagon published the same source as v2 on 5 December.

## Butson Hadamard matrices of order 8q from finite fields

For every odd prime power \(q=p^e\ge7\), this paper constructs a Butson matrix of order \(8q\) over the \(p\)th roots of unity. The construction starts with a field-valued array in which each difference between two rows contains every element exactly eight times. Applying any nontrivial additive character gives a Butson matrix. Conversely, orthogonality for all such characters recovers the eight occurrences. Over a prime field, one character suffices. At \(q=7\) the paper gives two monomially inequivalent matrices of order 56. Together the constructions answer four of the five cases in Nuñez Ponasso’s Research Problem 9.

Build with `make paper-index-eight`. From the repository root run `python3 scripts/replay_index_eight.py`. The [version cited by the paper](https://github.com/sashakolpakov/butson_towers/blob/1b42adbc63a4162be951f5f4eb84203d863a0306/scripts/replay_index_eight.py) records the exact checks. The default check uses the Python 3.10+ standard library. With NumPy and SymPy installed, add `--expanded` to construct two arrays in each of ten fields and check all 299,552 row-pair distributions.

## Hadamard sections of Paley matrices

Which finite-field quadratic-character tables contain a real Hadamard matrix of order twelve? The answer is precisely the odd prime powers \(q\ge47\) other than 49. The paper gives the tensor construction, proves a general embedding bound, and finds the smallest odd field admitting an order-sixteen section. It also treats Nuñez Ponasso's question about independent random sign rows. The [repository replay](https://github.com/sashakolpakov/butson_towers/blob/1b42adbc63a4162be951f5f4eb84203d863a0306/scripts/replay_paley_sections.py) checks the coordinates, the exclusions and the random-row calculation.

Build with `make paper-paley-sections`. Run `python3 scripts/replay_paley_sections.py` from the repository root. The replay requires Python 3.10 or later and a C++20 compiler with 128-bit integers.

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

Build this paper with `make paper-search`. For a quick check of the printed data, run `python3 scripts/verify_manuscript_data.py`. The paper's appendix uses the v4 code tag and its original Python module names. The [construction guide](../search/README.md) gives the corresponding commands for the current checkout. The submission receipts include [v1](../release/butson_towers_v3/submission-status.json), the [cancellation of v2](../release/hexagon_2611_01070_v2/cancellation-status.json), the [28-page v3](../release/hexagon_2611_01070_manuscript/README.md) and the [45-page submission labelled v4](../release/hexagon_2611_01070_v4/README.md). Hexagon publishes that last source as [2611.01070v3](https://hexagonmath.org/src/2611.01070v3/files).
