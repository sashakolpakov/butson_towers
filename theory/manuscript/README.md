# Theory manuscript

*New Hadamard orders via multiplicative functions* has
20 pages; the main text ends on page 11. It presents the two uniform
families together, explains how to reuse the fixed design in products,
and counts the resulting distinct orders. The opening theorem and
corollary collect the construction formulas and the base interval counts.

The appendices contain structured block calculations, counting details,
the limitation of the specified product closure, the precise Ford
estimate, a separate consequence for inequivalent matrices, and
reproduction instructions.

```sh
make paper-theory
make test-theory
```

Run from the repository root. The PDF is `theory/manuscript/build/main.pdf`.
[Proof explanation](../docs/manuscript_review.md),
[validation](../docs/manuscript_validation.json), and the
[reproduction guide](../README.md) give the mathematical and finite scopes.
The preceding audited 19-page draft is preserved in
`archive/theory-before-editorial-20261129/` at the repository root.

Hexagon published **2611.01381v1** on 29 November 2026.
[Public work record](https://hexagonmath.org/api/v1/works/2611.01381)
The frozen package, including the ancillary replay archive and submission
receipt, is in `release/hexagon_theory_20261129/` at the repository root.
The canceled reservation 2611.00962v2 could not be reused.

## Hadamard orders in short intervals

Hexagon received the nine-page paper as **2612.00445v1** on 4 December
2026. [Submitted files and receipt](../../release/hexagon_short_intervals_20261204/README.md)

The paper proves that every positive odd \(q\) admits a real
Hadamard matrix of order \(2^e q\) at every exponent
\(e\ge C3^{\log^*q}\). Its upper bound for the gap to the next Hadamard
order grows more slowly than any fixed iterate of the logarithm. The
final sections treat symmetric matrices and inequivalent matrices.
The comparison with orders obtainable from the earlier paper's product
rules is in a separate note.
[Submitted PDF](../../release/hexagon_short_intervals_20261204/manuscript.pdf) · [LaTeX source](friable_orders.tex) ·
[Proof and certificate replay](../proofs/friable_packet_orders.md) ·
[Quantitative upper bound for the earlier products](../proofs/interval_coverage.md#a-power-saving-for-the-completed-matrix-products)

Build the paper and run its finite construction checks from the repository root.

~~~sh
make paper-theory-intervals
./scripts/run_tests.sh theory/tests/test_doubling_block_packets.py \
  theory/tests/test_friable_packet_lengths.py \
  theory/tests/test_normalized_friable_packets.py \
  theory/tests/test_symmetric_hadamard_orders.py
env PYTHONPATH=src:. .venv/bin/python -m theory.code.doubling_block_packets 18 --verify
env PYTHONPATH=src:. .venv/bin/python -m theory.code.symmetric_hadamard_orders --q 47 --compact --verify
~~~
