# Externally published periodic T463

This ingredient was acquired from the Hadamard Matrix Explorer, version 63,
not discovered by this project. The primary table lists
[`G(TM(463),W(5))` at order 9260](https://www.math74.com/Hadamard/09/).
The [notation](https://www.math74.com/Hadamard/notation.html) distinguishes
periodic T-matrices from stronger aperiodic T-sequences.

`source.json` retains all four literal rows, the normalized origin, the 42
nonorigin orbit states, row sums `(-10,11,11,11)`, multiplier 15 of order 11,
and all 463 exact summed cyclic correlations. Its source PNG and extraction
script hashes are retained. The entry alphabet is `{0,+1,-1}` with exactly
one nonzero coordinate at each residue. Its coordinate action is identity;
it is not a C3 chart.

Replay independently from the project root with its NumPy environment:

```sh
.venv/bin/python artifacts/published-t463/extract.py \
  artifacts/published-t463/Hadamard_9260.png /tmp/published-T463-replay.json
```

The decoder imports no search modules. It checks PNG CRCs, decodes a
sufficient first-row GS/CRT slice, reconstructs the source and verifies every
cyclic correlation. It does not claim to have multiplied the entire PNG
matrix by its transpose. The reconstructed T463 itself is the source witness.

`orthogonal-design-proof.json` separately checks all 4630 polynomial cyclic
coefficients of the complete order 1852 four-variable orthogonal design,
including coefficient support/entry checks. Combining it with the retained
commuting symmetric Williamson-type partners uses their declared scalar
algebras, normalized trace metrics and literal sign actions. These ordinary
products are prior construction consequences of the published ingredient;
no new real order, new ingredient, classification or Lean theorem is claimed.

The orbit-state encoding here stores the origin separately. It must not be
passed to a C3-only orbit expander or interpreted as a phase classification.
