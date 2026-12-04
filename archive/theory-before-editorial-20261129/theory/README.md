# Hadamard existence, coverage and matrix production

This area has its own [manuscript](manuscript/main.tex),
[local PDF](manuscript/build/main.pdf), [code](code/) and [tests](tests/).
The current draft is 19 pages, with main text through page 12.
[Proof explanation and audit](docs/manuscript_review.md) describe its scope.

The fixed T631 source has several consequences:

- Turyn–Spence sources give `H(1262(q+1)q^r)` for every prime power
  `q=1 mod4` and every `r>=0`.
- Negacyclic Paley blocks give `H(631(q+1))` for every prime power
  `q=3 mod4`. The union contains 88,828 distinct orders through one billion.
  These are counts of formula outputs; finite-order priority remains in
  the [constructive ledger](../search/docs/RESULTS_SCOPE.md).
- Mixed products use the factor 631 once. For k sources, the optimal
  stated product rules give order
  `2^(2+ceil(7(k-1)/11)-k) * 631 * product((q_i+1)*q_i^r_i)`.
  A separate source product preserves a Williamson-type quadruple for reuse.
- Products with classical Paley inputs inherit Ford's larger distinct-order
  counting scale in every fixed-ratio interval. This is a classical
  consequence, rather than a new global density record.
- Independent block choices turn our rank-distinguished order-885924 pair
  into at least `2^ell+1` inequivalent matrices at order `885924*2^ell`.
  These orders already follow by doubling. The matrix-class assertion and
  the order counts have separate scopes.

Run from the repository root:

```sh
make test-theory
make paper-theory
python -m theory.code.structured_sources --output /tmp/structured-sources.json
python -m theory.code.paley_t_product --prime 43 \
  --order-count-limit 1000000000 --output /tmp/paley-t-product.json
python -m theory.code.block_bootstrap --output /tmp/block-bootstrap.json
```

`paley_t_product` verifies the literal T631 data and small negacyclic
blocks, then accesses the order-27764 matrix by an implicit entry recipe.
Its numerical implementation covers bounded prime fields; the paper proves
existence for all stated prime powers. Dense controls have an explicit size
budget. `block_bootstrap` checks full small matrices and direct modular
ranks, and binds the existing large-seed rank certificate without allocating
an order-885924 matrix. See its [production guide](docs/BLOCK_BOOTSTRAP.md).

The [density and bootstrap audit](docs/DENSITY_BOOTSTRAP_AUDIT_20261129.md)
links the primary literature and Cinna's research note. The original
[finite counting replay](proofs/interval_counting_replay.md),
[product/quaternion assessment](proofs/quaternion_composition.md), and dated
certificates retain their declared scopes. The first ten-page local theory
draft is preserved under `archive/theory-local-v1-20261129/`.

No new Lean theorem is claimed. Both active manuscripts remain local working
sources; nothing may be uploaded or submitted without Sasha's approval.
