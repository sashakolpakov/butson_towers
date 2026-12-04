# Hadamard existence and interval coverage

This area studies which Hadamard orders follow from verified input families
and specified classical constructions. It has its own
[manuscript](manuscript/main.tex), [proofs](proofs/),
[code](code/) and [tests](tests/). The
[constructive search](../search/) retains matrix witnesses, source searches
and the construction manuscript.

The main family gives Hadamard matrices of order $1262(q+1)q^r$ for every
prime power $q\equiv1\pmod4$ and every $r\geq0$. For each fixed $c>1$, it
supplies asymptotically $(c-1)N/(2524\log N)$ distinct orders in $[N,cN]$.
Classical products give formulas with arbitrarily many independent source
parameters and exact minimum power-of-two cost $\lceil7(k-1)/11\rceil$
within the declared product rules. The manuscript's appendix proves the
limits of those rules. Finite arithmetic replays check their stated bounded
controls; individual-order priority belongs to the constructive ledger.

- [Interval coverage and density limits](proofs/interval_coverage.md).
- [Exact finite count definitions and replay](proofs/interval_counting_replay.md).
- [Product-rule derivations and quaternionic boundary](proofs/quaternion_composition.md).
- [Recorded finite counts](certificates/interval-counts.json).

Run commands from the repository root:

```sh
make test-theory
make paper-theory
python -m theory.code.density_checks \
  --ledger certificates/scalar-lift/completed-order-inventory-v3.json \
  --output /tmp/hadamard-interval-counts.json
python -m theory.code.existence_product_closure --help
python -m theory.code.quaternion_bridge_exact --help
```

The product-tree checker verifies rule arithmetic and exactly-once leaf
use conditional on input existence. It does not infer input existence from
divisibility by four. Uniform specializations cite the retained
[construction theorem](../search/docs/EXTENDED_SPENCE_FAMILIES.md); interval
counts bind their finite input ledger by SHA256. The historical
[issue-340 packet](../certificates/scalar-lift/issue340-theory-20261129/)
keeps the paths and source digests used when it was prepared.
