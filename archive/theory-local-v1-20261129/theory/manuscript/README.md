# Theory manuscript

*Uniform Hadamard constructions and their interval coverage* is the separate theory note. The current draft has 10 pages, including appendices and references. The main results give a uniform source construction, an exact asymptotic count of distinct orders in each fixed-ratio interval, and multiparameter product formulas with the optimal exponent for the stated classical rules.

From the repository root, compile with:

```sh
latexmk -cd -pdf -interaction=nonstopmode -halt-on-error \
  -outdir=build theory/manuscript/main.tex
```

The PDF is `theory/manuscript/build/main.pdf`. Finite arithmetic replay:

```sh
python -m theory.code.density_checks \
  --ledger certificates/scalar-lift/completed-order-inventory-v3.json \
  --output /tmp/hadamard-interval-counts.json
```

The finite checks do not prove the analytic asymptotic by experiment. The fixed source witness and its exact construction proof remain in the companion search manuscript. No new Lean theorem or individually audited new-order count is claimed here.

See [the manuscript audit and proof explanation](../docs/manuscript_review.md) and [the build record](../docs/manuscript_validation.json).

This is a local draft. The proposed Hexagon target is `2611.00962v2`; its unpublished reservation has not yet been verified through an owner draft. Nothing has been uploaded or changed remotely. Publication requires Sasha’s approval.
