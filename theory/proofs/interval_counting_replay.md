# Replaying the interval-count arithmetic

From the repository root, run:

```sh
.venv/bin/python -m theory.code.density_checks \
  --ledger certificates/scalar-lift/completed-order-inventory-v3.json \
  --output /tmp/hadamard-interval-counts.json
```

The retained report is
[`theory/certificates/interval-counts.json`](../certificates/interval-counts.json).
The default order bound is one billion and the default verified design
parameter is t=631. The `--limit` and `--t` options change the finite
arithmetic problem. An alternative t remains conditional on a separately
verified design; this script does not establish design existence.

The report counts distinct source orders, records parameter collisions,
separates the prime stage-zero contribution from the other parameters, and
checks exact powers of two. It also replays the sharp leaf budget and the
closed minimum-cost formula for the specified classical product grammar.
It does not search for or construct a new matrix, establish priority for
an order, or prove an asymptotic theorem by finite computation. The proofs
are in [`interval_coverage.md`](interval_coverage.md) and the theory manuscript.

Run the independent finite controls with:

```sh
./scripts/run_tests.sh theory/tests/test_density_checks.py
```

They compare source enumeration with trial division and the cost formula
with the existing mixed-tree optimizer, while checking collisions and
scaling for odd and even design parameters. The ledger's SHA-256 digest
identifies the finite input inventory used in a report.
