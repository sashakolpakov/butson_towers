# Eight additional Spence/T631 families

Checked 28 November 2026 UTC. The current source and manuscript prove
`H(1262(q+1)q^r)` for every prime power `q=1 mod4` and every integer `r>=0`,
using the classical Turyn source, classical Spence recurrence, and the exact
retained T631 design. Eight newly listed specializations increase the selected
family inventory from nine to seventeen; this is not eight new recurrence
mechanisms or a claim that every member has a previously unknown order.

The executable extension covers q=25,73,157,181,193,233,10301,30757.
Six manageable r=1 sources receive complete exact group-norm replay and
algebraic endpoint proofs. Three have positive prior constructions; the
remaining three are new to the best of the author's knowledge after the dated
checks. No new Lean claim is made. The two large first stages are implicit
theorem outputs and are not separately admitted finite census entries.

`primary-audit/` retains the dated positive-gate tests, exact family valuation
comparisons, and the thirteen public Hexagon primary archives (in the tarball).
Their capture time, the subsequent HTTP403, and the resulting limits are
recorded in the audit. No exhaustive priority check is claimed.

`independent-audit/` contains the audited source bytes, original results,
independent bitset algorithms, and the final hash comparison. The portable
copies resolve repository inputs relative to this directory. They write new
timed reports to `/tmp/butson-family-independent-replay/` (override with
`BUTSON_FAMILY_AUDIT_OUT`) and preserve the dated output bytes. The original scripts and previous active preflight
implementation are preserved under `historical/`.

From the repository root:

```
.venv/bin/python -m experiments.scalar_lift.extended_spence_families
.venv/bin/python -m experiments.scalar_lift.extended_family_inventory
python3 scripts/verify_manuscript_data.py
./scripts/run_tests.sh tests/test_extended_spence_families.py tests/test_extended_family_inventory.py
```

The full repository suite, strict documentation build, and manuscript build
are recorded separately in `validation.json` after completion. Frozen
submission packages, earlier ledgers, old certificates, and background search
inputs retain their original bytes.
