# Positive-gated paired-design extension through order 100000

This packet records **13 additional exact compact real Hadamard constructions**:
26168,44728,54968,55288,66328,75128,80728,82168,86168,88568,91288,91768,91928.
Of these, **54968,88568 and91928 are known controls** after an independent
check caught an omitted Seberry--Yamada WT-input gate. The other10, together
with the preceding26968/42808 constructions, give12 newly qualified order additions labelled **new
to the best of the author's knowledge** after the dated scoped primary checks. This qualifier does not assert an exhaustive priority theorem.
No proof-assistant claim or new unconditional infinite output family is made.

The direct construction uses a prime r=1 modulo4, a repeated-member Turyn
Williamson quadruple of width w=(r+1)/2, the conditional paired coefficient
orthogonal design of order20, and the Paley paired-block transfer at the prime
q=10w+1=5r+6. Thus the real sign input has order20w=2(q-1), and the final real
sign matrix has order8q and Gram scale8q. Every source is built directly; the
pilot uses no rejection sampling for rare T-sources.

`preflight.json` enumerates all86 prime-r/prime-q instances with final order at
most100000. It applies sufficient positive classical construction gates before
matrix verification. The initial preflight excluded73 instances and built13
survivors. Independent review caught the additional WT-input gate; the corrected
preflight excludes76 instances and leaves10 qualified novelty candidates.
All13 constructions remain valid, with3 retained as known controls. Gates include the dated
Explorer seeds, Paley, ordinary T/WT products, published T463, Agaian/Kronecker
closure, complex-Golay constructions (including the fuller sufficient family),
dihedral Golay constructions with published seed parameters7,9,15,
Seberry--Yamada H8q with an actual WT input of width(q-1)/2, and the
paired12w/52w transfers with actual available WT/equal-member WT inputs. The
latter availability checks include all11 retained classical Spence recurrences,
not divisibility alone. H41368 is separately excluded because of Pender's
historical claim; the old recipe remains unresolved. Existing26968/42808
witnesses are excluded from repeated construction.

`additional-primary-checks.json` records literal/grouped-order searches of
all13 already-fetched matrix-related Hexagon source archives. No new endpoint
was found there. The actual twelve Alpöge/Claude odd source parts are smaller
primes and do not divide any new prime q; products, doubling and Agaian
multiplication cannot eliminate those odd factors to produce any target8q.
The Hexagon general bordered theorem requires actual new cores and frames,
which its paper does not supply for these targets. The qualifier is the same
bounded author-knowledge convention used for earlier project results; an unread
handbook entry is not treated as an extra approval gate.

`evidence/HN-compact.npz` retains every coefficient label, source sign row and
row/column pair. The adjacent JSON records all exact input cyclic Gram and
amicability coefficients, every block-circulant input Gram coefficient, all
outer paired blocks, every Paley cyclic character coefficient and required
half-row sum, and the executable noncommutative transfer and border proof.
Each complete input Gram proof is exact by cyclic reduction. The final Gram
proof is structural; the final dense matrices were neither allocated nor
densely Gram replayed. Arbitrary-entry samples are additional software controls,
not substitutes for those full identities. The existing backend's independent
H248 and published-H4792 controls remain the construction controls.

The pilot continued after every success. The first authorized batch used58.08
CPU seconds and completed11 witnesses;91768 was interrupted and was **not**
accepted at that point. A second authorized batch used16.18CPU seconds and
fully verified91768 and91928. `status.json` preserves both batches and that
first interruption. The final mathematical witness list has no deferred candidates; the corrected novelty list contains10 orders. The
74.26CPU-second total is split explicitly; it is not described as a single
60-second run. A complete finite prime-parameter cohort does not classify all
Hadamard matrices, all source models, or every possible order below100000.

Portable compact replay (from the repository root, using its existing backend):

```sh
.venv/bin/python certificates/scalar-lift/paired-od-extension-20261128/replay.py --repo .
```

If the packet is still staged, substitute its actual replay.py path. The
research runners search.py, verify-first-batch.py and verify.py retain their
executed scratch/repository paths. They are not used by the portable replay.
No frozen preceding pilot record, submitted package or original background
worker was modified. `manifest.json` covers all packet bytes except itself.

The correction is explicit in `knownness-correction.json`. The old preflight,
status and three provisional metadata records are preserved separately in
`historical-before-WT-gate-correction/`; they are superseded for current
novelty admission. The first preflight's omission is not hidden by rerunning
matrix verification. The known WT widths3435,5535,5745 have Turyn prime
parameters6869,11069,11489, respectively, and give known orders54968,88568,
91928 by the published Seberry--Yamada transfer.

The versioned main inventory admits these13 witnesses as10 qualified new
orders and3 recovered known orders. Together with the preceding26968/42808
pair, the15 admitted outputs change the main counts from34new+31known=65
to46new+34known=80. The engineering controlsH43768/H4792/H248 and pending
historical-claim caseH41368 remain outside that announced inventory.

The current aggregate replay is
`python -m experiments.scalar_lift.paired_completed_orders`. The
[completed paired certificate](../paired-od-completed-orders-20261128.json)
and [version-two ledger](../completed-order-inventory-v2.json) bind the
current status decisions and exact sources while retaining the original65-order
ledger. The exact [classical representatives](prior-controls/README.md)
for the three known outputs are retained with their limited labelled-array
comparisons. `archives.json` identifies the frozen source-run and full
Hexagon-source snapshots.
