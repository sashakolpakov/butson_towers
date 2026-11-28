# Conditional paired-design pilot

> Current status update (28 November 2026): 26968 and42808 are new to the
> best of the author's knowledge after the dated Hexagon/Alpoge checks.
> The [completed paired record](../paired-od-completed-orders-20261128.json)
> adds ten further new and three recovered known orders. Original exploratory fields below remain dated
> evidence. The Pender41368 representative comparison is still unresolved.

**Original exploratory status before the update above:** no new order was announced at that checkpoint. Compact real-sign constructions
of orders 26968, 41368 and 42808 have exact structural Gram proofs. Priority
remains unassessed for 26968 and 42808. A university-hosted 2020 work explicitly
claims H41368, so it is retired from the novelty queue pending old-recipe audit. They do not enter the manuscript's 65-order ledger.
Order 43768 is an already-known engineering control.

The [main research report](../../../docs/LOWER_ORDER_SEARCH_PIVOT.md) explains
the construction, its cost and its finite limitations. The reusable backend is
[paired_od.py](../../../experiments/scalar_lift/paired_od.py).

The `compact/` payloads contain every coefficient label, Williamson first row
and row/column pair. The JSON records distinguish complete exact input Gram
proofs by cyclic reduction, verified finite Paley and transfer algebra, and
arbitrary-entry software controls. The final dense matrices were not allocated
or densely Gram replayed. Run this from the repository root:

```sh
.venv/bin/python certificates/scalar-lift/paired-od-pilot-20261128/replay.py
```

The paired transfer's full core Gram follows from the verified input
`FF^T=F^TF=2(q-1)I`, `D^2=2I`, and `Fprime=-(DFD)^T/2`.
Noncommutative reduction proves `VV^T=2qI` without commuting `D` and `F`.
Complete Paley cyclic correlations and half-row sums give
`UU^T=2qI-4L`, where `L=I8 tensor J_n`. With the checked border and
`J2 Pi=Pi J2=0`, the entire core Gram is

```text
8L tensor J2 + 2(2qI-4L) tensor J2 + 2(2qI) tensor Pi
= 4qI tensor (J2+Pi) = 8qI.
```

The [independent transfer audit](independent-transfer-audit/AUDIT.md) derives
these identities and separately reconstructs every H248 entry.

The eight-dimensional border Gram and border/core cross identities are checked
exactly. All eight possible paired sign tiles are checked under the `Fprime`
operation. Portable tests also verify dense H248; `compact/positive-controls.json`
records a byte-identical reconstruction and full Gram replay of published H4792.
`LiteralPaired` requires its full input Gram to have been proved externally.

`universal/` is a self-contained finite search packet. Every signed-unit cyclic
T5 and T7 source was tested in the specified Cooper--Wallis array for a pairing
valid with four independent variables; both finite censuses are empty. The
six conditional positive pairings and exact coefficient templates are retained.
The separate [independent audit](independent-universal-audit/AUDIT.md) proves
the pruning and independently recounts all sources and tests tiny matchings.
These results classify neither all orthogonal designs nor all Hadamard pairings.

The [primary-source audit](CONDITIONAL_PAIRING_PRIMARY_AUDIT.md) gives positive
older recipes for 11608, 12568, 14968, 21688, 37528 and 43768. It also explains
why the two surviving priorities remain unassessed: the relevant handbook
entries were not acquired. The later [Pender primary claim](pender-prior-claim.json)
records the direct historical evidence for 41368, with its exact scope. A bounded search with no supplied construction is
not evidence of global novelty. The `kumar-positive-audit/` retains a scoped
comparison against the 34 announced orders; its dated aggregate frontier is
not substituted for the newer Explorer snapshot.

Some historical evidence runners retain original scratch paths. The compact
replay above and the active backend/tests have no scratch or download dependency.
The universal packet's own README gives independent native replay commands.
The three frozen scratch archives are retained privately with hashes in
`archives.json`; `manifest.json` covers this public packet.
