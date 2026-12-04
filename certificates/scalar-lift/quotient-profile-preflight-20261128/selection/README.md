# Exact selection of small field-product source cells

This checks candidate cells from the existing dated source-listed gap ledger.
It performs no binary core matching. It proves neither existence nor
nonexistence at any Hadamard order.

The source group is Q x (F_p,+) x (F_r,+), with odd prime powers p and r.
Each source row is fixed by the independent quadratic-residue multipliers
of the two fields. The nine orbit lengths are the outer product of
(1,(p-1)/2,(p-1)/2) and (1,(r-1)/2,(r-1)/2).

`select.py` examines Q=C6, with all four fine rows invariant under quotient
inversion after choosing origins. `select_v4.py` examines Q=C2 x C2, where
inversion is the identity and all four quotient fibres are independent.
The historical N=119 C6 cells are omitted because they have separate replay
records. The tool preserves the fixed-row and group assumptions explicitly.

## Gates

1. Enumerate all complete coarse quotient profiles with the proposed exact
   generator and the signed orbit-sum alphabet.
2. For C6, retain every vertex-reflective coarse row and every centered
   representative modulo only signs and half-turns. Choosing an origin for
   coarse reflection is not treated as an arbitrary fine symmetry.
3. Count the actual choices of nine orbit signs for every coarse entry.
   Products across the four independent fibres give raw row-pool sizes,
   rather than estimates based on orbit count alone.
4. Apply two successive necessary projection-energy tests. Compressing the
   original source along F_p forces energy

       4*q*p*r - 4*(q-1)*(p-1).

   For each of the 512 orbit-sign words the projected energy in its fibre
   is calculated literally from the orbit weights. A bitset dynamic program
   tests whether the required total can be attained across all four rows.
   The same is done along F_r. Q-fibre multiplicities are (1,2,2,1) in the
   reflected C6 model and (1,1,1,1) in V4.

Each projection test is necessary separately; passing both does not imply
compatible simultaneous choices, full correlations, or a flat border.
Their value is rejecting a cell before generating its binary row pools.

## Results

There are 23 C6 field-product cells in the declared source list, excluding
the historical N=119 cells. Four target orders have surviving reflected
profiles: 2396, 3452, 4124 and 5036. Their data, centered rows, exact raw
pool counts and projected-energy flags are in `selection.json`.

All 18 V4 field-product cells are excluded by these gates. Only 3004,
5468 and 6268 reach a nonempty coarse catalogue; every one of their coarse
profiles fails a factor-projection energy test. This concerns the declared
strong QR multiplier cells only. Weaker multiplier groups and other source
models remain outside this selection.

Rerun with Python's standard library from the repository environment:

```sh
python3 /tmp/q6-chart-selection/select.py
python3 /tmp/q6-chart-selection/select_v4.py
```

The scripts read the current working tree's exact quotient generator and the
dated source ledger by explicit path. Hashes of those inputs and scripts are
retained in the JSON reports. No original certificate or repository file is
modified.
