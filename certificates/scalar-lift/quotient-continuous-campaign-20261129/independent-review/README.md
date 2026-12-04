# Independent continuous-campaign review and literal source verifier

The native stochastic worker was reviewed at source SHA
`a1b862f577acfc4aad3de19d187b4ee3f0725afaa6505222032b008ce2b2eca6`.
Its included Fourier Model has the previously audited SHA
`fe0adf1aec77cd80b9b0ccbbf32e36b3247a1520b4fe6718b2da6f7775a74886`.

Sparse Fisher-Yates samples raw row indices without replacement within a
seeded row batch. Bounded rejection avoids modulo bias. Different batches
may repeat words, and retained PSD classes are not uniformly sampled classes.
The CD reservoir is uniform over the eligible prefix actually scanned, not
over unvisited pairs. Full-key comparisons retain unequal hash collisions.
All global completion flags remain false; an actually exhausted empty raw row
can separately exclude its fixed finite coarse/mode chart.

The independent sampler probe checked132096 exhaustive small-population
draws,90000 large-population draws including54-bit populations,10000
mixed-radix round trips, reproducible seeds and exact-key deduplication.

## Literal candidate verification

Requires Python3 with NumPy. The adjacent `finitefield_helpers.py` is a pure
copy of the earlier independent helper. `verify_candidate.py` supports odd
prime powers generally: F9/F27 retain the existing models, and other extension
fields use deterministic monic polynomials checked for irreducibility by
exhausting possible monic factors up to half the degree. No arithmetic modulo
9 or27 is substituted for those finite fields.

```sh
python3 -B verify_candidate.py --request candidate.json --output verification.json
```

The request contains:

```json
{
  "p": 11,
  "r": 9,
  "rows": [[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0]],
  "words": ["0x0","0x0","0x0","0x0"],
  "join_pool_permutation": [0,1,2,3],
  "source_job": "job provenance"
}
```

This JSON illustrates the schema only; its zero coarse rows do not describe
a valid source. `rows` (alias `coarse_rows`) contains the actual four six-entry
coarse rows in original pool order. Each word contains six9-bit masks at bit
offsets9q, q=0..5, and words arrive in join order. The permutation lists the
original pool index of each join word. Hex strings preserve all54 bits.
Optional `modes` are in original order; optional `source_modes` from native
candidate records are in join order. The verifier restores the row order.

For G=C6 x F_p^+ x F_r^+, every literal combined PAF is reported:4|G| at zero,
-20 on nonzero N shifts, and4 off N. The reconstructed coarse rows must agree
exactly with the declaration. A successful report always leaves
`hadamard_existence_claimed=false` and `border_verified=false`; the finite
flat border remains a separate gate. Exit status is zero for a matching
literal core and nonzero otherwise. The default literal budget is20000 group
points and can be set explicitly with `--max-points`.

The published known-order control can be replayed with:

```sh
python3 -B verify_candidate.py --known-control /path/to/known1388-tableA2.json \
  --output control-verification.json
```

The positive H1388 core passes all342 shifts. Flipping two opposite signs
inside one coset preserves its coarse row but fails235 literal shifts.
Native packing/permutation diagnostics on F9 x F11 and F27 x F11 also pass;
their arbitrary rows are explicitly rejected as source witnesses. Field
arithmetic was additionally checked at orders25,49 and81.

## Safe early projection gates

Compressing the p factor gives the exact total four-row energy
24pr-20(p-1); compressing r gives24pr-20(r-1). A free-Q row has six independent
fiber energy slots. A reflected-Q row has four slots weighted1,2,2,1. Using
the latter restriction on free-Q rows would be unsafe. Necessary remaining-
energy DPs can reject sampled rows and pair joins early; exact full-key hits
already imply the final projected identities.

`check_N119_projection.py` independently checks all six free fibers in all
four complete QR7 x QR17 coarse profiles. Compressing17 has no attainable
target energy in every profile. This excludes the fixed N-action source
chart irrespective of Q reflection, not H2876 in general.

```sh
python3 -B check_N119_projection.py --catalogue c6-s119-orbits.json \
  --output N119-energy-replay.json
```
