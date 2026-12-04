These are exact bounded searches for additional sign cores on C6 times the additive groups of two finite fields. This batch found no new core or Hadamard matrix. The parent construction programme already has 49 orders claimed new to the best of the author's knowledge and 17 explicit infinite families; these searches do not replace those positive results.

The native C++17 sources use integer arithmetic and the standard library. Compile and replay a saved union case from this directory:

```sh
./replay-native.sh search_union.cpp 11 9 UUUU \
  union-H2396-c2/input.txt /tmp/qr-c6-union-replay 20 5000000
```

The arguments after the source name are field sizes, four row modes, saved coarse input, output directory, seconds and maximum raw words per row. The output directory is created if needed. `result.json` records the actual completeness status; `matches.jsonl` contains any full-key matches. The older reflected sources `search.cpp` and `search-v1.cpp` take the same arguments without row modes and use four coarse entries per row. All later variants use six coarse entries per row.

`replay-cases.json` gives the saved source, field order, row modes and relative input/result paths for every final cell. Bounds are resources, not proof gates: a slower machine may need a larger seconds argument to finish. A cap or budget stop is never an exhausted cell. Saved source hashes and the complete records distinguish earlier capped attempts from subsequent completed runs.

Modes R/P/S/B impose Q inversion alone or coupled to a nonsquare multiplier on the first, second or both field factors. F leaves all six Q fibres independent. U allows R, P, S or B independently in each row. U pools retain one actual word and its originating mode for each complete exact PAF signature within the same fixed coarse row. This preserves existence in the union, without classifying matrices or modes. `accepted_literal_rows` counts accepted generated row occurrences; `pool_sizes` counts retained distinct PAF signatures. For U, `accepted_per_row_mode` and `retained_origins_per_row_mode` have columns R/P/S/B. The 1,181 added signatures count retained non-R origins after generating R first, separately within each tested fixed coarse row; repeated coarse rows across cells can contribute more than once.

For the union and full-Q variants, a word contains six 9-bit fibre masks at bit offsets 0, 9, 18, 27, 36 and 45. Bits enumerate `(0, QR, NQR)` in the first factor, then the second. A zero bit means +1. Witness words and modes are in `join_pool_permutation` order; invert that permutation before assigning them to coarse rows. Orders 9 and 27 mean finite fields F9 and F27 with their additive groups, not cyclic rings.

Replay the native matcher diagnostic:

```sh
./replay-native.sh actual_join_probe.cpp /tmp/qr-c6-matcher-control
```

This probe uses actual accepted rows and a planted sum of their keys. It deliberately relaxes the scalar partial-sum bound. The target is synthetic and is not a Hadamard source. The 1-bit hash forces false hash hits, and full-key comparison must retain exactly the planted match. A negative target has no exact match. Saved control outputs are under `actual-join-control/`.

With Python 3 and NumPy, the independent literal replay validates retained union rows, full packed Fourier keys, and the saved planted witness decoding:

```sh
python3 check_union_controls.py --output /tmp/qr-c6-union-controls-replay.json
```

The `--output` argument keeps replay output outside the archived source directory; omitting it preserves the original output location for backward compatibility. The checker reads only finite-field definitions and exact symbolic helper functions from `verification/`, not their top-level searches. Its controls and the earlier independent native-versus-literal diagnostics are separate from search results. No diagnostic row is claimed as a construction witness.
