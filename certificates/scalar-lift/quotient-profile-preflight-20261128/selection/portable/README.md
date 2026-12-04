# Exact quotient-chart selection and the additional N=119 two-free check

These helpers select finite binary-source models and replay their pool data. They do not establish Hadamard nonexistence, classify matrices up to equivalence, or supply a border for a new source. The existing construction programme's 49 author-knowledge new orders and 17 explicit infinite families are separate results.

Python 3 is sufficient for selection; NumPy is additionally required for the independent D-pool replay. The native check needs a C++17 compiler supporting `unsigned __int128` and a little-endian host. `REPO` below denotes the root of the `butson_towers` checkout. Paths are quoted; choose fresh output directories.

## Select quotient charts

From this directory:

```sh
REPO=/path/to/butson_towers
OUT=/path/to/fresh-chart-selection
python3 select.py --repo "$REPO" --out "$OUT"
python3 select_v4.py --repo "$REPO" --out "$OUT"
python3 select_mixed.py --repo "$REPO" --out "$OUT"
python3 q4_order3_regression.py --output "$OUT/q4-order3-obstruction.json"
```

`--repo` defaults to the current directory; `--out` defaults to `./quotient-chart-selection-output`. The selectors use exactly the retained `experiments/scalar_lift/quotient_profiles.py` API and `certificates/scalar-lift/current-source-preflight-v3-20261128.json` order ledger. Their mathematics is unchanged from the recorded selection. `portable-validation.json` records exact agreement of all non-timing selection outputs with those original runs.

`select.py` ranks fully Q-reflected C6 charts. `select_v4.py` applies the two-factor QR model over V4. `select_mixed.py` records the original one-free/all-free selection with its stated caps; it is not the later two-free, three-free, or per-row twisted-mode search selector. All factor-compressed energy tests are necessary conditions only. An omitted cell or a work-cap rejection is not excluded. The finite-field factors use their additive groups; for instance, the order-nine factor is C3 x C3.

The order-three obstruction has its own proof in `q4-order3-obstruction.md`. Its automorphism acts only on V4 and fixes each of the four rows individually; coupled actions on N and actions permuting rows are outside its scope.

## Rebuild the additional N=119 two-free cell

The two native source files in `twofree/` are unchanged copies of those used in the recorded run. The C row has coarse profile (5,5,5,5,5,5), and D has (-9,-9,-7,-7,-7,-5). Both have six independent Q fibres. A and B retain the earlier Q-reflected pools. The fixed N action is the independent quadratic-residue action on C7 and C17. Profile index 0 is the recorded representative; do not interpret the generator's second orientation as an additional inequivalent matrix.

Set `HERE` to this directory, and `WORK` to a fresh directory. Compile and regenerate A/B using the existing baseline certificate source, then C/D using the new generator:

```sh
REPO=/path/to/butson_towers
HERE=/path/to/this-directory
WORK=/path/to/fresh-twofree-replay
mkdir -p "$WORK/pools"
cp "$HERE/twofree/generate.cpp" "$WORK/generate.cpp"
cp "$HERE/twofree/match.cpp" "$WORK/match.cpp"
c++ -O2 -std=c++17 "$REPO/certificates/scalar-lift/lower-order-pivot-20261128/q6_2876_preflight.cpp" -o "$WORK/baseline"
c++ -O2 -std=c++17 "$WORK/generate.cpp" -o "$WORK/generate"
c++ -O2 -std=c++17 "$WORK/match.cpp" -o "$WORK/match"
"$WORK/baseline" "$WORK/baseline-pools"
cp "$WORK/baseline-pools/pool-0.bin" "$WORK/pools/pool-0.bin"
cp "$WORK/baseline-pools/pool-1.bin" "$WORK/pools/pool-1.bin"
"$WORK/generate" 0 2 "$WORK/pools" 60
"$WORK/generate" 0 3 "$WORK/pools" 60
python3 "$HERE/audit_new_twofree_D.py" --workdir "$WORK"
"$WORK/match" "$WORK/pools" "$WORK/matching" 60 0
```

An already rebuilt `baseline-pools` directory from `certificates/scalar-lift/quotient-profile-preflight-20261128/lifting/benchmark_lifting.py --workdir FRESH_DIR` can instead supply the same A/B files. They use 88-byte records. The expanded C/D files use 100-byte records and must not be substituted into the earlier matcher's input.

Generation time budgets may be increased on slower machines. Before interpreting matching, check `complete:true` in both `pools/expanded-pool-*-preflight.json`. A complete recorded reconstruction has C: 2,985,984 raw words, 183,012 averaged-PSD survivors, 6,984 zero-odd records; D: 746,496 raw words, 45,232 survivors, 24 zero-odd records. Averaged PSD is a necessary gate for these Q-free rows, not a full per-row spectral test.

The matcher must finish with `finite_pool_search_complete:true` and `next_cursor:615882816`. The recorded result has 1,014,840 opposite-odd-compatible C/D pairs, 220,440 hashed pairs, and zero exact matches. Its `whole_chart_complete:false` is intentional: the conclusion concerns these four coarse rows and their specified row symmetries only. A time-limited run can be continued in a fresh matching output directory using the saved `next_cursor` as the final argument; only coverage starting at cursor zero and reaching the full pair box proves exhaustion of this finite cell.

The independent audit rebuilds all 746,496 D choices and compares every retained word, its 20 even spectral coordinates and its six odd coordinates. Separately, the default checks 1,026 selected retained rows at all 714 cyclic shifts. It does not perform that literal714 replay on every retained row. The literal odd convention is NQR-minus-QR, as recorded in the audit, irrespective of the native generator's historical label.

For optional historical C-byte comparison, supply an existing old expanded C pool:

```sh
python3 "$HERE/audit_new_twofree_D.py" --workdir "$WORK" --old-c-pool /path/to/old-expanded-C/pool-2.bin
```

Without that option the D audit is independent of the old temporary directory. `--output FILE` writes its report elsewhere. The audit also records hashes of the new C pool and the two copied native sources; these three files must be present even when only the D arithmetic is being replayed. The historical comparison is reported explicitly, and the D replay does not depend on it.

Minimal replay inputs are these helpers, `twofree/generate.cpp`, `twofree/match.cpp`, the repository baseline source named above, and the repository quotient API and source ledger for selection. Binary pools are regenerated; no original temporary directory is required.
