# Quotient profiles before binary lifting

This search extension builds on our completed constructions at **49 orders new to the best of the author's knowledge** and **17 explicit infinite families**. The external H2396 campaign supplies reductions and obstructions while leaving that target unresolved. We are applying its useful ideas to seek additional matrices beyond the ones already constructed here. The [order-4792 descent check](ORDER_4792_DESCENT_CHECK.md) tests whether an explicit matrix at twice this target can supply a construction.

This preflight enumerates complete **compressed correlation profiles**, with exact integer arithmetic. It does not construct binary lifts or add a Hadamard order, family, equivalence class or Lean theorem. It applies to arbitrary small finite abelian quotients, with explicit resource caps.

The tool transfers three ideas from the [Hadamard2396 campaign](https://github.com/1337isnot1337/solved-conjectures/tree/19b8a61c035d88123b61adbaa09f1e6d70c75beb/results/hadamard-2396): bound relative quotient shapes by variance; keep necessary marginal projections compatible; and reject impossible fixed-row symmetry charts using signed orbit sums before lifting signs. The campaign's particular cyclotomic norm obstructions require separate target-specific derivations and are not automatically applied to our sources. Prime additive T919 has no proper nontrivial quotient for this compression method.

## Model and scope

On a quotient Q of order q, the four integer rows have parity s, entry bound s, and combined periodic correlation

    B(0)=4s+4delta; B(t)=4s for t!=0.

With e=s mod2 and x_i=(c_i-e)/2, the four variances D_i=q sum(x_i^2)-(sum x_i)^2 sum to delta(q-1). Each relative row has range at most floor(sqrt(2delta(q-1)/q)). The bounded relative rows are enumerated, all absolute baselines are restored, and two-pair correlation signatures enforce every quotient shift. Each output also receives literal all-shift verification. A resource limit raises an error; it never certifies a partial or empty catalogue.

The initial bordered source model has delta=q-1. Further quotient projection multiplies the fibre size and **keeps delta unchanged**. In particular, C6 with defect5 projects to C3 with twice the fibre size and C2 with three times the fibre size, still with defect5. Replacing defect by the new quotient order minus one would falsely reject valid data. Projection preserves actual row labels; independently normalizing separate marginals can lose compatibility.

Equivalence is exactly independent quotient translations and negations of the four rows, together with row permutation. Individual row inversions and additional common domain automorphisms are retained. Later lifting constraints and border data must carry or preserve the chosen row roles and coordinate changes.

For C6 at the initial defect5 the only variance multisets are (0,0,5,20), (0,0,8,17), (0,5,8,12), and (0,8,8,9); thus a constant compressed row is forced. This is not true at every index: the tests retain an explicit C8 counterexample.

## Reproduction

From the repository root:

```sh
python3 -m search.code.quotient_profiles --s 57 99 119 194 361 387 \
  --output /tmp/c6-profiles.json
python3 -m search.code.quotient_profiles --s 149 --moduli 4 \
  --output /tmp/c4-profiles.json
python3 -m search.code.quotient_profiles --s 119 \
  --orbit-weights 1,8,8,3,24,24,3,24,24 --output /tmp/c6-fixed-orbits.json
python3 -m search.code.quotient_profiles --s 238 --moduli 3 \
  --defect 5 --output /tmp/c3-marginals.json
python3 -m search.code.verify_quotient_control \
  --fixture certificates/scalar-lift/quotient-profile-preflight-20261128/known1388-tableA2.json \
  --full-gram --output /tmp/known1388-control.json
python3 certificates/scalar-lift/quotient-profile-preflight-20261128/independent_replay.py \
  --catalogue certificates/scalar-lift/quotient-profile-preflight-20261128/c6-generic.json \
  --weighted certificates/scalar-lift/quotient-profile-preflight-20261128/c6-s119-orbits.json
```

All these commands use Python's standard library. The separate native lifting benchmark below needs NumPy and a C++17 compiler. The full repository suite remains `./scripts/run_tests.sh`.

## Complete compressed catalogues

| Candidate scale | Quotient | Fibre size | Complete profiles |
| --- | --- | ---: | ---: |
| Known H1388 control | C6 | 57 | 92 |
| 2396 | C6 | 99 | 133 |
| 2876 | C6 | 119 | 184 |
| 4676 | C6 | 194 | 380 |
| 8684 | C6 | 361 | 573 |
| 9308 | C6 | 387 | 609 |
| 2396 | C4 | 149 | 14 |
| 2396 | C2 x C2 | 149 | 14 |

The C6 scale is 24s+20; the order-four scale is 16s+12. These are prospective endpoint scales, not existence results. The independently implemented C6 checker uses a forced constant row and a 2+1 full-correlation lookup, unlike the production two-pair difference-signature join. It recovers the same complete sets. Both parities of s and raw small-alphabet controls are tested.

The known H1388 fixture is transcribed from Table A2 of [Claude's November 2026 construction account](https://hexagonmath.org/pdf/2611.00637v1). The verifier checks all 342 original core shifts, catalogue membership, finite border identities, and all 962,578 distinct final row pairs. Its signed-byte matrix SHA256 agrees with the retained earlier proof: `d3182fca97d6369a4a080a9121eb0b8f2fdaa054c830e6cbb4eb0d52fb6d1022`.

The [dated order scan](../../certificates/scalar-lift/quotient-profile-preflight-20261128/order-scan.json) covers 44 C6-compatible entries from the existing source-listed gap ledger in about 5 seconds. The list preserves that ledger's dated status and is not a fresh exhaustive priority assessment. Those orders still require original binary sources and a completed endpoint construction.

## What changes for the 2876 chart

The retained C7/C17 fixed-row multiplier chart has fibre-orbit lengths 1,8,8,3,24,24,3,24,24. Exact signed orbit sums reduce 184 compressed profiles to four under the stated equivalence. Two are vertex-reflective in every row and reproduce the earlier coarse cells. The other two form one pair under common inversion and expose one additional nonreflective coarse case. They are not two inequivalent matrix claims.

A restricted finite lifting pilot uses the three retained reflection-invariant row pools and frees the fourth row in the new coarse case. The new row has 746,496 orbit assignments; 3,380 pass the necessary reflection condition on its autocorrelation; 24 pass exact spectral bounds. Independent literal 714-shift calculations recover every retained word and spectral coordinate. The exact matching scans all 615,882,816 A/B pairs against 18,720 C/D pairs, 8,024 of which pass the pair spectral gate, and finds zero matches. Matching took about 2.6 seconds in the first run; the portable rebuild, compilation and independent checks took about 12 seconds.

This exhausts the declared finite cell only. Other reflection assignments, additional free fine rows, weaker multipliers and other groups remain outside it. Reproduce in a fresh directory:

```sh
python certificates/scalar-lift/quotient-profile-preflight-20261128/lifting/benchmark_lifting.py \
  --workdir /tmp/q6-lifting-fresh --seconds 30
```

## Broader source searches

The first follow-up releases two fine rows in the new 2876 coarse case. The retained C/D pools have 183,012 and 45,232 rows. Instead of inspecting all 8,277,998,784 C/D pairs, the matcher first joins their exact opposite odd-correlation signatures: 1,014,840 pairs remain, and 220,440 pass the pair spectral bound. All 615,882,816 A/B pairs were then checked, with zero matches, in about 5.7 seconds. An independent implementation re-enumerates every one of the 746,496 possible D rows and compares all 45,232 retained records; a further sample of 1,026 records receives literal all-714-shift checks. This exhausts that larger fixed cell, while retaining two fine reflection-invariant rows and the same C7/C17 multipliers.

The dated source ledger also gives 23 C6 field-product cells beyond the retained N=119 case. Each has source group C6 x additive(F_p) x additive(F_r), with independent quadratic-residue multipliers on both field factors. Exact quotient sums and successive factor-projection energy tests leave four candidate orders: **2396, 3452, 4124 and 5036**. The same gates reject all 18 examined V4 field-product cells before binary matching. These conclusions concern those particular multiplier models; they do not exclude any Hadamard order. Prime powers 9 and 27 are represented by their actual additive finite fields, not cyclic rings.

The surviving C6 cases were searched in stages: ten cells with fine quotient reflection in every row, four with one unrestricted quotient row, and two with two unrestricted quotient rows. Every declared cell finished with zero source matches. Earlier capped attempts are retained separately from the later completed runs. Independent Fourier checks compare the native integer coordinates with literal finite-field correlations, including cases with dependent Gauss roots.

A further extension couples quotient reflection to multiplication by a field nonsquare in the first factor, second factor, or both. All thirty common-action cases fail exact row-pool gates. Allowing different choices among ordinary reflection and those three coupled actions in each row gives ten larger union cases. Across the tested fixed coarse row occurrences, the union adds 1,181 autocorrelation signatures beyond the ordinary reflected pools; all ten cases finish without a match. These regions overlap, so their counts are not a census of inequivalent matrices.

The main performance improvement is to keep one actual row for each complete exact autocorrelation signature at a fixed coarse row. Equality is checked in every signature coordinate after hashing. This preserves existence in these independent four-row source models and reduces the largest completed two-free search from row pools of 12,328 and 198,112 to 6,080 and 98,204 signatures. It does not classify matrices or justify this replacement in constructions with extra mixed-row conditions, such as Williamson amicability or one-hot support partitions. For coupled actions the unrestricted Fourier key is used throughout, and the single-free-row reflection filter is disabled.

The [native-search records](../../certificates/scalar-lift/quotient-profile-preflight-20261128/native-search) contain the sources, exact inputs, completion flags, counters, replay driver and separate internal review. The [selection records](../../certificates/scalar-lift/quotient-profile-preflight-20261128/selection) retain the necessary-condition scans, and the [two-free-row records](../../certificates/scalar-lift/quotient-profile-preflight-20261128/lifting-two-free) retain the larger 2876 pilot. These runs improve coverage and show which compact models are exhausted; they have produced no additional matrix. Longer repetitions inside the completed cells would repeat the same candidates. Weaker multiplier groups and other source groups require their own quotient and cost preflight.

The standalone quotient generator, independent replay and H1388 control have been offered back in [PR 1175](https://github.com/1337isnot1337/solved-conjectures/pull/1175), targeting the external repository's research branch. The contribution leads with our completed existence results and credits the reductions adapted from that campaign. Its internal checks are disclosed as such; no hosted verification or external refereeing is claimed.

For a fresh replay of a wider native case and its independent diagnostics, use a Python environment containing NumPy (the repository environment is shown here):

```sh
QUOTIENT_NATIVE=certificates/scalar-lift/quotient-profile-preflight-20261128/native-search
sh "$QUOTIENT_NATIVE/replay-native.sh" search_union.cpp 11 19 UUUU \
  "$QUOTIENT_NATIVE/union-H5036-c5/input.txt" /tmp/q6-union-fresh 30 5000000
.venv/bin/python -B "$QUOTIENT_NATIVE/fourier-review/portable/replay.py" \
  --workdir /tmp/q6-fourier-fresh
.venv/bin/python -B "$QUOTIENT_NATIVE/check_union_controls.py" \
  --output /tmp/q6-union-controls-fresh.json
```

The native output must say `cell_exhausted:true`; a budget stop requires a larger budget. The [two-free replay instructions](../../certificates/scalar-lift/quotient-profile-preflight-20261128/selection/portable/README.md) rebuild the larger 2876 cell without any historical temporary directory. Source data and saved receipts are preserved; replay outputs go into the fresh paths supplied above.

## Border and attribution gate

The primary construction account already states a computer-assisted borderability result for quotient orders 4, 6 and 8 in Proposition 8. It permits a common translation for index six and suitable block adjustments at index eight. Section 6.4 says its supplementary frame catalogues were not publicly deposited. This tool does not reprove that border theorem or claim priority for quotient compression, variance bounds or the original constructions. A profile is labelled border-verified here only after its actual finite corner and cross-term certificate is checked; the H1388 control has such a certificate, while this work has not supplied one for the newly admitted 2876 profile.

The generalization is supplied as search infrastructure for unresolved construction targets. It also illustrates why the quaternionic composition obstructions in the trove cannot simply be used as global scalar-descent exclusions: they concern their declared product rules, while our admitted palettes and exact endpoint tests retain their own scope.

The [new certificate directory](../../certificates/scalar-lift/quotient-profile-preflight-20261128) preserves outputs, source-matched internal mathematical review and independent replay separately from earlier frozen records. No manuscript result count changes.

The [continuous quotient-guided campaign](CONTINUOUS_QUOTIENT_CAMPAIGN.md) now runs the broader all-free-fibre models with fresh seeds, durable witness verification and automatic retirement of proved empty row populations.
