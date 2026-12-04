# Continuous quotient-guided source campaign

This campaign is running alongside the two older T-source campaigns. It seeks additional sources beyond the completed programme's 49 orders new to the best of the author's knowledge and 17 explicit infinite families. It does not change those result counts.

## What is being searched

Two native workers rotate through projection-feasible four-row models on C6 x additive(F_p) x additive(F_r). Each row is fixed by the independent quadratic-residue multipliers on the two field factors. All six quotient fibres are independent in every row. This is a larger model than the previously completed reflected, partially released and coupled-reflection cases.

Complete weighted quotient catalogues give 46 coarse profiles across 24 factor cells in the dated source ledger. Two exact factor-projection energy tests retain 29 profiles: 13 at candidate order 2396, nine at 3452, one at 4124 and six at 5036. Nineteen have nonvertex coarse rows. The field orders used in this campaign are 9, 11, 13 and 19; the order-nine factor is the actual additive group of F9.

Each batch uses a fresh recorded seed. A sparse Fisher–Yates traversal samples distinct raw indices within each row and batch, then decodes them into coarse-compatible sign words. Exact spectral bounds reject rows early. Full-key equality removes repeated individual autocorrelations while retaining an actual sign row. A bounded pair join compares all Fourier coordinates after hashing. If eligible stored pairs exceed the memory cap, a reservoir samples them; this remains a sampled search.

Across batches, samples can overlap. A negative batch never proves absence of a source in the full model. A different conclusion is permitted when every member of a finite raw row population has been checked and none passes a necessary spectral bound. The supervisor records that evidence and retires profiles containing that coarse row up to row translation and negation. The first such exclusion closes seven 2396 profiles sharing the constant coarse row (-3,-3,-3,-3,-3,-3), leaving 22 active profiles. It excludes those prescribed models, not the Hadamard order.

## Why the 2876 chart is omitted

An independent arithmetic replay now excludes all four compressed profiles for the independent QR7 x QR17 model, even when all quotient fibres are free. After compression over F17, the required squared energy is 2536. For three profiles the minimum is 616, but the possible positive increments 1344, 1536 and 1728 cannot supply the missing 1920. For the fourth profile the minimum is 1288 and the missing 1248 is smaller than every positive increment. The complete quotient catalogue and independent direct dynamic programme cover the stated model. This does not exclude other multiplier actions or H2876 itself.

The [short proof](../../certificates/scalar-lift/quotient-continuous-campaign-20261129/N119-projection-obstruction.md) and two independent exact replays are retained with the new campaign records. Repeating the earlier QR7 x QR17 binary searches would add no coverage.

## Operation

The live directory is `.local/source-campaigns/quotient-guided-20261129-v2`. Its frozen code, executable, coarse inputs and plan have recorded hashes. A SQLite ledger assigns seeds and records job and verification states. The supervisor restarts batches, rotates profiles, deduplicates queued witnesses and recovers candidates written before an interruption. It continues after discoveries.

Each worker has a maximum batch budget of 300 seconds, a target of 6,000 distinct retained row signatures, a maximum of 1,000,000 raw draws per row and a cap of 2,000,000 stored pairs. Pool logging is disabled in production to keep the continuous record small. Every actual match retains its complete packed rows; seeds, draw counts, fingerprints, completion flags and progress remain recorded for every batch.

Exact-key matches enter a durable queue. A separate Python verifier undoes the join permutation and checks the declared coarse sums and every literal source correlation using finite-field arithmetic. Verified cores remain explicitly marked as requiring a border. A complete border certificate and a dated primary-source priority check are required before adding a matrix or order to the completed ledger or manuscript. Sampling and internal review do not add Lean results.

From the repository root:

```sh
QUOTIENT_CAMPAIGN=.local/source-campaigns/quotient-guided-20261129-v2
.venv/bin/python -B -m search.code.quotient_campaign status --output "$QUOTIENT_CAMPAIGN"
```

To request a stop and later resume the same ledger:

```sh
.venv/bin/python -B -m search.code.quotient_campaign stop --output "$QUOTIENT_CAMPAIGN"
.venv/bin/python -B -m search.code.quotient_campaign start --output "$QUOTIENT_CAMPAIGN"
```

Wait until the recorded phase is `stopped` before resuming. The start command validates frozen hashes, rejects a duplicate running supervisor and clears the stop marker only on an idle campaign. A restart uses new segment seeds; it does not claim to resume a partially consumed random stream.

For a separate replay, use a fresh directory:

```sh
.venv/bin/python -B -m search.code.quotient_campaign init \
  --output /tmp/quotient-campaign-replay \
  --bundle search/code/quotient_campaign_native \
  --manifest certificates/scalar-lift/quotient-continuous-campaign-20261129/manifest.json \
  --workers 1 --seconds 3 --pool-cap 100 --draw-cap 100000 --pair-cap 10000
.venv/bin/python -B -m search.code.quotient_campaign serve \
  --output /tmp/quotient-campaign-replay --max-jobs 3
```

The worker needs a C++17 compiler with `unsigned __int128`; literal verification uses NumPy. The [new records](../../certificates/scalar-lift/quotient-continuous-campaign-20261129) retain independent sampler and literal-correlation controls, the separate supervisor lifecycle tests and the actual bounded three-job launch control. The [earlier quotient assessment](QUOTIENT_PROFILE_PREFLIGHT.md) retains the completed 56 restricted cases and the reusable compressed-profile tool offered upstream in [PR 1175](https://github.com/1337isnot1337/solved-conjectures/pull/1175), now ready for review.

The v1 calibration run is preserved separately. Same-seed benchmarks with pool targets 2,000 and 6,000 gave 10.99 and 11.22 times more sampled quartet coverage proxy per CPU second at orders 2396 and 3452. Here the proxy is the product of the checked A/B pair count and the retained C/D pair count; it does not estimate a success probability or count matrices. Both larger benchmark joins completed below the stored-pair cap. Version v2 uses the 6,000 target, imports the exact empty-row exclusion, and has a disjoint seed range. Version v1 was stopped only after the two v2 workers became active.
