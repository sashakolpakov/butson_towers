This worker samples broader C6-times-finite-fields sign-source models with at least three independent Q rows. It uses the unchanged exact Fourier Model from the included audited_search_full.cpp. It does not repeat the earlier completed reflected and two-free models as separate queue entries.

Compile and run one bounded batch:

```sh
c++ -O3 -std=c++17 continuous.cpp -o continuous
HADAMARD_SAMPLE_POOL_LOG=0 ./continuous \
  9 11 FFFF smoke-input.txt /tmp/q6-new-batch \
  918273645 300 2000 1000000 2000000
```

The positional arguments are P, R, four row modes, coarse input, output directory, unsigned 64-bit seed, seconds, retained PAF keys per row, maximum draws per row, and maximum stored pairs. An optional final argument sets hash bits; production uses the default 64. Use 1 only for diagnostic forced collisions. F leaves six Q fibres independent; R imposes reflection. At least three modes must be F. P and R denote odd prime-power finite fields, including their actual additive groups for prime powers.

Each coarse input has four rows of six integers. The native worker checks their exact cyclic autocorrelation identity before searching. It samples uniformly among as-yet-unsampled raw indices within each row and batch using online sparse Fisher-Yates and unbiased integer bounded random draws. Mixed-radix decoding gives coarse-compatible nine-orbit masks directly. Different seeds change the sampled blocks; separate batches may overlap. Exact PSD gates precede full-key PAF dedup. A retained row is always a literal sign word.

Generation uses up to 60% of the time budget. Row generation proceeds in round-robin chunks. Compact CD pairs are sampled by Algorithm R if their eligible count exceeds the stored-pair cap. That reservoir is uniform among the scanned eligible pairs. The remaining AB join uses full key equality after hashing. The default two-million-pair cap uses about 56 MiB for pair records and the lookup index, plus row sampling memory. The recommended one-million-draw cap keeps sampler maps bounded; the worker rejects larger than two million draws and larger than four million stored pairs.

`progress.json` is replaced atomically at least every approximately five seconds while working, and at stage changes. The same JSON appears on stdout. It contains the current join permutation. `result.json` records populations, sampled counts, accepted row counts, distinct PAF key counts, raw-index fingerprints, pair coverage and stop reason. Whole-model completeness remains false. The separate `empty_complete_row_excludes_model` flag is true only when a row's entire finite raw population was sampled and its accepted pool is empty. This excludes that specified source model, not a Hadamard order.

`matches.jsonl` is flushed immediately for every exact match. Each candidate stores the seed, four literal packed words, source modes and join permutation. Independent literal correlation replay and border completion are still required. The worker makes no matrix claim.

For production, `HADAMARD_SAMPLE_POOL_LOG=0` disables the potentially large diagnostic `sampled-pools.jsonl`. This leaves candidate witnesses, counters, seeds and fingerprints intact. Without this setting, the file contains the whole retained pool, including each word's raw index and full PAF key, to permit diagnostic replay.

Seed replay is exact when deterministic draw or retained-key limits stop generation before the time budget. A time-limited run may stop at a different draw count on another machine; its recorded per-row counts and fingerprints describe the actual sampled prefixes. The fingerprint is a deterministic 64-bit diagnostic, not a cryptographic certificate.

Matcher controls use a planted sum of actual accepted rows as a synthetic target, with a deliberately relaxed scalar partial-sum bound. They are not Hadamard sources. Build and replay them with:

```sh
c++ -O3 -std=c++17 diagnostic.cpp -o diagnostic
./diagnostic /tmp/q6-synthetic-matcher-control
```

The 1-bit diagnostic forces false hash hits and checks the full-key comparison. Both 1-bit and 64-bit positive cases must recover exactly the planted witness; unreachable negative targets must yield no matches. The saved control receipt and exact-seed pool comparisons are recorded in controls.json.
