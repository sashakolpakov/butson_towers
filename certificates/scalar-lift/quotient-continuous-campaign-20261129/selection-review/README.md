# Full-Q-free source-chart selection and launch checks

The fresh campaign uses the complete weighted C6 coarse catalogue, including nonvertex-reflective rows. Every one of the six Q fibres is independent in every row; only the independent quadratic-residue actions on the two odd finite-field factors are retained. These are necessary source models, not matrix witnesses or Hadamard-order exclusions.

Run from any directory, choosing the repository and a fresh output directory:

```sh
python3 select_ffff.py --repo /path/to/butson_towers --out /path/to/selection
python3 verify_preflight.py --repo /path/to/butson_towers --manifest /path/to/selection/manifest.json --output /path/to/selection/independent-preflight-check.json
```

The manifest contains all46 weighted coarse profiles in24 factor cells. Twenty-nine pass both separate exact factor-energy tests:13 at order2396,9 at3452,1 at4124 and6 at5036. Nineteen survivors have at least one nonvertex coarse row. The raw row-domain sizes are exact counts before spectral tests. Every coarse entry's admissible nine-bit words are supplied in `word_buckets`; bit1 means sign-1. A packed row stores six nine-bit words at shifts9q. Earlier56 completed narrower model records do not exhaust these FFFF domains.

All four order2876 profiles fail projection energy even without Q reflection. `N119-projection-obstruction.md` gives the short proof. `verify_preflight.py` independently expands all512 literal C7 x C17 fibres, then uses ordinary-set addition rather than the selector's bitset DP. It also verifies every shift of the known printed H1388 core and checks all57 possible N translation origins for QR19 invariance in each row. That fixture is outside the present independent-QR model and should not be represented as a positive sampler-source control.

Check a proposed native worker and its produced row pools:

```sh
python3 check_sampler.py --source /path/to/continuous.cpp --manifest /path/to/selection/manifest.json --out /path/to/selection/sampler-check.json
python3 replay_sampled_rows.py --workdir /path/to/native-run --input /path/to/coarse-input.txt --review-dir /path/to/archived-native-verification --output /path/to/selection/independent-sampled-row-replay.json
```

The sampler check compiles the actual extracted native sampler classes and inline decoder. It compares the sampler against dense Fisher-Yates, enumerates a six-element toy exactly, checks reduced-bit rejection residues, and exhausts all46,656 words of the actual constant-3 order2396 row. Its without-replacement statement is within one row and one batch. New seeds can repeat words from earlier batches.

The sampled-row replay uses only the `Field` class from `check_fourier_keys.py` and independent literal norm/correlation helpers from `check_full_q_fourier.py` in the archived native verification directory. It replays the raw index and coarse sums of every saved row. By default, two rows per nonempty pool additionally receive a literal all-shift PAF and complete key comparison. It does not claim literal replay of every saved row's spectrum.

Launch evidence here records7,168 fully consumed native sampler populations and716,800 distinct draws, exact agreement with the dense reference, all720 toy permutations once, and2,035 reduced-bit rejection cases. The native smoke's1,500 saved rows all decoded correctly; six rows'26 coordinates matched3,564 literal group-shift checks. These are software controls, not constructed source or matrix witnesses.

The first native smoke also completely enumerated the constant-3 order2396 row:46,656 words, no spectral survivors. That same row occurs in catalogue profilesc6 throughc12, so its exact empty-pool result can be reused to skip all seven charts. This is later binary-pool evidence; the manifest's earlier projection-only flags intentionally remain unchanged. Reuse completed fixed-row pools and empty-pool exclusions across compatible profiles instead of rebuilding them indefinitely.
