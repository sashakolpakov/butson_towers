# Low-order primary audit and independently replayed controls

Primary retrieval: **2026-11-28 01:27:36 UTC**, corresponding to 27 November in Toronto.

## Target status

**2876:** The fresh primary [Explorer section 02](https://www.math74.com/Hadamard/02/) explicitly says “no construction known”, and its [current unknown-order page](https://www.math74.com/Hadamard/unknown) lists 2876 independently. This agrees with [Egan et al., Table 5, v2 dated 3 November 2026](https://arxiv.org/html/2610.27175v2#S4.T5), whose 4p row includes 719. The current [Kumar author frontier](https://raw.githubusercontent.com/vatskishan03/Hadamard/main/FRONTIER.md) still leaves 719 at least exponent 4. Zaitsev’s [quaternary table](https://www.cs.uleth.ca/~zaitsevv/quaternary.html), updated 23 November 2026, explicitly lists BH(1438,4) among its publicly unknown orders, so that table supplies no realification shortcut to 2876. Exact-name primary searches found no newer construction.

**5752:** The fresh primary [Explorer section 05](https://www.math74.com/Hadamard/05/) explicitly says “no construction known”; the current unknown-order page also lists 5752. Egan et al.’s dated Table 5 includes 719 in its 8p row. Zaitsev explicitly lists BH(718,4) as publicly unknown, so his current table supplies no quaternary input for the older Miyamoto route with conference matrix 720.

Kline’s [27 November paired transfer paper](https://github.com/jeff-kline/hadamard-order-4792) gives order 8m from a conference matrix of order m+1 and a paired real Hadamard matrix of order 2(m−1). At prime m=719, Paley supplies conference order 720; pairing the known real matrix of order 1436 is the unproved ingredient for a route to 5752. His [new universal pairing release candidate](https://github.com/jeff-kline/hadamard-order-15896) supplies paired order 12w and final order 8(6w+1). It does not supply paired order 1436, which is not divisible by 12. Its documented 79 outputs below 10000 are all credited as previously known. The special paired order 52w route also cannot directly produce 1436.

These are dated target-status checks, not proofs of priority or nonexistence. Neither target has a witness here.

## Known-order controls

`rebuild_bordered_controls.py` independently replays the printed Table A2 data of the [Hexagon wide-bordered GS preprint](https://hexagonmath.org/pdf/2611.00637v1). Its Hexagon identifier is not an arXiv identifier. The printed GS sign convention matters for its specific frames.

- **1436:** All 352 core autocorrelations, both 32-coordinate quotient frames, all corner entries, and all 1,030,330 distinct row pairs pass exact checks. After row and column sign normalization, the reconstruction equals the current primary Explorer PNG. Layout: first 28 border coordinates, then four group blocks of size 352, each ordered lexicographically in C2×C2×C8×C11, with the last factor varying fastest.
- **1388:** All 342 core autocorrelations, both 24-coordinate quotient frames, corner flatness, and all 962,578 distinct row pairs pass exact checks.

The `.npy` matrices and `H*-tableA2-proof.json` files contain these controls.

The all-balanced-word q6 frame algorithm recovers a valid complete E frame for the published H1388 D frame: 80000 words after sign normalization, 0.0215 seconds. It also found an explicit frame for the proposed 2876 coarse profile 1 in 1.18 seconds after 51 permutations preserving the quotient half-turn. Its exact coset rows are:

```
1 1 1 1 1 1
1 1 1 1 1 1
1 1 1 5 1 1
7 9 9 9 9 9
```

`q6-2876-profile1-halfturn-new-frame.json` supplies D, E and the sign corner C. The separate int64 replay checks segment balance, both frame Grams 24I, E Kbeta^T D = −24C, and C C^T = 20I. This certifies a quotient frame only; it does not supply a lifted core. The alternative agent subsequently found this symmetry cell’s profile 1 D pool empty. Preserve the frame for broader future cells; no more frame search is running.

`paired_transfer.py` independently reproduces the published 1196→4792 positive control. The paired matrix of order 1196 passes all 714610 distinct row pairs and every 2×2 block-product check. The final packed matrix of order 4792 is byte-identical to the author’s release; all 11,479,236 distinct row pairs pass exact checks. If an actual pairing of H1436 is certified, this backend can construct order 5752 and check the entire final matrix.

## Retrieval evidence

`target-status-primary-fetches.json` records public URLs, UTC time, byte counts, SHA-256 digests and response headers. The current unknown-page hash remains `9cbb911afb5e0221ac2666d0664a34f5f94c3aee25b376c7b95c1689bac59d13`, matching the earlier fresh version 63 snapshot. Keep the old version 61 / 81-gap record as dated historical evidence.
