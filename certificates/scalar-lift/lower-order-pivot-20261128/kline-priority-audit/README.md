# Audit of the 34 announced orders against recent Kline constructions

**Result: no overlap was found, and these sources do not justify relabelling any of the 34 orders.** This is a bounded update against five named primary repositories, not a new comprehensive priority certificate. No production record, frozen certificate, manuscript or Lean proof was modified.

The exact integer comparison uses the 34 orders in the current completed-order inventory. `34-order-overlap-audit.json` records every target, its construction parameters, the empty finite intersection, source-inventory hash, and provenance. `primary-fetch-manifest.json` records 37 public primary downloads and their hashes. Immutable release papers were also downloaded; compared with current papers, only date/DOI presentation changed, and the 15896 paper is identical.

## Explicit orders and dates

| Primary release | UTC publication of GitHub v0.1.0 | Explicit finite outputs checked | Intersection |
|---|---|---|---|
| [Orders above 10000](https://github.com/jeff-kline/new-hadamard-orders-above-10000/releases/tag/v0.1.0) | 24 Nov 2026, 22:52:12 | 159052, 824332, 22425772, 25072, 46192, 47968 | Empty |
| [7516, 14556, 16012](https://github.com/jeff-kline/hadamard-orders-7516-14556-16012/releases/tag/v0.1.0) | 26 Nov 2026, 04:42:51 | 7516, 14556, 16012, 30068, 58228, 64012, 80092 | Empty |
| [4792](https://github.com/jeff-kline/hadamard-order-4792/releases/tag/v0.1.0) | 27 Nov 2026, 17:25:20 | 4792 | Empty |
| [15896 family](https://github.com/jeff-kline/hadamard-order-15896/releases/tag/v0.1.0) | 28 Nov 2026, 01:16:02 | 15896, 18008, 18296, 23096 | Empty |
| [Underlying 5164/8332 transfer](https://github.com/jeff-kline/hadamard-orders-5164-and-8332/releases/tag/v0.1.0) | 25 Nov 2026, 01:42:31 | 5164, 8332 | Empty |

Release times come from fresh public GitHub release metadata. Commit author dates are retained separately and are not treated as proof of when material became public.

## Family gates

Every one of our 34 orders is congruent to 4 modulo 8.

- The paired final families have orders 8(26w+1) and 8(6w+1). Neither can equal any target. Ordinary products or doublings of those outputs cannot remove their factor 8. The paired intermediate orders 52w and 12w were checked separately: producing their ordinary Hadamard matrices from the required Williamson-type inputs is classical Cooper–Wallis. The new pairing property adds no ordinary existence at those intermediate orders. None of the required intermediate input orders lies in the Turyn/Spence source families examined here.
- The dihedral Golay outputs 16k(m+n), including the unclaimed larger-fill extensions, cannot equal a target.
- The conference-power formula is 4(2n^r+1), with n odd and 2n^r−1 prime. For every arithmetically eligible target, (N/4−1)/2 is **not a proper power**, so no r≥2 instance can reach it, regardless of which conference source is used. At r=1, the prime condition leaves only 184252 and 275116. These would require actual quaternary conference matrices of orders 23032 and 34390; the paper supplies neither input. This is not a nonexistence assertion about those inputs.
- The 7516 conference-core formula 64n+28 can hit only 42908 and 244828 among the 34. Its required transfer primes are respectively 10725=3·5²·11·13 and 61205=5·12241, so both fail before any source question arises.
- The more general real-weighing transfer requires q=N/4−2 prime and q≡1 modulo 4. Again only 184252 and 275116 survive. It would need W(46064,46062) or W(68780,68778), respectively. Neither is an input supplied by these repositories. The two published binary-Golay subfamilies would require lengths 11515 or 11513, and 17194 or 17192; their recorded factorizations exclude the classical lengths 2^a10^b26^c. No positive prior construction follows from that gate alone.

The primary theorem statements and hypotheses were inspected in the immutable paper sources. Arithmetic exclusions do not require accepting an external theorem as independently proved. This audit does not independently certify every external general proof or claim.

## Our announcement chronology

The original cached public Hexagon response records version 1, 18 explicit orders, and article publication at **26 November 2026, 00:45:10.780 UTC**. It preserves the original claim scope. The additional 16 orders entered the local repository on 26 November at 21:22:06 UTC; a local commit is not a public-announcement timestamp.

The fresh [public article API](https://hexagonmath.org/api/v1/works/2611.01070) now exposes the 34-order/nine-family abstract with status published. It reports internal versionId v3, public versionNumber 2, and versionCreatedAt 27 November 00:49:08. It retains the original article-level publication time. Current version-specific requests reuse the latest abstract, so the current v1 abstract cannot establish that all 34 were announced on 26 November. The API also maps a v2 request to internal v3 and returns404 for a v3 request; raw responses are preserved in `hexagon-version-date-audit.json` and the corresponding public JSON snapshots. No exact later public-release time was inferred from those inconsistent identifiers.

There is no conflicting finite order or verified applicable new source here, so the chronology does not require a priority correction. Existing existence proofs and their Lean status are separate from this bounded literature audit.
