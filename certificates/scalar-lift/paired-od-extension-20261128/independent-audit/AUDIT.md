# Independent paired-order extension audit

28 November 2026 UTC. All three independently replayed compact constructions are valid. Of the original 13 candidate orders, **three have positive older constructions and must be labelled known**:

| Order | Paley q | Older Turyn WT width | Turyn prime |
|---:|---:|---:|---:|
| 54968 | 6871 | 3435 | 6869 |
| 88568 | 11071 | 5535 | 11069 |
| 91928 | 11491 | 5745 | 11489 |

Every listed q and Turyn parameter is prime. The classical [Seberry–Yamada row of Egan et al., Table 4](https://arxiv.org/html/2610.27175v2#S4.T4) gives H(8q) from WT((q−1)/2); Turyn supplies these widths because q−2 is prime congruent to 1 modulo 4. This q−2 branch differs from the 2q−3 quaternary Paley gate. Their new compact representatives remain valid known-order controls.

The ten surviving author-knowledge candidates are **26168,44728,55288,66328,75128,80728,82168,86168,91288,91768**. No prior construction was supplied by the checked gates. Combined with the separate dated Hexagon audit, this supports the user's wording **new to the best of the author's knowledge**, not a global priority guarantee.

## Independent checks

For all 13 original candidates, exact primality and dimension equations were checked. The audit independently tested Paley/doubling, both q−2 and 2q−3 routes, the full sufficient complex-Golay family, binary/dihedral decompositions with parameters 7,9,15 and 19, and Kline12/52 with actual available inputs. The 12-family check required a retained WT or a classical Turyn/Spence recipe; all prime-power Spence parameters compatible with each required odd width were tested by divisors. The 52-family check required a retained equal pair or the repeated-member Turyn input. Divisibility alone was not counted as a prior construction. Generic even WT multiplication cannot supply a needed odd width.

The final odd parts are primes beyond the twelve Alpöge-release odd parts, so products of those twelve matrices cannot yield them. The conditional bordered-array theorem still requires an actual new core. The conference-power family at order 4(2n^s+1), s≥2, cannot yield half these orders because (q−1)/2=5w has 5-adic valuation one throughout this cohort.

## Exact witness replay

The lowest order 26168, highest order 91928 (a known-order control), and high surviving order 91288 passed independent replay in **17.71 CPU seconds**, below the 60-second budget. A separate finite-field implementation regenerated the exact literal WT rows. Every summed cyclic Gram coefficient, amicability coefficient, coefficient-design identity, input block-circulant Gram coefficient, and all 100 symbolic paired blocks were checked independently. Every Paley cyclic Gram coefficient and every required half-row sum was independently verified. Entry hashes match the certificates using the fixed transfer backend, whose generic algebra was independently audited in the preceding pilot.

The full input-Gram coefficient counts were 130800,456400 and459600. No large dense matrix was allocated. These checks are exact structural Gram proofs, not dense final all-row-pair replays or Lean proofs.

`audited-cohort.json` freezes all 13 audited numeric parameter rows. The mutable source preflight changed status when the positive exclusions were found; its observed hash is retained separately. `audit.py` and `audit.json` retain the replay, source hashes, exact counts and older positive recipes.
