# Additional source families: primary-literature and arithmetic audit

Checked 28 November 2026 UTC. This is a scoped priority check supporting
“new to the best of the author's knowledge,” not a proof that no earlier
construction exists. No production repository was edited by this audit.

## Eight additional explicit infinite families

For every integer r >= 0:

| q | Hadamard order |
|---:|---:|
| 25 | 32812 · 25^r |
| 73 | 93388 · 73^r |
| 157 | 199396 · 157^r |
| 181 | 229684 · 181^r |
| 193 | 244828 · 193^r |
| 233 | 295308 · 233^r |
| 10301 | 13001124 · 10301^r |
| 30757 | 38816596 · 30757^r |

All satisfy the single formula 1262(q+1)q^r, using the retained T631 input.
These are eight explicit specializations of one uniform source theorem;
the umbrella theorem is not an extra counted family. The construction
steps Turyn–Spence and Cooper–Wallis are classical. The author's novelty
qualifier concerns the resulting explicit existence families, not a claim
to have invented those construction theorems or to settle a new order at
every r.

The exact valuation calculation in audit.py proves that each added family
has at most one intersection with each of the existing nine families,
and each pair of added families has at most one intersection. Thus each
adds infinitely many orders outside the previous finite collection of
family formulas; none is merely a reindexing, subfamily or H2 descendant.
Some r=0 members coincide with old family members, as explicitly recorded
in audit.json.

## Primary theorem conditions

1. Spence, *An infinite family of Williamson matrices* (1977),
   [Theorem 4 and Corollary 5, printed page 254](https://doi.org/10.1017/S1446788700020255),
   covers every prime power q congruent to 1 modulo 4 and every r >= 0.
   The Williamson component order is q^r(q+1)/2. The finite matrix
   recurrence does not require a new prime test at each r.
2. Seberry and Balonin, *Two infinite families of symmetric Hadamard
   matrices* (2017),
   [Theorem 2 and Lemma 1, printed page 352](https://ajc.maths.uq.edu.au/pdf/69/ajc_v69_p349.pdf),
   supplies the primary restatement of the Turyn source, including
   composite prime powers such as q=25. Its symmetric commuting source
   can be ordered as S,S,R+I,R-I with R²+S²=qI, giving the strong identities
   (D-E)²+(F-G)²=4I and (D+E)²+(F+G)²=4qI immediately.
3. Cooper and Wallis, *A construction for Hadamard arrays* (1972),
   [Theorem 3 and Corollary 4, printed page 274](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/8842ACA441F6CBF1272F7D4B58E84D11/S0004972700045019a.pdf/construction_for_hadamard_arrays.pdf),
   takes T(t) and WT(w) to H(4tw). With t=631 this gives the formula above.
   In particular the same original source supplies a published T13 input
   for the recovered known order 41572804.

The general symmetric conference recurrence in Spence's Theorem 9 needs
an actual compatible initial sign-block Hadamard matrix with a conference
matrix of order n+1. A generic paired H(8m) does not meet this hypothesis
just because it exists. No additional conference-family claim is made.

## First expanded finite members

| q | r=1 order | Result of the dated prior check |
|---:|---:|---|
| 25 | 820300 | Known: Paley II, prime 410149 |
| 73 | 6817324 | Known: Paley II, prime 3408661 |
| 157 | 31305172 | No prior construction located in the stated checks |
| 181 | 41572804 | Known: T13 × WT799477, Turyn prime 1598953 |
| 193 | 47251804 | No prior construction located in the stated checks |
| 233 | 68806764 | No prior construction located in the stated checks |

The two much larger first expanded orders for q=10301 and q=30757 were
not admitted as separately materialized finite outputs by this audit.
The all-r theorem still covers them.

The positive gate inventory is recorded precisely in audit.json. It
includes direct Paley I/II; independently prior T inputs times literal
WT sources, all Turyn–Spence WT widths, Paley sixteen-block sources and
explicit commuting Miyamoto blocks; direct Spence/Mathon/Seberry–Whiteman
parameter tests; and Yamada's necessary prime-power parameter. Own new
T127, T271, T547 and T631 were removed from the prior T inventory to avoid
circular claims. All targets are 4 modulo 8, which precludes direct
nontrivial real Kronecker products, Agaian outputs, and final paired
outputs of order 8m.

## Current primary source check and its limits

All 13 retained Hexagon matrix-related primary source archives captured
at 2026-11-28T02:21:02Z were hash verified and scanned for ordinary,
comma-grouped, brace-grouped and TeX thin-space versions of the six finite
orders above. No hits occurred. The full list and hashes are in audit.json.
This includes the author's own nine-family publication, which is not
independent prior art. Its family formulas were separately compared by
the exact valuation proof.

[The primary Alpöge-related source](https://hexagonmath.org/2611.00637v1)
announces the twelve formerly open orders below 2000 and describes
subsequent finite examples; none is an order in the table. Its general
border theorem requires actual correlation and frame inputs. No such
inputs for the six targets were located. A general construction theorem
with missing inputs was not treated as an earlier completed construction.

A fresh read-only Hexagon API attempt during this audit returned HTTP403.
No fresh full-index coverage is claimed. Current exact-number web
searches produced no relevant target claim; these negative searches are
supplementary, not a completeness argument.

## Why the paired-input papers do not by themselves add an unconditional output family

Kline's primary [order-15896 paper](https://github.com/jeff-kline/hadamard-order-15896/blob/v0.1.0/paper/main.tex)
gives infinitely many paired inputs of order 12w from odd WT(w). Its
Theorem 1 still requires an independent conference matrix of order 6w+2
for the final H(8(6w+1)). The prime-power conditions on q and 6w+1 are
explicitly checked separately. The primary
[order-4792 paper](https://github.com/jeff-kline/hadamard-order-4792/blob/v0.1.0/paper/main.tex)
likewise needs a conference of order m+1; its OD52 paired criterion also
requires equal WT members after the allowed operations. Equal members
in the Turyn starter are not automatically preserved by the Spence
recurrence. Finite successful prime pairs establish finite outputs and
do not establish infinitude of such pairs.

Replay:

```
cd /Users/sasha/butson_towers
.venv/bin/python certificates/scalar-lift/extended-spence-families-20261128/primary-audit/audit.py
```

The portable replay extracts the retained public-source archive to a temporary directory and writes a newly dated report under `/tmp/butson-family-primary-replay/`. It preserves the retained audit output. Override this output directory with `BUTSON_FAMILY_PRIMARY_OUT`.
