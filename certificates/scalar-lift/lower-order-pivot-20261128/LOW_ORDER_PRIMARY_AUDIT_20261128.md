# Low-order primary-source and symmetry-gate audit

Checked 28 November 2026 UTC. This is a source-status and feasibility audit,
not a new Hadamard construction or nonexistence theorem for an order.
No live campaign was stopped or modified.

## Primary status records

The November-3 version of Egan–Kotsireas–London–Ó Catháin,
[Recent progress in the construction of Hadamard matrices](https://arxiv.org/html/2610.27175v2#S4.T5),
Table5, lists2396 as the smallest unresolved order. Its rows include
2676=12*223,4460=20*223,5892=12*491,4676=28*167,6668=4*1667,
7876=44*179,8684=52*167,9260=20*463 and9308=52*179. They remain
listed in the current author-maintained
[frontier](https://raw.githubusercontent.com/vatskishan03/Hadamard/main/FRONTIER.md),
which also includes11596. However a subsequent direct HTTPS retrieval of
Explorer version63 gives a decisive newer positive at9260, described below.
The remaining named orders remain in that live inventory;11596 lies outside
its range.

## Critical live correction:9260 and4792 are now known

The live [Explorer version63 index](https://www.math74.com/Hadamard/) and
[unknown-order table](https://www.math74.com/Hadamard/unknown.html) agree on
79 implementation gaps, rather than the pinned version61's81. The removed
orders are4792 and9260. The [9001–10000 table](https://www.math74.com/Hadamard/09/)
constructs9260 as `G(TM(463),W(5))` and supplies a literal
[9260-by-9260 PNG matrix](https://www.math74.com/Hadamard/09/Hadamard_9260.png).
Its image SHA256 is7dbbafda50757c0bb8d6afe8201987f809b1bc082e9ee7c4b4b67de1d1c60fdc.
The [notation page](https://www.math74.com/Hadamard/notation) explicitly says
TM denotes a periodic T-matrix, not a full Hadamard matrix or merely a support.
Once its literal T463 ingredient is extracted/replayed, all classical
Cooper–Wallis products4*463*w are already implied by this public ingredient
and the known theorem. Newly generating them in our project does NOT make
them new global orders.

The primary release [A Hadamard matrix of order4792](https://charlesponeill.com/maths-releases/hadamard-4792/),
Charles O'Neill, Max Kirkby and Astra, dated25November2026, supplies a
Spence/width4 bordered construction over C7 x C19 x F9 of size1197, with
multiplier group36. Programs/data are in the author's
[repository](https://github.com/charlieoneill11/maths-releases/tree/main/hadamard-4792).
It does not give T599 or H2396 by halving.

Primary retrieval bytes, final redirected URLs, HTTP headers, timestamps,
hashes and the exact old81/new79 comparison are retained in
`/tmp/math74-v63-primary-audit.json`. The original historical version61
snapshot should remain unchanged; a new dated inventory should carry this
update.

The older records are not exhaustive current novelty authorities. The same author
frontier still lists5164, which the project's newer Explorer-v61 check has
removed, and7572, which this project has constructed. A witness at a target
still needs its own dated positive-theorem and literature audit before a
new-order claim. The browsing tool failed to retrieve math74.com, but the direct HTTPS
fallback succeeded. The fresh79-order list is independently present in the
index JavaScript and the unknown-order table.

3004 and5692 also remain source-listed targets in both the survey and author
frontier. Their earlier queue withdrawal in this project should not be
reinterpreted as a positive known-construction exclusion.

## Broader construction source, with archive identity made explicit

The independent survey's [Theorem7](https://arxiv.org/html/2610.27175v2#S3.Thmtheorem7)
gives a bordered Goethals–Seidel construction over an abelian core G with
subgroup N of even index q, border b=4(q-1), and final order n=4|G|+b.
It separately requires exact core correlations and compatible sign border
frames. These conditions do not follow from orbit counts or row sums.

A new primary preprint,
[Hadamard matrices of orders668,...,1964](https://hexagonmath.org/pdf/2611.00637v1),
author Claude, dated November2026 and explicitly not peer reviewed, prints
core and border data, its Theorem5 and finite frame controls for q=4,6,8.
The identifier is a HEXAGON identifier. It must not be cited as
arXiv:2611.00637, which is a different paper. The construction algebra can
be checked directly; printed data should receive independent exact replay
before being used as positive controls. The survey already independently
recovers this construction from the public matrices.

For2396=4*599, q divides600 and the q4,6,8 cores have orders596,594,592.
This supplies genuinely different composite/noncyclic symmetry models from
our prime-length one-hot T-input charts. Several seemingly very small
models, however, fail exact quotient conditions below.

## Exact necessary identities for the bordered models

Let k=|N| and q=[G:N], so n=4qk+4(q-1). For four literal sign blocks a_f,
write their sums on each N-coset as beta_f(c), c in Q=G/N. Their Fourier
powers must satisfy

- sum_f |hat beta_f(1)|^2=n;
- sum_f |hat beta_f(theta)|^2=b=4(q-1) for every nontrivial theta of Q.

For Q=F2^3 at2396, each beta entry is even. Thus each nontrivial Fourier
coefficient is even with absolute value at most4, and each block's total
row is even with absolute value at most48. Fourier inversion gives
|beta_f(c)| <= (48+7*4)/8 =9.5; hence |beta_f(c)| <=8.
These are cheap exact gates before any fine-character or full-correlation
enumeration. None alone proves a positive core.

### The20-orbit2396 chart is empty

Take G=F2^4 x C37, N=fixed F2 line x C37, Q=F2^3. Let C7 be Singer
multiplication on the complementary F2^3, fixing N pointwise, and let C9
act on C37. The direct-product action has20 orbits per block, of weights
1x2,7x2,9x8,63x8. It initially appears much cheaper than current searches.

Each C37-fibre sum is congruent to +1 or -1 modulo18. Since the quotient
Singer cycle makes all seven nonzero coset sums equal, put these sums u
and the zero-coset sum v. Then h=v-u and S=v+7u=h+8u. Quotient power28
forces |h|<=4. The row bound |S|<=48 forces even |u|<=6. But u is the sum
of two fibre sums, so u=0,+2,-2 modulo18; within that bound only0,+2,-2
are possible. Consequently |S|<=20 and four row squares total at most1600,
less than2396. Thus the specified20-orbit chart is exactly empty.

An independent compression enumeration is retained in
`/tmp/h2396-q8-coarse.py` and `/tmp/h2396-q8-coarse.json`. It also checks
all row types allowed by the quotient spectrum before testing the fibre
lattice. This is a restricted-model exclusion, not H2396 nonexistence.

### Additional compact diagonal charts are empty

Keep G,N,Q above. Let A have order3 on the quotient F2^3, with one fixed
line and two3-cycles on its nonzero points, and fix the extra N-line.
Combine it diagonally with scalar multiplication on C37 of order36.
There are24 orbits per block. The C37-fibre sums at A-fixed positions are
in {+/-35,+/-37}; at the3-cycle positions they are in
{+/-11,+/-13,+/-35,+/-37}. Every quotient coset has two such fibres.
Their sums of absolute value at most8 can only be0,+2,-2. All eight coset
sums therefore have absolute value at most2, so each block's row is at
most16 and four row squares at most1024<2396. This24-orbit chart is empty.

For scalar order18 there are40 orbits. Fixed-position fibres add+/-1 to
the preceding set;3-cycle fibres also add+/-1,+/-23,+/-25. Their pair sums
within[-8,8] remain only0,+2,-2, giving the same contradiction. These
proofs concern these specific actions. They do not rule out arbitrary
entangled automorphisms, block permutations, borders or sources.

### Why independent quotient transitivity is generally dangerous

Suppose G=Q x N and a pure automorphism subgroup fixes N pointwise while
acting transitively on Q minus zero. For each n in N, each sign block is
constant on Q minus zero. At any nontrivial quotient character theta,
its partial transform is g_f(n)=a_f(0,n)-a_f(nonzero,n), in {0,+2,-2}.
Parseval and the required bordered spectrum give the exact identity

    sum_(f,n) |g_f(n)|^2 = 4qk-4,

while the sign alphabet gives an upper bound16k. Thus every such model
with q>=8 is impossible. This is stronger than the C9 lattice calculation:
weakening the N multiplier does not rescue a pure quotient Singer cycle.

For q4, equality requires exactly one of the4k differences to vanish.
At the trivial N-character, quotient power12 means three of the four
sums of g_f are +/-2 and the fourth is zero. In the three nonexceptional
blocks the total row is the negative of that sum, so absolute value<=2;
the exceptional block has absolute row<=6. This contradicts n=16k+12
for odd k>=3. For even k, the three nonexceptional difference sums are
multiples of4 and must vanish, making quotient power12 impossible. Hence
q4 also excludes every k>1 in this specific pure-transitivity model.
The k1/H28 positive example is consistent with the calculation.

At order2396, a block-permutation symmetry containing a3-cycle would make
core row sums satisfy S^2+3T^2=4*599. Core rows are even, so dividing by4
requires u^2+3v^2=599, impossible modulo3. A transitive4-cycle similarly
forces all four row magnitudes equal and cannot meet this norm. Therefore
those block symmetries cannot fix the2396 models just excluded.

## Practical conclusion

Strong symmetry remains useful, but the quotient Fourier and fibre lattices
must be solved before declaring a small orbit count promising. The bounded
checks above identify compact dead models cheaply; they supply no positive
new lower-order source. A broader model should retain exact group/action,
quotient, all target powers, border-frame obligations and a positive control.
The W463/T5 route to9260 is a different symmetric Williamson source model
and is not excluded by these bordered-core proofs. Its original new-order
rationale is superseded by the live positive9260 construction, so any such
search should be a separately justified source/control search.
