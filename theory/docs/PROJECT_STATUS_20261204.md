# Hadamard project, 4 December 2026

## How the results accumulated

| Date | Milestone | Evidence |
|---|---|---|
| 23–25 November | The original repository preserved its earlier work. Butson Towers started as a separate construction repository. Its first revised paper reported 18 new orders and six families. | [Migration](../../search/docs/RESEARCH_HISTORY.md) · [Revision b646093](https://github.com/sashakolpakov/butson_towers/commit/b646093) |
| 26 November | The ledger contained 65 distinct orders, with 34 new to the best of the author's knowledge and 31 recovered known orders. The original 34 and nine selected families have Lean existence proofs. | [First inventory](../../certificates/scalar-lift/completed-order-inventory.json) · [Formalization](../../search/docs/FORMALIZATION.md) |
| 27–28 November | Paired designs brought the count to 80. Further Spence constructions brought it to 86, comprising 49 author-knowledge new and 37 known orders, with 17 selected families. The extensions have structural proofs and exact executable checks. | [Construction scope](../../search/docs/RESULTS_SCOPE.md) · [Tagged ledger](https://github.com/sashakolpakov/butson_towers/blob/a522fe3fcbe8d173c979661078532604c42bba9a/certificates/scalar-lift/completed-order-inventory-v3.json) |
| 29 November | The multiplicative-functions paper reused the length-631 design in two prime-power families. Ford's theorem gave a count of distinct orders arising from products in fixed-ratio intervals. | [Published paper](https://hexagonmath.org/api/v1/works/2611.01381) |
| 2–4 December | Public commits established row and column pair bounds at every sufficiently large admissible order and refined the test for detecting failed orthogonality. The quotient-profile preflight and the pair tests were both merged upstream. | [Public theory commit](https://github.com/sashakolpakov/butson_towers/commit/6c43d61) · [PR 1175](https://github.com/1337isnot1337/solved-conjectures/pull/1175) · [PR 1259](https://github.com/1337isnot1337/solved-conjectures/pull/1259) |

At the known order 885924, a rank calculation distinguishes our matrix
from the standard Paley matrix and every skew Hadamard representative.
Order 41368 is outside the 86. Pender has an earlier existence claim,
and comparison awaits recovery of the earlier matrix recipe.
[Known-order comparisons](../../search/docs/sphinx/known-orders.md) ·
[Construction ledger](../../search/docs/RESULTS_SCOPE.md)

## Where the theory stands

The construction paper has 45 pages, with ten before the appendices.
The multiplicative-functions paper has 20 pages. Hexagon's canonical
records list both as published, at versions 4 and 1 respectively.
[Construction paper](https://hexagonmath.org/api/v1/works/2611.01070) ·
[Theory paper](https://hexagonmath.org/api/v1/works/2611.01381)

Hexagon received the nine-page short-interval paper as **2612.00445v1**
on 4 December. It proves that, above every
sufficiently large \(x\), an exact Hadamard order occurs within
\(2^{C3^{\log^*x}}\). This upper bound grows more slowly than every
fixed iterated logarithm. It gives a stronger lower count for the set
of all Hadamard orders in fixed-ratio intervals. The published counting
paper also specifies the seed and product structure of its orders.
[Short-interval manuscript](../../release/hexagon_short_intervals_20261204/manuscript.pdf) ·
[Submission receipt](../../release/hexagon_short_intervals_20261204/submission-status.json) ·
[Separate comparison note](../proofs/interval_coverage.md)

At a prescribed sufficiently large multiple \(n\) of four, a different
construction gives an integer square with both Grams equal to \(nI\) and
at most \(n\,2^{C3^{\log^*n}}\) entries outside \(\{-1,1\}\). One choice
of starting matrix allows about \(n/8\) successive integral orthogonal
changes, each strictly decreasing squared distance to the nearest sign
matrix. They leave a zero-free leading square and zeros in the surrounding
rectangles. An integer row of length and squared norm \(n\) with no zero
entries consists entirely of signs. Removing all zeros at the prescribed
order remains open.
[Integer construction](../proofs/integral_near_sign_frames.md) ·
[Strict improvements](../proofs/redistributing_integral_exceptions.md)

For these starts at \(n\equiv4\bmod8\), each original block of four
padded columns meets at most sixteen rows after any dyadic orthogonal
row transformation with integral output. Current work uses changes on
both axes and studies the denominators needed for integrality. Another
construction attains at most two exceptions per line at a slightly
smaller side and the prescribed squared norm. Enlarging that square
requires changing some entries already equal to signs.
[Padding obstruction](../proofs/redistributing_integral_exceptions.md#why-row-changes-alone-leave-zeros-in-the-padding) ·
[Two exceptional entries](../proofs/two_sided_paley_panel.md#an-odd-integral-square-at-every-target-scale-with-two-marked-entries-per-row)

There is a complementary rational construction at \(n=4m\) for every
sufficiently large odd \(m\). A simultaneous change in at least
\(4(m/2880-3)\) independent directions preserves both Grams and
odd parity, and divides the least common denominator by three. The
remaining denominator still has size of order \(\sqrt m\). Establishing
another decrease from the resulting matrix is an open step.
[Proof and exact replay](../proofs/short_reflection_descent.md#changing-linearly-many-directions-at-the-same-denominator-step)

## Searches observed at 14:12 UTC on 4 December

| Campaign | Live workers | Completed bounded batches in its active ledger | Candidate observations |
|---|---:|---:|---:|
| Rotating T-source search | 2 | 1,938 | 0 |
| T919 with one nonorigin head orbit | 1 | 944 | 0 |
| Quotient-guided search at 2396, 3452, 4124 and 5036 | 2 | 121,835 | 0 |

All three supervisors had live child processes. The quotient campaign
retains 22 active profiles and seven exclusions within the specified
models. Its stopped predecessor had a separate ledger. Batches can
overlap. The negative results concern only the cases searched.
The upstream Hadamard conjecture issue remains open.
[T-source campaign](../../search/docs/CONTINUING_SOURCE_CAMPAIGN.md) ·
[Quotient campaign](../../search/docs/CONTINUOUS_QUOTIENT_CAMPAIGN.md) ·
[Issue 340](https://github.com/1337isnot1337/solved-conjectures/issues/340)

At the time of the search snapshot, public main pointed to 6c43d61.
The historical construction tag at a522fe3 preserves the 86-order
ledger. Version 0.2.0 brings the directory split, all three manuscripts
and the subsequent proofs and replays together on main.
Hexagon received the short-interval paper at 14:38 UTC. Its compiler
could not allocate a container, and a retry was staged against the same
article. [Submission and recovery record](../../release/hexagon_short_intervals_20261204/README.md)
