# When the eligible quaternary rows fit together

Let \(P\) consist of \(N-d\ge1\) mutually orthogonal fourth-root rows of
length \(N=2m\), where \(m\) is odd. Normalize the first row to all ones.
An eligible line is a fourth-root word perpendicular to \(P\), considered
up to multiplication by a fourth root. Set its first entry to one when
listing it. A completion is an unordered set of \(d\) such lines.

At **three missing rows**, every prefix at \(N\ge6\) has exactly three
eligible lines. They are perpendicular and give the unique completion.
At **four missing rows**, the graph joining perpendicular eligible lines
is a disjoint union of four-cliques. When \(3\) and \(5\) both fail to
divide \(m\), there is at most one such clique. More generally there is
an arithmetic test, using only the prefix, that can certify mutual
compatibility before the last four rows.

## A determinant test at any deficiency

Write eligible words as columns in the kernel of \(P\), conjugating the
entries of the original row. Put \(Q=NI-P^*P\). It has rank \(d\),
diagonal entries \(d\), and satisfies \(Q^2=NQ\). Choose a set \(I\)
of \(d\) independent columns and put \(L=Q_{I,I}\). The matrix \(L\)
is positive definite, since \(Q\) is a positive semidefinite Gram matrix.
Its determinant \(D\) is a positive integer at most \(d^d\) by
Hadamard's determinant inequality. For eligible \(v,w\), interpolation
from these coordinates gives
\[
 v=Q_{:,I}L^{-1}v_I,\qquad
 \frac{v^*w}{N}=v_I^*L^{-1}w_I\in D^{-1}\mathbb Z[i].
\]
The second identity follows from \((Q^2)_{I,I}=NL\).

Both components of \(v^*w\) are even. Indeed each word has an even
number of imaginary entries, by orthogonality to the first row.
Their symmetric difference also has even size. Hence the product
has even numbers of both real and imaginary terms. It follows that
\[
                    v^*w/N\ \in\ \frac{1}{\gcd(m,D)}\mathbb Z[i].
\]
One can use the gcd with several pivot determinants at once.

If this gcd is one, every pair of distinct eligible lines is
perpendicular. A Gaussian integer of modulus at most one is zero or
a unit, and equality in Cauchy–Schwarz would identify the two lines.
Consequently all eligible lines, regardless of their masks, give one
orthogonal partial frame. Listing them gives its exact maximum height
for the prescribed prefix. If \(d\ge3\) and at least \(d-3\) lines are
found, three-row completion finishes the square. Under this gcd test,
any completed set of lines includes every eligible line.

In fact every dephased mask pool then contains at most one line. Two
eligible words on the same imaginary mask differ only by signs. Each
has exactly \(N/2\) minus signs, counting \(-1,-i\), so the number of
positions where their signs differ is even. Perpendicularity would
require the odd number \(N/2\). Thus different lines need different
masks.

The gcd test holds at every prefix of deficiency \(d\) if every prime
dividing \(m\) exceeds \(d^d\). For example it holds at \(N=2p\) for
an odd prime \(p>d^d\). This controls compatibility at these widths
whenever the required high prefix and eligible lines are available.

## Three rows have full rank at every odd Gaussian prime

Take any three mutually perpendicular fourth-root rows. The coordinate
ratios of any two take all four fourth-root values. Orthogonality
gives equal counts of each pair of opposite values. If a ratio used
only one opposite pair, multiply columns by phases and rescale the
second row to get the first two rows as \(\mathbf1,u\) with \(u\) real
and balanced. The third row would sum to zero separately on each
of the two halves of size \(m\). An odd number of fourth roots cannot
sum to zero, since they are all one modulo \(1+i\).

Reduce the three rows modulo a Gaussian prime above an odd rational
prime. The four units remain distinct in the residue field. No two
rows are proportional, by the ratio calculation. If the three rows
were dependent, a dependence would use three nonzero coefficients.
Divide the coordinate equation by the first row. The ratios \(x,y\)
of the other two rows to the first would satisfy \(y=A+Bx\) with
\(A,B\ne0\). As \(x\) runs over the four units, the four values of
\(A+Bx\) are distinct units. Their sum is zero, but summing the
right side gives \(4A\ne0\). This proves the claimed rank.

## Why the three missing lines are unique

Three-row completion provides one set of three missing rows, by
doubling to real signs and successively adjoining fourth-root pairs.
This is the existence input. [Three-row completion](quaternary_prefix_completion.md#how-to-add-a-pair)
· [Verheiden, Chapter IV](https://thesis.caltech.edu/2899/)

Let \(R\) contain those three rows. Any eligible word \(v\), now
written as a row, expands uniquely as \(v=\alpha R\) with
\(\alpha=vR^*/N\) and \(\|\alpha\|_2=1\). Its coefficients lie in
\(m^{-1}\mathbb Z[i]\) by the even-score argument. For each Gaussian
prime dividing \(m\), choose a three-column minor of \(R\) invertible
at that prime, using the rank result above. Solving on these columns
shows that none of the coefficients has this prime in its denominator.
Thus \(\alpha\in\mathbb Z[i]^3\). Its unit norm forces exactly one
nonzero coefficient, a unit. The three known lines are the entire
eligible set.

For arbitrary \(d\ge3\), each perpendicular set of \(d-3\) eligible
lines now lies in exactly one completion. In particular the number of
completions is the number of \((d-3)\)-cliques divided by \(\binom d3\).
At \(d=4\), choose any eligible vertex. Its neighbors are exactly the
three rows in its unique completion, and those three are adjacent.
This proves the four-clique decomposition, including the possibility
of an empty graph. At \(d=5\) every eligible edge lies in exactly
one completing five-clique. Distinct completions can share at most
one vertex there.

## Four missing rows when the odd part is coprime to 15

Suppose a four-row deficit has at least one eligible line. Its
four-clique gives a matrix \(R\) of four missing rows. As in the
three-row proof, any additional eligible line would require an odd
Gaussian prime dividing \(m\) at which \(R\) has deficient rank.
The following finite argument restricts that prime to one above
\(3\) or \(5\).

Take any nonzero four-column minor of \(R\), with determinant
\(\delta\). Its squared modulus is at most \(4^4\). Subtracting its
first row from each other row shows \((1+i)^3\mid\delta\), so the
odd part of its norm is at most \(32\). An odd inert prime dividing
\(\delta\) has square dividing this norm, leaving only \(3\). The
split primes to test are \(5,13,17,29\).

For \(p=13,17,29\), identify the four units with
\(U=\{1,-1,i,-i\}\subset\mathbb F_p\) using \(i=5,4,12\),
respectively. Conjugation gives the other Gaussian prime. The
three-row result shows that a dependence must involve all four
coefficients. Normalize the first coefficient to one. Multiplying
each other row by a unit makes its coefficient the least positive
representative of its coset modulo \(U\). For the resulting triple
\((a,b,c)\), enumerate the at most 64 possible column patterns
\((1,x,y,z)\), \(x,y,z\in U\), satisfying \(1+ax+by+cz=0\).
Every pair of positions within this four-tuple must realize all four
ratios across the admitted patterns, by the ratio lemma.

| \(p\) | Representatives of \(\mathbb F_p^*/U\) | Triples passing the six ratio tests |
|---:|---|---|
| 13 | \(1,2,4\) | \((1,1,1)\) |
| 17 | \(1,2,3,6\) | \((1,1,1)\) |
| 29 | \(1,2,3,4,6,8,11\) | \((1,1,1)\) |

For this last triple the four rephased entries at each coordinate
have a sum divisible by the Gaussian prime. The sum has even norm
at most 16, which is divisible by none of these primes unless it is
zero. The four rephased rows would then sum to zero over the complex
numbers, contradicting orthogonality. This excludes all three primes
and proves uniqueness when \(\gcd(m,15)=1\). At five missing rows
in these same widths, removing any nonisolated eligible vertex
leaves the unique four rows in its completion. Hence the eligible
graph is a union of disjoint five-cliques and isolated vertices.

The minor bound also gives an earlier test at higher deficiencies when a
completion is known. With \(d\) completing rows, each nonzero maximal
minor has squared norm at most \(d^d\) and is divisible, in norm, by
\(2^{d-1}\). If every prime of \(m\) exceeds \(d^d/2^{d-1}\), the
same coefficient argument makes the completion unique and identifies
its lines as the entire pool. At \(d=5\), a noncompletable prefix has
at most one eligible line by the five-row criterion. Consequently all
eligible lines fit together whenever every prime of \(m\) exceeds
195, even before deciding whether a completion exists.
[Five-row criterion](quaternary_prefix_completion.md#how-many-exact-choices-suffice-at-five-or-six-missing-rows)

At width six we checked every normalized word directly. There are
100 second rows perpendicular to the all-ones row. Ten choices leave
no eligible line. Each of the other 90 leaves 16 lines partitioned
into four four-cliques. All 720 unordered pairs of perpendicular
nonfirst rows leave exactly three eligible lines, mutually
perpendicular. The same replay computes the finite-field table from
the six ratio tests and checks the determinant identity on a width-14
control. [Independent replay](../tests/test_quaternary_terminal_row_pools.py)

## Leaving one pool out of the resampling

Let a fixed prefix \(P\) have \(a\) rows at width \(N=2m\ge6\), with
\(m\) odd. The independent-selection criterion can stop after supplying
families through height **\(N-4\)**. One position must give genuine
alternatives. More precisely, suppose there are \(k=N-5-a\ge0\) active
positions and one further pool. All their candidate lines are
perpendicular to \(P\). If every position satisfies the usual
quarter bound, and no line of the further pool has more than half
its probability, then \(P\) has a square completion. A uniform pair
of distinct lines suffices. The two lines may be nonorthogonal.
This argument allows arbitrary imaginary supports.

Only the \(k\) active positions are resampled. When they are mutually
orthogonal, five rows are missing. Check which lines from the last
pool are perpendicular to all of them. Two distinct surviving lines
guarantee completion by the five-row criterion above. They are
alternatives for the next row. The completion procedure chooses
which one to use. If this test fails, start a fresh active run.

Here is a bound that also applies when the last pool exceeds the
usual quarter budget. Write \(p_{ij}\) for the conflict probability
of two independent active samples and \(s_j=\sum_{i\ne j}p_{ij}\).
Write \(q_j\) for the probability of a conflict between an independent
sample at \(j\) and one from the last pool. Let \(\alpha<1\) be its
largest **projective** atom, aggregating words that differ by phase.
If \(s_j\le1/4\) for every active position, put
\[
      C=\sum_{j=1}^k(1+4s_j)q_j,\qquad
      \rho=1-\frac{C}{1-\alpha}.
\]
Whenever \(\rho>0\), a run passes the terminal test with probability
at least \(\rho\). A completed run certifies an actual matrix by its
Gram. Repeated independent runs then terminate almost surely, using
at most \(1/\rho\) runs and \(4\sum_{i<j}p_{ij}/\rho\) pair redraws
in expectation. These counts exclude the cost of listing candidates
and computing their inner products.

To prove this, fix any set \(T\) of lines at position \(j\) and
write \(\mu_j\) for its initial sampling law. The final row at \(j\)
is one of the values drawn there. Every time a conflicting pair is
selected, that decision precedes the fresh draw at either end. The
expected number of visits to \(T\), counting the initial draw, is
therefore \(\mu_j(T)\) times the expected number of draws at \(j\).
The per-edge bound in the resampling theorem makes this at most
\((1+4s_j)\mu_j(T)\). For each fixed terminal line apply this to
the active rows that conflict with it. A union bound, followed by
averaging over the last pool, bounds the expected *mass* removed from
that pool by \(C\). When at most one line survives, the removed mass
is at least \(1-\alpha\). Markov's inequality now gives the stated
probability. The expected redraw bound follows by summing the
expected cost of each fresh run times the probability that it was
needed. [Per-edge resampling bound](sections_of_sign_tensors.md#when-a-row-dependent-section-works)
· [Pegden, Theorem 1.4](https://www.math.cmu.edu/~wes/pdfs/algimp.pdf#page=3)

The strict positivity needed for this algorithm holds even at the
boundary of the original quarter hypothesis. Indeed \(s_j+q_j\le1/4\)
and \(u=\sum_jq_j\le1/4\). For \(k\ge1\),
\[
       C\le 2u-4\sum_j q_j^2
         \le 2u-4u^2/k\le \tfrac12-\tfrac1{4k}.
\]
Thus \(\rho\ge1/(2k)\) when \(\alpha\le1/2\). Even with only two
equally likely terminal lines, \(2k\) runs and \(k^2\) pair redraws
suffice on average. For \(\alpha\le1/3\), at most four runs and
\(2k\) redraws suffice on average. When \(k=0\), the last pool is
already eligible and the single terminal test suffices.

The last pool can exceed the quarter budget in an actual quaternary
frame. At width ten take the all-ones row and the exponent rows
\(0211113333,0132202200,0323012120\) from the earlier six-row test.
At the active position choose \(0103220123\) with probability \(2/3\)
and \(0123133012\) with probability \(1/3\). The two terminal words
\(0120322002,0121333021\) have nonzero mutual inner product. Both
survive the first active choice. The second choice leaves a
noncompletable five-row deficit. Here \(q_1=1/3,\ s_1=0\), and the
bound gives \(\rho\ge1/3\) for equal terminal weights. The actual
success probability per run is \(2/3\).
[Weighted finite-pool implementation](../code/quaternary_terminal_search.py) ·
[Exact replay, including a failed first attempt](../tests/test_quaternary_terminal_search.py)

### Testing a set of correlated rows at the end

The same mass argument can check several rows at once. Suppose that
after the active positions are filled, \(d\ge5\) rows are missing.
Prepare a finite distribution on unordered sets of \(t=d-4\) distinct
projective lines. Within each set the lines must already be mutually
orthogonal and perpendicular to \(P\). Their choices inside one set
may be coupled. If two different surviving sets share \(t-1\) lines,
append those common lines. Exactly five rows are missing, with the two
different remaining lines as alternatives. This constructs a completion.

For the quantitative test let \(\alpha\) bound the mass of any
subcollection in which no two different sets share \(t-1\) lines.
Let \(q_j\) be the probability that the active draw at \(j\) conflicts
with **at least one** member of an independently drawn set. The proof
above gives the same \(\rho\) with these parameters. At \(t=2\) one
can compute \(\alpha\) as a maximum-weight matching of the candidate
edges. When all sets share the same \(t-1\) lines, the largest atom
suffices at any \(t\). One may then change an entire orthogonal group
together while reserving its last choice. The condition still requires
a large enough prefix and candidate sets at the target width.

There is a simpler test when those extra lines come from one known
orthogonal frame of \(L\) lines perpendicular to \(P\). Use a uniform
terminal sample from this frame and the original quarter bound on
all positions, including that sample. Then more than half the frame
survives with positive probability: for \(k\ge1\) the bound on
expected removed mass is \(C\le1/2-1/(4k)\). Thus if \(L\ge2(d-4)\),
at least \(d-3\) terminal lines survive together on some run and
the last three can be filled. In fact the probability of this outcome
is at least \(1/(2k)\) by Markov's inequality. Only the conflict
probabilities against **one random member** of the frame need be
bounded. This permits a search to protect a whole reserve of rows
without giving each of them a separate resampling position.

This gives a target using frames already available at the prescribed
width. Start with an empty prefix and a known orthogonal frame of
\(L\) rows. Set \(d=\lfloor L/2\rfloor+4\) and seek
\(k=N-d\) independently sampled rows. The quarter bounds within
these positions and against a uniform row of the known frame suffice
for a square by the preceding argument. At every sufficiently large
\(N=2m\) with \(m\) odd, the conference construction supplies
\(L=N/2-O(N^{21/40})\). Thus the target uses
\(k=3N/4+O(N^{21/40})\) active rows. At almost every such width in
\([X,2X]\) a frame of size \(L=N-O_A(N/(\log N)^A)\) is available
for each fixed \(A>0\), reducing the target to
\(k=N/2+O_A(N/(\log N)^A)\). The size of the reserve is proved
in both ranges. Constructing the active distributions with sufficiently
few conflicts with that same reserve remains open.
[Every-width frame](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index) ·
[Frames in intervals](quaternary_scalar_group_frames.md)

Likewise any active position can be an orthogonal block of a fixed
number of rows. Draw the block as a unit. A pair of blocks conflicts
if any of its cross inner products is nonzero. The expected-draw
proof applies to these independent block variables with the same
constants. The deficit in the terminal test counts actual rows,
while \(k\) in the running-time bound counts sampled blocks.

### When the original criterion forces a majority choice

At width \(N\) with \(\gcd(m,15)=1\), there is a different
simplification at the original target height \(N-3\). Suppose the
fixed prefix contains the all-ones row, the rows are projectively
normalized, and each pool keeps its own imaginary mask fixed.
Under the quarter bound **every pool has a unique majority line,
and taking these majority lines already gives a completion after
the last three rows are added**.

Indeed let \(Z(S)\) denote the probability that all positions in
an active set \(S\) are compatible. At \(s=|S|\ge1\) the elementary
selection inequality gives
\[
       Z(S)/Z(S\setminus\{i\})\ \ge\ (s+1)/(2s).
\]
For \(s=1\) this is equality. At \(s\ge2\), divide the usual
union bound by \(Z(S\setminus\{i\})\). Each coefficient \(p_{ij}\)
is multiplied by at most \(2(s-1)/s\) by the inductive bound, and
their sum is at most \(1/4\). This proves the claim and strict
positivity of the denominators. [Selection inequality](sections_of_sign_tensors.md#when-a-row-dependent-section-works)

With all \(k-1\) other positions fixed compatibly, the remaining
deficit is four. The four-row uniqueness theorem above says that all
eligible lines, if any, lie in a single four-clique. Two eligible
dephased words on the same mask cannot be perpendicular: after their
common phases cancel, the real sign bits have Hamming distance of
even parity, while perpendicularity requires the odd distance \(m\).
Here each word is perpendicular to the all-ones prefix row.
Thus at most one word on that mask survives. Averaging over the other
compatible positions shows that some line in the given pool has
mass at least \((k+1)/(2k)>1/2\). Two majority lines in distinct
pools cannot conflict, since that pair alone would cost more than
\(1/4\). Selecting the majorities proves the assertion.

## Mixing rows from two orthogonal frames

There is a deterministic test when the candidates come in two banks
that are each internally orthogonal. Normalize their common prefix
\(P\) to have first row and column all ones. Both banks must be
perpendicular to \(P\). Include each shared projective line in the
prefix once, since it is perpendicular to every other candidate.
Let \(a\) be the resulting prefix height, and \(L,R\) the remaining
disjoint sets of dephased lines. Join \(l\in L\) to \(r\in R\) if
their Hermitian inner product is nonzero. If \(\nu\) is the size of
a maximum matching, the greatest height attainable by taking rows
from these banks is
\[
                            a+|L|+|R|-\nu .
\]
Indeed the omitted lines must cover the conflict edges, and a
minimum vertex cover has size \(\nu\) by the bipartite matching
theorem. At height at least \(N-3\) any maximizing choice completes.

At maximum height \(N-4\), the following two questions can both be
decided in polynomial time, even with exponentially many maximum
mixtures. Does a maximum mixture complete? Do two maximum mixtures
differ by a single exchange? A positive answer to either constructs
a square. In the second case the square keeps the intersection of
the mixtures. Both full mixtures themselves can fail to complete.

For the first question, a maximum mixture completes exactly when
the binary sum of its imaginary masks is nonzero. To search these
sums, connect a source to each left vertex and each right vertex to
a sink, all with unit capacity. Direct each conflict edge from left
to right with capacity greater than \(|L|+|R|\). A maximum matching
supplies a maximum flow. A minimum cut takes the left vertices on its
source side and the right vertices on its sink side as its selected
lines. The source sides of minimum cuts are precisely those containing
the source, excluding the sink, and closed under outgoing residual
arcs. [Picard and Queyranne, *On the structure of all minimum cuts in a network*](https://publications.polymtl.ca/5993/)

Start with just the vertices reachable from the source in the
residual graph. Leave all vertices that can reach the sink on the
sink side. Add the other strongly connected components one at a
time in reverse topological order. Each step is again a minimum
cut and flips the selection of every row in exactly one component.
It exchanges equal numbers of left and right vertices, since the
height is unchanged. The mask sum changes by the sum of all masks
in that component. If the initial sum or any component sum is
nonzero, some cut along this chain has nonzero sum. If all vanish,
every minimum cut has zero sum, since its source side consists of
the forced vertices and a union of these same components.

A one-row exchange between maximum mixtures changes exactly two
vertices. The symmetric difference of their cuts is a union of free
components, each balanced and of size at least two. Thus such an
exchange is possible exactly when some free component has size two.
When the chain flips that component, its two neighboring mixtures
share \(N-5\) rows. The two exchanged lines are distinct eligible
lines for that common prefix, so the five-row theorem completes it.
If neither test succeeds, the conclusion concerns these certificates
from the supplied banks. A different selection of a smaller prefix
can still be extendible.

At width six, start from the all-ones row and put a different
dephased balanced real sign word in each bank. Each of the two-row
mixtures is unextendible: a third row would have to sum to zero on
three coordinates. Their one-row intersection has both sign words
as eligible alternatives, and the algorithm completes it. The graph
test was also checked against exhaustive enumeration of every maximum
independent set on every labeled \(3\)-by-\(3\) bipartite graph.
[Two-bank selector](../code/quaternary_two_banks.py) ·
[Exact matrix and graph checks](../tests/test_quaternary_two_banks.py)

## Selecting the two real rows of a complex candidate separately

For an ordinary real Hadamard square of order \(2N=4m\), the two sign rows represented by an eligible complex line need not be used together. This permits real completion even when the supplied complex lines contain no perpendicular pair. Let \(P\) be an orthogonal prefix at \(N=2\bmod4\), with \(d\) complex rows missing, and let \(C\) be any finite bank of projectively distinct eligible lines. Put \(x(z)=(\Re((1+i)z_j),\Im((1+i)z_j))_{j=1}^N\), and let \(J\) apply a positive quarter turn to each pair. The two sign rows \(x(z),Jx(z)\) are the *roles* of \(z\). Both are perpendicular to all \(2(N-d)\) expanded prefix rows.

Form a graph with one vertex for each role. Two vertices conflict when their real sign rows have nonzero dot product. Roles of the same line never conflict. For distinct \(z,w\) the dot products of equal roles are \(2\Re\langle z,w\rangle\); those of different roles are \(\pm2\Im\langle z,w\rangle\). A role selection is therefore feasible exactly when it is an independent set. Two cases are particularly simple.

* If the complex bank is the union of two internally perpendicular banks, its role graph is bipartite across those banks. Write \(\nu\) for the complex conflict graph's matching number. Each complex edge contains a perfect matching between the two roles at its ends, giving a real matching of size \(2\nu\). Both copies of a minimum complex vertex cover cover all real conflicts. Thus the largest real bank selection has precisely twice the size of the largest complex bank selection. Real selections of that size can still have a different column product, which decides completion at eight missing real rows.
* Suppose one can rephase the candidates so that every nonzero cross product is purely imaginary. This is a binary test. Each nonzero product must be real or imaginary before rephasing, and a real product requires opposite quarter-turn bits at its two ends while an imaginary product requires equal bits. Propagate the bits along each connected component and check the remaining edges. In the resulting gauge there are two internally perpendicular real banks, formed by the first and second roles. Their conflict graph has a vertex \((v,0),(v,1)\) for each complex vertex \(v\), and edges \((v,0)(w,1),(v,1)(w,0)\) for each complex conflict \(vw\).

In the second case the exact real maximum from \(C\) is \(2\alpha_f(G)\), where \(G\) is the complex conflict graph and
\[
 \alpha_f(G)=\max\Big\{\sum_v b_v:\ 0\le b_v\le1,\quad
                              b_v+b_w\le1\ \text{on every edge}\Big\}.
\]
Indeed either copy can be assigned the fractional value \(b_v\). Conversely, averaging the fractional values of the two copies gives a feasible complex vector \(b\). The bipartite graph has an integral vertex-cover polytope, so its fractional independence number equals its ordinary independence number. A maximum matching and minimum cut recover the actual sign rows. In particular a complete conflict graph on four phase-compatible complex lines contributes four perpendicular real rows even though only one complex line can be chosen. If \(2\alpha_f(G)\ge2d-7\), the expanded prefix completes by the seven-row theorem.

For any bipartite role graph, use the minimum-cut chain from the preceding section to test the stronger terminal boundary \(2d-8\). Encode the minus signs in each real row by a binary vector modulo the all-ones vector. The product of all chosen rows is constant exactly when their sum in that quotient vanishes. Each free component of the residual network changes the sum by a fixed vector, independently of the other components. Hence an initially zero sum stays zero on *all* maximum cuts exactly when it stays zero throughout the chain. A nonzero sum gives an ordinary real completion by the eight-row theorem at orders four modulo eight. The resulting square preserves the expanded native rows. It need not keep pairing the added rows into complex lines. [Eight missing real rows](theta_lattice_completion.md#eight-missing-rows-at-every-order-4bmod-8) · [Seven-row theorem of Verheiden](https://thesis.caltech.edu/2899/)

One may supply \(t\) exceptional complex lines whose removal leaves a bipartite real-role graph. For these lines try the four possibilities of choosing neither role, its first, its second, or both. Discard choices containing a conflict, remove their neighbors, and solve the remaining bipartite instance. This gives the exact maximum among all supplied roles in \(4^t\operatorname{poly}(N,|C|)\) time. At real deficit eight the same bound decides whether any maximum role selection completes. In particular a logarithmic number of exceptional lines keeps this test polynomial for polynomial-size banks.

### How many different residual spaces can maximum mixtures have?

Suppose a maximum mixture leaves \(c\) real rows missing. The free components of its minimum-cut graph form a partially ordered set. Starting at the initial maximum mixture, component \(j\) replaces a set \(A_j\) of rows by a set \(B_j\) of the same size. A choice of switches gives a maximum mixture exactly when it is a downward-closed subset of the components. Indeed an inserted row conflicting with a row to be removed requires that removal first. The initial and final mixtures are both independent, so these are all the constraints.

Discard from the partially ordered set the components for which \(\operatorname{span}A_j=\operatorname{span}B_j\), preserving the order inherited by the others. Extendibility depends only on the row space. We therefore need at most one representative for each downward-closed subset of the remaining components. The downward closure of such a subset in the original order always provides a representative. Equal spans can be detected with integer products. At physical width \(n=2N\) the criterion is
\[
       \sum_{a\in A_j,\ b\in B_j}(a\cdot b)^2=|B_j|n^2,
\]
since the old rows divided by \(\sqrt n\) are orthonormal.

The remaining partially ordered set has **width at most \(c\)**. To see this, take any set \(T\) of mutually incomparable remaining components. Apply all their strict predecessors in the original order. With the other choices fixed, every subset of \(T\) can now be switched. It follows that the spaces \(\operatorname{span}(A_j\cup B_j)\), \(j\in T\), are mutually perpendicular and perpendicular to the rows held fixed. Each has dimension at least \(|A_j|+1\), since the two spans differ. Counting these dimensions together with the fixed rows gives at least \(n-c+|T|\) dimensions in \(\mathbb R^n\). Thus \(|T|\le c\).

A downward-closed subset is determined by its mutually incomparable maximal elements. If \(F\) components change the row space, at most \(\sum_{a=0}^c\binom Fa\) representatives suffice. For each representative, interpolation from \(c\) independent coordinates of its residual Gram enumerates every additional sign line by trying \(2^{c-1}\) assignments. Recursing on the chosen line decides completion in \(2^{O(c^2)}\operatorname{poly}(N)\) time per representative. For \(t\) exceptional lines the same argument applies after each of at most \(4^t\) choices. At any fixed terminal deficit this decides in polynomial time whether **some maximum mixture** completes, even for \(t=O(\log N)\) and polynomial-size banks. For a single prescribed mixture, the interpolation bound alone remains polynomial through \(c=O(\sqrt{\log N})\). The result concerns maximum mixtures of the given bank. A smaller choice can retain other possible completions. [Exact selector and terminal construction](../code/quaternary_terminal_row_pools.py)

Here is a width-ten instance, in phase exponents. Use the four prescribed rows \(0000000000,0211113333,0132202200,0123133021\). The four candidate lines
\[
        0320312120,\quad 0300222120,\quad 0321301321,\quad 0323012102
\]
have six nonzero mutual Hermitian products. Rotating the last three by \(i\) makes their first real roles jointly perpendicular to the first role of the first candidate. Together with the eight native real rows they give twelve sign rows on twenty sites with a nonconstant product. The construction fills the eight remaining real rows. Keeping only the first three candidate lines leaves nine real rows missing after role selection; the optional interpolation test also completes that particular mixture. The regression verifies the returned squares by direct integer Grams. It also checks an example where every maximum mixture taking both roles together has constant product, and a nonbipartite bank where branching on one exceptional line suffices. [Replays at orders twelve and twenty](../tests/test_quaternary_terminal_row_pools.py)
