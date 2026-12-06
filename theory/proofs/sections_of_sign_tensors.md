# Looking for a Hadamard matrix in a tensor

In a coordinate section of a sign tensor we fix all but two indices.
In a row-dependent section we keep the column index free and choose
the hidden indices separately for each row. Both choices give ordinary
sign matrices of the original side length. They can have quite different
Gram matrices.

Our closest earlier construction extracts four complementary words from
one auxiliary row of a packet. When it succeeds, the Goethals–Seidel
array gives a full matrix of order \(4m\). It succeeds, for example,
at \(m=2a+b\) for any two binary Golay lengths \(a,b\).
There are also packets at infinitely many lengths for which every row
fails the specified extraction rule. Another construction gives
families of candidate rows at every sufficiently large admissible width,
with every choice of one word per family preserving orthogonality.
That result produces a partial frame.
[Single-row extraction and its limitations](packet_fibre_obstruction.md#four-complementary-sign-words-from-one-row) ·
[Independently selectable rows](diffusion_from_extendible_join.md)

## Orthogonal hyperplanes can have uniformly bad sections

In the usual higher-dimensional Hadamard condition, the \(n\) parallel
hyperplanes perpendicular to each axis are mutually orthogonal as
vectors of length \(n^{d-1}\). A *proper* Hadamard tensor has ordinary
Hadamard matrices in every coordinate plane. Yang's construction starts
with an ordinary Hadamard matrix of the same order to produce a proper
tensor in every higher dimension.
[Krčadinac, Pavčević and Tabak, §1](https://arxiv.org/pdf/2305.12415#page=2)

**Proposition.** At every even \(n>2\), and for every
\(d\ge2\lceil\log_2 n\rceil+1\), there is a sign tensor of side \(n\)
with orthogonal parallel hyperplanes in all \(d\) directions. Every
coordinate plane has real rank at most two.

Label each axis by \(0,\ldots,n-1\). Write \(\beta_1(x),\ldots,\beta_r(x)\)
for the binary digits of \(x\), with \(r=\lceil\log_2 n\rceil\) and
\(\beta_1\) the lowest bit. Use cyclic axis subscripts and set
\[
 T(x_1,\ldots,x_d)=
 (-1)^{\,\sum_i\sum_{\ell=1}^{r}
                \beta_\ell(x_i)\beta_1(x_{i+\ell})}.
\]
In the ratio of two hyperplanes with different labels on axis \(i\),
choose a bit \(\ell\) in which the labels differ. The only surviving
factor involving \(x_{i+\ell}\) is its lowest-bit sign. There is no
reverse edge, since \(d>2r\). This bit takes each value \(n/2\)
times, so summing over that neighbor gives zero. On fixing all axes
except two, at most one term joins the free indices. All other terms
give row signs, column signs or a constant. The one remaining term
gives at most two different rows.

Even allowing a separate hidden label tuple for each row does little
for this particular tensor at an odd index \(m\). As a function of
the column \(y\), each resulting row is, up to a sign, a binary
character of the digits of \(y\). Write \(n=2^v w\), \(w\) odd. If
two such characters agree in their lowest \(v\) frequency bits, their
inner product is, up to sign, \(2^v\) times a sum of \(w\) signs:
group the consecutive column labels into blocks of \(2^v\). This is
nonzero, so at most \(2^v\) rows can be mutually orthogonal. At
\(n=4m\) with odd \(m>1\), this bound is four for arbitrarily large
\(d\). It concerns this explicitly constructed tensor.

The freedom to follow a section across planes can also be effective.
For an example where the fraction can be computed exactly, let
\(x,y,z\in\mathbb F_2^s\) and take the tensor with sign exponent
\(x^{\mathsf T}Ay+y^{\mathsf T}Bz+z^{\mathsf T}Cx\), for binary
\(s\)-by-\(s\) matrices \(A,B,C\). The hyperplanes indexed by \(y\)
are mutually orthogonal precisely when
\(\ker A\cap\ker B^{\mathsf T}=0\), by summing a binary character
in \(x,z\). Under this condition, substituting \(z=Lx\) gives a
Hadamard section for a positive fraction of the linear maps \(L\).
Indeed the row signs absorb the \(C\) term, and the mixed matrix is
\(A+L^{\mathsf T}B^{\mathsf T}\). The section is Hadamard exactly
when this mixed matrix is invertible. On \(K=\ker B^{\mathsf T}\)
it already equals the injection \(A|_K\). For a uniform \(L\), the
map it induces from \(\mathbb F_2^s/K\) to \(\mathbb F_2^s/A(K)\)
is uniform: \(L^{\mathsf T}\) can take arbitrary independent values
on a basis of \(\operatorname{im}B^{\mathsf T}\). Writing \(h\)
for the rank of \(B\), the invertible fraction is therefore exactly
\(\prod_{j=1}^h(1-2^{-j})\). For \(s\ge3\) take diagonal \(A,B,C\),
each the identity with a different diagonal entry removed. Then all
three flattenings are orthogonal, every coordinate plane fails,
and the stated fraction of row-dependent sections succeeds. These
orders \(2^s\) already have Walsh matrices. The calculation identifies
what the extra index contributes when it works.

## How many entries a late repair must touch

Suppose \(r<N\) mutually orthogonal fourth-root rows of width \(N\)
have been fixed. Two distinct candidates perpendicular to all of them
must differ in at least \(\lceil N/(N-r)\rceil\) coordinates. The same
bound holds for real sign rows.

Indeed let \(P\) be the \(r\)-by-\(N\) fixed frame. The orthogonal
projection \(Q=I-P^*P/N\) onto its kernel has constant diagonal
\((N-r)/N\). Write \(x\) for the conjugate transpose of the difference
between the candidates. Then \(Qx=x\) and for every coordinate \(j\)
\[
       |x_j|^2=|\langle Q\mathbf e_j,x\rangle|^2
            \le \|Q\mathbf e_j\|^2\|x\|^2
            =\frac{N-r}{N}\|x\|^2 .
\]
Summing over the support of \(x\) proves the bound. The same projection
estimate underlies the [row and column pair count](gram_pair_threshold.md).

For example, at height \(N-3\), suppose only one pair conflicts and
both its rows are perpendicular to the other \(N-5\) rows. Changing
just the conflicting pair while preserving those other rows forces
every changed row to change in at least \(\lceil N/5\rceil\) entries.
A hidden index can still specify a *single row move* that changes that
many entries. Bounded-size coordinate switches alone cannot repair
this final conflict under those hypotheses.

## Drawing every row from the same distribution

Fix the available rows perpendicular to a given prefix, and let
\(\omega\) be the largest number of mutually orthogonal rows among them.
If \(X,Y\) are independent draws from **the same** law on the available
rows, then
\[
          \Pr\{\langle X,Y\rangle\ne0\}\ \ge\ 1/\omega .
\]
The bound is attained by choosing uniformly among \(\omega\) orthogonal
rows. Indeed, make a graph with a vertex for each available row and an
edge for each orthogonal pair. The probability of an edge is the graph
quadratic form evaluated at the probability vector. If two positive
masses sit at nonadjacent vertices, transferring their combined mass
to whichever vertex has larger neighbor mass cannot decrease this
form. Repeat until the remaining support is a clique. On a clique of
size \(h\) the edge probability is \(1-\sum_x p_x^2\le1-1/h\).
This is the Motzkin–Straus theorem applied to orthogonality.
[Motzkin and Straus, 1965](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/maxima-for-graphs-and-a-new-proof-of-a-theorem-of-turan/AC3CC45896B053B75C856F25829CA95C)

In particular, a common law with pair failure strictly below \(1/(k-1)\)
would itself prove that \(k\) mutually orthogonal rows exist. There is
a stronger restriction if one uses the row-resampling criterion below.
At width \(N\) with \(a\) fixed orthogonal rows, a common law has expected
conflicts per proposed row at least \((k-1)/(N-a)\) among \(k\) draws.
For \(k=N-a-3\) and \(N-a\ge6\), this exceeds \(1/4\). Even when a
completion is known, a proof through that criterion requires laws that
distinguish the row positions.

A [one-packet exchange](moving_one_group_of_hadamard_rows.md) gives a way to continue from certain maximal prefixes.
At a fixed tolerance, the exchange can raise a near-full prefix by one row
after releasing only a bounded number of rows. All alternatives supplied
for that last position are compatible with every unchanged row. Covering
all positions up to the final three still requires additional families.

## When a row-dependent section works

Let each of \(k\) row positions have a finite family of candidates of
the same width, with a specified probability law. Draw one row \(X_i\)
independently from each family. Put
\[
             p_{ij}=\Pr\{\langle X_i,X_j\rangle\ne0\}.
\]
If \(\sum_{j\ne i}p_{ij}\le1/4\) for **each** \(i\), a mutually
orthogonal selection exists. This applies to real signs and to fourth
roots of unity with the Hermitian inner product. For \(k=n\) real
rows of width \(n\) it gives a full Hadamard section. For uniform
lists of equal size this is the independent-transversal bound of
Wanless and Wood. [Wanless and Wood, Corollary 10](https://arxiv.org/pdf/2008.00775#page=9)

Here is a direct proof for arbitrary laws. Write \(Z(S)\) for the
probability of orthogonality within a set of positions \(S\).
For \(i\in S\) the union bound and independence give
\[
 Z(S)\ge Z(S\setminus\{i\})
          -\sum_{j\in S\setminus\{i\}}p_{ij}
                          Z(S\setminus\{i,j\}).
\]
A conflict at \(i,j\) only involves two rows and is independent of
every comparison on the remaining positions. Induction on \(|S|\)
now gives \(Z(S)\ge Z(S\setminus\{i\})/2\) for every \(i\in S\).

There is an algorithm with a better guarantee than repeated
independent draws of entire sections. Start with one row per position.
While a pair conflicts, draw fresh rows at its two positions.
Pegden's algorithmic local lemma bounds the expected number of pair
resamplings by \(4\sum_{i<j}p_{ij}\le k/2\), hence termination occurs
with probability one. To check its hypothesis, give a pair the weight
\(\mu_{ij}=4p_{ij}\), ignoring pairs of zero probability. The
independent subsets of the inclusive neighborhood of a pair use at
most one edge incident to \(i\) and one incident to \(j\). Their
weight sum is at most
\((1+\sum_{h\ne i}\mu_{ih})(1+\sum_{h\ne j}\mu_{jh})\le4\).
This gives the required
local lemma inequality. The cost of generating candidates and
locating a conflicting pair is separate.
[Pegden, Theorem 1.4](https://www.math.cmu.edu/~wes/pdfs/algimp.pdf#page=3)

For our quaternary construction of width \(N=2m\), keep the \(a\)
prescribed rows. It would suffice to construct \(k=N-a-3\) candidate
families, all perpendicular to these fixed rows, with the bound above.
The three-row completion theorem supplies the last three rows and
Cohn's doubling then gives \(H(4m)\). Those final rows need unrestricted
choices if the entire square must appear as a section of the given
tensor. The existence of the required families at every sufficiently
large odd \(m\) is open.
[Prescribed rows](quaternary_sources_at_odd_indices.md#a-quaternary-prefix-with-separated-imaginary-supports) ·
[Three-row completion](quaternary_prefix_completion.md)

One can stop one position earlier if the last pool has at least two
distinct alternatives and no projective line carries more than half
of its mass. A larger reserve of mutually orthogonal rows can reduce
the number of independent positions further. Both tests use the
conflicts with a single independent draw from the reserve.
[Completion with a reserved pool](quaternary_terminal_row_pools.md#leaving-one-pool-out-of-the-resampling)

There is now an exact instance of the resampling criterion on a
fixed frame at every sufficiently large odd index. With tolerance
\(\epsilon\), \(k\asymp\epsilon^2N\) positions each draw an individual
row using a shared set of labels. Each pair conflicts with probability
exactly \(1/(5k)\). The fixed height is at least \((1/2-\epsilon)N\)
pointwise and \((1-\epsilon)N\) at almost every width in a long
interval. The labeled construction gives \(\ell s\) rows from \(s\)
donor rows even after all descendants are appended. Crossing that
height requires additional words. Some placements of the same
construction are already maximal as real sign frames. [Resampling and exact height](quaternary_rows_with_shared_group_choices.md) ·
[Extendible and maximal placements](group_scores_mod_eight.md)

At every sufficiently large odd index we can now build a chosen
two-panel frame and construct \(c\log N\) of these row families with
zero conflict probability. Each new row may select its own groups of
columns to change. The resulting height is still below \(N/2\).
If we work on a fixed admissible imaginary support, the target height
can be reduced to \(N-4\).
[Construction of the row families](quaternary_tensor_row_families.md) ·
[Four-row completion test](quaternary_sign_lifts.md#four-missing-rows-and-the-choice-of-signs)

Drawing every row from the same law in the residual space cannot
certify this bound once \(D=N-a\ge6\). Normalize the candidate rows
to unit length and put \(M=\mathbb E[xx^*]\), treating \(x\) as a
column. For two independent draws from this law, the conflict probability
is at least \(\mathbb E|\langle x,y\rangle|^2=\operatorname{tr}(M^2)
\ge 1/D\), since \(M\) has trace one and rank at most \(D\). With
\(k=D-3\) candidate families the sum for each row is at least
\((D-4)/D>1/4\). The sufficient criterion calls for row families
whose compatibility varies with the row position.

There is also a limit on how much randomness any one position can
retain near completion. Suppose the prescribed rows and all \(k\)
candidate positions together have height \(N-d\). From the bound on
\(Z(S)/Z(S\setminus\{i\})\), there is an orthogonal choice at the other
positions compatible with at least half of the probability mass at
position \(i\). The complement of those \(N-d-1\) rows has complex
dimension \(d+1\). Restriction to \(d+1\) suitable coordinates is
injective there. Normalize one of these coordinates to one. The space
then contains at most \(4^d\) fourth-root words up to overall phase.
Consequently a uniform pool of inequivalent words has size at most
\(2\cdot4^d\) under the resampling criterion. In particular, leaving
even one of the new pools uniform on its entire list would force
\(d\gg N^{1-3\delta}\log N\), with \(\delta\) as in the
[row-family theorem](quaternary_tensor_row_families.md). To reach the last
few rows using this criterion, the choices in the earlier pools
must be fixed, narrowed or given unequal probabilities. When the
imaginary masks are prescribed there is a
[sharper count](quaternary_sign_lifts.md#how-many-candidate-signs-can-carry-the-probability).

The same dimension count addresses the actual probability of a single
draw, even without a local lemma hypothesis. Keep \(R\) independent
uniform pools of sizes \(B_1,\ldots,B_R\), with their words distinct
up to phase inside each pool. Fix the other \(N-d-R\) rows first.
If they are orthogonal, the first pool has at most \(4^{d+R-1}\)
eligible words, the next has at most \(4^{d+R-2}\), and the last
has at most \(4^d\). If the fixed rows are already in conflict the
probability of success is zero. Thus
\[
       \Pr(\text{all }N-d\text{ rows are orthogonal})
       \ \le\ \frac{4^{Rd+\binom R2}}{\prod_{i=1}^R B_i}.
\]
The estimate still holds when the other rows are random, with arbitrary
dependence among themselves, provided they are drawn independently of
the \(R\) uniform choices. For our \(R\asymp\log N\) large pools and
fixed \(d\) the upper bound is
\(\exp[-\Omega(N^{1-3\delta}(\log N)^2)]\).
The pools guarantee that their own rows all fit the original frame.
Keeping those choices uniform while the rest of the square is drawn
independently makes a successful joint draw rare. The
[fiber selector](quaternary_tensor_row_families.md#testing-a-later-row-against-all-the-choices)
instead conditions a pool on specified later rows.

### When two choices per row are enough

A small set of choices also permits direct coordination. Suppose position
\(i\) has two candidates, indexed by \(x_i\in\{0,1\}\). For each
nonorthogonal pair of candidates \(a,b\) at positions \(i,j\), impose
\((x_i\ne a)\lor(x_j\ne b)\). This 2-SAT formula describes exactly
the Hadamard sections when all rows of a square are included. Its
implication graph decides existence and recovers a choice in linear
time in the graph size, after computing the inner products. The
method permits arbitrarily many expected conflicts in the independent
sampling model. For example, if the compatible choices at each pair
form a matching, they give an equation \(x_i+x_j=c_{ij}\bmod2\).
The equations have a solution precisely when their constants sum to
zero on every cycle. One shared bit per connected component then
determines a whole section. [Aspvall, Plass and Tarjan](https://doi.org/10.1016/0020-0190(79)90002-4)
· [Exact tail enumeration and binary selection](../code/quaternary_tail_candidates.py)

For a check of the distinction, use the known Paley \(C_{14}+\mathrm iI\)
with the border labeled zero and finite points labeled \(1,\ldots,13\)
in field order. The six principal labels \(0,1,2,3,7,10\) give a
conference head of order six. Keep those six whole rows and fix the
first six entries of each remaining row. Exact enumeration gives
two possible tails at each of the eight row positions. Each of the
28 row pairs conflicts with probability \(1/2\) under independent
choices. Only two of the 256 sections complete the square. Fixing
either choice at the first position and propagating the implications
recovers one of them. This recovers a known order and illustrates
why a correlated section can be easy to find even when independent
choices usually fail. [Width-14 replay](../tests/test_quaternary_tail_candidates.py)

#### How many uniform two-choice positions can survive?

Suppose each position has either a fixed row or two equally likely rows
with different directions, where rows differing by a common phase count
as one direction. Suppose the expected number of conflicts at each
position is at most \(1/4\). If the selected frame has height \(N-d\)
and \(R\) positions have two choices, then
\[
                          R\le 2d.
\]
The statement uses independent uniform choices in the probability
test. Coordinated choices in the preceding 2-SAT test can behave
differently.

A conflict between two such positions costs at least \(1/4\). Thus
the conflict graph on positions is a matching, with a single forbidden
pair of choices on each edge. Fixed positions have no conflicts
because any would cost at least \(1/2\). Candidate spans from different
components are orthogonal. Each isolated two-choice position spans two
dimensions. At a matching edge one candidate is perpendicular to the
two-dimensional span of the other pool, so the two pools together span
at least three dimensions. With \(E\) matching edges, all these spans
and the fixed rows therefore require at least \(N-d+R-E\) dimensions.
Since \(E\le R/2\), the inequality follows.

This bound is sharp. In a Hadamard matrix take \(d\) disjoint triples of
rows, with \(3d\le N\). For a triple \(u,v,z\) use the two pools
\(\{u,z\}\) and \(\{v,z\}\), keeping all other rows fixed. The only
conflict within the triple is choosing \(z\) twice. The frame has
height \(N-d\) and exactly \(2d\) two-choice positions.

At quaternary width \(N\equiv2\bmod4\), \(N\ge6\), there is a stronger
bound. If \(s\) matching edges use the same candidate direction on
both sides, then
\[
                         R\le d+s .
\]
In particular \(R\le d\) if distinct pools share no direction, or
if each pool holds its own imaginary mask fixed. The latter condition
allows different masks at different positions.

To prove this, we show that an edge with four distinct directions
requires four dimensions. Write its pools as \(\{u,x\},\{v,y\}\),
where the only conflict is \(x,y\). Take a row from any other component
or a fixed position. It is perpendicular to all four candidates. If
these two positions exhaust the frame, then \(R\le2\le d\) already.
Each of the three orthogonal pairs \(u,v\), \(u,y\), \(v,x\) has all
four phases in its entrywise quotient. Indeed, a missing phase in a
zero sum of fourth roots would also exclude its opposite. This leaves
two opposite phases, each occurring \(N/2\) times. Orthogonality to
both rows would then require the external row to give a vanishing sum
of \(N/2\) Gaussian units on one half, impossible since \(N/2\) is odd.

Suppose \(A u+B v+C x+D y=0\) for coefficients in \(\mathbb Q(\mathrm i)\),
not all zero. A complex dependence would give one over this field by
Gaussian elimination. If \(C=0\), taking the product against \(u\) gives \(A=0\), and
independence of \(v,y\) then forces the other coefficients to vanish.
Thus \(C\ne0\), and the argument using \(v\) gives \(D\ne0\). Taking products against \(u,v\)
and using strict Cauchy–Schwarz for the distinct directions gives
\(|A|<|C|\) and \(|B|<|D|\).

The norms of \(Au+Dy\) and \(Bv+Cx\) are equal, so
\(|A|^2+|D|^2=|B|^2+|C|^2\). Comparing squared moduli separately in
every coordinate now gives
\[
    \Re(A\overline D\,u_j\overline{y_j})
          =\Re(B\overline C\,v_j\overline{x_j}).
\]
Both quotients take all four phases. The real parts of a complex
number times these phases determine its modulus, since their absolute
values give the absolute real and imaginary parts up to order.
Hence \(|AD|=|BC|\). The sum and product determine the unordered
pair \(\{|A|^2,|D|^2\}=\{|B|^2,|C|^2\}\). The strict inequalities
force \(|A|=|B|=S<L=|C|=|D|\), with \(S>0\) because \(x,y\)
have distinct directions.

Put \(\rho=S^2/L^2\), \(\mu=A\overline B/S^2\), and
\(\nu=C\overline D/L^2\). Taking squared moduli in \(Au+Bv=-Cx-Dy\)
gives, coordinate by coordinate,
\[
   \rho(1+\Re(\mu u_j\overline{v_j}))
           =1+\Re(\nu x_j\overline{y_j}).
\]
If the unit-modulus Gaussian rational \(\mu\) is not a fourth root,
the four values \(\pm\Re\mu,\ \pm\Im\mu\) are distinct. Equality of
their absolute real and imaginary parts would give an irrational
absolute value \(1/\sqrt2\). Since \(u\bar v\) attains all four phases,
both sides must therefore attain four distinct values. Summing each
side's four distinct values gives \(4\rho=4\), contrary to \(\rho<1\).
If \(\mu\) is a fourth root, the left side attains both zero and
\(\rho\). Zero forces \(\nu\) to be a fourth root, so the right side
can only take \(0,1,2\), again impossible. This proves the four
directions are independent. Counting component dimensions as before
now saves at most one dimension on each of the \(s\) shared edges.

For a shared edge, the two safe choices and the shared direction
are mutually perpendicular. If the imaginary mask is fixed within
each pool, these three rows have the same mask up to complementation
by a global phase. Their pairwise quotients then have at most two
phases, contradicting the preceding odd-half argument with the
third row. This proves \(s=0\) in the fixed-mask case.

A conflict can still occur with fixed masks. Take three mutually
orthogonal fourth-root rows \(a,b,c\) of width six, for example
the displayed rows in the [phase-rotation proof](#phase-rotations-and-the-dimension-available-to-independent-row-choices),
and four distinct real Walsh rows \(A,B,C,D\) of width four. Use
the pools \(\{(a,A),(a,D)\}\) and \(\{(b,B),(b,D)\}\), with fixed
row \((c,C)\). Both masks are fixed within their pools. The only bad
pair gives an inner product of four. To increase the width by four,
append \(A\) to both first-pool rows, \(B\) to both second-pool rows
and \(C\) to the fixed row. This works at every width \(10+4k\).
In general, when the two alternatives in each pool differ by sign
flips on sets \(S,T\), the three zero cross products force the
fourth to be \(4\sum_{j\in S\cap T}u_j\overline{v_j}\) after row
phasing. Thus four is the smallest possible nonzero magnitude here.

### Which choices must be settled near the last three rows?

Keep a prescribed orthogonal prefix at width \(N\). Each further position
draws a nonzero row perpendicular to it, independently of the other
positions. Combine candidates on the same complex line when counting their
probabilities. Suppose selecting one row per position would leave \(d\)
rows missing, and \(s_i=\sum_{j\ne i}p_{ij}\le1/4\), where \(p_{ij}\)
is the probability of a nonzero inner product. Two consequences help
decide what the independent pools need to supply.

* Every position having a line of probability at least one half can be
  settled immediately, with a simple tie rule. The remaining positions
  still admit a compatible choice.
* If each pool is uniform on its distinct lines, at most \(15d\)
  positions can have three or more choices. At most \(47d\) positions
  can have more than one choice at all. At the target \(d=3\), at most
  45 positions therefore require a search after settling the one- and
  two-choice positions. These bounds hold in every dimension.

For the first assertion choose a most probable line wherever it has
mass at least one half. If two chosen lines conflict, their
masses must both be exactly \(1/2\). Their forbidden pair uses both
positions' entire budgets. All other cross pairs involving either
position are compatible. Change one of the two choices to any other
line in that pool, and set this isolated pair aside. The other chosen
lines now form an orthogonal frame.

For a remaining position \(i\), let \(f_i\) be the probability that
its original draw conflicts with a fixed choice. A fixed line of mass
at least one half costs at most twice its original pair probability
against \(i\). Thus \(f_i\le2\sum_{j\ {\rm fixed}}p_{ij}\).
Let \(Z(S)\) be the probability that the draws on a subset \(S\)
of remaining positions fit one another and these fixed choices.
Deleting position \(i\), a union bound gives
\[
 Z(S)\ge (1-f_i)Z(S\setminus\{i\})
          -\sum_{j\in S\setminus\{i\}}p_{ij}Z(S\setminus\{i,j\}).
\]
Induction gives \(Z(S)/Z(S\setminus\{i\})\ge1/2\), since
\(f_i+2\sum_{j\in S\setminus\{i\}}p_{ij}\le1/2\).
This proves that all the fixed choices extend together. Testing
the original probabilities avoids assuming independence after fixing them.

To bound the number of broad pools, first work with the original
unfixed positions. Condition one set of draws \(X\) on being a compatible
section. Independently make a fresh, unconditioned draw \(Y_i\) at each
position. Call \(Y_i\) an alternative if it differs in line from \(X_i\)
and is perpendicular to every \(X_j\) for \(j\ne i\).

Let \(\alpha_i\) be the largest atom of pool \(i\). The probability
of an alternative is at least \(1/2-\alpha_i\). To see this, draw all
the other rows conditional on their mutual compatibility and let
\(a_i\) be the mass they accept at \(i\). Its expectation is
\(Z(S)/Z(S\setminus\{i\})\ge1/2\) for the full unpinned set \(S\).
Conditioning also on success at \(i\) weights this law by \(a_i\).
The new expectation is \(\mathbb E[a_i^2]/\mathbb E[a_i]\), at
least the old expectation. Subtracting the mass of the actual line
\(X_i\) costs at most \(\alpha_i\).

Take any \(R\) positions with alternative probability at least
\(\beta>0\). On the alternatives that occur, join two rows by an edge
when they conflict. An independent set in this graph has size at most
\(d\). Indeed each alternative at \(i\) is a multiple of \(X_i\)
plus a nonzero vector in the common \(d\)-dimensional perpendicular
space. At different positions the inner product is exactly that of the
two perpendicular components. If \(V\) alternatives occur and \(E\)
edges join them, then \(V^2\le d(V+2E)\). One proof orders the
vertices randomly and keeps each vertex which precedes its neighbors.
The expected size of this independent set is
\(\sum_v 1/(1+\deg v)\), at least \(V^2/(V+2E)\) when
\(V>0\). Furthermore \(2\mathbb E E\le R/4\), since the graph
uses only edges already present among the fresh independent draws.
Writing \(b=\mathbb E V\ge\beta R\), Jensen's inequality gives
\(b^2\le d(b+R/4)\). The function \(b^2/(b+R/4)\) is increasing.
Consequently
\[
                 R\le d\,\frac{\beta+1/4}{\beta^2}.
\]
The same argument at \(d=0\) permits no alternatives. A uniform pool
of at least three lines has \(\beta=1/6\), giving \(R\le15d\).
Temporarily remove these \(R\) positions. The earlier two-choice
dimension bound leaves at most \(2(d+R)\) binary positions, giving
\(R+2(d+R)\le47d\) as claimed.

At fixed \(d\) the remaining search for fourth-root rows is bounded
independently of \(N\), once the promised uniform pools are supplied.
For each position there is a compatible choice of the other rows
accepting at least half its mass. Their perpendicular space has
dimension \(d+1\). Values on \(d+1\) independent coordinate
functionals determine a word in this space; the first coordinate may
be included since an eligible word is nonzero there. Dephasing on
that coordinate leaves at most \(4^d\) distinct eligible lines.
Each uniform input pool therefore has size at most \(2\cdot4^d\).
After fixing the one- and two-choice pools, direct enumeration
needs at most \((2\cdot4^d)^{15d}\) tuples. This is a worst-case
bound after reading the pools. Gram tests can prune a branch as
soon as one inner product fails. At width \(2m\), \(m\) odd, a
successful section with three rows missing completes by the
[three-row theorem](quaternary_prefix_completion.md).

The [finite selector](../code/quaternary_row_pools.py) checks the
quarter bound with the original multiplicities, settles the heavy
lines, and searches the remaining positions. It returns the selected
rows and, at an even width with at most three missing, the completed
square. [Exact replay](../tests/test_quaternary_row_pools.py)

For nonuniform pools there is also a guarantee for searching the two
most probable lines first. After pinning, let \(k\) positions remain
and keep their original probability weights. Some compatible section
uses a line outside the two largest atoms of its pool at no more than
\[
                 3\bigl(d+\sqrt{d^2+dk}\bigr)
\]
positions. Indeed draw the unpinned positions conditional on fitting
the pinned rows and each other. The conditional success ratios proved
above are still at least one half. A fresh independent alternative at
position \(i\) has probability at least
\(1/2-\mathbb E[\mu_i(X_i)]\), where \(\mu_i\) is its original
law. Its largest mass is below one half, and every line outside the
first two has mass at most one third. Thus the chance of selecting
outside the first two is at most six times the alternative probability.
Summing, the expected number of such choices is at most \(6b\), where
\(b^2\le d(b+k/4)\) by the same perpendicular-space argument.
This proves the bound. Enumerate those exceptional positions and
their choices. The remaining two-choice problem is an exact 2-SAT
instance. For fixed \(d\) and polynomial-size explicit lists, this
gives a deterministic search in \(\exp(O(\sqrt k\log(k+1)))\)
times a polynomial in the input length.

Even a large weighted list can be shortened at this stage. Given
compatible choices elsewhere, at most \(4^d\) projective lines at
position \(i\) are eligible, by the coordinate bound above. For
\(k>0\), put \(t=1/(4k4^d)\). Under the conditional law of a
compatible section, the probability that the selected line at \(i\)
has original mass below \(t\) is at most \(2\cdot4^d t\). To see
this, condition first on the other positions fitting together, bound
the accepted mass in small atoms by \(4^dt\), and divide by the
conditional success probability of at least one half. By a union
bound, removing all atoms below \(t\) retains at least one half of
the compatible law. Among these surviving sections one therefore
uses at most \(6(d+\sqrt{d^2+dk})\) exceptions. This version
caps each list at \(4k4^d\) terms after the original risks have been
checked.

The dimension argument also covers independent **blocks** of rows.
Require every candidate at a given position to be an orthogonal
frame of the same height, allowing dependence within that frame.
Two blocks conflict if their spans are not perpendicular. Combine
the probabilities of choices with identical span. When a legal
replacement changes the span of block \(i\), one of its vectors has
a nonzero projection outside the original span of that block. Its
projection there lies in the common \(d\)-dimensional complement,
because it is perpendicular to every other original block. Perpendicular
replacements at different positions give perpendicular nonzero projections.
Thus the same alternative-probability bound applies. In particular at
most \(15d\) independent block positions can each offer three or more
equally likely distinct spans under the quarter bound. Changing bases
inside one span leaves all cross-block orthogonality tests unchanged.
For a binary block position with two equally likely spans, the
conflict graph after removing the broader positions is again a
matching. Each isolated position costs at least one extra dimension.
On an edge with one forbidden pair, the union of the two distinct
spans at one endpoint has at least one extra dimension and is
perpendicular to the safe choice at the other endpoint. The same
count therefore limits all the genuinely variable uniform block
positions together to \(47d\). Their individual heights can be large.

One can also count how many directions a block change moves. If
different candidates at one position have spans of dimension \(h\)
and share at most \(h-t\) dimensions, each legal alternative projects
onto at least \(t\) dimensions of the common complement. For a set
of positions with this separation, at most \(\lfloor d/t\rfloor\)
legal alternatives from different positions can be mutually
perpendicular. The \(15d\) bound for three or more equally likely
spans becomes \(15\lfloor d/t\rfloor\) on that set. In particular,
when \(t>d\) a compatible choice of all other positions can accept
at most one span at this position. Some such choice accepts strictly
more than half its mass, by the [finite conditional probability
bound](quaternary_terminal_row_pools.md#when-the-original-criterion-forces-a-majority-choice).
Hence this block has a unique majority span, and the pinning rule
can fix it. This applies however many individual rows its candidates
contain.

In particular, if a proposed collection already targets a square
(\(d=0\)), every position has a strict majority line or span. The
majorities themselves form the square in the single-row case. At our
three-row completion threshold, the dimension bound still leaves room
for ambiguous choices.

### How many most probable rows can conflict?

There is a related bound for arbitrary finite weights. Choose one most
probable line at each position, breaking ties in any order. One can
discard at most \(\lfloor45d/4\rfloor\) of these choices to obtain
an orthogonal frame in which every chosen line has original probability
greater than \(3/10\). This locates a large frame directly from the
individual pools. The simultaneous extension guarantee above applies
to lines of mass at least one half with its stated tie rule.

Discard the positions of largest mass at most \(3/10\), and every
position whose chosen line conflicts with a chosen line of at least
as much mass. The latter rule removes both ends in a tie. Every
conflict is covered. Each discarded position has alternative
probability at least \(1/5\). For the first group this follows from
the preceding \(1/2-\alpha_i\) bound. For the second group let the
conflicting neighbor be \(j\), put \(x=\alpha_i\), and \(p=p_{ij}\).
Then \(p\ge x^2\) and \(p\le1/4\). In the original selection
recurrence the conditional success ratio for adding \(j\) in the
absence of \(i\) is at least \(1-2(s_j-p)\ge1/2+2p\).
Use this improved denominator for the \(ij\) term when adding \(i\).
The mean accepted mass at \(i\) is at least
\[
                 1-2s_i+2p-\frac{p}{1/2+2p}
                 \ \ge\ \frac12+\frac{8p^2}{1+4p}.
\]
Here \(8p^2/(1+4p)\ge p-1/20\), by completing the square in
\(80p^2-16p+1\). Subtracting \(x\) therefore leaves at least
\(1/2-x+x^2-1/20\ge1/5\). Apply the dimension bound with
\(\beta=1/5\) to the union of the two discarded sets.

## What increasing the number of indices does to probability

There is a direct sufficient condition for an ordinary coordinate
section of a *given* tensor. Fix an orientation with \(S\) sections.
In section \(z\) count the unordered pairs of distinct rows with
nonzero inner product and do the same for columns. Call their
combined count \(b_z\). The [pair-count theorem](gram_pair_threshold.md)
gives \(b_z\ge n\) in every non-Hadamard section. Thus at least
\[
                      S-\frac1n\sum_z b_z
\]
sections are Hadamard. A total strictly below \(nS\) proves that
some section works. This count measures failures within sections:
two nonzero inner products with opposite signs in different
sections contribute two failures even though their sum is zero.

If a single sampled section succeeds with probability \(p\), then
\(S\) independent sections all fail with probability \((1-p)^S\).
For dependent sections a sufficient substitute is a lower bound
\(p>0\) on the conditional success probability at each trial given
all previous failures. That bounds the probability of \(S\) failures
by \((1-p)^S\). Obtaining either bound for a new order requires
information about the entries of the sections.

For a tensor of independent uniform signs, the \(n^{d-2}\) planes of
one orientation are independent samples of an ordinary sign square.
A single one succeeds with probability at most \(2^{-n(n-1)/2}\):
once \(j\) orthogonal rows are fixed, their perpendicular space has
dimension \(n-j\) and contains at most \(2^{n-j}\) sign vectors, by
injecting it into \(n-j\) coordinate positions. Even counting all
orientations, the chance of any success is bounded above by
\(\binom d2 n^{d-2}2^{-n(n-1)/2}\). It tends to zero for
\(d=o(n^2/\log n)\). The recent quaternary construction permits
sampling a more structured tensor in which the signs already
satisfy every pair's parity checks. Uniform sampling of its
remaining free signs also has a strong upper bound.
[Sampling the free signs in a quaternary completion](quaternary_sign_lifts.md#sampling-all-the-free-signs)

### An exact law for adding Walsh factors

Write \(W_r(x,y)=(-1)^{x\cdot y}\) for the \(r\)-fold tensor power
of the order-two Walsh matrix. Sample \(n\) row labels and \(n\)
column labels independently with replacement. At \(n=4m\) with odd
\(m\), let \(p_r\) be the chance of a Hadamard submatrix and \(p_*\)
the corresponding chance with independent signs. Put \(s=n-2\).
Then \(p_r=0\) for \(r<s\), and
\[
           p_r=p_*(1+2^{s-r})\prod_{j=0}^{s-1}(1-2^{j-r})
           \qquad(r\ge s).
\]
Consequently at fixed \(n\) the probability of a randomly chosen
submatrix tends to \(p_*\) as more factors are added. The formula
continues to hold if the order has no Hadamard matrix.

To see this, dephase at the first row and column. The binary exponent
matrix of the remaining entries is \(UV\), with \(U,V\) independent
uniform binary matrices of sizes \(k\)-by-\(r\) and \(r\)-by-\(k\),
where \(k=n-1\). The rows and columns of these factors are the
sampled labels translated by the first label on their respective
axes. Every successful core \(C\) has rank \(s=k-1\): its rows have
weight \(2m\), pairwise intersections \(m\), and hence
\(CC^{\mathsf T}=I+J\) over \(\mathbb F_2\), while \(C\mathbf1=0\).
[Rank of a dephased Hadamard core](function_field_theta_kernel.md#how-much-separation-a-trace-kernel-needs-at-full-width)

For \(r\ge s\) put \(q_j=\prod_{i=0}^{j-1}(1-2^{i-r})\).
The image of \(U\) must equal either \(\operatorname{im}C\) or the
whole space. These events have probabilities \(2^{-r}q_s\) and
\(q_k\). Conditional on \(U\), the \(k\) columns of \(UV\) are
independent and uniform on its image. Thus
\[
            \Pr(UV=C)=2^{-r}q_s2^{-sk}+q_k2^{-k^2}.
\]
The dephased core of an independent sign square is uniform on all
binary \(k\)-by-\(k\) matrices. Divide by \(2^{-k^2}\) and sum over
the successful cores to obtain the formula. To sample sets of
distinct labels on each axis, divide \(p_r\) by
\(\left(\prod_{j=1}^{n-1}(1-j2^{-r})\right)^2\) when \(2^r\ge n\),
since a repeated label precludes success. This distinct-label
probability tends to the same \(p_*\) at fixed \(n\).

## Phase rotations and the dimension available to independent row choices

Let \(N\equiv2\bmod4\) and let \(H\) be any subgroup of
\(\mu_4^N\), where \(\mu_4=\{1,\mathrm i,-1,-\mathrm i\}\) acts by
coordinatewise multiplication. Suppose the orbit \(fH\) of a quaternary
word contains a perpendicular pair. Then **at most half of the words in
\(fH\) are perpendicular to any given quaternary word \(w\)**. This
applies when different rotations act on overlapping sets of coordinates.

To see the obstruction, write a perpendicular pair as \(x,xz\).
If \(w\) is perpendicular to both, the two other rotations have inner
products with \(w\) whose real and imaginary parts are all \(2\bmod4\).
In particular both inner products have magnitude at least \(2\sqrt2\).

Take the inner product linear in its first argument and write
\[
  c_j=\sum_{k:\,z_k=\mathrm i^j}x_k\overline{w_k}
              \qquad (0\le j\le3).
\]
Orthogonality of \(x,xz\) says the counts of \(1,-1\) in \(z\) are
equal, as are the counts of \(\mathrm i,-\mathrm i\). The two counts
for \(1,\mathrm i\) sum to the odd number \(N/2\), so they have
opposite parity. Put \(\pi=1+\mathrm i\). Each Gaussian unit is
\(1\bmod\pi\), so \(c_1-c_0\) is nonzero modulo \(\pi\). The zero
products against \(w\) give
\[
 U=c_0+c_2=-(c_1+c_3),\qquad
 D=c_0-c_2=-\mathrm i(c_1-c_3).
\]
Both \(U,D\) are divisible by \(\pi\) since the counts for \(c_0,c_2\)
have the same parity. Now
\[
          2(c_1-c_0)=-2U+(\mathrm i-1)D .
\]
The left side is divisible by \(\pi^2\) but not by \(\pi^3\), whereas
\(2U\) is divisible by \(\pi^3\). It follows that \(D\) is divisible
by \(\pi\) but not by \(2\). The same holds for \(U\), because
\(U-D=2c_2\). Both real and imaginary parts of each are odd. The two
remaining products are \(\langle xz^2,w\rangle=2U\) and
\(\langle xz^3,w\rangle=2D\), giving the claimed congruence.

Use the ratio \(z\) of the given perpendicular pair to partition the
orbit into cycles under multiplication by \(z\). Consecutive words
are perpendicular in *every* cycle, since their inner product depends
only on \(z\). In a cycle of length four, any three words include two
consecutive ones and one of their other rotations, so at most two
can be perpendicular to \(w\). In a cycle of length two the other
rotations repeat the same words, and at most one can be perpendicular
to \(w\). These are the only possible cycle lengths for this ratio.

Both the fraction \(1/2\) and the lower bound \(2\sqrt2\) are attained
at every such \(N\ge6\). At width six write each entry \(\mathrm i^e\) by its exponent \(e\), and take
\[
 x=(1,0,0,0,0,0),\quad
 g=(0,1,0,2,2,0),\quad
 w=(0,0,1,0,2,2).
\]
The three rows are mutually perpendicular. For \(z=g/x\) in phase
notation, both remaining products equal \(-2-2\mathrm i\). Thus
two of the four elements of \(x\langle z\rangle\) are perpendicular
to \(w\). To add four columns, append three distinct rows of the
real order-four Walsh matrix, one to each word. On these coordinates
\(z\) has only signs, so \(xz^2\) and \(xz^3\) restrict to the
respective appended rows of \(x\) and \(g\). Both have zero product
with the appended part of \(w\). Repeating this operation gives
every width \(6+4s\).

There is a separate dimension bound when *every* choice of one word
from each pool is required to work. In width \(N\), fix \(a\)
orthogonal rows and let the remaining choices come from nonempty
quaternary pools. Fix any set of head coordinates, the same for
every pool. Let \(h_j\) be the complex dimension spanned by the
heads in pool \(j\). Let \(F_j\) be the largest number of distinct
tails available in that pool for any one *fixed* head. Then
\[
               \sum_j\bigl(h_j+\lceil\log_4 F_j\rceil\bigr)\le N-a.
\]
Indeed the full row spans \(V_j\) are pairwise orthogonal and lie in
the perpendicular complement of the \(a\) fixed rows. Projection from
\(V_j\) onto its head coordinates has rank \(h_j\). Over any one head
the possible tails lie in an affine space of dimension
\(\dim V_j-h_j\). Restricting to that many suitable tail coordinates
is injective on this space. Those coordinates have only four choices
each, so \(F_j\le4^{\dim V_j-h_j}\). Sum over the orthogonal spans.

For equality in this last bound at arbitrarily large widths, take a
quaternary Hadamard matrix of order \(k\), normalize its first column
to ones, and let \(r_j\) be its rows. At width \(N=kL\) and with no
fixed rows, give pool \(j\) all words \(r_j\otimes s\), where
\(s\in\mu_4^L\) has first entry one. Choices from distinct pools are
perpendicular. Using the first coordinate as the head gives \(h_j=1\)
and \(F_j=4^{L-1}\) for each pool, with sum \(kL=N\). Taking \(k=2\)
works at every even width.
