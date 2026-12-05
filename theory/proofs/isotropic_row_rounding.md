# Recovering a Hadamard matrix from the heaviest sign rows

Let \(4\mid n\). Consider a probability law \(\mu\) on sign rows of
length \(n\) with \(\mathbb E xx^{\mathsf T}=I_n\). Identify each row
with its negative. Give a square \(X\) sampled from \(\mu^n\) weight
\(\det(X)^2/n!\). Let \(p_c\) be the probability that a uniformly
chosen pair of distinct columns has nonzero inner product.

Suppose different supported directions differ in at least \(\delta n\)
coordinates even after allowing an overall sign change, where
\(0<\delta\le 1/2\). Then
\[
 p_c < (1-e^{-1})\,\delta(1-\delta)\frac{n}{n-1}
 \quad\Longrightarrow\quad
 \text{the \(n\) heaviest directions form a Hadamard basis}.       \tag{1}
\]
For fixed \(\delta\) and \(p_c=o(1)\), the square sample itself is
Hadamard with probability tending to one. There is no component-rank
or support-size hypothesis. A weighted version below allows some
row directions to be close together.

## Rounding the weights

Put \(\ell_x=n\mu(x)\). These numbers sum to \(n\), and isotropy in
the direction \(x/\sqrt n\) gives \(\ell_x\le1\). Take the \(n\)
largest weights as a set \(T\), breaking ties arbitrarily. Write
\[
 t=\sum_{x\notin T}\ell_x,\qquad
 D=\sum_x\ell_x(1-\ell_x)=n-n^2\sum_x\mu(x)^2 .
\]
Then \(t\le D\). Indeed, the indicator of \(T\) maximizes
\(\sum_x b_x\ell_x\) under \(0\le b_x\le1\), \(\sum_x b_x=n\).
The choice \(b_x=\ell_x\) is feasible.

If \(t<1\), form a square \(B\) from one representative of each of
the \(n\) directions in \(T\). Each entry of \(B^{\mathsf T}B-nI\)
has absolute value at most \(\sum_x|\mathbf1_T(x)-\ell_x|=2t<2\).
The off-diagonal entries are even integers and the diagonal is zero.
Hence \(B\) is Hadamard. Under determinant weighting, each direction
has inclusion probability \(\ell_x\) by the one-row marginal and
nonsingularity. The expected number of rows outside \(T\) is \(t\).
Thus the draw gives this basis, up to signs and order, with probability
at least \(1-t\).
[Volume sampling identities](volume_pair_probability.md#one-formula-for-each-axis)

When \(t<2\), a single row replacement still suffices for an ordinary
Hadamard matrix. [Repair and probability threshold](one_row_weight_repair.md)

## A column estimate for the rounding error

For independent \(x,y\) under \(\mu\), write \(S=\langle x,y\rangle\).
Isotropy gives \(\mathbb E S^2=n\), whence
\[
                    D=\mathbb E[S^2\mathbf1_{\{x\ne y\}}].
\]
Equality of rows here means equality of directions. If \(D=0\),
rounding is already exact. For \(D>0\) weight distinct ordered pairs
by \(\nu(x,y)=\mu(x)\mu(y)S^2/D\). Let \(h(x,y)\) be their Hamming
distance using either choice of representatives, and put
\[
                  s_\nu=\mathbb E_\nu
                     \frac{2h(x,y)(n-h(x,y))}{n(n-1)} .
\]
The fraction inside the expectation counts column pairs \(j,k\) for
which \(x_jx_k\ne y_jy_k\). For a fixed \(j,k\), write \(q_{jk}\) for
the probability of this disagreement under \(\nu\). The variance
\(v_{jk}\) of the disagreement count of the two sampled columns
satisfies \(2v_{jk}=Dq_{jk}\) by the
[fourth-moment identity](volume_pair_probability.md#when-a-vanishing-column-failure-rate-suffices).
The wrong parity of that count already gives failure probability at
least \((1-e^{-Dq_{jk}})/2\). Concavity gives
\(1-e^{-Dq}\ge q(1-e^{-D})\) on \(0\le q\le1\). Averaging yields
\[
                       p_c\ge \tfrac12 s_\nu(1-e^{-D}).           \tag{2}
\]
Thus \(2p_c<(1-e^{-1})s_\nu\) implies \(D<1\), and (1) follows by
using \(s_\nu\ge2\delta(1-\delta)n/(n-1)\). If \(2p_c/s_\nu=o(1)\),
then \(D\le-\log(1-2p_c/s_\nu)=o(1)\). The probability assertion
follows from \(t\le D\). Even without a separation hypothesis,
\(h(n-h)\ge n-1\) for distinct directions. Hence \(p_c<(1-e^{-1})/n\)
suffices for deterministic extraction using column pairs alone.

For a given law, the tail mass \(t\) is cheaper to check than its
fourth moments. In particular this test requires genuinely concentrated
weights. A uniform law on \(N\) distinct directions has
\(t=n(N-n)/N=D\). Isotropy forces \(4\mid N\) when \(n\ge3\):
dephase the first column and the four joint sign patterns of the next
two columns each occur \(N/4\) times. If \(N>n\) and \(4\mid n\),
then \(N\ge n+4\) and \(D\ge 4n/(n+4)>1\) for \(n\ge4\).
Such a law cannot pass (1), even if its support contains a Hadamard
basis. Different weights on repeated projective directions are
combined before this calculation.

## A support gap that also applies to unequal weights

At every \(4\mid n\), the number of distinct directions of positive
weight in an isotropic sign law is either \(n\) or at least \(n+4\).
Consequently, if
\[
              \dim\operatorname{span}\{xx^{\mathsf T}:\mu(x)>0\}
                      \le n+3,                                  \tag{3}
\]
the support contains a Hadamard basis. This dimension test permits
arbitrarily many listed rows and requires no estimate of \(p_c\).

To prove the gap, let the number of directions be \(n+k\). A row
with \(\ell_x=1\) is perpendicular to every other supported row,
since its own term uses the entire second moment in its direction.
Call the remaining rows deficient and write \(d_x=1-\ell_x>0\)
on these rows. Then \(\sum_x d_x=k\), taking \(d_x=0\) on the
other rows. After changing row signs to make the first column all
ones, the other columns are unbiased and pairwise independent under
\(\mu\). In particular, for any two of them the total \(\ell\)-weight
of each of the four sign patterns is \(n/4\). The total \(d\)-weight
of each pattern is its number of occurrences minus \(n/4\), a
nonnegative integer.

Suppose \(1\le k\le3\). For each pair of columns at least one of
the four patterns has zero \(d\)-weight and is absent from the
deficient rows. If the absent pattern is \((a,b)\), the two column
functions \(f,g\) on these rows satisfy \((1+af)(1+bg)=0\).
Thus \(fg\) is a linear combination of \(1,f,g\). The span of the
column functions on the deficient rows contains the constant and
is closed under pointwise multiplication. These functions distinguish
all the rows, which are distinct after fixing their first sign. The
indicator of each row is a product of its coordinate-pattern
indicators \((1\pm f)/2\). All these indicators belong to the span.
It follows that the deficient rows are linearly independent. The
other rows are perpendicular to them and to one another. This gives
\(n+k\) linearly independent rows in \(\mathbb R^n\), a contradiction.

For (3), start with the given isotropic weights. Whenever the outer
products on the current support are dependent, take a nonzero
relation among them. Its coefficients sum to zero by taking the
trace. Move the weights along the relation until one becomes zero,
keeping them nonnegative. The second moment stays equal to \(I\).
After finitely many steps the remaining outer products are linearly
independent. There are at most \(n+3\) of them, hence exactly \(n\)
by the gap and isotropy. Their weights must all be \(1/n\), giving
the desired Hadamard matrix. The same argument shows that all extreme
points of the isotropic weight polytope on the supplied support are
uniform laws on Hadamard bases under hypothesis (3).

Dephasing also relates this question to the minimum support of
pairwise independent unbiased bits. The correspondence at support
size \(n\) appears in the work of Gavinsky and Pudlák on joint entropy.
[Gavinsky and Pudlák](https://users.math.cas.cz/~pudlak/pairwise.pdf)

## Exactly four extra directions

Suppose the law has \(n+4\) distinct projective directions. Dephase the
rows as above. Let \(c\) be the number of rows of weight \(1/n\) and
put \(s=n-c\). These \(c\) rows are orthogonal to one another and to
all the other rows. The remaining \(s+4\) rows span their orthogonal
complement, since the full second moment is nonsingular. We show that
\(4\mid s\), that \(s\mid n\), and that this complement has a simple
description. After fixed column signs and a permutation, it is the
space of vectors constant on each of \(s\) coordinate blocks of equal
size \(t=n/s\). Reading one coordinate per block gives an
\((s+4)\)-by-\(s\) sign matrix \(B\) satisfying
\[
                         B^{\mathsf T}B=(s+4)I_s.                \tag{4}
\]

On the \(s+4\) deficient rows the numbers \(d_x=1-n\mu(x)\) are
strictly between zero and one and sum to four. Every one-column
and two-column pattern has integer \(d\)-weight, by the counts above.
A one-column event of \(d\)-weight one would contain only one row.
Indeed, every other column splits that event into two pieces of
nonnegative integer weight, so it is constant on the event. The
dephased columns distinguish the rows, and a single row has weight
less than one. This excludes weights one and three for any sign class
of a column. Thus every nonconstant column is balanced for the
probability measure \(d_x/4\).

For two balanced columns, the four pattern weights have margins two
and integer entries. The diagonal entries of their two-by-two table
are both \(a\) and the other entries are \(2-a\), with
\(a\in\{0,1,2\}\). The columns agree up to sign when \(a=0\) or \(2\)
and are orthogonal under \(d_x/4\) when \(a=1\). Include the constant
first column. Representatives of the column classes up to sign are
therefore orthonormal under \(d_x/4\), so their number equals the
rank \(s\) of the deficient rows. They form \(B\). All \(s+4\) rows
of \(B\) remain projectively distinct.

Write \(m_j\) for the number of coordinates in column class \(j\),
orienting each class by fixed column signs. The normalized indicator
vectors of the classes are an orthonormal basis of the complement of
the \(c\) rows. Relative to this basis the array of deficient rows is
\(B\operatorname{diag}(\sqrt{m_j})\). Projecting the original
second-moment identity onto this space gives
\[
 B^{\mathsf T}\operatorname{diag}(\ell_x)B
       =n\operatorname{diag}(1/m_j).
\]
Every diagonal entry on the left is \(\sum_{\mathrm{deficient}}\ell_x=s\).
Hence \(m_j=n/s\) for every \(j\). Adding
\(B^{\mathsf T}\operatorname{diag}(d_x)B=4I_s\) proves (4).
Since \(s+4\le 2^{s-1}\), we have \(s\ge4\). In (4) the constant
column and two others give four sign-pattern counts of \((s+4)/4\).
Consequently \(4\mid s\). If \(c>0\), each of the \(c\) rows has sum
zero on every coordinate block, forcing \(t\) even.

For \(s>4\), the deficient weights are uniquely determined. The Gram
matrix of the row outer products of \(B\) has diagonal \(s^2\) and
off-diagonal row sum \(4s\) by (4), so it is nonsingular. Equation
(4) now gives \(\ell_x=s/(s+4)\) on every deficient row. For \(s=4\)
all eight projective sign directions occur in \(B\). Write them as
\((1,u,v,w)\) with \(u,v,w\in\{\pm1\}\). The constraints on
\(d_x\) determine its constant Fourier coefficient to be \(1/2\) and
kill its coefficients in degrees one and two. Its possible values
are exactly \(1/2+\beta uvw\), where \(|\beta|<1/2\).

The description gives an explicit replacement when a Hadamard matrix
of order \(s\) is available. Repeat its coordinates over the \(s\)
blocks to get \(s\) orthogonal sign rows in the complement, then
adjoin the \(c\) original rows. This produces an order-\(n\) Hadamard
matrix and reduces the support by four. Conversely, any such completion
of these particular \(c\) rows gives an order-\(s\) Hadamard matrix
on reading one coordinate per block. At \(s=4\), the four existing
directions of either fixed value of \(uvw\) already give that basis.

For \(n>4\), \(n\equiv4\pmod8\), an isotropic law on exactly \(n+4\)
projective sign directions exists **if and only if** there is a
Hadamard matrix of order \(n+4\). Indeed, \(4\mid s\) makes \(t=n/s\)
odd, whence \(c=0\) and \(s=n\). The law is uniform, and \(B^{\mathsf T}\)
is a partial Hadamard matrix with four rows missing at order \(n+4\).
Hall's completion theorem applies at orders divisible by four.
Conversely, retain any \(n\) columns of an order-\(n+4\) Hadamard
matrix. Two restricted rows cannot agree up to sign, since their
inner product on the omitted columns has magnitude at most four.
Uniform weights supply the required law.
[Hall, *Combinatorial Completions*](https://www.sciencedirect.com/science/article/abs/pii/S0167506008705016) ·
[Verheiden, *Integral and rational completions of combinatorial matrices*](https://doi.org/10.1016/0097-3165(78)90019-5)

## Testing a frame that exists at every large admissible order

At every sufficiently large \(4\mid n\), the short-interval theorem
supplies a Hadamard order \(N=n+g\) with \(0<g\le 2^{C3^{\log^*n}}\)
for an absolute constant \(C\).
[Short-interval theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex)
Keep any \(n\) columns and give the \(N\) restricted rows equal mass.
They are isotropic. Their distinct inner products have magnitude at
most \(g\), since they cancel the correlations on the omitted columns.
Thus the projective separation is at least \((n-g)/2\). The rounding
deficit, however, is \(D=ng/(n+g)\). Equation (2) gives
\[
 p_c\ge \frac{n^2-g^2}{4n(n-1)}\bigl(1-\exp[-ng/(n+g)]\bigr).
\]

There is no better weighting on this list. In fact, take any sign matrix
\(A\) with \(N=n+g<2n\) rows and \(A^{\mathsf T}A=NI_n\), where \(g>0\).
The Gram matrix of the row outer products has entries
\(\langle A_i,A_j\rangle^2\). Its diagonal is \(n^2\), and each
off-diagonal row sum is \(Nn-n^2<n^2\). Strict diagonal dominance
gives linear independence of the outer products, hence uniqueness
of the uniform isotropic weights. Their span in (3) therefore has
dimension exactly \(n+g\). Selecting a Hadamard basis from this
list is impossible, since it would give another isotropic law on
the same list, of weight zero on the omitted rows.

In fact, any law satisfying the rounding criterion must place almost
all its mass on different row directions. The projection
\(Q=I-AA^{\mathsf T}/N\) has rank \(g\) and diagonal \(g/N>0\).
For distinct \(i,j\), \(\langle Qe_i,Qe_j\rangle=-\langle A_i,A_j\rangle/N\).
Hence a set of mutually perpendicular original rows gives that many
nonzero perpendicular vectors in dimension \(g\), and has size at most
\(g\). For a new law with \(D<1\), the extracted basis \(T\) can thus
use at most \(g\) old directions. Every direction has mass at most
\(1/n\) and the mass outside \(T\) is \(t/n\). The total mass that
the new law assigns to the old directions is at most \((g+t)/n\),
strictly below \((g+1)/n\).

There is a quantitative cost to editing the rows instead. Keep any
\(n\) rows as a square \(B\) and denote the \(g\) discarded rows by
\(C\). Take a subspace of dimension \(g\) containing the row span of
\(C\), with projector \(P\). Then
\[
 \|BP\|_F^2=Ng-\|CP\|_F^2=Ng-ng=g^2 .
\]
Every Hadamard matrix \(H\) of order \(n\) satisfies
\(\|HP\|_F^2=ng\). The triangle inequality on this subspace gives
\[
 \#\{(i,j):B_{ij}\ne H_{ij}\}
   =\tfrac14\|B-H\|_F^2
   \ \ge\ \tfrac14(\sqrt{ng}-g)^2 .
\]
When \(g=o(n)\), this requires at least \((1-o(1))ng/4\) entry
changes, even if the retained rows were selected with knowledge of
\(H\). The bound applies to every choice of signs or ordering of
the target rows and columns.

Independently choosing a random coordinate sign change for each
input row, with a common law independent of the original row,
also has a limitation. Write this change as \(x'=Zx\), where
\(Z=\operatorname{diag}(z)\). The new law is isotropic and its
fourth-moment matrix for columns \(j,k\) satisfies
\[
 T'_{jk}=\mathbb E_z[z_jz_k\, Z T_{jk} Z],\qquad
 \|T'_{jk}\|_F\le\|T_{jk}\|_F .
\]
Consequently the disagreement variance increases or stays equal at
every column pair. For the nearby frame this rules out repairing
the column estimate by such independent noise, as follows.

Put \(U=A/\sqrt N\), and choose \(V\) with orthonormal columns
spanning its \(g\)-dimensional orthogonal complement in
\(\mathbb R^N\). The squared norms of the rows of \(V\) are \(g/N\).
For \(D_{jk}=\operatorname{diag}(A_{*j}A_{*k})\), where the product
is entrywise, we have \(T_{jk}=U^{\mathsf T}D_{jk}U\). Orthogonality
of \(D_{jk}\) and the two complementary projections gives
\[
 4v_{jk}=n-\|U^{\mathsf T}D_{jk}U\|_F^2
        =g-\|V^{\mathsf T}D_{jk}V\|_F^2 .
\]
For fixed \(j\), Bessel's inequality on the orthonormal columns of
\(U\), applied to each entry of the last compression, yields
\[
 \sum_k\|V^{\mathsf T}D_{jk}V\|_F^2
 \le N\sum_{i=1}^N \|V_{i*}\|_2^4=g^2 .
\]
Thus all but at most \(2g\) partners of each column have \(v_{jk}\ge
g/8\). This remains true after the sign noise. For a Poisson-binomial
sum of variance \(v\), Fourier inversion bounds every point mass by
\(O(v^{-1/2})\), as in the [two-source calculation](volume_pair_probability.md#two-nearby-source-orders).
Consequently column failure tends to one whenever \(g\to\infty\)
and \(g=o(n)\). For bounded positive \(g\) the parity bound alone gives
\(p_c\ge(1-2g/(n-1))(1-e^{-g/4})/2\). The nearby family has separation
at every large admissible order. Finding row-dependent modifications
that also give the estimate (1) remains open.

## Removing directions while keeping most of the original weights

For every sufficiently large prescribed \(4\mid n\), one can construct
a uniform isotropic sign law on \(N=n+g\) directions and replace one
group of its rows to remove at least four directions. Here
\(g\le 2^{C'3^{\log^*n}}\). The other rows keep their original weights.
The number of original weights changed is within a factor \(1+o(1)\)
of the minimum possible for the achieved reduction, even if arbitrary
new directions and weights are allowed.

First consider any uniform isotropic law supported on \(N=n+g\)
distinct directions, \(g>0\), with sign matrix \(A\). Suppose another
isotropic sign law has \(N-\delta\) distinct directions with
\(\delta>0\). Let \(L\) and \(G\) be the original directions whose
weights decrease and increase, respectively. Include a deleted
direction in \(L\) with new weight zero. If the new law introduces
\(u\) directions, then it deletes \(u+\delta\). Subtract the two
second moments. The positive sum of outer products on \(L\) equals
a positive sum on \(G\) and the \(u\) new directions. The range of
each sum is the span of its contributing rows. Consequently the
matrix of original rows on \(S=L\cup G\) has rank at most \(|G|+u\),
and hence nullity on its rows at least \(|L|-u\ge\delta\). On the
other hand \(A_S^{\mathsf T}A_S\preceq A^{\mathsf T}A=NI_n\) and
its trace is \(n|S|\). Its rank is therefore at least \(n|S|/N\).
Combining these bounds gives
\[
             |S|\ \ge\ \frac{\delta N}{g}.                       \tag{5}
\]
For unequal initial weights \(\mu_x\), the same range argument gives
\(\delta\le |S|-\operatorname{rank}(A_S)\). The positive operator
\(\sum_{x\in S}\mu_x xx^{\mathsf T}\) is bounded by \(I_n\). Its
rank is therefore at least its trace \(\sum_{x\in S}n\mu_x\). Thus
every reduction satisfies
\[
                     \delta\le\sum_{x\in S}(1-n\mu_x).
\]

For the construction take \(J=2^{3^{\log^*n}}\), a power of two
tending to infinity, and put \(x=n/J\). Apply the short-interval
theorem first at \(x\), obtaining a Hadamard order \(h_0>x\).
Write \(e=h_0-x\) and apply it again at \(h_0+Je\), obtaining a
Hadamard order \(h_1>h_0+Je\). Then
\[
    \delta=h_1-h_0>Je,\qquad N=Jh_1,\qquad g=N-n=J(\delta+e).
\]
Both arguments of the theorem lie below \(n\) for large \(n\).
Indeed \(e\le T=2^{C3^{\log^*n}}\), and \(JT=n^{o(1)}\).
Thus \(\delta\le Je+T\) and \(g\le J(J+2)T\), which has the
claimed form. In particular \(h_0>h_1/2\) eventually. Since the
two orders are distinct large multiples of four, \(\delta\ge4\).

Take the Walsh matrix \(W\) of order \(J\) and a Hadamard matrix
\(H_1\) of order \(h_1\). In \(W\otimes H_1\), choose all \(n\)
retained columns among the cells \((c,j)\) with \(1\le c\le J\)
and \(1\le j\le h_0\). Include every \(j\) at least once and
include every \(c\) for one fixed \(j\). This is possible because
\(J+h_0-1\le n<Jh_0\) for large \(n\). The resulting uniform law
is isotropic. Its rows are projectively distinct. Within one fixed
outer row of \(W\), proportional restrictions would force two rows
of \(H_1\) to agree up to sign on \(h_0>h_1/2\) positions. Between
different outer rows, the complete set of \(c\)'s at the fixed \(j\)
distinguishes the rows of \(W\) up to sign.

Fix one outer row \(a\) of \(W\). On the selected cells replace its
\(h_1\) original rows by the \(h_0\) rows with entries
\(W_{ac}(H_0)_{bj}\), where \(H_0\) is an order-\(h_0\) Hadamard
matrix. Give each replacement row weight \(1/(Jh_0)\). The other
rows keep weight \(1/(Jh_1)\). The contribution of the group to the
second moment, before and after replacement, has entries
\[
      J^{-1}W_{ac}W_{ac'}\mathbf1_{\{j=j'\}} .
\]
It has rank \(h_0\), since the indicator vectors of the cells with
each fixed \(j\) have disjoint nonempty supports, and multiplication
by \(W_{ac}\) is an invertible sign change.
Every inner label is present, so the replacement rows are
projectively distinct. The complete set of outer labels keeps them
distinct from the unchanged groups as well. The support has decreased
by exactly \(\delta\) directions. Exactly \(h_1\) original weights
have changed, including those of any rows reappearing in the same
group at the higher weight \(1/(Jh_0)\). Inequality (5) requires at least
\[
          \frac{\delta N}{g}
          =\frac{h_1}{1+e/\delta}>\frac{h_1}{1+1/J}.
\]
After replacing \(r\) outer rows, the support is
\((J-r)h_1+rh_0=N-r\delta\). At \(r=J\) it is \(Jh_0=n+Je>n\).
This is the minimum support if the second moment of each group is
preserved. Each group needs at least \(h_0\) directions by its rank,
and any sign direction in its range restricts to \(\pm W_{a*}\) on
the complete outer fibre. Thus two groups cannot share a sign
direction. The construction uses the independently obtained smaller
order \(h_0\). Further reduction below \(Jh_0\) requires changing
the group moments.

## Continuing past a minimum by pairing groups

One can change the group moments and continue. At every sufficiently
large prescribed \(4\mid n\) there is a sequence with \(r\to\infty\)
stages and strictly decreasing support. Every law in the sequence has
second moment \(I_n\) and consists of sign directions. At the end of
each stage its support is the smallest possible with those group
moments. For the next stage we join the groups in pairs. Each move
still changes only \(o(n)\) old weights. Here is how to arrange the
columns so that this works after every regrouping.

Let \(G=2^{C3^{\log^* n}}\) bound the gap in the short-interval
theorem for the arguments below. Put
\[
 r=\lfloor\sqrt{3^{\log^* n}}\rfloor,\qquad A=r+1,\qquad
 J_t=2^{2r-t}\quad(0\le t\le r).
\]
Choose a Hadamard order \(h_t\) by applying the theorem just above
\(n/J_t+G A^{r-t}\). With \(e_t=h_t-n/J_t\) this gives
\[
       G A^{r-t}<e_t\le G(A^{r-t}+1),\qquad
       e_t/e_{t-1}\le2/A\quad(1\le t\le r).
\]
All arguments lie below \(n\) and tend to infinity uniformly in \(t\).
Indeed \(J_0G(A^r+1)\le 2^{C'3^{\log^*n}}=n^{o(1)}\). The
successive uniform laws will have \(N_t=J_t h_t=n+J_t e_t\)
directions. In particular, even the starting excess is at most
\(2^{C'3^{\log^*n}}\).

Start with \(h_0\) labels. At step \(t\), give \(h_t-h_{t-1}\) old
labels two children each, with bits 0 and 1. Give every other label
just its 0-child. This is possible because \(h_{t-1}<h_t<2h_{t-1}\).
Reserve one root whose descendants always receive both children.
There are enough splits for this, since
\(h_t-h_{t-1}=(1+o(1))n/J_{t-1}\gg2^r\) uniformly.
Attach \(J_r\) possible column labels to every final node. Retain
\(n\) cells, at least one per final node and all \(J_r\) for each
descendant of the reserved root. This requires at most \(h_r+J_0\)
cells, which is less than \(n\) for large \(n\), and \(J_rh_r>n\)
cells are available.

At stage \(t\) a retained column has a node label \(j\) at depth
\(t\). Its remaining path bits and its final column label together
give an outer binary label \(c\) of size \(J_t\). This identifies
the column with a distinct pair \((c,j)\). Every \(j\) occurs.
Above each reserved node all \(J_t\) values of \(c\) occur. Use the
restricted rows of \(W_{J_t}\otimes H_{h_t}\), all with weight
\(1/N_t\). Within each outer row the presence of every \(j\)
distinguishes the signed directions. A complete outer fibre
distinguishes different outer rows. Orthogonality of the original
columns proves isotropy.

Group the old outer rows into pairs by the Walsh bit dual to the
next path bit. Each pair has a common outer label \(a\) of size \(J_t\).
Write its column labels as \(c\) and its child labels as
\(j=(j_{\rm old},\beta)\). Summing the old group's second moments first
over the two Walsh rows gives the indicator of \(\beta=\beta'\).
Summing over the inner rows gives the indicator of
\(j_{\rm old}=j'_{\rm old}\). Hence the pair contributes
\[
       J_t^{-1} W_{J_t}(a,c)W_{J_t}(a,c')\mathbf1_{\{j=j'\}}.
\]
This is exactly the contribution of the \(h_t\) new rows for \(a\)
with weights \(1/N_t\). Replace one pair at a time. In each mixed
law the groups for different \(a\)'s are distinguished on a complete
outer fibre. Within each unchanged pair its two old rows of outer
labels are distinguished by the two children of a reserved parent.
Thus the support drops by exactly
\(\delta_t=2h_{t-1}-h_t=2e_{t-1}-e_t>0\) per replacement.

After all \(J_t\) replacements each group has moment rank \(h_t\).
Any sign direction in its range restricts to the corresponding outer
Walsh row up to sign on a complete fibre. The groups cannot share
a direction, so their prescribed moments require at least \(J_t h_t\)
directions in total. The next stage passes below this minimum by
preserving only the sums for pairs of groups.

One replacement changes the weights of \(2h_{t-1}=O(n/J_r)=o(n)\)
old directions. Throughout stage \(t\), every atom has weight at
least \(1/N_{t-1}\), since the new weights are \(1/N_t>1/N_{t-1}\).
The unequal-weight bound following (5) therefore requires any
reduction of size \(\delta_t\), even from an intermediate law,
to change at least
\[
       2h_{t-1}\bigl(1-e_t/(2e_{t-1})\bigr)
             \ \ge\ 2h_{t-1}(1-1/A)
\]
old weights. The same comparison holds for any number of remaining
pair replacements taken together at that stage. The final
excess satisfies \(J_r G<N_r-n\le2J_rG\). The construction supplies
all the smaller Hadamard orders \(h_t\) separately. It gives no
step that takes the last excess to zero.

## Keeping any three prescribed rows at full weight

At every \(4\mid n\), let three mutually orthogonal sign rows of
length \(n\) be prescribed. There is an isotropic law on
\(n^{1+o(1)}\) projective sign directions giving each of these rows
weight \(1/n\). Every other row in the support is perpendicular to
all three. The exponent is uniform as \(n\) grows through multiples
of four. Support size \(n\) would give a Hadamard matrix on completion.
Three rows can be prescribed without any assumption that an order-\(n\)
matrix already exists.

First write \(n=dm\), with \(m\ge3\) odd, \(d\ge2\) a power of two
and \(d-1\le m\). Let \(G\) be the product of additive finite fields
of the prime-power sizes in \(m\), and let \(\omega(m)\) count its
distinct prime divisors. The [character construction](product_character_core.md#flat-expected-character-power-at-every-odd-size)
supplies a law on real functions \(g\) on \(G\). Each has sum zero,
vanishes at the origin, and takes signs everywhere else. Its expected
squared Fourier coefficient is \(m\) at every nontrivial character.
The functions are constant on the orbits of multiplication by squares
in each field coordinate. Thus at most \(3^{\omega(m)}\) vectors of
squared Fourier coefficients are needed in a convex combination
giving that expectation, by Carathéodory's theorem. Here there are
\(3^{\omega(m)}-1\) nontrivial orbit coordinates. Take \(z\) uniform
in \(G\), independently. Fourier inversion gives
\[
     \mathbb E\,g(i-z)g(j-z)=\mathbf1_{\{i=j\}}-1/m .
\]

Take \(d\) random signs \(\eta_b\), independently of \(g,z\), with
mean zero and \(\mathbb E\eta_b\eta_c=-1/m\) for \(b\ne c\). To do
this choose a uniformly random nonconstant row of the order-\(d\)
Walsh matrix with probability \((d-1)/m\), and a uniformly random
row of the whole matrix otherwise. Multiply by a uniform overall
sign. Orthogonality of the Walsh columns gives the required moments,
using at most \(2d\) sign patterns. On \(d\) blocks of \(m\)
coordinates put
\[
                 x_{b,i}=\mathbf1_{\{i=z\}}+\eta_b g(i-z).
\]
Every entry is a sign and every block sum is one. On nonconstant
directions inside a single block its diagonal second-moment block
has eigenvalue \((m+1)/m\). Between distinct blocks every
second-moment entry is \(1/m^2\). Indeed the full formula is
\[
 \mathbb E x_{b,i}x_{c,j}
   =\mathbf1_{\{i=j\}}/m+
       \mathbb E(\eta_b\eta_c)(\mathbf1_{\{i=j\}}-1/m).
\]
In the orthonormal basis of normalized block indicators the second
moment is \(J_d/m\). It vanishes on all their contrasts.

Give this law mass \(m/(m+1)\). Give weight \(1/n\) to each of the
\(d-1\) nonconstant Walsh rows repeated over the blocks, and give
the all-positive row weight \((m-d+1)/(dm(m+1))\). The weights are
nonnegative and sum to one. The within-block contrast eigenvalues
are now one. Each nonconstant Walsh row gives eigenvalue one along
its normalized direction. The eigenvalue along the all-positive
direction is \(d/(m+1)+(m-d+1)/(m+1)=1\). Thus the full law is
isotropic. It uses at most \(d+2dm\,3^{\omega(m)}\) directions.

For a general order write \(n=2^s m\) with \(m\) odd. If \(m=1\),
use the Walsh basis itself. Otherwise take \(d=4\) above and tensor
the law with the uniform Walsh basis of order \(2^{s-2}\). Its second
moment is still the identity and it has at least three directions
of weight \(1/n\). The support bound is \(O(n\,3^{\omega(m)})\),
which is \(n^{1+o(1)}\) since \(m\ge\omega(m)!\). A direction of
weight \(1/n\) uses all the second moment along itself, so every
other direction is perpendicular to it. Finally any three orthogonal
sign rows are equivalent under coordinate signs and permutations
and row signs. Make the first row positive. The four joint patterns
of the other two rows each occur \(n/4\) times. Matching these four
sets puts the constructed law on the originally prescribed triple.

The same statement for every choice of four prescribed rows is false.
At \(n=4m\) with odd \(m>1\), repeat the four Walsh rows on four
blocks of size \(m\). A row perpendicular to all four would have
zero sum on each block, which is impossible at odd size. Isotropy
with these four rows at weight \(1/n\) would require additional rows
perpendicular to them. This example concerns a prescribed quartet.

**Controlling the remaining block sums.** In the construction at
\(n=dm\), the all-positive atom has block sum \(m\). It can be replaced
by a distribution in which every row outside the \(d-1\) prescribed
rows has absolute block sums \(O(\sqrt{m\log(2m)})\), with the same
support bound up to an absolute constant.

Let \(y\) be a uniform row of any Walsh matrix of order
\(2^{\lceil\log_2 m\rceil}<2m\), restricted to \(m\) columns.
Choose fixed signs on the columns so that every row sum after restriction
is \(O(\sqrt{m\log(2m)})\). Independent fair signs have this property
with positive probability by Hoeffding's inequality and a union bound
over fewer than \(2m\) rows. In either orientation
\(\mathbb E yy^{\mathsf T}=I_m\).

For the words \(x\) above, now take \(\eta\) uniformly from the
nonconstant Walsh rows, with a uniform overall sign. Give these
words total weight \((d-1)/d\). Give the sign row \((y,\ldots,y)\)
total probability \((m-d+1)/(dm)\), distributed according to
the law of \(y\). Keep the \(d-1\) prescribed weights \(1/n\).
On a within-block contrast, the matrix across the \(d\) blocks
for \(x\) is
\[
     \frac{d}{d-1}I_d+
                 \left(\frac1m-\frac1{d-1}\right)J_d .
\]
The repeated \(y\)'s contribute \(J_d\) before weighting. The two
weighted terms add to \(I_d\). On the block indicators the corresponding
matrices are \(J_d/m\) and \(J_d\). They give eigenvalue one along
the constant direction after weighting, and the prescribed rows give
eigenvalue one on its complement. Thus this replacement preserves
isotropy. For \(m>d\) there is still an obstruction to simply selecting
a basis from this list. Projection onto the subspace of rows
\((u,\ldots,u)\) gives squared norms zero on the prescribed rows,
\(d\) on the \(x\)'s, and \(n\) on the repeated \(y\)'s. Every full
orthogonal sign basis from the list must contain the prescribed rows.
Its projected squared norms must sum to \(nm\), forcing exactly
\(m-d+1\) repeated \(y\)'s. Two of the latter cannot be perpendicular
because \(m\) is odd. A further completion would have to change the
available sign directions.

## Which four prescribed rows can all have full weight?

Let \(r_1,r_2,r_3,r_4\) be mutually orthogonal sign rows in dimension
\(n=4m\). Call the quartet *closed* if their coordinatewise product
is constant. There exists an isotropic law on projective sign
directions giving all four rows weight \(1/n\) in each of the
following cases:

- \(m\) is even, or \(m=1\);
- \(m>1\) is odd and the quartet is not closed.

For a closed quartet at odd \(m>1\), giving any three rows weight
\(1/n\) leaves the following exact maximum for the fourth:
\[
                         \frac{m-3}{4m(m+1)} .                   \tag{6}
\]
This classifies weighted isotropy with the prescribed quartet.
A sign basis on the support would additionally require a square
Hadamard completion.

Multiply each coordinate by the corresponding sign of \(r_1r_2r_3\).
The first three rows become \(r_2r_3,r_1r_3,r_1r_2\), with product
one. All three are balanced by the original orthogonality.
Consequently the four joint patterns each occupy \(m\) positions.
In this ordering the three rows are the nonconstant Walsh rows on
four blocks, repeated inside each block. The fourth row is now the
original quartet product. Its four block sums agree because it is
orthogonal to the three Walsh contrasts. By permuting positions
within each block we can write it as \((y_0,y_0,y_0,y_0)\).

**Even block size.** For each of the four Walsh rows \(w\) of order
four, use rows \(w\otimes y\) with total probability \(1/4\). In
each group take an isotropic sign law for \(y\) in dimension \(m\).
For the three nonconstant \(w\), give the all-ones direction weight
\(1/m\) in the inner law; for the constant \(w\), give \(y_0\)
that weight. Such a law at every even \(m>2\) follows by applying
the odd-size character construction at \(m-1\) and changing column
signs. At \(m=2\) use the order-two Walsh basis with the same sign
change. The total second moment is
\(\tfrac14\sum_w ww^{\mathsf T}\otimes I_m=I_n\), and the four
prescribed directions each receive weight \(1/(4m)\). The construction
uses \(n^{1+o(1)}\) directions. At \(m=1\) the four prescribed rows
already form a basis.
[Marked law at every even size](product_character_core.md#flat-expected-character-power-at-every-odd-size)

**Odd block size, non-closed quartet.** Orient \(y_0\) so it has
an odd number \(o\) of positive signs and an even number \(e\) of
negative signs. Both are positive, and \(o+e=m\).
Reserve weight \(1/n\) for each of the four rows. The remaining
mass is \((m-1)/m\). Its conditional second moment must be
\[
       K=\frac{m}{m-1}
          \left(I_n-\frac1n\sum_{i=1}^4 r_i r_i^{\mathsf T}\right),
\]
where the \(r_i\) are written as columns in this formula.
We construct a sign row with precisely this second moment.

In block \(b\), write \(U_b,V_b\) for its sign sums on the \(o\)
and \(e\) positions, respectively. A row perpendicular to the
quartet has \(U_b+V_b=h\) independent of \(b\), and
\(t_b=U_b-V_b\) with \(\sum_b t_b=0\). Put \(T=oe/(m-1)\).
On these sums, the second moments prescribed by \(K\) are
\[
        \mathbb E h^2=T,\qquad
        \mathbb E h t_b=0,\qquad
        \mathbb E t_b t_c=T(4\mathbf1_{\{b=c\}}-1).             \tag{7}
\]
For instance, the block indicator and its signed version using
\(y_0\) both have squared norm \(m\) and inner product \(o-e\).
Their products with the three nonconstant prescribed rows are,
respectively, \(m\) and \(o-e\) times the Walsh signs at that block.
Their products with the fourth row are \(o-e\) and \(m\).
Substituting these values into \(K\) and using
\(m^2-(o-e)^2=4oe\) gives (7).

It suffices to choose an odd integer \(h\) and four integers \(z_b\)
such that \(\sum_b z_b=h\), and to permute the four blocks uniformly.
Set \(V_b=2z_b,\ U_b=h-2z_b\). For feasibility we need
\(|2z_b|\le e\) and \(|h-2z_b|\le o\). The two required scalar
moment conditions are
\[
                  \mathbb E h^2=\mathbb E\sum_b z_b^2=T .
\]
Indeed, \(t_b=h-4z_b\) sums to zero, and
\(\sum_b t_b^2=16\sum_b z_b^2-4h^2\). Uniform block permutation
now gives all of (7), including \(\mathbb E h t_b=0\).
Once the sums are chosen, choose the signs uniformly with those sums
inside each of the eight subcells, independently between subcells.
Both the resulting second moment and \(K\) are invariant under
permutations within each subcell and have diagonal one. Between
different subcells, their common entry is determined by the moment
of the two subcell sums. Within a subcell of size \(l>1\), its
off-diagonal entry is determined by subtracting \(l\) from the
second moment of its sum and dividing by \(l(l-1)\). Since \(U_b,V_b\)
are linear combinations of \(h,t_b\), (7) proves equality with \(K\).

Here are the required small distributions. Write \((h;z)\) for one
choice before permuting the blocks. The choice
\((1;1,0,0,0)\) is always feasible and contributes one to both
scalar moments. We have \(1\le T\le\min(o,e)\).

- For \(o=1\), this choice gives \(T=1\).
- For \(o\ge3,\ e\ge6\), let \(s\) be the largest odd integer
  at most \(\min(o,e/2)\). Then \(s^2\ge\min(o,e)\): the largest
  odd integer at most \(e/2\) has square at least \(e\) for every
  even \(e\ge6\). Mix the first choice with \((s;s,0,0,0)\), whose
  two moments are \(s^2\), to obtain \(T\).
- For \(o\ge3,\ e=2\), use \((1;1,1,-1,0)\) with probability
  \(3/4\) and \((3;1,1,1,0)\) with probability \(1/4\). This
  law gives both moments equal to three, and all odd-subcell sums
  have magnitude at most three. Mix it with the first choice
  to obtain \(T\le2\).
- For \(o\ge3,\ e=4\), take equal probabilities on
  \((1;2,-1,0,0)\) and \((3;2,1,0,0)\). Both scalar moments
  then equal five. The odd-subcell sums have magnitude at most
  three. Mixing with the first choice gives \(T\le4\).

This supplies the residual law in all non-closed cases. A finite
support of order \(O(n^2)\) suffices here: the outer products in the
residual law lie in the symmetric matrices on the \((n-4)\)-dimensional
orthogonal complement and have fixed trace. Carathéodory's theorem
therefore needs at most \((n-4)(n-3)/2\) residual directions.

**Odd block size, closed quartet.** Orient the fourth row to be the
all-ones row. Any direction other than the three rows already given
weight \(1/n\) must be perpendicular to them, so its four block sums
all equal an odd integer \(h\). Its inner product with the fourth
row has magnitude \(4|h|\ge4\). If the fourth direction has weight
\(p\), isotropy along it forces
\[
                    n\ge p n^2+16(1-3/n-p).
\]
Solving gives the upper bound (6). The construction for three
prescribed rows above, with \(d=4\), gives exactly that weight
to the all-ones row, so the bound is attained, including zero
at \(m=3\).
