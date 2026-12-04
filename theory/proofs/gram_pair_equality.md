# Equality in the count of nonorthogonal pairs

Let \(X\) be a real sign matrix of order \(n\). Denote its row and column
Gram defects by \(D=XX^T-nI\) and \(D'=X^TX-nI\). Join two distinct rows
when their inner product is nonzero, and do the same for columns. Write
\(r,c\) for the numbers of vertices incident with an edge on the two
sides, and \(e_r,e_c\) for the edge counts. Suppose
\(e_r e_c=n^2/4\), the smallest possible product at a failure.
[Proof of the pair bound](gram_pair_threshold.md)

## The equality structure

Put \(d=n/c\) and \(f=n/r\). Both are integers. For some \(b\ge1\), the
row graph consists of \(b\) components \(K_{d,d}\) and isolated vertices.
The column graph consists of \(b\) components \(K_{f,f}\) and isolated
vertices. Thus \(n=2bdf\). Independent sign changes on rows and columns
make each block of \(X\) between one active row group of size \(d\) and
one active column group of size \(f\) constant. Let \(T\) be the sign
matrix of these block values, of order \(M=2b\).

Each Gram defect of \(T\) is a signed perfect matching, with the same
positive integer magnitude \(t\) on every edge. The magnitudes of the
original edges are \(ft\) on the row side and \(dt\) on the column side.
If \(d>1\) it must be even, and if \(f>1\) it must be even. The order
\(M\) is two or a multiple of four. At \(M=2\), the compressed matrix
is singular and \(t=2\).

To prove the description, let \(P\) be the projector perpendicular to the
columns with no failed partner. Its diagonal is identically \(c/n\).
The proof of the pair bound gives \(2e_r\ge rd\) and \(2e_c\ge cf\).
Equality in their product implies equality in each, so every active
row has degree exactly \(d\), and every active column has degree
exactly \(f\).

If \(y=De_i\ne0\), put \(S=\operatorname{supp}y\). Then \(Py=y\), and
for each \(j\in S\) the inequality
\[
 |y_j|^2=|\langle Pe_j,y\rangle|^2\le\|y\|^2/d
\]
must be an equality. Indeed \(|S|=d\) and the left sides sum to
\(\|y\|^2\). Thus \(y\) has constant magnitude on \(S\), and every
\(Pe_j\) for \(j\in S\) is a nonzero multiple of \(y\). For \(j\notin S\)
it is perpendicular to \(y\). Two supports of columns of \(D\) are
therefore equal or disjoint. They partition the active row labels
since \(D\) is symmetric. All the columns of \(D\) supported on a
particular group lie on the same line, spanned by a signed indicator
of that group.

If \(i\) has neighbourhood \(S\), each \(j\in S\) has the group
containing \(i\) as its full neighbourhood. It follows that these
two groups are connected by all \(d^2\) edges. They are distinct
since \(D\) has zero diagonal. This proves the claimed components.
The same argument applies to \(D'\). Each side has the same number
of active groups, since \(r/d=c/f=rc/n\).

Switch the signs within each row group so that its signed indicator
spanning \(\operatorname{im}D\) is positive. For any active column
\(x_j\), we have \(Px_j=x_j\). Its entries within a row group agree
because the corresponding \(Pe_i\)'s agree after switching. On the
other hand every inactive column belongs to \(\ker D\), so its
entries on each row group sum to zero. If \(d>1\) there is at least
one inactive column, proving \(d\) even. The column group signs and
the parity of \(f\) follow by transposition. These switches preserve
the row constancies just obtained. In particular the active blocks
are constant and define \(T\).

Let \(R,C\) have the normalized indicators of the active groups as
columns on the row and column sides. They are orthonormal bases of
\(\operatorname{im}D,\operatorname{im}D'\), respectively. The identities
\(DX=XD'\) and \(X^TD=D'X^T\) show that \(X\) carries
\(\operatorname{im}D'\) into \(\operatorname{im}D\) and their orthogonal
complements into one another, with row and column spaces in the
corresponding order. Its matrix on the active subspaces is
\[
                       R^TXC=\sqrt{df}\,T .
\]
Between paired row groups, the entries of \(D\) agree by the rank-one
statement and symmetry. If their common signed value is \(a_i\), the
corresponding off-diagonal entry of \(R^TDR\) is \(da_i\). The row Gram
of the compression thus has diagonal \(M=n/(df)\) and exactly one
nonzero off-diagonal entry \(a_i/f\) per row. The column Gram has
the same form with signed entries \(a'_j/d\). Write their defects
as \(B,B'\). In the \((i,j)\) entry of \(BT=TB'\) there is one term
on each side, both a matching coefficient times a sign of \(T\).
Consequently \(|a_i|/f=|a'_j|/d\) for every \(i,j\). This proves
the uniform assertion with \(t\) that common value.

By taking one row from each pair in \(T\) we get \(M/2\) mutually
orthogonal sign rows. Three orthogonal sign rows require a multiple
of four columns, by normalizing one row and counting the four sign
patterns of the remaining two. Hence \(M\ge6\) implies \(4\mid M\).
At \(M=2\) a nonempty matching requires two proportional rows, so
\(t=2\) and the compression is singular.

## Repair by substituting a smaller ordinary matrix

If \(H\) is an ordinary Hadamard matrix of order \(M\), then
\[
                  X+\sqrt{df}\,R(H-T)C^T
\]
is an ordinary Hadamard matrix of order \(n\), in the switched
coordinates. This just replaces the constants on the active blocks
by the entries of \(H\). The active Gram becomes \(dfM I=nI\). The
Gram on the complementary subspace was already \(nI\), and both
cross terms vanish by the two invariant-subspace relations above.
In particular a proper compression reduces repair to a strictly
smaller admissible order. When \(d=f=1\), it gives back the original
order. A prescribed set of one row from each matched pair can already
have no additional perpendicular sign row.
[Matching repair and its order-28 example](theta_determinant_gap.md#what-a-perfect-matching-gives-at-an-arbitrary-order)

At \(n\equiv4\pmod8\), if \(X\) is nonsingular, equality in the pair
product forces \(d=f=1\). Indeed \(M=2\) would make \(X\) singular,
whereas \(4\mid M\) makes \(df\) odd in \(n=Mdf\). Each of \(d,f\)
is either even or one.

## The Frobenius threshold with a prescribed modulus

Suppose every off-diagonal entry of **both** Gram matrices is divisible
by a positive integer \(q\). Put \(F=\|D\|_F^2=\|D'\|_F^2\). At a failure,
\[
 F\ge 2q^2\max(e_r,e_c)\ge q^2 n .
\]
Equality requires \(e_r=e_c=n/2\) and every edge magnitude on both
sides to be \(q\). The component counts now give \(d=f\), so
\[
                     n=Md^2,\qquad t=q/d .
\]
There is also an integrality condition \((M\pm t)/4\in\mathbb Z\).
To see it, use row and column signs and permutations on \(T\) to make
both matchings positive with the same exchange involution. Commutation
then writes \(T\) in two-by-two block form with diagonal blocks \(A\)
and off-diagonal blocks \(B\). The matrices \((A+B)/2,(A-B)/2\) are
ternary, have complementary supports, and have row squared lengths
\((M+t)/4,(M-t)/4\), respectively.

For \(q=8\), every failure has \(F\ge64n\). There are only three
possibilities at equality.

- \(d=1\). The defects are perfect matchings of magnitude eight.
- \(d=2\) and \(4\mid M=n/4\). Replacing the active two-by-two blocks
  by a Hadamard matrix of order \(n/4\), when one is available, repairs
  the entire order.
- \(M=2,d=4,n=32\). The matrix is singular and the replacement by
  \(H_2\) always works.

Indeed if \(4\mid M\), integrality gives \(4\mid t=8/d\), leaving
only \(d=1,2\). Otherwise \(M=t=2\). When \(n=4m\) with odd \(m\),
only the perfect matching is possible and its weighing matrices force
both \(m-2\) and \(m+2\) to be sums of two integer squares, for
\(m>2\). Thus at a density-one subset of odd parameters the alternative
is actually \(F=0\) or \(F\ge64n+128\), since \(F\) is a multiple of
128. These bounds concern the bilateral Gram congruences, which the
two finite-field sources satisfy.
[Arithmetic of the matching case](theta_determinant_gap.md#what-a-perfect-matching-gives-at-an-arbitrary-order)

## Eigenvalues shared by row and column components

The following bounds hold for every square sign matrix, with any number
of failed pairs. Let \(C\) be a row component of size \(k\) and let
\(D_C\) be its block of the row Gram defect. Count the column labels in
components whose column Gram defect has at least one nonzero eigenvalue
in common with \(D_C\), and call their number \(M(C)\). Then
\[
                     kM(C)\ge n\,\operatorname{rank}D_C .
\]
Indeed, let \(P_C\) project onto the image of \(D_C\), extended by zero
outside \(C\). From \(D X=X D'\), the transpose of \(X\) carries each
\(\lambda\)-eigenvector supported on \(C\) into the column defect's
\(\lambda\)-eigenspace, allowing the zero image. Thus \(P_C X\) vanishes
on columns outside the counted components. Each remaining column has
squared projection length at most \(k\), the squared length of its
restriction to \(C\). On the other hand,
\[
   \|P_C X\|_F^2=\operatorname{tr}\bigl(P_C(nI+D)\bigr)
                =n\,\operatorname{rank}D_C,
\]
since \(D_C\) has zero diagonal.

Suppose all row components have size at most \(K\) and all column
components have size at most \(L\). Every positive defect eigenvalue
\(\lambda\) then has multiplicity at least \(\lceil(n+\lambda)/(KL)\rceil\).
Choose a unit \(\lambda\)-eigenvector supported on one row component.
Its image under \(X^{\mathsf T}\) has squared length \(n+\lambda\), and
each entry has square at most \(K\). Its support must meet at least
\(\lceil(n+\lambda)/(KL)\rceil\) column components, each contributing
an independent \(\lambda\)-eigenvector. In particular, multiplicity at
most \(\lfloor n/(KL)\rfloor\) for every positive eigenvalue certifies
that \(X\) is Hadamard. A nonzero symmetric defect with trace zero would
have a positive eigenvalue, and \(n+\lambda>n\) makes the cutoff strict.

### Counting failures separately on coupled components

Take the nontrivial components of the row and column conflict graphs.
Join a row component \(A\) to a column component \(B\) when
\((DX)[A,B]\ne0\). All data defining this bipartite graph are integers.
An edge requires a common nonzero defect eigenvalue by \(DX=XD'\);
components with a repeated eigenvalue can still have a zero block.
Every active component meets an edge: its hollow, nonzero symmetric
defect has a positive eigenvalue, and \(X\) or \(X^{\mathsf T}\) maps
a corresponding eigenvector to one of nonzero norm.

For each connected component of this bipartite graph let \(R,C\)
be its full sets of row and column labels. Write \(r=|R|,c=|C|\),
and \(e_{r,g},e_{c,g}\) for its two edge counts in the *original*
conflict graphs. Then
\[
 2e_{r,g}\ge rn/c,\qquad 2e_{c,g}\ge cn/r,\qquad
 2\sqrt{e_{r,g}e_{c,g}}\ge n .
 \tag{1}
\]
In particular, if there are \(\ell\) components in the bipartite graph,
then \(e_r+e_c\ge2\sqrt{e_re_c}\ge\ell n\), by Cauchy–Schwarz.
The sets of labels on either axis are disjoint. This bound counts
failures between the original row or column labels, with no additional
symmetries of the input.

In fact, fix just one active row component \(A\), and let \(q_A\) count
the columns on which \((DX)[A,*]\) is nonzero. Every row of \(A\) has
at least \(\lceil n/q_A\rceil\) failed partners. To prove it, split
\(X=X_0+X_*\) according to singular values equal to \(\sqrt n\)
and the remaining singular values, respectively. The summand \(X_0\)
has operator norm at most \(\sqrt n\). The projector \(Q_A\) onto
\(\operatorname{im}D_A\), extended by zero off \(A\), kills \(X_0\).
On \(A\) the entries of \(X_*\) equal those of \(Q_A X\).
The block \(D_A\) is invertible on its image. Thus outside the
\(q_A\) columns, all entries of \(X[A,*]\) come from \(X_0\).
Call this rectangle \(B\). Its columns are perpendicular to
\(\operatorname{im}D_A\), so \(BB^{\mathsf T}\le n(I_A-Q_A)\).
The diagonal entries on the left are \(n-q_A\). Hence
\((Q_A)_{ii}\le q_A/n\). For \(y=De_i\ne0\), each squared coordinate
of \(y\) is at most \((q_A/n)\|y\|^2\); its support is precisely the
set of failed partners of \(i\). This proves the claim. Summing and
using \(q_A\le c\) gives the first bound in (1). Transposition gives
the second. The proof also works with \(A\) replaced by the entire
set \(R\) and \(q_A\) replaced by \(c\).

At equality \(2\sqrt{e_{r,g}e_{c,g}}=n\), every active row in \(R\)
has degree \(d=n/c\), and every active column in \(C\) has degree
\(f=n/r\). Write \(Q_R,Q_C\) for the two projectors onto the defect
images on those labels. On the support of each \(De_i\), equality
of the coordinate bounds forces \((Q_R)_{jj}=1/d\). The supports
cover \(R\), giving \(\operatorname{rank}Q_R=r/d=rc/n=M\).
Transposition gives \(\operatorname{rank}Q_C=M\). The matrix
\(Q_R X=X Q_C\) is supported on \(R\times C\). Indeed \(X_*\)
vanishes on each block where \(DX\) vanishes, by invertibility on
the defect images, and the two projections retain just its blocks
in this component. Its squared Frobenius norm equals
\(\operatorname{tr}(Q_R XX^{\mathsf T})=nM\), since the trace of
\(D[R,R]\) is zero. The rectangle \(X[R,C]\) has squared norm
\(rc=nM\); the other summand there is perpendicular to \(Q_R X\).
Thus the entire rectangle comes from these exceptional spaces.

The signed-indicator argument in the equality proof above now applies
within \(R,C\). On the \(d\) neighbors of each row, the vectors
\(Q_R e_j\) are collinear because the coordinate bound is saturated.
Distinct supports are equal or disjoint; symmetry and the zero diagonal
pair the resulting parts into complete bipartite graphs \(K_{d,d}\).
The same holds on columns with part size \(f\). The corresponding
signed indicators give orthonormal bases after normalization. Since
\(X[R,C]\) lies wholly in the two exceptional spaces, its entries are
constant on each pair of parts after sign switching. Its matrix in
these bases is \(\sqrt{df}\,T\) for a sign square \(T\) of order
\(M=n/(df)\). Replacing \(T\) by a Hadamard matrix of order \(M\),
whenever available, fixes this component and preserves all other
components and the original \(\sqrt n\) singular summand. Thus
different components at equality can be repaired independently.

One can also use the local bound without counting connected components
of the bipartite graph. If every imperfect output has at least
\(\rho n\) active rows and all \(q_A\le Q\), then
\(2e_r\ge \rho n^2/Q\) on failure. Consequently a row-pair failure
probability below \(\rho n/[Q(n-1)]\) suffices for existence under those
hypotheses, even when the bipartite graph is connected.

If the two defect spaces of an individual component both have dimension
two, the [rank-two rectangle test](gram_support_repair.md#rank-two-the-determinant-and-the-exact-test-for-a-rectangle-flip)
applies to this component's exceptional action. Its action on these two
planes is the same matrix \(M_{ij}\) as in that proof: intertwining the
two exchange involutions gives equal diagonal and equal off-diagonal
entries, whose squares sum to \(n\). Each coefficient still obeys the
bound from its rectangle of signs in \(X\). Thus, if \(\lambda\) is its
positive defect eigenvalue,
\(2\sqrt{e_{r,g}e_{c,g}}\ge n+\sqrt{n^2-\lambda^2}\).
Equality gives a rectangle flip affecting only this component, whether
or not other components have failed.

The order \(M\) is even since the row parts are paired. If \(d>1\),
then \(c<n\); every column outside \(C\) is perpendicular to the signed
indicators on the row parts. Its signed sum over each such part is zero,
forcing \(d\) even. Likewise \(f>1\) is even. With at least two coupled
components all \(r,c<n\), and any equality in (1) therefore requires
\(8\mid n\). In particular at \(n\equiv4\pmod8\) with \(\ell\ge2\),
\[
                         e_r+e_c\ge \ell(n+1).
\]
For a law that has at least \(L\ge2\) such components on every
imperfect output at these orders, the probability of a Hadamard
output is at least \(1-n(n-1)p/[L(n+1)]\). In particular
\(p\le L/(n-1)\) is sufficient. At general orders with at least \(L\)
components on failures, \(p<L/(n-1)\) suffices by (1). Constructing
such a law with the required pair rate at all large orders is open.

### Taking successful rectangles from different draws

Draws can be combined when their variable parts act between the same
subspaces. This allows successful rectangles to be retained even if
every draw contains a failure elsewhere.

Fix pairwise disjoint row sets \(R_1,\ldots,R_L\) and pairwise disjoint
column sets \(C_1,\ldots,C_L\). Let \(P_g,Q_g\) be orthogonal projectors
supported on \(R_g,C_g\), respectively, of equal rank within each pair.
Fix a real matrix \(A\) satisfying
\[
 AA^{\mathsf T}=n(I-\textstyle\sum_gP_g),\qquad
 A^{\mathsf T}A=n(I-\textstyle\sum_gQ_g).
\]
Suppose a sampler gives sign squares of the form
\[
              X=A+\sum_g Z_g,\qquad Z_g=P_gZ_gQ_g .
\]
The choices in the same draw may be dependent. Blocks from different
draws can be assembled into a sign square since each variable entry
belongs to just one rectangle. The Gram errors are direct sums, with
blocks \(Z_gZ_g^{\mathsf T}-nP_g\) and \(Z_g^{\mathsf T}Z_g-nQ_g\).
The cross terms vanish since \(A^{\mathsf T}P_g=AQ_g=0\).

Call a rectangle successful if its Gram error is zero on both axes.
Write \(e_{r,g},e_{c,g}\) for the failed pair counts in its fixed row
and column sets. Every nonzero coupled component of the preceding
proof belongs to one of these rectangles. Indeed, the defects are
block diagonal, and \(DX\) on \(R_g\) is supported on \(C_g\).
Thus a failed rectangle has \(2\sqrt{e_{r,g}e_{c,g}}\ge n\). Put
\[
 b_g=\min\!\left(1,\frac{2}{n}
                \sqrt{\mathbb E e_{r,g}\,\mathbb E e_{c,g}}\right).
\]
Cauchy–Schwarz bounds the probability this rectangle fails by \(b_g\).
In independent draws of whole squares retain a successful block for
each \(g\) as soon as one appears. After \(t\) draws the probability
of recovering a Hadamard matrix is at least \(1-\sum_g b_g^t\), by the
union bound. Each local test uses the original integer Gram entries.
Assembly amounts to copying the retained sign rectangles into one
square. In particular \(b_g<1\) for every \(g\) proves existence.

If the expected total failure count is the same on each of the \(L\)
rectangles, then \(b_g\le(n-1)p_n/L\). A strict mixed estimate
\(p_n<L/(n-1)\) suffices in this model. A single failed rectangle in
an imperfect draw is allowed.

There is a size constraint. For a draw put
\(u=\operatorname{rank}(XX^{\mathsf T}-nI)\). The local projector bound,
summed over the actual coupled components in each fixed rectangle,
gives \(u\le n^{-1}\sum_g |R_g|\,|C_g|\). In particular, if all row
sets have the same size and all column sets have the same size, then
\(u\le n/L\) in every draw. The
[construction with a repeated nearby singular value](crt_pair_spectral_concentration.md)
has \(u=n-o(n)\), excluding even two such equal rectangles. The
[exact-scale construction](exact_bulk_singular_values.md) has
\(u\le n^{3/4+o(1)}\). This meets the necessary rank bound even
for \(L=(\log n)^K\) with any fixed \(K\). For the original choices of widths, the
[lower bound for every crop](exact_bulk_crop_obstruction.md) rules out
certifying splicing there by the marginal pair counts. A
[different construction](exact_bulk_cubic_balance.md) lowers the rank
bound to \(O(n^{2/3})\) and isolates the remaining border equations.
For these widths an exact completion also requires changing the leading
square.

The number of rectangles capable of failing is at most
\(\sqrt{n/2}\). In a draw where a particular rectangle fails, its
defect is nonzero, symmetric and traceless, hence of rank at least
two. The local projector bound gives \(|R_g|\,|C_g|\ge2n\)
for that rectangle. Sum the square roots over all such rectangles
and use Cauchy–Schwarz and disjointness on the two axes.

## Four-cycles near the minimum pair count

Let \(X\) be a symmetric sign square of order \(n\). Join two labels
when their rows have nonzero inner product. Write \(e\) for the number
of edges and \(C_4\) for the number of unoriented simple four-cycles,
including cycles with a chord. If at least one row is orthogonal to all
the others, then every non-Hadamard \(X\) satisfies
\[
                         3e+4C_4\ \ge\ 2n .
\]
Thus a failure with a clean row and no four-cycle has at least \(2n/3\)
bad pairs. A failure with a clean row and \(e=n/2+u\) has at least
\(n/8-3u/4\) four-cycles.

Let \(R\) be the set of active labels, \(r=|R|\), and \(N(i)\) the
neighbors of \(i\). We have \(0<r<n\). Put \(D=X^2-nI\) and let \(P\)
project orthogonally off the clean columns. They are mutually orthogonal
sign columns of squared length \(n\), so \(P_{jj}=r/n\). They lie in
\(\ker D\) because \(DX=XD\) and their labels index zero columns of
\(D\). Thus \(PDe_i=De_i\). Every nonzero \(v\) in the image of \(P\)
satisfies \(|v_j|^2\le(r/n)\|v\|^2\), so every active degree
\(d_i=|N(i)|\) is at least two.

Fix \(j\in R\) and let \(L_j=\max_{s\ne j}|N(j)\cap N(s)|\). For
each \(i\in N(j)\), put \(u_i=De_i/D_{ji}\) and \(a_i=\|u_i-e_j\|^2\).
The coordinate \((u_i)_j\) equals one, and \(a_i>0\) since \(d_i\ge2\).
Set \(T_j=\sum_{i\in N(j)}1/a_i\). The vector \(v=\sum_i u_i/a_i\)
lies in the image of \(P\) and \(v_j=T_j\). At each other coordinate
at most \(L_j\) summands are nonzero. Cauchy–Schwarz there and summation
over those coordinates give
\[
  \|v-T_je_j\|^2\le L_j\sum_i a_i/a_i^2=L_jT_j,\qquad
  \frac{T_j}{T_j+L_j}\le\frac{|v_j|^2}{\|v\|^2}\le\frac rn .
\]
Also \(L_j\le 1+\sum_{s\ne j}\binom{|N(j)\cap N(s)|}{2}\). Each
four-cycle is counted four times as \((j,s)\) runs over ordered pairs
of opposite vertices. Hence
\[
                 \sum_{j\in R} T_j\le \frac{r}{n-r}(r+4C_4).
\]

For fixed \(i\in R\), the fractions
\(p_{ij}=D_{ji}^2/\|De_i\|^2\) sum to one over its neighbors. Their
contributions to the preceding sum are \(p_{ij}/(1-p_{ij})\).
Convexity of \(p/(1-p)\) gives a sum at least \(d_i/(d_i-1)\) for
this \(i\). Convexity of \(x/(x-1)\) on \(x>1\) now gives
\(\sum_jT_j\ge rd/(d-1)\), where \(d=2e/r\ge2\). Combining the bounds,
\[
             4C_4\ge \frac{nd}{d-1}
                    -\frac{2e(2d-1)}{d(d-1)} .
\]
The right side exceeds or equals \(2n-3e\). Their difference is
\((d-2)(e(3d-1)/d-n)/(d-1)\), which is nonnegative by the general
bound \(e\ge n/2\). [Pair-count bound](gram_pair_threshold.md)

For a sampler of symmetric sign squares, suppose every non-Hadamard
output has a clean label with probability one. The label may depend on
the output. Since both graph counts vanish at a Hadamard output,
\[
        \Pr(X\text{ is Hadamard})\ge 1-\frac{3\mathbb E e+4\mathbb E C_4}{2n} .
\]
If these failures are also four-cycle free, let \(p\) be the probability
that a uniformly chosen unordered pair of distinct rows fails, averaging
over the sampler. Then \(\mathbb E e=\binom n2p\) and
\(\Pr(X\text{ is Hadamard})\ge1-3(n-1)p/4\). A strict upper bound
\(p<4/(3(n-1))\) would therefore prove existence at that order for such
a sampler.

## The regular binary design energy

For the original regular binary problem let \(G\) have size \(4m-1\)
and row and column sums \(2m-1\). Border \(2G-J\) by an all-one row
and column to obtain \(X\). Then \(X\) has a fixed row and column
perpendicular to all the others. Both Gram defects are divisible by
four, and
\[
 E=\|GG^T-mI-(m-1)J\|_F^2=F/16 .
\]
Consequently \(E=0\) or \(E\ge4m\). At \(n=4m\ge12\) we have
\[
                       E=0\quad\text{or}\quad E\ge4m+4 .
\]
Indeed equality at \(F=16n\) would have \(t=4/d\). For \(4\mid M\)
this requires \(d=1\), contradicting the isolated base row. For
\(M=2\) it gives \(d=2,n=8\). Finally \(K=D/4\) is integral and
hollow, and its row sums vanish because \(X^T\mathbf1=ne_1\) and
\(Xe_1=\mathbf1\). Hence \(\sum_{i<j}K_{ij}=0\) and
\(\sum_{i<j}K_{ij}^2\) is even. Thus \(E=2\sum_{i<j}K_{ij}^2\) is
a multiple of four. The stronger modulus-eight threshold applies to
this problem only when both additional divisibilities have been checked.

The [exact controls](../tests/test_gram_pair_equality.py) check a
two-by-two block repair, the order-32 singular case, and the values
\(E=8\) at order eight and \(E=16\) at order twelve.
