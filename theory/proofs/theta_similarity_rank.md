# The rank cost of passing from an integer similarity to a Hadamard matrix

Fix \(n=4m\) and an integer matrix \(G\) with
\(GG^{\mathsf T}=mI_n\). If \(H\) is Hadamard, the orthogonal map
taking \(G\) to \(H/2\) is
\(R=HG^{\mathsf T}/(2m)\). Every such map moves a subspace of
dimension at least \(m\). There is a converse rank test that starts
with \(G\) and a candidate sign matrix, without having to assume an
ordinary solution. [The two similarity sectors](theta_checkerboard_similitudes.md)

## An exact nonnegative defect

For any sign matrix \(Y\) write \(K=2G-Y\), let \(r\) be its real rank,
and let \(P\) be the orthogonal projection onto its column space.
With the entrywise inner product one has
\[
 \|K-4PG\|_F^2
       =16m\left(r-\frac n2+\frac{\langle G,Y\rangle}{4m}\right).
 \tag{1}
\]
Indeed \(PK=K\), \(\|PG\|_F^2=mr\), \(\|Y\|_F^2=n^2\) and
\(\|G\|_F^2=nm\). Substituting these in the squared distance gives (1).
At equality \(Y=2(I-2P)G\), so \(YY^{\mathsf T}=4mI_n\).
An ordinary \(Y\) can also arise from an orthogonal map that is not an
involution. Equation (1) singles out the cases where the map is the
reflection through the perpendicular of a whole subspace.

For every \(m\), choose four integers of squared sum \(m\). Repeat
their quaternion left-multiplication matrix in \(m\) diagonal blocks
to obtain \(G\). Let \(s\) be the sum of their absolute values.
If \(Y\) agrees with the signs of \(G\) on its support, then
\(\langle G,Y\rangle=ns\). There are at most four prescribed signs
per row. In this family the integer rank satisfies
\[
                  r\ge 2m-s .
\]
A candidate at this rank is Hadamard. For a random candidate in the
same family, \(\Pr(Y\text{ is Hadamard})\ge1-(\mathbb Er-(2m-s))\),
by the unit gap between integer ranks. No estimate here places the
mean within that gap.

For an actual Hadamard endpoint \(H\),
\(r=\operatorname{rank}(I-R)\). With
\(\|G\|_1=\sum_{ij}|G_{ij}|\), (1) gives
\[
             r\ge \frac n2-\frac{\|G\|_1}{4m}\ge\frac n4 .
\]
The last inequality uses \(|a|\le a^2\) for integers. It holds after
any signed row and column permutations and for every choice of \(G\),
including one chosen with knowledge of \(H\). If each row of \(G\)
has at most \(b\) nonzero entries, Cauchy–Schwarz improves the first
bound to \(r\ge n/2-(n/4)\sqrt{b/m}\). In particular, the quaternion
start needs at least \(n/2-2\sqrt m\) moved dimensions. A product
of \(t\) one-dimensional reflections has displacement rank at most
\(t\), by the rank inequality for a product minus the identity.

## The sharp case and a global construction

Equality \(r=m\) requires \(G\) to be a weighing matrix: its entries
lie in \(\{0,\pm1\}\). It also requires \(H\) to agree with \(G\) on
every nonzero entry. Then \(K=2G-H\) is itself a sign filling of the
zeros of \(G\). Conversely, given any such weighing matrix, take
*any* sign filling \(K\) of it and put \(Y=2G-K\). Formula (1) becomes
\[
                 \|K-4PG\|_F^2=16m(r-m).
\]
Thus a filling of rank \(m\) already proves that \(Y\) is Hadamard.

Equivalently consider the real symmetric matrices satisfying
\(0\preceq P\preceq I_n\), \(\operatorname{tr}P=m\) and
\(|(4PG)_{ij}|\le1\) for all \(i,j\). The matrix \(I_n/4\) satisfies
these conditions. Set \(K=4PG\). Since
\(\langle K,G\rangle=4m\operatorname{tr}P=nm\), each of the \(nm\)
support entries of \(K\) has the prescribed sign. Moreover
\[
        \sum_{G_{ij}=0}(1-K_{ij}^2)=16m\operatorname{tr}(P-P^2).
\]
A projection in this set therefore supplies all missing signs.

The bound is sharp for every doubled Hadamard order. Given a
Hadamard matrix \(A\) of order \(2m\), replace each pair of its rows
by their half-sum and half-difference. The resulting \(W\) has
entries \(0,\pm1\), Gram \(mI_{2m}\), and complementary supports
within each pair. Set \(G=\operatorname{diag}(W,W)\). Group matching
pairs from the two copies into quadruples. Every quadruple contains
exactly one nonzero entry in each column. Apply \(I_4-J_4/2\) on
each quadruple: its columns are half-signs, so twice the result is
Hadamard. Each block moves one dimension, giving \(r=m\). Doubling
the Sylvester orders gives arbitrarily large examples.

## What changes at odd parameters

For odd \(m>1\), the quadruple support partition just used is
impossible. Modulo two the weighing matrix is orthogonal and
\(G^{\mathsf T}\mathbf1=\mathbf1\). Four rows partitioning the
columns would give \(G^{\mathsf T}b=\mathbf1\) for their indicator,
forcing \(b=\mathbf1\).

More generally, in any crossing at odd \(m\), write
\(K=2G-H\). Two equal rows of \(K\) imply
\(G_i-G_j=(H_i-H_j)/2\). On the \(2m\) coordinates where the two
Hadamard rows differ, the two integer entries use at least one unit
of squared norm each pair. Their total squared norm is exactly
\(2m\). Thus on each of those coordinates precisely one entry is a
sign, and both rows vanish elsewhere. The same argument applies to
opposite rows after changing a row sign. Four antipodally identical
rows of \(K\) would therefore have four disjoint flat supports in
\(G\), which the preceding binary argument excludes even for an
integer \(G\) (its row and column sums are still odd). Transposition
gives the same restriction on columns.

At \(n=12\) this proves that \(r=3\) is impossible. At equality
\(K\) would have sign entries and rank three. Restriction to three
independent coordinate positions is injective on its row space, so
there are at most four antipodal row directions. Each has multiplicity
at most three, forcing four triple directions, and likewise for the
columns. After signed permutations, \(K=B\otimes J_3\) for an
integral four-by-four sign matrix \(B\). But \(K=4PG\) has nonzero
squared singular values \(16m=48\). Thus \(BB^{\mathsf T}\) would
have eigenvalue \(48/9=16/3\), impossible for an integer matrix.

Rank four does occur. Here are exact controls using the Paley sign
matrix whose row exponent masks are
\((1477,907,1814,1581,1115,183,366,732,1464,881,1762,0)\),
with bit zero the first column. Keep the signs of that matrix on
the row supports in the middle column below and negate the supported
signs indicated in the last column. All remaining entries of \(G\)
are zero.

| \(r\) | Support masks | Sign reversal masks |
|---:|---|---|
| 4 | 7,131,552,3088,2128,3136,1104,296,134,133,800,776 | all zero |
| 5 | 7,11,2192,3088,608,832,352,1168,13,14,800,3200 | 0,0,0,0,576,832,64,1024,4,6,0,3072 |

Direct integer multiplication gives \(GG^{\mathsf T}=3I_{12}\) in
both rows, and rational elimination on \(2G-H\) gives the indicated
ranks. The first example realizes the minimum. The second has
\(HG^{\mathsf T}=GH^{\mathsf T}\) and \(\langle G,H\rangle=12\),
so (1) vanishes at rank five. Thus relaxing agreement on the support
can reach an ordinary endpoint by an involution at this odd order.
A zero-defect construction for every sufficiently large order
remains open.
