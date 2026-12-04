# Quaternion blocks and the mixed pair bound

Let \(n=4m\). Form an \(m\)-square quaternion matrix whose entries
have all four real coefficients in \(\{-1,1\}\). Replace each entry
by its real matrix of left multiplication in the basis \(1,i,j,k\),
producing an ordinary sign square \(X\) of order \(n\). Write \(e_r,e_c\)
for its numbers of nonorthogonal unordered pairs of distinct rows and
columns. If \(m\) is odd, then
\[
                  X X^{\mathsf T}=nI \quad\text{or}\quad
                  e_r+e_c\ge n+4 .
\]
At every sufficiently large multiple of four, the family contains a
nonsingular square with pair failure probability
\((\log n)^{6+o(1)}/n\) as an upper bound on each axis.

## Counting the failed pairs

For a quaternion \(q\), write \(L(q)\) for its real left multiplication
matrix. Then \(L(q)L(t)=L(qt)\) and \(L(q)^{\mathsf T}=L(\bar q)\).
For \(q=a+bi+cj+dk\) our convention gives
\[
 L(q)=\begin{pmatrix}
 a&-b&-c&-d\\ b&a&-d&c\\ c&d&a&-b\\ d&-c&b&a
 \end{pmatrix}.
\]
Consequently the two real Grams of \(X\) represent the corresponding
quaternion Grams. Each diagonal block is \(nI_4\). Each nonzero real
component in an off-diagonal quaternion occurs in four entries of its
real block. Counting each pair of four-row groups once, and doing the
same for columns, gives \(4\mid e_r\) and \(4\mid e_c\).

At a failure the [two-axis bound](gram_pair_threshold.md) gives
\(e_re_c\ge n^2/4\). A sum of \(n\) would require
\(e_r=e_c=n/2\). For odd \(m\), this number is \(2\bmod4\), which
proves the gap. If \(p=\mathbb E(e_r+e_c)/(n(n-1))\) under any
law on these arrays, then
\[
       \Pr(X X^{\mathsf T}=nI)\ \ge\ 1-\frac{n(n-1)}{n+4}\,p .
\]
In particular \(p\le1/(n-1)\) would give success probability at least
\(4/(n+4)\). The bound in the construction below still exceeds this
threshold.

## Why the signs in the translation action matter

Suppose a group acts on the rows and columns by ordinary permutations,
with \(X_{gi,gj}=X_{ij}\). An invertible \(X\) identifies the two
spaces of vectors constant on each orbit. Let their common dimension
be \(k\), and write \(r_i,c_j\) for the corresponding orbit sizes.
In the bases of orbit indicators, the restriction of \(X\) is an
integer matrix \(M\): its \(ij\) entry is the sum on column orbit
\(j\) in any one row of row orbit \(i\). If \(X\) is Hadamard, it
follows that
\[
 M^{\mathsf T}\operatorname{diag}(r_i)M
       =n\operatorname{diag}(c_j),\qquad
 (\det M)^2\prod_i r_i=n^k\prod_j c_j .
\]
With equal orbit-size lists and odd \(k\), the order \(n\) must be
a square. In particular a common **unsigned**, free Klein translation
on both axes has \(k=m\) orbits of size four. At odd nonsquare \(m\),
no choice of the entries with that symmetry can give a Hadamard
matrix of order \(4m\). This includes fillings with completely
arbitrary four-by-four Klein-developed blocks.

The matrices \(L(q)\) above commute instead with **signed** right
multiplication by quaternion units. In particular right multiplication
by \(-1\) acts as \(-I\), so this representation has no nonzero
fixed vectors. The orbit-indicator determinant condition does not
restrict its orders. The entry and Gram conditions for this signed
action still have to be met.

## Compatible Hadamard blocks

For a set \(I\) of odd coordinate groups let \(G_I\) be their product,
and let \(A_I(z)\) be the real two-by-two sign table at \(z\in G_I\)
in the compatible difference-set construction. Use its four entries
in row-major order as the coefficients of \(q_I(z)\). Define \(H_I\)
as the real block matrix with block \(L(q_I(y-x))\) at \(x,y\in G_I\).
[Source tables and their Fourier identities](crt_pair_probability.md#hadamard-matrices-with-compatible-coordinate-sums)
· [Muzychuk and Xiang, Section 3](https://arxiv.org/abs/math/0501026)

Write \(s=\sqrt{|G_I|}\). The unnormalized odd-coordinate transform
of \(A_I\) at zero is \(s\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\).
At each nonzero character it is one real signed matrix unit times
\(2s\). Thus in every character space the four transformed
coefficients form a **real** quaternion \(q\) of squared norm
\(4|G_I|\). The Fourier block \(L(q)\) has both Grams equal to
\(4|G_I|I_4\). Taking the inverse transform proves that \(H_I\)
is a real Hadamard matrix of order \(4|G_I|\). The empty coordinate
list uses the same zero-character formula. The calculation uses the
real signs of the transforms before applying the quaternion norm.

Summing \(A_I\) over one odd coordinate of size \(p\) gives
\(\sqrt p\, A_{I\setminus\{j\}}\). This holds coefficient by
coefficient and commutes with \(L\). Hence the same deletion formula
holds for each quaternion block, and for its transpose.

## The square at a prescribed width

Use the [nested CRT width decomposition](crt_nested_pair_bound.md#how-to-choose-the-sizes).
Write \(L_0\) for the full odd spatial size. A type \(\alpha\) omits
coordinates of total product \(d_\alpha\), and has \(a_\alpha\) copies
of \(4L_0/d_\alpha\) labels. Their total size is \(n\). Between two
copies use \(H_I\) on the odd coordinates their types both retain,
repeating on private coordinates. Multiply by one real sign for the
pair of copies. Keep the four coefficient labels together throughout.

Take two rows and sum their inner product over one opposite copy.
A coordinate used in just one factor sums out by the deletion
formula. A coordinate used in neither contributes its cardinality.
The remaining sum contracts two rows of the same smaller \(H_I\).
It vanishes unless the four-valued labels and every common retained
coordinate agree. For two columns the same summation contracts two
columns of \(H_I\). Thus the support estimate is identical on each
axis. If \(Q=\sum_\alpha d_\alpha\) and \(\bar d\) is the mean of
\(d_\alpha\) weighted by the number of physical labels, the union
bound over opposite types gives \(p_r,p_c\le n\bar d^2Q/(4(n-1)L_0)\).
The cited widths give \(\bar d=O(1)\) and
\(Q/L_0=O((\log n)^6(\log\log n)^8/(n(\log\log\log n)^2))\).

For nonsingularity use the same copy signs as in the
[invertible block construction](crt_nested_pair_bound.md#choosing-invertible-blocks-with-an-exact-pair-count).
Within type \(\alpha\) its copy matrix \(C_\alpha\) is invertible with
\(\mathbf1^{\mathsf T} C_\alpha^{-1}\mathbf1=0\), and between types
all copy signs are positive. The diagonal type blocks make an
invertible block diagonal matrix \(D\), since each is the tensor
product of \(C_\alpha\) with a Hadamard matrix. If \(E=X-D\), every
term in \(ED^{-1}E\) contains the zero copy contraction above. Hence
\(X^{-1}=D^{-1}-D^{-1}ED^{-1}\).

The same construction forces failures relative to any one of its
rows. Change only a retained odd coordinate \(j\), keeping the copy
and four-valued labels fixed. The corresponding two rows agree on
every opposite copy omitting \(j\), and they are perpendicular on
every copy retaining \(j\). Their global inner product is positive.
The displayed width schedule has an opposite copy omitting every
odd coordinate. Thus the schedule establishes an upper bound on
nonzero inner products; satisfying the strict stopping estimate
requires other choices.

## A parity restriction for odd \(m\)

In each quaternion entry record the parity of the number of minus
signs. For any two entries \(u,v\), \(u\bar v/4\) is a unit
quaternion. If their parities agree, its four real coefficients are
integers, so it is a signed basis unit. If they differ, each
coefficient is \(+1/2\) or \(-1/2\). Indeed the four numerators
are inner products of the signs of \(u\) with permutations of the
signs of \(v\), with an even number of sign switches in each. Their
values are therefore all congruent modulo four.

For a pair of quaternion rows, an odd number of disagreements
between their parity words makes all four components of the
normalized inner product half-integral. Zero disagreements gives
a sum of \(m\) signed basis units, which cannot vanish when \(m\)
is odd. Thus in a full matrix the \(m\) parity words are distinct
and have the same weight parity. Conjugating the first factor
instead proves the column assertion from the same component
calculation.

One can prescribe the entire semisimple residue at two before
choosing the signs. Let \(B\) be the binary \(m\)-square of parity
bits and \(J\) the all-one matrix. The residue Gram is correct on
both axes exactly when
\[
                B=U\ \text{or}\ B=U+J,\qquad
                U U^{\mathsf T}=I\quad\text{over }\mathbb F_2 .
\]

To verify this, put \(w=(1+i+j+k)/2\) in the Hurwitz integer ring
with additive basis \(1,i,j,w\), and choose \(\omega^2=\omega+1\)
in \(\mathbb F_4\). Reduction sends \(i,j,k\) to \(1\) and \(w\)
to \(\omega\). This defines a ring homomorphism: \(k=2w-1-i-j\),
\(w^2=w-1\), and multiplying \(w\) on either side by \(i\) or
\(j\) changes \(w\) by a sum of two signed basis units from
\(\{1,i,j,k\}\). These identities check multiplication on the
additive basis. Conjugation sends \(w\) to \(1-w\), hence becomes
the field involution. Each normalized quaternion entry is \(w\)
minus the basis units in its negative positions. The reduced matrix
is therefore \(Y=\omega J+B\).

For row-parity vector \(r=B\mathbf1\), the \(i,j\) entry of
\(YY^*\) is
\[
       (BB^{\mathsf T})_{ij}+1+\omega^2 r_i+\omega r_j .
\]
If \(YY^*=I\), the coefficient of \(\omega\) makes every \(r_i\)
the same bit \(t\). The scalar part then gives
\(BB^{\mathsf T}=I+(1+t)J\). For \(t=1\) this makes \(B\)
orthogonal. For \(t=0\) use \(m\) odd and \(BJ=0\) to get
\((B+J)(B+J)^{\mathsf T}=I\). Conversely a binary orthogonal
square has every row of odd weight, and complementing it makes
every row even. Substitution in the displayed formula proves
\(YY^*=I\) in both cases, hence \(Y^*Y=I\) as well.

This gives a family of admissible parity patterns at every odd
\(m\). After choosing \(U\) and one of the two complements, eight
sign quaternions remain at each entry. All exact quaternionic
solutions occur among these choices. For this family every
off-diagonal entry of the normalized quaternion Gram belongs
to the reduction kernel. This kernel consists of the integral
quaternions with even coefficient sum, as one sees in the basis
\(1,i,j,w\). A Gram block with just one nonzero coefficient thus
has that coefficient divisible by eight in the unnormalized real
Gram. The exact orthogonality of the normalized Gram over the
Hurwitz integers still requires proof.

The nested upper bound above uses real signs between copies. A sign
change preserves the parity bit of a four-sign quaternion. Two rows
from the same type and spatial position in different copies
therefore have identical parity words in \(B\). This rules out a
unitary residue for that width schedule when \(m\) is odd. The
polylogarithmic factor over \(1/n\) has not been obtained with the
prescribed residue. A [different construction](quaternion_parity_pair_bound.md)
gives \(B=I_m\), four clean rows, four clean columns,
and \(p_r,p_c=O(n^{-12/25})\) at every sufficiently large odd \(m\).

In fact the fixed parity pattern of these copies forces a growing
number of failed partners on average, even if the eight possible
quaternions at each site are chosen freely. There are at most
\[
             r=\sum_\alpha L_0/d_\alpha=O(L_0)
\]
distinct parity rows, and the same bound holds for columns. The
nested types omit either nothing, one auxiliary coordinate, or one
primary and one auxiliary coordinate. The sums of reciprocal omitted
single-coordinate sizes are bounded by the convergent sum of fourth
powers of reciprocal primes, including the one tuning factor.
If the multiplicities of the distinct parity rows are \(b_i\), there
are at least \(m(m/r-1)/2\) equal unordered pairs by Cauchy's
inequality. Each such pair forces at least four failed real row
pairs at odd \(m\). Applying the same count to columns gives
\[
                  (n-1)p \ \ge\ m/r-1 .
\]
Here \(m/L_0\) tends to infinity by the width choice. In particular
resampling signs while preserving these parities cannot reach the
stopping threshold.

Nor can the rank obstruction be removed by toggling an arbitrary
parity bit on each block between full physical copies. A binary
matrix of such changes has rank at most the number of copies,
\(O((\log n)^{O(1)})\), since its rows are constant within each
copy as functions of the column label. The original parity matrix
has rank at most \(r\), as does its global complement by the same
row count. Thus a further change to reach a binary orthogonal
matrix must have rank at least \(m-O(L_0)-(\log n)^{O(1)}
=m-o(m)\). It must alter entries in that many quaternion rows and
columns.

Starting from a binary orthogonal pattern avoids this obstruction.
If its eight allowed signs at each site are then drawn independently
and uniformly, the mixed pair failure is \(1-O(m^{-1/2})\),
uniformly in the chosen pattern. For a pair of distinct quaternion
rows the normalized product at a same-parity site is uniform on the
eight signed coordinate units. At an opposite-parity site any one
coordinate is an unbiased sign divided by two. These assertions
follow by multiplying the eight half-units of each parity by a fixed
half-unit from the other factor; multiplication permutes the eight
members of the resulting coset. Products at different sites are
independent. At least half the sites belong to one of the two types.
For the half-sign type the largest point probability of a chosen
coordinate sum is \(O(m^{-1/2})\) by the central binomial estimate.
For the coordinate-unit type the number of nonzero terms is binomial
with success probability \(1/4\). Except with exponentially small
probability it is of order \(m\), and conditioning on that count gives
the same estimate. Condition on the other type before applying either
bound. The column calculation is identical, and the proportion of
pairs within a single group of four is \(O(1/m)\). Thus obtaining
the required concentration on zero inner products also requires
dependence among the choices at different sites.

## Which column signs can complete four fixed blocks?

Fix four \(m\times m\) sign matrices \(A_0,\ldots,A_3\), with
\(v_{ri}\) denoting column \(i\) of \(A_r\). Suppose
\(\sum_r A_rA_r^{\mathsf T}=4mI_m\). Each column in each block can
be multiplied by a sign without changing this sum. We ask whether
those changes make the quaternion array above a Hadamard matrix.
The grouping, the order of the columns and their entries are fixed.

Use the group \(G=\{\pm1\}^4/\{\pm(1,1,1,1)\}\), with componentwise
multiplication. A sign assignment chooses one \(g_i\in G\) per
column. Reversing all four signs at \(i\) reverses a whole quaternion
column and preserves orthogonality. For each \(i<j\) compute
\[
 d_r(i,j)=\langle v_{ri},v_{rj}\rangle,\qquad
 K_{ij}=\{w\in G:\ \textstyle\sum_r w_r d_r(i,j)=0\}.
\]
The scalar part of the right Gram has zero off-diagonal entries
exactly when \(g_i g_j\in K_{ij}\) for every pair. Equivalently,
the edges of the complete graph must admit labels \(w_{ij}\in K_{ij}\)
whose product on every triangle is the identity. An assignment gives
these labels, and conversely one recovers an assignment by setting
\(g_1=1,\ g_j=w_{1j}\) in the scalar test.

There is also an exact test for the full quaternion Gram. At edge
\((i,j)\) retain the pairs \((g_i,g_j)\in G^2\) for which
\[
 \sum_{r,t=0}^3(g_i)_r(g_j)_t
       \langle v_{ri},v_{tj}\rangle\,\bar e_r e_t=0,
       \qquad (e_0,e_1,e_2,e_3)=(1,i_{\mathbb H},j_{\mathbb H},k_{\mathbb H}).
\]
Either representative of each projective sign vector gives the same
zero test. The four-block completion exists exactly when one vertex
assignment satisfies these edge conditions. The displayed sum is the
quaternion inner product of the two signed columns, and every diagonal
entry of the right Gram is already \(4m\).

For odd \(m\), all four \(d_r(i,j)\) are odd. The set \(K_{ij}\) is
empty unless their four absolute values can be partitioned into two
equal sums. At most six of the sixteen sign choices realize such a
partition, since subsets of four positive weights with the same sum
form an antichain. Thus \(|K_{ij}|\le3\). With all individual signs
chosen independently and fairly, the scalar tests on the edges
\((1,j)\) are independent conditional on \(g_1\). The chance of a full
completion is at most \((3/8)^{m-1}\).

**At every sufficiently large odd \(m\), there are blocks with the
stated left Gram for which \(K_{12}\) is empty.** Start with
\(R=\lfloor3m/2\rfloor+1\) orthogonal sign rows of length \(4m\),
which exist by the near-half bound. Normalize their first row to
all plus signs. At a uniform column, two distinct remaining rows
give independent fair signs by their orthogonality to one another
and to the first row. [Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

Choose eight columns independently and uniformly and arrange them as
four pairs. At each nonfirst row, take the four within-pair products
to obtain its type \(z\in\{\pm1\}^4\). These types are uniform and
pairwise independent across rows. Each of their sixteen counts
therefore has mean \((R-1)/16\) and variance \(O(R)\). Chebyshev's
inequality gives a choice with all counts within \(R^{2/3}\) of
their means and all eight columns distinct, since the collision
probability is \(O(1/m)\).

Select exactly \(m\) rows, taking \(m(1+z_1/4)/16+O(1)\) of each
type. Round down first and distribute the remainder. These numbers
fit the available counts for large \(m\), since \(5m/64<(R-1)/16-O(R^{2/3})\).
Place each chosen column pair in positions one and two of its own
block and distribute the remaining columns to fill the four blocks.
The retained rows still have Gram \(4mI_m\). The four pairwise column
inner products are \(m/4+O(1),O(1),O(1),O(1)\), by summing the
selected type counts against their respective signs. The first
absolute value exceeds the sum of the other three, proving the claim.
This rules out a universal completion by independent column signs
for an arbitrary fixed grouping of complementary blocks.
