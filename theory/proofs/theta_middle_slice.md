# What a random permutation between two finite-field lifts does

Let \(n\equiv4\pmod8\), \(n\ge12\), and use the binary isometry source
on \(V=\mathbf1^\perp/\langle\mathbf1\rangle\) with
\(Q(x)=\mathrm{wt}(x)/2\bmod2\). Let \(\mathcal R\) be the classes of the
\(\binom n2\) coordinate pairs and \(\mathcal B\) the classes of words of
weight \(n/2\). A row pair of the sign square for \(g\in O(V)\) is
orthogonal precisely when its root lands in \(\mathcal B\). The
correspondence on the column side uses \(g^{-1}\).
[Finite-field source](normalized_theta_kernels.md)

Fix two arbitrary binary isometries \(g,h\). Define
\[
 \alpha=\Pr_{a\in\mathcal R}(ga\in\mathcal B),\qquad
 \beta=\Pr_{a\in\mathcal R}(h^{-1}a\in\mathcal B).
\]
With a uniform independent permutation \(\pi\) of the coordinates,
the fraction of row pairs that fail after composition satisfies
\[
 \Pr_{a,\pi}(h\pi ga\notin\mathcal B)\ \ge \frac{\alpha\beta^2(1-(n-1)u_n)^2}{6-8/n},\qquad
 u_n=\binom{n/2}{n/4}\big/\binom{n}{n/2}.                 \tag{1}
\]
Here the root is uniform and independent of the permutation. In
particular, if the first stage passes a proportion \(1-o(1)\) of row
pairs and the second passes a proportion \(1-o(1)\) of column pairs,
then the composite fails on at least \(1/6-o(1)\) of row pairs in
expectation. Reversing the composition gives the corresponding
column estimate. This obstruction concerns an independent uniform
permutation *between* the stages. Choosing the intermediate
identification using both matrices is a different operation.

## The second and fourth moments

Write \(I(y)=n-2\mathrm{wt}(y)\) for a representative of \(y\).
Its even powers are well-defined on the quotient. For \(b\) uniform
on \(\mathcal B\), the mean of \((-1)^{b\cdot z}\) for an even word
of weight \(w\) is
\[
             K(w)=(-1)^{w/2}\binom{n/2}{w/2}/\binom nw .
\]
Indeed, average first over the uniformly chosen \(w\) positions
in a fixed balanced sign word. Their elementary symmetric sums
are the coefficients of \((1+x)^{n/2}(1-x)^{n/2}\). Complementing
the even label leaves the character unchanged. The absolute ratio
\(|K(w+2)/K(w)|=(w+1)/(n-w-1)\) shows that the largest magnitudes
among the nonzero classes of weights \(2\bmod4\) and \(0\bmod4\)
are respectively \(1/(n-1)\) and \(3/((n-1)(n-3))\).

For a subset \(A\) of two or four labels, put
\(K_A=K(\mathrm{wt}(h^{-1}[\mathbf1_A]))\) with either representative.
Expanding the square and fourth power of the sum of the coordinate
signs of \(hb\) gives
\[
\begin{aligned}
 \mathbb E I(hb)^2 &=n+2\sum_{|A|=2}K_A,\\
 \mathbb E I(hb)^4 &=3n^2-2n+(12n-16)\sum_{|A|=2}K_A
                               +24\sum_{|A|=4}K_A .
\end{aligned}
\]
An isometry preserves \(Q\) and carries a nonzero class to a nonzero
class. The pair terms are negative. For the fraction \(\beta\) with
balanced image they equal \(-u_n\); all the others are at least
\(-1/(n-1)\). The quartet terms are at most
\(3/((n-1)(n-3))\). Consequently
\[
       \mathbb E I(hb)^2\ge\beta n(1-(n-1)u_n),\qquad
       \mathbb E I(hb)^4\le6n^2-8n.
\]
Keeping the pair term in the fourth moment actually gives
\(\mathbb E I^4\le(6n-8)\mathbb E I^2\). Subtracting the right-hand
side cancels the pair sum. The quartet contribution is at most
\(3n(n-2)\), which cancels the remaining constant \(-3n(n-2)\).
Thus the right side of (1) can be improved to
\(\alpha\beta(1-(n-1)u_n)/(6-8/n)\).
Cauchy–Schwarz gives
\(\Pr(I(hb)\ne0)\ge(\mathbb E I(hb)^2)^2/\mathbb E I(hb)^4\)
when the second moment is positive. For a zero second moment the
claimed lower bound is zero. Conditional on \(ga\in\mathcal B\),
the word \(\pi ga\) is uniform on \(\mathcal B\), since coordinate
permutations are transitive on this slice. This proves (1).
Finally \(u_n=O(2^{-n/2})\) by the central binomial coefficient estimate.

The [pair-count stopping rule](gram_pair_threshold.md) would force
existence from an adequately biased law on full source matrices.
Equation (1) explains why independent mixing of two already accurate
stages cannot furnish that law at odd parameters. It gives no
obstruction to a correlated choice of lifts.

## In fact almost every pair fails after independent alignment

Take any sequence of such orders tending to infinity and binary isometries
\(h=h_n\) with \(\beta\to1\). For a uniform balanced class \(b\), choose
either representative of \(hb\) with equal probability. Then
\[
                        I(hb)/\sqrt n\ \Longrightarrow\ N(0,1).       \tag{2}
\]
In particular its probability of being exactly zero tends to zero.
Thus for any \(g=g_n\) with \(\alpha\to1\), a uniform intermediate
coordinate permutation gives
\[
                 \Pr_{a,\pi}(h\pi ga\in\mathcal B)=o(1).
\]
By Markov's inequality the fraction of orthogonal row pairs tends to
zero in probability over \(\pi\). In particular the probability of a
full Hadamard output tends to zero for this composition rule.

Here is a proof of (2). Let the reduced weight of a class be the smaller
weight of its two representatives. Fix an even \(j>0\) independent of
\(n\), and take \(n>4j+4\). For \(A\) of size \(j\) write \(w_A\)
for the reduced weight of \(h^{-1}[\mathbf1_A]\). We claim
\[
  \sum_{|A|=j}|K(w_A)|
     \le C_j n^{j/2}\bigl(n^{-1}+\sqrt{1-\beta}\bigr).              \tag{3}
\]
For a fixed even \(w\) one has \(|K(w)|=O_w(n^{-w/2})\), directly
from the binomial formula. If \(w<j\), at most \(\binom nw\) sets
have image of reduced weight \(w\), by injectivity. Their total
contribution over these weights is \(O_j(n^{j/2-1})\). For \(w>j\)
monotonicity up to \(n/2\) gives \(|K(w)|\le |K(j+2)|\); even all
\(\binom nj\) terms then contribute only \(O_j(n^{j/2-1})\).

For the remaining weight fix \(j-1\) labels and vary the last label.
If two choices give images of reduced weight \(j\), their difference
has reduced weight at most \(2j<n/2\). That difference is precisely
the image under \(h^{-1}\) of the root joining the two choices.
Consequently the possible last labels are pairwise joined by failed
edges in the row graph for \(h^{-1}\). A graph with
\((1-\beta)\binom n2\) edges has no clique larger than
\(1+n\sqrt{1-\beta}\), by counting edges inside a clique. Summing
over the fixed labels proves that the number of tied-weight sets is
\(O_j(n^j(1/n+\sqrt{1-\beta}))\). Multiplying by \(|K(j)|\)
proves (3).

In the expansion of \(I^{2t}\), group the coordinate products by
the set \(A\) of indices of odd multiplicity. For a fixed such set
of size \(j\), its coefficient is \(O_t(n^{t-j/2})\): outside it
each index used must occur at least twice. The empty-set coefficient
is \((2t-1)!!\, n^t+O_t(n^{t-1})\), by counting pairings of positions
with distinct coordinate labels and then the terms using fewer labels.
All positive even \(j\le2t\) give, by (3),
\[
 \left|\mathbb E\bigl(I(hb)/\sqrt n\bigr)^{2t}-(2t-1)!!\right|
       \le C_t(n^{-1}+\sqrt{1-\beta}).
\]
Odd moments are zero by the independent choice of representative. The
Gaussian is determined by its moments, so the method of moments proves
(2). The closed set consisting of zero has zero Gaussian mass. This
last observation proves the exact-balance assertion without requiring
a local central limit theorem or a quantitative rate. For the composite,
condition on \(ga\) being balanced as in (1). The other starting roots
have total probability \(1-\alpha\).

## A bound that needs no accuracy hypothesis on the second stage

For a word \(v\) of even reduced weight \(w\), the fraction of
\(b\in\mathcal B\) for which \(b+v\) is still balanced is
\[
 C(w)=\frac{\binom w{w/2}\binom{n-w}{(n-w)/2}}{\binom n{n/2}} .
\]
A change on \(w\) positions preserves balance precisely when half of
those positions were negative. Up to the middle, \(C(w)\) decreases with
\(w\), as seen from its successive ratio
\((w+1)(n-w)/((w+2)(n-w-1))\) for a step of two.

If an isometry \(h\) preserves the root set, it is a coordinate
permutation. Indeed the polar product records when distinct pairs share
a coordinate. The maximal pairwise intersecting families of size
\(n-1\) are exactly the stars at individual coordinates. Three pairs
meeting pairwise without a common point make a triangle and admit no
fourth. Thus the action permutes the stars, hence the pairs, by a
coordinate permutation. The roots span \(V\), so the actions agree
everywhere. Every other isometry sends some root \(v\) to reduced weight
\(w\ge6\), since it preserves the quadratic form.

Write \(q=|h\mathcal B\setminus\mathcal B|/|\mathcal B|\). The sets
\(h\mathcal B\) and its translate by \(hv\) overlap on
\(C(2)|\mathcal B|\) points. Replacing them by \(\mathcal B\) and its
translate loses at most \(2q|\mathcal B|\) points of the intersection,
one allowance for each set. The resulting intersection has size
\(C(w)|\mathcal B|\). Hence every non-coordinate \(h\) satisfies
\[
 q\ge\delta_n=(C(2)-C(6))/2,\qquad \delta_n\longrightarrow3/32 .
\]
When a first stage has row-pair success fraction \(\alpha\), a uniform
intermediate coordinate permutation followed by such an \(h\) has
row-pair failure at least \(\alpha\delta_n\) on average. In particular
if \(\alpha>1/(1+\delta_n)\), this postprocessing strictly reduces
its accuracy. Coordinate permutations themselves preserve the original
count. This rules out improvement by any mixture of these updates at
such a starting point. A choice conditioned on the actual intermediate
labels falls outside the argument.

[Exact moment checks](../tests/test_theta_middle_slice.py) use all
924 balanced representatives at order 12 for four different maps and
all 184,756 at order 20 for a composition of two reflections.

## A necessary condition on deliberately chosen reflections

A binary reflection with normal \(z\) changes the sign square, up to
dephasing, by flipping a rectangle. At the base label used to define
the source take the representatives of \(z,g^{-1}z\) that vanish
there. The columns in the rectangle are the support of \(z\), and the
rows are the support of \(g^{-1}z\). This follows by expanding the
polar pairing after the reflection. The following test applies to any
rectangle in any square sign matrix, even when the rectangle is chosen
after inspecting the entire matrix.

Write \(U,V\) for the selected rows and columns, of sizes \(r,c>0\).
Let \(d_i\) be the number of bad partners of row \(i\). For each
\(i\in U\) put \(v_i=X_{i,V}^T\), and let \(X_V\) denote the indicated
columns of \(X\). Write \(\Delta e_r\) for the new row-pair failure
count minus the old one. Then
\[
 \Delta e_r\ \ge \sum_{i\in U}\left(\frac{\|X_Vv_i\|_2^2}{c^2}-r-2d_i\right).     \tag{4}
\]
Indeed, a pair \((i,j)\) with \(j\notin U\) has its inner product
changed by \(-2(X_V v_i)_j\). The vector \(X_Vv_i\) has at least
\(\|X_Vv_i\|_2^2/c^2\) nonzero coordinates since each entry is at
most \(c\) in magnitude. Discarding the \(r\) selected rows gives
a lower bound on the number of changed pairs incident to \(i\).
Each such pair originally orthogonal becomes bad. Each originally
bad pair can instead reduce the count by at most one. This costs at
most \(2d_i\) relative to the changed-pair count. All other pairs have
both ends inside or both outside the rectangle and are unaffected.

If the largest absolute off-diagonal column inner product is \(M_c\)
and every row has at most \(D_r\) failed partners, (4) implies
\[
         \Delta e_r\ge r\left(\frac{n-(c-1)M_c}{c}-r-2D_r\right).
\]
In fact the diagonal contribution to \(v_i^TX_V^TX_Vv_i\) is \(nc\)
and each of the \(c(c-1)\) other terms has magnitude at most \(M_c\).
Transposition gives the column estimate for the same move. For the
[nonsymmetric block construction](sparse_gram_blocks.md) at
\(n\equiv4\pmod8\) we have \(D_r,D_c=O(n^{2/3})\) and
\(M_r,M_c=n^{2/3+o(1)}\) or smaller. Thus for any fixed
\(0<\eta<1/3\), if both rectangle sides are nonempty and at most
\(n^{1/3-\eta}\), both failure counts strictly increase for all
sufficiently large orders. The estimate applies to adaptive choices
of the signs and labels. It allows larger correlated moves and paths
that first increase the number of failures.
