# Counting failed pairs with the diagonal of the defect projector

Let \(X\) be an ordinary sign square of order \(n\). Let \(D=XX^{\mathsf
T}-nI\), \(u=\operatorname{rank}D\), and \(P\) be the orthogonal
projector onto \(\operatorname{im}D\). Write \(l_i=P_{ii}\) for its
leverage scores. The column defect has the same rank and its own
projector. On either axis write \(i\sim j\) when their ordinary inner
product is nonzero. If \(u>0\), on **each** axis
\[
                    2\sum_{i<j:\ i\sim j}l_i l_j\ \ge u.        \tag{1}
\]
Thus if \(\max_i l_i\le K u/n\), the number \(e\) of failed unordered
pairs on that axis satisfies \(2e\ge n^2/(K^2u)\). Alternatively,
conditional on the matrix, draw two labels independently with probabilities
\(l_i/u\). Their chance of being distinct neighbors is at least \(1/u\).
With transitive
signed-permutation symmetry of the Gram of the particular draw,
\(K=1\). The conditional pair failure probability of every such
imperfect matrix is at least \(n/[u(n-1)]\). A small defect rank makes
this lower bound larger and allows a weaker upper estimate on a sampler.

Indeed \(De_i\) is supported on the neighbors of \(i\), since \(D\)
has zero diagonal. If it is nonzero, its normalized rank-one projector
is dominated by \(P\). Taking the trace on this support shows
\(\sum_{j\sim i}l_j\ge1\). If \(De_i=0\), then \(e_i\) is perpendicular
to \(\operatorname{im}D\), so \(l_i=0\). Multiply by \(l_i\), sum over
\(i\) and use \(\sum_i l_i=u\). This proves (1). Conjugation preserving
the Gram also preserves its defect projector, so transitivity makes its
diagonal constant. Invariance of a *law* under random relabeling does
not establish constant leverage within a draw.
[The unweighted neighborhood inequality](gram_rank_pair_probability.md#the-projection-onto-the-gram-defect)

## A condition on the sampler

Use rows, columns, or an independent fair choice between the two. Draw
a uniform unordered pair \(I,J\) on the chosen axis and write \(p\) for
its probability of failure, averaged over the square as well. On a
non-Hadamard draw put \(k_i=nl_i/u\); on an exact draw put all scores
zero. Equation (1) gives
\[
 \Pr(X\text{ fails})\le\frac{n-1}{n}
        \mathbb E[\,u k_I k_J {\bf1}_{I\sim J}\,].                \tag{2}
\]
When \(p>0\), the expectation is exactly
\(p\,\mathbb E[u k_I k_J\mid I\sim J]\). This permits occasional
large scores, especially away from the failed pairs. If every failure
has rank at most \(U\) and native scores at most \(K\), (2) gives
\(\Pr(X\text{ fails})\le (n-1)UK^2p/n\). Even one axis suffices if
these estimates are available on that axis alone.

There is also a criterion in terms of unconditional moments. Fix
\(q>1\) and put \(A_q=n^{-1}\sum_i k_i^q\) on the chosen axis. Conditional
on the square and axis, distinct uniform labels satisfy
\(\mathbb E[(k_I k_J)^q]\le n A_q^2/(n-1)\). Hölder's inequality gives
\[
 \Pr(X\text{ fails})\le
 \left(\frac{n-1}{n}\right)^{1-1/q}
       (\mathbb E[u^q A_q^2])^{1/q}\,p^{1-1/q}.                  \tag{3}
\]
For instance, suppose one law at every large admissible order has
\(p\le n^{-1+o(1)}\), defect rank at most \(n^{\gamma+o(1)}\) on
failures for some fixed \(\gamma<1\), and \(\mathbb E[A_q^2]\le
n^{o(1)}\) for a fixed \(q>1/(1-\gamma)\). Then it produces a
Hadamard matrix with probability \(1-o(1)\). This implication uses the
joint estimates for a single law at each order.

## Why the existing all-order bound does not yet imply existence

The strongest uniform pair estimate recorded here gives a symmetric sign
square with
\[
       p=O\!\left(\frac{(\log n)^{5/2}\log\log n}
                   {n\sqrt{\log\log\log n}}\right).
\]
The near-full rank in that result is the rank of the sign matrix. At
\(64\nmid n\) one can bound the defect rank and its projector for
*every* border around the regular block of this construction. The block
\(A\) has side \(a=n-w\), with \(w=o(n)\), and none of its singular
values equals \(\sqrt n\). For a square completed with an arbitrary
right border \(Z\) of width \(w\), the leading row-defect block is
\[
             AA^{\mathsf T}-nI_a+ZZ^{\mathsf T} .
\]
Its rank is at least \(a-w=n-2w\), by the rank inequality for a sum.
The full defect therefore has \(n-2w\le u\le n\) on both axes.
Consequently \(\sum_i(1-l_i)=n-u\le2w\); for any \(\eta>0\), at
most \(2w/\eta\) labels on either axis can have \(l_i\le1-\eta\).
The maximum normalized leverage is at most \(n/(n-2w)=1+o(1)\).
Thus these examples already have nearly optimal leverage uniformity but
lack the small defect rank required to improve the stopping threshold.
The rank calculation here concerns \(64\nmid n\), a positive proportion
of the admissible orders. It is enough to preclude applying the
criterion to this construction uniformly.
[Fourier-plane construction and its regular block](crt_auxiliary_fourier_planes.md#a-lower-bound-for-every-filling-around-the-same-principal-block) ·
[Exclusion of the target singular value](crt_core_completion.md#which-cores-can-be-completed-at-the-prescribed-order)

## Preserving complete sign rows and columns in a rational square

Suppose \(4\mid n\). From any sign square \(X\) one can obtain a
rational square \(Y\) with \(YY^{\mathsf T}=nI\) by changing entries
only in a rectangle of at most
\[
                           u\sqrt{e_r e_c}
\]
positions. More precisely, the rectangle uses at most \(\sqrt{ue_r}\)
rows and \(\sqrt{ue_c}\) columns. Every other row and every other
column remains an entire original sign line. The possibly changed
entries are rational.

To see the graph bound behind this assertion, take a real symmetric
zero-diagonal matrix of rank \(u\) whose graph has \(e\) edges. A
vertex cover is a set containing at least one endpoint of every edge.
Repeatedly choose a vertex \(v_i\) of smallest positive degree \(h_i\)
in the current induced graph, record a neighbor \(w_i\), and delete
\(v_i\) and all its neighbors. Put the neighbors in the cover.
This covers every removed edge: the removed vertex \(v_i\) itself
has edges only to those neighbors. Stop when there are no edges.
At step \(i\), all \(h_i+1\) removed vertices have degree at least
\(h_i\). At least \(h_i(h_i+1)/2\) previously uncounted edges are
removed there.

Write \(k\) for the number of steps. The chosen \(v_i\) are mutually
nonadjacent. In the principal matrix on the recorded vertices, ordered
as all \(v_i\) followed by all \(w_i\), the first diagonal block is
zero. The upper-right block \(T_{ij}=D_{v_i,w_j}\) is triangular with
nonzero diagonal: no vertex adjacent to \(v_i\) survives for a later
step. Hence the principal quadratic form
\(2x^{\mathsf T}Ty+y^{\mathsf T}Ay\) is congruent to
\(2x^{\mathsf T}Ty\) by translation of \(x\) by a linear function of
\(y\). It has exactly \(k\) eigenvalues of either sign. In particular
\(2k\le u\). The cover size \(C=\sum_i h_i\) therefore satisfies
\[
        C^2+kC\le k\sum_i(h_i^2+h_i)\le2ke,
        \qquad C\le\sqrt{ue}.
\]
The proof in fact gives \(k\le\min(n_+,n_-)\), where \(n_+,n_-\)
are the matrix's positive and negative inertia indices.

Apply this to the two Gram defects of \(X\). The uncovered rows are
mutually orthogonal signs, and so are the uncovered columns. After
permuting the labels, write \(r,c\) for the two cover sizes and place
the covered labels last. Start with a rational square of Gram \(nI\),
obtained by repeating a four-square quaternion block for \(n\). A
rational orthogonal change on the right matches its first \(n-r\) rows
to the uncovered original rows: two rational vector lists with the
same Gram induce an isometry between their spans, and rational
reflections extend it to their full ambient rational space. The first
\(n-c\) columns now have the same full Gram as the corresponding
uncovered original columns. Their top \(n-r\) entries already agree
with the originals. Subtract those top Grams. The residual lists of
\(r\)-component column tails have the same Gram and can likewise be
matched by a rational orthogonal change on the last \(r\) rows. The
result preserves all original entries outside the stated rectangle.
Restoring the label orders gives \(Y\).
[Rational four-square frames and rational reflections](sign_core_orthogonal_completion.md#completing-the-square-over-the-rationals)

For a sampler supported on defect ranks at most \(U\), let \(p_r,p_c\)
be its ordinary uniform-pair probabilities on each axis. Applying the
rectangle construction per draw and then Cauchy–Schwarz shows that
the expected number of positions in the rectangle is at most
\[
                 U\binom n2\sqrt{p_rp_c}.
\]
For example, simultaneous bounds \(p_r,p_c\le n^{-1+o(1)}\) and
\(U\le n^{\gamma+o(1)}\), \(\gamma<1\), confine the possible
changes to at most \(n^{1+\gamma+o(1)}\) positions in expectation.
This conclusion requires no hypothesis on the leverage scores.
If the retained signs generate the full lattice of vectors with
common coordinate parity on one of the two adjacent panels, the
corner can be recovered with signs as well.
[Sign completion from the retained panels](pair_cover_sign_completion.md)

## The pair gap when the two covers have small product

For any row and column vertex covers of sizes \(r,c\), every
non-Hadamard sign square satisfies
\[
                       \sqrt{e_r e_c}+rc\ \ge\ n.                 \tag{4}
\]
The covers can be chosen after seeing the square. For any law on
order-\(n\) sign squares this gives
\[
 \Pr(X\text{ is Hadamard})
   \ \ge\ 1-\frac{n-1}{2}\sqrt{p_rp_c}
             -\frac{\mathbb E[rc]}n .
\]
Indeed (4) bounds the failure indicator by
\((\sqrt{e_re_c}+rc)/n\), and Cauchy–Schwarz bounds the expected
square root. The fair-axis probability \(p=(p_r+p_c)/2\) can replace
\(\sqrt{p_rp_c}\). Thus if \(\mathbb E[rc]=o(n)\), a uniform estimate
\((n-1)p\le2-\epsilon\) gives success probability at least
\(\epsilon/2-o(1)\) at every order where the two estimates hold for
the same law. The selected covers need only meet the failed pairs.

To prove (4), it suffices to consider \(rc<n\). Take the orthogonal
completion \(Y\) above and discard from the covers any rows or columns
which already coincide with \(X\) throughout. Let \(r',c'\) count the
actually changed rows and columns. Both are positive at a failure.
Write \(Z\) for the \(r'\)-by-\(c'\) corner in \(Y\) and \(B\) for its
other rows restricted to the same \(c'\) columns. The entries of \(B\)
are signs. Every changed row has \(n-c'\) unchanged signs and total
squared norm \(n\), so \(\|Z\|_F^2=r'c'\). Hence
\[
                 B^{\mathsf T}B=nI-Z^{\mathsf T}Z
                       \succeq(n-r'c')I .
\]
Let \(v\ne0\) be the change on one row, restricted to the \(c'\)
columns. Up to sign, \(Bv\) lists its original inner products with
the unchanged rows, by orthogonality in \(Y\). Each has squared
magnitude at most \(c'\|v\|^2\), while their sum of squares is at
least \((n-r'c')\|v\|^2\). Thus each changed row has at least
\((n-r'c')/c'\) failed partners among the unchanged rows. These pairs
are counted once, giving \(e_r\ge r'(n-r'c')/c'\). Transposition gives
\(e_c\ge c'(n-r'c')/r'\). Multiplication proves
\(\sqrt{e_re_c}\ge n-r'c'\ge n-rc\).

For the Fourier-plane construction above, every filling around the
same regular principal block needs large covers when \(64\nmid n\).
Let \(A\) be the block of side \(a=n-b\), and suppose \(k\) of its
rows extend to mutually perpendicular rows of the full sign square.
Their \(k\)-by-\(b\) border \(T\) has
\(\|TT^{\mathsf T}\|_F^2=\|T^{\mathsf T}T\|_F^2\ge b k^2\).
The diagonal contributes \(kb^2\) and an unordered failed pair
contributes at most \(2b^2\). Every such pair must also fail in \(A\),
since the two contributions cancel in the full rows. Consequently
\[
        k(k-b)\le2b e_r(A),\qquad
        k\le\frac{b+\sqrt{b^2+8b e_r(A)}}2 .
\]
Another \(b\) rows at most can come from outside \(A\); the column
bound is identical. In the notation of that construction
\(b/n=O(1/R)\) and \(e_j(A)=o(nR)\) on each axis, with \(R\to\infty\).
Hence every such filled square has only \(o(n)\) mutually perpendicular
rows and only \(o(n)\) mutually perpendicular columns. Both covers
therefore have size \(n-o(n)\), irrespective of the signs in the border.
[Regular-block degree and border width](crt_auxiliary_fourier_planes.md#a-lower-bound-for-every-filling-around-the-same-principal-block)
