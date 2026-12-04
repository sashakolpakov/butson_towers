# Few failed pairs and small inner products at fixed margins

Fix \(J>0\). At every sufficiently large multiple of four \(n\) there
is one ordinary sign square \(X\) with all the following properties.

* A row and the column with the same label are positive. Every other
  row and column has sum zero.
* On each axis there are \(\Theta_J(n^{4/3})\) nonorthogonal unordered
  pairs of distinct labels. The probability that a uniform distinct
  pair fails, on either axis or on a uniformly chosen axis, is
  \(\Theta_J(n^{-2/3})\).
* The rank is at least \(n-O_J(n/(\log n)^J)\). Every inner product
  between distinct rows or between distinct columns has magnitude
  \(O_J(n\sqrt{\log\log n}/(\log n)^2)\).

Removing the positive row and column and encoding a positive sign as one
gives a binary square with all margins \(n/2-1\). The proof keeps the
pair rate of the [simpler construction](fixed_margin_pair_bound.md)
while controlling rank and all inner products in the same square.

## Widths

Write \(x=\log n\). Choose powers of two \(L\asymp x^3\) and
\(T\asymp x^{2J+12}\), so \(L^2\mid T\) eventually. The
[prime width estimate](prime_reciprocal_margin_width.md) with
\(\epsilon=x^{-20}\) gives a prime \(p\) such that
\[
 n^{2/3}\le b=p+1\le2n^{2/3},\qquad b\equiv n\bmod 4T,\qquad
 \Gamma=(n-b)/L=qb+P,\qquad \epsilon b\le P<2\epsilon b ,
\]
where \(q=\lfloor\Gamma/b\rfloor\). Thus \(p\equiv3\bmod4\)
and \(2L\mid\Gamma\). Choose \(m\) dyadic with
\(8b\le Lm<16b\). Eventually \(4T\mid m\). Put
\[
                  s=Lm+b,\qquad a=(n-s)/T,\qquad n_R=Ta .
\]
Then \(4\mid a\), \(a\sim n/T\), \(s=O(b)\) and \(q\asymp\sqrt b/L\).
Use a symmetric normalized Hadamard matrix \(H\) at width \(b\), by the
[symmetric form of Paley's construction](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products).
Write \(h_k\), \(0\le k<b\), for its rows. All start with a positive sign.
The row \(h_0\) is positive and all other rows are balanced.

At width \(a\), choose a nonsingular sign square \(A\) with
\(O(a(\log a)^5)\) failed pairs on each axis and off-diagonal inner
products bounded by \(O(a\sqrt{\log\log a}/(\log a)^2)\). The
[flat full-rank construction](crt_flat_pair_bound.md) has these properties.

## A sign matrix killing two set indicators

Split \(T\) labels into two sets of sizes
\[
                g_2=4(2^{\lfloor(\log_2 T)/2\rfloor}-1),
                \qquad g_1=T-g_2 .
\]
Both sizes are divisible by four, \(g_2\asymp\sqrt T\), and
\(\gcd(g_1/4,g_2/4)=1\). The common divisor divides the power of two
\(T/4\), whereas \(g_2/4\) is odd. We construct a sign square \(Q\) on
these labels. Both \(Q\) and \(Q^{\mathsf T}\) kill the two set
indicators. Its rank exceeds \(T-O(\sqrt T+(\log T)^8)\), and the
maximum off-diagonal inner product on both axes is
\(O(\sqrt{T\log T})\).

For the \(g_1\)-square diagonal block choose the cyclic translates of a
balanced sign word. There is a choice with rank
\(g_1-O((\log g_1)^8)\) and nonzero-shift autocorrelations at most
\(O(\sqrt{g_1\log g_1})\) in magnitude. First draw the entries as
independent fair signs. Each nonzero-shift correlation has mean zero,
and changing one input alters it by at most four. Bounded differences
and a union bound give the estimate with failure probability
\(O(g_1^{-2})\) for a sufficiently large absolute constant.
The eigenvalues of the circulant are evaluations of the sign polynomial
at the \(g_1\)-th roots of unity. At a root of order \(d\mid g_1\),
the first \(\varphi(d)\) powers are linearly independent over
\(\mathbb Q\). Conditional on the other signs, at most one choice of
these coefficients makes the evaluation zero. This has probability at
most \(2^{-\varphi(d)}\). Since \(\varphi(d)\ge\sqrt{d/2}\), the union
bound over roots of order \(d>(\log g_1)^4\) is smaller than any
inverse power of \(g_1\). The lower orders together cost at most
\(O((\log g_1)^8)\) eigenvalues. Conditioning the seed to be balanced
costs \(O(\sqrt{g_1})\) by the central binomial coefficient. Thus one
seed has both properties. Denote its circulant by \(Q_1\).

Use any sign square \(Q_2\) with zero margins in the \(g_2\)-square
diagonal block, for example the outer product of two balanced sign
words. The lower left and upper right blocks are \(C\) and
\(C^{\mathsf T}\). In the \(g_2\)-by-\(g_1\) matrix \(C\), choose
independent uniform balanced columns and pair each with its negative.
Every block now has zero row and column sums. For two distinct
large-set labels the contribution in addition to the \(Q_1\) Gram is
at most \(g_2\). For two distinct small-set labels the term from
\(CC^{\mathsf T}\) is a sum of \(g_1/2\) independent terms of magnitude
two, of total mean \(-g_1/(g_2-1)\) by the distinct-coordinate
correlation of a balanced word. For one label in each set the long
part of the inner product tests a row or a column of \(Q_1\) against
a row of \(C\). It is a sum of \(g_1/2\) independent centered terms
bounded by two. The other terms cost at most \(g_2\). Hoeffding's
inequality and a union bound over labels give deviations
\(O(\sqrt{T\log T})\) on both axes in one realization. The principal
block \(Q_1\) gives the rank bound.

## Assigning words to the two sets

The first \(n_R\) labels of \(X\) are pairs \((u,i)\), with \(u\) one
of the \(T\) labels and \(1\le i\le a\). Their principal block is
\(Q\otimes A\). Each will receive a sign word of length \(s\)
depending only on \(i\) and the set of \(u\). Choose integers
\(\ell_k\in\{q-1,q\}\), \(1\le k<b\), with
\[
                       \sum_k\ell_k=n_R/L=\Gamma-m .
\]
Exactly \(m-P-q\) labels must get \(q-1\). This lies between zero
and \(b-1\) eventually because \(m\asymp b/L\), \(P,q=o(b/L)\),
and \(L\to\infty\).

In the two sets of \(a\) base positions, assign \(h_k\) with even
counts \(x_k,y_k\) respectively, satisfying
\[
        \sum_k x_k=\sum_k y_k=a,\qquad g_1x_k+g_2y_k=L\ell_k .   \tag{1}
\]
To do this write \(G_i=g_i/4\), \(x_k=2v_k\), \(y_k=2z_k\). Determine
\(v_k\bmod G_2\) by \(G_1v_k\equiv L\ell_k/8\bmod G_2\), using
\(L\ge8\). Take representatives in
\((a/[2(b-1)]-G_2,a/[2(b-1)]]\). Their sum is \(a/2\bmod G_2\),
since \(\sum_k L\ell_k/8=Ta/8=(G_1+G_2)a/2\). Add \(G_2\) to
the requisite number of entries to give sum \(a/2\); fewer than \(b-1\)
additions suffice. Define \(z_k\) by \(G_1v_k+G_2z_k=L\ell_k/8\).
These numbers have sum \(a/2\). Each \(v_k\) is within \(G_2\) of
\(a/[2(b-1)]\). Comparing with the average in (1), each \(z_k\) is
within \(O(g_1+L/g_2)\) of that value. Both lists are nonnegative
since \(a/b\gg T\). This proves (1). Assemble the \(n_R\)-by-\(b\)
matrix \(U\) by repeating the first list of words at each of the
\(g_1\) labels and the second at each of the \(g_2\) labels.

Use the Walsh orders \(L,m\) for another list. The \(K=(L-1)m\)
words \(c\otimes v\), where \(c\) is any nonconstant normalized
Walsh row of length \(L\) and \(v\) any Walsh row of length \(m\),
are mutually orthogonal. Within each set partition the occurrences
of each \(h_k\) into pairs, possible by (1). Across all \(a/2\)
pairs of that set use the \(K\) Walsh labels as equally often as
possible. In each pair use the chosen word and its negative.
Repeat the list for every \(u\) in the corresponding set and call the
result \(W\). Ignoring the sign, the total number of occurrences of
any Walsh label is \(n_R/K+O(T)\). Both \(K\) and \(Lm\) have order
\(b\). The pairing within each \(h_k\) gives
\[
                      W^{\mathsf T}{\bf1}=0,\qquad W^{\mathsf T}U=0 .
\]
Put \(Z=(W,U)\). Its rows are balanced, and column \(0\) in its last
block is positive. Each column of \(Z\) is constant in \(u\) inside
each set when \(i\) is fixed. The two indicator relations for \(Q\)
therefore give
\[
             (Q\otimes A)Z=(Q\otimes A)^{\mathsf T}Z=0 .          \tag{2}
\]

## An integer flow for the last sums

Choose an \(m\)-by-\(b\) sign matrix \(F\), positive in its initial
column, such that
\[
                \sum_{k=1}^{b-1}\ell_k h_k^{\mathsf T}
                              + F^{\mathsf T}{\bf1}=\Gamma e_0 . \tag{3}
\]
Every row sum will be divisible by \(2L\). We also require that all
but \(O(\sqrt b/L)\) rows of \(F\) are rows of \(H\).

Start \(F\) with \(q-\ell_k\) copies of each \(h_k\) for \(k>0\).
Together with the weights in (3) these give \(q\) copies of each
nonconstant row. The number of rows of \(F\) left to choose is
\(R=\Gamma-(b-1)q=P+q\). They must sum to \(R\) in the first column
and \(q\) in every other column. Take \(d=\lceil C\sqrt b/L\rceil\)
with a large absolute \(C\). Then \(d<R\) eventually. Draw \(R-d\)
independent uniformly chosen nonconstant rows of \(H\). In each
noninitial column their sum has mean \(-(R-d)/(b-1)\). Hoeffding's
inequality gives, simultaneously for these columns in one draw, an
absolute deviation \(O(\sqrt{R\log b})\). Here \(R=O(bx^{-20}+q)\),
so \(\sqrt{R\log b}=o(\sqrt b/L)\). Since \(q=O(\sqrt b/L)\), the
remaining noninitial column sums have absolute value at most \(d/4\)
on choosing \(C\) sufficiently large.

Use \(+1\) in the first column of the remaining \(d\) words.
Prescribe their full row sums to be the adjacent multiples of \(2L\)
bracketing \(\Gamma/d\), with frequencies giving total \(\Gamma\).
This is possible since \(2L\mid\Gamma\). The chosen words so far are
balanced. The \(d\) desired sums have absolute value at most \(b/4\)
for sufficiently large \(C\), using \(\Gamma=O(b^{3/2}/L)\) and
\(L=o(b)\). After subtracting the fixed first entry, the row and
column totals in the free rectangle agree by (3). The row parities
are \(b-1\bmod2\); the noninitial column parities are \(d\bmod2\),
since \(R\equiv q\bmod2\).

For completeness, a sign rectangle of height \(h\) and width \(w\)
with given row and column sums exists if their totals agree, their
parities are correct, and each magnitude is at most half the respective
width or height. Indeed, the unit-capacity bipartite flow for its
positive entries has the following cuts. The absolute difference
between the sums on \(i\) selected rows and \(j\) selected columns
must be at most \(iw+jh-2ij\). Complement both subsets if necessary
so \(i/h+j/w\le1\). Then \(4ij\le iw+jh\), and the bounds on
the margins imply every cut. The integer capacities and demands give
an integral flow. [Margin and flow equivalence](partial_frame_margins.md#row-and-column-margins-in-the-free-rectangle)

Apply this to the \(d\)-by-\((b-1)\) rectangle. This gives (3) and
all the promised properties of \(F\). Write \(\sigma=F{\bf1}\).
Use a second flow to fill an \(m\)-square sign matrix \(D\) with
row and column sums both equal to \(-\sigma/L\). These sums are even,
the lists agree, and \(|\sigma_i|/L\le b/L\le m/8\).

## The complete square

With \(J_L\) the all-ones square, define
\[
 E=\begin{pmatrix}
 J_L\otimes D&{\bf1}_L\otimes F\\
 {\bf1}_L^{\mathsf T}\otimes F^{\mathsf T}&H
 \end{pmatrix},\qquad
 X=\begin{pmatrix}Q\otimes A&Z\\Z^{\mathsf T}&E\end{pmatrix}.
\]
The label at coordinate \(0\) of the last \(b\) positions has an
all-positive full row and column. All regular rows and columns have
sum zero by the margins of \(Q\) and the balanced rows of \(Z\).
On the \(Lm\) exceptional labels the contribution from \(Z\) vanishes
by \(W^{\mathsf T}{\bf1}=0\), and the contribution from \(E\) is
zero by the two lists of margins of \(D\). On the last \(b\) labels
the total on each axis is
\[
 L\sum_{k=1}^{b-1}\ell_k h_k^{\mathsf T}
                      +L F^{\mathsf T}{\bf1}+b e_0=n e_0.
\]
Here (1) gives the weighted row counts and (3) gives the last equality.
This proves the asserted design margins.

The regular principal block alone gives rank at least
\[
 a\,\operatorname{rank}Q\ \ge\
 n-s-O\bigl(a[\sqrt T+(\log T)^8]\bigr)
 \ \ge\ n-O_J(n/x^J).
\]

## Counting failed pairs

On the regular labels the row Gram matrix is
\((QQ^{\mathsf T})\otimes(AA^{\mathsf T})+ZZ^{\mathsf T}\).
For columns the first term uses the two column Gram matrices instead.
The tensor term can contribute only for equal base indices or for a
failed pair in \(A\) on the axis in question. At most
\[
                 O(T^2 a(1+(\log a)^5))=o(n^{4/3})
\]
regular pairs fall in this set. The bridge term \(ZZ^{\mathsf T}\)
requires a matching Walsh label or a matching row of \(H\).
Their respective maximum multiplicities are \(n_R/K+O(T)\) and
\(Lq\), both \(O(n/b)\). Thus at most \(O(n^2/b)\) regular pairs fail.

For a regular and an exceptional label the row and column Gram
blocks reduce by (2) to \(ZE^{\mathsf T}\) and \(ZE\), respectively.
The first \(Lm\) components of each row and each column of \(E\)
consist of \(L\) identical slices. Every row of \(W\) is orthogonal
to such a word because the first factor \(c\) is balanced.
The remaining inner product tests one \(h_k\) against a row of
\(F\) or \(H\), using the symmetry of \(H\) on the column axis.
When this row is a Hadamard word, it can meet at most \(Lq\) regular
labels nonorthogonally. Each of the other \(d\) words occurs on
\(L\) exceptional labels. This gives \(O(sn/b+nLd)\) mixed failures.
Counting all pairs of exceptional labels costs \(O(s^2)\). On each
axis the resulting upper bound is
\[
              O(n^2/b+n\sqrt b+b^2)=O(n^{4/3}).
\]

For the matching lower bound count the regular pairs that carry the
same row of \(H\). There are
\(\sum_{k>0}\binom{L\ell_k}{2}\gg n_R^2/b\), by Cauchy--Schwarz
and \(n_R/b\to\infty\). Their bridge inner product is \(b\) when the
Walsh labels differ and \(b\pm Lm\) otherwise. All three values are
nonzero since \(Lm\ge8b\). Discard the \(o(n^{4/3})\) pairs on which
the tensor term could contribute. This leaves \(\Omega(n^{4/3})\)
failures on each axis. Dividing by \(\binom n2\) proves the
probability assertion. In particular these squares themselves do
not reach the threshold \(1/(n-1)\).

## Bounding every inner product

For regular labels with distinct base indices, the tensor term is
bounded in magnitude by \(T\) times the maximum off-diagonal inner
product for \(A\). At a common base index the two tag indices are
distinct, so the tensor term is bounded by \(O(a\sqrt{T\log T})\).
The bridge adds at most \(s\). Every mixed inner product has
magnitude at most \(b\), by the cancellation of its first \(Lm\)
components proved above.

On the exceptional labels the Gram matrices are \(Z^{\mathsf T}Z\)
plus the corresponding Gram of \(E\), whose entries have magnitude
at most \(s\). Inside \(Z^{\mathsf T}Z\) the block
\(W^{\mathsf T}U\) vanishes. For \(U^{\mathsf T}U\), start with
\(Lq\) copies of every nonconstant \(h_k\). The resulting Gram is
\(Lq(bI_b-J_b)\), by column orthogonality and the constant row.
Passing to the desired multiplicities removes at most \(L(b-1)\)
words, bounding each off-diagonal entry by \(Lq+L(b-1)\).
For \(W^{\mathsf T}W\), use first the common real weight
\(\mu=n_R/K\) for every Walsh label. The Gram is then
\[
                     \mu (LI_L-J_L)\otimes(mI_m).
\]
Every off-diagonal entry has magnitude at most
\(\mu m=n_R/(L-1)\). Rounding the weights to their actual
multiplicities costs \(O(TK)\) in each entry.

Here \(s+TK+Lb=O_J(b(T+L))\), which is
\(o(n/(\log n)^B)\) for each fixed \(B\). Also \(n_R/(L-1)=O(n/x^3)\)
and \(a\sqrt{T\log T}=O_J(n\sqrt{\log x}/x^{J+6})\).
The bound from \(A\) therefore gives the asserted common upper
bound \(O_J(n\sqrt{\log\log n}/(\log n)^2)\).

## Switches preserving the margins

One can make switches anywhere in the binary square obtained by
deleting the positive row and column. A switch flips an alternating
two-by-two square, preserving each row and column sum. On each axis
it touches two labels, so it can change the status of fewer than
\(2n\) pairs. Each individual dot product changes by at most eight.
The change to the sign matrix has rank one. Hence any sequence of
\(t=O(n^{1/3})\) legal switches preserves the orders of the upper
bounds for failed pairs, rank deficit, and maximum inner product.
For \(t=o(n^{1/3})\), the lower bound on the number of failed pairs
survives as well. These conclusions are deterministic and require
no assumption on how the switches are chosen.

The two axes also give a necessary test for a switch to decrease
the total number of failed pairs. At the current square write \(M\)
for the largest absolute off-diagonal inner product on either axis,
and let the degree of a label be its current number of failed partners.
For a legal switch on rows \(i,j\) and columns \(u,v\), write \(S\)
for the sum of the degrees of those four labels on their respective axes.
If the switch leaves the total count unchanged or reduces it, then
\[
                              S\ge n-M-4 .
\]
Indeed, let \(d_c\) be the Hamming distance between columns \(u,v\).
Exactly \(2(d_c-2)\) row pairs change their inner product by \(+4\) or
\(-4\). For each other row on which the two columns differ, its products
with both switched rows change. A previously orthogonal pair in that
list becomes a failure. A previously failed pair can reduce the count by
at most one. The row count therefore rises by at least
\(2(d_c-2)-2(\deg i+\deg j)\). Transposition gives the column
inequality with the distance \(d_r\) between rows \(i,j\).
Adding them gives \(S\ge d_c+d_r-4\) for a nonincreasing switch, and
both distances are at least \((n-M)/2\).

For the square constructed here, every such switch must touch one of
\(O(n^{1/3})\) labels of degree at least \((n-M-4)/4\), since the
degree sum on both axes is \(O(n^{4/3})\). A uniform row pair and
independent uniform column pair touch one of these labels with
probability \(O(n^{-2/3})\). Conditioning on legality preserves this
bound. For any two ordinary rows, their disagreements split equally
between the two orientations by the fixed margins. They yield
\((d_r/2)^2\) legal unordered column pairs, a fraction \(1/8+o(1)\)
of the pairs in the binary square, uniformly because \(M=o(n)\).
Testing only switches incident with the indicated high-degree labels
retains every possible descent in the total pair count.

### How many lines can a single alternating cycle move?

Let \(X\) be a normalized sign square with the design margins. Write
\(E=e_r+e_c\) for its total number of nonorthogonal unordered pairs on
the two axes, and \(M\) for its largest absolute off-diagonal inner
product. A simple alternating cycle in the binary core uses \(k\) rows
and \(k\) columns. Flipping its \(2k\) entries gives another vertex
\(Y\). Every point \(X(t)=(1-t)X+tY\), \(0\le t\le1\), has the same
margins. Let \(E(t)\) count nonzero off-diagonal inner products there,
using unordered pairs on both axes.

Suppose some \(0<t\le1\) satisfies \(E(t)\le E\). If \(S\) is the
sum of the original degrees of the \(2k\) selected labels and
\(u=n-k\), then for an absolute \(C\),
\[
            2S\ge k(n-M-2k),\qquad
            k u^3\le C n(E+u)^2.                                  \tag{8}
\]
For the squares in this note, (8) leaves only
\[
                  k=O_J(n^{1/3})
                  \quad\hbox{or}\quad n-k=O_J(n^{8/9}).
\]
Indeed, for \(k\le n/4\), use \(M=o(n)\) and \(S\le2E\) in the first
inequality. For \(k>n/4\), use \(E=O_J(n^{4/3})\) in the second.
In the short range at least \(k/5\) selected labels must have degree
at least \(n/8\) for all sufficiently large \(n\). Otherwise
\(S\le(k/5)n+(2k-k/5)n/8<0.43kn\), whereas (8) gives
\(S\ge(1/2-o(1))kn\). On both axes together only \(O_J(n^{1/3})\)
labels have such high degree.

To prove (8), order the selected columns around the cycle. Each
selected row switches opposite signs in two consecutive columns.
For an unselected row its inner product with this row changes by
\(\pm4t\) exactly when its signs differ in those columns. Let \(D_r\)
count these changes over all selected–unselected row pairs. Thus
\(D_r\) counts the total sign transitions of the \(u\) unselected
rows around the ordered columns. Define \(D_c\) by transposition.
An originally zero pair amongst those counted is nonzero for every
\(t>0\). An old failure can disappear only if a selected label
belongs to it. Subtracting the old failures in the transition count
and allowing all incident old failures to disappear gives
\[
 E(t)-E\ge D_r+D_c-2S,\qquad E(t)-E\ge D_r+D_c-2E .
\]
Two columns have Hamming distance at least \((n-M)/2\), and at most
\(k\) disagreements can lie in selected rows. Hence
\(D_r,D_c\ge k((n-M)/2-k)\). This proves the first part of (8).

For the second part, at least \(u/2\) unselected rows have at most
\(2D_r/u\) transitions. The graph of failed pairs on those \(w\ge u/2\)
rows has at most \(e_r\) edges. It contains an independent set of
\[
              m\ge \frac{w^2}{2e_r+w}
                    \ge \frac{u^2}{4(2e_r+u)}
\]
rows. Indeed, keep each vertex that precedes all its neighbors in a
uniform random ordering and apply Cauchy–Schwarz to the expected size.
The \(m\) complete sign rows so chosen are mutually perpendicular.

If \(km<8n\), we already have \(ku^3\le32n(2e_r+u)u\).
Otherwise take \(d=\lfloor km/(4n)\rfloor\ge km/(8n)\).
Partition the \(k\) cyclically ordered columns into \(d\) consecutive
blocks of lengths at most \(\lceil k/d\rceil\le2k/d\). Consider the
\(d\)-dimensional subspace supported on these columns and constant on
each block. Each row in the independent set has squared norm \(k\)
on the selected columns. Its squared error there from copying its
first sign across each block is at most
\(4\lceil k/d\rceil\,2D_r/u\), since only blocks with an internal
transition incur any error. The sum of squared projections of the
\(m\) full words onto the subspace is at most \(nd\) by Bessel's
inequality. Consequently
\[
       mk\le nd+16mk D_r/(du)
                \le mk/4+16mk D_r/(du).
\]
This gives \(D_r\ge3du/64\ge3kmu/(512n)\). Substituting the lower
bound for \(m\), and using \(D_r\le2E\) when \(E(t)\le E\), proves
the second inequality of (8).

There is a separate bound throughout the *interior* of a long cycle.
For \(k\ge3\), consecutive selected rows share exactly one switched
column. The two signs in it are opposite and both are multiplied by
\(1-2t\), changing their product by \(4t(1-t)\). Each of the other
two switched positions changes the inner product by \(2t\) or \(-2t\).
The whole change is therefore \(4t(j-t)\) for some \(j\in\{0,1,2\}\).
It is nonzero and has absolute value less than four whenever
\(0<t<1\). The original inner product is a multiple of four because
ordinary rows have equal weight and \(4\mid n\). All \(k\) consecutive
row pairs and all \(k\) consecutive column pairs therefore fail at
every interior point. In particular \(E(t)\ge2k\) there. When
\(k\ge n/2\) the interior of the segment cannot attain fewer than
\(n\) failures, even under a random continuous choice of \(t\).

The other vertex of a nearly spanning cycle remains a possible
descent. At \(k=n-1\) the only unselected row and column are the
positive border, so \(D_r=D_c=0\) for every such cycle. The original
failed pairs also persist throughout the open segment except possibly
at \(t=1/2\). Indeed, at two selected rows with disjoint pairs of
switched columns the change is \(4at\) with integer \(|a|\le2\).
At one selected and one unselected row it is \(0\) or \(\pm4t\).
For \(k\ge3\) the shared-column case was proved above. At \(k=2\)
the two selected rows are opposite on both switched columns, so their
product changes by \(8t(1-t)\in(0,2]\), which also cannot cancel an
old nonzero multiple of four. The same calculations apply to columns.

### How far is the constructed vertex from the stopping threshold?

In the specific square constructed here, there are
\(\Omega_J(n^2/b)\) regular row pairs whose initial inner product
has magnitude at least \(b\). These are the matching \(H\)-labels
counted above after discarding the pairs on which the principal
tensor block contributes. Their bridge products are \(b\) or
\(b\pm Lm\), and \(Lm\ge8b\). Each vertex belongs to at most
\(Lq=O_J(n/b)\) of these pairs, by the multiplicity of its label.

Let \(Y\) be any square with entries in \([-1,1]\), and put
\(\delta_i=\sum_j|Y_{ij}-X_{ij}|\). For any row pair the change in
its inner product is at most \(\delta_i+\delta_j\), by subtracting
the products one factor at a time. If \(Y\) has fewer than \(n\)
failed pairs on the two axes together, all but at most \(n\) of the
witnessed row pairs must have become orthogonal. Sum the preceding
inequality on these pairs. Their number is still \(\Omega_J(n^2/b)\)
and each degree is \(O_J(n/b)\), so
\[
                    \sum_i\delta_i=\Omega_J(nb)
                                       =\Omega_J(n^{5/3}).
\]
This bound also holds for a fractional endpoint. A sign endpoint
requires \(\Omega_J(n^{5/3})\) changed entries. Along one alternating
cycle segment each line changes by at most four in this absolute
sum, so each inner product changes by at most eight. After fewer
than \(b/8\) successive circuit flips, allowing the last segment to
be taken only part of the way, all the witnessed pairs still fail.
This excludes the stopping threshold for short sequences of arbitrary
circuit lengths, including nearly spanning ones. Simultaneous motion
in several independent directions is subject to the distance bound;
its rate of progress depends on the allowed motion.
