# A two-axis stopping rule for a Hadamard core

Let \(n\ge16\) be a multiple of four and put \(d=n-1\). Take any
\(d\times d\) sign matrix \(X\). Count an unordered pair of distinct
rows or columns as a failure if its inner product has magnitude greater
than one. Write \(e_r,e_c\) for the two counts and \(E=e_r+e_c\).

**Theorem.** If \(E<n-\sqrt{2n}\), then \(E=0\) and \(X\) extends to
a Hadamard matrix of order \(n\) by adjoining one row and one column.
The entries of the border are explicit. If \(a_i\) and \(b_j\) are the
products of the entries in row \(i\) and column \(j\), and \(\tau\) is
the product of all entries, the completion is
\[
                 \begin{pmatrix}X&a\\ b^{\mathsf T}&\tau\end{pmatrix}.
\]
Every completable core has \(E=0\), since puncturing orthogonal sign
words in one coordinate leaves an inner product of magnitude one.

For a random core, let \(p\) be the probability that a pair fails,
choosing the axis with equal probability and the unordered pair
uniformly on that axis. Since \(\mathbb E E=d(d-1)p\), the theorem gives
\[
 \Pr(X\text{ completes})\ \ge\
            1-\frac{(n-1)(n-2)}{n-\sqrt{2n}}\,p .
\]
The estimate applies to any joint distribution of the entries.

## Normalizing the border

Put \(U=\tau\operatorname{diag}(a)X\operatorname{diag}(b)\).
Every row and column of \(U\) has product \(+1\), since \(d\) is odd
and \(\prod_i a_i=\prod_j b_j=\tau\). The absolute inner products are
unchanged. Two rows of \(U\) differ in an even number of coordinates,
so their inner product is \(d\bmod4\), or \(-1\bmod4\). The same holds
for columns. Thus every good pair has inner product \(-1\).

If \(e_r=0\), appending a \(+1\) to each row of \(U\) gives \(n-1\)
orthogonal sign vectors of squared norm \(n\). The orthogonal
projector onto their one-dimensional complement has diagonal \(1/n\).
Consequently a vector of squared norm \(n\) spanning that complement
has all entries in \(\{1,-1\}\). Adjoin this vector as the last row.
All columns of the resulting Hadamard matrix have the same sign
product, since two orthogonal sign columns differ in exactly \(n/2\)
coordinates, an even number. The product of the first \(n-1\) entries
in each column is \(+1\), so the last row is constant. Choose its
sign to make it all \(+1\). Reversing the switches, and multiplying
the last column by \(\tau\), gives the stated border of \(X\).
In particular \(e_c=0\) as well. The case \(e_c=0\) follows by
transposition. Assume from now on that both counts are positive.

## The clean rows and columns

Use \(\mathbf1\) for the all-ones column of length \(d\) and
\(J=\mathbf1\mathbf1^{\mathsf T}\). Define
\[
 D_r=(UU^{\mathsf T}+J-nI)/4,\qquad D_c=(U^{\mathsf T}U+J-nI)/4,
 \qquad s=(U\mathbf1+\mathbf1)/4,\qquad
 t=(U^{\mathsf T}\mathbf1+\mathbf1)/4 .
\]
The two defects are symmetric and have zero diagonal. Their nonzero
entries are exactly the edges of the two failure graphs. An active
label is incident to an edge. Let \(r,c\) be the numbers of active
rows and columns. All other labels are clean. Multiplication gives
\[
               D_r U-U D_c=\mathbf1t^{\mathsf T}-s\mathbf1^{\mathsf T}.
                                                               \tag{1}
\]
Suppose first that both graphs have a clean label. At any clean row
\(i\) and clean column \(j\), (1) gives \(s_i=t_j\). Hence these
scores have a common value \(k\) on all clean labels of either axis.

There is a direct check on the role of the missing corner. In the
auxiliary square
\[
                M=\begin{pmatrix}U&\mathbf1\\
                           \mathbf1^{\mathsf T}&1-4k\end{pmatrix},
\]
the column at every clean core label has squared norm \(n\), and is
orthogonal to all other columns, including the last one. If \(C\)
is the set of clean column labels and \(h=|C|=d-c\), these \(h\)
columns give an orthogonal projector onto their common perpendicular
space with diagonal \(1-h/n=(c+1)/n\). This uses only the entries of
the clean columns, which are all signs. The auxiliary corner \(1-4k\)
may have absolute value greater than one. For an active core row \(i\),
the vector \((MM^{\mathsf T}-nI)e_i/4\) lies in this perpendicular
space. Its core part is \(D_r e_i\) and its last coordinate is
\(s_i-k\). If \(i\) has degree \(d_i\), the vector has support of size
at most \(d_i+1\). A nonzero vector in a projector range with diagonal
\((c+1)/n\) has support of size at least \(n/(c+1)\), by
Cauchy–Schwarz in each coordinate. This proves
\[
                        d_i+1\ge n/(c+1).
\]
We next keep track of the missing coordinate across all vertices at once.

## Counting degrees on both axes

Write \(U_C\) for the \(d\times h\) array of clean columns. Its Gram
matrix is \(nI_h-J_h\). The vectors \(U_Cv\) with
\(\mathbf1_h^{\mathsf T}v=0\) span a space of dimension \(h-1\).
On this coefficient space \(U_C/\sqrt n\) is an isometry. Equation (1)
on the clean columns gives \(D_rU_C=(k\mathbf1-s)\mathbf1_h^{\mathsf T}\),
so the image of \(D_r\) lies in the perpendicular space. Its ambient
orthogonal projector is
\[
 P=I_d-\frac1n U_C(I_h-J_h/h)U_C^{\mathsf T},\qquad
 P_{ii}=\frac{c+1}{n}+w_i,\qquad
 w_i=\frac{((U_C\mathbf1_h)_i)^2}{nh}.
\]
In particular \(w_i\ge0\) and \(\sum_i w_i=(c+1)/n\), because
\(\|U_C\mathbf1_h\|^2=h(n-h)\). The formula includes \(h=1\).

Put \(\ell=n/(c+1)\) and \(\beta_i=\ell w_i\), so the \(\beta_i\)
sum to one. A nonzero vector \(v\) in the range of \(P\) satisfies
\(|v_j|^2\le P_{jj}\|v\|^2\). The entries \(P_{jj}\) on its support
therefore sum to at least one. Apply this to \(D_re_i\), whose support
is the neighborhood \(N(i)\) of active row \(i\). It gives
\[
               (\ell-d_i)_+\le\sum_{j\in N(i)}\beta_j .
\]
Summing over active rows with \(d_i<\ell\) bounds the sum of all degree
deficits by \(\sum_j\beta_j d_j\). Since \(0\le\beta_j\le1\),
\[
       \sum_j\beta_j d_j
          \le \ell+\sum_{j\text{ active}}(d_j-\ell)_+ .
\]
The sum of deficits thus exceeds the sum of surpluses by at most
\(\ell\). After transposition this yields both degree estimates
\[
          2e_r\ge\frac{n(r-1)}{c+1},\qquad
          2e_c\ge\frac{n(c-1)}{r+1}.                         \tag{2}
\]

The rank improves the sum bound. The image of \(D_r\) lies in the
range of \(P\) and is supported on the active rows. Its own
orthogonal projector has diagonal bounded by that of \(P\) and vanishes
on the other rows. Taking its trace gives
\[
 \operatorname{rank}D_r
       \le \sum_{i\text{ active}} P_{ii}
       \le \frac{(r+1)(c+1)}{n}.
\]
As a nonzero real symmetric matrix of trace zero, \(D_r\) has rank at
least two. Set \(z=\sqrt{(r+1)(c+1)}\) and
\(v=(r+c+2)/(2z)\). Then \(z\ge\sqrt{2n}\) and \(v\ge1\).
The sum of (2) gives
\[
 E\ge n(2v^2-1-2v/z)\ge n(1-2/z)\ge n-\sqrt{2n}.
\]
The middle inequality follows from
\((v-1)(2v+2-2/z)\ge0\).

## When one axis has no clean label

Transpose if needed so that every row is active. Keep
\(h=d-c\) for the number of clean columns. Since each active vertex
has degree at least one,
\[
                       E\ge (d+c)/2=d-h/2.                    \tag{3}
\]
For \(h\le2\) this already gives \(E\ge n-2\).

For \(h\ge3\), choose a leaf \(i\) and its neighbor \(u\) in each
tree component of the row graph. Each tree has an edge since every
row is active. Equation (1) at a clean column \(j\) gives
\[
                      (D_r)_{iu}U_{uj}=t_j-s_i .
\]
If the \(t_j\) are constant on the clean columns, the entries \(U_{uj}\)
are constant there as well. If they vary and there is a tree, they take
exactly two values. Their midpoint is \(s_i\) for every chosen leaf.
In either case the selected neighbors have the same sign pattern on
the \(h\) clean columns, up to an overall sign. Neighbors selected
from different components give orthogonal rows after adjoining a
\(+1\). Against the fixed sign pattern supported on those \(h\)
coordinates their inner products have magnitude \(h\). Bessel's
inequality therefore allows at most \(n/h\) trees. Every other
connected component has at least as many edges as vertices. Hence
\[
                   e_r\ge d-n/h,\qquad
                   E\ge (3d-h)/2-n/h .
\]
The last expression is concave on \([3,d]\). Its endpoint values are
\(7n/6-3\) and \(d-n/d=n-2-1/d\). Since \(E\) is integral and
\(n\ge16\), it follows that \(E\ge n-2\). Together with (3) this
finishes the case of a fully active axis and proves the theorem.

## Choosing the deleted coordinates

Start with any sign square \(Y\) of side \(n\). Delete a uniform row
and, independently, a uniform column. Write \(N_2\) for the number
of unordered row and column pairs in \(Y\) with absolute inner product
two, and \(N_{\ge4}\) for those with absolute inner product at least
four. The mean score of the resulting odd core, conditional on \(Y\), is
\[
  (1-2/n)\left(N_{\ge4}+(1/2-1/n)N_2\right).
\]
Indeed, each pair survives deletion on its own axis with probability
\(1-2/n\). A pair with original inner product zero always passes the
core test. One with magnitude at least four always fails. For a pair
with magnitude two, \(n/2-1\) of the \(n\) coordinates have product
opposite to the sign of the inner product. Precisely those deletions
leave a core inner product of magnitude three. Averaging the formula
over any distribution on \(Y\) gives a sufficient existence estimate
by the theorem. Recovery is allowed to change the deleted row and
column of \(Y\).

The best of all \(n^2\) deletions can be found with a fixed number of
matrix multiplications. For the row graph let \(M_{ik}\) be the sign of
the row inner product when its magnitude is two, and zero otherwise,
with zero diagonal. Let \(m_i\) be its number of nonzeros in row \(i\).
For each prospective deleted column \(j\), put
\[
 W_{ij}=\bigl(m_i-Y_{ij}(MY)_{ij}\bigr)/2 .
\]
This counts the magnitude-two failures at row \(i\) that survive
deletion of coordinate \(j\). Let \(B_r\) be the number of row pairs
of magnitude at least four and \(b_i\) their degrees. Deleting row
\(i\) and column \(j\) leaves the exact row failure count
\[
 B_r-b_i+\tfrac12\sum_h W_{hj}-W_{ij}.
\]
Transposition gives the column count for the same deletion. Thus ordinary
integer matrix multiplication gives all the scores in \(O(n^3)\)
arithmetic operations without constructing a separate core at each
position. If either count is zero, the explicit product border finishes
the matrix. If both are positive, the gap above applies.

There is an inexpensive algebraic reason to exclude some inputs from
this repair. If any deletion succeeds, the input \(Y\) and the
completed Hadamard square \(H\) differ only on one row and one column.
Consequently \(\operatorname{rank}(Y-H)\le2\), and
\[
 \operatorname{rank}(YY^{\mathsf T}-nI)
 =\operatorname{rank}\big((Y-H)Y^{\mathsf T}
                    +H(Y-H)^{\mathsf T}\big)\le4 .
\]
In particular a known rank loss of at least three in the input
square rules out all its deletions. This applies to the fixed-density
Paley filling of rank \(n-3r\) as soon as there is one protected
column. [Rank of that filling](paired_paley_panel_bounds.md)

## What the general constructions achieve

There is a deterministic sign core of side \(n-1\) at every sufficiently
large \(4\mid n\) with
\[
 p_r,\ p_c =
 O\!\left(\frac{(\log n)^{5/2}\log\log n}
                {n\sqrt{\log\log\log n}}\right).
\]
Take the symmetric sign square in the Fourier-plane construction and
delete the same coordinate on each axis. Every input orthogonal pair
that survives has core inner product of magnitude one, so both bounds
follow even for an arbitrary choice of this coordinate. Symmetry
allows the choice minimizing the combined score among principal
deletions while retaining equal probabilities on both axes.
[Construction at prescribed order](crt_auxiliary_fourier_planes.md)

One can impose the row and column sign products *before* deleting.
Here is a way to do this with controlled cost for any symmetric input.
Let \(R\) be the minority parity class of its rows, of size \(r\le n/2\).
Its column class on the same labels is identical. If \(r\) is odd,
reverse the signs in \(R\times R\). This switches both minority
parities, preserves inner products within each class, and can create
no new failed pairs across the classes, since all those pairs already
failed. If \(r>0\) is even, choose \(u\in R\) and reverse the signs at
\((u,i),(i,u)\) for \(i\in R\setminus\{u\}\). Every affected row
and column has an odd number of reversals. Among pairs within \(R\),
only those touching \(u\) can change their inner products. Thus on
each axis the operation adds at most \(r-1\) failures. For \(r=0\)
no changes are needed. If the common parity is odd, negating one row
and the correspondingly indexed column makes every line product
positive while preserving the pair counts and symmetry.

If the input has \(e\) failures on either axis, \(r(n-r)\le e\);
hence \(r\le 2e/n\). In particular the construction above retains its
stated bound on both axes after making all products positive. If a
positive-product square has \(e_r,e_c\) failures and degrees \(d_i,f_j\)
in its row and column graphs, the core obtained by deleting \(i,j\)
has score exactly \(e_r+e_c-d_i-f_j\): all full inner products are
multiples of four. The product border restores this square, up to
putting the deleted coordinates back in position. This also explains
why imposing parity alone gives no general existence proof.

There is a stronger obstruction for the particular Fourier-plane input.
When \(64\nmid n\), its large prescribed principal block has a Gram
deficit of full rank at scale \(n\); any repair admitting an orthogonal
border has to change that block by a matrix of rank at least
\(n/2-o(n)\). The parity edit just described has rank at most \(r\)
before the optional row and column switches, which preserve Hadamard
completability and can also be counted as two rank-one changes.
Replacing one row and one column adds rank at most two. Here
\(r=O((\log n)^{5/2}\log\log n)\), so no choice of deleted coordinates
can make this input complete on those orders, even with the parity
edit. The upper bound is an attainable rate for core pairs; obtaining
an upper below the stopping threshold requires a different input there.
[Rank required of a repair](crt_core_completion.md)

## The uniform sampler as a benchmark

There is an exact comparison with blind sampling. Let \(N\) be the
number of labelled Hadamard sign matrices at order \(n\). On a
uniform sign square, let \(A_{ij}\) be the event that the deletion of
row \(i\) and column \(j\) gives a completable core. Measured as
numbers of input squares, the event sizes are
\[
 |A_{ij}|=N\,2^{2n-3},\qquad
 |A_{ij}\cap A_{il}|=N\,2^n,\qquad
 |A_{ij}\cap A_{kl}|=16N\quad(i\ne k,\ j\ne l),
\]
where \(j\ne l\) in the middle expression. Interchanging the axes
gives the same count for two deletions sharing a column.

To count the lifts, fix a completable rectangle missing \(a\) rows
and \(b\) columns, with \(1\le a,b\le2\). All its Hadamard extensions
are obtained from any one extension by signed permutations of its
missing rows and of its missing columns. Indeed, the matrix of
missing entries on the visible rows has its row Gram fixed by the
rectangle. Two factorizations of this Gram by \(b\) columns differ
by an orthogonal transformation in dimension \(b\), by extending the
isometry on their row spans. Such a transformation taking one sign
vector to a sign vector is a signed permutation for \(b=1,2\).
After matching these columns, the missing rows are orthogonal bases
of the same \(a\)-dimensional complement. The same sign-vector
argument matches the rows. The two signed permutation actions are
free jointly, since orthogonal sign columns cannot be proportional
on more than half the coordinates, and \(n-2>n/2\). A fixed
rectangle thus has exactly \(2^{a+b}a!b!\) lifts.

For a single deletion each core has four lifts and the omitted signs
are arbitrary, giving the first count. For two deletions, first choose
one lift and then another agreeing on the rectangle visible in both.
There are 16 choices for the second lift if one deleted label is shared,
64 otherwise. Entries omitted by both deletions are free: there are
\(n\) of them in the first case, two in the second. Each input satisfying
both events is counted \(4^2\) times. This proves the intersection counts.

Let \(P_0=N/2^{n^2}\) be the probability the uniform input itself is
Hadamard, and let \(P_*\) be the success probability after testing all
deletions. The union bound and the first Bonferroni correction give
\[
 (1-(n-1)2^{3-n}-(n-1)^2 2^{6-2n})\,M
       \ \le\ P_*\ \le\ M,\qquad M=n^2 2^{2n-3}P_0.
\]
Even the upper bound is tiny. A codimension-\(j\) linear space
contains at most \(2^{n-j}\) sign words, by projecting injectively
onto pivot coordinates. Exposing rows one by one therefore gives
\(P_0\le2^{-n(n-1)/2}\). Testing all deletions greatly increases
the chance of recovery relative to blind sampling, but uniform
inputs still succeed with probability at most \(2^{-n^2/2+O(n)}\).
The formula also allows \(N=0\); it supplies no positivity assumption.

There is a related bound for noise added to a structured proposal.
Suppose that, conditional on the proposal, each entry is independently
resampled with both final signs having probability at least
\(\delta\), where \(0<\delta\le1/2\). Then the probability of recovery
by any of the \(n^2\) single deletions is at most
\[
  n^2\prod_{j=0}^{n-2}\min\{1,\ 2(1-\delta)^j\}.
\]
To see this, fix a deletion. Once \(j\) compatible core rows have
been exposed, their product-bordered rows are orthogonal. The \(j\)
rows on their first \(n-1\) coordinates have Gram \(nI-aa^{\mathsf T}\),
where \(a\) is their vector of appended signs. This is positive
definite for \(j<n\). The next core row must solve \(j\) independent
linear equations for one of the two choices of its appended sign.
An affine subspace of codimension \(j\) has product probability at
most \((1-\delta)^j\): expose the nonpivot coordinates, after which
the pivot coordinates are uniquely determined. Multiplying the
conditional bounds and taking the union over deletions proves the
claim. If \(n\delta\to\infty\), the last half of the product already
gives a total bound \(\exp(-\Omega(\delta n^2))\), uniformly over
the starting proposals. This concerns exact completion after one
deleted row and column; a different error-correction algorithm may
have a larger recovery region.
