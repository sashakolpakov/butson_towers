# Two near-full orthogonal sign frames at every order with a large dyadic divisor

For absolute constants \(c>0\) and \(s_0\), put
\(\epsilon_s=\exp(-\exp(c s^{1/3}))\). At every order \(n\) divisible
by \(2^s\), with \(s\ge s_0\), a single normalized sign square has an
orthogonal set of at least \((1-\epsilon_s)n\) complete rows and an
orthogonal set of at least as many complete columns. Its first row and
column are positive, and all other row and column sums vanish.
Deleting the positive border gives a binary core with every margin
\(n/2-1\). In particular, if \(r(n)\) denotes the maximum size of an
orthogonal set of sign rows of length \(n\), then
\[
       2^s\mid n,\quad s\ge s_0
       \quad\Longrightarrow\quad
       r(n)\ \ge\ (1-\epsilon_s)n .                               \tag{1}
\]
The bound is uniform in the odd part of \(n\).

## A finite range of full bases

Choose a sufficiently small absolute \(a>0\) and put
\(B_s=\exp(\exp(a s^{1/3}))\). The ordinary dyadic existence theorem
supplies a real Hadamard matrix of order \(2^t u\) for every positive
odd \(u\) and every \(t\ge C_0(1+\log\log(3u))^3\). For large \(s\),
\(C_0(1+\log\log(3B_s))^3\le s\) by the choice of \(a\). Thus every
multiple of \(2^s\) up to \(B_s\) has a full Hadamard matrix.
[Uniform cubic exponent](complementary_matrix_orders.md)

## Keeping the divisor while reducing the length

Fix \(\delta=1/16<5/68\) and \(63/68<\rho<1\).
For every sufficiently large multiple \(y\) of four the
[scalar transfer](scalar_group_deficit.md) supplies a smaller length
\(y'=y-\ell gh\), with
\[
      y'\asymp y^{63/68},\qquad
      r(y)\ge\ell r(y'),\qquad
      1-\frac{\ell y'}{y} \le C y^{-\delta}.
\]
Here \(g\asymp y^{39/68}\) is a power of two. The last bound follows
either from \(y-\ell y'\le y^{63/68+o(1)}\) or by fixing a small
positive \(\eta<5/68-\delta\) in that proof. Enlarge the lower
threshold for \(y\) so \(y'\le y^\rho\).

Start at \(y=n\) and apply the transfer until the length first falls
at or below \(B_s\). At every step with \(y>B_s\), the dyadic integer
\(g\gg B_s^{39/68}\) exceeds \(2^s\) and hence is divisible by it
for large \(s\).
Thus \(y'\equiv y\bmod 2^s\), including at the last step. The terminal
length is positive and has a full Hadamard matrix by the preceding
paragraph.

Write \(y_0,\ldots,y_{j-1}\) for the nonterminal lengths. For
\(0\le i<j\), counting backwards from \(y_{j-1}>B_s\) gives
\(y_{j-1-i}>B_s^{\rho^{-i}}\). Since
\(\rho^{-i}\ge1+i(\rho^{-1}-1)\),
\[
    \sum_{h=0}^{j-1} C y_h^{-\delta}
        \le \frac{C B_s^{-\delta}}
                   {1-B_s^{-\delta(\rho^{-1}-1)}} .
\]
Starting with the full terminal basis, the relative row count is
multiplied by at least \(1-C y_h^{-\delta}\) at each lift. The product
is at least one minus the displayed sum. This sum is
\(O(\exp(-\delta\exp(a s^{1/3})))\), at most \(\epsilon_s\) for any
fixed \(0<c<a\) once \(s_0\) is large enough. This proves (1).

## One square with both frames and exact margins

For \(n\le B_s\) normalize the full Hadamard matrix. Otherwise write
the outermost lift as \(n=\ell G+M\). Take \(k=r(M)\) orthogonal sign
rows of length \(M\). By the same product estimate, the number
\(r_*=\ell k\) satisfies \(r_*\ge(1-\epsilon_s)n\). The inner steps
give a lower bound for \(r(M)/M\), and the outer step supplies the
factor \(\ell M/n\). In the simultaneous form of this outer step the
same \(k\) group vectors prescribe \(r_*\) full rows and \(r_*\) full
columns. Their entries agree at every crossing. A rational square
with Gram \(nI\) realizes both prescriptions.
[Both frames and their rational completion](scalar_group_deficit.md#partial-sign-frames-and-simultaneous-rational-completion)

The common missing side \(w=n-r_*\) is at least
\(n-\ell M=M+\ell(G-M)\ge M\asymp n^{63/68}\), so \(w^2\ge64n\)
for all sufficiently large \(n\) for which a lift occurs. The margin
filling theorem now keeps both prescribed frames, makes one retained
row perpendicular to every other row, and does the same for one
retained column. One may fix the row anchor beforehand and then
choose the column anchor. Normalizing at those two labels gives the
asserted binary margins. The free rectangle is filled anew with
signs. The rational Gram completion certifies compatibility, and the sign
filling enforces the margins. [Fixed-margin filling](partial_frame_margins.md#choosing-the-anchors-without-releasing-any-labels)

Each failed pair on either axis touches one of its \(w\) unprescribed
labels. For either axis, and therefore for a uniformly chosen axis,
the failure probability satisfies
\[
 p\ \le\ 1-\frac{(n-w)(n-w-1)}{n(n-1)}
   =\frac{w(2n-w-1)}{n(n-1)}\ \le\ \frac{2w}{n}
   \ \le\ 2\epsilon_s .
\]
The second inequality holds for \(w\ge1\), and the full-matrix case
has \(p=0\). Every off-diagonal inner product on either axis has
magnitude at most \(2w\). Indeed, on the retained columns the row
Gram is \(n(I-P)\), where \(P\) is a projection with constant diagonal
\(w/n\). Cauchy–Schwarz gives an absolute bound \(w\) off the diagonal.
The remaining \(w\) signs contribute at most \(w\). Transposition
gives the column assertion. For fixed \(s\) and unbounded \(n\), this
estimate leaves open the mixed-pair threshold \(1/(n-1)\).

## Duplicating rows when only the row test is needed

Set \(w=n-r(n)\) and complete a square by duplicating \(w\) distinct
rows of the frame, possible because (1) gives \(w\le r(n)\).
Exactly \(w\) unordered row pairs fail. For a uniformly chosen pair
of distinct rows, the failure probability is at most
\[
                       \frac{2\epsilon_s}{n-1}.
\]
The same square has at least \(n^2/(4w)\) failed column pairs when
\(w>0\), by the [two-axis bound](gram_pair_threshold.md). In fact its row span has projection with
constant diagonal \(r(n)/n<1\) when \(w>0\), so it contains no
coordinate vector. A clean column would put such a vector in its
row span via the column Gram.

## Balancing an arbitrary frame on one axis

There is also a direct fixed-margin completion for any \(k\)-row
orthogonal sign frame \(F\) of even width \(n\). Normalize its first
row and first column to ones, and put \(w=n-k\). The matrix
\(nI-F^{\mathsf T}F\) is positive semidefinite with diagonal \(w\).
For each column \(j>0\), the signed sum needed from the new rows is
therefore \(d_j=-(F^{\mathsf T}F)_{0j}\in[-w,w]\). Take \(d_0=w\).
The signs have the required parity and \(\sum_j d_j=0\), since the
existing row sums total \(n\). Set column zero of the new rows to
ones. In each other column assign \((w+d_j)/2\) positive signs to
successive new rows, continuing cyclically from the previous column.
For \(w>0\) the total assigned is \(w(n/2-1)\), so every new row
is balanced. This gives the exact binary margins while keeping the
original rows. When \(w=0\) the frame was already full.

One can arrange that the quartic Gram error in such a completion is
\(O(n^2w)\). For \(w\ge2\), choose the indicated number of positive
sites uniformly in each column of the new block, independently
between columns, and call the result \(Z\). The preceding positive
semidefinite matrix is \(n\) times a projection, so \(\sum_jd_j^2=nw\)
from its zeroth column. Each row sum of \(Z\) has mean zero and
variance at most \(n\). The expected dot product of two distinct
rows is \(\sum_j(d_j^2-w)/(w(w-1))=0\), and its variance is at most
\(n\). Balance the rows by swapping a positive and a negative in one
column between any surplus row and any deficit row. Such a column
exists because the first row of the pair has more positive entries.
A row of initial signed sum \(s_i\) changes exactly \(|s_i|/2\)
entries. Thus the change in a dot product is at most
\(|s_i|+|s_j|\). The expected sum of squared off-diagonal dots among
the balanced rows is \(O(nw^2)\). For the balanced block \(Z'\) the
cross Gram satisfies \(\|F(Z')^{\mathsf T}\|_F^2\le n\|Z'\|_F^2=n^2w\).
Together these estimates give a square \(X\) with
\(\|XX^{\mathsf T}-nI\|_F^2=O(n^2w)\). For \(w=1\) there is no
pair of new rows and the cross bound suffices. The regular binary
core has one sixteenth of this Gram error.
[Energy of the bordered binary core](gram_pair_equality.md#the-regular-binary-design-energy)
