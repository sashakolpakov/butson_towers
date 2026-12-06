# Two near-full orthogonal sign frames at every order with a large dyadic divisor

Set \(T_0=2\) and \(T_{j+1}=2^{T_j}\). For absolute constants \(C,K>0\)
and integers \(s\) above an absolute threshold \(s_0\), put
\[
 j=\lfloor\log_3(s/C)\rfloor,\qquad B_s=2^sT_j,\qquad
 \epsilon_s=K B_s^{-19/198}.
\]
At every order \(n\) divisible by \(2^s\), a single normalized sign square has an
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

The short-interval paper gives a Hadamard matrix of order \(2^t u\)
for every odd \(u\ge1\) and integer \(t\ge C3^{\log^*u}\), where
\(\log^*\) counts base-two logarithms until the argument is at most two.
If \(2^s\mid n\) and \(n\le B_s\), the odd part \(u\) of \(n\) is at
most \(T_j\). Hence \(\log^*u\le j\) and \(C3^j\le s\). This gives a
full matrix at every multiple of \(2^s\) up to \(B_s\).
[Odd-part theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex)

## Keeping the divisor while reducing the length

Fix \(\delta=19/198\) and \(179/198<\rho<1\).
For every sufficiently large multiple \(y\) of four the
[two-weight scalar construction](scalar_group_two_weights.md) supplies a smaller length
\(y'=y-\ell gh\), with
\[
      y'\asymp y^{179/198},\qquad
      r(y)\ge\ell r(y'),\qquad
      1-\frac{\ell y'}{y} \le C_0 y^{-\delta}.
\]
Here \(g\ge4\sqrt y\) is a power of two, and the last bound follows
from \(y-\ell y'=O(y^{179/198})\). Enlarge the lower threshold for
\(y\) so \(y'\le y^\rho\).

Start at \(y=n\) and apply the transfer until the length first falls
at or below \(B_s\). For large \(s\) we have \(T_j>2^s\). Indeed
\(s<C3^{j+1}\) and \(T_{j-1}/3^j\to\infty\), by the definition of
the tower. Consequently \(g\ge4\sqrt y>2^s\) at every step with
\(y>B_s\), and \(2^s\mid g\).
Thus \(y'\equiv y\bmod 2^s\), including at the last step. The terminal
length is positive and has a full Hadamard matrix by the preceding
paragraph.

Write \(y_0,\ldots,y_{b-1}\) for the nonterminal lengths. For
\(0\le i<b\), counting backwards from \(y_{b-1}>B_s\) gives
\(y_{b-1-i}>B_s^{\rho^{-i}}\). Since
\(\rho^{-i}\ge1+i(\rho^{-1}-1)\),
\[
    \sum_{h=0}^{b-1} C_0 y_h^{-\delta}
        \le \frac{C_0 B_s^{-\delta}}
                   {1-B_s^{-\delta(\rho^{-1}-1)}} .
\]
Starting with the full terminal basis, the relative row count is
multiplied by at least \(1-C_0 y_h^{-\delta}\) at each lift. The product
is at least one minus the displayed sum. The denominator is at least
\(1/2\) for all sufficiently large \(s\), giving (1) with an absolute \(K\).

## One square with both frames and exact margins

For \(n\le B_s\) normalize the full Hadamard matrix. Otherwise write
the outermost lift as \(n=\ell G+M\). Take \(k=r(M)\) orthogonal sign
rows of length \(M\). By the same product estimate, the number
\(r_*=\ell k\) satisfies \(r_*\ge(1-\epsilon_s)n\). The inner steps
give a lower bound for \(r(M)/M\), and the outer step supplies the
factor \(\ell M/n\). In the simultaneous form of this outer step the
same \(k\) group vectors prescribe \(r_*\) full rows and \(r_*\) full
columns. Their entries agree at every crossing. The two-weight
construction has the same two Gram identities
\(XX^{\mathsf T}=X^{\mathsf T}X=nI-M(I_G\otimes J_\ell)\) as the
scalar construction, and both \(X\) and its transpose preserve group
constants. Also \(d=G-M>tg\ge3\). Thus the same deletion of \(d\)
groups and rational completion realizes both prescriptions.
[Both frames and their rational completion](scalar_group_deficit.md#partial-sign-frames-and-simultaneous-rational-completion)

The common missing side \(w=n-r_*\) is at least
\(n-\ell M=M+\ell(G-M)\ge M\asymp n^{179/198}\), so \(w^2\ge64n\)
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

## A fraction of missing rows prescribed in advance

Fix \(0<\eta<1/2\). There is a power of two \(Q\) such that every
positive multiple \(n\) of \(Q\) admits the two frames above with at
most \(\eta n\) rows or columns missing on each axis, and
\[
                     Q\le 2^{C_1 3^{\log^*(1/\eta)}} .
\]
To see this, take the least \(j\ge0\) with
\(T_j\ge (K/\eta)^{198/19}\). Raising \(1/\eta\) to a fixed power and
multiplying by a fixed constant increases its iterated-logarithm count
by at most an absolute constant. This follows from
\((Kz)^{198/19}\le 2^z\) for all sufficiently large \(z\).
Thus \(j\le\log^*(1/\eta)+O(1)\). Take
\(s=\max(s_0,\lceil C3^j\rceil)\), with \(s_0\) a sufficiently large
integer, and put \(Q=2^s\). Formula (1) gives the claim.

Let \(h\) be an interval length. Fix an integer \(r\ge1\) and write
\(\exp_2^{(r)}\) for \(r\) successive applications of \(z\mapsto2^z\).
Every interval \((x,x+h]\), \(x\ge0\), contains at least
\[
         h\,2^{-C_r 3^{\log^* h}}-1
\]
orders with relative deficiency at most \(1/\exp_2^{(r)}(h)\) on both
axes, once \(h\) is sufficiently large. Indeed, take
\(\eta=1/\exp_2^{(r)}(h)\) in the preceding bound and count the
multiples of \(Q\) in the interval. The estimate is uniform in its
location. The absolute number of missing rows can still grow with \(x\).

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
