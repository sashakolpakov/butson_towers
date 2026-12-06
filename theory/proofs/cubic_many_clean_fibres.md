# Orthogonal row and column fibres in a prescribed square

For every sufficiently large multiple of four \(n\), there is an \(n\)-square
sign matrix with at least \(c n^{2/3}/\log n\) rows orthogonal to every
other row and at least as many columns orthogonal to every other column.
At least \(n-O(n^{2/3})\) singular values of this same square equal
\(\sqrt n\). The rows and columns come in whole fibres of size
\(\asymp n^{1/3}\). On each axis we may prescribe one fibre in each of
\(k\) distinct conference groups, with \(k\asymp n^{1/3}/\log n\).
The two choices are independent. The theorem leaves open the products
between the other rows and between the other columns.

Take the [cubic native square](exact_bulk_cubic_balance.md) at fixed
width ratios. With its notation \(T,m,K\asymp n^{1/3}\), \(g=mK\),
\(n=Tg+\ell\), \(63g/64\le\ell<g\), \(4\mid g,\ell\) and \(m\ge64(T+1)\).
Both native Grams equal \(nI\) on the \((T-1)g\) fibre contrasts.
The remaining action, in unit fibre constants, is
\(L=-C_m\otimes H_K+I_m\otimes L_0\), where \(C_m\) is a skew
conference matrix, \(H_K\) is Hadamard, and
\[
 LL^{\mathsf T}=I_m\otimes((m-1)K I_K+L_0L_0^{\mathsf T}).
\]
For \(L^{\mathsf T}L\) replace \(L_0L_0^{\mathsf T}\) by its column
Gram. Every entry of \(L_0\) is an odd integer of magnitude at most
\(T\). The explicit complementary signing gives
\(\|L_0\|\le4.2T\sqrt K\), hence \(\|L\|=O(\sqrt n)\).
Unmarked matrix norms are Euclidean operator norms.

Attach a \(g\)-by-\(\ell\) right bank \(B\) by repeating each word
on all \(T\) coordinates of its fibre and a bottom bank \(E\) by the
transposed rule. With a sign corner \(F\) of order \(\ell\), the
action on the constants and the border becomes
\[
              \begin{pmatrix}L&\sqrt T B\\
                         \sqrt T E^{\mathsf T}&F\end{pmatrix}.       \tag{1}
\]
All contrasts retain both exact Gram identities regardless of these signs.

## Native targets and anchor words

Let \(k\) be the largest dyadic integer at most \(c_0 n^{1/3}/\log n\),
where \(c_0>0\) will be chosen small. Let \(I,J\) select the prescribed
row and column fibres as \(k\) columns of the identity of order \(g\).
Set
\[
 D=(nI_g-LL^{\mathsf T})I/T,\qquad
 D'=(nI_g-L^{\mathsf T}L)J/T.                                     \tag{2}
\]
The diagonal of either constant Gram is \(n-T\ell\), by taking the
diagonal entry for a physical native row or column of squared norm
\(Tg\). The dot product of two native rows in distinct fibres is the
corresponding entry of \(LL^{\mathsf T}/T\), by the same decomposition.
Rows from different conference groups are perpendicular. Since their
length \(Tg\) is a multiple of four, their distance is even, so their
row sums agree modulo four. Comparison with a row from a third group
gives this agreement for all native rows. All dot products between
different fibres are therefore multiples of four. The same holds on
the column axis. Each row sum of \(L\) is the corresponding physical
row sum, by the constant row sums of the individual native blocks.
The column sums agree in the same way.

Consequently \(I^{\mathsf T}D=J^{\mathsf T}D'=\ell I_k\).
Each remaining row of \(D\) or \(D'\) has at most one nonzero
coordinate, from its own conference group. Its magnitude is at most
\(KT<\ell/32\), since the entries of \(L_0\) have magnitude at most
\(T\). Also \(\|D\|+\|D'\|=O(n/T)=O(\ell)\).

Choose \(k\) orthogonal words of length \(\ell\) from the
[thin bank's two complete packets and short remainder](thin_clean_row_bank.md#two-complete-packets-and-a-short-remainder).
It has \(b=O(k)\) labelled column types, each with population
\(N_j\asymp N=\ell/k\). Keep coincident types separately labelled.
The two skew Hadamard packets furnish disjoint pairs whose signed
differences give \(2e_i\), \(1\le i\le k\). Use row-signed versions
of this bank for \(A=I^{\mathsf T}B\) and \(C=J^{\mathsf T}E\).
A row sign change preserves the signed pair property.
Write \(V\) for the \(k\)-by-\(b\) type matrix of \(A\), \(U\)
for that of \(C\). In particular \(AA^{\mathsf T}=CC^{\mathsf T}=\ell I_k\).

The column lattice of \(V\) is
\(\Lambda=\{z\in\mathbb Z^k:z_i\equiv z_j\bmod 2\}\).
There is a linear section \(P_V\) with \(VP_V=1\),
\(P_V\Lambda\subset\mathbb Z^b\) and
\(\|P_V y\|_\infty\le2\|y\|_\infty\). Fix one column \(v_*\) and
take \(a=y_k(v_*)_k\) copies of it. Represent the remaining vector
\(y-av_*\) by the disjoint pairs, with coefficient magnitudes
\(|y_i-a(v_*)_i|/2\) and the required signs. On \(\Lambda\) these
are integers. Conversely the columns of \(V\) are odd in every
coordinate, so their integer span lies in \(\Lambda\).
Define \(P_U\) in the same way. The maps \(\Pi_V=1-P_V V\) and
\(\Pi_U=1-P_U U\) are integral projections onto the respective
kernels, of induced maximum norm \(O(k)\).

## Exact native products and a real corner

Require \(BA^{\mathsf T}=D\) and \(EC^{\mathsf T}=D'\).
For a nonanchor row with score \(x\) from \(D\), the real row
\(w=xA/\ell\) has the correct score and maximum magnitude at most
\(1/32\). It is constant on each labelled class. Its real plus counts
are \(p_j=N_j(1+w_j)/2\). They satisfy
\(Vp=(x^{\mathsf T}+A\mathbf1)/2=:z\). Here \(z\in\Lambda\):
the entries of \(x\) are multiples of four, and the row sums of \(A\)
agree modulo four by orthogonality at length \(\ell\).

Round each coordinate of \(p\) to one of its neighbouring integers
with mean \(p_j\), obtaining \(Y\). Use the integer counts
\[
             p'=P_V z+\Pi_VY=p+\Pi_V(Y-p).
\]
Their score is exactly \(z\), their mean is \(p\), and each coordinate
error is \(O(k)\). Since \(k=o(N)\), all counts lie between zero and
the corresponding \(N_j\). In each type choose a uniform subset of
that many positions for the plus signs. Each sign has mean equal to
its prescribed entry of \(w\). Make the choices independently between
nonanchor rows and do the same for \(E\). The anchors were fixed and
already satisfy their equations. Including them gives
\[
 \mathbb E[B\mid A,C]=DA/\ell,\quad
 \mathbb E[E\mid A,C]=D'C/\ell,\quad
 BA^{\mathsf T}=D,\quad EC^{\mathsf T}=D'.                         \tag{3}
\]

The outstanding equations for the corner in (1) are
\[
 FA^{\mathsf T}=R=-E^{\mathsf T}L^{\mathsf T}I,\qquad
 CF=S=-J^{\mathsf T}L^{\mathsf T}B .
\]
They have the exact compatibility
\[
 CR=S A^{\mathsf T}=Z=-{D'}^{\mathsf T}L^{\mathsf T}I
                    =-J^{\mathsf T}L^{\mathsf T}D,\qquad
 \|Z\|=O(\ell\sqrt n),                                               \tag{4}
\]
by (2) and (3). The real array
\[
 M=RA/\ell+C^{\mathsf T}S/\ell-C^{\mathsf T}ZA/\ell^2              \tag{5}
\]
has both prescribed scores. We choose the banks so that every entry
of \(M\) has magnitude less than \(1/8\).

Indeed \(\mathbb E[RA\mid A,C]=\mathbb E[C^{\mathsf T}S\mid A,C]
=C^{\mathsf T}ZA/\ell\). Fix the row gauges of \(A\) and give the
rows of \(C\) independent uniform signs. For each entry of
\(C^{\mathsf T}ZA\) the vector of coefficients has Euclidean norm
at most \(\|Z\|\sqrt{k}\). Hoeffding's inequality and a union over
\(\ell^2\) entries give a gauge with
\(\max|C^{\mathsf T}ZA|=O(\ell\sqrt{kn\log n})\), entrywise.
Given the gauges, each entry of \(RA\) is a weighted sum over the
independent rows of \(E\), including the fixed anchors. Its coefficient
vector is \(-L^{\mathsf T}I A_{:,\beta}\), of norm \(O(\sqrt{nk})\).
For \(C^{\mathsf T}S\) use \(-LJ C_{:,\alpha}\) and the independent
rows of \(B\). Hoeffding and a union bound give simultaneous deviations
\(O(\sqrt{kn\log n})\) from the two conditional means with positive
probability. Thus (5) has maximum entry \(O(\sqrt{kn\log n}/\ell)\)
in magnitude. Taking \(c_0\) sufficiently small gives the stated
bound. The estimates use only independence across different bank rows.

## Rounding both sets of corner scores

Put \(W=(\mathbf1\mathbf1^{\mathsf T}+M)/2\). Its entries lie in
\([7/16,9/16]\). The binary row score at site \(\alpha\) is
\(z_\alpha=(R_{\alpha,:}^{\mathsf T}+A\mathbf1)/2\).
It lies in \(\Lambda\). In fact the entries of \(R\) are even since
\(g\) is even and \(L\) is odd. The difference of two selected rows
of \(L\) is even at each site. Its product with the sign column
\(E_{:,\alpha}\) is congruent modulo four to its product with the
all-ones column. The row sums of \(L\) agree modulo four, as shown
above. This gives a common residue modulo four for the coordinates
of \(R_{\alpha,:}\), and the row sums of \(A\) also have a common
residue. Transposition gives the corresponding assertion about
every binary column score and \(U\).

For each physical row take the real degree vector \(p_\alpha\) of
\(W\) by summing over each labelled column class. Round its coordinates
to floors or ceilings. Within any fixed row class \(i\) and column
class \(j\), arrange these first roundings so the total for
coordinate \(j\) differs from its original total by at most one:
round the sum of the fractional parts and assign that many ceilings
to positive fractional parts. Call the rounded vector \(Y_\alpha\).
Use \(P_V z_\alpha+\Pi_VY_\alpha\) for the provisional integer
degrees of that row. They have the required scores. Each individual
degree error is \(O(k)\). The error in each aggregate over row class
\(i\) is also \(O(k)\), because the aggregate error is
\(\Pi_V\sum_{\alpha\in i}(Y_\alpha-p_\alpha)\), and the vector inside
the projection has maximum norm at most one. Form provisional column
degrees by the transposed operation with \(U\).

Let \(P,Q\) be the integer tables of totals on pairs of classes coming
from row and column degrees respectively. The entries of \(H=Q-P\)
are \(O(k)\), and \(U H V^{\mathsf T}=0\). Indeed each of
\(UPV^{\mathsf T},UQV^{\mathsf T}\) equals \(CW A^{\mathsf T}\) by
the preserved one-sided scores. Split
\[
                H_1=P_U U H,\qquad H_2=(1-P_U U)H .
\]
Both are integral, have maximum entry \(O(k^2)\), and satisfy
\(H_1V^{\mathsf T}=0,\ U H_2=0\). Adjust the row totals by \(H_1\)
and the column totals by \(-H_2\), obtaining identical tables.

To make this adjustment within row class \(i\) of size \(N_i\asymp N\),
split each \(H_{1,ij}\) into \(N_i\) nearly equal integers of the
given total, using floors and ceilings also for negative entries.
Apply \(\Pi_V\) to each resulting vector. The mean is already in
the kernel. Thus the total is preserved and the deviation of each
projected vector from the mean has maximum norm \(O(k)\). Apply the
transposed rule to the column adjustments. The final integer degrees
differ from those of \(W\) by \(O(k+k^2/N)=o(N)\) at every site.

In a rectangle of types \(i,j\) let the final degrees be \(p_\alpha\)
and \(q_\beta\), the common total \(s\), and the side lengths
\(N_i,N_j\). The real entries
\[
 \frac{p_\alpha}{N_j}+\frac{q_\beta}{N_i}-\frac{s}{N_iN_j}
\]
have exactly those degrees. Each of the three fractions lies between
\(7/16-o(1)\) and \(9/16+o(1)\), so the displayed entries are strictly
between zero and one. Join a source to the rows with integer capacities
\(p_\alpha\), all row-column pairs with unit capacities, and the columns
to a sink with capacities \(q_\beta\). The real fill sends \(s\) units.
Integral maximum flow therefore gives a binary rectangle with those
degrees. Assemble these rectangles and convert the result back to signs
to meet both corner equations.

Equations (2)–(4) and the corner equations make the selected constant
directions exact \(n\)-eigenvectors of the respective Grams, including
all cross terms. Every physical axis in a selected fibre is a sum of
its constant part and a contrast. This gives the asserted \(kT\)
clean physical axes on each side. The contrasts alone give singular
multiplicity \((T-1)g=n-(g+\ell)\). For this fixed native square the
positive definite missing Gram still prevents completion of every fibre.
[Native border obstruction](exact_bulk_cubic_balance.md#can-a-different-border-complete-the-native-square)

[Integer replay with two prescribed fibres per axis](../tests/test_cubic_many_clean_fibres.py)
