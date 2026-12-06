# A sign matrix at the prescribed order with every singular value near its target

For every sufficiently large multiple \(n\) of four there is an \(n\)-square
sign matrix \(Z\) for which
\[
  \max_j\left|\frac{\sigma_j(Z)}{\sqrt n}-1\right|
      =O(1/\log n),\qquad
  \#\{j:\sigma_j(Z)\ne\sqrt n\}=O(n^{2/3}(\log n)^4).
  \tag{1}
\]
The exact singular values come from an explicit subspace of fibre contrasts,
on both axes. The remaining directions require a border whose width is
fixed by \(n\). The earlier equal-cell construction built a slightly larger
square and passed to a minor, losing the lower bound on its smallest singular
values. Here the cell sizes vary, and we build the border at its final width.
Exact orthogonality on the remaining subspace is open.
[Earlier cubic bound](cubic_border_singular_values.md)

## A rectangular sign matrix for the complement of a partition

Let \(g\) be a Hadamard order. Partition its coordinates into \(d\) nonempty
cells, each of size between \(c v\) and \(C v\) for fixed \(c,C>0\).
Write \(S\) for the \(g\)-by-\(d\) matrix of normalized cell indicators,
\(P=SS^{\mathsf T}\), and \(\ell=g-d\). Suppose \(v/(\log g)^4\to\infty\).
There exist a sign matrix \(B\) of size \(g\)-by-\(\ell\) and an isometry
\(O:\mathbb R^\ell\to\operatorname{im}(I-P)\) onto that subspace with
\[
 \|B/\sqrt g-O\|_{\rm op}
   \ll \frac{\log g}{v^{1/4}}+\frac{\log g}{\sqrt g}.
 \tag{2}
\]
Constants may depend on the two bounds on cell size.

Split the columns of a Hadamard matrix divided by \(\sqrt g\) into
\([R_0,U_0]\) of widths \(d,\ell\). Multiply every row by an independent
uniform sign, obtaining \([R,U]\). Put \(C_0=S^{\mathsf T}R\) and
\(D=S^{\mathsf T}U\). With positive probability both bounds
\[
 \|C_0\|_{\rm op}\ll\sqrt{\log g/v},\qquad
 \max_{a,j}|D_{aj}|\ll\sqrt{\log g/g}
 \tag{3}
\]
hold. Indeed \(C_0\) is a sum of independent signed rank-one matrices,
one for each row. On the left, its matrix variance is
\((d/g)S^{\mathsf T}S\). On the right, it is bounded by
\((\max_i\|S_{i,:}\|^2)R_0^{\mathsf T}R_0\). Both are \(O(1/v)\) in
operator norm. Apply the matrix Rademacher inequality by symmetric dilation.
For the second bound, the squared coefficient norm of each scalar sum is
\(1/g\), so the scalar sign tail bound and a union bound apply. The constants
can make each failure probability less than \(1/10\).
[Tropp, Theorems 1.2 and 1.6](https://arxiv.org/abs/1004.4389)

Fix such row signs. The norm of \(D\) is at most one, and its columns
have norm \(O(\sqrt{d\log g/g})\). Choose a diagonal \(d\)-square matrix
\(J\) of independent uniform signs. Each entry of \(\sqrt g RJD\) is a
sign sum with squared coefficient norm \(\|D_{:,j}\|^2\). Thus one choice
of \(J\) gives \(\|\sqrt g RJD\|_{\max}\ll\log g/\sqrt v\).
Also \(\|\sqrt g PU\|_{\max}\ll\sqrt{\log g/v}\), since each row of \(S\)
has just one nonzero entry. Define
\[
 V=(I-P)U+RJD .
\]
The entries of \(\sqrt g V\) differ from the signs of \(\sqrt g U\) by
at most \(\delta=C_1\log g/\sqrt v=o(1)\). Its two relevant Gram identities
follow from \(U^{\mathsf T}R=0\) and \(J^2=I\):
\[
 V^{\mathsf T}V
   =I-D^{\mathsf T}(C_0J+JC_0^{\mathsf T})D,\qquad
 S^{\mathsf T}V=C_0JD.
 \tag{4}
\]

Put \(M=\sqrt g V/(1+\delta)\). Its entries have magnitudes in
\([(1-\delta)/(1+\delta),1]\). Independently round each entry to a sign
with that entry as its mean. In the resulting \(B-M\) each summand has
norm at most two and the row and column variance matrices have norms
\(O(g\delta)\). Rectangular matrix Bernstein gives a choice with
\(\|B-M\|_{\rm op}\ll\sqrt{g\delta\log g}+\log g\).
Writing \(\epsilon=\log g/v^{1/4}+\log g/\sqrt g\), we obtain
\(\|B/\sqrt g-V\|=O(\epsilon)\). By (3) and (4), the map
\(V'=(I-P)B/\sqrt g\) satisfies \(\|(V')^{\mathsf T}V'-I\|=O(\epsilon)\)
and \(\|V'-B/\sqrt g\|=O(\epsilon)\). Its domain and target both have
dimension \(\ell\). Its polar factor
\(V'((V')^{\mathsf T}V')^{-1/2}\) proves (2).

## Tuning the local ranks to the prescribed width

Set \(x=n^{1/3}\) and take the least dyadic \(v\ge(\log n)^8\). The
one-sided width estimate supplies \(m=(p+1)(r+1)\asymp x\sqrt v\)
for distinct primes \(p,r\equiv3\bmod4\), dyadic \(K\asymp x\), and
a symmetric Hadamard order \(t\asymp x/\sqrt v\). With \(T=t-1\) and
\(g=mK\), its estimates are
\[
 \begin{gathered}
 n=t((m-1)K+u)+4b,\qquad d=tg-n,\qquad \ell=n-Tg=g-d,\\
 d/(g/v)=1+O(n^{-1/96}),\qquad vt/m=1+O(n^{-1/96}),\\
 0\le u\ll K n^{-1/96},\qquad 0\le b\ll K/\sqrt v .
 \end{gathered} \tag{5}
\]
To check the logarithmic parameter in the cited proof, its prime scale
is \(P_*=(vn/K)^{1/4}\asymp n^{1/6}v^{1/4}\).
Its dyadic grid \(Q=x^{o(1)}\) still gives \(vQ=P_*^{o(1)}\);
the target interval has length \(P_*^{-1/16}/(10vQ)\).
The Fourier error \(P_*^{-197/2688+o(1)}\log P_*\) and the smoothing
tail there are each little-oh of that length. All integer width estimates
then hold with error \(O(P_*^{-1/16})=O(n^{-1/96})\).
[One-sided width estimate](reciprocal_paley_product_tuning.md#a-one-sided-shrinking-window)

Choose integers \(d_i\in\{\lfloor d/m\rfloor,\lceil d/m\rceil\}\)
with sum \(d\), one for each site \(1\le i\le m\). In site \(i\) split
its \(K\) coordinates into \(d_i\) cells of sizes \(c_{ia}\) differing
by at most one. Uniformly in the site and cell,
\[
 d_i\asymp K/v,\qquad c_{ia}/v=1+O(n^{-1/96}+v/K+1/v).
 \tag{6}
\]
Write \(S_i\) for the unnormalized indicator matrix of these cells and
\(C_i=S_i^{\mathsf T}S_i=\operatorname{diag}(c_{ia})\). By the theorem
of Alexeev, Jasper and Mixon there is a sign matrix \(G_i\) of side \(d_i\)
with every singular value \((1+O(d_i^{-\gamma}))\sqrt{d_i}\) for some
absolute \(\gamma>0\). Their condition-number estimate gives this form
because the squared singular values have mean \(d_i\).
[Alexeev, Jasper and Mixon, Theorem 1](https://arxiv.org/html/2511.14653v2#S2)

For a row permutation \(\Pi_i\) to be chosen, put
\(E_i=\Pi_i S_iG_iS_i^{\mathsf T}\). This sign matrix has rank \(d_i\).
Between its normalized right and left cell indicators
\(S_i C_i^{-1/2}\) and \(\Pi_i S_i C_i^{-1/2}\), its matrix is
\(C_i^{1/2}G_i C_i^{1/2}\). It annihilates the right complement, and
its transpose annihilates the left complement. Its nonzero singular values
are all \((1+O(1/v))\sqrt{Kv}\), by (5), (6) and the bounds on the
extreme singular values of a product. Let \(P_R,P_L\) project onto the
two global cell-indicator spaces. Since
\[
 T^2Kv/n=(1-1/t)^2(vt/m)(tg/n)=1+O(n^{-1/96}),
\]
the operator \(T\bigoplus_i E_i/\sqrt n\) differs by \(O(1/v)\) in norm
from a partial isometry \(O_*\) with initial space \(P_R\) and final
space \(P_L\). Here and below we identify a projector with its range
when specifying the domain of an isometry.

## Removing the positions already used by the cubic coefficients

Let \(P_0,Q_0\) be the cubic construction's disjoint weighing
coefficients of order \(K\) and respective weights \(u,b\). Write
\(M_0=|P_0|+|Q_0|\) entrywise. We can choose the permutations above so
that, simultaneously for every site,
\[
 \|E_i\odot M_0\|_{\rm op}\ll\sqrt{v(1+u+b)} .
 \tag{7}
\]
Here \(\odot\) denotes the entrywise product. Each occupied mask level,
apart from the identity level, is
\(J_\rho\otimes\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)
\otimes I\otimes M_{\rm aux}\), with \(\rho=2^{j-1}\) and a zero-one
auxiliary matrix of side 16. The identity level has \(\rho=1\).
On fixing one pair of auxiliary indices, the level consists of disjoint
\(\rho\)-square rectangles with disjoint row sets and disjoint column
sets. Up to separate permutations this is a direct sum. There are at
most 256 auxiliary pairs. An occupied level has \(\rho\le u+b\).
[Support of the dyadic coefficients](dyadic_two_weight_seed.md#allocating-the-digits)

Choose each \(\Pi_i\) uniformly. For one rectangle with fixed column
set \(J_0\), the permuted rows meeting it form a uniform sample of
\(\rho\) distinct rows of the original matrix. Restrict the original
rows to \(J_0\) and denote them by \(w_j^{\mathsf T}\). Then
\(\|w_j w_j^{\mathsf T}\|=\rho\), while
\(\|\sum_j w_j w_j^{\mathsf T}\|\le\|E_i\|^2\ll Kv\).
The expected sum for the sample has norm at most \(C_2\rho v\).
Matrix Chernoff for sampling without replacement gives probability at
most \(\rho e^{-c_2 v}\) that this rectangle's squared norm exceeds
\(C_3\rho v\). The upper mean bound suffices in the exponential
Markov estimate, on increasing \(C_3\) by an absolute factor.
There are at most \(256mK(2+\log_2 K)\) rectangles to check. Their joint
bound holds with positive probability since \(v\gg\log n\); no
independence of rectangles is needed. Add the bounds over auxiliary
pairs, and then the geometric series in \(\sqrt\rho\) over occupied
levels, to obtain (7).
[Tropp, Theorem 2.2](https://tropp.caltech.edu/papers/Tro11-Improved-Analysis-preprint.pdf#page=4)

Fix these permutations and let \(D_i=E_i-E_i\odot M_0\).
Use the skew conference matrix \(C_m\), symmetric Hadamard matrix \(H_K\)
and normalized symmetric Hadamard core \(A\) of side \(T\) from the
cubic construction. Set \(U_0=C_m\otimes H_K+I_m\otimes P_0\) and
\(V_0=I_m\otimes Q_0\). The native square
\[
   U_0\otimes A+V_0\otimes(J_T-2I_T)+(\bigoplus_iD_i)\otimes J_T
\]
has sign entries. On each eigenspace of \(A\) perpendicular to the
constant vector its action is \(\lambda U_0-2V_0\) with
\(\lambda=\pm\sqrt t\). Both Grams there equal \(nI\), by the cubic
coefficient identities and (5). The transpose also preserves these
contrasts. On normalized fibre constants the action is
\[
 L_{\rm nat}=-C_m\otimes H_K+I_m\otimes[-P_0+(T-2)Q_0]+T\bigoplus_iD_i .
\]
Thus (7) bounds \(\|L_{\rm nat}-T\bigoplus_iE_i\|\) by
\[
 O\big(\sqrt g+\sqrt u+T\sqrt b+T\sqrt{v(1+u+b)}\big)
      =O(\sqrt n\,v^{-1/4}),
\]
using \(1+u+b=O(x/\sqrt v)\). The two Gram identities and the conference
construction used here are given in the [cubic construction](exact_bulk_cubic_balance.md).

## Attaching the two borders

The tensor of the two Paley Hadamard matrices of sides \(p+1,r+1\) and
the Walsh matrix of side \(K\) supplies a Hadamard matrix of order \(g\).
Apply (2) separately to the left and right partitions. We obtain
\(g\)-by-\(\ell\) sign matrices \(B_L,B_R\) whose normalized operators
are within \(O(1/\log n)\) of isometries \(O_L,O_R\) onto
\(P_L^\perp,P_R^\perp\), respectively. For the square corner \(F\) crop
any \(\ell\) rows and columns of the least Walsh order at least \(\ell\).
Then \(\|F\|\le\sqrt{2\ell}\).

Repeat each row of \(B_L\) along its native \(T\)-site fibre for the
right border, and repeat the columns of \(B_R^{\mathsf T}\) for the
bottom border. The square now has order \(Tg+\ell=n\). Both borders
annihilate contrasts on the appropriate axis, leaving all \((T-1)g\)
exact singular values. On the fibre constants and the \(\ell\) added
coordinates its normalized matrix and an orthogonal comparison are
\[
 \frac1{\sqrt n}
 \begin{pmatrix}L_{\rm nat}&\sqrt T B_L\\
                 \sqrt T B_R^{\mathsf T}&F\end{pmatrix},\qquad
 \begin{pmatrix}O_*&O_L\\ O_R^{\mathsf T}&0\end{pmatrix}.
\]
In the second matrix the upper-left block has Grams \(P_R,P_L\).
The border ranges are their respective complements; the cross products
vanish on both axes and both complete Grams are identities. The two
displayed matrices differ in operator norm by \(O(1/\log n)\):
the native estimate was proved above, \(\sqrt{Tg/n}=\sqrt{1-\ell/n}\),
and \(\sqrt{\ell/n}=O(\sqrt{g/n})=o(1/\log n)\).
The singular-value perturbation bound gives the first assertion of (1).
The dimension outside the contrast space is \(g+\ell\le2g
=O(n^{2/3}(\log n)^4)\), proving the second.
[Exact controls for the two border identities and the literal sign square](../tests/test_cubic_full_spectrum.py)
