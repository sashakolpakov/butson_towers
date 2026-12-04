# Testing a near-half join from \(O(d^2)\) sign entries

Let \(a<b\) be real Hadamard orders, \(n=a+b\), and \(d=b-a\).
Two sets of \(a\) prescribed orthogonal sign lines leave a \(b\)-square
corner in the join. We exhibit \(O(d^2)\) cells on which requiring
signs leaves at most one real orthogonal completion, for the deleted
panels chosen below. Rational linear programs recover the candidate.
After checking it, at most one further cell makes being signed on the
selected set equivalent to being a full sign matrix among completions
of the given exterior.

At every sufficiently large width \(4\mid n\) one may take
\(d=O(n^{21/40})\), giving \(O(n^{21/20})\) cells. For every fixed
\(\epsilon>0\) and \(A>0\), all but \(O_{\epsilon,A}(X/(\log X)^A)\)
multiples of four in \([X,2X]\) admit
\(d=O_\epsilon(n^{1/15+\epsilon})\). There the interval test below
gives \(d^2+1\) cells, taking a smaller \(\epsilon\) if necessary.
These bounds supply tests at the stated widths. Existence of a sign
completion still requires the candidate to pass.
[Near-half donor orders](partial_row_join.md)

## The residual parameter and the interval test

Take an order-\(a\) Hadamard matrix \(A\) and partition the rows of
two order-\(b\) Hadamard matrices as \([B;D]\) and \([C;E]\), where
\(B,C\) have \(a\) rows. The prescribed rows are \([A\ B]\) and
the prescribed columns consist of \(A\) above \(C^{\mathsf T}\).
The possible real orthogonal corners are precisely
\[
 Z=Z_0+E^{\mathsf T}WD/b,\qquad Z_0=-C^{\mathsf T}A^{\mathsf T}B/b,
 \qquad W^{\mathsf T}W=nI_d .
\]
The two full donor bases on the sides of the corner fix the leading
block and annihilate the two mixed blocks.
[Residual parametrization](two_sided_paley_panel.md#choosing-the-same-exterior-on-both-axes)

Choose \(d\) indices \(I\) for which the columns of \(E_I\) are
independent. Write \(p_i\) for row \(i\) of \(Z_0\), and \(e_i\) for
column \(i\) of \(E\). The corresponding corner row is
\[
              p_i+x_i^{\mathsf T}D,\qquad x_i=W^{\mathsf T}e_i/b,
              \qquad \|x_i\|^2=nd/b^2.                              \tag{1}
\]
The \(x_i\) for \(i\in I\) determine \(W\).

Every correction entry has magnitude at most \(d\sqrt n/b\). If
\(d\sqrt n<b\), the interval of possible values around a given
baseline entry has length less than two and contains at most one
sign. Choose any \(d\) independent columns \(D_J\). If an interval
on \(I\times J\) contains neither sign, no completion is signed on
that window. Otherwise read off its only possible signs and solve the
nonsingular matrix equation for \(W\). All interval comparisons are
exact by squaring nonnegative quantities. The final check below gives
the \(d^2+1\) bound.

## Selecting the columns

Let \(g_j\) be column \(j\) of \(D\). Then \(\|g_j\|^2=d\) and
\(\sum_jg_jg_j^{\mathsf T}=bI_d\). Define
\[
                  \mu=\max(1,\max_{j\ne k}|g_j^{\mathsf T}g_k|).
\]
We require \(d\mu=o(b)\). Choose the \(d\) rows of \(D\) uniformly
without replacement. For each pair of donor columns their products
over all \(b\) rows consist of equally many plus and minus signs.
The scalar Hoeffding bound for sampling without replacement and a
union bound over fewer than \(b^2\) pairs give
\(\mu=O(\sqrt{d\log b}+1)\) with probability tending to one. The
bound is directly checkable. In particular \(d\mu/b=
O(n^{-17/80}\sqrt{\log n}+n^{-19/40})\) at the all-order splits.
The choice of \(E\) only requires the rank it inherits from its donor.

We select a set \(S\) of \(O(d)\) distinct columns with rational
weights \(0<\alpha_j\le2\). For \(K=16\) they satisfy
\[
             KdI\preceq G:=\sum_{j\in S}\alpha_jg_jg_j^{\mathsf T}
                          \preceq 2KdI.                             \tag{2}
\]
Construct \(K\) successive sparsifiers with disjoint supports.
After removal of \(O(d)\) columns, the remaining Gram \(G_0\)
satisfies \(0.9bI\preceq G_0\preceq bI\) for large \(b\).
Indeed the operator norm of a nonempty removed Gram is at most
\(d+(\#\mathrm{removed}-1)\mu=o(b)\), by Gershgorin applied to the
Gram on its column indices.

Apply the vector sparsification theorem of Batson, Spielman and
Srivastava to the remaining vectors normalized by \(G_0^{-1/2}\).
It supplies at most \(64d\) selected indices with a weighted Gram
between \(G_0\) and \((81/49)G_0\) in the original coordinates.
Scale its weights by \(1.15d/b\). The result lies strictly between
\(dI\) and \(2dI\) with fixed relative slack. Round the weights down
to multiples of \(1/(10^5d^2)\) and omit zeros. The change in operator
norm is at most \(64d\cdot d/(10^5d^2)\), within that slack. The
upper Gram bound forces every remaining weight to be at most two.
Remove the selected indices before repeating. Summing the \(K\)
groups gives (2). The selection uses the constructive sparsification
algorithm, and the resulting rational bounds can be verified exactly.
[Batson, Spielman and Srivastava, Theorem 3.1](https://arxiv.org/pdf/0808.0163#page=5)

## Recovering a row by weighted absolute error

Fix \(i\in I\). On \(S\) let \(y_j\) be a nearest sign to \(p_{ij}\),
choosing \(+1\) at zero. Suppose \(p_{ij}+x_i^{\mathsf T}g_j\) is
in fact a sign at every selected cell. Wherever that sign differs
from \(y_j\), the correction has magnitude at least one. If \(T\)
denotes the discrepancy set and \(u=\sum_{j\in T}\alpha_j\), (1)
and (2) give
\[
                 u\le x_i^{\mathsf T}Gx_i\le 2Kd\,nd/b^2 .          \tag{3}
\]

For any nonzero \(t\), put \(z_j=t^{\mathsf T}g_j\).
Expanding the squared norm of \(Gt=\sum_j\alpha_jz_jg_j\) gives
\[
       \|Gt\|^2\le 2d\,t^{\mathsf T}Gt+
                    \mu\left(\sum_{j\in S}\alpha_j|z_j|\right)^2 .
\]
The first term bounds the diagonal contributions since
\(\alpha_j\le2\). Also \(\|Gt\|^2\ge Kd\,t^{\mathsf T}Gt\).
Weighted Cauchy–Schwarz therefore yields
\[
 \left(\frac{\sum_{j\in T}\alpha_j|z_j|}
             {\sum_{j\in S}\alpha_j|z_j|}\right)^2
 \le \frac{u\mu}{(K-2)d}
 \le \frac{2K}{K-2}\frac{nd\mu}{b^2}=o(1).                        \tag{4}
\]
Here \(n/b<2\), and the denominator of the ratio is positive by (2).
Thus the discrepancy set carries less than half the weighted absolute
value of every nonzero perturbation, for all sufficiently large
widths in the stated range.

Solve, in rational linear programming form,
\[
             \min_{x\in\mathbb R^d}
                     \sum_{j\in S}\alpha_j
                           |p_{ij}+x^{\mathsf T}g_j-y_j| .          \tag{5}
\]
If a signed row with the norm in (1) exists on \(S\), its coefficient
\(x_i\) is the unique minimizer. Its errors in (5) are supported on
\(T\). Perturbing by \(t\ne0\) increases the objective by at least
the weighted absolute value of \(z\) outside \(T\) minus that inside,
which is strictly positive by (4). The program attains its minimum
since (2) gives full rank. It has a rational optimum, and absolute
values require only linear inequalities.

Take one exact optimum for each \(i\in I\) and solve
\(W^{\mathsf T}e_i=bx_i\). Check \(W^{\mathsf T}W=nI\) and verify
that all entries on \(I\times S\) are signs. If either check fails,
no real orthogonal completion is signed on this window, since such
a completion would have supplied the unique optima proved above.
If the checks pass, this is the only compatible completion signed
there. Inspect the full corner. If it is signed, the result is
Hadamard. If some further entry is fractional or outside the sign
alphabet, add that one cell to the window. Its only former candidate
fails there. The same verification applies to the interval test
with \(J\) in place of \(S\).

The weights enter only the reconstruction. The constraints on the
at most \(64Kd^2+1\) physical cells ask only that their values be
signs. The last cell, if needed, depends on the fixed exterior.
The test uses the size of the real correction in (1) before reducing
any equations modulo a prime.
[What the homogeneous exterior equations can certify](exterior_denominator_obstruction.md)

The [exact decoder](../code/sign_window_join.py) implements the interval test
and the weighted test for supplied columns and rational weights. It checks
the spectral bounds on those weights. For each row it verifies a rational
primal and dual optimum before using the result to exclude a completion.
Selecting a sparsifier is a separate step.

## Alternating sign rounding and least squares

The same window admits a decoder using only rational linear algebra.
Let \(L I\preceq G\preceq U I\) be verified bounds for the weighted
Gram, and let \(A_{\max}=\max_j\alpha_j\). In one row, start at
\(x_0=0\). Round each \(p_{ij}+g_j^{\mathsf T}x_t\) to the nearest sign
\(y_j^{(t)}\), consistently choosing \(+1\) at zero, and set
\[
 x_{t+1}=G^{-1}\sum_{j\in S}\alpha_j g_j(y_j^{(t)}-p_{ij}).
\]
Suppose a true signed row on the window has coefficients \(x_*\)
satisfying (1). Write \(H_t=(x_t-x_*)^{\mathsf T}G(x_t-x_*)\)
and \(H_{\max}=Und/b^2\), so \(H_0\le H_{\max}\). The set of
incorrect rounded signs at step \(t\) has total weight \(u\le H_t\).
Each incorrect sign, including a wrong tie, requires an entrywise
prediction error of magnitude at least one.

On this set the weighted column Gram has operator norm at most
\(d A_{\max}+\mu u\). Indeed the diagonal entries of the Gram of
the vectors \(\sqrt{\alpha_j}g_j\) are at most \(d A_{\max}\).
The absolute off-diagonal quadratic form at any unit vector is
bounded by \(\mu(\sum_j\sqrt{\alpha_j}|v_j|)^2\le\mu u\).
The differences \(y_j^{(t)}-(p_{ij}+g_j^{\mathsf T}x_*)\) have
magnitude two on this set and vanish elsewhere. Applying its
operator bound to the vector of these differences multiplied by
\(\sqrt{\alpha_j}\), then using \(G^{-1}\preceq I/L\), gives
\[
             H_{t+1}\le \frac{4(d A_{\max}+\mu H_t)}L\,H_t .
\]
Consequently \(q=4(d A_{\max}+\mu H_{\max})/L<1\) gives
\(H_t\le q^t H_{\max}\) by induction. With (2), one has
\(q\le 1/2+O(nd\mu/b^2)\), so this is a strict contraction throughout
the asymptotic range of the window theorem.

Once \(H_t<L/d\), all the signs are correct because
\(|g_j^{\mathsf T}(x_t-x_*)|^2\le dH_t/L<1\).
The following update then equals \(x_*\) exactly. Thus \(H_{\max}<L/d\)
alone certifies one-step recovery. Otherwise, for \(q<1\), set
\(m=\lceil1/(1-q)\rceil\) and choose the smallest integer \(s\)
with \(2^s>H_{\max}d/L\). Bernoulli's inequality gives \(q^m\le1/2\).
At most \(ms+1\) updates suffice without computing a high rational
power. A fixed point may be checked immediately. In the asymptotic
range the bound is \(O(\log n)\). If neither finite test applies,
this decoder returns an inconclusive result. When the test applies,
any true completion would have supplied the recovered signs by the
cutoff. The window and full-corner checks above therefore apply
unchanged, including the optional witness cell.
[Exact iterative decoder](../code/iterated_window_join.py) ·
[Regression tests](../tests/test_iterated_window_join.py)

## A necessary absolute sum on every row and column

Write \(h=nd/b^2\). For a compatible corner let \(s\) be a sign row and
\(p\) its row in \(Z_0\). By (1), \(s-p=x^{\mathsf T}D\) with
\(\|x\|^2=h\). The rows used for \(p\) are perpendicular to the rows
of \(D\), so \(p\cdot s=\|p\|^2=a^2/b\).
Let \(T=\{j:p_js_j\le0\}\) and \(t=|T|\). For nonempty \(T\),
each coordinate of the correction on \(T\) has magnitude at least one.
The Gram of the \(t\) selected columns of \(D\) has diagonal \(d\)
and off-diagonal magnitudes at most \(\mu\). Bounding its largest
eigenvalue by its largest absolute row sum gives
\[
 t\le\sum_{j\in T}(1+|p_j|)^2\le h[d+(t-1)\mu],\qquad
 t\le \frac{h(d-\mu)}{1-h\mu}\quad(h\mu<1).
\]
Moreover
\[
 0\le \sum_j |p_j|-\frac{a^2}{b}=2\sum_{j\in T}|p_j|
 \le \frac h2[d+(t-1)\mu]
\]
when \(t>0\), since \((1+u)^2\ge4u\) for \(u\ge0\). The excess is zero
when \(t=0\). At every sufficiently large admissible width our choice of
omitted rows gives \(h\mu=o(1)\). Both the number of exceptions and the
absolute-sum excess are then \(O(d^2/n)=O(n^{1/20})\) per row.
If \(d\sqrt n<b\), each residual entry has magnitude less than one.
The integer test becomes the exact identity \(\sum_j|bp_j|=a^2\) on
**every** row. The same conclusions hold for the columns, using the
coherence of \(E\) for the quantitative bound. One may choose both sets
of omitted rows with the stated coherence. A single failed line excludes
the exterior without computing a residual orientation. The
[absolute-sum screen](../code/sign_window_join.py) checks the integer
inequalities on both axes. For each possible positive count \(t\) it
uses Cauchy–Schwarz to bound \(2\sum_T|p_j|\) by
\(2\sqrt{th[d+(t-1)\mu]}-2t\), and also allows count zero.

## What a diffusion can recover on a fixed exterior

For the same omissions, suppose the exterior admits a Hadamard completion with corner \(Z_*\). Start from **any** real orthogonal completion and round its corner signs, using either sign at zero. One further explicit correction recovers \(Z_*\). This holds at every time of every continuous diffusion confined to those real completions, even when its current matrix has few sign entries.

Indeed write \(W=\sqrt n\,U\), with \(U\in O(d)\), and use \(U_*\) for the completed matrix. In each physical row the squared distance from the target is bounded by
\[
 \frac{n}{b^2}\|e_i^{\mathsf T}(U-U_*)D\|_2^2
 =\frac{n}{b}\|e_i^{\mathsf T}(U-U_*)\|_2^2
 \le \frac{4nd}{b}.
\]
A wrong rounded sign contributes at least one before rounding. Therefore the rounded row \(r\) has at most \(4nd/b\) incorrect entries. Write \(z_*\) as a column and put \(K=D^{\mathsf T}D\). Orthogonal projection in (1) gives
\[
         (b-d)(z_*)_j=bp_{ij}+\sum_{k\ne j} K_{jk}(z_*)_k .
\]
Replace \((z_*)_k\) on the right by \(r_k\), and take its sign. The change has magnitude at most \(8nd\mu/b<b-d\) for all sufficiently large widths under \(d\mu=o(b)\). This recovers every sign simultaneously. The proof tolerates additional readout errors as long as the total errors in each input row are strictly less than \((b-d)/(2\mu)\). Verify the completed integer Gram before accepting an output. Hence for **any** law on these exteriors and any law on the real residual matrices conditional on them, the probability of producing a verified Hadamard matrix by this correction is exactly the probability that the chosen exterior admits one. The existence question is now entirely in the choice of the three exterior blocks. [Full-row projection decoder](join_corner_decoding.md#recovering-each-row)

The initial rounding is closer than the row energy bound alone suggests.
For an arbitrary orientation the difference from \(Z_*\) in a row is
\(v^{\mathsf T}D\) with \(\|v\|^2\le4h\). For \(t\) wrong roundings, the
same column Gram bound gives \(t\le4h[d+(t-1)\mu]\) when \(t>0\).
Thus there are at most \(O(d^2/n)=O(n^{1/20})\) sign errors per row,
uniformly in the orientation. More directly, every entry differs from the
correct sign by at most \(2d\sqrt n/b\). Whenever \(2d\sqrt n<b\),
every orientation rounds to the full Hadamard matrix without correction.
The almost-all split at the start of this note meets this condition.
The [orientation readout](../code/join_diffusion_readout.py) compares
each entry to zero exactly for any orientation represented by a rational
matrix up to a scalar factor. It returns the full integer Gram-verified
matrix on success and checks the finite recovery hypotheses before issuing
an exclusion.

That distinction matters for a diffusion that waits for an exact hit. For ordinary rotation-invariant Brownian motion on \(O(d)\), \(d\ge3\), starting from a different orientation, the probability of ever reaching the unique fully signed orientation is zero. To see this, choose a column where the two orientations differ. Under Brownian rotations in all coordinate planes, this column evolves by spherical Brownian motion on \(S^{d-1}\), up to a constant clock factor. In fact the rotation generators \(x_i\partial_j-x_j\partial_i\) have sum of squares equal to the spherical Laplacian. For angular distance \(r\) from the target column the radial generator is therefore proportional to \(\partial_r^2+(d-2)\cot(r)\partial_r\). On \(0<r<R<\pi\) its scale function has derivative \((\sin r)^{-(d-2)}\). Its integral diverges at zero. Stopping that scale function at the first hit of either \(\eta\) or \(R\) shows that the probability of hitting \(\eta\) before \(R\) tends to zero as \(\eta\downarrow0\), for each starting radius strictly between them. Any first hit of the target would have a rational time before it at positive radius in this neighborhood with no intervening exit. The Markov property and a countable union exclude such a hit. The sign correction above succeeds on the entire residual group whenever the exterior is viable.

### Drift inside the Birkhoff polytope

The residual Brownian diffusion induces a continuous process of doubly
stochastic matrices. Let \(U_t\) have generator one half the sum of the
squared coordinate-plane rotation fields. With \(g_j=D_{:j}\), write
\[
 f_{ij}(t)=e_i^{\mathsf T}U_tg_j,\qquad
 M_{ij}(t)=\frac{f_{ij}(t)^2}{bd}.
\]
Both margins of \(M_t\) are one by \(DD^{\mathsf T}=EE^{\mathsf T}=bI\)
and \(\|e_i\|^2=\|g_j\|^2=d\). This holds for every path. For \(d\ge2\)
the generator on \(f=f_{ij}\) is \(Lf=-(d-1)f/2\), since each coordinate
is moved by \(d-1\) planes. The sum of the squared first derivatives is
\(\|e_i\|^2\|U_tg_j\|^2-f^2=d^2-f^2\), by the squared area formula for
two vectors. Itô's formula gives
\[
 LM_{ij}=d(1/b-M_{ij}),\qquad
 \mathbb E[M_{ij}(t)\mid U_0]=1/b+e^{-dt}(M_{ij}(0)-1/b).
\]

This drift toward the matrix with entries \(1/b\) can coexist with a
drift away from a Hadamard matrix. If a signed corner \(Z_*\) exists,
then \(\langle Z_0,Z_*\rangle=a^2\), since their difference is
perpendicular to \(Z_0\). The squared distance from \(Z_t\) to \(Z_*\)
is \(2nd\) minus a linear function of \(U_t\). Hence
\[
 \mathbb E[\|Z_t-Z_*\|_F^2\mid U_0]
 =2nd+e^{-(d-1)t/2}\bigl(\|Z(0)-Z_*\|_F^2-2nd\bigr).
\]
In particular the mean distance squared increases when started close
to the solution. The deterministic rounding and correction still recover
the same matrix at every time.

## A distance test for choosing the exterior

For an exterior and a proposed sign corner \(S\), the least squared distance
from \(S\) to a real orthogonal corner is exactly
\[
 T(S)=2b^2-2\langle S,Z_0\rangle
          -\frac{2\sqrt n}{b}\|E S D^{\mathsf T}\|_* .
\]
Here the pairing is the sum of the entrywise products and the last norm is
the sum of the singular values of a \(d\)-square matrix. Indeed, both
corners have squared norm \(b^2\). Maximizing the remaining trace pairing
over \(W/\sqrt n\in O(d)\) gives the sum of the singular values by aligning
the two singular bases. This computation includes both components of \(O(d)\).

Suppose \(n\ge64\) and \(a\ge2\). If
\[
 T(S)<\tau_n=\bigl(\sqrt{n+4\sqrt{n-2}}-\sqrt n\bigr)^2 ,
\]
the exterior admits a full Hadamard matrix. Take an orthogonal corner
attaining the minimum and round to the nearest signs. The squared distance
to this rounding is at most \(T(S)\). The [one-entry repair theorem](orthogonal_rounding_threshold.md)
now applies. If the rounded square requires one change, its erroneous row
has nonzero dot product with every other row. The prescribed rows are
mutually orthogonal, so the erroneous row lies in the corner rows.
The same argument on columns puts the change inside the corner.

In fact for \(d/b\le1/4\) the nearest rounding already works in this range.
If it needed the repair to \(H\), the real square \(Y\) attaining the
minimum would satisfy \(\|Y-H\|_F<\sqrt{\tau_n}+2<4\). Its difference
from \(H\) is supported in the corner, where it has the form \(E^{\mathsf
T}VD/b\). Its Frobenius norm is \(\|V\|_F\), and each entry has magnitude
at most \((d/b)\|V\|_F<1\). A wrongly rounded sign requires distance at
least one from the correct sign at that entry.

Thus the minimum of \(T(S)\) over all sign corners is either zero or at
least \(\tau_n\), which tends to four. For any joint law on exteriors and
proposed sign corners, the chance that the exterior admits a Hadamard
matrix is at least \(1-\mathbb E[T(S)]/\tau_n\). This is a criterion one
can apply to a new law without simulating its residual diffusion. An
estimate below \(\tau_n\) at every sufficiently large order is open.

For the reference distribution that independently switches the rows and
columns of \(A\) by uniform signs, one can locate this minimum on its
actual scale. Write \(T_* = \min_S T(S)\). The residual
\(E^{\mathsf T} W D/b\) has squared norm \(nd\); its pairing with any
sign corner is at most \(b\sqrt{nd}\). The maximum of the pairing over
\(W\) is nonnegative, since both \(W\) and \(-W\) are allowed. Maximizing
also over \(S\) therefore gives
\[
 2b^2-2\|Z_0\|_{1,\mathrm{entry}}-2b\sqrt{nd}
 \ \le\ T_*\ \le\ 2b^2-2\|Z_0\|_{1,\mathrm{entry}} .
\]
For \(d=o(b)\), the [independent-switch estimate](join_pair_probability.md#the-independent-switch-estimate)
gives \(\|Z_0\|_{1,\mathrm{entry}}/b^2\to\sqrt{2/\pi}\) in probability,
with exponentially small tails for each fixed deviation. Thus
\[
         T_*/b^2\ \longrightarrow\ 2(1-\sqrt{2/\pi}).
\]
This already optimizes over every residual orientation and every sign
corner. Independent switching leaves a squared distance proportional to
the area of the corner with probability \(1-\exp(-\Omega(n))\).

### How far the exterior must move

This estimate also constrains a continuous process allowed to change the
exterior. Compare its independently switched start with any later exterior
of the same dimensions built from valid Hadamard donors. Count changes
in the three prescribed sign blocks at the two endpoints, in their common
row and column labels. The intermediate matrices can be fractional.
For each fixed
\[
                 c<\frac{1-\sqrt{2/\pi}}{24},
\]
with probability \(1-\exp(-\Omega_c(n))\) every exterior admitting a
Hadamard completion differs from that start in at least \(cn^2\) entries.
The assertion is simultaneous over later exteriors, including ones
chosen using the observed path.

Indeed let \(\rho\) be the Frobenius distance of \(Z_0\) to the nearest
sign corner. Then \(\rho^2=a^2+b^2-2\|Z_0\|_{1,\mathrm{entry}}\), so
\(\rho/b\) concentrates at \(\kappa=\sqrt{2(1-\sqrt{2/\pi})}\). At a
compatible exterior \(\rho'\le\sqrt{nd}\) by the residual norm. Distance
to a set is 1-Lipschitz. Telescoping \(C^{\mathsf T}A^{\mathsf T}B/b\)
and using \(\|B\|_{\rm op}=\|C\|_{\rm op}=\sqrt b\),
\(\|A\|_{\rm op}=\sqrt a\), for each valid exterior, gives
\[
 |\rho-\rho'|\le\|A-A'\|_F+
 \sqrt{a/b}\,(\|B-B'\|_F+\|C-C'\|_F)
 \le 2\sqrt{(1+2a/b)\,t}
\]
for \(t\) changed signs. Since \(b/n\to1/2\), \(a/b\to1\) and
\(\sqrt{nd}=o(b)\), this gives the asserted constant. The changes can
accumulate over successive parts of a path. The lower bound concerns
the net displacement from its start.

For a continuous Itô process of the three exterior blocks, write its
displacement as a continuous local martingale plus a drift of finite
variation. Let \(Q_t\) be the sum of the coordinate quadratic variations
of the martingale and \(V_t\) the total Euclidean variation of the drift
up to time \(t\), counting each physical entry once. For fixed
\(0<c<(1-\sqrt{2/\pi})/24\), the probability of reaching a compatible
exterior of this split by time \(t\) is at most
\[
   \exp(-\Omega_c(n))+
       \frac{\mathbb E Q_t+\mathbb E V_t^2}{cn^2}.
\]
On the good starting event just proved, a hit requires Euclidean
displacement at least \(2\sqrt c\,n\). If \(V_t<\sqrt c\,n\), the
martingale norm must reach \(\sqrt c\,n\). Stopping the squared
martingale norm minus its total quadratic variation at this first
crossing bounds its probability by \(\mathbb E Q_t/(cn^2)\).
Localization justifies the bound whenever the expectation is finite.
Markov's inequality bounds the other event by \(\mathbb E V_t^2/(cn^2)\).
The estimate allows adaptive drift and dependent Brownian coordinates.
