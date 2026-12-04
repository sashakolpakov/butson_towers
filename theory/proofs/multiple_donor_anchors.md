# Several exact rows and columns of a repaired Hadamard crop

Let \(n\) be a sufficiently large multiple of four and put
\(\ell=\log(2n)\). The [prescribed-corner construction](prescribed_hadamard_corner.md)
gives a Hadamard donor of order \(N=n+d\), where
\(d=(\log n)^{o(1)}\). Write it, after independent sign switches, as
\[
 \begin{pmatrix} A&E^{\mathsf T}\\ F&D\end{pmatrix}.
\]
Here \(D\) is Hadamard of order \(d\), both panels \(E,F\) have first
row all ones and squared row Gram \(nI_d\), and every sign type with first
coordinate \(+1\) occurs \((1+o(1))n/2^{d-1}\) times in each panel,
uniformly. Use the integer matrix \(W\) of that construction.
Its two Grams equal \(nI_d\), and every entry of \(Wz,W^{\mathsf T}z\)
for a sign vector \(z\) is congruent to \(\tau=2(n/4)\) modulo four.

**Theorem.** For every integer \(t\ge1\) such that
\[
       k=d+t,\qquad G=2^{k-1}\le \sqrt n/\ell^{20},               \tag{1}
\]
one can construct an \(n\)-square sign matrix \(Z\) with
\[
       ZF^{\mathsf T}=E^{\mathsf T}W,\qquad EZ=WF.               \tag{2}
\]
There are \(t\) rows each orthogonal to every other row, and \(t\)
columns each orthogonal to every other column. On each axis \(d+2t\)
linearly independent specified directions have squared Gram exactly
\(n\). Each line differs from its donor line in \(O(k^3\sqrt n)\)
signs. At every sufficiently large order the admissible range reaches
\(t=\tfrac12\log_2 n-d-O(\log\log n)\).

The last rounding is a continuous martingale in the sign cube with (2),
all the designated lines, and their orthogonality identities fixed.
Dephasing any one designated row and column gives the exact normalized
design margins throughout this rounding. With probability at least
\(1-n^{-2}\), every singular value stays within
\(O(n^{1/4}\ell^2)\) of \(\sqrt n\) uniformly in time. The theorem
controls the other \(n-d-2t\) singular values to this accuracy.

## Choosing the words before rounding the square

After \(m\) choices, let \(I_m,J_m\) be the ordered lists of row and
column labels. Let the columns of \(V_m,U_m\) be the chosen row words
(transposed) and column words respectively. Maintain
\[
 Fv_a=W^{\mathsf T}E_{:,i_a},\quad Eu_a=WF_{:,j_a},\quad
 V_m^{\mathsf T}V_m=U_m^{\mathsf T}U_m=nI_m,\quad
 v_a(j_b)=u_b(i_a).                                             \tag{3}
\]
We also maintain near-equal type sizes in
\([F;V_m^{\mathsf T}]\) and \([E;U_m^{\mathsf T}]\). At a given
step write \(g=2^{d+m-1}\). Assume for now that each size is between
\(n/(2g)\) and \(2n/g\).

For an \(F\)-type class \(S\), \(\|A\mathbf1_S\|^2\le N|S|\).
Thus all but \(O(g^2\ell^4)\) row labels have
\(\left|\sum_{j\in S} A_{ij}\right|\le |S|/\ell^2\) simultaneously
for every class. Also
\(\sum_i\sum_{a\le m}|(Av_a)_i|^2\le mNn\).
All but at most \(n/4\) labels have the inner sum at most \(4(m+1)N\).
By (1) there is a fresh label \(i\) satisfying both conditions.
Choose \(j\) independently on the other axis by the transposed argument.
These bounds hold conditional on all previous choices.

Start the new row \(v\) from row \(i\) of \(A\). At \(J_m\) insert the
values required by (3). Pin those sites and site \(j\), the last at
\(A_{ij}\). Start the column \(u\) with the corresponding transposed
prescription. Each initial change uses at most \(m\) flips. For the
new row the desired scores against \([F;V_m^{\mathsf T}]\) are
\((W^{\mathsf T}E_{:,i},0)\). Half the difference of current and
desired scores has maximum norm \(O(\sqrt{nk})\). For the old panel use
\(AF^{\mathsf T}=-E^{\mathsf T}D^{\mathsf T}\) and
\(\|W^{\mathsf T}E_{:,i}\|=\sqrt{nd}\); for the additional coordinates
use the chosen sum-of-squares bound. The inserted border contributes
at most \(2m\) in each coordinate before division by two.

This half-difference belongs to
\(\Lambda_a=\{y\in\mathbb Z^a:y_j\equiv y_1\pmod2\}\), with
\(a=d+m\). Indeed every row of \(F\) has an even number of minus
signs since its first row is all ones and \(4\mid n\).
For any sign word \(x\) its old panel scores are therefore
\(\sum x\bmod4\). Every previous \(v_b\) has
\(\sum v_b=\tau\bmod4\) from (3), hence
\(v_b^{\mathsf T}x=\sum x-\tau\bmod4\). All full score discrepancies
are even and congruent modulo four. The column argument uses \(E,U_m\).

Write \(P\) for the \(a\)-by-\(2^{a-1}\) matrix of canonical types.
There is a linear right inverse \(L\) integral on \(\Lambda_a\).
For \(y\) use weight \((y_1-y_j)/2\) on type \(\mathbf1-2e_j\) for
\(2\le j\le a\), and put the remaining weight needed to sum to \(y_1\)
on \(\mathbf1\). Then \(\|Ly\|_1\le 2a\|y\|_\infty\).
Apply it to the half-difference and flip plus or minus entries as
indicated in each type. Each cell flipped contributes its old sign
times its type to half the score change. Each type contains at least
\((1/2-O(\ell^{-2}))|S|-m-1\) available sites of either sign.
The total \(h=C k^{3/2}\sqrt n\) allowed flips, for a fixed sufficiently
large \(C\), is \(o(\min_S |S|/\ell^2)\) by (1); it includes the
initial border changes. This proves (3) at step \(m+1\), with both new
words within Hamming distance \(h\) of their native donor lines.
Each old class splits in the ratio
\(\tfrac12(1+O(\ell^{-2}))\) on either side. Over \(O(\ell)\)
steps the relative distortions multiply to \(1+O(\ell^{-1})\).
Together with the donor's initial uniform estimate this proves the
assumed interval for every intermediate size by induction. Removing
the final \(t\) designated labels from each axis leaves multiplicities
\(n_e,m_f=(1+o(1))n/G\).

## A fractional matrix with all designated actions

Write \(V=V_t,U=U_t,I=I_t,J=J_t\); let \(P_I,P_J\) denote the
corresponding coordinate inclusion matrices. Form two \(n\)-by-\((d+2t)\)
matrices
\[
      R=[F^{\mathsf T},\sqrt n P_J,V],\qquad
      L_0=[E^{\mathsf T}W/\sqrt n,U,\sqrt n P_I].
\]
By (3) their Grams are identical, say \(K\). Each diagonal block is
\(nI\). The off-diagonal blocks have norm \(O(k\sqrt n)\):
for example the columns of \(FV\) have norm \(\sqrt{nd}\), and
\(P_J^{\mathsf T}V\) has sign entries. Hence
\(K=nI+O_{\rm op}(k\sqrt n)\); both matrices have full column rank.
Let \(Q_L,Q_R\) project onto their column spaces and set
\[
   S=\sqrt n L_0 K^{-1}R^{\mathsf T}
             +(1-\alpha)(I-Q_L)A(I-Q_R),\qquad
   \alpha=C_1 k^3/\sqrt n.
\]
Then \(SR=\sqrt n L_0\) and \(S^{\mathsf T}L_0=\sqrt n R\).
In particular \(S_{:,J}=U,\ S_{I,:}=V^{\mathsf T},\
SV=nP_I,\ S^{\mathsf T}U=nP_J\), and (2) holds for \(S\).

For a row outside \(I\) and a column outside \(J\) the corresponding
rows of \(L_0,R\) both have norm \(\sqrt k\). Their entry in the
first summand of \(S\) is \(O(k/\sqrt n)\), as is the entry in
\(Q_L A Q_R\) since \(\|A\|\le\sqrt N\).
On row \(i\notin I\), every \(|(Av_a)_i|\le d+2h\): distinct native
rows have inner products of magnitude at most \(d\). The old panel
identity above and the coordinate block of \(R\) then give
\(\|(AR)_{i,:}\|=O(\sqrt k(h+\sqrt n))\).
Multiplying by \(K^{-1}R^{\mathsf T}\) bounds ordinary interior
entries of \(AQ_R\) by \(O(k(h+\sqrt n)/n)\).
The transposed argument applies to \(Q_L A\), using
\(EA=-D^{\mathsf T}F\) and the orthogonality of \(W/\sqrt n\).
Thus every interior entry equals \((1-\alpha)A_{ij}+O(k^{5/2}/\sqrt n)\).
Taking \(C_1\) sufficiently large gives slack at least \(\alpha/2\)
inside the sign cube and distance \(O(\alpha)\) from its donor sign.

For \(x\perp R\), \(\|Ax\|=\sqrt N\|x\|\) by
\(A^{\mathsf T}A=NI-F^{\mathsf T}F\).
The \(E\) block of \(L_0^{\mathsf T}Ax\) vanishes. In the \(U\)
block replace each \(u_b\) by \(A_{:,j_b}\), an error of Euclidean
norm at most \(2\sqrt h\). That native column has zero scalar product
with \(Ax\) by the same Gram identity. Likewise each row of \(A\)
at \(I\) differs from \(v_b^{\mathsf T}\) by at most \(2\sqrt h\)
in Euclidean norm. Dividing by the least singular value of \(L_0\)
gives \(\|Q_L A(I-Q_R)\|=O(\sqrt{th})\).
On the complement of \(R\) the singular values of \(S\) thus lie
between \((1-\alpha)\sqrt{N-O(th)}\) and \((1-\alpha)\sqrt N\).
On \(R\) the singular value is exactly \(\sqrt n\). All singular
values therefore differ from \(\sqrt n\) by \(O(k^3)\).

## Integer degrees when the number of types grows

Work on the ordinary interior, after fixing the chosen \(t\) rows and
columns. Write \(X^0=(\mathbf1-S_{\rm int})/2\), with the ones here
understood entrywise. In this section \(P\) is the \(k\)-by-\(G\)
matrix of all canonical augmented types, and \(L\) is its sparse
right inverse above. It obeys \(\|L\|_{\rm op}=O(k)\) and
\(\|L\|_{\infty\to\infty}\le k\); only \(k\) output coordinates can
be nonzero. We have \(PP^{\mathsf T}=GI_k\).

For a row of augmented type \(e\), let \(b_e\) be the required
weighted sum of its binary degrees in the column classes. This target
comes from the full sign scores \((W^{\mathsf T}E_{:,i},0)\) after
subtracting the fixed border. It depends only on \(e\) since the
border entries are the coordinates \(U_{i,:}\). Define the transposed
target \(c_f\) in the same way. All belong to \(\Lambda_k\): complete
any binary interior row to a sign row \(x\) using its fixed border.
The difference of its weighted binary degrees and \(b_e\) is, up to
sign, half the full sign score discrepancy already proved to belong
to \(\Lambda_k\). Weighted binary degrees are integral sums of type
vectors. The identical proof works for columns. The fractional
degrees in \(X^0\) realize all these targets.

We use the [spectral rounding theorem](spectral_degree_rounding_diffusion.md)
on auxiliary real arrays with integer ordinary row and column totals.
Subtract the entrywise floors, round the fractional parts while
preserving ordinary margins, and restore the floors. A rectangle can
be padded to a square with fixed zeroes. This changes each entry by
at most one. Any \(k\) specified signed forms on each line change by
at most \(4(k+2)-1\) each. In a rectangle of dimensions at most \(s\)
there is an endpoint with operator error
\(C(\sqrt{s\ell}+\ell)\), from the theorem with failure probability
\(n^{-4}\). We can fix such an endpoint each time it is used below.
No integrality of the individual fractional entries is needed.

**Block totals.** Let \(T^0_{ef}\) be the total of \(X^0\) in the
block of class \(e\) against \(f\). Its ordinary row and column sums
are integers because the first coordinate in \(P\) is all ones and
the weighted totals are \(n_e b_e,m_f c_f\). Apply the auxiliary
rounding on this \(G\)-square, protecting every coordinate of the
weighted margin on both axes. If \(H=T'-T^0\) is the raw rounding
error, then
\[
 \|H\|\le C(\sqrt{G\ell}+\ell),\qquad
 \|PH\|_{\max},\|HP^{\mathsf T}\|_{\max}\le Ck,\qquad
 \|H\|_{\max}\le1 .
\]
Write \(J_0=I-LP\). Repair the weighted rows by applying \(L\) to their
residuals, then the weighted columns in the same way. Both repairs are
integer, since every target and every integral weighted sum lies in
\(\Lambda_k\). The resulting \(T\) has
\[
   \Delta=T-T^0=J_0 H J_0^{\mathsf T},\qquad
   \|\Delta\|\le Ck^2G(\sqrt{G\ell}+\ell),\qquad
   \|\Delta\|_{\max}\le Ck^3G.                                  \tag{4}
\]
Indeed multiplying by \(J_0^{\mathsf T}\) resets the first errors
in the row scores, and multiplying by \(J_0\) resets the column
scores while preserving the repaired row scores. The norm bound uses
\(\|P\|=\sqrt G\); the entry bound follows by expanding the product
and using \(\|PHP^{\mathsf T}\|_{\max}\le CkG\).

**Individual degrees.** Within a row class \(e\) let \(R^0_{if}\)
be the actual row sum of \(X^0\) on column class \(f\), plus
\(\Delta_{ef}/n_e\). The \(n_e\)-by-\(G\) array \(R^0\) has integer
ordinary row sums \((b_e)_1\) and column totals \(T_{ef}\); its
weighted rows all equal \(b_e\). Apply auxiliary rounding, protecting
the \(k\) weighted forms on each row. We have \(G=O(n_e)\) by (1).
The raw rounding error has operator norm
\(O(\sqrt{n_e\ell}+\ell)\). Correct each integer row's weighted
residual by \(L\); its corrections have entries \(O(k^2)\) in at
most \(k\) pivot columns. The corrections sum to zero in every column,
since the raw ordinary column totals were already exact, and \(L\)
is linear. The resulting integer degree errors relative to \(R^0\)
have maximum entry \(O(k^2)\) and operator norm
\[
             O(\sqrt{n_e\ell}+\ell+k^{5/2}\sqrt{n_e}).
\]
The last term bounds the Frobenius norm of the pivot correction.
Stack these arrays over all row classes to give an \( (n-t)\)-by-\(G\)
error \(H_r\); stacking bounds its squared norm by the sum of the
squared norms above. Thus \(\|H_r\|\le C\sqrt n(\sqrt\ell+k^{5/2})\),
using \(G\ell^2=O(n)\). The transposed construction gives \(H_c\)
with the same bounds.

**Returning to individual cells.** Let \(D_r,D_c\) be the class
averaging matrices, of size \((n-t)\)-by-\(G\): their columns are
the class indicators divided by their sizes. Their norms are
\(O(\sqrt{G/n})\). The matrix realizing all the integer degrees is
\[
 X^1=X^0+H_r D_c^{\mathsf T}+D_r H_c^{\mathsf T}
                       +D_r\Delta D_c^{\mathsf T}.                \tag{5}
\]
Each of the first two errors sums to zero within its own class down
the degree array, while the last term spreads the new block totals
uniformly. Summing (5) along either side of any block verifies its
prescribed degrees. The maximum change per cell is at most
\[
       C\big(k^2G/n+k^3G^3/n^2\big)=o(n^{-1/2})
\]
by (1). This is smaller than the available binary slack, so \(X^1\)
lies in the cube with its claimed degrees. In operator norm the
change is at most
\[
 C\left[(\sqrt\ell+k^{5/2})\sqrt G+
       \frac{k^2G^2}{n}(\sqrt{G\ell}+\ell)\right]
       =O(n^{1/4})                                                \tag{6}
\]
by (1) and \(k=O(\ell)\). Controlling the auxiliary degree arrays in
operator norm avoids a loss proportional to the number of types.

## The final diffusion and its endpoint

On every type block start the binary margin-preserving diffusion at
\(X^1\), with independent noises on a common time axis, then restore
the signs and the fixed border. All block degrees and both sets of
weighted scores hold throughout. The full matrix consequently retains
\(SR=\sqrt n L_0,\ S^{\mathsf T}L_0=\sqrt n R\) with \(S\) replaced
by the current random matrix. This fixes \(d+2t\) Gram directions
and all the named row and column identities. After dephasing one
pair of designated lines to ones every other full line has sum zero;
deleting the border of ones and using \((1+z)/2\) gives all margins
\(n/2-1\).

Every full interior line initially has total fractional variance
\(O(k^3\sqrt n)\) by its \(O(\alpha)\) distance from its donor
bits. The common-clock argument of the
[one-anchor proof](prescribed_hadamard_corner.md#repairing-the-deficient-subspaces-on-both-axes)
adds the independent block brackets on the full matrix dilation. Its
spectral estimate uses this full-line variance and dimension \(2n\).
With probability at least \(1-n^{-2}\), the uniform displacement
from the initial signed matrix is
\(O(n^{1/4}k^{3/2}\sqrt\ell+\ell)\). Combining this with (6) and
the singular estimates for \(S\) proves the theorem. Deterministically,
each block-line's nearest-bit cost is at most twice its initial
variance plus seven by the same rounding theorem with zero extra
forms. Summing over the \(G\) blocks and allowing \(t\) fixed border
cells gives \(O(k^3\sqrt n+G+t)=O(k^3\sqrt n)\) edits on every
ordinary line. The designated lines already satisfy the sharper
planning bound \(h\).

These identities certify every pair incident to a designated line.
The independence of the block diffusions limits what happens on the
other pairs.

## Pair failures under independent block rounding

Let \(H\) denote the signed endpoint and \(p_r(H),p_c(H)\) the
fractions of distinct pairs with nonzero inner product on each axis.
Condition on any choices of words and any auxiliary endpoints meeting
the bounds above. Write \(B=\sum X^1_{ij}(1-X^1_{ij})\) over the
ordinary interior and \(b=B/n\). Uniformly over those choices,
\[
 b\asymp k^3\sqrt n,\qquad
 \Pr\!\left(\min(p_r(H),p_c(H))<c/\sqrt b\right)
                   \le \exp(-c'\sqrt b)
\]
for absolute \(c,c'>0\) and sufficiently large \(n\). Moreover a
uniform pair on either axis fails with probability bounded below by
a positive constant, averaging over the independent block diffusions.
In particular even the probability that the output meets the
\(1/(n-1)\) stopping threshold tends to zero.

Here are the details needed to apply the
[Gram-energy estimate](spectral_diffusion_gram_energy.md#rare-favorable-samples-from-the-cropped-starts)
with many blocks. Before rounding, every interior cell has distance
between constant multiples of \(\alpha\) from its nearest bit, by the
slack estimate for \(S\) and (5). This proves the assertion about \(b\)
and bounds every full line's total variance by \(O(b)\). For the
signed starting matrix \(H_0\) formed from \(X^1\) and the prescribed
border, (6) gives \(\max_i |\sigma_i(H_0)-\sqrt n|=O(n^{1/4})\).
Consequently
\[
 \|H_0H_0^{\mathsf T}-nI\|_F^2=O(n^{5/2})=o(nB)
\]
because \(k\ge d\to\infty\). The retained signs on the border have
zero displacement, so they enter the Gram expansion as fixed entries
of \(H_0\). Each block-line's distance from its original bits rises by
at most seven above its own initial cost. Summing gives the full-line
cost \(O(b+G)=O(b)\) at every time.

In a block of side lengths \(O(n/G)\), the concatenated paths with
at least two edges use \(O(n/G)\) cells in total, by counting their
degree-two vertices. Their squared lengths sum to \(O((n/G)^2)\).
Summed over the \(G^2\) blocks, this last bound is \(O(n^2)\).
Independence makes the path covariance block diagonal, with the same
domination by six times its diagonal as in the single-graph proof.
Thus scalar stochastic integrals with bounded cell coefficients have
bracket rate \(O(n^2)\), and the covariance on raw cells has operator
norm \(O(n)\). The full-line scalar and matrix exponential estimates
carry over by adding independent brackets.

It remains to bound the bracket spent on paths of length at least
two. Write \(\tau_{ef}\) for the lifetime of a block. Its tail is
at most \(\min(1,Cn^2e^{-c_0 u})\) at time \(u\), by the
[clock estimate](spectral_degree_rounding_diffusion.md#completion-time).
The total bracket on these paths is at most
\(C(n/G)\sum_{ef}\tau_{ef}\), with expectation \(O(nG\log n)=o(B)\).
For any fixed \(\delta>0\), its probability of exceeding \(\delta B\)
is at most \(\exp(-c_\delta bG)\). Indeed, for a fixed
\(0<\lambda<c_0\) we have
\(\mathbb E e^{\lambda\tau_{ef}}\le Cn^2\). The lifetimes are
independent, and \(G\log n=o(b)\) absorbs the logarithm of all
\(G^2\) moment factors in the exponential Markov bound.
The probability of any block running past \(\sqrt b\) is at most
\(Cn^2G^2 e^{-c_0\sqrt b}\).

With these bounds, the [second- and fourth-moment argument](spectral_diffusion_gram_energy.md#fourth-moments-and-pair-failure)
gives \(\mathbb E\|HH^{\mathsf T}-nI\|_F^2=(8+o(1))nB\) and the
constant lower bound on the failure probability of a uniform pair.
In the exponential estimate at time \(T=\sqrt b\), use the lifetime
bound above to discard long paths. The shallow-cell occupation,
scalar and matrix exponential bounds apply with the full-line
variance \(O(b)\) and the bracket bounds just verified. The spectral
tail there has exponent of order at least \(\sqrt b\), since
\(b\asymp k^3\sqrt n\) and \(k=O(\log n)\). This proves the claimed
tail on each axis. The conclusion concerns the specified independent
Brownian noises. It leaves open the pair probabilities for a coupling
that correlates the blocks.
