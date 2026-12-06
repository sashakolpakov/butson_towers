# Clean row and column fibres in the same sign square

Let \(n=4s\) be sufficiently large. There is an \(n\)-square sign
matrix \(Z\) with a set of \(T\asymp n^{1/3}/(\log n)^4\) rows, each
orthogonal to every other row, and a set of \(T\) columns with the
corresponding property on the column axis. The same matrix satisfies
\[
  \max_j\left|\sigma_j(Z)/\sqrt n-1\right|=O(1/\log n),\qquad
  \#\{j:\sigma_j(Z)\ne\sqrt n\}=O(n^{2/3}(\log n)^4).           \tag{1}
\]
One row and one column from these two sets can be normalized to all plus.
The resulting binary core has size \(4s-1\), with *every* row and
column sum equal to \(2s-1\). Each of \(T-1\) distinguished rows meets
every other row in exactly \(s-1\) positions, and the same holds for
\(T-1\) distinguished columns. The other intersections may vary.

## The native square and the two anchors

Use the [cubic full-spectrum construction](cubic_full_spectrum.md) with
the least dyadic \(v\ge(\log n)^8\). Its width proof works for this
choice because \(v\) is a fixed power of \(\log n\) up to a factor of
two. Write \(T=t-1\), \(g=mK\), \(d=tg-n\) and \(\ell=n-Tg=g-d\).
Then \(T\asymp n^{1/3}/\sqrt v\), \(g\asymp n^{2/3}\sqrt v\),
\(d\asymp g/v\), and \(\ell\sim g\). In particular \(g,\ell\) are even.
The native square consists of \(g\) fibres of \(T\) coordinates each.
Both Grams are \(nI\) on the \((T-1)g\) fibre contrasts. The constant
directions on each fibre, represented by unit vectors, reduce the native
matrix to a \(g\)-square matrix \(L\). Repeating right-border words along
each native fibre and bottom-border words across each fibre preserves the
contrast identities. On the remaining \(g+\ell\) coordinates the bordered
matrix has the form
\[
       \begin{pmatrix} L&\sqrt T B\\ \sqrt T E^{\mathsf T}&F\end{pmatrix},
       \qquad B,E\in\{\pm1\}^{g\times\ell},\quad
       F\in\{\pm1\}^{\ell\times\ell}.                          \tag{2}
\]

Let \(P_L,P_R\) be the projectors onto the left and right spaces of
normalized cell indicators in the native construction. Each cell has
size comparable to \(v\). A permutation of the cells' physical coordinates
on the left merely relabels that partition. Put
\(\epsilon=(\log g)v^{-1/4}+(\log n)/\sqrt g=O(1/\log n)\).
The preceding construction gives a partial isometry \(O_*\) with
initial space \(P_R\) and final space \(P_L\), and initial sign rectangles
\(B,E\), such that
\[
 \|L/\sqrt n-O_*\|=O(\epsilon),\qquad
 \|B/\sqrt g-O_B\|+\|E/\sqrt g-O_E\|=O(\epsilon).               \tag{3}
\]
Here \(O_B,O_E\) are isometries onto \(P_L^\perp,P_R^\perp\).
Indeed the native estimate is \(O(v^{-1/4})\), and the rectangular
estimate is \(O((\log g)v^{-1/4}+(\log g)/\sqrt g)\). All unmarked
matrix norms below are operator norms.

Choose any native row fibre \(i\) and any native column fibre \(j\).
For the native rows, the compressed Gram is \(LL^{\mathsf T}\) on fibre
constants and \(nI\) on contrasts. A physical row has \(Tg\) signs.
Taking a diagonal entry and an entry between distinct fibres therefore
gives
\[
 (LL^{\mathsf T})_{hh}=n-T\ell,\qquad
 (LL^{\mathsf T})_{hi}/T\quad(h\ne i)
   \ \text{is the native dot product between the two physical rows}.
 \tag{4}
\]
The same identities hold for \(L^{\mathsf T}L\) with column fibres.
In particular all native rows and columns of \(L\) have squared norm
\(n-T\ell=g+(T-1)d=O(n/v)\). Its entries are odd integers of magnitude
at most \(T\): each is the row sum of a \(T\)-square native sign block
with constant row sum. These facts will also control the corner margins.

## Editing a bank while retaining its spectral bound

We first choose the two sign rectangles in (3) with control of how
many signs were changed in any one row. In the proof of the
[rectangular approximation](cubic_full_spectrum.md#a-rectangular-sign-matrix-for-the-complement-of-a-partition),
the starting sign rectangle consists of \(\ell\) columns of a row-signed
Hadamard matrix of order \(g\). After the preliminary signs are fixed,
the rounding independently chooses each entry with mean
\(\sqrt g\,V_{h\alpha}/(1+\delta)\), where
\(\delta=C\log g/\sqrt v\). This mean differs from the corresponding
starting sign by at most \(2\delta/(1+\delta)\). Thus the probability
of a flip is at most \(\delta\). Scalar Chernoff and a union bound over
all rows give at most \(C(g\delta+\log n)\) flips in every row, with
failure probability \(O(g^{-3})\). Take the matrix Bernstein event in
the rectangular proof with the same failure probability by increasing
its constant. We can meet both requirements for both banks. Distinct
starting rows have dot of magnitude at most \(d=g-\ell\), since restoring
the \(d\) omitted coordinates makes them orthogonal. Their dots after
rounding therefore have magnitude \(O(d+g\delta+\log n)\).

Multiply the rows of \(B\) by random signs constant on each left cell,
independently between cells. Independently apply the analogous right-cell
signs to \(E\). These diagonal sign matrices commute with their respective
projectors. Hence (3) continues to hold with corresponding new isometries
onto the same complements, and the magnitudes of all dots within each
bank stay fixed. We choose the gauges with one additional property.
For each corner index \(\alpha\), the sum \((L E)_{i\alpha}\) is a sum
of independent signed cell totals. The sum of their squares is at most
\((\max\text{ cell size})\,\|L_{i,:}\|^2=O(n)\) by Cauchy–Schwarz and
(4). Likewise \((L^{\mathsf T}B)_{j\alpha}\) has coefficient norm
\(O(\sqrt n)\). A scalar sign tail bound and a union over \(2\ell\)
entries yield one choice with all these magnitudes \(O(\sqrt{n\log n})\).

Hold \(B_{i,:}\) fixed. For every \(h\ne i\) require
\[
 B_{h,:}B_{i,:}^{\mathsf T}=-(LL^{\mathsf T})_{hi}/T .          \tag{5}
\]
By (4) the target is an integer congruent to \(Tg\equiv\ell\bmod2\).
The target in (5) has magnitude \(O(n/(Tv))=O(g/v)\) by (4) and
Cauchy–Schwarz. The current bank dot has magnitude
\(O(d+g\delta+\log n)\) by the row flip bound above. Since \(d\asymp g/v\),
each discrepancy is \(O(g\delta+\log n)=o(g)\). We also need the Euclidean
norm of the vector of discrepancies. By (3), \(LL^{\mathsf T}/n\)
and \(BB^{\mathsf T}/g\) approximate \(P_L\) and \(I-P_L\), respectively,
with operator errors \(O(\epsilon)\). Take column \(i\) in
\[
       LL^{\mathsf T}/T+BB^{\mathsf T}-(n/T)I.
\]
Its norm is \(O(\epsilon g)\), since \(n/T=g+\ell/T\) and
\(\ell/T=o(\epsilon g)\). Its diagonal entry vanishes exactly by (4).

Let \(k_h\) be half the absolute discrepancy; put \(k_i=0\).
Flip exactly \(k_h\) coordinates chosen uniformly without replacement
from those positions where the current product of the two signs has the
sign of the discrepancy (current minus target). Each flip moves the dot
by two in the required direction. There are \(N_h\asymp g\) eligible
coordinates, since the original dot is \(o(g)\). We thus use both
\(\|k\|_2=O(\epsilon g)\) and \(k_{\max}=O(g\delta+\log n)\).
The choices are independent between rows.
Use the same procedure for \(E\) with fixed \(E_{j,:}\) and Gram
\(L^{\mathsf T}L\).

For either bank, let \(\Delta\) denote its matrix of flips, including
the factor two. The mean change in row \(h\) has norm
\(2k_h/\sqrt{N_h}\), hence
\(\|\mathbb E\Delta\|\le\|\mathbb E\Delta\|_F=O(\epsilon\sqrt g)\).
The centered change in that row has norm \(O(\sqrt{k_h})\), and its
covariance has norm \(O(k_h/g)\). Indeed on the eligible coordinates
the covariance of a uniform \(k_h\)-subset indicator has constant diagonal
\(p_h(1-p_h)\), \(p_h=k_h/N_h\), and off-diagonal
\(-p_h(1-p_h)/(N_h-1)\). The row signs conjugate that matrix by a
diagonal isometry. Write the centered row as \(z_h^{\mathsf T}\).
The squared norm of the centered edit matrix equals the norm of
\(\sum_h z_hz_h^{\mathsf T}\). These positive semidefinite summands
are independent, each with norm \(O(k_{\max})\), and their sum
in expectation has norm \(O(\sum_h k_h/g)=O(k_{\max})\).
If \(k_{\max}=0\) there are no edits. Otherwise matrix Chernoff
bounds the norm of their sum by \(C k_{\max}\log g\) with failure
probability \(O(g^{-3})\). For example, after rescaling the terms to
have norm at most one, the mean norm is \(O(1)\) and the exponential
Markov bound at parameter one is \(\ell\exp(O(1)-C'\log g)\).
Adding the mean edit back gives
\[
 \|\Delta\|\ll\epsilon\sqrt g+\sqrt{k_{\max}\log g}
     \ll \eta\sqrt g,\qquad
 \eta=(\log n)v^{-1/4}+(\log n)/\sqrt g.                      \tag{6}
\]
In the logarithmic construction this is \(\eta=O(1/\log n)\).
[Tropp, matrix Chernoff and rectangular Bernstein inequalities](https://arxiv.org/abs/1004.4389)

The flips can also preserve a uniform bound on the margins.
For fixed \(\alpha\), their mean change in \((LE)_{i\alpha}\) has
absolute value at most
\[
        C\sum_h |L_{ih}|\, k_h/g
          \le C\|L_{i,:}\|\,\|k\|_2/g=O(\epsilon\sqrt n).
\]
Their centered contributions are independent over \(h\), bounded by
\(4T\) individually, and their scalar variance sum is \(O(n)\) by (4).
Scalar Bernstein and a union bound, also applied to all analogous
entries of \(L^{\mathsf T}B\), give a simultaneous change of at most
\(O(\epsilon\sqrt n+\sqrt{n\log n}+T\log n)\). This event and (6)
for both banks hold together with positive probability. Fix such
edited banks. They satisfy
\[
 \begin{gathered}
 (LL^{\mathsf T}+TBB^{\mathsf T})e_i=ne_i,\qquad
 (L^{\mathsf T}L+TEE^{\mathsf T})e_j=ne_j,\\
 \max_{\alpha}\bigl(|(LE)_{i\alpha}|
           +|(L^{\mathsf T}B)_{j\alpha}|\bigr)=o(g).
 \end{gathered}                                                   \tag{7}
\]
They still satisfy (3) with \(O(\eta)\) in place of \(O(\epsilon)\).

## A corner with both sets of margins

Put \(a=B_{i,:}\), \(b=E_{j,:}\) and write the actual sign corner
as \(F=\operatorname{diag}(b)F_0\operatorname{diag}(a)\). The desired
cross-Gram equations from (2) are
\((LE+BF^{\mathsf T})_{i,:}=0\) and
\((L^{\mathsf T}B+EF)_{j,:}=0\). Equivalently \(F_0\) must have row
and column sums
\[
        r_\alpha=-b_\alpha(LE)_{i\alpha},\qquad
        c_\beta=-a_\beta(L^{\mathsf T}B)_{j\beta}.             \tag{8}
\]
Each prescribed sum is an integer of parity \(g\equiv\ell\bmod2\),
since \(L\) has odd entries. The total of \(r\) is
\(-(LEE^{\mathsf T})_{ij}\); that of \(c\) is
\(-(BB^{\mathsf T}L)_{ij}\). By (7) both equal
\((LL^{\mathsf T}L-nL)_{ij}/T\). Denote the common total by \(s_0\).

By (7) both vectors have maximum norm \(o(\ell)\). Also
\(\|r\|_2+\|c\|_2=O(\eta\sqrt{ng})\). For example
\(\|LE\|/\sqrt{ng}=O(\eta)\) follows by (3), (6) and
\(O_*O_E=0\). Likewise \(O_*^{\mathsf T}O_B=0\).
The real matrix
\[
          M_{\alpha\beta}
           =r_\alpha/\ell+c_\beta/\ell-s_0/\ell^2
\]
has the required sums, maximum entry magnitude \(o(1)\), and
\(\|M\|=O(\eta\sqrt n)\) by its rank-one terms and
\(|s_0|\le\sqrt{\ell}\,\|r\|_2\). Now \((J+M)/2\) lies in the unit
cube and has integer margins by parity. The fixed-margin spectral
rounding theorem, with no additional linear forms and line variance
at most \(\ell/4\), gives a binary matrix with the same sums and
operator distance \(O(\sqrt{\ell\log \ell}+\log\ell)\). Converting
back to signs supplies \(F_0\) with the exact margins (8). Restoring
the two diagonal gauges preserves the operator norm, so
\(\|F\|=O(\eta\sqrt n)\) because \(\sqrt{g\log g}=o(\eta\sqrt n)\).
[Fixed-margin rounding theorem and its proof](spectral_degree_rounding_diffusion.md)

Equations (7) and (8) make the indicated native constant row and column
directions exact Gram eigenvectors of (2), including all cross terms.
Every physical coordinate of the chosen fibre is a combination of that
constant and a contrast. Thus all \(T\) physical row axes in fibre \(i\)
are \(n\)-eigenvectors of the full row Gram, and all \(T\) physical column
axes in fibre \(j\) are \(n\)-eigenvectors of the full column Gram.

On the reduced space (2) divided by \(\sqrt n\) is within \(O(\eta)\)
of the orthogonal matrix with block rows
\((O_*,O_B)\) and \((O_E^{\mathsf T},0)\). Indeed
\(\sqrt{Tg/n}=\sqrt{1-\ell/n}=1+o(\eta)\), (6) controls the two borders,
and the previous paragraph's corner norm controls the last block.
Both Gram matrices remain exactly \(nI\) on the original contrasts,
so only \(g+\ell=O(n^{2/3}(\log n)^4)\) singular values can differ
from \(\sqrt n\). This proves (1). In particular the squared Frobenius
norm of the Gram defect is at most its rank times its squared operator
norm, hence \(O(n^{8/3}(\log n)^2)\).

## Normalization and the binary intersection matrix

Move one clean row and one clean column to the first positions. Sign
changes on rows and columns make that row and column all plus and preserve
every Gram orthogonality proved above. The other rows and columns have
sum zero because each is orthogonal to the first. Write the normalized
matrix as \(Z'=\left(\begin{smallmatrix}1&\mathbf1^{\mathsf T}\\
\mathbf1&2G-J\end{smallmatrix}\right)\). Its binary core \(G\) therefore
has row and column sums \(2s-1\). Direct multiplication gives
\[
 Z'Z'^{\mathsf T}-nI
   =0\ \oplus\ 4\bigl(GG^{\mathsf T}-sI-(s-1)J\bigr).
\]
The transpose identity gives the column statement. On each of the
remaining \(T-1\) clean row indices the binary Gram defect has zero row,
so every intersection with a different binary row has size \(s-1\).
The same conclusion holds for the corresponding clean column indices.

At order 16 an exact control uses two different anchor fibres, edits
both sign banks, and enumerates all 34 corners with the required margins.
It checks the full physical row and column Grams for every corner.
[Exact replay](../tests/test_cubic_full_spectrum.py)

## A power saving at the prescribed order

For every sufficiently large \(n=4s\), the same construction also gives
a normalized sign matrix \(Z\) with
\[
\begin{split}
 \max_j|\sigma_j(Z)/\sqrt n-1|&=O(n^{-1/4096}),\\
 \operatorname{rank}(ZZ^{\mathsf T}-nI)&=O(n^{2/3+1/2000}),\\
 \|ZZ^{\mathsf T}-nI\|_F^2&=O(n^{8/3}(\log n)^2).
\end{split}
\]
It has \(\asymp n^{1/3-1/2000}\) rows orthogonal to every other row and
as many columns orthogonal to every other column. Its binary core has
all the margins proved above. The logarithmic version of (1) gives a
smaller bound on the number of exceptional directions.

Choose \(v\) to be the least power of two at least \(n^{1/1000}\), and
keep \(K\asymp n^{1/3}\). The one-sided prime estimate at these widths
gives \(u/K=O(n^{-2003/192000})\), \(b/K=O(v^{-1/2})\), and relative
errors \(O(n^{-2003/192000})\) in both \(d/(g/v)\) and \(vt/m\).
Thus \(g\asymp n^{2/3}\sqrt v\), \(T\asymp n^{1/3}/\sqrt v\) and
\(\ell\sim g\). [Prime estimate with a polynomial choice of \(v\)](reciprocal_paley_product_tuning.md#a-polynomial-choice-of-the-dyadic-fraction)

To track the local cell errors, their sizes divided by \(v\) differ
from one by \(O(n^{-2003/192000}+v/K+1/v)\), as in (6) of the
full-spectrum proof. At each of the two possible local ranks
\(d_i\asymp K/v\) we may take the relative singular-value error to be
\(O(d_i^{-1/8})\). Here \(1/8\) is strictly below the unconditional
exponent \(17/92\) in the approximate sign-matrix theorem. All these
errors are \(O(v^{-1})\). The mask estimate in (7) of the same proof
still applies since \(v\gg\log n\) and \(1+u+b=O(K/\sqrt v)\).
After division by \(\sqrt n\), it contributes \(O(v^{-1/4})\).
Consequently (3) here holds with
\(\epsilon=C(\log n)n^{-1/4000}\); the logarithm comes from the
rectangular sign approximation. [Full-spectrum estimates](cubic_full_spectrum.md) ·
[Alexeev, Jasper and Mixon, Theorem 1](https://arxiv.org/html/2511.14653v2#S2)

In the anchor repair we still have \(\ell/T=o(\epsilon g)\).
By (6) the sharper row flip and covariance bounds give
\(\eta=O((\log n)n^{-1/4000})\). The entrywise estimate for (7) remains
\(o(g)\), and \(\sqrt{g\log g}=o(\sqrt n\,n^{-1/4000})\), so rounding
the corner also fits within this error. The final comparison has error
\(O(\eta)\), in particular \(O_c(n^{-c})\) for every fixed \(0<c<1/4000\).
The contrast space still has codimension at most \(2g\). Using the
unrounded exponent in \(\eta\) gives the squared Gram energy bound
\[
  O(g n^2\eta^2)
    =O\bigl(n^{2/3}\sqrt v\, n^2 v^{-1/2}(\log n)^2\bigr)
    =O(n^{8/3}(\log n)^2).
\]
Normalization preserves the singular values and the energy.

## What an exact completion would require

With the native block \(L\) and the two sign rectangles \(B,E\) fixed,
the first test is independent of the corner:
\[
 nI-LL^{\mathsf T}=TBB^{\mathsf T},\qquad
 nI-L^{\mathsf T}L=TEE^{\mathsf T}.                             \tag{9}
\]
For example \(n\) must be a root of the characteristic polynomial of
\(LL^{\mathsf T}\) with multiplicity at least \(d=g-\ell\). Thus
\(n^d\mid\det(L)^2\). At every prime \(p\mid n\), (9) gives
\(\operatorname{rank}_{\mathbb F_p}(LL^{\mathsf T})\le\ell\).
The product rank inequality gives the inexpensive necessary test
\(\operatorname{rank}_{\mathbb F_p}L\le g-\lceil d/2\rceil\).

If both identities in (9) hold and \(B,E\) have full column rank,
there is only one possible corner even over the reals. In the present
construction full column rank already follows from (3) after the edits.
Write \(B^+=(B^{\mathsf T}B)^{-1}B^{\mathsf T}\). The candidate is
\[
                     F^{\mathsf T}=-B^+ LE.                       \tag{10}
\]
Indeed \(LEE^{\mathsf T}=BB^{\mathsf T}L\), so the image of \(LE\) lies
in the image of \(B\). Formula (10) solves \(LE+BF^{\mathsf T}=0\)
and gives \(F^{\mathsf T}E^{\mathsf T}=-B^{\mathsf T}L\). It also gives
\[
 F^{\mathsf T}F
 =B^+BB^{\mathsf T}(nI-TBB^{\mathsf T})(B^+)^{\mathsf T}
 =nI-TB^{\mathsf T}B .
\]
These equations and (9) make the column Gram of (2) exactly \(nI\).
In particular \(\|F\|_F^2=n\ell-Tg\ell=\ell^2\). Thus it suffices
to establish that every entry of (10) is an odd integer: the sum of
their squares forces all \(\ell^2\) entries to have magnitude one.
The proof above enforces just one specified column of each identity
in (9). Establishing the two full identities and the sign condition
at every sufficiently large order remains open.
[Related lattice tests for sign completion](exterior_denominator_test.md)
