# A single sign Gram equation for the cubic construction

For every sufficiently large multiple of four \(n\), the cubic widths
can be chosen so that the following is a sufficient test for a Hadamard
matrix of order \(n\). The inputs are a skew integer matrix \(S\) with
the signs specified below and a \(g\)-by-\(\ell\) sign rectangle \(B\).
They must satisfy
\[
                  (n-1)I_g+S^2=TBB^{\mathsf T}.                  \tag{1}
\]
It suffices in addition that the integer row half-differences
\((b_i-b_0)/2\) generate \(\mathbb Z^\ell\), where \(b_0\) is any
one row of \(B\). The other border is the negative transpose of the
first. Its Gram identity follows from (1), and its corner has a
unique value. The saturation assumption forces every entry of that
corner to be a sign. The [weaker lattice test](skew_corner_lattice.md)
also allows certain proper sublattices.

Here \(g,\ell=O(n^{2/3}\sqrt v)\), where one may take \(v\) to be the
least power of two above \((\log n)^8\). It remains to satisfy (1)
for the *same* choices of \(S\) and \(B\). We do not know how to
make those choices at all sufficiently
large orders. The [construction of saturated rectangles](cubic_saturated_wing.md)
establishes the lattice condition separately.

## Choosing a literal native sign matrix

Use the [one-sided width argument](reciprocal_paley_product_tuning.md#a-one-sided-shrinking-window)
with the logarithmic parameter as in the [full-spectrum proof](cubic_full_spectrum.md).
In its notation choose the positive fractional-part interval
\([\delta/2,\delta)\) in place of \([0,\delta)\). The translated
interval has half the length and the same bounds on its Fourier
coefficients, with endpoint smoothing error still \(o(\delta)\).
The same counting argument therefore supplies two distinct primes.
Write \(K\asymp n^{1/3}\) for the dyadic block size, \(m\) for the
conference order and \(t\) for the symmetric Hadamard order. Since
\(t_*=n/[K(m-1)]\) satisfies
\(\eta/(20v)\le t_*-t<\eta/(10v)\), the surplus
\[
            n/t-(m-1)K=(t_*-t)(m-1)K/t\asymp \eta K
\]
tends to infinity. Here \(m/t\asymp v\) and
\(\eta=P^{-1/16}\) at prime scale \(P\asymp n^{1/6}v^{1/4}\).
Choose the largest \(u\equiv1\pmod4\) below or equal to this surplus.
Set \(b=[n-t((m-1)K+u)]/4\). Then \(u\ge1\), \(0\le b<t\) and
\(b\) is an integer since \(4\mid t,n\). Both \(u=o(K)\) and
\(b=o(K)\), so the two-weight design is available. The widths
\(T=t-1,\ g=mK,\ \ell=n-Tg,\ d=g-\ell\) are unchanged by this
choice of \(u\).

In the [dyadic design](dyadic_two_weight_seed.md#allocating-the-digits)
the coefficient of weight \(u\) is an identity plus a skew matrix.
Its units digit in base four is one, furnishing the identity,
and every positive-index tensor has a skew first factor and a
symmetric second factor. The coefficient \(Q_0\) of weight \(b\)
is skew. Their occupied off-diagonal positions are transpose pairs.
At each conference site choose an independent signing \(Z_i\) of
the unused positions, opposite on each transpose pair and zero on
occupied entries.

Take the skew conference \(C_m\), the symmetric Hadamard \(H_K\),
and the normalized symmetric Hadamard core \(A\) of order \(T\)
from the [cubic construction](exact_bulk_cubic_balance.md).
Put \(U=C_m\otimes H_K+I_m\otimes P_0,\ V=I_m\otimes Q_0\).
The native square of side \(Tg\) is
\[
   Y=U\otimes A+V\otimes(J_T-2I_T)
                     +\bigl(\mathop{\bigoplus}_i Z_i\bigr)\otimes J_T .
\]
It consists of signs since the three supports partition the square.
Both Grams on the fibre contrasts equal \(nI\). Indeed their
operators are \(\lambda U-2V\), with \(\lambda=\pm\sqrt t\), and the
two-weight Gram identity gives \(t((m-1)K+u)+4b=n\).
On normalized fibre constants the operator is
\[
 L=-U+(T-2)V+T\mathop{\bigoplus}_i Z_i=-I_g+S .
\]
Here \(S\) is skew, integral and odd in every off-diagonal
position. The diagonal coefficient \(-1\) is important in the
corner calculation. Independence of the complementary signs at
different sites is allowed because \(J_T\) kills the contrasts.

## Reconstructing the corner

Suppose (1) holds and \(B\) has full column rank. Its Gram commutes
with \(S\), so \(S\) preserves the column space of \(B\). Write
\[
  D=(B^{\mathsf T}B)^{-1}B^{\mathsf T}SB,\qquad G=B^{\mathsf T}B .
\]
Then \(SB=BD\). Commuting \(S\) past \(BB^{\mathsf T}\) and applying
to \(B\) gives \(DG=GD\). Skew symmetry of \(B^{\mathsf T}SB=GD\)
therefore gives \(D^{\mathsf T}=-D\).
Applying (1) to \(B\) also gives \(D^2=TG-(n-1)I_\ell\).
It follows that on the constants and the added coordinates the skew matrix
\[
 \mathcal S=
  \begin{pmatrix}S&\sqrt T B\\-\sqrt T B^{\mathsf T}&-D\end{pmatrix}
     \quad\text{satisfies}\quad \mathcal S^2=-(n-1)I .
\]
Thus \(-I+\mathcal S\) has both Grams \(nI\). The physical square
uses each row of \(B\) repeated \(T\) times, the negative transpose
below, and \(F=-I_\ell-D\) in the corner. The contrasts retain
both Gram identities. Any possible corner with these exterior signs
has this value by the mixed Gram equation and the injectivity of \(B\).

Here is a direct proof that saturation makes \(F\) a sign matrix.
Conjugate on the added coordinates by the signs of the reference
row, so that the first row of \(B\) is all plus. Write
\(B=\mathbf1_g\mathbf1_\ell^{\mathsf T}+2H\) with the reference row
of \(H\) zero. The rows of \(H\) generate \(\mathbb Z^\ell\).
Let \(s=S\mathbf1_g\). Its coordinates are all odd since \(g\) is
even and \(S\) is odd off the diagonal. Subtracting the reference
row in \(BD=SB\) gives, for row \(i\),
\[
 H_iD=\tfrac12(s_i-s_0)\mathbf1_\ell^{\mathsf T}
                      +(SH)_i-(SH)_0 .
\]
The right side is integral, so \(D\) is integral by saturation.
Modulo two \(S\equiv I_g+J_g\), and hence
\(H_i(D-I_\ell)\) is a constant row modulo two. Since the rows of
\(H\) span, every row of \(D-I_\ell\) is constant modulo two.
Skew symmetry gives \(D_{ii}=0\), so every off-diagonal entry of
\(D\) is odd. Finally,
\[
 \sum_{j\ne i}D_{ij}^2=(n-1)-TG_{ii}=n-1-Tg=\ell-1 .
\]
Each of these \(\ell-1\) odd squares is therefore one. This proves
the sign conclusion using only the stated skew identity and lattice.

## Forcing the native signs by a congruence

There is also an integral formulation in which none of the local sign
choices needs to be imposed as an inequality. Fix *one* allowed native
skew matrix \(S_*\), by filling the unused pairs arbitrarily as above.
Keep its widths and masks. Seek an integral skew \(S\) and a sign bank
\(B\) satisfying (1) and the entrywise congruence
\[
                         S\equiv S_*\pmod{2T}.                   \tag{2}
\]
Every solution automatically has precisely the allowed native entries.
To see this, each off-diagonal entry of \(S_*\) has magnitude \(1\)
on the conference and \(P_0\) positions, \(T-2\) on the \(Q_0\)
positions, and \(T\) on the remaining pairs. These are the smallest
absolute values in their respective residue classes. The first two
types have a unique such representative, while the class of \(T\) has the
two representatives \(\pm T\). Each native physical row has \(Tg\)
signs, and its contrast contributes exactly \(n\) on a subspace of
relative dimension \(1-1/T\) in the fibre. Its remaining row length
on the constants therefore gives
\((L_*L_*^{\mathsf T})_{ii}=n-T\ell\), where \(L_*=-I+S_*\).
Thus \(\sum_j(S_*)_{ij}^2=n-1-T\ell\) in every row. The diagonal
of (1) gives exactly this same sum for \(S\). No entry can exceed
its minimum absolute value without increasing the sum. This proves
the assertion. Conversely every allowed signing satisfies (2).
In particular the sign tests for both the native matrix and its
corner follow from (1), (2), integrality and the lattice condition.

There is a necessary test on \(B\) before one solves for \(S\).
Equation (1) implies \([S,BB^{\mathsf T}]=0\), so
\([S_*,BB^{\mathsf T}]\equiv0\bmod 2T\). For a saturated bank,
the reconstruction above also gives integral \(D\). At each odd
prime \(p\mid T\), the columns of \(B\bmod p\) are independent by
saturation, and \(S_* B\equiv BD\bmod p\). The column space of the
bank must therefore be invariant under this *fixed* matrix.
The rational construction with saturated sign wings supplies (1)
with skew \(S\). It remains to obtain an integral \(S\) in the
required residue class. [Rational skew solution](cubic_skew_rational_completion.md)

### The same sign border passes the first parity conditions

For the quaternion sign banks used in the rational solution there
also exists an actual permitted integer signing \(S_1\) such that
\[
            (n-1)I_g+S_1^2\equiv TBB^{\mathsf T}\pmod {4T}.      \tag{3}
\]
Its diagonal entries in (1) are exact. The rational solution satisfies
the equality. The integer one has the prescribed signs and satisfies
(3). We have not obtained both properties in one solution.

Group the \(K\) fibre labels in each conference site into quaternion
quartets, and let \(w_i\) count the minus entries of bank row \(i\).
The sum of the \(w_i\) in each site is even. Indeed in a four-by-four
right multiplication block, changing a quaternion coefficient flips
four signs. With all four coefficients positive the number of minus
entries is six. Now write \(s_i=(S_*\mathbf1)_i\). The sum of \(s_i\)
within each site is zero modulo four. The local skew block contributes
zero. Each outside block contributes a signed sum of all entries of
\(H_K\), which is zero modulo four because the rows of \(H_K\) have even
mutual distances, so their sums agree modulo four, and \(4\mid K\).

Prescribe \(s_i\equiv 1+2w_i\bmod4\) in every site. All \(s_i\)
already are odd, and the prescribed residues sum to zero modulo four
in each site. Thus an even number of labels per site need a change by
two modulo four. Reversing an unused skew pair changes both incident
row sums by two modulo four, since \(T\) is odd. The graph of unused
pairs in the site is connected because every vertex has degree \(K-u-b>K/2\)
for large \(n\). Pair the labels needing changes and join each pair by a
path. Reverse exactly the edges used an odd number of times. This
produces the required permitted signing \(S_1\).

On every physical top row of the exterior, the full row sum is now
\(-1+s_i+\ell-2w_i\equiv0\bmod4\). Its length is \(n\equiv0\bmod4\).
All top rows therefore have the same parity of minus signs. Their
mutual distances are even and all off-diagonal dot products are
divisible by four. For labels in distinct fibres the physical dot
product is the corresponding off-diagonal entry of
\([TBB^{\mathsf T}-(n-1)I_g-S_1^2]/T\). The diagonal of this matrix
vanishes exactly by the row norms. This proves (3) on both axes since
the compressed native block is normal and the two banks are transposes
up to sign.

### A test at odd primes in the width

At primes dividing \(T\) but coprime to \(n-1\), the commutator test
also has a converse for the first lifting step. Set
\(C_*=[(n-1)I+S_*^2]/T\). It has integer entries. Its diagonal is \(\ell\),
and its off-diagonal entries are the negatives of native physical
row dot products between different fibres. Let \(a\mid T\) be coprime
to \(n-1\). There is a skew integer \(S\) satisfying (2) and (1)
modulo \(Ta\) if and only if \([S_*,BB^{\mathsf T}]\equiv0\bmod a\).
Indeed set \(S=S_*+2T X\) and \(R=BB^{\mathsf T}-C_*\). After division
by \(T\) the equation modulo \(a\) becomes \(2(S_*X+XS_*)=R\).
Its left side commutes with \(S_*\) because \(S_*^2=-(n-1)I\bmod a\).
Conversely, if the commutator vanishes, \(R\) is symmetric and commutes
with \(S_*\). The matrix \(X=S_*^{-1}R/4\bmod a\) solves the equation
and is skew, since \(a\) is odd and \(S_*\) is invertible modulo \(a\).
Lift the upper triangle arbitrarily, use its negative transpose below,
and set the diagonal to zero. This finite test concerns the first lift.
The norm argument that forces the signs uses equality over the integers.

The [direct order-28 replay](../tests/test_cubic_skew_wing.py) uses
opposite signs at two native sites. Its border has four columns
and its half-differences generate all four coordinate vectors. It
recovers the corner by integer division and verifies both full
Grams. Giving the same two sites identical positive signs instead
requires a Gram of rank eight from four columns. This example is
a control at a known order.

## How far an exact border must be from the product donor

Keep the conference sites in their physical order. Let \(B_0\) be any
\(\ell\) columns of a product Hadamard matrix \(U\otimes V\) of orders
\(m,K\), with consecutive groups of \(K\) rows as sites. Let \(r_b\)
count the columns retained at inner label \(b\) and write
\(L=\sum_{b=1}^K\min(r_b,m-r_b)\). At every sufficiently large target
order, any sign border \(B\) satisfying (1) with the prescribed native
block must obey
\[
 \#\{(i,j):B_{ij}\ne(B_0)_{ij}\}\ \gg\ g\max\{L,d/T\}.            \tag{4}
\]
The constant is absolute. The aligned quaternion donor is such a product,
with its inner Walsh and four-dimensional sign factors combined into \(V\).
The site ordering matters. No saturation hypothesis is needed.

Write \(S=E+A\), where \(E=-C_m\otimes H_K\) and \(A\) is skew and
block diagonal across sites. Then \(s^2=(m-1)K=g-K\) gives
\(E^2=-s^2I\). Write \(\mathcal D X\) for the block diagonal of \(X\)
and \(\mathcal O X=X-\mathcal D X\). For \(G=BB^{\mathsf T}/g\),
taking the blocks of (1) gives
\[
 \mathcal D G=\frac{(n-1-s^2)I+A^2}{Tg}
       \preceq\left(1-\frac{d-K+1}{Tg}\right)I,\qquad
 \mathcal O G=\frac{EA+AE}{Tg}.                                   \tag{5}
\]
Since \(S^{\mathsf T}S=(n-1)I-TBB^{\mathsf T}\), each diagonal block
of \(S\) has norm at most \(\sqrt{n-1}\). Taking traces in (5) and
using \(\operatorname{tr}G=\ell\) gives
\(\|A\|_F^2=g((T-1)d+K-1)\). Consequently
\[
 \|\mathcal O G\|\le\frac{2s\sqrt{n-1}}{Tg}=O(T^{-1/2}),\qquad
 \|\mathcal O G\|_F\le\frac{2s\|A\|_F}{Tg}=O(\sqrt{d/T}).
\]
Here \(d/K\to\infty\) and \(\ell/g\to1\).

Put \(P=B_0 B_0^{\mathsf T}/g\). In the orthonormal inner basis
\(V/\sqrt K\), its block on label \(b\) projects onto \(r_b\) columns
of \(U/\sqrt m\) and has constant diagonal \(r_b/m\). On this sector
\(\mathcal O P\) has eigenvalues \(1-r_b/m\) and \(-r_b/m\) of
multiplicities \(r_b,m-r_b\). At least \(L\) eigenvalues across the
sectors have magnitude at least \(1/2\), and
\(\|\mathcal O P\|_F^2=\sum_b r_b(1-r_b/m)\le L\). On each of the
corresponding orthonormal eigenvectors the norm of \(\mathcal O(P-G)\)
is at least \(1/2-O(T^{-1/2})\). Deleting diagonal blocks contracts
Frobenius norm. Thus \(\|P-G\|_F^2\gg L\). On the other hand
\[
      \|P-G\|_F\le
      (\|B_0\|+\|B\|)\|B-B_0\|_F/g .
\]
Both operator norms are \(O(\sqrt g)\), the second by (1). Since a
changed sign contributes four to the squared Frobenius distance, this
proves the \(gL\) bound.

It remains to consider \(L\le c\,d/T\) for a sufficiently small absolute
constant \(c\). From (5) and Frobenius Cauchy–Schwarz,
\[
 \frac{\|(I-P)B\|_F^2}{g}
 =\ell-\operatorname{tr}(PG)
 \ge\frac{\ell(d-K+1)}{Tg}
      -\|\mathcal O P\|_F\|\mathcal O G\|_F
 \gg d/T .
\]
Since \((I-P)B_0=0\), this proves the \(gd/T\) bound. For
\(L>c\,d/T\) the first bound already suffices. This proves (4).
At the cubic widths \(d/T\asymp K\).

The result also excludes the particular perturbations for which the
rational square was constructed. Write \(\eta=\|B-B_0\|/\sqrt g\).
If any sector is partially retained, \(\|\mathcal O P\|\ge1/2\).
As block pinching contracts operator norm,
\(\|\mathcal O(P-G)\|\le2\|P-G\|\le2(2+\eta)\eta\).
Equation (5) then bounds \(\eta\) below by a positive absolute
constant. If all sectors are complete or empty, \(\mathcal O P=0\).
The trace inequality and \(\operatorname{rank}(I-P)=d\) now force
\(\eta^2\ge\ell(d-K+1)/(dTg)\). The
[residue construction](cubic_quaternion_residue_wing.md) has
\(\eta=O(\sqrt{v/g}\log g)=o(T^{-1/2})\). Thus its rational solution
cannot give the required native signs with this site-aligned donor.

There is a test for other donors as well. Let \(P_B\) be the orthogonal
projector onto the range of an exact border of full column rank.
Since \(\operatorname{tr}(P_BG)=\ell\), the diagonal bound in (5) implies
\[
 \operatorname{tr}((\mathcal O P_B)(\mathcal O G))
                 \ge \ell(d-K+1)/(Tg).
\]
Thus \(\|\mathcal O P_B\|_F\gg\sqrt{d/T}\). If the proposed border
also satisfies \(\|B^{\mathsf T}B/g-I\|=O(1/T)\), as the rational
construction does, then \(\|P_B-G\|=O(1/T)\) and
\(\|P_B-G\|_F=O(\sqrt{\ell}/T)\). The latter is \(o(\sqrt{d/T})\)
because \(\ell/d\asymp v=o(T)\). By (5),
\[
          \|\mathcal O P_B\|_F^2\asymp d/T,\qquad
          \|\mathcal O P_B\|\asymp T^{-1/2}.                       \tag{6}
\]
For the lower operator bound, put \(Q=I-P_B\) and
\(\epsilon=\|\mathcal O Q\|=O(T^{-1/2})\). By the eigenvalue
perturbation inequality, \(\mathcal D Q\) has \(d\) eigenvalues
within \(\epsilon\) of one and the rest within \(\epsilon\) of zero.
Rounding these eigenvalues gives a site-diagonal rank-\(d\) projector
\(\Pi\) with \(\|Q-\Pi\|\le2\epsilon\). Hence
\(\|\mathcal O Q\|_F^2\le\|Q-\Pi\|_F^2\le8d\epsilon^2\).
The Frobenius lower bound proves the claim. Equation (6) specifies
how much of the missing \(d\)-dimensional subspace must mix different
sites, even after arbitrary regrouping of the donor rows.

For any orthogonal-column sign donor, row reordering leaves one
arithmetic restriction. Let \(Q_0=I-B_0B_0^{\mathsf T}/g\) for the
reordered donor. If an exact border lies within \(O(\sqrt{g/T})\) of
it in operator norm, (5) gives
\(\epsilon=\|\mathcal O Q_0\|=O(T^{-1/2})\), always measured at the
original native sites. Each diagonal block \(Q_i\) has trace \(d/m\),
since every diagonal entry of \(Q_0\) is \(d/g\).
The projection identity gives
\(\|Q_i-Q_i^2\|=\|\sum_{j\ne i}(Q_0)_{ij}(Q_0)_{ji}\|\le\epsilon^2\).
Consequently every eigenvalue of \(Q_i\) above \(1/2\) is at least
\(1-2\epsilon^2\). Across all sites there are exactly \(d\) such
eigenvalues, by comparison of \(\mathcal D Q_0\) with \(Q_0\).
Some site contains at least \(\lceil d/m\rceil\) of them, and therefore
\[
       0\le\lceil d/m\rceil-d/m
          \le 2\epsilon^2\lceil d/m\rceil=O(v^{-1/2}).
\]
This one-sided test is independent of which rows are grouped together.

The [mixed-kernel widths](cubic_rational_kernel.md#choosing-widths-with-room-for-integral-packets)
give \(d=512m q-e\), where \(q=\lceil d/(512m)\rceil\), with \(4\mid e\) and \(0<e\le d^2/(2n)=O(m/v^{3/2})\).
Hence \(\ell=m(K-512q)+e\). Taking \(K-512q\) complete labels and
spreading \(e\) further columns equally across one quaternion quartet
gives \(L=e\) for large \(n\). This tuning reduces the penalty for a
partial sector and meets the one-sided test since the ceiling gap is \(e/m\). The \(gd/T\) bound persists even at these widths.
Regrouping the donor rows changes \(P\). Tests (5) and (6) are always evaluated at the fixed native sites.

## Recovering the native blocks from a proposed border

Partition \(B\) into \(K\)-row blocks \(B_i\) and take site \(0\) as
reference. Define \(A_i=S_{ii}\). Since \(E^2=-s^2I\), the equations
between distinct sites are
\[
      V_{ij}:=-T C_{ij}B_iB_j^{\mathsf T}
                     =A_i H_K+H_K A_j\qquad(i\ne j).
\]
For \(i\ne0\) choose any third site \(j\) and set
\[
       \Delta_i=(V_{ij}-V_{0j})H_K/K,\qquad \Delta_0=0 .
\]
Since \(H_K^2=KI\), these matrices must be \(A_i-A_0\). An inconsistent
choice of third site rules out the proposed border. Write \(A=A_0\)
and \(B_{\rm ref}\) for the rows at site zero. The remaining conditions
are exactly the native entry restrictions and skew symmetry on
\(A+\Delta_i\), the linear equations
\[
\begin{aligned}
 AH_K+H_K A&=V_{ij}-\Delta_i H_K-H_K\Delta_j &&(i\ne j),\\
 A\Delta_i+\Delta_i A
     &=T(B_iB_i^{\mathsf T}-B_{\rm ref}B_{\rm ref}^{\mathsf T})
                              -\Delta_i^2 &&(i\ne0),
\end{aligned}
\]
and one square identity of order \(K\),
\[
       A^2=T B_{\rm ref}B_{\rm ref}^{\mathsf T}-(n-1-s^2)I_K .
\]
Substitution verifies every block of (1). On a free native pair the
allowed values are \(T\) and \(-T\). A nonzero difference fixes the
sign at the reference site. If only \(u\) unordered free pairs have
zero differences across all sites, at most \(2^u\) choices remain.
When \(2u<K\), the linear conditions and the already fixed entries
have at most one solution. Indeed a difference \(Z\) has at most
\(2u\) nonzero entries and satisfies \(H_K Z H_K=-KZ\), so
\(K\|Z\|_{\max}\le2u\|Z\|_{\max}\).
This gives an exact test for a replacement border. Producing a border
which passes it and the corner lattice condition at each order remains
the existence step.

## Why four identical conference sites exclude a well-conditioned border

Suppose \(n\equiv4\pmod8\) and the native symmetry acts on conference
sites in orbits of four, carrying the local skew blocks to orthogonally
conjugate copies. This is the action in the
[quaternion-equivariant rational completion](cubic_skew_rational_completion.md#the-same-quaternion-action-on-the-native-signs-and-the-rational-completion).
Every singular value of \(A=\operatorname{diag}(A_i)\) then has
multiplicity divisible by eight. A real skew matrix has its positive
singular values in equal pairs; its nullity is even here since \(K\)
is even. Repetition across four sites gives the factor eight.

Order singular values from largest to smallest. Since \(8\mid g\)
and \(d=(T+1)g-n\), we have \(d\equiv4\pmod8\), whence
\(\sigma_d(A)=\sigma_{d+4}(A)\). The native conference contribution
\(E=-C_m\otimes H_K\) has norm \(s=\sqrt{g-K}\). Adding a matrix of
norm \(s\) moves each ordered singular value by at most \(s\), by
the min-max characterization. If (1) holds and \(B\) has full column
rank, the first \(d\) singular values of \(S=A+E\) equal
\(\sqrt{n-1}\). Thus
\[
      \sigma_{d+4}(S)\ge\sqrt{n-1}-2s.
\]
Let \(\lambda_1\le\cdots\le\lambda_\ell\) be the eigenvalues of
\(B^{\mathsf T}B\). For large \(n\) the right side is positive and
\(\sigma_{d+j}(S)^2=n-1-T\lambda_j\). In particular,
\[
      \frac{\lambda_4}{g}
         \le\frac{4s(\sqrt{n-1}-s)}{Tg}=O(T^{-1/2}).             \tag{7}
\]
At least four singular values of the border divided by \(\sqrt g\)
must tend to zero. This conclusion needs no product donor or choice
of its row ordering. It applies whenever the fourfold repetition of
the native blocks survives. The rational construction's near-isometry
has every \(\lambda_j/g=1+o(1)\), so that construction cannot retain
its four-site action and give an exact native signing on these orders.
Pairing sites gives packets of four in the same argument, and \(4\mid d\)
at every target order.

## Flat skew orthogonal matrices at every large even order

For every sufficiently large even \(r\) there is a real skew-symmetric
orthogonal matrix \(F_r\) with
\[
 \max_{i\ne j}\left|\sqrt r\,|(F_r)_{ij}|-1\right|
      =O(r^{-1/10}\sqrt{\log r}).
\]
Its diagonal is zero. The following compression keeps skew symmetry
throughout the change of dimension.

Choose a prime \(q\equiv3\pmod4\) in
\([r+r^{3/5},r+2r^{3/5}]\). The fixed-modulus short-interval prime
number theorem applies since \(3/5>7/12\). Put \(h=q+1\) and
\(k=h-r\). The normalized Paley skew conference matrix \(H\) of
order \(h\) has \(H^2=-I\), zero diagonal and off-diagonal magnitudes
\(1/\sqrt{h-1}\). [Thorner and Zaman, Theorem 1.1 and Remark 1.2](https://arxiv.org/pdf/2108.10878#page=3) · [Paley construction](https://doi.org/10.1002/sapm1933121311)

We can choose \(k\) coordinates whose principal block \(D\) satisfies
\(\|D\|=O(\sqrt{k\log h/h})\). To see this, take the first \(k\)
indices of a uniform random ordering and bisect this list repeatedly
into lengths differing by at most one. For sibling lists \(I,J\),
conditional on \(J\), the indices of \(I\) are a uniform sample
without replacement from the other \(h-|J|\) coordinates. The rows
of \(H\) on columns \(J\) have squared length at most
\(|J|/(h-1)\); their outer products sum to at most the identity.
Thus the expected sample Gram has norm at most \(|I|/(h-|J|)\).
The matrix Chernoff bound for sampling without replacement gives,
with failure probability at most \(h^{-4}\),
\[
          \|H_{I,J}\|^2\le C\,\max(|I|,|J|)\log h/h
\]
for an absolute \(C\). For example the matrix exponential bound with
parameter \((h-1)/|J|\) has a bounded mean exponent, and \(C\log h\)
in the negative tail exponent. A union bound covers all sibling pairs.
At each level the off-diagonal contributions have disjoint supports
on pairs of lists, so their joint operator norm is their largest
panel norm. Summing over levels gives the claimed bound for \(D\);
the singleton diagonal blocks vanish. [Gross and Nesme on matrix sampling without replacement](https://arxiv.org/abs/1001.2738)

Write \(H=\left(\begin{smallmatrix}A&U\\-U^{\mathsf T}&D\end{smallmatrix}\right)\)
and \(Q=U(I+D^2)^{-1/2}\). From \(H^2=-I\) we get
\(U^{\mathsf T}U=I+D^2\), so \(Q\) has orthonormal columns and
\(AQ=-QD\). Each row of \(Q\) has length \(O(\sqrt{k/h})\). On their
column space's orthogonal complement, \(A^2=-I\). We can therefore
replace the action \(-D\) on the column space by any skew orthogonal
matrix \(J\) of order \(k\), giving
\[
                    F_r=A+Q(J+D)Q^{\mathsf T}.
\]
Such a \(J\) exists because \(k\) is even. Conjugate a fixed direct
sum of planar quarter turns by a uniform orthogonal matrix in dimension
\(k\). For each fixed unit \(y\), \(Jy\) is uniform on the unit sphere
of \(y^\perp\), by invariance under the stabilizer of \(y\).
The sphere coordinate tail bound and a union bound over all pairs of
rows of \(Q\) give one choice with
\(\|QJQ^{\mathsf T}\|_{\max}=O(\sqrt{k\log h}/h)\).
The \(D\) term has maximum entry
\(O((k/h)^{3/2}\sqrt{\log h})\) by the row length bound.
Every off-diagonal entry of \(A\) has magnitude \(1/\sqrt{h-1}\).
Multiplying the two error bounds by \(\sqrt r\) and using
\(k=O(r^{3/5})\) proves the estimate.

In particular the signs can be kept skew while approximating the
target spectrum. More precisely, for any fixed \(\gamma<1/16\)
with \(\gamma>0\) one obtains a skew sign matrix \(Z\) off the
diagonal, zero on the diagonal, with every singular value of \(I+Z\)
equal to \((1+O_\gamma(r^{-\gamma}))\sqrt r\), for all large even \(r\).
In the preceding argument take \(k\asymp r^{7/12+\delta}\) for a
sufficiently small fixed \(\delta>0\), by the same prime theorem.
The relative entry error becomes
\(O(r^{-1/8+3\delta/2}\sqrt{\log r})=\varepsilon\).
Draw the upper-triangular signs independently with means equal to the
entries of \(F_r/\|F_r\|_{\max}\) and reflect them with opposite signs.
Each unordered pair contributes a centered rank-two skew matrix with
norm at most two, and the variance norm is \(O(r\varepsilon)\), since
all off-diagonal means have magnitude \(1-O(\varepsilon)\).
Matrix Bernstein applied to the Hermitian matrices obtained by
multiplication by \(i\) bounds the noise by
\(O(\sqrt{r\varepsilon\log r}+\log r)\) with probability tending to one.
The mean has all singular values \(1/\|F_r\|_{\max}\).
Adding the diagonal identity costs at most one more in operator norm.
This proves the asserted bound. The event estimated here is closeness
of singular values; exact orthogonality of the rounded signs still
requires a separate argument. [Tropp, matrix Bernstein inequality](https://arxiv.org/abs/1004.4389)
