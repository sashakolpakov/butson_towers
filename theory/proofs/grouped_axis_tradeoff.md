# Column pair failures, row pair failures and rank at almost every order

Fix \(a>2\) and write \(L=\log X_0\). At a relative-density-one set
of orders \(4\mid n\) in \([X_0,2X_0]\), there is a family of sign
squares \(Y_k\), \(0\le k\le M\), with \(M\asymp n/L^a\). For
uniform distinct row and column pairs, let \(p_r,p_c\) be the
respective probabilities of nonzero inner product. Every member has
\(p_r=O_a(L^{-a})\). At \(k=0\) it also satisfies
\((n-1)p_c=O_a(L^{-a})\). At \(k=M\) it is nonsingular and
\((n-1)p_c=2+o(1)\). The rank increases by one at each step.
The column probability crosses \(1/(n-1)\) halfway to full rank,
up to \(o(M)\) steps. We give the exact count below.

## The sign square before appending columns

Use the two spatial widths \(h_1,h_2\), write \(h=h_1h_2\), and put
\(t=\ell+1,\ G=gh,\ M=G-d\). They satisfy
\[
 n=\ell G+M,\quad (h_1,h_2)=4,\quad
 d\asymp n/L^{3a+3},\quad \ell\asymp L^a,\quad
 L^a\le h_1\le L^{3a},\quad g\asymp X_0^{1/2}L^{2a+4}.
\]
Each of \(h_1,h_2,t,M\) is one more than a prime power congruent to
three modulo four. Here \(G,M\asymp n/\ell\) and \(h_2\ge h_1\)
eventually. Since \(h\le n/(\ell g)\), we have \(g\ge h_2\) and
\(h^2=O_a(X_0/L^{6a+8})=o(d)\). The width theorem supplies
nonnegative weights \(u,v,w\) with \(u+v+w=g,\ n=tuh+4w\).
[Density and choice of widths](two_spatial_widths_density.md)

For \(i=1,2\) let \(C_i\) be the Paley skew conference matrix of
order \(h_i\), with finite field labels and a label at infinity.
Let \(R_i\) negate the coordinate at infinity and send the finite
basis vector \(e_x\) to \(e_{-x}\). Quadratic-character parity and
the sign at infinity give \(R_iC_iR_i=-C_i\). Consequently
\(H_i=(I+C_i)R_i\) is symmetric, has both Grams \(h_iI\), and
anticommutes with \(C_i\). We shall also use \(I-C_i=R_iH_i\).
[Paley, *On Orthogonal Matrices*](https://doi.org/10.1002/sapm1933121311)

Set
\[
 H=H_1\otimes H_2,\qquad C=-C_1\otimes H_2+I_{h_1}\otimes C_2 .
\]
The two terms of \(C\) occupy disjoint blocks. Its diagonal is zero,
its other entries are signs, and it is skew. Its mixed Gram cancels
because \(C_2H_2=-H_2C_2\), giving weight
\((h_1-1)h_2+h_2-1=h-1\). Each summand anticommutes with \(H\).
Thus \(-C\) can replace the single Paley conference matrix in the
scalar group construction.

Let \(U,V,W\) be the disjoint coefficients of its full orthogonal
design at order \(g\), of weights \(u,v,w\). Write \(S\) for the core
of a normalized symmetric Hadamard matrix of order \(t\), and \(J\)
for the all-ones square of order \(\ell\). The physical sign square is
\[
 X=U\otimes H\otimes S+V\otimes H\otimes J
       +W\otimes\big(I_h\otimes(J-2I_\ell)-C\otimes J\big).
\]
Its labels are \((i,x_1,x_2,z)\), with an outer design index \(i\),
two spatial indices and a tag \(z\le\ell\). Fixing \((i,x_1,x_2)\)
gives one of \(G\) groups. The scalar group identity is
\[
 XX^{\mathsf T}=X^{\mathsf T}X
          = nI_{\ell G}-M(I_G\otimes J).
 \tag{1}
\]
Indeed, on within-group contrasts the squared scale is \(tuh+4w=n\).
On group constants the \(W\)-block is \((t-3)I_h-\ell C\).
Anticommutation with \(H\) and skew symmetry of \(C\) still cancel
the mixed Gram terms, so its squared scale there is
\(\ell^2G-(t-2)n=n-\ell M=M+\ell d>0\). In particular \(X\)
is invertible.
[Scalar group identity and block proof](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products)

## Choosing \(M\) original columns to copy

Choose \(B\in[0,h_2/4)\) with \(Bh_1\equiv M\pmod{h_2}\), using
\((h_1,h_2)=4\) and \(4\mid M\). Put \(A=(M-Bh_1)/h_2\ge0\).
Select \(B\) different outer design indices \(i\). At each one take
all \(h_1\) positions of the first spatial coordinate with second
coordinate fixed at the finite field element \(0\). At the other
outer indices take \(A\) distinct whole lines of length \(h_2\),
fixing the first spatial coordinate on each line. There are enough
indices for the first choice since \(g\ge h_2\). The second requires
\(A\le(g-B)h_1\), equivalently \(d\ge Bh_1(h_2-1)\), which follows
from \(h^2=o(d)\). These lines select exactly \(M\) different groups.
In each select the column with the same fixed tag \(z_0\).

Assign the selected groups distinct columns \(f_i\) of a Hadamard
matrix of order \(M\), indexing these words by the selected groups.
Assign the \(d\) remaining groups to distinct words already used.
There is room since \(d=o(M)\). Append the assigned word below each
physical column, identically for all tags of one group. This gives
\(\ell G\) original columns of length \(n\). For each selected
column append one more column with the same top and with bottom
word \(\epsilon_i f_i\). Take \(\epsilon_i=-1\) for \(k\) selected
groups and \(+1\) for the rest.

## Row pairs

A pair incident to one of the \(M\) bottom rows has probability at
most \(2M/n\). Among the top rows discard pairs containing a row
with tag \(z_0\) or with \(x_2=0\), at cost \(O(1/\ell+1/h_2)\).
In the remaining rows a copied column comes from a \(U\)- or \(V\)-block
with spatial row \(\pm H[x,:]\), or from a \(W\)-block with spatial
row from \(\pm(I-C)\). For \(U\), the multiplier
\(S_{z,z_0}\) is fixed along a whole spatial line. On a \(W\)-block
we use
\[
                I-C=I_{h_1}\otimes(I_{h_2}-C_2)+C_1\otimes H_2 .
\]

On a line of length \(h_2\), if the first spatial row coordinate
equals the fixed first column coordinate, the \(W\)-row is a signed
row of \(I-C_2\). Otherwise it is a signed row of \(H_2\). Since
\(I-C_2=R_2H_2\), all possibilities have row label in the orbit
\(\{x_2,-x_2\}\) of the finite reflection, with infinity fixed.
This also holds for \(U,V\).

On a line of length \(h_1\) the fixed second column coordinate is
finite zero. Here \(R_2e_0=e_0\) and \(x_2\ne0\), so
\((I-C_2)_{x_2,0}=-(H_2)_{x_2,0}\). The restriction in a
\(W\)-block is a signed row of \(I-C_1=R_1H_1\).
In a \(U\)- or \(V\)-block it is a signed row of \(H_1\).
The possible labels thus belong to the reflection orbit of \(x_1\).

If two top rows have disjoint orbits in both coordinates, their
inner product vanishes on every appended line by orthogonality in
\(H_1\) or \(H_2\). Their groups differ, so (1) also makes their
inner product zero on the original columns. Orbit coincidence
costs \(O(1/h_1+1/h_2)\), since each orbit has at most two labels
and all spatial labels occur equally often. This proves, uniformly
in \(k\),
\[
                    p_r=O(1/\ell+1/h_1+1/h_2)=O_a(L^{-a}).
\]

## Exact rank and column pairs

The original columns are independent by invertibility of \(X\).
Subtracting the parent from each new column leaves zero or
\((0,-2f_i)^{\mathsf T}\), in top and bottom coordinates. The
\(k\) nonzero differences are independent. Their span intersects
that of the originals trivially, since any nonzero combination
of the originals has nonzero top. Thus
\(\operatorname{rank}Y_k=\ell G+k=n-M+k\).

Write \(e_c\) for the number of unordered distinct column pairs
with nonzero inner product. Among originals, each pair of groups
assigned the same word contributes \(\ell^2\) failures by (1).
There are precisely \(d\) such group pairs. For a new column from
group \(i\), its product with the original tag \(z\) in that group is
\[
                n\,{\bf1}_{z=z_0}+(\epsilon_i-1)M .
\]
Its parent always contributes one failure because \(n>2M\).
Its other \(\ell-1\) siblings fail precisely when the sign was
reversed. If one remaining group shares its word, every tag in that
group contributes \(\epsilon_i M\). All other groups are orthogonal
to the new column, as are the other new columns, which have
distinct parent groups and orthogonal bottom words. We obtain
\[
 e_c=d\ell^2+d\ell+M+k(\ell-1),\qquad (n-1)p_c=\frac{2e_c}{n}.
 \tag{2}
\]
For \(k=0\), \(d\ell^2/n=O_a(L^{-a-3})\) and \(M/n=O(1/\ell)\).
For \(k=M\), \(\ell M/n\to1\), giving the two endpoints stated above.

The column probability is strictly below \(1/(n-1)\) exactly when
\[
        k< k_*=
        \frac M2-\frac{d\ell(2\ell+1)}{2(\ell-1)}
        =\frac M2-o(M).
\]
At \(k=\lceil k_*\rceil-1\), it lies strictly below the threshold
and \((n-1)p_c\ge1-2(\ell-1)/n\). Equality in the column threshold
occurs at an integer rank exactly when \(2(\ell-1)\mid3d\), by
reducing the displayed numerator using that \(d\) is even and
\(\ell\equiv1\bmod(\ell-1)\). Otherwise choosing the two nearest
integers with mean \(k_*\) yields equality in expectation.

For the fixed original columns and these copied tops, the constant
two at full rank is optimal even if the new bottom words can be
arbitrary signs. A new bottom word \(y_i\ne f_i\) satisfies
\(\langle y_i,f_i\rangle<M\) and so fails against all \(\ell-1\)
original siblings other than its parent. Full rank requires every
one of the \(M\) new bottom words to change. Hence
\(e_c\ge M(\ell-1)=(1-o(1))n\) throughout this model.

None of these squares is Hadamard, as the \(d\ell^2\) failures
among originals persist at every rank. For a fair choice of axis the
failure probability is \((p_r+p_c)/2\). The product bound for
non-Hadamard squares gives \(p_rp_c\ge1/(n-1)^2\), so crossing the
strict column threshold forces \(p_r>1/(n-1)\) and the mixed
probability stays at least \(1/(n-1)\).
[Two-axis pair criterion](gram_pair_threshold.md#proof)

In fact the mixed probability misses the threshold by a growing factor
at every rank in (2). Write \(F_D\) for the \(M\)-by-\(d\) matrix of
words assigned twice. The last \(M\) rows have Gram
\[
     (\ell+1)M I_M+\ell F_DF_D^{\mathsf T}
\]
regardless of \(k\). Each of the \(d\) columns of \(F_D\) has a
second group of \(\ell\) copies, and reversing a lower word preserves
its outer product. Orthogonality of these columns gives
\(\|F_DF_D^{\mathsf T}\|_F^2=dM^2\). The diagonal accounts for
\(Md^2\), and each off-diagonal entry has magnitude at most \(d\).
Thus the bottom rows alone give at least \(M(M-d)/(2d)\) failed
unordered pairs. With \(p=(p_r+p_c)/2\), this yields
\[
    (n-1)p\ \ge\ \frac{M(M-d)}{2dn}
                \ \gg_a\ (\log n)^{a+3}.                       \tag{3}
\]
Randomizing the choices of signs, lines or repeated words preserves
this lower bound whenever the width estimates hold.

## How many entries inside the original square must change?

The following estimate applies with an arbitrary border on all four sides after permuting the chosen rows and columns to the front. It uses only (1). Write \(s=\ell G=n-M\), \(\lambda=n-\ell M\), and let \(K\) count changed signs inside the \(s\)-by-\(s\) block \(X\). Any ordinary Hadamard completion after such changes requires
\[
    K\ \ge\ \frac{G-M}{4}\,(\sqrt n-\sqrt\lambda)^2.             \tag{4}
\]
Indeed, write the first \(s\) columns of the proposed square as \([X+D;T]\), with \(T\) of height \(M\). The group-constant subspace has dimension \(G\), so its intersection with \(\ker T\) contains \(d=G-M\) orthonormal vectors \(v_i\). Equation (1) gives \(\|Xv_i\|=\sqrt\lambda\). Orthogonality of the proposed columns requires \(\|(X+D)v_i\|=\sqrt n\). The triangle inequality and Bessel's inequality give
\[
  d(\sqrt n-\sqrt\lambda)^2\le\sum_i\|Dv_i\|^2
                   \le\|D\|_F^2=4K .
\]
The bound allows changing every border entry. At the widths above \(\lambda=M+\ell d=o(n)\), so (4) requires at least \((1-o(1))nd/4\) changes inside the block. The same argument applies at **every** sufficiently large multiple of four using the [pointwise grouped widths](scalar_group_row_iteration.md#choosing-the-group-sizes-at-a-prescribed-length), even where a Hadamard matrix at the smaller width \(M\) is unavailable.

For a sampler allowed to change the block, set \(K_0=d(\sqrt n-\sqrt\lambda)^2/4\). At any such prescribed order let \(p\) be the failure probability of the fair row-or-column test. Every draw with \(K<K_0\) fails to be Hadamard. Combining this fact with the [pair-count bound](gram_pair_threshold.md#a-one-pair-target-for-a-distribution-on-full-sign-matrices) gives
\[
    (n-1)p\ \ge\ \Pr(K<K_0),\qquad
    \mathbb E K\ \ge\ K_0[1-(n-1)p]_+ .
\]
In particular a sampler reaching a fixed margin \((n-1)p\le1-\delta\) must change at least \(K_0\) interior signs with probability at least \(\delta\).

## A different border and an exact condition on the interior

Here is a way to remove the repeated-word contribution in (3) and
allow the interior changes required by (4). Use the same density-one
widths. There are Hadamard matrices of orders \(M\) and \(G=gh_1h_2\),
the latter by tensoring the three known factors. Choose an order-\(M\)
Hadamard matrix \(Z\). Write two order-\(G\) Hadamard matrices as
\([F\ U]\) and \([L\ V]\), splitting their columns into sets of
sizes \(M,d\). Let \(P=I_G\otimes{\bf1}_\ell\), so \(P^{\mathsf T}P=\ell I_G\).
Write \(B=P^{\mathsf T}XP/\ell\) for the integer matrix of \(X\) on
group constants. The entries of \(B\) are the signed row sums of the
individual tag blocks. Keep the action of \(X\) on within-group
contrasts and allow its action \(B\) on constants to change.

For these fixed choices the following two conditions on an integer
\(d\)-by-\(d\) matrix \(W\) are together equivalent to a sign
completion with the specified border and this freedom on constants:
\[
 \begin{aligned}
 W^{\mathsf T}W&=nG^2 I_d,\\
 U W V^{\mathsf T}
   &\equiv G F Z^{\mathsf T} L^{\mathsf T}+G^2 B
                  \pmod {2\ell G^2}.                              \tag{5}
 \end{aligned}
\]
The congruence holds entrywise. In these widths
\(d\asymp n/(\log n)^{3a+3}\). The norm equation alone has integer
solutions at every one of the orders. Indeed \(4\mid d\). Write
\(n\) as the sum of four integer squares and use the real integer
matrix for multiplication by this quaternion. Its Gram is \(nI_4\).
Place \(d/4\) copies on the diagonal and multiply by \(G\).

To prove (5), put
\[
 B_*=-FZ^{\mathsf T}L^{\mathsf T}/G+UWV^{\mathsf T}/G^2,\qquad
 Y=\begin{pmatrix}
 X+P(B_*-B)P^{\mathsf T}/\ell & PF\\
 L^{\mathsf T}P^{\mathsf T} & Z
 \end{pmatrix}.
\]
On contrasts the old map is unchanged and has squared scale \(n\).
Use the bases \([F\ U]/\sqrt G\) in the range of the group constants
and \([L\ V]/\sqrt G\) in their domain. On the \(d\) omitted
directions the new map is \(W/G\). On the \(M\) remaining directions
together with the \(M\) border coordinates it has matrix
\[
       \begin{pmatrix}
       -Z^{\mathsf T} & \sqrt{\ell G}\,I_M\\
       \sqrt{\ell G}\,I_M & Z
       \end{pmatrix}.
\]
Both Grams of this last matrix equal \((M+\ell G)I_{2M}=nI_{2M}\).
Thus the norm equation alone gives both Grams of \(Y\) exactly.
Its \(M\) bottom rows and \(M\) rightmost columns consist entirely of
signs. Each is perpendicular to every other label on its own axis.

The top-left block changes by the same scalar
\((B_*-B)_{ij}/\ell\) at every entry of the tag block \(i,j\).
The congruence in (5) makes every such change an even integer. All
entries of \(Y\) are then odd integers. Each row contains \(n\) of
them and has squared norm \(n\), so every entry has absolute value
one.

Conversely, suppose a sign completion keeps the stated panels and
has top-left block \(X+P(B_*-B)P^{\mathsf T}/\ell\). Its cross Grams
give \(B_* L=-FZ^{\mathsf T}\) and \(B_*^{\mathsf T}F=-LZ\).
The two Hadamard bases therefore give precisely the displayed form
of \(B_*\), with \(W=U^{\mathsf T}B_*V\). The shifts of the tag
blocks are differences of signs, hence even integers, so \(B_*\)
and \(W\) are integral and the congruence follows. Orthogonality on
the remaining \(d\) directions gives the norm equation. In particular
a preliminary necessary condition on the choice of panels is
\[
        BL+FZ^{\mathsf T}\equiv0,\qquad
        B^{\mathsf T}F+LZ\equiv0\pmod{2\ell}.
\]
The norm equation therefore supplies a rational orthogonal completion
at squared scale \(n\) with both specified sign borders. Simultaneous solvability of (5) at the retained
orders remains open.

One can bound the freedom in choosing \(Z\) even before choosing \(W\).
A tag block can change by a nonzero constant and still consist of signs
only if it was constant to begin with. Exactly those blocks have
\(|B_{ij}|=\ell\), and all other entries of \(B\) are odd. Since
\(BB^{\mathsf T}=(M+\ell d)I_G\),
\[
 \sum_{i,j}(B_{ij}^2-1)=G(\ell-1)d .
\]
There are at most \(Gd/(\ell+1)\) constant blocks, and any changed one
shifts \(B_{ij}\) by \(2\ell\) in magnitude. Put \(A=F^{\mathsf T}BL/G\).
Compress \(B_*-B\) by the two orthonormal frames and use
\(B_*L=-FZ^{\mathsf T}\) to obtain the necessary bound
\[
             \|A+Z^{\mathsf T}\|_F^2
       \le \|B_*-B\|_F^2 \le \frac{4\ell^2 Gd}{\ell+1}=o(M^2).
\]
Fix the two frames and a corner up to signs on its columns. For each
row of \(Z^{\mathsf T}\) choose the sign that minimizes its contribution
to the left side, breaking ties arbitrarily. The opposite sign costs at
least \(M\), since that row has squared norm \(M\). At most \(o(M)\) of
the signs can differ from these minimizing signs in a successful corner.
Independent fair column signs therefore give probability at most
\(2^{-M+o(M)}\) of admitting any solution of (5), by the size of a
Hamming ball. The minimizing signs can be chosen directly from \(A\).
Their residual still has to meet the bound and the equations in (5).
