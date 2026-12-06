# Which reciprocal heads can change together?

Use the mixed conference frame at width \(N=2m\equiv2\bmod4\).
Its native rows are \([C+iI_a\mid B]\), with \(C\) symmetric
conference, \(B=[H,H;K,-K]\), and \(a=h+k=2h-v\). Here \(H\) is
real Hadamard of order \(h\), \(K\) consists of \(0<k<h\) of its
rows, and \(V\) consists of the other \(v\). In a canonical
completion the outside heads are \(B^{\mathsf T}\), in physical order
and phase. All support and change counts below use this gauge.
[Canonical heads](forced_reciprocal_heads_in_mixed_frames.md)

## The graph of imaginary entries

In a square let \(Z_{cj}=1\), for \(c\ne j\), if the two-by-two
tail cell at indices \(c,j\) is imaginary. The four entries of any
off-diagonal cell are either all real or all imaginary. Indeed their
row and column sums are real, so one imaginary entry forces its
opposite in both directions. Each diagonal cell has one \(+i\) in
each row and column. Put \(Z_{cc}=1\) when the markers in this cell
are off the physical diagonal. These properties follow from the
canonical native row and column equations, since the imaginary part
of each prescribed sum matrix consists of two copies of \(I_h\).
[Physical cell equations](forced_reciprocal_heads_in_mixed_frames.md#listing-and-assembling-tails)

Let \(M\) be the outside tail's zero-one mask of imaginary entries
and \(L=[I_h;I_h]\). Over \(\mathbb F_2\),
\[
              M=I_{2h}+L Z L^{\mathsf T}.
\]
Each outside mask has odd weight. Two different outside rows have
perpendicular binary masks: apply the three-row identity with a native
row whose unique imaginary head entry is disjoint from both masks.
Thus \(MM^{\mathsf T}=I\). Since \(L^{\mathsf T}L=0\), this equation
is equivalent to \(Z=Z^{\mathsf T}\). In particular a choice at
head \(c\) to make cell \(c,j\) imaginary commits head \(j\) to the
same choice at \(j,c\). [Three-row identity](imaginary_entries_in_quaternary_sources.md#the-imaginary-supports-of-three-rows)

For the positive row at \(c\), the imaginary vectors on the two
tail legs are \(\mathbf e_c+t_c,-t_c\), where
\(Kt_c=0\) and \(t_c\in\{0,\pm1\}^h\). Its support is exactly the
support of \(Z_{c,:}\), including the marker if it moved. Since at
least one sign row of \(K\) annihilates \(t_c\), its weight is even.
Therefore the off-diagonal entries of \(Z\) specify an undirected
graph \(G\) and its diagonal is determined by the degree parities.
Conversely this graph prescription enforces all the binary mask
orthogonality equations. The signs at imaginary sites and the
ordinary complex Gram remain to be determined.
[Single-row native equations](paired_rows_in_mixed_conference_frames.md#when-a-row-has-only-one-imaginary-entry)

Put \(d=\lceil h/v\rceil\), which is at least two. A nonzero \(t_c\)
has at least \(d\) nonzero coordinates. The projection onto
\(\ker K\) is \(V^{\mathsf T}V/h\), with constant diagonal \(v/h\).
Testing a nonzero coordinate of \(t_c\) gives
\(1\le (v/h)\|t_c\|^2\). Thus every nonisolated vertex has degree
at least \(d-1\). If \(G\) has any edge, it has at least \(d\)
nonisolated vertices and \(d(d-1)/2\) edges. The number of
imaginary entries in the full physical matrix is exactly
\[
                  N+8|E(G)| .
\]
The \(N\) accounts for one marker per row, and each undirected edge
activates two physical cells of four entries. Hence a nonconference
completion has at least \(4d(d-1)\) extra imaginary entries. At the
every-width choice \(v=O(N^{21/40})\) they number
\(\Omega(N^{19/20})\). For a given alignment keep only pairs
\(\{c,j\}\) for which *both* transposed cells admit an imaginary
checkerboard. Repeatedly deleting vertices of degree less than
\(d-1\) preserves every possible active graph. If none survive,
only the single-marker case is possible. That case requires
\(N-1\) to be a sum of two squares.
[Every-width gap and conference restriction](decoding_mixed_conference_rows.md)

There is also an upper bound on the number of masks to examine. The
integer lattice \(\ker K\cap\mathbb Z^h\) is saturated of rank \(v\)
and so is a direct summand of \(\mathbb Z^h\). Reducing an integral
basis modulo two gives the columns of a binary \(h\)-by-\(v\)
matrix \(D\) of rank \(v\). Each row and column of the symmetric
\(Z\) lies in its column space. If \(R D=I_v\), then
\(Z=D(R Z R^{\mathsf T})D^{\mathsf T}\). The middle matrix is
symmetric. This gives at most \(2^{v(v+1)/2}\) masks before the
cell, degree and signed kernel tests.

## Placing a set of imaginary cells

Take any disjoint nonzero ternary words \(u_S\in\ker K\), indexed
by their supports \(S\) of even sizes \(s\). Let
\(p_S=(0_a,u_S,-u_S)^{\mathsf T}\). The signed imaginary matrix
\[
                    Y=I_N-\sum_S p_Sp_S^{\mathsf T}                 \tag{1}
\]
has entries \(0,\pm1\). Each support \(S\) gives a clique in \(G\)
and moves all its markers. Since \(B(u_S,-u_S)^{\mathsf T}=0\),
these imaginary parts satisfy the native imaginary equations on
both axes. One must also check the allowed physical cells and
supply the complementary real signs.

If an actual completion has
\(\dim_{\mathbb R}\ker K_{:,S}=1\) for every nonisolated connected
component \(S\) of \(G\), its signed imaginary matrix necessarily has
form (1). Within \(S\) every \(t_c\) is a nonzero multiple of one
ternary word \(u_S\). Their supports must be all of \(S\), because
every vertex is a neighbor of some vertex in the component.
The marker at \(c\) moves, so \(t_c(c)=-1\), giving
\(t_c=-u_S(c)u_S\). Opposite entries in each off-diagonal imaginary
cell and the diagonal markers now give (1).

There is a further check before attempting the real signs in (1).
If the square is \(X+iY\), then
\(XX^{\mathsf T}=X^{\mathsf T}X=NI-Y^2\), so \(X\) commutes
with \(Y^2\). On \(p_S\) the eigenvalue of \(Y\) is \(1-2s\);
on their common perpendicular space it is one. The numbers
\((1-2s)^2\) are distinct over the different support sizes \(s\ge2\).
Thus \(X\) preserves the span of the \(p_S\) of each fixed size.
Its matrix \(A_s\) in that basis is integral, since the vectors
have disjoint supports and unit nonzero entries. It is symmetric:
the imaginary Gram gives \(XY=YX^{\mathsf T}\), and the basis
vectors are orthogonal with equal length. Consequently
\[
                   A_s^2=(N-(2s-1)^2)I .
\]
Its diagonal entries are signs. Indeed on the matching
\(2s\)-by-\(2s\) physical block \(Y=I-p_Sp_S^{\mathsf T}\)
has a nonzero entry everywhere except the diagonal. There \(X\)
has just one sign per row. The off-diagonal entries of \(A_s\)
are even, being sums of \(2s\) signs between different blocks.

For a single component of size \(s\) this requires
\(N=(2s-1)^2+1\). For exactly two components of that size it
requires \(N=(2s-1)^2+1+b^2\) with \(b\) even. More generally
an odd number of components of size \(s\) makes
\(N-(2s-1)^2\) a square, by taking determinants. In that case
\(N\), and hence \(m=N/2\), is a sum of two squares: the two
odd squares representing \(2m\) give a representation of \(m\)
by taking the half-sum and half-difference of their roots. Thus
at the other indices (1) requires an even number of components
of each size.

## A simultaneous switch that produces an actual square

Suppose a canonical completion is a symmetric conference square
\(C_0+iI_N\). Choose disjoint real ternary words \(u_j\in\ker K\)
of one common weight \(s\), and form the columns
\(p_j=(0_a,u_j,-u_j)^{\mathsf T}\) of \(P\). The following
conditions can be checked directly on \(C_0\).

* On distinct indices \(x,y\) in the support of \(p_j\), require
  \(C_0(x,y)=-d_j p_j(x)p_j(y)\) for a sign \(d_j\).
* Require the span to be invariant, \(C_0P=P A\). For distinct
  \(j,k\) with \(d_j=d_k\), require \(A_{jk}=0\).

Then all the prescribed changes in
\[
             C_0+iI_N+\sum_j(d_j-i)p_jp_j^{\mathsf T}                 \tag{3}
\]
produce a second square with the native and reciprocal panels
fixed. Within each changed block its diagonal becomes the real
sign \(d_j\), and each off-diagonal entry becomes imaginary. The
orthogonal complement of the span of \(P\) is invariant under the
real symmetric \(C_0\) and the update vanishes there. On the span,
\(P^{\mathsf T}P=2sI\), \(A=A^{\mathsf T}\) and \(A^2=(N-1)I\).
The known internal signs give \(A_{jj}=-(2s-1)d_j\). With
\(D=\operatorname{diag}(d_j)\), the second condition is therefore
\(AD+DA=-2(2s-1)I\). The new matrix on the span is
\(A+2sD+i(1-2s)I\), whose Gram is \(NI\) by this identity.

One may switch any union of connected components of the graph with
edges \(jk\) where \(A_{jk}\ne0\), giving independent choices on
those components. Two supports joined by an edge cannot be split
while preserving orthogonality in (3): the switched and unswitched
eigenvalues of its imaginary part are \(1-2s\) and 1, while the
real part still connects them. This construction acts on an existing
square. General complex Hadamard switching also includes operations
with other geometries and equivalence conventions.
[General switching framework](https://doi.org/10.1007/s10801-026-01548-1)

Conversely, start with a completed \(X+iY\) of the form (1), including
several possible sizes. Since \(X\) preserves the eigenspaces of
\(Y^2\), and \(Y\) is a nonzero scalar on each such space, \(XY=YX^{\mathsf T}\)
implies \(X=X^{\mathsf T}\). Put \(d_j=(A_s)_{jj}\) on the block
containing \(p_j\). Subtracting \(\sum_j d_j p_jp_j^{\mathsf T}\)
from \(X\) gives a symmetric matrix \(C_0\) with zero diagonal and
signs everywhere else. On the common perpendicular space
\(C_0^2=(N-1)I\). On the block of size \(s\) its action is
\(A_s-2sD\), with \(D_{jj}=d_j\); squaring this shows that
\(C_0\) is conference precisely when
\((d_j+d_k)(A_s)_{jk}=0\) for all distinct same-size components.
This holds automatically when there are at most two components of
each size, by the off-diagonal equation in \(A_s^2\).

Thus at an odd \(m\) where neither \(m\) nor \(N-1\) is a sum of
two squares, a completion must have a connected imaginary component
with \(\dim\ker K_{:,S}\ge2\), or at least four components of the same
size and a nonzero interaction between two equal diagonal signs.
Indeed the component counts are even by the determinant argument,
while a conference \(C_0\) is impossible. The two arithmetic
exclusions hold together at a relative-density-one set of odd
indices by Landau's theorem.

One can also use the calculation to test an imperfect real input.
Start with a symmetric zero-diagonal sign matrix \(C_0\) carrying
the required native and reciprocal panels and disjoint signed
supports of common size \(s\) satisfying the internal signs and
invariance \(C_0P=P A\) above. Formula (3) gives a full square
exactly when \(C_0^2=(N-1)I\) on the perpendicular space and
\((A+2sD)^2=(N-(2s-1)^2)I\) on the supports. This test still
requires both identities on the specified input.

## Two squares differing by a matrix of rank one

Let \(U,U'\) be distinct completions in the *same* canonical gauge.
If \(\operatorname{rank}(U'-U)=1\), then there is an even \(s\)
and an odd integer \(l\), with \(|l|<s\), such that
\[
                            m=s^2+l^2 .                              \tag{2}
\]
Exactly \(s\) positive heads and their partners change, on both
legs of the same set of \(s\) tail coordinates. Every changed
entry moves to an adjacent fourth root. In particular, at a
relative-density-one set of odd indices, distinct canonical squares
must differ in rank at least two.
[Landau's counting theorem](https://msp.org/ant/2023/17-3/ant-v17-n3-p06-s.pdf#page=1)

The changed tail has zero pair sums on both axes by the native
equations. Its quadrants are \(D,-D,-D,D\), with
\(K D=D K^{\mathsf T}=0\). A rank-one nonzero \(D\) has rectangular
support \(I\times J\). Its nonzero entry moduli are \(\sqrt2,2\).
At least one of its two factors has constant modulus on its
support, since the products of two sets of positive numbers of
at least two sizes each take at least three values. Transpose the
two squares if necessary; they still have the same native and
canonical panels since \(C\) is symmetric. Normalize the constant
factor on the column side, so that
\[
 U'-U= z q^*,\qquad
 q=(0_a,g,-g)^{\mathsf T},\qquad z=(0_a,f,-f)^{\mathsf T}.
\]
The nonzero entries of \(g\) can be taken to be fourth roots:
entries of equal nonzero modulus within a row of the difference
are unit multiples of one another. Write \(s=|J|\). As \(Kg=0\),
summing any one row of \(K\) against \(g\) modulo \(1+i\) gives
\(s\) even.

Subtract the row Grams of the two squares. The result is
\((Uq)z^*+z(Uq)^*+2szz^*=0\), so
\(Uq=\lambda z\) and \(\Re\lambda=-s\).
Let \(r_1,r_2\) count the positive-head indices on which \(|f|\)
is respectively \(\sqrt2,2\). On an opposite-change row, each old
entry in the rectangle equals minus one half of its change.
That row gives \(\lambda=-s\). Then
\[
      2sN=\|Uq\|^2=s^2(4r_1+8r_2),
      \qquad m=s(r_1+2r_2),
\]
contradicting odd \(m\). Hence every change is adjacent.

Let \(u,v\) now be the binary indicators of \(I,J\).
Changing to an adjacent root toggles the imaginary mask; the
difference of the two symmetric graph matrices is \(uv^{\mathsf T}\).
This nonzero rectangle must be symmetric, so \(I=J\). On an
active physical row write \(z_i=(1+i)b_i\) for a fourth root \(b_i\).
At coordinate \(j\) in the support of \(q\), divide the old entry
by \(b_i\overline{q_j}\). Adding \(1+i\) must give another root,
so the old value is either \(-1\) or \(-i\). If \(t\) of the
\(2s\) old values are \(-1\), the row equation gives
\((1+i)\lambda=-t-i(2s-t)\). It makes \(t\) the same at every
active row. Now \(\|z\|^2=4s\), \(\|q\|^2=2s\), and
\[
              m=|\lambda|^2=s^2+(t-s)^2 .
\]
As \(m\) is odd and \(s\) even, \(l=t-s\) is odd and cannot
equal \(\pm s\). This proves (2).

There is a converse *test on an actual square*. Choose nonzero
unit-valued words \(b,g\) on the same \(s\) indices and zero
elsewhere, with \(Kb=Kg=0\). Put \(p=(0_a,b,-b)^{\mathsf T}\)
and \(q=(0_a,g,-g)^{\mathsf T}\). In the corresponding physical
rectangle divide \(U_{ij}\) by \(p_i\overline{q_j}\). If the only
values are \(-1,-i\), with exactly \(t\) occurrences of \(-1\)
in every row, and \(m=s^2+(t-s)^2\), then
\[
                         U+(1+i)pq^*
\]
is a second canonical square. In fact the specified rows already
use the entire squared norm \(2sN\) of \(Uq\), so all other
entries of \(Uq\) vanish. Thus \(Uq=\lambda(1+i)p\) with
\(\Re\lambda=-s\); the preceding Gram calculation applies in
reverse. The local condition checks flatness. Trade rectangles
on disjoint index sets can be used in any combination, since
their right factors are perpendicular and their entries are disjoint.
This constructs variants from a square when the stated test passes.

At width 14 the two canonical completions of the order-six
conference example differ in rank two. Formula (3) connects them
with \(s=2\), \(d_1=1,d_2=-1\) and
\[
 A=\begin{pmatrix}-3&2\\2&3\end{pmatrix},\qquad
 A+2sD=\begin{pmatrix}1&2\\2&-1\end{pmatrix}.
\]
All four positive heads change, in 32 physical entries. The
physical imaginary count increases from 14 to 30. Neither single
switch gives a square; here \(m=7\) fails (2).
[Exact finite replay](../tests/test_mixed_conference_pairs.py)
