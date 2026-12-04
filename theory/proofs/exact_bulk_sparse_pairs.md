# An exact singular value and sparse Gram errors in the same square

For every fixed \(0<\epsilon<1/16\) and every sufficiently large
multiple of four \(n\), there is a nonsingular sign square \(X\) with
\[
 \operatorname{rank}(XX^{\mathsf T}-nI)=O(n^{3/4+\epsilon}),\qquad
                   p_r,p_c=O(n^{-1/4+\epsilon}).
\]
Here \(p_r,p_c\) are the probabilities of a nonzero inner product for
uniform distinct row and column pairs of this one square. Both Gram
matrices have eigenvalue \(n\) on a space of dimension
\(n-O(n^{3/4+\epsilon})\). The construction replaces each inner
Hadamard block by its normalized core and then adds a border.
This preserves the directions perpendicular to the constant vector
inside each core. The Gram entries on the remaining directions can
be counted in the original row and column coordinates.

## Parameters and blocks

Choose powers of two \(t,g,K\) within a fixed factor of
\(n^{1/4-\epsilon}, n^{1/2+\epsilon}, n^{1/4+3\epsilon/2}\),
respectively. Put \(h_*=n/(t(g-K))\). By the
[symmetric-order progression](symmetric_hadamard_orders.md#gaps-and-a-principal-submatrix-at-any-large-order)
there is a symmetric Hadamard order \(h\le h_*\) with
\(0\le h_*-h\le n^{o(1)}\). Thus \(h\asymp n^{1/4}\).
Normalize a symmetric Hadamard matrix \(H\) of order \(h\) so its first
row and column consist of plus signs. Simultaneous sign changes on rows
and columns do this after an overall sign change if needed.

Use the integer division from the [exact singular-value construction](exact_bulk_singular_values.md):
\[
 a=2\left\lfloor\frac{n}{2th}\right\rfloor,\quad
 w=(n-tha)/4,\quad b=\lfloor w/h\rfloor,\quad c=w-hb .
\]
Then \(0\le b<t/2,\ 0\le c<h\). Write \(u=a-(g-K)\).
Since \(g-K\) is even,
\(0\le u\le(g-K)(h_*-h)/h\le n^{1/4+\epsilon+o(1)}\).
Consequently \(u,b,c=o(K)\), and \(u\) is even.
The [three-weight dyadic design](dyadic_two_weight_seed.md#three-weights-one-even)
gives disjoint ternary \(g\)-squares \(U,V,W\) of weights \(a,b,c\).
For every real \(x,y,z\), the Gram of \(xU+yV+zW\) on either axis is
\((ax^2+by^2+cz^2)I_g\). The column identity follows from the row
identity for square matrices, including the zero-weight case. The
extension from \(K\) to \(g\) has a useful support property. Partition
the labels by the \(g/K\) choices of their upper dyadic coordinates.
Every cell joining different parts belongs to \(U\). Indeed its last
unequal tensor coordinate is one of the extension indices, all of
which are assigned to \(U\) with a full sign factor. The matrices
\(V,W\) and the indicator \(Z\) of positions unused by all three
coefficients are therefore block diagonal on these parts.

Put \(G=gh,\ T=t-1,\ d=tG-n,\ \ell=n-TG=G-d\). The division above gives
\[
 d=th(K-u)-4(hb+c)\sim thK,\qquad
 d/G\asymp tK/g\asymp n^{-\epsilon/2}.
\]
Thus \(\ell\sim G\) is positive and divisible by four. A native row
or column has labels \((i,j,v)\) with \(g,h,T\) possible values,
respectively. There are \(\ell\) further labels on each axis.

Let \(A\) be the core of the normalized symmetric Sylvester matrix
of order \(t\). It has row sums \(-1\) and \(A^2=tI_T-J_T\), where
\(J_T\) is the all-ones square. Put \(C=J_T-2I_T\). For outer labels
\((i,j),(i',j')\) fill the native \(T\)-square as follows.

* At a nonzero \(U_{ii'}\), use \(U_{ii'}H_{jj'}A\).
* At a nonzero \(V_{ii'}\), use \(V_{ii'}H_{jj'}C\).
* At a nonzero \(W_{ii'}\), use \(W_{ii'}C\) for \(j=j'\) and
  \(W_{ii'}J_T\) for \(j\ne j'\).
* At a position of \(Z\), use \(J_T\).

Call the resulting sign square \(Y\), of order \(TG\). In the
native-to-added rectangle repeat each row of a \(G\)-by-\(\ell\)
sign matrix \(B\) over its \(T\) labels. Repeat the columns of an
\(\ell\)-by-\(G\) sign matrix \(E\) in the other rectangle. Let \(F\)
be the \(\ell\)-square sign corner.

## The two Gram matrices

On the \(T\)-coordinate space perpendicular to the constant vector,
diagonalize \(A\). Its eigenvalues \(\lambda\) there have
\(\lambda^2=t\). On each such direction \(C=-2I\) and \(J_T=0\).
The native matrix is represented there by
\[
  (\lambda U-2V)\otimes H-2W\otimes I_h .
\]
Its two Grams equal \(nI_G\), since \(H=H^{\mathsf T}\),
\(H^2=hI_h\), distinct design coefficients have zero mixed Gram,
and \(tah+4bh+4c=n\). The wings see only the constant
direction. Thus all \((T-1)G\) fiber-contrast directions survive
with exact squared singular value \(n\). The remaining dimension
is \(G+\ell=O(n^{3/4+\epsilon})\).

On the unit constant vector of each fiber the native matrix is
\[
 L=L_*+TS\otimes J_h,\qquad
 L_*=D\otimes H-2W\otimes I_h,\quad
 D=-U+(T-2)V,\quad S=W+Z .
\]
In particular the correction on the \(h\)-diagonal of a \(W\)-tile is
\(-2W_{ii'}\), since the constant eigenvalue is \(T-2\) there and
\(T\) off its diagonal, before the sign \(W_{ii'}\). The matrix
\(L_*\) has both Grams equal to \(\alpha I_G\), where
\(\alpha=(a+(T-2)^2 b)h+4c>0\).

In expanding \(LL^{\mathsf T}\), terms containing \(SS^{\mathsf T}\),
\(SW^{\mathsf T}\), or \(WS^{\mathsf T}\) join \(i,i'\) only within
the same part of size \(K\). The other cross terms contain
\(HJ_h=he_1\mathbf1^{\mathsf T}\) or its transpose, so at least one
of \(j,j'\) equals one. The same calculation for \(L^{\mathsf T}L\)
uses \(S^{\mathsf T}S,S^{\mathsf T}W,W^{\mathsf T}S\), with the same
support property. In particular the fraction of ordered distinct
outer labels carrying a nonzero off-diagonal entry on either axis is
\(O(K/g+1/h)\).

In the full square, the matrix on the constant directions and added
labels, in orthonormal coordinates, is
\[
 \begin{pmatrix}L&\sqrt T B\\ \sqrt T E&F\end{pmatrix}.
\]
Its native row Gram is \(LL^{\mathsf T}+TBB^{\mathsf T}\), and the
native column Gram is \(L^{\mathsf T}L+TE^{\mathsf T}E\).
An entry of either native Gram defect in physical coordinates
is \(1/T\) times its outer-label defect. This follows because the
contrast part has Gram \(nI\). It also applies to distinct labels in
one fiber. The outer defect has zero diagonal because each physical
row and column has squared length \(n\).

For \(B\) assign the \(G\) labels, as evenly as possible, to
\(\lfloor\ell/3\rfloor\) mutually orthogonal sign rows of length
\(\ell\). These exist for every sufficiently large \(\ell\equiv0\bmod4\)
by [Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6).
Use the same assignment for \(E^{\mathsf T}\) initially. A collision
of assigned words costs \(O(1/G)\) in the pair probability because
\(\ell\sim G\). Pairs meeting an added label cost at most
\(2\ell/n=O(1/t)\) on either axis, regardless of \(F\).
Together the terms are \(O(K/g+1/h+1/G+1/t)=O(n^{-1/4+\epsilon})\).

## Choosing a nonsingular filling

Since \(L_*\) is invertible and \(\operatorname{rank}(S\otimes J_h)\le g\),
the nullity \(k\) of \(L\) is at most \(g<\ell\). Choose an invertible
\((G-k)\)-minor of \(L\). Allow the \(k\) omitted rows of \(B\), the
\(k\) omitted columns of \(E\), and all signs of \(F\) to vary. This
affects at most \(O(k/G)=O(1/h)\) of the native pair choices on either
axis, since each change stays constant along its fiber.

The determinant of the displayed compressed square is multiaffine in
the free signs. Match the \(k\) omitted native rows to \(k\) distinct
added columns, and \(k\) distinct added rows to the \(k\) omitted
native columns. Match the remaining added rows and columns bijectively.
The monomial in the free entries on that matching has coefficient
equal up to sign to \(T^k\) times the invertible minor. A nonzero
multiaffine polynomial cannot vanish on every choice of independent signs,
since its coefficients are its inner products with the corresponding
monomials on the sign cube. Hence a nonsingular filling exists.
The complementary contrast action was already invertible.

## Limits of changing only the wings

One can rule out completion with this native square even if the wings
are arbitrary real matrices. Expanding the Gram after the rank-at-most-\(g\)
change from \(L_*\) to \(L\) gives
\(\operatorname{rank}(LL^{\mathsf T}-\alpha I)\le2g\). Hence \(Y\)
has squared singular value \(\alpha\) at least \(G-2g\) times. Moreover
\(\alpha=O(gh+t^3h+h)=o(n)\), since \(t^3h=O(n^{1-3\epsilon})\).
Thus \(nI-YY^{\mathsf T}\) has rank at least \(G-2g\). The \(\ell\)
added columns would have to supply exactly this Gram, but
\(\ell=G-d<G-2g\), since \(d\sim thK\gg g\). Transposition gives
the same obstruction on the other axis.

For fiber-constant wings one can also bound the pair count from below.
The native outer Gram has eigenvalue \(\alpha\) with multiplicity
at least \(d-2g\). Indeed the eigenspace of \(LL^{\mathsf T}\)
at \(\alpha\) intersects \(\ker B^{\mathsf T}\) in at least that
dimension, because \(\operatorname{rank}B\le\ell=G-d\).
The transposed statement uses \(E\).
Thus its defect from \(nI\) has rank at least \(d-2g\) and zero
diagonal. Such a symmetric matrix has at least \((d-2g)/2\)
nonzero unordered pairs, since its rank is at most the number of
nonzero rows, which is at most twice the pair count.

Each of these outer failures yields \(T^2\) failed physical pairs.
Thus on each axis \((n-1)p\ge T^2(d-2g)/n\), which grows at least
as a constant times \(n^{1/4-3\epsilon/2}\).
The result gives few failed pairs and many exactly correct singular
values in the same matrix. Its native block must also change to reach
Hadamard orthogonality.
