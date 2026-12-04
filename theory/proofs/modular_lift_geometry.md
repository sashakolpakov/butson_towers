# How far a modular witness can be from an ordinary Hadamard matrix

For an order-\(n\) sign matrix \(Y\), write \(F(Y)=\|YY^T-nI\|_F^2\).
A two-sided modular witness at modulus \(K\) satisfies both
\(YY^T\equiv Y^TY\equiv nI\pmod K\). The row and column definitions
of \(F\) agree by the cyclic trace identity. All distances below count
entries at their original labelled coordinates. A comparison with
*every* real Hadamard matrix includes its signed row and column permutations.

## Moves between modular witnesses

Let \(Y,Z\) be two-sided witnesses at the same order and modulus. For
each column \(j\) let \(E_j=\{a:Y_{aj}\ne Z_{aj}\}\). Direct expansion gives
\[
 (Z^TZ-Y^TY)_{jk}=-2\sum_{a\in E_j\mathbin\triangle E_k}Y_{aj}Y_{ak}.
\]
The left side is divisible by \(K\). If every two column masks have
symmetric difference smaller than \(K/2\), the entire column Gram is
unchanged over the integers. The transpose statement holds for row masks.
Thus a move that changes \(F\) must touch at least \(\lceil K/2\rceil\)
rows and as many columns. Some row and some column must each contain at
least \(\lceil K/4\rceil\) edits. Any chain of modular moves individually
below either mask-diameter threshold preserves \(F\) throughout.

A checkerboard switch reverses the four signs of an alternating
two-by-two square. In a particular row dot product it changes both
rows on the same two coordinates, just one row on those coordinates,
or neither. The change has magnitude at most four in all three cases.
The same holds for a column dot. Any path of such switches between
two modular endpoints with a different row or column Gram therefore
has length at least \(\lceil K/4\rceil\), with arbitrary intermediate
Gram residues. A matrix with a dot product of absolute value \(P\)
requires at least \(\lceil P/4\rceil\) switches to reach an ordinary
Hadamard matrix. For the literal order-5756 witness, \(P=5632\) gives
1,408 switches. The bound below uses many rows at once.

## Rows that agree on many coordinates

Suppose \(v\) rows of \(Y\) agree on a set of \(L\) columns. Let \(Z\)
be any sign matrix whose distinct row dots have absolute value at most
\(\rho\). On those \(vL\) cells their Hamming distance \(e\) satisfies
\[
 e\ \ge\ \tfrac12\left(vL-\sqrt{Lv\,[n+(v-1)\rho]}\right).       \tag{1}
\]
Indeed, extend the common sign pattern by zero outside the \(L\)
columns to get \(u\). If \(z_1,\ldots,z_v\) are the corresponding rows
of \(Z\), then \(\langle u,\sum_a z_a\rangle=vL-2e\), while
\(\|\sum_a z_a\|^2\le vn+v(v-1)\rho\). Cauchy–Schwarz gives (1).
For mutually orthogonal target rows the latter squared norm is exactly
\(vn\). Bounds for disjoint groups of rows may be added.

In the [independent Paley core construction](independent_paley_cores.md)
each fibre has \(v\asymp\sqrt n\) rows agreeing on \(L=n-v\) columns.
If \(\rho=o(n)\), the square root in (1) is \(o(vL)\), uniformly in
the fibres. Together they cover all rows. Consequently every low-peak
matrix of this kind differs from the modular witness in at least
\((1/2-o(1))n^2\) signs. The same result holds after the column
permutation and sign changes that make the witness symmetric.

For the [nearby Paley seed construction](dyadic_tournament_designs.md),
write \(d=n-h\) for the increment and \(r\) for the number of expanded
sites. Their sizes satisfy \(K+1\le v\le V=o(n)\) and sum to \(d+r\).
As \(K\to\infty\), (1) with \(L=n-v\) requires at least
\((1/2-o(1))n(d+r)\) sign edits for any target with \(\rho=o(n)\).
Already within any one expanded site some row needs
\((1/2-o(1))n\) edits. This applies to the construction with subcubic
expected \(F\), for every assignment of its strides.

For the [order-5756 quaternion array](order_5756_mod128.md), take the
rows at one site in a single quaternion coordinate. All \(v\) rows
agree outside the four column copies of that site, giving
\(L=5756-4v\). For an ordinary Hadamard endpoint take \(\rho=0\).
Each integer bound is \(\lceil(vL-\lfloor\sqrt{5756vL}\rfloor)/2\rceil\).

| Site width \(v\) | Sites per quaternion coordinate | Common columns \(L\) | Required edits per row group |
| ---: | ---: | ---: | ---: |
| 39 | 10 | 5600 | 91,473 |
| 295 | 1 | 4576 | 630,886 |
| 423 | 1 | 4064 | 809,800 |
| 331 | 1 | 4432 | 687,551 |

Summing over all four quaternion coordinates gives at least 12,171,868
edits. A switch changes four cells, so any switch path to an ordinary
Hadamard matrix takes at least **3,042,967 switches**. This bound is
conditional on such a path. Its derivation requires neither normalized
margins for the witness nor an ordinary Hadamard matrix of this order.

## A small-peak criterion for a corrected crop

Crop a real Hadamard matrix of order \(h=n+d\) to an \(n\)-by-\(n\)
submatrix \(A\), with \(0<d<n\). Let \(B\) consist of the deleted-column
parts of the retained rows. Then \(AA^T=hI-BB^T\), so every off-diagonal
dot of \(A\) has absolute value at most \(d\). If \(Z\) is row modular
at \(K\) and its row edit masks relative to \(A\) have diameter \(D\)
in symmetric difference, its peak is at most \(d+2D\). Thus
\[
                  d+2D<K\quad\Longrightarrow\quad ZZ^T=nI .
\]
The condition allows, for example, up to \(b\) edits in every row when
\(d+4b<K\). It leaves the construction of a row-modular correction with
that edit budget open.

For dyadic \(K=2^k\) with \(K\nmid d\), any row-modular correction must
touch at least \(n-d\) rows. Indeed, on its set \(U\) of unchanged rows
the deleted block satisfies \(B_UB_U^T\equiv dI\pmod K\). Any square
integer matrix congruent to \(dI\pmod K\) is nonsingular: after division
by \(2^{v_2(d)}\) its reduction modulo two is the identity. Hence
\(|U|=\operatorname{rank}(B_UB_U^T)\le d\). A two-sided correction
likewise touches at least \(n-d\) columns.

Even a correction spread among all rows must have rational rank at
least \((n-d)/2\). Put \(T=Z-A\) and \(G=ZZ^T-AA^T=TA^T+ZT^T\).
Then \(BB^T-G=hI-ZZ^T\equiv dI\pmod K\). Its rank is \(n\) by the
same argument, whereas \(\operatorname{rank}(BB^T-G)\le d+2\operatorname{rank}T\).
These constraints apply before any ordinary exactness test, as soon as
the corrected crop reaches the row-modular locus.
