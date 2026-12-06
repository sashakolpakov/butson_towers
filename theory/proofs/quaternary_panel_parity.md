# A single parity test for two joined fourth-root panels

Let the left panel \(A\) have \(N=2t+2\) rows and \(t\) columns, with \(t\ge2\) even. Its entries are fourth roots and \(A^*A=NI_t\). Omit a set \(D\) of \(t\) rows on the right, and let \(G\) denote the other \(w=t+2\) rows. Suppose a fourth-root block \(B\) of size \(w\times w\) makes the retained rows \([A_G\mid B]\) mutually perpendicular. Write \(\pi=1+i\) and assume
\[
                 v_\pi(\det A_D)=t.
\]
This valuation holds for a saturated pair of banks at the four-bank transfer. The argument below uses only the valuation and the stated Grams. Column orthogonality determines the missing right block as \(Z=-(A_D^*)^{-1}A_G^*B\). The completed complex square has Gram \(NI\). [Panel recovery](gluing_quaternary_panels.md#leaving-two-of-the-four-groups-blank) · [Saturated pair spectrum](quaternary_donor_banks_on_one_panel.md)

Every entry of \(Z\) belongs to the local ring \(\mathbb Z[i]_{(\pi)}\). One bit decides whether all these entries are units there. When that bit fails, the entries divisible by \(\pi\) occupy exactly one rectangle, whose row and column supports can be read from the two given square blocks. At odd primes one must still check integrality. Once all entries are integral at every Gaussian prime and are units at \(\pi\), each has squared modulus at least one. The fixed row norms \(w\) then make every entry a fourth root.

## Computing the bit

Multiply each row of \(A\) by the conjugate of its first entry and carry that phase into the same right row. Phase the left columns to make a chosen row of \(D\) all ones. Number that row and the first left column zero. For a fourth root, its *imaginary mask bit* is one at \(i,-i\) and zero at \(1,-1\). Let \(S\) be the mask matrix of all of \(A\), and let \(V\) be the mask matrix of \(B\) in this gauge.

Delete the first row and column of \(S_D\). Its right nullspace over \(\mathbb F_2\) has a unique nonzero vector \(\ell\) of length \(t-1\). For retained row \(g\) compute \(q_g=\sum_{j>0} S_{gj}\ell_j\) modulo two. Set
\[
       e=(|\ell|\bmod 2)\mathbf1_w+V^{\mathsf T}q,
\]
where \(|\ell|\) counts its ones. A one in \(e_k\) means that the forced right column \(k\) contains an entry divisible by \(\pi\).

To see this, put \(F=A_D^*\) and \(M_{jr}=(F_{jr}-1)/\pi\) for \(j,r>0\). Subtracting the first row of \(F\) from the others gives \(\det F=\pi^{t-1}\det M\), so \(v_\pi(\det M)=1\). The Smith factors at \(\pi\) are units except for a single factor of valuation one. The reduction of \(M\) is precisely the transpose of the mask interior above. In particular \(\ell\) spans its left nullspace.

Fix a right column \(b\) on \(G\), and put \(y=-A_G^*b\). Its missing entries solve \(Fz=y\). Write \(z=\mathbf1+\pi u\). The vector \(h=(y-F\mathbf1)/\pi\) is integral since \(N\) is even and all fourth roots reduce to one. Eliminating the first equation of \(Fu=h\) leaves \(Mu'=g\), where \(u'\) omits the pivot row and
\[
 g_j=\frac{h_j-h_0}{\pi}
    =\frac{N}{\pi^2}-\sum_{r\in G}
        \frac{\overline{A_{rj}}-1}{\pi}\frac{b_r-1}{\pi},\qquad j>0.
\]
Here \(\sum_r A_{rj}=0\) by perpendicularity to the first column. Each \(g_j\) is integral. The Smith factors imply that \(\pi u'\), hence also \(\pi u_0=\pi h_0-\sum_{r>0}\pi u_r\), is integral locally. The vector \(u'\) itself is integral locally exactly when \(\ell^{\mathsf T}g=0\) in the residue field. Since \(N/\pi^2\equiv1\pmod\pi\) and \((a-1)/\pi\) reduces to the imaginary mask of a fourth root \(a\), this last residue is \(e_k\).

Let \(\eta\) be the nonzero right null vector of \(M\bmod\pi\). For \(e_k=0\), the reduction of \(\pi u'\) vanishes. For \(e_k=1\), it is nonzero and \(M(\pi u')=\pi g\) forces it to equal \(\eta\). Thus the whole missing column reduces to \(\mathbf1+e_k\hat\eta\), where \(\hat\eta=(|\eta|\bmod2,\eta)\) includes the pivot position.

## Why one right column suffices

Let \(E=\{x\in\mathbb F_2^w:x\cdot\mathbf1=0\}\). There is a unique nonzero \(\nu\) perpendicular to both \(\mathbf1\) and \(V^{\mathsf T}E\). We show \(e\in\{0,\nu\}\). Computing \(e_k\) at any one position in the support of \(\nu\) then suffices, and the full reduction is \(Z\equiv J+\hat\eta e^{\mathsf T}\pmod\pi\).

We use the binary Gram identity for a perpendicular fourth-root frame of width \(N\equiv2\pmod4\). After one row is made all ones by column phases, let \(L\) contain the masks of the other rows. Then \(LL^{\mathsf T}=I+J\) over \(\mathbb F_2\), and every row of \(L\) has even weight. Indeed, for two distinct nonfirst rows \(a,b\), the sum of \((a_j-1)(\overline b_j-1)\) over all positions is \(N\). For the same row it is \(2N\). Division by \(2=\pi\overline\pi\) followed by reduction gives the asserted dot products, and the diagonal gives even weight. Apply this first to the columns of \(A\), whose reference column is already all ones. Write \(S_+\) for \(S\) with its first column removed. Then \(S_+^{\mathsf T}S_+=I+J\); the vector \(S_+\ell\) is zero on \(D\), equals \(q\) on \(G\) and has even weight. It follows that
\[
                  S_G^{\mathsf T}q=(0,\ell+|\ell|\mathbf1).
\]

Apply the same identity to the joined retained rows using any one retained row as reference. For \(x,y\in E\), subtracting the reference mask from every row preserves each of the two linear combinations. The Gram identity gives
\[
 (S_G^{\mathsf T}x)\cdot(S_G^{\mathsf T}y)
 +(V^{\mathsf T}x)\cdot(V^{\mathsf T}y)=x\cdot y.
\]
Indeed, in the \(I+J\) Gram on the nonreference rows, the \(J\) term restores the product of the omitted reference coefficients. Evenness of each difference mask gives \(|S_G^{\mathsf T}x|=|V^{\mathsf T}x|\pmod2\). Take \(x=q\) and use the preceding display for \(S_G^{\mathsf T}q\). The two copies of \(q\cdot y\) cancel, so \(e\cdot V^{\mathsf T}y=0\) for every \(y\in E\). Also \(e\cdot\mathbf1=0\) since \(w\) is even and \(|S_G^{\mathsf T}q|\) is even.

It remains to compute one dimension. The Gram equations give
\[
 |\det B|^2=\det(NI_w-A_GA_G^*)
           =N^{w-t}\det(NI_t-A_G^*A_G)=N^2|\det A_D|^2.
\]
Since \(v_2(N)=1\), this gives \(v_\pi(\det B)=t+2=w\). Dephasing one row and column of \(B\) and subtracting the first row shows, by the same determinant argument used for \(M\), that its binary mask interior has rank \(w-2\). The rows of this mask are the differences of the rows of \(V\), taken modulo the constant vector: representing each class by its unique first-coordinate-zero word gives exactly the doubly dephased masks. Thus \(V^{\mathsf T}E+\langle\mathbf1\rangle\) has dimension \(w-1\), as claimed.

## Changing phases on the retained components

Join two retained row indices by an edge when their left inner product is nonzero. Right-row rephasings preserve the joined Gram exactly when they are constant on each component. Rotating the right rows in a component \(C\) by an odd power of \(i\) changes \(e\) by \((\sum_{g\in C}q_g)\mathbf1\). Neither \(\nu\) nor \(q\) changes: the differences of the rows of \(V\) change only by constants. If \(\nu\ne\mathbf1\), every component coefficient vanishes, since the old and new residuals both lie in \(\langle\nu\rangle\). If \(\nu=\mathbf1\), any component of odd coefficient can toggle the test. The coefficients sum to zero, so a common phase on all retained rows always preserves the bit.

At \(t=2\), take the following fourth-root exponents, writing one digit per entry:

| Omitted left rows | Retained left rows | Retained right rows |
| --- | --- | --- |
| `00`, `02` | `03`, `01`, `02`, `00` | `3333`, `1320`, `3110`, `2201` |

The left Gram is \(6I_2\), and the four joined retained rows have Gram \(6I_4\). Split the retained rows into the first and last pairs to obtain two perpendicular banks; the two omitted rows give two singleton banks. Here \(\ell=1\), \(q=(1,1,0,0)\), and \(e=\nu=(1,1,0,0)\). Both entries in each of the first two missing columns are divisible by \(1+i\). The retained phase graph is connected, so every allowed rotation preserves the obstruction. The tests also give an order-ten join with components of sizes one and five. Both component coefficients are odd. Rotating either component by a quarter turn changes all six column residues, and rotating the other restores them. [Exact calculations](../tests/test_quaternary_panel_parity.py)

The implementation computes the valuation without factoring a determinant. After checking that the interior mask has corank one, lift \(\ell,\eta\) using binary digits. Extend them to integral row and column changes of basis invertible modulo \(\pi\), putting them last. In this basis the leading block of \(M\) is invertible and both off-diagonal border blocks vanish modulo \(\pi\). The Schur complement agrees with \(\ell^{\mathsf T}M\eta\) modulo \(\pi^2\). Hence \(v_\pi(\det M)=1\) exactly when \(\ell^{\mathsf T}M\eta/\pi\) reduces to one. Over the rectangle picked out by these two binary vectors, this scalar is the sum of \((\overline{a}-1)/(2i)\). For exponents \(0,1,2,3\) the sum of the real and imaginary parts of the respective summand is \(0,0,1,1\). The full scalar is Gaussian integral, so its residue is the parity of the number of exponents \(2,3\) in that rectangle. [Implementation](../code/quaternary_panel_parity.py)
