# Restoring the small singular values in the cubic construction

At every sufficiently large multiple \(n\) of four there is an invertible
sign matrix \(Z\) of order \(n\) with the following three properties.
All but \(O(n^{2/3}\sqrt{\log n})\) singular values are exactly \(\sqrt n\).
All but \(O(n^{21/32})\) lie within relative error \(O((\log n)^{-1/2})\)
of \(\sqrt n\). The upper bound \((1+O((\log n)^{-1/2}))\sqrt n\)
holds for every singular value. The same matrix satisfies
\[
               \|ZZ^{\mathsf T}-nI\|_F^2=O(n^{8/3}/\log n).
\]
The earlier cubic construction gives the sharper count \(O(n^{2/3})\)
if one asks only about exact singular values. Here we change the signs
in its unassigned blocks and choose the border to supply the directions
on which those blocks have small norm. [Earlier construction](exact_bulk_cubic_balance.md)

## The square before its border is attached

Put \(x=n^{1/3}\) and take dyadic \(v\asymp\log n\). The one-sided
width estimate gives \(m=(p+1)(r+1)\asymp x\sqrt v\) for distinct
primes \(p,r\equiv3\bmod4\), dyadic \(K\asymp x\), and a symmetric
Hadamard order \(t\asymp x/\sqrt v\). Write \(T=t-1,\ g=mK\),
\(a=(m-1)K+u\), and \(n=ta+4b\). We use the following conclusions
of that estimate:
\[
 \begin{gathered}
     d=tg-n,\quad d_0=g/v,\quad
     0\le s=d-d_0=O(n^{21/32}),\quad vt/m=1+O(n^{-1/96}),\\
     u/K=O(n^{-1/96}),\qquad b/K=O(v^{-1/2}).
 \end{gathered}
\]
In particular \(v\mid K\), \(d_0\asymp x^2/\sqrt v\), and the
required border at order \(n\) has width \(\ell=n-Tg=g-d\).
The exponent \(21/32\) here is \(2/3-1/96\).
[Width estimate and its proof](reciprocal_paley_product_tuning.md#a-one-sided-shrinking-window)

Let \(P,Q\) be the disjoint dyadic coefficients of order \(K\) and
weights \(u,b\) in the cubic construction. Use its skew conference
matrix \(C_m\), its Hadamard matrix \(H_K\), and the normalized
symmetric Hadamard core \(A\) of order \(T\). Put
\[
   U=C_m\otimes H_K+I_m\otimes P,\qquad V=I_m\otimes Q .
\]
On positions left empty by \(P,Q\), take the signs of
\(E_K=H_{K/v}^{\rm Walsh}\otimes J_v\), and put zeros on the other
positions. Denote this partial matrix by \(D\). The following square
of order \(Tg\) has only sign entries:
\[
    U\otimes A+V\otimes(J_T-2I_T)+(I_m\otimes D)\otimes J_T .
\]
The vectors of sum zero separately on each \(T\)-site fibre give
\((T-1)g\) exact singular values \(\sqrt n\) on both axes. Indeed
the last term vanishes there, \(A^2=tI\) on each such subspace,
and the two Gram matrices of \(\lambda U-2V\) equal
\((ta+4b)I\) for \(\lambda=\pm\sqrt t\). All three inner factors
preserve the constants. On normalized fibre constants the action is
\[
 L=-C_m\otimes H_K+I_m\otimes[-P+(T-2)Q+TD].
\]

## The directions supplied by the chosen signs

Compare \(L\) with \(L_*=T I_m\otimes E_K\). On the range \(\mathcal U\)
of \(I_m\otimes E_K\) all singular values of \(L_*\) equal
\(T\sqrt{vK}\). This space consists of the vectors constant on the
successive groups of \(v\) labels and has dimension \(d_0\).
On its orthogonal complement \(L_*\) vanishes.

We record why cutting out the occupied positions of \(P,Q\) costs
little in operator norm. Apart from the identity term, each occupied
dyadic level in the masks has the form
\[
 J_2^{\otimes(i-1)}\otimes
 \begin{pmatrix}0&1\\1&0\end{pmatrix}
 \otimes I_2^{\otimes(k-i)}\otimes M_i,\qquad K=16\,2^k ,
\]
where \(M_i\) is an unsigned matrix of side 16. At level \(i\)
the prefix weight is \(2^{i-1}\le\max(u,b)\), because a nonzero
inner mask has weight at least one. In its entrywise product with
\(E_K\), a free binary coordinate has norm \(\sqrt2\) from a Walsh
factor or \(2\) from an all-ones factor. The first \(\log_2(K/v)\)
coordinates are Walsh factors. Each specified binary coordinate
contributes norm one, and the last four coordinates contribute at most
16. Thus, writing \(\rho=2^{i-1}\), the norm of the masked level is
at most \(16\sqrt{\rho}\) for \(\rho\le K/v\) and at most
\(16\rho\sqrt{v/K}\) above that cutoff. Summing the two geometric
series, including the bounded identity term, and writing \(w=1+u+b\), gives
\[
  \|D-E_K\|_{\rm op}\ll\sqrt w+w\sqrt{v/K}.
\]
The masks of the coefficients and their binary factor order are given
in the [dyadic construction](dyadic_two_weight_seed.md#allocating-the-digits).
It follows from \(\|C_m\otimes H_K\|=\sqrt{(m-1)K}\) that
\[
 \|L-L_*\|_{\rm op}
 \ll \sqrt g+\sqrt u+T\sqrt b+T(\sqrt w+w\sqrt{v/K})
 \ll \sqrt n\,v^{-1/2}.
\]
For the Frobenius norm, the missing entries in \(E_K\) number
\(K(u+b)\). The disjoint supports therefore give
\(\|L-L_*\|_F^2\ll g^2+gT^2(1+u+b)\), by bounding the three
terms in the preceding expression for \(L\).

## Choosing the border

Take a Hadamard matrix of order \(m\) by tensoring the Paley matrices
at \(p+1\) and \(r+1\). From its tensor product with the Walsh
matrices of orders \(K/v\) and \(v\), keep all columns whose final
factor is a nonconstant Walsh column. The resulting sign rectangle
\(B\) has \(g\) rows and \(\ell_0=g-d_0\) columns with
\[
  B^{\mathsf T}B=gI_{\ell_0},\qquad BB^{\mathsf T}=gP_{\mathcal U^\perp}.
\]
Use these words at the right-hand border, constant down each fibre,
and their transposes at the bottom. For the square sign corner \(F\)
take any \(\ell_0\)-square crop of the next Walsh order, so
\(\|F\|_{\rm op}\le\sqrt{2\ell_0}\). Call the resulting sign square
\(Y\). It has order \(Tg+\ell_0=n+s\). The exact fibre contrasts
survive and the action on the remaining coordinates is
\[
 \begin{pmatrix}L&\sqrt T B\\ \sqrt T B^{\mathsf T}&F\end{pmatrix}.
\]
Replacing \(L,F\) here by \(L_*,0\) gives singular value
\(T\sqrt{vK}\) on the \(d_0\) directions of \(\mathcal U\). Every one
of the other \(2\ell_0\) singular values equals \(\sqrt{Tg}\), by
the two identities for \(B\). Now \(Tg=n-\ell\), and
\[
     T^2vK/n=(1-1/t)^2(vt/m)(tg/n)=1+O(n^{-1/96}).
\]
The operator estimates above show that every singular value of \(Y\)
differs from \(\sqrt n\) by \(O(\sqrt n\,v^{-1/2})\).

The comparison also bounds the Gram error. The ideal block contributes
at most \(O(n^2 d_0 n^{-2/96}+g\ell^2)\) to its square. The actual
and ideal operators have norm \(O(\sqrt n)\), so the squared Frobenius
cost of their Gram difference is at most
\(O(n[g^2+gT^2(1+u+b)])\). These terms together are
\(O(n^{8/3}/v)\): in particular \(gT\asymp n\) and
\(t(1+u+b)=O(x^2/v)\). The contrast space contributes zero.

Finally keep any \(n\) rows of \(Y\). They are independent because the
least singular value of \(Y\) is positive. Choose \(n\) columns giving
a nonsingular minor \(Z\). The retained rectangular Gram has all its
eigenvalues within relative \(O(v^{-1/2})\) of \(n\). Removing the last
\(s\) columns subtracts a positive semidefinite matrix of rank at most
\(s\). Interlacing gives the claimed count outside the relative error
interval and the upper bound for every singular value. The full
Gram defect of \(Y\) has rank at most \(g+\ell_0\); restriction and
column deletion therefore leave defect rank at most \(g+\ell_0+s\).
The deleted panel has operator norm \(O(\sqrt n)\) and Frobenius norm
\(\sqrt{ns}\), so its Gram has squared Frobenius norm \(O(n^2s)\),
also \(O(n^{8/3}/v)\). This proves the claims at order \(n\).

An outstanding condition is exact orthogonality on the remaining
directions. At this choice of widths \(s>0\) for large \(n\).
The mean of the smallest \(s\) squared singular values of any final
crop is at most \(\|Y\|_{\rm op}^2-n=O(nv^{-1/2})\), so cropping
alone cannot give a Hadamard endpoint. [Trace bound for a final crop](repairing_deleted_layers.md#how-much-gram-error-remains) ·
[Exact checks of the fibre and border actions](../tests/test_cubic_balance_border.py)
