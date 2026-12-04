# An orthogonal rational square with a near-full sign submatrix

For every sufficiently large multiple \(n\) of four there is a rational
matrix \(Y\) with \(Y^{\mathsf T}Y=nI_n\) whose leading \(s\times s\)
submatrix \(A\) has entries in \(\{-1,1\}\), where
\[
                         n-s\le n^{6/7+o(1)} .
\]
One can also prescribe a retained group of \(t-1\asymp n^{1/7}\) rows
and a retained group of \(t-1\) columns to consist entirely of signs.
In particular, all but at most \(n^{13/7+o(1)}\) entries of \(Y\) are
signs. The entries in the remaining rows and columns are rational.
Obtaining signs there as well would give a Hadamard matrix. For this
choice of core, an integer Gram argument completes at least
\(c n^{4/7}/\sqrt{\log n}\) whole rows and as many whole columns
with signs. Changing the inner matrices and the signs at vacant
positions gives at least \(\delta n\) on each axis for a fixed
\(\delta>0\), at the same bound on the size of the core.
[Integer Gram argument](sign_gram_star_correction.md) ·
[Linear bound](sign_core_linear_completion.md)

The construction gives a probability law on ordinary sign cores. With
probability \(1-o(1)\), both \(nI_s-A^{\mathsf T}A\) and
\(nI_s-AA^{\mathsf T}\) are positive semidefinite of rank at most
\(n-s-3\). The extra three dimensions allow us to complete \(A\) over
\(\mathbb Q\).

## Choosing the three weights

Let \(t,g\) be powers of two with \(t\asymp n^{1/7}\) and
\(g\asymp n^{4/7}\). Let \(K\) be the least power of two at least
\(n^{2/7}\exp(\log n/\sqrt{\log\log n})\). Thus \(K=o(g)\).
Take a symmetric Hadamard order \(h\le h_*=n/[t(g-K)]\) with
\[
              h_*-h\le \exp(O(\log n/\log\log n)).
\]
Such an order exists because throughout a fixed-ratio interval around
\(h_*\), every multiple of one power of two of this size is a symmetric
Hadamard order. In particular \(h\asymp n^{2/7}\).
[Symmetric Hadamard orders, final progression argument](symmetric_hadamard_orders.md)

Set
\[
 a=2\left\lfloor\frac{n}{2th}\right\rfloor,\qquad
 w=\frac{n-ath}{4},\qquad b=\lfloor w/h\rfloor,\qquad c=w-bh .
\]
These are integers. We have \(0\le b<t/2,\ 0\le c<h\) and
\[
                          n=tah+4bh+4c.                        \tag{1}
\]
The integer \(u=a-(g-K)\) is even and nonnegative because
\(g-K\) is even and \(h\le h_*\). Also
\[
        u\le (g-K)(h_*-h)/h
          \le n^{2/7}\exp(O(\log n/\log\log n))=o(K).
\]
Both \(b\) and \(c\) are \(o(K)\). The dyadic three-weight construction
therefore gives disjoint ternary matrices \(U,V,W\) of order \(g\) and
weights \(a,b,c\). More precisely, start with weights \(u,b,c\) at
order \(K\) and enlarge the even weight by \(g-K\). For each pair of
distinct coefficients \(P,Q\),
\(PQ^{\mathsf T}+QP^{\mathsf T}=0\), and \(PP^{\mathsf T}\) is its
weight times \(I\).
[Dyadic orthogonal design, three weights with one even](dyadic_two_weight_seed.md)

Write \(G=gh,\ N=tG,\ d=N-n\). Equation (1) gives
\[
       d=th(K-u)-4(bh+c)\sim thK=n^{5/7+o(1)},\qquad
       G\asymp n^{6/7}.                                       \tag{2}
\]
Here \(0\le4(bh+c)<2th\), so \(d\) is positive for all sufficiently
large \(n\).

## A sign matrix on groups of \(t-1\) coordinates

Choose a symmetric Hadamard matrix \(H_h\). Put
\[
          P=U\otimes H_h,\qquad Q=V\otimes H_h,\qquad
          R=W\otimes I_h .
\]
These matrices on \(G\) labels are disjoint, have respective weights
\(ah,bh,c\), and have the same pairwise mixed Gram identities.
For \(P,Q\) the common factor contributes \(hI\). For either of them
paired with \(R\), symmetry of \(H_h\) gives the same second factor in
both cross terms.

Delete the all-ones first row and column of the normalized symmetric
Walsh matrix of order \(t\), and call the result \(C\). It has row
and column sums \(-1\) and \(CC^{\mathsf T}=tI-J\), where \(J\)
denotes the all-ones matrix of order \(t-1\). For each position outside
the three supports draw an independent uniform sign. Let \(Z\) contain
these signs and be zero on the three supports. Our sign matrix is
\[
        X=P\otimes C+(Q+R)\otimes(J-2I)+Z\otimes J .
\]
Each inner block belongs to exactly one of the four terms.

Both \(X\) and its transpose preserve the subspace of vectors constant
within each group and its orthogonal complement. In the complement,
\(J\) vanishes, \(C\) is symmetric and \(C^2=tI\). Hence the
restriction \(X_0\) satisfies
\[
                    X_0X_0^{\mathsf T}=nI,\qquad
                    X_0^{\mathsf T}X_0=nI .
\]
Indeed the square terms sum to (1), and symmetry of \(C\) and the
pairwise mixed Gram identities cancel every cross term. The second
equality follows from the first since the restriction is square.

Using the normalized constant vector in each group, the other
restriction is the \(G\times G\) matrix
\[
                     B=-P+(t-3)(Q+R)+(t-1)Z .
\]
Every row and column of \(Z\) has at most \((g-a)h\le Kh\) nonzeros
because \(P\) already occupies \(ah\) positions. The independent
signed matrix units defining \(Z\) have norm one, and both variance
matrices are diagonal with entries at most \(Kh\). Rectangular matrix
Bernstein gives, for every \(v>0\),
\[
 \Pr(\|Z\|\ge v)\le 2G\exp\left(-\frac{v^2}{2(Kh+v/3)}\right).
\]
Taking \(v=4\sqrt{Kh\log n}\) makes the probability \(o(1)\).
[Tropp, Theorem 1.6](https://doi.org/10.1007/s10208-011-9099-z)

On the event \(\|Z\|<4\sqrt{Kh\log n}\), which has probability \(1-o(1)\),
\[
       \|B\|\le \sqrt{ah}+t(\sqrt{bh}+\sqrt c)
                     +4t\sqrt{Kh\log n}
              \le n^{3/7+o(1)}=o(\sqrt n).
\]
In particular \(X\) has operator norm \(\sqrt n\). Its constant
subspace is the only part with a nonzero Gram deficit.

## Removing groups and counting dimensions

Delete the same \(e=\lceil(d+3)/2\rceil\) whole groups from the rows
and columns of \(X\). By (2), \(e=o(G)\). The resulting ordinary
sign square \(A\) has side \(s=(t-1)(G-e)\), so
\[
                 n-s=G-d+(t-1)e\le n^{6/7+o(1)} .
\]
Whole-group deletion preserves the decomposition. The remaining
constant subspace has dimension \(G-e\), and its compressed operator
is a contraction at scale \(\sqrt n\). In the orthogonal complement,
take the retained columns of \(X_0\) in orthonormal group coordinates.
They have Gram \(nI\). Deleting the \(e(t-2)\) complementary row
coordinates subtracts a positive semidefinite Gram of rank at most
\(e(t-2)\). The row statement follows by applying the same argument to
\(X_0^{\mathsf T}\). Thus both deficits of \(A\) are positive
semidefinite, and each has rank at most
\[
               (G-e)+e(t-2)=n-s-(2e-d)\le n-s-3 .
\]

## Completing the square over the rationals

A rational positive semidefinite Gram matrix of rank \(k\) factors as
\(D^{\mathsf T}D\) with \(D\) rational and at most \(k+3\) rows.
For \(k=0\) use the zero matrix. Otherwise diagonalize the form by
rational congruence and let \(d_1,\dots,d_k>0\) be the nonzero
diagonal entries. Realize these as squared lengths of mutually
orthogonal rational vectors in the usual space \(\mathbb Q^{k+3}\).
At step \(i\) the remaining positive definite rational form \(q\)
has dimension at least four. The indefinite form \(q(x)-d_i y^2\)
has dimension at least five, so Meyer's theorem gives a nonzero
rational zero. Positivity forces \(y\ne0\). Take \(x/y\) and pass to
its rational orthogonal complement. Reversing the initial congruence
gives the desired factorization.
[Serre, *A Course in Arithmetic*, IV §3.2, Corollary 2 to Theorem 8](https://doi.org/10.1007/978-1-4684-9884-4)

Apply this to \(nI_s-A^{\mathsf T}A\), padding \(D\) with zero rows
to height \(n-s\). The columns of \(\binom{A}{D}\) are now rational
and have Gram \(nI_s\). For a rational reference frame of \(n\)
columns, take left multiplication by an integral quaternion of norm
\(n\), supplied by the four-square theorem, and put \(n/4\) copies of
its four-dimensional matrix on the diagonal. Its columns have Gram
\(nI_n\).

Match its first \(s\) columns one at a time to those of
\(\binom{A}{D}\). When the current column \(x\) differs from its
target \(y\), reflection in \((x-y)^\perp\) maps \(x\) to \(y\)
because their lengths agree. This reflection is rational and fixes
every previously matched column because each is perpendicular to
both \(x\) and \(y\). The resulting rational square \(Y\) has the
claimed Gram and retains \(A\) entry for entry.

## Extending one group of sign rows and columns

Before deletion, the column deficit \(nI-X^{\mathsf T}X\) vanishes on
vectors of sum zero within each group. In physical coordinates it
therefore has the form \(L\otimes J\). Every column of \(X\) contains
\((t-1)G\) signs, so \(L_{jj}=n-(t-1)G=G-d\) for every group \(j\).
The same calculation applies to the row deficit.

Fix any retained column group. The Gram needed from its last \(n-s\)
rows has an explicit sign factor. Take the \(e(t-1)\) deleted rows
of \(X\) on those columns and append \(G-d\) all-ones rows. The first
part restores the deleted contribution to the Gram, and the second
supplies the block \((G-d)J\). Their heights sum to \(n-s\).
Thus the rational tails of these columns in \(Y\) and the proposed
sign tails have the same Gram. The reflection argument above maps
one family to the other inside the last \(n-s\) coordinates. It also
works for dependent columns, since equality of Grams gives identical
inner products with every already matched column.

Now choose any retained row group and apply the transposed argument
inside the last \(n-s\) columns. This preserves the specified column
group and the whole sign core. In particular, row and column sign
changes can put the first row and column entirely in the \(+1\) form.
