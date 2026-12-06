# Orthogonal row and column pairs at every large admissible order

For every sufficiently large \(n\) divisible by four, there is a
nonsingular \(n\times n\) sign matrix \(X\) such that
\[
 \operatorname{rank}(XX^{\mathsf T}-nI)
   =\operatorname{rank}(X^{\mathsf T}X-nI)=O(n^{2/3}),\qquad
 p_r,p_c=O(n^{-1/3}).
\]
Here \(p_r,p_c\) are the probabilities that two uniformly chosen
distinct rows or columns, respectively, have nonzero inner product.
At least \(n-O(n^{2/3})\) singular values of this same matrix equal
\(\sqrt n\) exactly. We use a skew conference matrix to make Gram
entries between different groups vanish on the original square.
A border adjusts the order and preserves those zeros.
[Earlier construction with an exact singular value and sparse Gram errors](exact_bulk_sparse_pairs.md)

## Choosing the order and building the blocks

Use the [two-prime width lemma](reciprocal_paley_product_tuning.md).
It supplies primes \(p,r\equiv3\bmod4\), \(m=(p+1)(r+1)\), a dyadic
order \(K\), and a symmetric Hadamard order \(t\equiv0\bmod4\), with
\(m,K,t\asymp n^{1/3}\) and \(m\ge64t\).
Set \(g=mK,\ T=t-1,\ d=tg-n,\ \ell=g-d\). The lemma gives integers
\(0\le u,b\le K/32\) such that
\[
 a=(m-1)K+u,\qquad n=ta+4b=Tg+\ell,\qquad
 0<d\asymp n^{2/3},\qquad (63/64)g\le\ell<g,\qquad 4\mid\ell .
\]

For \(s=p,r\), take the Paley skew conference matrix \(D_s\) on
\(\{\infty\}\cup\mathbb F_s\), with \(D_{\infty,x}=1\),
\(D_{x,\infty}=-1\), zero diagonal and \(D_{xy}=\chi(y-x)\) on
finite labels, where \(\chi\) is the quadratic character. It satisfies
\(D_sD_s^{\mathsf T}=sI\).
[Paley, *On Orthogonal Matrices*](https://doi.org/10.1002/sapm1933121311)

For \(s=r\) let \(R\) send \(e_\infty\) to \(-e_\infty\) and
\(e_x\) to \(e_{-x}\). Then \(R^2=I\) and \(RD_rR=-D_r\), since
\(\chi(-1)=-1\) and the sign at infinity reverses the border.
It follows that \(H=(I+D_r)R\) is a symmetric Hadamard matrix
and \(HD_r=-D_rH\). Set
\[
                      C_m=D_p\otimes H+I_{p+1}\otimes D_r.
\]
The two terms occupy the off-diagonal and diagonal blocks.
Their sum is skew, vanishes only on the diagonal and has signs
elsewhere. The mixed Gram is zero because \(HD_r+D_rH=0\).
Its weight is \(p(r+1)+r=m-1\).

At order \(K\) take the two coefficients \(P,Q\) of weights \(u,b\),
their symmetric Hadamard matrix \(H_K\), and the ternary matrix \(Z\)
signing their complementary support. Each of \(P,Q,Z\) is amicable
with \(H_K\) on both axes. Set
\[
 U=C_m\otimes H_K+I_m\otimes P,\qquad
 V=I_m\otimes Q,\qquad W=I_m\otimes Z .
\]
The supports of \(U,V,W\) partition the \(g\)-square. For any
real \(s,v\) the two Grams of \(sU+vV\) equal
\((as^2+bv^2)I_g\). Indeed, each diagonal block contains the
design \(sP+vQ\). Its mixed Gram with \(sC_m\otimes H_K\) vanishes
by amicability and \(C_m^{\mathsf T}=-C_m\).
[Two-weight design and its complementary signing](dyadic_two_weight_seed.md#signing-the-unused-positions-in-the-two-weight-design)

Normalize a symmetric Hadamard matrix of order \(t\) to have first row
and column all \(+1\). An overall sign first makes its leading entry
positive, and simultaneous row and column sign changes finish the
normalization. Its core \(A\), of order \(T\), is symmetric, has
constant row sum \(-1\), and satisfies \(A^2=tI_T-J_T\), where
\(J_T\) has every entry one. Form the sign square of order \(Tg\)
\[
             Y=U\otimes A+V\otimes(J_T-2I_T)+W\otimes J_T .
\]
The \(g\) groups of \(T\) labels will be called fibers. An outer
label selects a conference index \(i\le m\) and a dyadic index \(k\le K\).

## The two Gram matrices

On the subspace perpendicular to the constant vector in a fiber,
\(A\) has an orthonormal eigenbasis with eigenvalues
\(\lambda=\pm\sqrt t\). On each such coordinate the action of \(Y\)
is \(\lambda U-2V\), whose two Grams equal \(nI_g\) by \(ta+4b=n\).
On the unit constant vectors of the fibers its action is
\[
 L=I_m\otimes L_0-C_m\otimes H_K,\qquad
 L_0=-P+(T-2)Q+TZ .
\]
Amicability of \(L_0\) with \(H_K\) cancels the cross terms, giving
\[
 \begin{split}
 LL^{\mathsf T}&=I_m\otimes\big((m-1)KI_K+L_0L_0^{\mathsf T}\big),\\
 L^{\mathsf T}L&=I_m\otimes\big((m-1)KI_K+L_0^{\mathsf T}L_0\big).
 \end{split}
\]
In particular \(L\) is invertible.

Choose \(m\) mutually orthogonal sign rows of length \(\ell\).
Such a choice exists since \(4\mid\ell\), \(m=o(\ell)\), and every
sufficiently large multiple of four admits at least
\(\lfloor\ell/3\rfloor\) orthogonal sign rows of length \(\ell\).
[Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

Let \(B\) be the \(g\times\ell\) sign matrix assigning the \(i\)-th
word to each of the \(K\) outer labels with conference index \(i\).
To the right of \(Y\) append the rows of \(B\), each repeated \(T\)
times. Use the transpose of this rectangle below \(Y\) and an
\(\ell\times\ell\) sign corner \(F\). The result \(X\) has order \(n\).
On the \((T-1)g\) directions perpendicular to the fiber constants the
two Grams are still exactly \(nI\). The remaining action is
\[
             \begin{pmatrix}L&\sqrt T B\\ \sqrt T B^{\mathsf T}&F\end{pmatrix},
\]
of order \(g+\ell=O(n^{2/3})\), proving the multiplicity bound.
Fix any off-diagonal signs in \(F\). The determinant of this
compressed square is multiaffine in its diagonal signs. The
coefficient of their product is \(\det L\ne0\). The monomials are
orthogonal functions on the sign cube, so some choice of diagonal
signs gives a nonzero determinant. All the other directions
already have positive singular value.

The native row and column Grams on the constants both gain
\(TBB^{\mathsf T}\). Orthogonality of
the assigned words gives \(BB^{\mathsf T}=\ell I_m\otimes J_K\).
After subtracting \(nI\), the Gram vanishes on every fiber direction
perpendicular to the constants. Thus any native physical entry of
the defect equals \(1/T\) times the corresponding entry on the
constants. All native pairs with different conference indices
are orthogonal. There are at most \(m(KT)(KT-1)\) ordered distinct
native pairs with the same index. Pairs meeting an added label
have probability at most \(2\ell/n\). On each axis this gives
\[
       p\le \frac{m(KT)(KT-1)}{n(n-1)}+\frac{2\ell}{n}
           =O(1/m+1/t)=O(n^{-1/3}).
\]

The exponent is attained for this choice of words. Between native
labels with the same conference index and distinct dyadic indices
\(k,k'\), the row inner product is
\(\ell+(L_0L_0^{\mathsf T})_{kk'}/T\). The column formula uses
\(L_0^{\mathsf T}L_0\). Every entry of \(L_0\) has absolute value
at most \(T\), so both inner products are at least
\(\ell-KT>0\). The last inequality follows from \(\ell\ge63mK/64\)
and \(m\ge64t\). Hence at least \(mK(K-1)T^2\) ordered native
pairs fail on each axis, giving \(p_r,p_c=\Theta(n^{-1/3})\).

## Can a different border complete the native square?

Keep \(Y\) fixed and allow any real border of width \(\ell\).
Set
\[
 \beta=n-(m-1)K,\qquad
 S_r=\frac{\beta I_K-L_0L_0^{\mathsf T}}{T},\qquad
 S_c=\frac{\beta I_K-L_0^{\mathsf T}L_0}{T}.
\]
In an exact scaled-orthogonal completion the added columns must be
constant on each fiber, since they must contribute zero squared norm
on every fiber contrast direction. The added rows obey the same
rule. If \(B'\) lists the added columns on the outer labels and
\(E'\) lists the added rows, the native Gram equations require
\[
 B'(B')^{\mathsf T}=I_m\otimes S_r,\qquad
 (E')^{\mathsf T}E'=I_m\otimes S_c .
\]
The eigenvalues of \(S_r,S_c\) agree. Both must be positive semidefinite
and their common rank must be at most \(\lfloor\ell/m\rfloor\).

In general these spectral conditions suffice for a real border.
In orthonormal singular-vector coordinates of \(L\), retain each
singular direction already at \(\sqrt n\). For each singular value
\(s<\sqrt n\), use one added coordinate and the real block
\[
         \begin{pmatrix}s&\sqrt{n-s^2}\\
                         \sqrt{n-s^2}&-s\end{pmatrix}.
\]
There are \(m\operatorname{rank}S_r\le\ell\) such directions.
Give each unused added coordinate the scalar \(\sqrt n\), then return
to the original left and right bases. A sign completion would also
need sign factors for the two Gram equations and a sign corner
compatible with both.

For the present widths these spectral conditions cannot hold,
regardless of the choice of amicable signing \(Z\). Each physical
row of \(Y\) has squared norm \(Tg=n-\ell\). An exact completion
therefore requires every row of \(B'\) to have squared norm \(\ell\),
so \(B'(B')^{\mathsf T}\) has trace \(g\ell\) and rank at most
\(\ell\). Its largest eigenvalue must be at least \(g\). But its
prescribed value \(I_m\otimes S_r\) has largest eigenvalue at most
\[
                    \frac{\beta}{T}=g+\frac{K-d}{T}<g,
\]
where \(d\asymp n^{2/3}\) and \(K\asymp n^{1/3}\).
Thus changing the border alone cannot give exact orthogonality.

For the explicit signing in the dyadic lemma, there is also a quantitative
bound for arbitrary sign borders, even those that vary within each fiber.
In its table, every completed four-label factor is Hadamard. For the
completions of the identity, the two added skew summands anticommute.
For the completion of \(C\) the skew summands \(J\otimes F\) and
\(I\otimes J\) anticommute before the common right factor. The
remaining nontrivial completion is \(F\otimes(I+J)\).
Thus each order-16 sign completion has operator norm four. The difference
\(N_j\) between it and an occupied factor of weight \(j\le6\) has
norm at most \(4+\sqrt6\). The unused slot also satisfies this bound.
Summing the square roots of the outer slot weights for \(K=16\cdot2^h\)
gives
\[
 \|Z\|\le(4+\sqrt6)\left(1+\sum_{i=1}^h 2^{(i-1)/2}\right)
       <3.9\sqrt K.
\]
Since \(u,b\le K/32\), it follows that
\(\|L_0\|\le \sqrt u+(T-2)\sqrt b+T\|Z\|<4.2T\sqrt K\).
But \(\beta\ge T(m-1)K\) and \(m\ge64t\), so
\(\|L_0\|^2<\beta\). Both \(S_r\) and \(S_c\) are positive definite.

Independently select one physical row from each of the \(g\) fibers,
uniformly. Let \(B_*\) contain their arbitrary border signs. The Gram
defect on the selected rows equals
\(B_* B_*^{\mathsf T}-I_m\otimes S_r\): the native Gram is
\(nI+(LL^{\mathsf T}-nI)\otimes J_T/T\) in physical coordinates.
The two terms in the defect have ranks at most \(\ell\) and exactly
\(g\), respectively. Their difference has rank at least \(d=g-\ell\)
and has zero diagonal, so it has at least \(d/2\) nonzero unordered
pairs. Each pair of physical rows in different fibers appears in this
selection with probability \(1/T^2\). Consequently every sign border
leaves at least \(dT^2/2\) failed row pairs, and transposition gives
the same bound for columns. In particular
\[
       (n-1)\min(p_r,p_c)\ \ge\ dT^2/n\ \asymp\ n^{1/3}.
\]
This last estimate allows an arbitrary rule for choosing every entry
outside the stated leading square.

The same argument locates the changes needed inside the leading square.
Suppose the repair changes entries in \(q\) of its physical rows. In
the random selection the expected number \(j\) of touched rows is
\(q/T\). On the untouched representatives the relevant principal
submatrix of \(I_m\otimes S_r\) is positive definite of size \(g-j\).
Its difference from the border Gram has rank at least
\((d-j)_+\). If the repaired square has \(e_r\) failed row pairs, then
\[
              2e_r\ge T^2(d-q/T),\qquad
              q\ge Td-2e_r/T.
\]
Transposition gives the same assertion for the touched columns.
Consequently reaching \(O(1/n)\) mixed failure in expectation requires
changes in a positive fraction of all rows and all columns of the
leading square, even with free choice of every border sign. Indeed
\(Td\asymp n\), while \(\mathbb E(e_r+e_c)=O(n)\).

For an exact endpoint there is also an entry count. From the two
Gram identities and the explicit bound on \(L_0\),
\[
     \|L\|^2\le (m-1)K+(4.2T)^2K < n/2
\]
for all sufficiently large orders, since \(n\ge t(m-1)K\) and
\(m\ge64t\). Suppose \(Y'\) of the same side \(s=Tg\) is the leading
square of a Hadamard matrix of order \(n=s+\ell\). Its right singular
subspace at \(\sqrt n\) has dimension at least \(s-\ell\), because the
missing \(\ell\) rows contribute a Gram of rank at most \(\ell\).
That subspace intersects the \(g\)-dimensional space of fiber
constants in dimension at least \(g-\ell=d\). Each unit vector in
the intersection satisfies
\(\|(Y'-Y)v\|\ge \sqrt n-\|L\|\).
Sum over an orthonormal basis of this intersection. Each changed sign
contributes four to \(\|Y'-Y\|_F^2\), so an exact repair requires
at least \(dn(1-1/\sqrt2)^2/4=\Omega(n^{5/3})\) changes inside the
leading square.

### Entire fibers retain many failed partners

The trace bound also rules out a Gram defect of bounded maximum degree,
even when the complementary signing \(Z\) and every border sign can be
chosen freely. On each axis at least
\[
                  \left\lceil (d-K)/T\right\rceil
\]
entire native fibers consist of labels with at least \(T/2\) failed
partners. For the explicit signing above at least \(d\) entire fibers
have this property. Since \(Td\asymp n\), that gives a positive fraction
of all labels on each axis.

Two different native rows in one fiber have native inner product
\(-\ell\), by the constant-fiber Gram formula and its diagonal.
They become perpendicular precisely when their \(\ell\) added signs
agree at every position. Thus a row of degree less than \(T/2\) has
more than \(T/2\) rows in its fiber, including itself, with its border
word. Choose one such low-degree row from each fiber that contains one.
Any two chosen rows are perpendicular. Otherwise every copy of the
second border word in its fiber would conflict with the first row,
since the native inner product is constant across that pair of fibers.

If \(k\) fibers supplied representatives, the Gram matrix of their
border words is therefore the corresponding principal submatrix of
\(I_m\otimes S_r\). It has trace \(k\ell\), rank at most \(\ell\), and
largest eigenvalue at most \(\beta/T\). Hence \(k\le\beta/T
=g-(d-K)/T\). For the explicit signing \(S_r\) is positive definite,
so \(k\le\ell=g-d\) directly. Applying the same proof to columns gives
the other axis. In particular, the maximum degree cannot be two for
any of the complementary signings at these widths.
[Exact sign-border checks at \(K=1,m=8,t=4\)](../tests/test_cubic_balance_border.py)

## A border with small operator norm

At every sufficiently large multiple of four \(n\), there is an invertible
sign square \(X\) with
\[
 \operatorname{rank}(XX^{\mathsf T}-nI)\le n^{2/3+o(1)},\qquad
 \|X\|_{\rm op}\le(1+o(1))\sqrt n,\qquad
 \|XX^{\mathsf T}-nI\|_F^2=\Theta(n^{8/3}).
\]
For some \(d=\Theta(n^{2/3})\), the smallest \(d\) singular values
are all \(o(\sqrt n)\), and every other singular value is
\((1+o(1))\sqrt n\). Here we change both the widths and the border words.
In the earlier square the repeated-word block alone had norm
\(\sqrt{T\ell K}\asymp n^{2/3}\).

Write \(x=n^{1/3}\). First fix a constant \(c\ge64\) and choose a dyadic
\(K\in[cx,2cx]\). In the [two-prime argument](reciprocal_paley_product_tuning.md)
use the interval constant \(\epsilon_c=1/(10^5 c)\).
For this fixed \(c\) the phase parameter \(z\) still satisfies
\(z\asymp_c (\sqrt x)^4/Q\), so the proof of (1) there gives the same
exponents in the derivative bounds. The Fejér kernel
detects an interval of length \(\epsilon_c/Q\). Thus one can choose
the two primes so that \(x\le m-1\le5x\) and
\(0\le n/((m-1)K)-t<\epsilon_c\).
For all sufficiently large \(n\) in terms of \(c\),
\[
  x/(11c)\le t\le x/c,\qquad
  0\le \frac{E_0}{tK}<55c\epsilon_c,\qquad E_0=n-t(m-1)K.
\]
The original integer allocation gives \(u\le E_0/t<K/32\) and
\(b<t/2<K/32\), as required. In particular \(d=tK-E_0\asymp x^2\)
with absolute comparison constants, since
\(tK=n/(m-1)-O(\epsilon_c K)\). Also \(g=mK\asymp cx^2\) and
\(\ell=g-d\). These comparison constants are independent of \(c\).

Take \(B\) to consist of any \(\ell\) columns of a Hadamard matrix of
order \(g\). One such matrix is the tensor product of the two Paley
Hadamard matrices of orders \(p+1,r+1\) and a Walsh matrix of order \(K\).
Use the same constant-on-fiber border arrangement as before, so its
physical signs give \(\sqrt T B\) between the normalized constants and
the added sites. For the corner \(F\) take an \(\ell\)-square submatrix
of the next Walsh matrix of order at least \(\ell\).
As \(L\) is invertible, the diagonal-sign argument above permits
invertibility of \(X\) with \(\|F\|\le\sqrt{2\ell}+2\).

The \((T-1)g\) contrast singular values still equal \(\sqrt n\). On the
remaining space compare the actual square with
\[
        \begin{pmatrix}0&\sqrt T B\\ \sqrt T B^{\mathsf T}&0\end{pmatrix}.
\]
Since \(B^{\mathsf T}B=gI_\ell\), this matrix has \(2\ell\) singular
values \(\sqrt{Tg}=\sqrt{n-\ell}\) and \(d\) zeros. The difference
has norm \(\max(\|L\|,\|F\|)\). The bound proved above for the explicit
complementary signing gives
\(\|L\|\le\sqrt g+4.2T\sqrt K\). Dividing by \(\sqrt n\), both
perturbation terms are \(O(c^{-1/2}+\sqrt{c/x})\), with an absolute
constant. By the singular-value perturbation inequality, once \(n\)
is large enough in terms of \(c\), each of the \(d\) small singular
values is \(O(c^{-1/2}\sqrt n)\). The other \(2\ell\) singular values
in this space differ from \(\sqrt n\) by \(O(c^{-1/2}\sqrt n)\).

These bounds give the energy constants uniformly. Take \(c\) sufficiently
large that the small values have square below \(n/2\). They contribute
between \(n^2d/4\) and \(n^2d\) to the squared Gram error. The other
\(2\ell=O(cx^2)\) values contribute \(O(n^2/c)\) each, and the contrasts
contribute zero. Finally take \(c\) tending to infinity by fixed stages,
passing the threshold for every bound just proved and requiring
\(c\le\log n\) at each stage. Then \(g+\ell=O(cx^2)=n^{2/3+o(1)}\)
and the relative singular-value error tends to zero. The lower and
upper energy constants hold across all stages. The argument supplies no
pair-failure estimate for these new border words.
[Exact distinct-word border and fibre calculation](../tests/test_cubic_balance_border.py)

### Can a product border restore the missing directions exactly?

Suppose the native matrix keeps its conference off-diagonal blocks, while
on the fiber constants its \(m\) diagonal blocks may be arbitrary real
matrices \(L_i\) of order \(K\). No common signing or amicability is
assumed here. An exact row Gram is impossible if \(K<d<g/2\) and \(B\)
consists of any \(\ell=g-d\) columns of a product Hadamard \(U\otimes V\)
of orders \(m,K\). Both cubic width choices above meet these inequalities
at all sufficiently large orders.

Indeed write \(\widehat B\) for the other \(d\) columns. Since the native
contrast directions are already exact, the right border of an exact
completion must be constant on each fiber. On the normalized constants
its contribution is \(TBB^{\mathsf T}\), so the compressed native matrix
\(L\) would satisfy
\[
  LL^{\mathsf T}=nI-TBB^{\mathsf T}
                 =\ell I+T\widehat B\widehat B^{\mathsf T}.
\]
Its off-diagonal blocks are \(L_{ij}=-C_{ij}H_K\), where \(C=C_m\).
Thus \((LL^{\mathsf T})_{ii}=(m-1)KI+L_iL_i^{\mathsf T}\), and for
\(i\ne j\)
\[
  (LL^{\mathsf T})_{ij}
          =C_{ij}(L_iH_K^{\mathsf T}-H_KL_j^{\mathsf T}).
\]
For each column label \(b\) of \(V\), let \(S_b\) be the column labels
of \(U\) whose product with \(b\) occurs in \(\widehat B\). Set
\(k_b=|S_b|\), \(v=V_{:,b}/\sqrt K\), and
\(G_b=U_{:,S_b}U_{:,S_b}^{\mathsf T}\). Evaluating every block of the
two Gram formulas on \(v\) gives \(G_b-k_bI=[D,C]=DC-CD\), where
\(D\) is diagonal with \(D_{ii}=v^{\mathsf T}L_iH_K^{\mathsf T}v/(TK)\).
For the off-diagonal entries this follows because the border contributes
\(TK(G_b)_{ij}\); both centered diagonals vanish.

Since \(C^2=-(m-1)I\), the commutator anticommutes with the invertible
matrix \(C\). Its spectrum is symmetric about zero. If \(0<k_b<m\),
the eigenvalues of \(G_b-k_b I\) are \(m-k_b\) and \(-k_b\), so
\(k_b=m/2\). If \(k_b=0\), then \(v\) annihilates the omitted columns
in every local block, and the prescribed local squared Gram on \(v\)
is \(\ell<(m-1)K\), an impossibility. Thus each \(k_b\)
is at least \(m/2\), forcing \(d=\sum_b k_b\ge mK/2\). This contradicts
the width assumption, independently of all corner signs. An exact repair
with these conference tiles requires a right border outside this product
family.
