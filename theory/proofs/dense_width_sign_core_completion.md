# A thinner rational border around a sign square

For every \(\varepsilon>0\) and all sufficiently large multiples of
four \(n\), there is a rational \(n\)-square \(Y\) with both Grams
equal to \(nI\) and a principal sign square of side
\[
                         n-O_\varepsilon(n^{17/20+\varepsilon}).
\]
At least \(c_0n\) entire rows and \(c_0n\) entire columns of the same
matrix consist of signs, for an absolute \(c_0>0\). The previous
border exponent was \(6/7\). We keep its sign blocks and complete
lines, but choose both inner orders together. The resulting line
count concerns orthogonal rows and columns of length \(n\). Other
entries in the border can be rational.
[Earlier sign-core and complete-line construction](sign_core_linear_completion.md)

## Choosing two symmetric Hadamard orders

Fix \(1/7<\alpha<3/20\) and put
\[
 \beta=\frac{1-3\alpha}{2},\qquad
 \gamma=\frac{1+\alpha}{2},\qquad
 \delta=\gamma-2\beta=\frac{7\alpha-1}{2}.
\]
Take dyadic \(g\in[n^\gamma,2n^\gamma]\) and
\(K\in[256R n^\beta,512R n^\beta]\), where \(R=16^{14}\) is the
fixed auxiliary order of the three-weight design. For large \(n\),
\(K=o(g)\). There is a common power of two \(Q=n^{o(1)}\), divisible
by four, such that all its multiples up to \(n\) are symmetric
Hadamard orders.
[Uniform dyadic progression](symmetric_hadamard_orders.md#gaps-and-a-principal-submatrix-at-any-large-order)

Write \(N=n^\alpha/Q\). For integers \(j\in[N,2N]\) set
\[
 t=Qj,\qquad f(j)=\frac{n}{2Q^2(g-K)j},\qquad
 h=2Q\lfloor f(j)\rfloor,\qquad h_*=\frac{n}{t(g-K)} .
\]
We will choose \(j\) so that \(\{f(j)\}<\eta=n^{-\delta}/Q\).
Then \(0\le h_*-h<2n^{-\delta}\). Both \(t\) and \(h/2\) are
symmetric Hadamard orders. In particular \(t\asymp n^\alpha\)
and \(n^\beta/5\le h\le2n^\beta\) for large \(n\).

To find \(j\), let \(e(y)=\exp(2\pi i y)\). Throughout \([N,2N]\)
we have \(|f'''|\asymp\lambda\), where
\(\lambda=n^{\beta-3\alpha+o(1)}\). For integers \(v\ge1\) the
third derivative estimate gives
\[
 \frac1{|[N,2N]\cap\mathbb Z|}
 \left|\sum_{N\le j\le2N}e(vf(j))\right|
 \ll (v\lambda)^{1/6}+N^{-1/2}(v\lambda)^{-1/6}.
 \tag{1}
\]
Here we only need \(N^{-3}\ll v\lambda\ll1\). Indeed, in the
difference with shift \(a\), the second derivative has magnitude
\(\asymp av\lambda\), by the constant sign of \(f'''\).
The second derivative test bounds the difference sum by
\(O(N\sqrt{av\lambda}+1/\sqrt{av\lambda})\). Average these bounds
in van der Corput's differencing inequality up to
\(\lfloor(v\lambda)^{-1/3}\rfloor\) and take square roots to obtain (1).
[Differencing and second derivative estimates](crt_pair_spectral_concentration.md#choosing-the-number-of-classes)

Apply the Erdős–Turán discrepancy inequality with cutoff
\(V=\lceil n^{\delta+\zeta}\rceil\). We may fix \(\zeta>0\) small
enough that \(7\delta+\zeta<3\alpha-\beta\), since
\(\alpha<3/20\). Also \(\delta<\beta/6\), since \(\alpha<7/45\).
Thus the first term of (1) for \(1\le v\le V\) is at most
\(n^{-(3\alpha-\beta-\delta-\zeta)/6+o(1)}\), and the second
is at most \(n^{-\beta/6+o(1)}\). Both beat \(n^{-\delta}\)
by a fixed power. The discrepancy is bounded by a constant times
\(1/V\) plus the sum of these averages weighted by \(1/v\).
It is therefore \(o(\eta)\), so the interval \([0,\eta)\)
contains the required fractional part.
[Erdős–Turán inequality, Theorem A](https://doi.org/10.3792/pjaa.64.27)

## The sign square and its completion

For the successful widths divide
\[
 a=2\lfloor n/(2th)\rfloor,\quad
 w=(n-tah)/4,\quad b=\lfloor w/h\rfloor,\quad c=w-bh,\quad
 u=a-(g-K).
\]
We have \(n=tah+4bh+4c\), \(b<t/2\), and \(c<h\).
The even integer \(u\) is nonnegative because \(h\le h_*\)
and \(g-K\) is even. The choice of \(j\) gives
\[
 u\le\frac{(g-K)(h_*-h)}{h}\le20n^\beta .
\]
In particular \(K\ge4R\max(1,c,b,u/2)\). The three-weight dyadic
design therefore supplies the required weights \(a,b,c\) at order
\(g\). Put \(G=gh,\ T=t-1,\ d=tG-n,\ M=G-d\). Then
\[
 \begin{split}
 G&\asymp n^{1-\alpha},\qquad
 d=th(K-u)-4(bh+c)\asymp thK\asymp n^{1-2\alpha},\\
 M&\sim G,\qquad 4\mid M .
 \end{split}
\]
Indeed \(u<K/2\) and \(4(bh+c)<2th\).
[Three-weight design and enlargement](dyadic_two_weight_seed.md#three-weights-one-even)

Use the sign square \(X\) of side \(TG\) in the earlier line
construction. At width \(t\) its symmetric normalized Hadamard
core \(A\) has row sum \(-1\) and \(A^2=tI_T-J_T\).
These identities hold for the present symmetric Hadamard orders
by normalizing the first row and column together. The action on the
\((t-2)G\) directions perpendicular to the fiber constants thus has
both Grams equal to \(nI\). On the \(G\) unit fiber constants write
the matrix as \(B\). At width \(h\) use the earlier pair
\(H=H_2\otimes H_{h/2}\) and its skew matrix. Its norm estimate gives
\[
        \|B\|=O_R(t\sqrt{Kh}+\sqrt{gh})
              =O_R(n^{(1-\alpha)/2})<\sqrt n .
\]
The first term bounds all layers inside \(K\), by summing their
geometrically increasing weights' square roots. The second bounds
the added layers containing only the coefficient of weight \(a\).
[Block formulas and norm estimate](sign_core_linear_completion.md#filling-the-vacant-positions-at-the-outer-order)

The same marking works on both axes. In the construction at width
\(h\), a set of \(k\) positions with \(h/90<k\le h/10\) has scalar
row and column Grams for each block type. The mixed products of two
types agree in the opposite order on those positions, separately
for rows and columns. Fix one auxiliary index of the design and
use these \(k\) positions for each of its \(g/R\) dyadic labels.
Call this set of outer labels \(\mathcal J\). On it the cross
terms in the two Grams of \(B\) cancel by the dyadic mixed Gram
identities, and the diagonal terms are scalar. In physical
coordinates the native deficits have the forms \(L_r\otimes J_T\)
and \(L_c\otimes J_T\), where
\[
 L_r=(nI-BB^{\mathsf T})/T,\qquad
 L_c=(nI-B^{\mathsf T}B)/T.
\]
Each physical line has squared norm \(TG\), so the common diagonal
on \(\mathcal J\) is \(M=n-TG\). Consequently both restrictions
are exactly \(MI_{|\mathcal J|}\), with
\(G/(90R)<|\mathcal J|\le G/(10R)\).
[Inner matrices and marking proof](sign_core_linear_completion.md#a-diagonal-principal-part-of-each-deficit)

Delete \(e_0=\lceil(d+3)/2\rceil=o(G)\) entire fibers on each
axis from outside \(\mathcal J\). The retained sign square has side
\(s=T(G-e_0)\), so its missing width is
\[
             n-s=M+Te_0=O(n^{1-\alpha}).
\]
Both Gram deficits are positive semidefinite. Their ranks are at
most \((G-e_0)+e_0(t-2)\), from the remaining constants and the
removed coordinates on the orthogonal part. This bound is
\(n-s-(2e_0-d)\le n-s-3\). The rational Gram factorization and
reflection argument therefore completes the square over
\(\mathbb Q\) at squared scale \(n\).
[Rank count and rational completion](sign_core_orthogonal_completion.md#removing-groups-and-counting-dimensions)

For the marked columns the missing Gram has an exact sign factor.
Restore the \(Te_0\) deleted sign rows on these columns. In the
remaining \(M\) positions take \(|\mathcal J|\) orthogonal sign words
of length \(M\), repeating each word throughout its fiber. These
words exist since \(4\mid M\) and \(|\mathcal J|\le M/4\) eventually.
A rational orthogonal change confined to the last \(n-s\) rows maps
the marked tails to this sign factor. The transposed operation in
the last \(n-s\) columns preserves those marked columns and completes
the marked rows. There are \(T|\mathcal J|\ge n/(180R)\) full sign
lines on each axis for large \(n\). Taking \(\alpha\) arbitrarily
close to \(3/20\) proves the stated border bound.
[Orthogonal sign words at arbitrary large lengths divisible by four](https://arxiv.org/pdf/0709.2704#page=6)
