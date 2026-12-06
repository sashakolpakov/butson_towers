# Small real correlations and modular rank at a density-one set of orders

Let \(f(n)\to\infty\), however slowly. There is a set of positive integers
\(m\) of natural density one on which the following assertions hold at
\(n=4m\). One can choose a prime \(353\le p\le f(n)\) dividing \(m\),
with \(p\to\infty\) along this set, and an \(n\)-square sign matrix \(Y\)
such that
\[
 YY^{\mathsf T}\equiv Y^{\mathsf T}Y\equiv nI\pmod p,\qquad
 \|Y\|_{\rm op}^2=n+\Delta,\qquad 0<\Delta\le 2^{C3^{\log^* n}} .
\]
On either axis every off-diagonal inner product has absolute value at
most \(\Delta\), and the fraction of pairs with nonzero inner product
is at most \(1/(4p)\). Here \(\log^*\) counts base-two logarithms until
the result is at most two.

Every square \(A\) obtained by deleting any seven rows and seven columns
from this same \(Y\) satisfies
\[
 \operatorname{rank}_{\mathbb F_p}(nI-AA^{\mathsf T})\le7,\qquad
 \operatorname{rank}_{\mathbb F_p}(nI-A^{\mathsf T}A)\le7 .
\]
Its real squared operator norm is exactly \(n+\Delta\). At least
\(n-\Delta-14\) eigenvalues of either Gram deficit equal \(-\Delta\).
Thus the modular ranks and small real correlations coexist with
failure of positive semidefiniteness in almost every direction.

## Prime divisors with a Hadamard matrix at four times the prime

Let \(\mathcal P\) comprise the primes \(p\ge353\) supplied by the
following dyadic progression construction. For each dyadic \(x=2^j\)
large enough, put
\[
 E=\max(2,\lceil C_0 3^{\log^*(2x)}\rceil),\qquad Q=2^E .
\]
Include the primes \(x<p\le2x\) with \(p\equiv1\bmod Q\). The dyadic
order theorem gives \(H(p-1)\), because the odd part of \(p-1\)
has threshold at most \(E\), and doubling supplies any larger exponent.
Since \(p\equiv1\bmod4\), Miyamoto's first construction gives \(H(4p)\).
[Dyadic order theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex) ·
[Miyamoto's construction](https://doi.org/10.1016/0097-3165(91)90008-5)

The growth estimate for the dyadic theorem gives
\(Q\le(\log\log x)^{1/2}\) eventually, with natural logarithms here.
Siegel–Walfisz counts \(\gg x/(\log x\sqrt{\log\log x})\) primes in
this class on \((x,2x]\), uniformly in the chosen power of two.
This also follows from the repository's prime-index count. At \(x=2^j\)
these primes contribute \(\gg1/(j\sqrt{\log j})\) to the reciprocal
sum, so \(\sum_{p\in\mathcal P}1/p\) diverges.
[Prime-index count](miyamoto_williamson_coverage.md#prime-indices-from-the-short-interval-paper) ·
[Thorner and Zaman, §1.2, Siegel–Walfisz](https://arxiv.org/html/2108.10878#S1.SS2)

Put \(F(n)=\min(f(n),\log^* n)\), and let \(P(m)\) be the largest
\(\mathcal P\)-prime divisor of \(m\) at most \(F(4m)\), or zero if
none exists. For each fixed \(b\), the set \(P(m)<b\) has density zero.
Indeed, choose any finite set of \(\mathcal P\)-primes at least \(b\).
Eventually they all lie below \(F(4m)\). The density of integers
avoiding them equals \(\prod_p(1-1/p)\) by the Chinese remainder theorem,
and divergence of the reciprocal sum makes this product arbitrarily small.

Choose increasing \(T_j\to\infty\) so that, for every \(x\ge T_j\),
at most \(2^{-j}x\) integers \(m\le x\) have \(P(m)<j\). In
\([T_j,T_{j+1})\) retain \(P(m)\ge j\). For \(x\) in the \(j\)-th
interval, every discarded integer from these intervals up to \(x\)
has \(P(m)<j\). Thus the retained set has density one and \(p=P(m)\)
tends to infinity there. Since \(p\le\log^* n\), we have \(k=m/p\to\infty\).

## The square and every seven-line deletion

Choose an ordinary Hadamard matrix of order \(k+d\), with
\(0<d\le 2^{C_1 3^{\log^* k}}\), using the short-interval theorem.
Crop it to any \(k\)-square \(X\) and put \(Y=H_{4p}\otimes X\).
If \(R\) consists of the \(d\) omitted rows on the retained columns,
then \(X^{\mathsf T}X=(k+d)I-R^{\mathsf T}R\). The analogous row
identity uses the omitted columns. Every off-diagonal inner product
along either axis of \(X\) therefore has absolute value at most \(d\).
At least \(k-d>0\) squared singular values are \(k+d\), and none is larger.
[Short-interval theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex)

The two Grams of \(Y\) are \(4p I_{4p}\otimes XX^{\mathsf T}\) and
\(4p I_{4p}\otimes X^{\mathsf T}X\). This proves both congruences,
since \(n=4pk\). With \(\Delta=4pd\), it gives the stated correlation
bound and at least \(4p(k-d)=n-\Delta\) squared singular values
exactly \(n+\Delta\). Since \(p\le\log^* n\), changing the absolute
constant gives the claimed bound on \(\Delta\). Rows in different
groups of \(k\) are orthogonal, as are columns in different groups.
For a uniform distinct pair on either specified axis, the probability
of a nonzero inner product is at most \((k-1)/(n-1)\le1/(4p)\).

Let \(D\) consist of the seven deleted columns on the retained rows
of a corner \(A\). Then \(nI-AA^{\mathsf T}\equiv DD^{\mathsf T}\pmod p\).
Transposition gives the column rank bound. The threshold \(353\) has
a direct interpretation. If a seven-column deficit were positive
semidefinite, each of its principal minors of size eight would be a
Gram determinant at most \(7^8\). Row sign normalization makes all
entries equal modulo four, giving a factor \(4^7\) in this determinant.
A modular rank at most seven gives the factor \(p\). Since
\(4^7\cdot353>7^8\), the two bounds would force each such minor to
vanish. At large order the resulting rational rank bound would suffice
for a full sign completion. [Completion criterion](sign_core_border_completion.md)

For the actual spectrum of \(A\), take the right singular subspace
of \(Y\) of squared scale \(n+\Delta\). Require a vector to vanish
at the seven omitted column indices and its image under \(Y\) to vanish
at the seven omitted row indices. These are at most fourteen linear
conditions. On the resulting subspace of dimension at least
\(n-\Delta-14>0\), restriction to the retained coordinates preserves
the squared singular value. This proves the stated negative-eigenvalue
multiplicity for every corner.

## A quantitative choice of growing modulus

There is another choice of \(p\) when a small failure probability is
the priority. Fix \(0<a<b<1\). For all but
\(O_{a,b}(M/\sqrt{\log\log M})\) integers \(M<m\le2M\), choose a
divisor \(p\in\mathcal P\) with
\[
       \exp((\log M)^a)\le p\le\exp((\log M)^b).
\]
All tensor and corner identities above still hold. On either axis the
pair failure probability is at most \(\tfrac14\exp(-(\log M)^a)\).
The correlations and the squared operator norm excess are bounded by
\(\Delta\le\exp((1+o(1))(\log n)^b)=n^{o(1)}\). This choice and the
earlier arbitrarily slow upper bound on \(p\) give different tradeoffs.

Indeed, let \(S\) be the reciprocal mass of \(\mathcal P\) in the
displayed prime interval. Sum over the dyadic blocks contained in it.
The bound \(1/(j\sqrt{\log j})\) proved above gives
\(S\gg_{a,b}\sqrt{\log\log M}\) by integral comparison. For a uniformly
chosen integer in \((M,2M]\), let \(W\) count its prime divisors from
this interval and set \(U=\exp((\log M)^b)\). Counting multiples gives
\(\mathbb EW=S+O(U/M)\). For two distinct primes the covariance of their
divisibility indicators is \(O(1/M)\), since a simultaneous multiple
has frequency \(1/(pq)+O(1/M)\). Thus
\(\operatorname{Var}W\le\mathbb EW+O(U^2/M)\).
Chebyshev's inequality gives the asserted exceptional count. Here
\(k=m/p=n^{1-o(1)}\), so the same short-interval donor is available
and its gap contributes \(o((\log n)^b)\) to \(\log\Delta\).

Classical modular Hadamard constructions give exact congruences.
The repository also gives a modulus-seven matrix at every large order,
with individual correlations that can be of order \(n\). The result
above combines the modular rank condition with control of the largest
singular value and of every individual correlation on a density-one
set of orders. [Kuperberg, *Hadamard matrices modulo \(p\)*](https://arxiv.org/abs/1409.0148) ·
[Every-order modular construction](nearby_modular_sign_corners.md)
