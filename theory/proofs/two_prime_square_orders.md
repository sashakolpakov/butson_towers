# Distinct Hadamard orders from two independent prime squares

For primes \(p\equiv3\bmod8\) and \(q\equiv1\bmod4\) there is a real
Hadamard matrix of order \(n=4p^2(2q^2+1)\). In each interval
\([X,cX]\) with fixed \(c>1\), the number of distinct such orders has
order of magnitude
\[
                       \frac{\sqrt X\,\log\log X}{\log X}.
\]
The lower bound still holds after removing all orders produced by the
earlier theory manuscript's named seeds and completed-matrix product
rules, the Scarpis orders, and the numerical families of Leung and
Momihara's Theorem 1.9. The retained odd indices have at least three
distinct prime factors, so none has the form \(s^2r\) with \(s\) and
\(r\) both prime powers. Priority for individual matrices or orders
requires a separate check.
[Earlier rules](scarpis_extension.md) · [Leung and Momihara, Theorem 1.9](https://arxiv.org/pdf/1809.05253#page=5)

Xia, Xia, Seberry and Zuo supply the \(T\)-matrices of order \(p^2\).
Their full orthogonal design has order \(4p^2\) and four variables of
weight \(p^2\). Insert the four symmetric Williamson-type matrices of
order \(2q^2+1\) from the shifted construction. Disjoint coefficient
supports give sign entries, and amicability cancels the mixed terms
in the Gram. Each resulting order is \(4\bmod8\).
[Xia et al., Theorem 7](https://documents.uow.edu.au/~jennie/WEBPDF/2005_11.pdf#page=16) ·
[The shifted prime-square construction](fourth_power_orders.md#a-shifted-order-from-the-same-four-fibres) ·
[Cooper and Wallis, Theorem 3](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/8842ACA441F6CBF1272F7D4B58E84D11/S0004972700045019a.pdf/construction_for_hadamard_arrays.pdf)

## Choosing congruences

Take \(p,q\) in the following reduced classes.

| Prime | Modulus | Residue |
|---|---:|---:|
| \(p\) | \(8\) | \(3\) |
| \(p\) | \(5\cdot7\cdot11\cdot17\cdot131\cdot631\) | \(1\) |
| \(p\) | \(13\) | \(5\) |
| \(q\) | \(4\cdot5\cdot11\cdot13\cdot631\cdot3\) | \(1\) |
| \(q\) | \(7\cdot17\) | \(2\) |
| \(q\) | \(131\) | \(4\) |
| \(q\) | \(19\) | \(3\) |

The combined classes are \(p\equiv5410162451\bmod56265689480\) and
\(q\equiv115074144901\bmod1603572150180\). Write \(k=n/4\). Direct
reduction gives
\[
 \begin{gathered}
 n\equiv12\pmod{631},\qquad 11\cdot131\mid n-1,\qquad
 5\cdot17\mid n/2-1,\\
 1+4n\equiv5\pmod7,\qquad (k-1)/2\equiv11\pmod{13},\qquad
 3\cdot19\mid 2q^2+1 .
 \end{gathered}
\]
At two-adic valuation two the stated rules can only yield a seed.
The first three congruences exclude the fixed-631 sources and both
direct Paley parameters. A Scarpis order \(h(h+1)\) would make
\(1+4n=(2h+1)^2\), whereas five is a quadratic nonresidue modulo seven.

At any positive stage of the plain family one would need
\(k=Q^j(Q+1)/2\), where \(Q\equiv1\bmod4\) is a prime power and
\(j\ge1\). Since \(k\equiv3\bmod4\), this would force
\(Q\equiv5\bmod8\). Every prime divisor of \(k\) is one or
three modulo eight. This holds for \(p\), and for a prime
\(\ell\mid 2q^2+1\) one has \((2q)^2\equiv-2\bmod\ell\).
No prime power dividing \(k\) can be five modulo eight.

In the first family of Leung and Momihara's Theorem 1.9, the odd
index is \(2v+1\) with \(v\) a square or one of \(5,13,37\). Here
\((k-1)/2\) is a nonsquare modulo thirteen and exceeds 37 for large
\(X\). The remaining families in that theorem all have order divisible
by eight. For \(p>19\) the numbers \(3,19,p\) are distinct prime
divisors of \(k\). A finite extra list of orders or a fixed finite
collection of geometric sequences costs at most \(O(\log X)\) through \(cX\).

## Counting without repetition

Set \(\delta=1/20\). For a prime \(p\) in its stated class take
\(P_0<p\le X^\delta\), where \(P_0\) is a constant chosen below.
The exact interval of \(q\) is
\[
      \sqrt{\frac{X}{8p^2}-\frac12}\ \le q\le\
      \sqrt{\frac{cX}{8p^2}-\frac12}.
\]
Its length \(H\asymp_c\sqrt X/p\) is comparable to its lower endpoint,
uniformly in this range of \(p\). The prime number theorem for the
fixed \(q\)-class supplies at least \(\kappa_c H/\log X\) primes
there for large \(X\), with \(\kappa_c>0\) independent of \(p\).

Discard a candidate \(q\) if \(r^2\mid2q^2+1\) for some other prime
\(r\) in the allowed range and class for \(p\). There are at most two
roots modulo \(r^2\), because a root modulo \(r\) is nonzero and the
derivative \(4q\) is a unit. The Brun–Titchmarsh inequality for
intervals bounds the number of primes in these classes by
\[
       \frac{4H}{\varphi(r^2)\log(H/r^2)}+O(1)
                 \ll_c\frac{H}{r^2\log X}.
\]
Indeed \(H/r^2\gg_c X^{1/2-3\delta}\), which also absorbs the endpoint
term uniformly. The estimate counts all primes in each root class,
so it also bounds those in the prescribed \(q\)-class. The total lost
for each \(p\) is at most
\(C_c(H/\log X)\sum_{r>P_0}r^{-2}\). Choose \(P_0>19\) so this is
less than half the initial lower bound.
[Montgomery and Vaughan, *The large sieve*, Theorem 2](https://doi.org/10.1112/S0025579300004708)

For every surviving order, \(p\) is the unique prime in its allowed
class and range whose square divides \(k\). The values \(n,p\) then
determine \(q\). All surviving pairs therefore give different
orders. Summing the lower bound over \(p\) supplies the factor
\(\log\log X\), by partial summation of the prime number theorem in
the fixed \(p\)-class.

For the matching upper bound put \(Y=\sqrt{cX/8}\). Every pair giving
an order at most \(cX\) satisfies \(pq\le Y\), so its smaller prime
is at most \(\sqrt Y\). There are at most
\(2\sum_{\ell\le\sqrt Y,\ \ell\ {\rm prime}}\pi(Y/\ell)\) ordered
pairs. The prime-counting upper bound and the sum of prime reciprocals
give \(O(Y\log\log Y/\log Y)\), as required.
