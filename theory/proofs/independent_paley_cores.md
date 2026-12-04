# Paley cores of different sizes at a prescribed order

For every fixed \(0<\theta<5/24\) and every sufficiently large multiple
of four \(n\) there is a symmetric sign matrix \(Y\) of order \(n\)
such that
\[
                  YY^T=Y^TY\equiv nI\pmod K
\]
for a dyadic \(K\ge n^\theta\). The same construction gives a skew
Hadamard matrix modulo \(K\), meaning
a sign matrix \(U\) with \(U+U^T=2I\) and both Gram congruences.
The symmetric and skew matrices differ by a signed column permutation.
Both have full real rank.

## The block construction

Take \(4\mid n\), and choose a power of two \(K\) in
\([n^\theta,2n^\theta)\). Write \(w=n-1\). Choose a prime \(Q\)
in \([\sqrt n,2\sqrt n]\) such that
\[
                  Q+1\equiv nw^{-1}\pmod{2K}.
 \tag{1}
\]
The class of \(Q\) equals \(w^{-1}\bmod 2K\), since \(n=w+1\).
In particular \(Q\equiv3\bmod4\). Below we show that such a prime
exists and that, for \(t=(Q+1)/2\), one can choose primes
\(p_1,\ldots,p_t\), repetitions allowed, with
\[
             p_j\equiv w\pmod K,\qquad
             p_1+\cdots+p_t=n/2.                    \tag{2}
\]
They are all \(3\bmod4\).

Let \(C\) denote the Paley skew conference matrix of size \(Q+1\).
Its labels are \(\infty\) and the elements of \(\mathbb F_Q\).
Put \(C_{\infty x}=1\), \(C_{x\infty}=-1\), and
\(C_{xy}=\chi_Q(y-x)\) at finite labels, using \(\chi_Q(0)=0\).
The diagonal is zero. The identities
\(C^T=-C\) and \(CC^T=C^TC=QI\) follow from the sum of each finite
character row being zero and the dot of distinct finite character
rows being \(-1\).

On the outer labels let \(\tau\) fix infinity and send \(x\) to
\(-x\). Its fixed labels are infinity and zero, and its other
\((Q-1)/2\) orbits are pairs. Give both fixed labels size \(p_1\)
and give the labels of each pair the same size, using
\(p_2,\ldots,p_t\) in turn. Denote these site sizes by \(r_i\);
their sum is \(n\) by (2).

For a prime \(p\equiv3\bmod4\), put
\[
       (S_p)_{xy}=\chi_p(y-x),\qquad B_p=S_p-I.
\]
Every entry of \(B_p\) is a sign, both line sums equal \(-1\), and
\[
       B_pB_p^T=B_p^TB_p=(p+1)I-J.
\]
The skewness of \(S_p\) cancels the two cross terms in this product.
Use \(B_{r_i}\) as diagonal block \(A_{ii}\), and for \(i\ne j\)
use the constant \(r_i\)-by-\(r_j\) block \(C_{ij}J\).

For two distinct rows at site \(i\), the dot product is
\(n-r_i-1\), divisible by \(K\). For rows at different sites
\(i,j\), the contributions of these two sites are
\(-C_{ji}-C_{ij}=0\). The remaining dot is
\[
         \sum_{k\ne i,j} r_k C_{ik}C_{jk}
         \equiv w(CC^T)_{ij}=0\pmod K .
\]
The analogous column calculations use the column sums of \(B_p\)
and \(C^TC\). Thus both Gram products of \(A\) are congruent to
\(nI\). Also \(A+A^T=-2I\), so \(U=-A\) is a skew modular witness.

To make a symmetric witness, assign \(e_\infty=-1\) and \(e_i=1\)
at finite labels. On the expanded coordinates let \(R\) be the signed
permutation sending \((i,x)\) to \((\tau i,-x)\) with sign \(e_i\).
It is an involution. On finite outer labels, negating both labels
reverses the quadratic character; at the border the extra factor
\(e_\infty\) reverses the sign. Hence
\(e_i e_j C_{\tau i,\tau j}=C_{ji}\). Inside a site, negation
conjugates \(B_{r_i}\) to \(B_{r_i}^T\), and \(r_{\tau i}=r_i\).
Consequently \(RAR=A^T\), so \(Y=AR\) is symmetric with
\(Y^2=AA^T\).

## Choosing exactly enough primes

We use the following consequence of Corollary 3.1 of Thorner and
Zaman. If \(x\asymp\sqrt n\), \(d=K b\) with
\(1\le b\le C\log n\), then every reduced class modulo \(d\)
contains \(\gg x/(\varphi(d)\log x)\) primes in
\([c_1x,c_2x]\), for any fixed \(0<c_1<c_2\). The estimate is
uniform in our choices of \(K\) and residue as \(n\) grows, with
constants allowed to depend on the fixed parameters. Indeed
\(\operatorname{rad}(d)\le 2b=O(\log n)\), so the condition
immediately preceding their (3.2) excludes an exceptional zero for
large \(n\). The interval length divided by \(\varphi(d)\) exceeds
\((c_2x)^{7/12+\epsilon}\) for a suitable fixed \(\epsilon>0\),
since \(\theta<5/24\). The denominator in the error exponent of
their uniform Corollary 3.1 is \(o(\log x)\). Applying the estimate
with \(d=2K\) first gives the required \(Q\) in (1).
[Thorner and Zaman, §3.1](https://arxiv.org/pdf/2108.10878#page=6)

Now let \(x=n/(Q+1)\), the required mean of the \(t\) primes in (2).
Take primes \(l\in[x/2,3x/5]\) and \(u\in[9x/5,2x]\), both in
the class \(w\bmod K\). Form the set
\[
 B=\{(p-l)/K:\; l\le p\le u,\ p\text{ prime},\ p\equiv w\pmod K\},
       \qquad D=(u-l)/K .
\]
It contains \(0,D\). The primes in the central interval
\([4x/5,6x/5]\) give \(|B|\gg x/(K\log x)\);
also \(D\asymp x/K\).

We claim \(\gcd(B)=1\). Write \(g\) for this gcd. The two lifts of
\(w\bmod K\) modulo \(2K\) are both reduced and contain central
primes. Therefore \(g\) is odd. Since every prime represented by
\(B\) lies in a single class modulo \(Kg\), the trivial count
\(|B|\le 1+(u-l)/(Kg)\) gives \(g\ll\log x\). For large \(n\),
\(l>g\), so \(l\) is a unit modulo \(g\). If \(g>1\), the
conditions \(p\equiv l\bmod K\) and \(p\equiv-l\bmod g\)
now form a reduced class modulo \(Kg\). The same prime count gives
a central prime in this class, while \(g\nmid(p-l)/K\), a
contradiction.

Reduce \(B\) modulo \(D\). Its image \(B'\) contains zero, generates
the group, and has size \(|B|-1\). If the iterated sumset \(jB'\)
is proper with stabilizer \(H\), then \(B'+H\) contains at least
two cosets and Kneser's theorem gives
\[
       |jB'|\ge j(|B'+H|-|H|)+|H|\ge j|B'|/2+|H|.
\]
Thus every residue modulo \(D\) has a sum representative of at most
\(jD\) using \(j=\lceil2D/|B'|\rceil=O(\log x)\) terms of \(B\).
[Kneser's addition theorem, with proof by DeVos](https://arxiv.org/abs/1303.3539)

The desired normalized total is
\[
          y=(n/2-tl)/K=t(x-l)/K.
\]
It is integral by (1) and \(l\equiv w\bmod K\). By the chosen
intervals for \(l,u\), the ratio \(y/(tD)=(x-l)/(u-l)\) stays
in a fixed compact subinterval of \((0,1)\). As \(t\asymp\sqrt n\),
we have \(jD\le y\le(t-j)D\) for all sufficiently large \(n\).
Take a \(j\)-term sum \(r\le jD\) representing \(y\bmod D\), add
\((y-r)/D\) copies of \(D\), and pad the remaining places with
zeros. This gives exactly \(t\) terms of \(B\) with sum \(y\).
Converting each term back to its prime proves (2).

## The real Gram spectrum

Write \(A=-I+S\), so \(S\) is real and skew-symmetric. Then
\(\|Ax\|^2=\|x\|^2+\|Sx\|^2\). This proves nonsingularity
for \(A\), \(U\), and the signed column permutation \(Y\).

The spectrum of \(AA^T=Y^2\) splits into two parts. For each site
\(i\), let \(V_i\) consist of vectors supported on that site with
coordinate sum zero. Other sites see only this sum, so on \(V_i\)
the action of \(S\) is exactly \(S_{r_i}\). The identity
\(S_{r_i}S_{r_i}^T=r_i I-J\) shows that the skew operator on the
complexification of \(V_i\) has eigenvalues \(\pm i\sqrt{r_i}\),
with multiplicity \((r_i-1)/2\) each. The Gram operator is exactly
\((r_i+1)I\) there. Since \(r_i+1<n\) at these orders, exact
Hadamard orthogonality fails on every such space.

The orthogonal complement of their direct sum consists of the
vectors constant on each site. In the orthonormal basis
\(\mathbf1_i/\sqrt{r_i}\), the restriction of \(A\) is
\(-I+T\), where \(T=DCD\) and
\(D=\operatorname{diag}(\sqrt{r_i})\). Its Gram is \(I+TT^T\).
All singular values of \(C\) equal \(\sqrt Q\); consequently those
of \(T\) lie between \((\min_i r_i)\sqrt Q\) and
\((\max_i r_i)\sqrt Q\). Here \(Q\asymp\sqrt n\) and all
\(r_i\asymp\sqrt n\). Thus \(Q+1\) Gram eigenvalues have size
\(\Theta(n^{3/2})\), and the other \(n-Q-1\) have size
\(\Theta(\sqrt n)\). In particular
\(\|Y^2-nI\|_F^2=\Theta(n^{7/2})\). The large integer
correlations are visible directly: rows at the same site have
dot product \(n-r_i-1\).

The [literal replay](../tests/test_independent_paley_cores.py) checks both Grams,
signed-column symmetrization and the within-site eigenvalue at orders
88 and 164, with moduli 16 and 32 respectively.
