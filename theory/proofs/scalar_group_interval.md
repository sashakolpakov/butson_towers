# Nearly complete orthogonal sign frames at a positive proportion of orders

Write \(r(n)\) for the maximum number of mutually orthogonal sign rows of
length \(n\). Fix \(\lambda>1\). In every sufficiently large interval
\([X,\lambda X]\), at least \(c_\lambda X\) distinct multiples of four satisfy
\[
                         n-r(n)\le n^{7/8+o(1)} .
\]
The same conclusion holds within each fixed class \(a_0\bmod 2^j\)
with \(j\ge2\) and \(4\mid a_0\), with a constant depending on \(\lambda,j\).
Each counted order admits a rational square of Gram \(nI\) whose first
\(n-n^{7/8+o(1)}\) rows and columns consist of signs. A real Hadamard
matrix would require signs throughout the remaining corner as well.
[Scalar group construction](scalar_group_deficit.md) ·
[Obstruction for the prescribed corner](scalar_group_wings.md)

## A range of smaller Paley orders for each prime

Choose the largest prime \(m\le (\log_2 X)/8\), put \(t=2^m\), and
take a power of two \(g\) between \(X^{5/8}\) and \(2X^{5/8}\).
The prime number theorem gives \(t=X^{1/8+o(1)}\), while
\(t\le X^{1/8}\) will matter in the count. Set
\[
 \ell=t-1,\qquad D=\ell g,\qquad P=X/(tg),\qquad
 K=\lceil X^{3/8}(\log X)^4\rceil,\qquad B=tKP .
\]
Here \(P=X^{1/4+o(1)}\), \(tP\asymp X^{3/8}\) and
\(B\asymp X^{3/4}(\log X)^4\). In particular
\[
                      B/D\gg(\log X)^4 .
\]
Choose fixed \(1<\alpha<\beta<\lambda\). Take primes
\(p\equiv3\pmod4\) with \(h=p+1\in[\alpha P,\beta P]\).
For each one, take primes \(q\equiv a_0-1\pmod{2^j}\) in the range
\[
                   (g-tK)h\le q+1\le(g-tK/2)h .
\]
In the unrestricted count use \(j=2,a_0=0\).
Set \(M=q+1\), \(G=gh\), \(d=G-M\) and \(n=Dh+M=tG-d\).
Thus \(tKh/2\le d\le tKh\). The prime ranges have
\[
      G\asymp X/t=X^{7/8+o(1)},\qquad
      d\asymp B=o(G),\qquad 0<d=o(X).
\]
Consequently \(M\sim G\), \(n\in[X,\lambda X]\) and eventually
\(n\equiv a_0\pmod{2^j}\).

To apply the scalar group construction, put
\(a=\lfloor n/(th)\rfloor\), \(c=(n-tah)/4\) and \(b=g-a-c\).
Then \(g-a=\lceil d/(th)\rceil\in[K/2,K+1]\), while
\(0\le c<th/4\ll X^{3/8}=o(K)\). These are nonnegative integers
with \(a+b+c=g\) and \(n=tah+4c\), exactly the required weights.
Both \(h\) and \(M\) are Paley orders. The scalar deficit gives
\(r(n)\ge\ell M\) and the simultaneous rational square with this
many entire sign rows and columns. Its remaining side satisfies
\[
               n-\ell M=M+\ell d\ll X/t+tB=X^{7/8+o(1)} .
\]
[Construction and rational completion](scalar_group_deficit.md#partial-sign-frames-and-simultaneous-rational-completion)

## Counting distinct orders

Let \(V(n)\) count the pairs \((p,q)\) just specified. The prime
number theorem in the class \(3\bmod4\) gives \(\gg P/\log X\)
choices for \(p\). For each \(p\), the interval for \(q\) has length
\(\asymp B\) and endpoints \(\asymp G\). Since \(B=G^{6/7+o(1)}\),
the prime number theorem in short intervals for the fixed odd
residue modulo \(2^j\) gives \(\gg_j B/\log X\) primes there.
Higher prime powers contribute \(O(\sqrt G\log^2 G)=o(B)\) to
the von Mangoldt sum. These same estimates give the matching upper
bound. Hence
\[
                 \sum_n V(n)\asymp_{\lambda,j} PB/(\log X)^2 .       \tag{1}
\]
[Graham and Shparlinski, §3, equation (4)](https://arxiv.org/pdf/0709.2704#page=6)

For a nonzero integer \(k\) write
\[
                       S(k)=\prod_{s\mid k,\ s>2\ {\rm prime}}
                                      \frac{s-1}{s-2}.
\]
We use the following uniform upper sieve estimate. In an interval of
length \(H\ge3\) the number of integers \(z\) for which \(z,z+k\)
are primes exceeding \(H^{1/10}\) is \(\ll H S(k)/(\log H)^2\).
For odd \(k\) all such pairs disappear once the cutoff exceeds two.
For even \(k\), sieving \(z(z+k)\) forbids \(\nu(s)=1\) residue at
primes dividing \(k\) and two at all other primes. At squarefree
level \(d'\) the residue count has remainder \(O(\prod_{s\mid d'}\nu(s))\).
The Selberg upper sieve at \(Z=H^{1/10}\) gives main term at most
\(H/L(Z)\), where
\[
 L(Z)=\sum_{d'\le Z}\mu^2(d')\prod_{s\mid d'}\frac{\nu(s)}{s-\nu(s)} .
\]
Its total remainder is \(O(Z^{2+o(1)})\), by summing over the two
sieve divisors at most \(Z\) with the standard weights of absolute
value at most one. To bound \(L(Z)\) from below take the Euler product
over primes \(s\le Z^{1/10}\). Under its normalized weights the
expected \(\log d'\) is \(\sum_{s\le Z^{1/10}}\nu(s)\log(s)/s
\le(1/5+o(1))\log Z\). At least half the mass therefore has
\(d'\le Z\). Mertens' product estimate gives a product
\(\gg (\log Z)^2/S(k)\), since changing from two forbidden residues
to one multiplies the local factor by \((s-2)/(s-1)\) for odd \(s\).
This proves the estimate uniformly in the location of the interval
and in \(k\). [Friedlander and Iwaniec, *Opera de Cribro*, Selberg upper sieve](https://doi.org/10.1090/coll/057)

For distinct representations of the same \(n\), suppose \(p'=p+s\)
with \(s>0\). Then \(q'=q-Ds\). The relation \(n=tg(p+1)-d\)
and the bound \(0<d\ll B\) give \(s\le U=C_\lambda B/D\).
For fixed \(s\), sieve \(p,p+s\) in an interval of length
\(O_\lambda(P)\). For each surviving \(p\), sieve \(q,q-Ds\)
in the corresponding interval of length \(O_\lambda(B)\).
The variables in counted pairs exceed the respective sieve cutoffs.
Dropping the residue-class constraints for this upper bound gives
\[
 \sum_n V(n)(V(n)-1)
   \ll_\lambda \frac{PB}{(\log X)^4}
                  \sum_{1\le s\le U} S(s)S(Ds).                    \tag{2}
\]

The dependence on \(D\) in this bound is harmless. The inequality
\(S(Ds)\le S(D)S(s)\) follows prime by prime. Every odd prime
\(v\mid D\) divides \(2^m-1\), so 2 has order \(m\) modulo \(v\).
As \(m\) is an odd prime, \(v\ge2m+1\). There are at most
\(m\log 2/\log(2m+1)\) such primes, giving
\(\log S(D)=O(1/\log m)\). Also \(\sum_{s\le U}S(s)^2\ll U\):
expand the product as a sum over squarefree divisors with local
weights \(((v-1)/(v-2))^2-1=O(1/v)\), then sum the multiples of
each divisor. The resulting bound divided by \(U\) is at most a
convergent Euler product.

By (1) and \(B/D\gg(\log X)^4\) the contribution \(\sum V(n)\)
also fits the bound for the second moment. Thus (2) gives
\[
       \sum_n V(n)^2\ll_{\lambda,j}\frac{PB^2}{D(\log X)^4},
       \qquad
       \#\{n:V(n)>0\}\ge\frac{(\sum_n V(n))^2}{\sum_n V(n)^2}
                     \gg_{\lambda,j} DP\asymp X .
\]
This counts distinct lengths. It gives a positive lower proportion
for the stated partial frames in every fixed-ratio interval.

## Shorter intervals

For any fixed \(\varepsilon>0\) and fixed admissible class
\(a_0\bmod 2^j\), the interval \([X,X+Y]\) contains
\(\gg_{\varepsilon,j}Y\) of these lengths whenever
\[
                     X^{43/48+\varepsilon}\le Y\le X .
\]
Keep \(t,g,D,P,K,B\) as above. Restrict \(p\) so that
\(tg(p+1)\in[X+Y/3,X+2Y/3]\). This places \(p\asymp P\) in an
interval of length \(L=Y/(3tg)\). Since \(d=O(B)=o(Y)\), all
the resulting \(n=tg(p+1)-d\) belong to the stated interval.

Uniformly in \(Y\), we have \(L\ge X^{7/48+\varepsilon+o(1)}\),
whereas \(P=X^{1/4+o(1)}\). Hence \(L\gg P^{7/12+\delta}\)
for a fixed \(0<\delta<4\varepsilon\). The short-interval prime
estimate at modulus four now counts \(\asymp_\varepsilon L/\log X\)
choices of \(p\). The ranges for \(q\) have the same lengths and
endpoints, up to absolute factors, as in (1). Thus
\(\sum V(n)\asymp_{\varepsilon,j} LB/(\log X)^2\).

In (2) sieve the first pair of primes in this interval of length
\(L\). Both \(\log L\) and \(\log B\) are comparable with \(\log X\)
throughout the range. The shift bound \(s=O(B/D)\) still holds.
The full second moment is therefore \(O_{\varepsilon,j}
(LB^2/(D(\log X)^4))\), again using \(B/D\gg(\log X)^4\) for
the diagonal. Cauchy–Schwarz now gives \(\gg_{\varepsilon,j} LD
\asymp Y\) distinct lengths. The bound on the missing sign rows
is uniform because every counted length lies between \(X\) and \(2X\).
[Short-interval prime estimate](https://arxiv.org/pdf/0709.2704#page=6)

## Failure probability for a pair of rows

At each of the lengths counted here there are \(n-w\) mutually
orthogonal sign rows of length \(n\), with \(0<w\le n^{7/8+o(1)}\).
Since \(w<n-w\) eventually, duplicate \(w\) different rows to make
a square. Each duplicate creates exactly one nonorthogonal row pair.
The chance that a uniformly chosen pair of distinct rows fails is
\[
                p_{\rm row}=\frac{2w}{n(n-1)}
                             \le n^{-9/8+o(1)} .
\]
For an equally likely choice of the row or column axis, the columns
change the conclusion. If \(e_c\) counts nonorthogonal unordered
column pairs, the product bound gives \(we_c\ge n^2/4\). The mixed
probability for this square is at least \(n/(4w(n-1))\), which
exceeds \(1/(n-1)\) by a growing factor.
[Product bound for the two axes](gram_pair_threshold.md#proof)
