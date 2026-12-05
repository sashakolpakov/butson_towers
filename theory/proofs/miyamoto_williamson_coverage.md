# Williamson-type matrices and Hadamard orders congruent to four modulo eight

For large $X$, take a common exponent from the symmetric order
bound for odd parts through $2X$, and put

$$
 t=\left\lceil\exp\!\left(C\sqrt{1+\log\log(6X)}\right)\right\rceil,
 \qquad Q=2^t .
$$

For every prime $p\le 2X$ with $p\equiv1\pmod{2Q}$ there is a
**symmetric** real Hadamard matrix of order $4p$. More generally, for
every odd $b$ admitting Cooper–Wallis $T$-matrices, there is a real
Hadamard matrix of order $4bp$. The factor $b$ can be composite. For
example, the theorem applies to every $b=s^2$ with $s\equiv3\pmod8$
a prime power, independently of $p$. All these orders have exact
two-adic valuation two. [Symmetric order theorem](complementary_matrix_orders.md#symmetric-orders-from-the-same-polynomial-matrices) ·
[Xia, Xia, Seberry and Zuo, Theorem 7](https://documents.uow.edu.au/~jennie/WEBPDF/2005_11.pdf#page=16)

## The matrix input and its symmetry

Write $h=(p-1)/2=2^v u$ with $u$ odd. Then $v\ge t$ and $u\le X$.
The symmetric order theorem supplies a real symmetric Hadamard matrix
at $h$ when $u\ge3$. When $u=1$ use a Sylvester matrix. In either
case this is also a symmetric quaternary Hadamard matrix. The symmetry
hypothesis in the Williamson-type version of Miyamoto's theorem is
essential to this application. [Miyamoto's original paper](https://www.sciencedirect.com/science/article/pii/0097316591900085) ·
[Egan, Kotsireas, London and Ó Catháin, Table 4 and Remark 8](https://arxiv.org/html/2610.27175v2#S4)

Here is the block argument, which will also allow a complex input.
Let $r\equiv1\pmod4$ be any prime power and now put $h=(r-1)/2$.
Suppose $B=E+iF$ is symmetric, has entries in $\{1,-1,i,-i\}$ and
satisfies $BB^*=hI$. The real matrices $E,F$ are symmetric and have
disjoint supports covering the square. Comparing real and imaginary
parts gives $E^2+F^2=hI$ and $EF=FE$.
In Seberry and Yamada's Lemma 26 use their field matrices
$U=(A,C,0,0)$ from the proof of Corollary 29(ii), and set

$$
 V=(I,0,E+F,E-F).
$$

Here $A,C$ are commuting symmetric matrices with row sums $1,0$,
respectively, and $A^2+C^2=rI-2J$. The first has zeros precisely on
its diagonal and the second has sign entries everywhere. Thus
$U_j\pm V_j$ has only sign entries. The four $V_j$ commute, are
symmetric, and their squared sum is $I+2hI=rI$. Lemma 26 gives
four commuting symmetric sign matrices $W_j$ of order $r$ with
$\sum_jW_j^2=4rI$, a symmetric Williamson-type quadruple.
Cooper and Wallis can substitute this quadruple in the four-variable
orthogonal design supplied by the $T$-matrices of order $b$, giving
the stated $4br$ order. For $b=1$ the ordinary Williamson array
suffices. [Seberry and Yamada, Lemma 26 and Corollary 29(ii)](https://documents.uow.edu.au/~jennie/WEBPDF/139_1990.pdf#page=21) ·
[Cooper and Wallis, *A construction for Hadamard arrays*](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/construction-for-hadamard-arrays/8842ACA441F6CBF1272F7D4B58E84D11)

For the real input at $r=p$, $F=0$ gives $V_3=V_4$. The third and
fourth outputs of Lemma 26 have identical borders and cores, so
$W_3=W_4$. Substituting the four blocks in the order
$(W_1,W_3,W_3,W_2)$ in the symmetric propus array gives the
symmetric Hadamard matrix at $4p$. This last assertion uses the
repeated block. [Seberry and Balonin, propus construction](https://ajc.maths.uq.edu.au/pdf/69/ajc_v69_p349.pdf) ·
[Kumar, proof for a symmetric half-order input](https://github.com/vatskishan03/Hadamard/blob/d885022144ba6bf4efa8315e14871a3736947527/symmetric/PROPUS_MIYAMOTO.md)

The quaternary form also propagates through squaring. A Paley
symmetric conference matrix $P$ of order $r+1$ satisfies $P^2=rI$.
Hence $P+iI$ is a symmetric quaternary Hadamard matrix of order
$r+1$. Its tensor with $B$ has order $(r^2-1)/2$ and the same
alphabet and symmetry. Iterate with $r^2$ in place of $r$. This gives
a symmetric Williamson-type quadruple at every $r^{2^j}$ and a real
Hadamard matrix at $4br^{2^j}$ for all $j\ge0$. The initial symmetric
quaternary matrix at $(r-1)/2$ is required once. [Paley's construction](https://doi.org/10.1002/sapm1933121311)

## Counts in intervals

Fix an eligible $b$ and $0<\delta<13/30$. Uniformly for
$X^{17/30+\delta}\le D\le X$, the number of **distinct odd indices**
$m=bp$ in $(X,X+D]$ obtained from primes in the progression above is

$$
 (1+o(1))\frac{D}{b\,\varphi(2Q)\log X}.
$$

Indeed, put $x=X/b$ and $d=D/b$. The modulus $2Q=X^{o(1)}$ is a
power of the fixed prime two. For large $X$ we have
$d/\varphi(2Q)\ge x^{17/30+\delta/2}$. Corollary 1.5 of Chen, Gupta
and Li gives the progression's von Mangoldt sum as
$(1+o(1))d/\varphi(2Q)$. All prime powers of exponent at least two
up to $2x$ together contribute $O(\sqrt{x}\log^2 x)$, and
$\log p=(1+o(1))\log X$ uniformly on this interval. Multiplication
by $b$ is injective. The counts can also be added for any fixed finite
set of distinct eligible multipliers, since eventually every participating $p$ is
larger than every $b$, so $bp=b'p'$ forces $p=p'$ and $b=b'$.
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem5)

The opposite progression gives prime squares in a different residue
class. For a large $Y$ set
$Q_2=2^{\lceil\exp(C\sqrt{1+\log\log(12Y^2)})\rceil}$.
For each prime $Y<p\le2Y$ with $p\equiv-1\pmod{Q_2}$, let $r=p^2$.
Since $(r-1)/2=(p+1)(p-1)/2$, its two-adic valuation is at least
$\log_2 Q_2$ and its odd part is at most $2Y^2$. The symmetric order
theorem supplies a real symmetric input here. Thus there is a
symmetric $H(4p^2)$, and each eligible $b$ gives $H(4bp^2)$. The
same prime count in the class $-1$ yields
$(1+o(1))Y/(\varphi(Q_2)\log Y)$ distinct such $p$ in $(Y,2Y]$.
These primes lie in $15\bmod16$ for large $Y$. The Jacobi-sum
construction of Leung, Ma and Schmidt has a different hypothesis,
$p\equiv7\pmod{16}$, and gives regular matrices.
[Leung, Ma and Schmidt, Theorem 20](https://personal.ntu.edu.sg/bernhard/Publications/pub/NewHadamard.pdf#page=14)

Only an $O_b(1/\log X)$ proportion of the orders $4bp$ counted here
can arise directly from either Paley construction. That would require
$kbp-1$ to be a prime power with $k=2$ or $4$. For prime values,
write $p=2Qj+1$. The two forms $2Qj+1$ and $kb(2Qj+1)-1$ have
leading coefficients whose product times their absolute determinant is
$kb(2Q)^3$. Its prime divisors are fixed. Translating the $j$ interval
preserves the determinant. The upper-bound sieve for two linear forms
therefore gives $O_b(L/\log^2 L)$ choices in an interval of length
$L=d/(2Q)+O(1)$, with $\log L\asymp\log X$. Higher powers contribute
at most $O_b(\sqrt X\log X)$ further choices. These counts concern
direct Paley I and II. Other constructions can cover the same orders.
[Ford, sieve notes, Theorem 2.5](https://ford126.web.illinois.edu/sieve2023.pdf#page=19)

There are also short clusters entirely outside direct Paley I and II.
Fix $K\ge2$ and choose four distinct odd primes not dividing $2b$.
For two of them impose $2bp\equiv1$ and for the other two impose
$4bp\equiv1$, in each case modulo the chosen prime. Together with
$p\equiv1\pmod{2Q}$ these fix a reduced class modulo
$R=2Q\prod_{i=1}^4\ell_i$. The product of the distinct prime factors
of $R$ is fixed and $\log R/\log X=o(1)$. Baker and Zhao's Theorem 2
therefore gives $K$ primes in that class in $(X/b,2X/b]$ whose
diameter is $O_{b,K}(Q)$. Both $2bp-1$ and $4bp-1$ have two distinct
prime divisors. Hence the corresponding $4bp$ are $K$ distinct
Hadamard orders in $(4X,8X]$ with the same diameter bound. This
asserts one short cluster per dyadic interval. Coverage of every
individual large order $4m$ with $m$ odd remains open.
[Baker and Zhao, Theorem 2](https://arxiv.org/pdf/1412.0574#page=2)

## Prime indices from the short-interval paper

Fix an integer \(k\ge1\), \(\epsilon>0\), and \(0<\delta<13/30\).
For every sufficiently large \(X\) and every \(H\) with
\(X^{17/30+\delta}\le H\le X\), at least
\[
                    \frac{H}{\log X\,(\log^{(k)}X)^\epsilon}
\]
primes \(p\in(X,X+H]\) give real Hadamard matrices of order \(4p\).
The same lower bound holds for symmetric real Hadamard matrices.
Here \(\log X\) in the prime count is natural, \(\log^{(k)}\) is the
\(k\)-fold base-two logarithm, and \(\log^*\) counts base-two
logarithms until the result is at most two.

For the ordinary construction take \(E=\max(2,\lceil C3^{\log^*(2X)}\rceil)\)
and \(Q=2^E\). Choose the absolute constant \(C\) so that \(E\) suffices
for every odd part through \(2X\). If \(p\equiv1\pmod Q\), then
\(v_2(p-1)\ge E\), and doubling at the odd part gives a matrix of
order \(p-1\). Miyamoto's first theorem now gives order \(4p\).
[Three-width bound for ordinary orders](friable_packet_orders.md#three-recursive-widths-with-a-proportional-length-allowance)
· [Miyamoto (1991)](https://doi.org/10.1016/0097-3165(91)90008-5)

For a proof using a symmetric half-order input take
\[
 E_s=\left\lceil 2^{C_s3^{\log^*(2X)}}\right\rceil,\qquad
 Q_s=2^{E_s+1}.
\]
For a sufficiently large absolute \(C_s\), the symmetric order theorem
makes \(E_s\) sufficient for every odd part through \(2X\). If
\(p\equiv1\pmod{Q_s}\), the half-order \((p-1)/2\) contains at least
\(E_s\) powers of two. Symmetric doubling gives a symmetric matrix of
this half-order. The repeated Williamson block in the construction
above then gives a symmetric matrix of order \(4p\).
With Kumar's block construction, an ordinary half-order input
already suffices, reducing the required modulus to \(2Q\).
[Symmetric order theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex)
· [Symmetric half-order construction](#the-matrix-input-and-its-symmetry)
· [Proof with an ordinary half-order input](#three-consecutive-admissible-orders)

Both moduli grow more slowly than any fixed positive power of
\(\log^{(k)}X\). Indeed, put \(y=\log^{(k+2)}X\). For large \(X\),
\(\log^*(2X)\le k+3+\log^*y\), and \(3^{\log^*y}=o(y)\).
The latter follows, for instance, from
\(\log^*y\le 2+\log_2\log_2 y\) for large \(y\).
Thus \(E_s=2^{o(y)}=o(\log^{(k+1)}X)\), and \(E\) satisfies the same
last bound. In particular, for \(M=Q\) or \(M=Q_s\),
\(\varphi(M)\le(\log^{(k)}X)^{\epsilon/2}\) eventually.

For each of the two progressions the count is
\[
 \#\{X<p\le X+H:p\equiv1\pmod M\}
       =(1+o_\delta(1))\frac{H}{\varphi(M)\log X}.                 \tag{1}
\]
Indeed \(H/\varphi(M)\ge X^{17/30+\delta/2}\), so Corollary 1.5 of
Chen, Gupta and Li applies to the power of two \(M\). The von Mangoldt
weight of higher prime powers through \(2X\) is \(O(\sqrt X\log^2 X)\),
and \(\log p=\log X+O(1)\) throughout the interval. Removing these
powers and dividing by \(\log X\) gives (1). The bound on \(\varphi(M)\)
above absorbs the relative error and gives the stated lower count for
each construction. The two-linear-form sieve above, with \(b=1\),
shows that only an \(O(1/\log X)\) proportion of the ordinary
progression meets either direct Paley test.
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem5)

One can also compare (1) with all primes when the input \(H(p-1)\)
is restricted to packets built by the two operations and the width-two
seed of the short-interval paper. Even with all widths allowed and
subsequent Walsh doublings, this particular construction reaches a
set of prime indices of relative density zero. To see this, fix
\(V\ge3\). If \(v_2(p-1)<V\), the width \(k\) of a packet contributing
\(p-1=2^j k a\) satisfies \(k<2^V\), and \(j<V\). The fixed-width
count for these rules gives \(O_{V,\eta}(X^\eta)\) candidate packet
lengths \(a\le2X\), for every \(\eta>0\). The other primes satisfy
\(p\equiv1\bmod 2^V\) and make up a fraction tending to
\(1/\varphi(2^V)\) of all primes. Letting \(V\) increase proves the
claim. Formula (1) concerns uniform lower counts and places no
upper bound on prime indices reached by other constructions.
[Fixed-width counting proof](friable_packet_orders.md#what-is-needed-at-exponent-two)

## A fixed progression outside several prime-index constructions

The following is a test of explicit construction formulas. Consider
the reduced residue class
\[
              p\equiv 1266887\pmod {34321980}.
\]
Equivalently, its residues are \(11,2,6,6,13,5,1\) modulo
\(12,5,7,11,17,19,23\), respectively. Every sufficiently large prime
in this class escapes the following tests at the order \(4p\).
The order formulas and their additional hypotheses are listed in
[Egan, Kotsireas, London and Ó Catháin, Tables 3 and 4](https://arxiv.org/html/2610.27175v2#S4).

- Direct Paley I and II require \(4p-1\) or \(2p-1\) to be a prime
  power. Here \(17\cdot19\mid4p-1\) and \(3\cdot11\mid2p-1\).
  This also rules out Turyn's Williamson input \(p=(q+1)/2\), and the
  field condition \(4p-1=q\) for the corresponding Paley blocks.
- Miyamoto I and the Williamson-type Miyamoto II with field order
  \(p\) require \(p\equiv1\bmod4\). Our class has \(p\equiv3\bmod4\).
  Both Yamada formulas of order \(4(q+2)\) require \(q=p-2\) to be
  a prime power, whereas \(3\cdot5\mid p-2\).
- Spence's index \(q^2+q+1\) is either zero or one modulo three,
  whereas \(p\equiv2\bmod3\). Mathon's formula would give
  \(2p-1=q^2(q+2)\). At \(p\equiv6\bmod7\) the left side is four
  modulo seven. The seven possible values on the right, in order
  for \(q=0,\ldots,6\), are \(0,3,2,3,5,0,1\). Seberry–Whiteman's
  formula would give \(2p=5\cdot9^{2j+1}+1\), hence \(p\equiv3\bmod5\),
  whereas our class has \(p\equiv2\bmod5\).
- For binary Golay lengths in the classical family
  \(g=2^a10^b26^c\), the index formulas \(g,\ 2g+1,\ g+g'\)
  cannot produce \(p\). The only odd such \(g\) is one, and
  \(23\mid p-1\); an even \(g\) has all its prime divisors among
  \(2,5,13\). This also handles \(2n+1\) when the base-sequence
  input \(n\) is one of these Golay lengths.
- Formulas whose order is divisible by eight cannot give \(4p\).
  A Kronecker product of two real Hadamard matrices of orders
  greater than one cannot yield \(4p\) for odd prime \(p\):
  a factor of order two would require an order \(2p\), and two
  factors divisible by four give an order divisible by sixteen.
  For the Cooper–Wallis order \(4tw\), primality of \(p=tw\) forces
  \(t=1\) or \(w=1\), so this operation would already need a
  \(T\)-matrix or Williamson-type input of order \(p\).

The prime number theorem in this fixed progression gives
\((1+o(1))X/(\varphi(34321980)\log X)\) such primes in \((X,2X]\).
Shiu's theorem also gives arbitrarily long runs of consecutive
primes all in this same class. A new ingredient of order \(p\), an
independently found base sequence, or a different matrix construction
can still give \(H(4p)\). [Shiu, *Strings of Congruent Primes*](https://doi.org/10.1112/S0024610799007863)

## Three consecutive admissible orders

Write \(E=\max(2,\lceil C3^{\log^*(2X)}\rceil)\), where the constant
from the short-interval paper suffices for all odd parts through
\(2X\), and put \(Q=2^E\). Fix \(0<\delta<13/30\) and
\(X^{17/30+\delta}\le H\le X\). For each prime \(p\in(X,X+H]\) with
\(p\equiv1\bmod Q\), all three orders
\[
                         4(p-1),\qquad 4p,\qquad 4(p+1)
\]
have ordinary Hadamard matrices. In the progression \(p\equiv1\bmod
2Q\) the middle and right matrices can both be chosen symmetric. In
particular this symmetry at the prime index costs only one additional
power of two in the sufficient progression modulus for ordinary
orders. The argument uses Kumar's symmetric refinement of Yamada's
construction with an ordinary input of order \((p-1)/2\).
[Working paper on the dyadic exponent](../../manuscripts/hadamard_orders_in_short_intervals.tex) ·
[Kumar, Theorem A and its block proof](https://github.com/vatskishan03/Hadamard/blob/d885022144ba6bf4efa8315e14871a3736947527/symmetric/PROPUS_WEIGHING.md)

Indeed the divisibility \(Q\mid p-1\) supplies \(H(p-1)\). Doubling
twice gives the left order and Miyamoto gives the middle one. For
the right order take the symmetric Paley conference matrix \(C_p\)
of order \(p+1\), with \(C_p^2=pI\). The symmetric array with block
rows \((C_p+I,C_p-I)\) and \((C_p-I,-C_p-I)\) has sign entries and
square \(2(p+1)I\). Double it symmetrically. When \(2Q\mid p-1\),
we can also construct an ordinary matrix at \((p-1)/2\); Kumar's
theorem applies since \(p\equiv1\bmod8\). It gives the claimed
symmetric middle matrix. Each of these assertions also applies to
prime powers with the same divisibility and size conditions.
[Miyamoto](https://doi.org/10.1016/0097-3165(91)90008-5) ·
[Paley](https://doi.org/10.1002/sapm1933121311)

The number of centers in the specified progression is
\((1+o_\delta(1))H/(\varphi(M)\log X)\), taking \(M=Q\) for the
ordinary triple or \(M=2Q\) for the stronger symmetry assertion.
This is equation (1) above for a power-of-two modulus. Different
prime centers in either progression yield disjoint triples for
large \(X\). If the interval \((X,X+H]\) is instead imposed on the
matrix orders themselves, count primes in
\((X/4+1,(X+H)/4-1]\). This gives the extra factor \(1/4\) in
the main term. The same count with
\(M=2^{1+\lceil 2^{C_s3^{\log^*(2X)}}\rceil}\) makes all three
matrices symmetric. Here the left order follows by symmetric doubling
from a symmetric matrix of order \((p-1)/2\).
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1.Thmtheorem5)

For any fixed odd prime \(p_0\), the three symmetric matrices also
exist at every sufficiently late step of the explicit sequence of
centers \(u_j=p_0^{\,2^j}\). Indeed
\(v_2(u_j-1)=v_2(p_0^2-1)+j-1\) for \(j\ge1\), by repeated
difference of squares. The symmetric exponent required for odd parts
through \(u_j\) is \(o(j)\), since \(j=\log_2\log_2 u_j+O_{p_0}(1)\)
and \(2^{C_s3^{\log^*x}}\) grows more slowly than any fixed iterated
logarithm. Apply the preceding prime-power construction.

The shorter tensor construction gives an explicit improvement in
the progression for three symmetric matrices. Take a common packet
width \(k=2^{\lceil C_0 3^{\log^*(2X)}\rceil}\), with \(C_0\) large
enough that every length through \(2X\) has an exact packet at this
width. For every odd part through \(2X\) the revised proof gives a
symmetric matrix at exponent \(E=4k+8\log_2 k+1\). Thus all three
orders are symmetric for every prime \(p\equiv1\bmod 2^{E+1}\) in
the stated interval. The earlier estimate for this same width took
\(E'=16k+1\). In each such interval the number of prime centers on
the smaller modulus but outside the earlier progression is
\[
 (1+o_\delta(1))\left(2^{-E}-2^{-E'}\right)
                         \frac{H}{\log X}.
\]
Indeed both moduli are powers of two of size \((\log X)^{o(1)}\).
Apply (1) to each of the nested progressions and use
\(2^{E-E'}\to0\). This counts centers outside the earlier sufficient
progression. Other constructions can also give symmetric matrices at
those orders. [Symmetric construction](../../manuscripts/hadamard_orders_in_short_intervals.tex)

### How often the conference test can extend the triple

A fourth order on the right would be \(4(p+2)\). The applicable
Yamada construction at \(p\equiv1\bmod8\) requires a *symmetric
conference matrix* of order \((p+3)/2\). Its order is \(2\bmod4\),
so \((p+1)/2\) must be a sum of two integer squares. This necessary
condition already fails at almost every center counted above. More
precisely, for either \(M=Q\) or \(2Q\), the fraction of the centers
in the stated interval passing this test is
\[
             O_\delta\!\left(\frac{(\log\log X)^2}{\sqrt{\log X}}\right).
\]
The estimate concerns this specific fourth-order construction.
[Yamada's conference construction, Theorem 5](https://www.cambridge.org/core/journals/journal-of-the-australian-mathematical-society/article/some-new-series-of-hadamard-matrices/2CF4B3D949273D45717E6F5FED183827) ·
[Brouwer and Haemers, Theorem 10.4.2](https://aeb.win.tue.nl/2WF02/spectra.pdf#page=166)

The deterministic prime-power centers above behave differently in
this test. Each \(u_j=t^2\) for an odd \(t\) once \(j\ge1\), and
\((u_j+1)/2=((t-1)/2)^2+((t+1)/2)^2\). They all pass the necessary
arithmetic condition. Applying Yamada's theorem there still requires
a conference matrix of order \((u_j+3)/2\).

Here are details of the uniform upper bound. Use natural logarithms,
write \(p=1+Mn\), and put \(Y=(\log X)^2\). First discard candidates
with \(\ell^2\mid(p+1)/2\) for any odd prime \(\ell>Y\). Since \(M\)
is a power of two, each such square selects one class of \(n\bmod
\ell^2\), and \(\ell\le2\sqrt X\). Altogether they contribute
\(O(H/(MY)+\sqrt X)\). Every surviving sum of two squares now
requires \(p\not\equiv-1\bmod\ell\) at the primes \(\ell>Y\) with
\(\ell\equiv3\bmod4\). Indeed such a prime dividing a sum of two
squares divides both entries and hence its square divides the sum.
Primality also excludes \(p\equiv0\bmod\ell\) for every odd prime
\(\ell\le z\), where \(z=\exp(c\log X/\log\log X)\) and \(c>0\)
is sufficiently small. These are distinct forbidden residue
classes for \(n\). Write \(\rho_\ell=2\) at the primes with both
restrictions, and \(\rho_\ell=1\) at the others.

For completeness, truncate inclusion-exclusion after the even term
\(L=2\lceil 50\log\log X\rceil\). The Chinese remainder theorem counts
the intersection for a set of primes \(S\) as its expected contribution
from an interval of length \(H/M\), with error at most
\(\prod_{\ell\in S}\rho_\ell\). The sum of the rounding errors is at
most \((L+1)(2z)^L\le X^{1/4}\) on taking \(c\) small enough.
The truncation error in the independent product of densities is at
most \((\sum_{\ell\le z}\rho_\ell/\ell)^{L+1}/(L+1)!\),
which is \(O((\log X)^{-3})\) by Mertens' theorem and Stirling's
inequality. Bonferroni's upper bound therefore gives at most
\[
 \frac{H}{M}\left(\prod_{3\le\ell\le z,\ \ell\ {\rm prime}}
        (1-\rho_\ell/\ell)+O((\log X)^{-3})\right)+O(X^{1/4})
\]
remaining centers. Mertens' theorem in the two reduced classes
modulo four bounds the product by
\(O((\log z)^{-1}(\log Y/\log z)^{1/2})\).
This is \(O((\log\log X)^2/(\log X)^{3/2})\). The discarded-square
count and rounding error are smaller on the stated range of \(H\),
as \(M=X^{o(1)}\). Dividing by the prime-center count proves the estimate.

## Prime-centered triples in almost every large residue class

Fix a power of two \(T=T(X)\) from the table. Write
\(E_o=\max(2,\lceil C3^{\log^*(2X)}\rceil)\) for the ordinary
exponent above. For the symmetric exponent take
\(E_s=4k+8\log_2 k+1\), where \(k=2^{\lceil C_0 3^{\log^*(2X)}\rceil}\)
is the common packet width through \(2X\).

| Progression modulus \(T\) | Matrices at \(4(p-1),4p,4(p+1)\) for \(p\equiv1\bmod T\) |
|---|---|
| \(2^{E_o}\) | All three exist. The right matrix is symmetric. |
| \(2^{E_o+1}\) | The middle and right matrices are symmetric. |
| \(2^{\max(E_o+1,E_s-2)}\) | All three matrices are symmetric. |

For the last row, \(v_2(4(p-1))\ge E_s\) gives the symmetric left
matrix directly, since its odd part is at most \(2X\).
The ordinary matrix at \((p-1)/2\) supplies Kumar's symmetric middle
matrix, and Paley supplies the symmetric right matrix. This saves a
factor of eight in the sufficient modulus \(2^{E_s+1}\) above for
large \(X\). Each of the three moduli satisfies \(T=(\log X)^{o(1)}\).
[Triple constructions](#three-consecutive-admissible-orders) ·
[Symmetric exponent](../../manuscripts/hadamard_orders_in_short_intervals.tex)

Let \(L=L(X)\to\infty\), with \(L\le\log X\), and put
\[
 Y=X/T,\qquad Q=\frac{Y}{L\log X}.
\]
Choose a pair \((D,a)\) uniformly among the odd \(D\in[Q,2Q]\)
and the reduced residues \(a\bmod D\), with each pair having equal weight.
Except for a proportion \(O(L^{-1/2})\) of the pairs, the number of
prime centers \(p\in(X,2X]\) with \(p\equiv1\bmod T\) and
\(p\equiv a\bmod D\) is
\[
 \left(1+O(L^{-1/4})\right)
                  \frac{X}{\varphi(T)\varphi(D)\log X}.             \tag{2}
\]
In particular, almost every such pair receives \(\gg L\) disjoint
triples of Hadamard orders, with the symmetry in the table. The
congruence modulo \(D\) prescribes the center index of each triple.

To prove (2), give the integer \(u\) weight \(w_u=\log p\) when
\(p=1+Tu\) is a prime in \((X,2X]\), and zero otherwise. The weights
are supported on an interval of length \(Y+O(1)\). Write
\(K=X/\varphi(T)=2Y\), \(e(t)=\exp(2\pi it)\), and
\(S(t)=\sum_u w_u e(tu)\). For each odd \(D\in[Q,2Q]\), compare the
observed mass \(W_D(b)=\sum_{u\equiv b\bmod D} w_u\) with the predicted
mass \(F_D(b)=K\,\mathbf1_{(1+Tb,D)=1}/\varphi(D)\).

At a reduced frequency \(h/d\) with \(d\mid D\), the Fourier
coefficient of \(F_D\) is
\[
 M_d(h)=K e(-h\bar T/d)\,\frac{\mu(d)}{\varphi(d)},
\]
where \(\bar T\) is the inverse of \(T\bmod d\), \(\mu\) is the
Möbius function and \(M_1(0)=K\). Indeed, the units modulo \(D\)
cover each unit modulo \(d\) exactly \(\varphi(D)/\varphi(d)\) times.
Changing variables from \(b\) to \(1+Tb\) leaves a Ramanujan sum
at numerator \(h\bar T\), coprime to \(d\).
Parseval's identity gives each frequency a factor \(1/D\). Across
all these \(D\), a fixed reduced denominator \(d\le2Q\) therefore
has weight at most \((Q/d+1)/Q\le3/d\). Consequently
\[
 V:=\sum_D\sum_{b\bmod D}|W_D(b)-F_D(b)|^2
 \ll\sum_{\substack{d\le2Q\\d\ \mathrm{odd}}}\frac1d
       \sum_{h\bmod d}^{*}|S(h/d)-M_d(h)|^2 .                       \tag{3}
\]
The star means that each fraction is in lowest terms.

For \(d\le B=(\log X)^6\), group the primes in \(S(h/d)\) by their
classes modulo \(Td\). Siegel–Walfisz at \(X\) and \(2X\) gives
\(S(h/d)=M_d(h)+O_A(Y/(\log X)^A)\) for any fixed \(A\), uniformly
in \(h,d\). Here \(Td\le(\log X)^7\) eventually. One may take a larger
logarithmic saving in each progression before summing at most \(d\)
errors and removing higher prime powers. The same estimate at frequency
zero gives \(\sum_u |w_u|^2\le\log(2X)S(0)\ll Y\log X\). Taking \(A=6\)
in (3) makes the small-denominator contribution \(O(Y^2/(\log X)^6)\).
[Thorner and Zaman, §1.2, Siegel–Walfisz theorem](https://arxiv.org/html/2108.10878#S1.SS2)

For \(R<d\le2R\), the distinct reduced fractions have circular
spacing at least \(1/(4R^2)\). The additive large sieve bounds the
sum of \(|S(h/d)|^2/d\) on this range by
\(\ll(Y/R+R)\sum_u|w_u|^2\). Summing over dyadic \(R\) from \(B\)
to \(2Q\) gives \(\ll(Y/B+Q)Y\log X\ll QY\log X\).
The terms \(|M_d(h)|^2/d\) for \(d>B\) sum to at most
\(K^2\sum_{d>B}1/(d\varphi(d))\ll K^2/\sqrt B\), using
\(\varphi(d)\ge\sqrt{d/2}\). Since \(L\le\log X\), (3) now gives
\(V\ll QY\log X\).
[Montgomery and Vaughan, *The large sieve*, Theorem 1](https://doi.org/10.1112/S0025579300004708)

There are \(\asymp Q^2\) admissible pairs by the elementary average of
\(\varphi(D)\) over odd \(D\) (expand \(\varphi(D)/D=\sum_{j\mid D}\mu(j)/j\)).
The class \(a\) corresponds to \(b=\bar T(a-1)\bmod D\) and has
predicted mass \(K/\varphi(D)\ge K/(2Q)\). Hence the mean squared
relative error over the pairs is \(O(V/K^2)=O(1/L)\). Chebyshev's
inequality gives relative error at most \(L^{-1/4}\) outside a set of
proportion \(O(L^{-1/2})\). Finally, each prime weight is
\(\log X+O(1)\), proving (2).
