# Consecutive even multipliers and a positive proportion of odd multipliers

For every \(\epsilon>0\) and all sufficiently large even \(m\), every
even \(u\ge 3m+C_\epsilon m^{17/30+\epsilon}\) admits an odd integer
matrix \(M\) of order \(4m\) satisfying \(MM^{\mathsf T}=4uI\).
For odd \(m\), every fixed interval \([am,bm]\) with \(3<a<b\)
contains at least \(c_{a,b}m\) distinct such odd multipliers for all
sufficiently large \(m\).
This is positivity of the individual two-sided checkerboard coefficient.
The ordinary Hadamard multiplier is \(m\).
[Checkerboard coefficient](theta_checkerboard_similitudes.md) ·
[Williamson dilation and short-interval prime bound](theta_linear_multiplier.md)

## A doubling with an additive change of multiplier

Suppose \(A\) is an odd square matrix with Gram \(4vI\), and \(C\) is
an integral matrix of the same size with \(CC^{\mathsf T}=jI\) and
\(AC=CA\). Direct multiplication gives
\[
 W=\begin{pmatrix}A&2C\\-2C^{\mathsf T}&A^{\mathsf T}\end{pmatrix},
 \qquad WW^{\mathsf T}=4(v+j)I.
\]
Multiplying \(W\) on the right by \(H_2\otimes I\) yields an odd
matrix, since each entry is a sum or difference of an odd and an even
integer. Its multiplier is \(2(v+j)\).

Take the Williamson dilation \(A\) at an odd parameter \(m_0\),
with multiplier \(9r\). In the construction of \(A\) choose the
complementary block \(Q_0\) as **right** quaternion multiplication.
For every \(j\ge0\), this \(A\) commutes with an integral \(C\) of
norm \(j\). To see this, let \(t=i+j_{\mathbb H}+k\) be the pure
quaternion used in the triple groups, with imaginary basis
\(i,j_{\mathbb H},k\). Given a quaternion \(z\) of norm \(j\),
act on each singleton by left multiplication by \(z\) and on each
copy of a triple by left multiplication by \(tzt^{-1}\). These
operators intertwine the embedding \(E\) with left multiplication by
\(z\) on the source. The same holds for their transposes by replacing
\(z\) with its conjugate. The block operator therefore commutes with
\(EHE^{\mathsf T}\), since \(H\) consists of right multiplications.
It commutes with \(Q\) since left and right multiplications commute,
and with \(I-EE^{\mathsf T}\) because it acts identically on each
copy within a group.

Conjugation by \(t\) fixes the scalar part of \(z\) and sends its
imaginary vector \(b\) to
\(-b+2(b_1+b_2+b_3)(1,1,1)/3\). We can choose an integral
four-square representation of \(j\) with \(b_1+b_2+b_3=0\bmod3\).
Indeed, choose the scalar coordinate so that zero, two or three
nonmultiples of three remain in the other three coordinates.
If exactly one of the four is a nonmultiple, take it as scalar.
If exactly two are nonmultiples, take a multiple as scalar. The
other counts pose no restriction. Give two nonzero residues opposite
signs, or three nonzero residues the same sign. This also treats
\(j=0\). Thus both kinds of blocks of \(C\) are integral.

## The dyadic factor

Write \(m=2^s m_0\) with \(m_0\) odd and \(s\ge1\).
Take the tensor product of \(A\) with the Sylvester matrix of order
\(2^{s-1}\), and of \(C\) with the identity of that order.
The products still commute. Doubling gives *every* even
\[
                         u\ge 2^s\,9r.
\]
For \(m_0\) sufficiently large, \(9r\le3m_0+
O_\eta(m_0^{17/30+\eta})\) for every \(\eta>0\).

When \(16\mid m\) and an ordinary Hadamard matrix of order \(4m/16\)
exists, every even \(u\ge m\) already occurs. Start with that matrix
and double four times with scalar blocks \(C=x_iI\). The final
multipliers are
\[
 u=m+2(x_4^2+2x_3^2+4x_2^2+8x_1^2).
\]
The diagonal form in parentheses represents every integer from 1 to
15 by its binary digits and therefore every nonnegative integer by
the fifteen theorem. [Conway, *The Sensual (Quadratic) Form*, pp. 141–142](https://www.maths.ed.ac.uk/~v1ranick/papers/conwaysens.pdf)

Outside this dyadic case, the [dyadic Hadamard existence bound](symmetric_hadamard_orders.md)
gives \(m_0\to\infty\) and \(2^s=m_0^{o(1)}\) as \(m\to\infty\).
Indeed it supplies the needed smaller Hadamard matrix as soon as
\(s\ge4+O(\log m_0/\log\log m_0)\), with bounded \(m_0\) handled by
its fixed existence bound. Taking \(\eta<\epsilon\) absorbs the
factor \(2^s\) into the error in the stated threshold.

## Odd multipliers in a fixed-ratio interval

Turyn's Williamson matrices can be taken with two equal symmetric
coefficient matrices among the four, as in Spence's description.
Write \(z\) for the difference of the corresponding two quaternion
basis elements, so \(\|z\|^2=2\). On each group let \(Z\) denote
right multiplication by \(z\). At the source,
\(HZ^{\mathsf T}+ZH^{\mathsf T}=0\). Indeed the two terms in
block \((i,j)\) equal \(2\langle h_{ij},z\rangle I_4=0\), using
\(h_{ji}=h_{ij}\) for its quaternion coefficients.
[Spence, p. 254](https://doi.org/10.1017/S1446788700020255)

Choose the complementary right quaternion of norm \(r\) perpendicular
to \(z\). This requires \(r=x^2+y^2+2w^2\). Since \(r\) is odd,
the three-square theorem represents \(2r\) by two odd squares
\(h^2,\ell^2\) and an even square \(4w^2\). Set
\(x=(h+\ell)/2,\ y=(h-\ell)/2\).
Right multiplication by \(z\) intertwines the embeddings on the
source and target, as they use left multiplications. The resulting
dilation \(A\) therefore satisfies \(AZ^{\mathsf T}+ZA^{\mathsf T}=0\)
on both its invariant pieces. For every integer \(s\), the odd matrix
\(A+2sZ\) has multiplier
\[
              u=9r+2s^2=\tfrac92(q+1)+2s^2 .
\]

Fix \(3<a<b\). Choose fixed positive intervals for \(q/m,s/\sqrt m\)
such that \(2/3<q/m<2\) and all the resulting \(u/m\) lie strictly
between \(a\) and \(b\) for large \(m\). Such intervals exist by
first taking \(q/m\) close to \(2/3\) and then choosing
\(2s^2/m\) to reach the middle of the desired interval.
Choose primes \(q\equiv1\bmod4\) and positive integers \(s\) in those
intervals, with \(s\) optionally restricted to a fixed class modulo
nine. The prime number theorem in a fixed progression gives
\(\gg_{a,b} m^{3/2}/\log m\) pairs.

Two pairs producing the same \(u\) have prime difference
\(h=4(s'^2-s^2)/9\). Pairs with \(s=s'\) contribute only the
diagonal. For \(s\ne s'\) giving an integer \(h\), the Selberg sieve
bounds the number of prime pairs by
\[
 \ll_{a,b}\frac{m}{\log^2m}W(|h|),\qquad
 W(d)=\prod_{\ell\mid d,\ \ell>2\ {\rm prime}}
                      \frac{\ell-1}{\ell-2}.
\]
Here \(|h|\ll_{a,b}m\), and both primes are comparable to \(m\).
For uniformity in \(h\), apply the Selberg upper-bound sieve with
level \(D=m^{1/3}\). The number of forbidden classes modulo \(\ell\)
is \(\nu(\ell)=1\) if \(\ell\mid h\) and 2 otherwise. Since \(h\)
is even, \(\nu(\ell)<\ell\) at every prime. The interval count has
remainder at most \(2^{\omega(d)}\) for squarefree \(d\), by the Chinese
remainder theorem. The total sieve error is
\(\ll\sum_{d\le D}6^{\omega(d)}\ll D(1+\log D)^5\), by comparison
with the sixfold divisor function. For the denominator of the main
term, restrict to primes \(\ell\le D^\delta\). At least half the
weight of the product \(\prod_\ell(1-\nu(\ell)/\ell)^{-1}\) lies on
products \(d\le\sqrt D\) when \(\delta>0\) is a sufficiently small
absolute constant. Indeed the mean of \(\log d\) in its squarefree
expansion is \(\sum_\ell\nu(\ell)\log\ell/\ell\le
2\delta\log D+O(1)\). Markov's inequality gives the claim.
Mertens' theorem bounds this product below by
\(\gg \log^2 D/W(|h|)\), proving the displayed uniform sieve bound.
Finally \(W(|h|)\le W(|s'-s|)W(s'+s)\).
[Koukoulopoulos, *The Distribution of Prime Numbers*, Theorem 21.1](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf)

For \(T\ge1\), \(\sum_{d\le T}W(d)^2\ll T\): expand the product in
squarefree divisors and use
\(\prod_{\ell>2}(1+(W(\ell)^2-1)/\ell)<\infty\).
There are \(O_{a,b}(\sqrt m)\) pairs \(s,s'\) with a given nonzero
difference or a given sum. Cauchy–Schwarz therefore bounds
\(\sum_{s\ne s'}W(|s'-s|)W(s'+s)\) by \(O_{a,b}(m)\). The total
number of collisions, including the diagonal, is
\(O_{a,b}(m^2/\log^2m)\). Applying Cauchy–Schwarz to the number of
pairs per multiplier gives the claimed \(c_{a,b}m\) distinct values.
Since \(u\equiv2s^2\bmod9\), restricting \(s\) in turn proves
the same positive-proportion conclusion in *each* of the classes
\(0,2,5,8\bmod9\).
