# Sparse Gram matrices with the four sequence margins imposed

Let \(u\equiv1\pmod4\). For every \(\varepsilon>0\) and all sufficiently
large \(u\), there are real Goethals–Seidel sign matrices of both orders
\(n=4u\) and \(n=8u\) for which the probability that a uniform pair of
distinct rows has nonzero inner product satisfies
\[
                         p\ll_\varepsilon n^{-1/3+\varepsilon}.
\]
The column probability is the same. In both cases the four sequence
sums have squared norm \(n\). At order \(8u\) the correlation at the
half-period is also zero. These are the conditions under which each
row of a failed matrix has at least four failed partners.
[Four-partner inequality](gram_pair_threshold.md#a-sampler-with-at-least-four-partners-on-every-failure)

A subsequent [alternating construction](alternating_bulk_pair_probability.md)
proves \(O(n^{-1/2})\) with the same margins at every sufficiently
large admissible order.

## A four-square representation with prescribed divisibility

Choose \(0<\delta<\min(1/12,\varepsilon/2)\), let \(k\) be the
largest power of two at most \(u^{1/6-\delta}\), and put \(b=k^2\).
We need
\[
             u=x^2+y^2+b(r^2+s^2),\qquad r,s\in2\mathbb Z.       \tag{1}
\]
Apply Sardari's strong approximation theorem to the fixed form
\(F(X)=X_1^2+X_2^2+X_3^2+X_4^2\), with modulus \(2k\) and a fixed
real ball on the unit sphere. In four variables the theorem applies to
odd targets coprime to the discriminant once \(u\gg_\eta (2k)^{6+\eta}\),
provided the specified class lifts at every prime. The four-square
discriminant has no odd prime factor. Choose \(\eta>0\) with
\((1/6-\delta)(6+\eta)<1\), so the size hypothesis holds throughout
our range. [Sardari, Theorem 1.2](https://arxiv.org/pdf/1510.00462#page=2)
· [Goren and Love, Remark 2.10, on the discriminant hypothesis](https://doi.org/10.4153/S0008414X24000592)

At \(2\) take \(X_3=X_4=0\). Set \(X_2=0\) for \(u\equiv1\pmod8\)
and \(X_2=2\) for \(u\equiv5\pmod8\). Then \(u-X_2^2\) is a unit
congruent to one modulo eight and has a square root in \(\mathbb Z_2\).
Use the reduction of this solution modulo \(2k\) as the prescribed
class. At an odd prime \(p\) there is no congruence restriction.
Choose \(X_3=1,\ X_4=0\) modulo \(p\). The sets of squares and of
\(u-1\) minus a square in \(\mathbb F_p\) each have \((p+1)/2\)
elements, so \(X_1^2+X_2^2=u-1\) is soluble there. The derivative in
\(X_3\) is a unit and gives a lift to \(\mathbb Z_p\). All these local
solutions are primitive. Sardari now gives an integral solution with
\(2k\mid X_3,X_4\). Taking \(r=X_3/k,\ s=X_4/k\) gives (1).

## Four words of length \(u\)

Use a binary Golay pair \(G(z)=(P(z),Q(z))^{\mathsf T}\) of length
\(b=k^2\) with \(G(1)=(k,k)^{\mathsf T}\) and \(G^*G=2b\), where
the star transposes and replaces \(z\) by \(z^{-1}\). Starting with
\((1,1)\), a doubling step takes \((P,Q)\) to
\((P+z^\ell Q,P-z^\ell Q)\) at length \(2\ell\). It doubles the
constant squared norm. Two steps multiply both sequence sums by two,
which proves the two properties at every required length.

Let \(L\) be the largest integer at most \((u-\sqrt{2u})/b\)
congruent to \(r+s\pmod4\), and write \(W=u-bL\). Then
\[
       \sqrt{2u}\le W<\sqrt{2u}+4b,\qquad
       |r|+|s|\le\sqrt{2u/b}\le L
\]
for all sufficiently large \(u\), since \(L\sim u/b\) and \(u/b\to\infty\).
Let \(J=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)\).
Take a palindrome of \(L\) matrices from \(\{I,-I,J,-J\}\) with
sum \(rI+sJ\). To obtain its first half, start with \(|r|/2\) copies
of \(\operatorname{sgn}(r)I\) and \(|s|/2\) copies of
\(\operatorname{sgn}(s)J\), omitting a term when its coefficient is
zero. Fill the half with cancelling pairs. There is room, and the
number of places to fill is even because \(L\equiv |r|+|s|\pmod4\).
Append the first half in reverse order.

Write the matrix polynomial of this palindrome as
\(R(t)=A(t)I+B(t)J\). The two scalar polynomials are reciprocal about
the same midpoint. Hence \(A^*B=B^*A\), and
\[
       R^*R=(A^*A+B^*B)I.
\]
The coefficients of \(U(z)=R(z^b)G(z)\) are sign pairs, since each
copy of \(G\) undergoes a signed permutation. In the first \(bL\)
positions use the four-sign column \((U_1,U_1,U_2,U_2)\). Its vector
of sequence sums is \((c,c,d,d)\), where
\((c,d)^{\mathsf T}=(rI+sJ)(k,k)^{\mathsf T}\) and
\(c^2+d^2=2b(r^2+s^2)\).

In the remaining \(W\) positions use columns \((H,-H,K,-K)\),
where \(H,K\) are sign words with sums \(x+y,\ x-y\), respectively.
Both sums are odd by (1), and \(W\) is odd. Their absolute values
are at most \(\sqrt{2(x^2+y^2)}\le\sqrt{2u}\le W\), so both words
exist. The two parts occupy perpendicular planes in \(\mathbb R^4\).
If \(a\) is the vector of sums of the four completed words, then
\[
        \|a\|^2=2(c^2+d^2)+2\big((x+y)^2+(x-y)^2\big)=4u.       \tag{2}
\]

Write \(v_0,\ldots,v_{u-1}\) for the completed columns and
\(T(t)=\sum_{j=0}^{u-1-t}v_j\cdot v_{j+t}\) for their aperiodic
correlation at \(0\le t<u\). Perpendicularity kills every term
between the two parts. Within the first part the generating polynomial
is \(2U^*U=4b(A^*A+B^*B)(z^b)\). The final part has length \(W\).
Consequently the positive support of \(T\) lies in
\[
            \{b,2b,\ldots,(L-1)b\}\ \cup\ \{1,\ldots,W-1\}.    \tag{3}
\]

## Passing to the two orders

At length \(u\), a nonzero cyclic displacement \(t\) has correlation
\(T(t)+T(u-t)\). Its support therefore has size at most
\(2(L+W-2)\). The four sequence sums satisfy (2).

For length \(2u\), append \(\mathcal Jv_0,\ldots,\mathcal Jv_{u-1}\)
to the original columns, where \(\mathcal J=\operatorname{diag}(J,J)\).
Their full sum is \((I+\mathcal J)a\), of squared norm \(8u\) by (2).
The half-period correlation vanishes because \(v\cdot\mathcal Jv=0\).
For \(1\le t<u\) both within-half sums equal \(T(t)\). The two
crossing sums cancel term by term since \(\mathcal J^{\mathsf T}=-\mathcal J\).
Thus the cyclic correlations at \(t\) and \(2u-t\) both equal \(2T(t)\).
Again at most \(2(L+W-2)\) nonzero displacements can fail.

In the Goethals–Seidel matrix each row and each column has one failed
partner per nonzero cyclic displacement with nonzero correlation.
Since \(b\asymp u^{1/3-2\delta}\), in either order
\[
      (n-1)p\le 2(L+W-2)
          \ll u/b+\sqrt u+b \ll u^{2/3+2\delta}.
\]
This proves the stated bound. One may randomize the order of the
rotations in the first half of the palindrome and the positions of
the prescribed signs in the final words. Every outcome obeys the same
bound. To force a Hadamard matrix by the four-partner inequality one
would still need an expected degree strictly below four.
[Goethals–Seidel Gram identity](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group)

## Full rank and the density of the orders covered by the estimate

One can choose the reserve words so that the matrices are nonsingular.
Write \(j=(W+x+y)/2\), \(k'=(W+x-y)/2\). Both lie strictly between
zero and \(W\): equality in \(|x\pm y|\le\sqrt{2u}\) would require
\(|x|=|y|\), whereas \(x,y\) have opposite parity. For the first word
take \(j\) plus signs followed by minus signs. For the second take
\(k'\) plus signs followed by minus signs, then interchange the
adjacent signs on the boundary. Their margins are unchanged.

For the first polynomial \(H\),
\((1-z)H(z)=1-2z^j+z^W\). At a unit-circle root \(\zeta\ne1\)
equality in the triangle inequality forces \(\zeta^j=\zeta^W=1\).
At such a \(\zeta\), vanishing of the second polynomial would require
\(1=\zeta^{k'-1}(1-\zeta+\zeta^2)\), by substituting the boundary
interchange in its geometric sum. Thus \(|2\Re\zeta-1|=1\), forcing
\(\zeta=1\) or \(\pm i\); odd \(W\) excludes the latter. At 1 both
margins are odd. The reserve words have no common unit-circle root.
The full sum of squared moduli is strictly positive there because the
bulk and reserve planes are perpendicular. Sampling it on \(u\)-th
roots gives the Gram eigenvalues for the first array. The second
array samples twice the same polynomial on \(2u\)-th roots, by its
aperiodic correlation identity. This gives full rank at both orders.

More generally write \(n=2^j4u\) with \(u\) odd and \(u\equiv1\pmod4\).
Tensor the order-\(4u\) matrix with the Walsh matrix of order \(2^j\).
The number \(d\) of failed partners per row or column is unchanged:
the second tensor labels must agree for their inner product to be
nonzero. In particular \(d=0\) or \(d\ge4\) at the new order, and
\(p=d/(n-1)\ll_\varepsilon n^{-1/3+\varepsilon}\) uniformly in \(j\),
since \(d\ll_\varepsilon u^{2/3+\varepsilon}\).
For the bounded \(u\) below the arithmetic theorem's onset, use the
[margin feasibility proof](gram_pair_threshold.md#a-sampler-with-at-least-four-partners-on-every-failure);
their degrees are bounded and the same tensor argument applies.
The rank assertion above concerns sufficiently large \(u\).
The tensor argument transports the degree gap without requiring a
cyclic presentation of the enlarged matrix.

Among multiples of four, the condition on the odd part has natural
density \(1/2\). Indeed the integers \(n/4\) with valuation \(j\)
and odd part \(1\bmod4\) are a single class modulo \(2^{j+2}\).
Summing \(2^{-j-2}\) gives \(1/2\), and the tail beyond valuation
\(J\) has upper density at most \(2^{-J}\). This is the density
where the pair estimate and the four-partner gap hold together.
Hadamard existence on those orders would require the stronger
probability estimate above.
