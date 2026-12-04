# Completing four cyclic words by their ordinary sums

Fix an odd integer \(m\ge3\), let \(J=1+X+\cdots+X^{m-1}\), and put
\[
 R=\mathbb Z[X]/(X^m-1),\qquad A=\mathbb Z[X]/(J).
\]
Both rings have the involution \(X^*=X^{-1}\). Evaluation at one on
\(A\) takes values in \(\mathbb Z/m\mathbb Z\), since \(J(1)=m\).
Denote this map by \(\epsilon\). The nontrivial \(m\)-th roots see
exactly the component \(A\).

**Criterion.** Suppose \(y\in A^4\) satisfies \(\sum_i y_i y_i^*=m\).
Among odd integers representing \(2\epsilon(y_i)\pmod m\), let \(g_i\)
have least absolute value. At a tie either choice works. If
\[
                         \sum_i g_i^2<12m,                         \tag{1}
\]
then four length-\(m\) sign words have joint periodic autocorrelation
\(4m\) at zero and zero elsewhere. Their circulants give a real
Hadamard matrix of order \(4m\) by the Goethals–Seidel array.
Conversely any such four words give a vector satisfying (1). The
four-circulant construction is the scope of the equivalence.
[Four circulants and the Goethals–Seidel array](cyclic_rational_norm_completion.md)

## The integer lift and the gap

The map \(R\longrightarrow\mathbb Z\times A\) taking a polynomial to
its ordinary sum and its class modulo \(J\) is injective. Its image
consists of all pairs \((a,b)\) with \(a\equiv\epsilon(b)\pmod m\).
Indeed, the kernel of \(R\to A\) is \(\mathbb ZJ\), since \(XJ=J\).
Adding \(kJ\) changes the sum by \(km\) and gives exactly the
allowed choices.

Choose integer lifts \(\widetilde y_i\in R\). Lift \(2y_i\) with
ordinary sum \(g_i\) by taking
\[
         S_i=2\widetilde y_i+
                 \frac{g_i-2\widetilde y_i(1)}m J .
\]
The fraction is an odd integer. Thus every coefficient of \(S_i\)
in the basis \(1,X,\ldots,X^{m-1}\) is odd. At the nontrivial
characters the four streams have total power \(4m\). The preceding
description of the kernel and evaluation at one give
\[
    \sum_i S_i S_i^*=4m+kJ,\qquad
    k=\frac{\sum_i g_i^2-4m}{m}.
    \tag{2}
\]
The constant coefficient on the left is the sum of the squares of all
\(4m\) odd entries. Hence \(k\ge0\). Each odd square is one modulo
eight, so in fact \(k\in8\mathbb Z\). A second way to see the gap is
to compare the ordinary sums in (2) modulo eight, using odd \(m\).

If (1) holds, then \(k<8\), so \(k=0\). Equality in the constant
coefficient bound forces every entry to be \(1\) or \(-1\).
The full identity (2) then gives the desired sign words. At the first
possible positive value \(k=8\), exactly one of the \(4m\) coefficients
is \(3\) or \(-3\) and all others are signs. Indeed each magnitude
\(3\) contributes eight in excess of one, and the next magnitude \(5\)
contributes twenty-four. This observation does not provide a repair
of the exceptional coefficient.

Conversely, given four sign words \(S_i\) with Gram identity \(4m\)
in \(R\), take \(y_i\) to be the class of \((S_i-J)/2\) in \(A\).
They have norm sum \(m\). Division by four here is valid because
\(A\) is torsion free. The ordinary sums \(S_i(1)\) are odd
representatives of \(2\epsilon(y_i)\), with total squared length \(4m\).
Using the least-absolute odd representatives cannot increase it.
This proves the converse.

The integer norm equation in \(A^4\) alone has solutions at every
index because any ordinary four-square vector for \(m\) gives one. However its
entries have absolute value at most \(\sqrt m\), so the odd residues lifted
from their doubles have magnitude at least \(m-2\sqrt m\). For large
\(m\) this source misses (1).

## How many residues can succeed?

For \(m>16\), the exact list of successful residues \(2\epsilon(y)\)
allowed by (2) consists of the reductions of odd four-square vectors
of squared length \(4m\). Each such vector has coordinates of magnitude
at most \(2\sqrt m\). The difference of any two corresponding
coordinates is less than \(m\), so the reductions are distinct.
Here the list describes the arithmetic target. Existence of a vector
\(y\) above one of its residues is the remaining condition.

There are exactly \(16\sigma(m)\) target residues, where
\(\sigma(m)=\sum_{d\mid m}d\). Jacobi's four-square formula gives
\(24\sigma(m)\) representations of \(4m\) and \(8\sigma(m)\) of
\(m\). Each representation of \(4m\) is either all odd or all even
by reduction modulo four. The even ones are precisely the doubled
representations of \(m\). Subtraction gives the count.
[NIST, Jacobi's four-square formula](https://dlmf.nist.gov/27.13)

## Integral rotations and moves on pairs

Integral norm-one vectors in \(A\) admit a complete description.
For integer coefficients \(a_j\) representing a class \(a\in A\),
Parseval gives
\[
  \frac1m\sum_{\substack{w^m=1\\ w\ne1}}|a(w)|^2
       =\frac1m\sum_{j<k}(a_j-a_k)^2 .
\]
Adding the same integer to every coefficient leaves both sides
unchanged. If the class is nonzero, a threshold between two distinct
coefficient values splits the sites into two nonempty groups of
sizes \(h,m-h\). The sum on the right before dividing by \(m\) is
at least \(h(m-h)\ge m-1\). Equality requires one exceptional site
and all the other coefficients equal, differing from the exceptional
one by exactly one. Thus equality is attained just by classes
\(\pm X^j\).

If \(\sum_i a_i a_i^*=1\), the total average on the left is
\((m-1)/m\). Exactly one coordinate is nonzero, and it is \(\pm X^j\).
It follows by column orthogonality that every unitary matrix over
\(A\) is a permutation matrix with signed monomials as its nonzero
entries. Such a matrix only permutes or negates the augmentation
residues, so it leaves \(k\) unchanged. Also, for prime \(m\),
replacing a single coordinate by any other of the same Hermitian norm
leaves its augmentation unchanged up to sign, because their squares
agree in the field \(\mathbb F_m\). Coordinated changes in at least
two scalar norms are then necessary to reduce \(k\).

There are input-dependent moves on two coordinates. In \(A[i]\),
where \(i^2=-1\) is an auxiliary symbol, suppose \(a+ib\) is
divisible by a nonzero Gaussian integer \(\alpha\). Write the quotient
as \(u+iv\) and replace \(a+ib\) by \(\bar\alpha(u+iv)\). This
amounts to a rational orthogonal rotation of the two coordinates, so
it preserves \(aa^*+bb^*\) in \(A\). The quotient is unique since
\(A\) is torsion free and \(\alpha\bar\alpha\) is a nonzero integer.
For \(\alpha=2+i\) the integrality test is \(a-2b\in5A\), as
\(\mathbb Z[i]/(2+i)=\mathbb F_5\) with \(i=-2\). Equivalently the
coefficients of any cyclic lift of \(a-2b\) are all equal modulo
five. If \(N(\alpha)\) is invertible modulo \(m\), the pair of
augmentation residues changes by multiplication by
\(\bar\alpha/\alpha\) in \((\mathbb Z/m\mathbb Z)[i]\).

Such moves have a constraint when started from a full integral norm
identity. Suppose \(b\in R^4\) satisfies \(\sum_i b_i b_i^*=m\)
in \(R\). Apply a constant rational orthogonal matrix \(O\) whose
output is integral in \(A^4\). Its four rational coefficients at a
site form a column vector. Since \(\ker(R\otimes\mathbb Q\to
A\otimes\mathbb Q)=\mathbb Q J\), these site vectors of \(Ob\)
belong to the same coset of \(\mathbb Z^4\) at every site.
If some entry of \(Ob\) is nonintegral in \(R\), that coset contains
no zero vector. Thus \(b\) was nonzero at every site, since \(O\)
acts on sites separately. The sum of the squared norms of its \(m\)
integer site vectors is \(m\). Every site already had exactly one
entry \(\pm1\) and three zeroes. Applying the four-by-four Walsh
matrix to these streams already gives sign words of total cyclic
power \(4m\).

Consequently, in any trajectory made of such rotations and independent
signed coordinate shifts, the first exit from full integral lifts
requires an exact one-entry-per-site solution immediately before the
rotation. The choices of rotations may depend on the current vector.
This leaves open moves which mix distinct sites in a single rational
transformation and impose integrality only on the quotient output.

## When a Fourier delay can leave the integral lift

More generally, suppose a rational Laurent transformation has common
denominator \(D\), gives an integral output in \(A^4\), and gives
integer ordinary sums on its chosen full integral input in \(R^4\).
For each output stream all physical coefficients have the same
fractional part \(c\in\mathbb Q/\mathbb Z\), because any two lifts
in the rational group ring differ by a multiple of \(J\).
Then \(Dc=mc=0\). In particular a denominator coprime to \(m\)
forces a full integral lift for the actual transformed vector.
Every Fourier delay acting as the identity at \(X=1\) preserves
ordinary sums on its full rational lift.

There is a stronger obstruction for a single delay, irrespective
of its denominator. Let \(P\) be any constant rational orthogonal
projection on \(\mathbb Q^4\), take an integer \(d\), and apply
\(I+(X^d-1)P\) to a full integral vector with site columns
\(b_j\in\mathbb Z^4\) and \(\sum_{j=0}^{m-1}\|b_j\|^2=m\). If the
result is integral in \(A^4\) but has a nonintegral coefficient in
\(R^4\), then \(m\) has a prime divisor among \(3,5,7\).

Indeed write \(r_j=Pb_j\bmod\mathbb Z^4\). The output at \(j\) is
\(b_j+P(b_{j-d}-b_j)\). It has the same nonzero fractional part at
every site precisely when \(r_{j-d}-r_j=c\ne0\) for a single
\(c\in(\mathbb Q/\mathbb Z)^4\). Let \(t\) be the order of \(c\).
Going around a cycle of the shift by \(d\) shows
\(t\mid m/\gcd(m,d)\).
Partition every cycle into consecutive blocks of length \(t\).
Within each block the \(r_j\) are distinct, so the integer input
vectors \(b_j\) are distinct too. In \(\mathbb Z^4\) there is a
single vector of norm squared zero and there are eight of norm
squared one. Any \(t\ge11\) distinct vectors therefore have total
squared norm at least \(8+2(t-9)=2t-10>t\). This contradicts the
total energy \(m\) after summing over the blocks. Thus \(1<t\le10\),
and odd \(m\) leaves only \(3,5,7,9\) as possibilities for \(t\).
Having such a factor gives only a necessary condition for this exit.

For example, the projection onto \(f=(1,1,1,0)^T\) gives the test
\(f^Tb_{j-d}-f^Tb_j=c_0\bmod3\) with \(c_0\) independent of \(j\).
Full integrality requires \(c_0=0\), and a quotient-only output requires
\(c_0\ne0\). More generally, at every odd index coprime to \(105\),
a sequence of single delays as above, pointwise rational orthogonal
rotations, and independent signed coordinate shifts cannot first
depart from a full integral norm-\(m\) lift without already having
produced a complete one-entry-per-site source. This conclusion applies
even if the next operation is chosen from the current coefficients.
Several operations evaluated together need not pass through intermediate
vectors that are integral in \(A^4\), and the argument does not cover
such a combined step.

This covers every square rational Laurent paraunitary matrix supported
on two exponents if its value at one is integral. Remove a common
monomial shift and write the matrix as \(U_0+X^d U_1\), \(d\ne0\).
Its value \(O=U_0+U_1\) is then an integral orthogonal matrix, hence a
signed permutation. Comparing coefficients of the paraunitary identity
on both sides gives \(U_0^TU_1=U_0 U_1^T=0\) and
\(U_0U_0^T+U_1U_1^T=I\). Consequently \(U_1U_1^T U_1=U_1\) and
\(P=O^TU_1=U_1^TU_1\) is a symmetric projection. Left multiplication
by \(O^T\) reduces the matrix to \(I+(X^d-1)P\). Thus a Laurent
paraunitary step with integral value at one which first exits a full
lift at an odd index coprime to \(105\) must use at least three distinct
exponents.

## When integrality in the quotient forces signs at every site

Let \(b\in R^4\) satisfy \(b^*b=m\). Take a rational matrix
\(U\) over the cyclic group ring with \(U^*U=I\), and put \(x=Ub\).
Its coefficient vectors \(x_j\) have total squared norm \(m\). Saying
that \(x\) is integral modulo \(J\) means precisely that all \(x_j\)
lie in a common coset \(c+\mathbb Z^4\).

Suppose that the denominator of \(U\) is coprime to the odd length
\(m\) and that all four entries of \(U(1)b(1)\) are half an odd
integer. **Integrality of \(x\) modulo \(J\) then suffices for order
\(4m\).** Indeed \(mc=U(1)b(1)\bmod\mathbb Z^4\). Multiplication
by \(m\) is invertible on the torsion group with the given denominator.
The unique solution is \(c=(1/2,1/2,1/2,1/2)\bmod\mathbb Z^4\).
Every site now has squared norm at least one. Equality in the total
norm forces every entry to be \(\pm1/2\), and the identity
\((2x)^*(2x)=4m\) supplies the four sign words.

For dyadic denominators the augmentation \(U(1)\) has just two
possibilities. An integer vector of squared norm divisible by eight
in four dimensions has all entries even, by reduction modulo four
and eight. Successive division by two leaves any dyadic rational
unit vector either a signed coordinate unit or four signed halves.
An orthogonal matrix cannot have a row of each kind because their
inner product would be \(\pm1/2\). Thus \(U(1)\) is either a signed
permutation or half a sign Hadamard matrix. In the former case
quotient integrality forces \(c=0\). In the latter case the theorem
applies, since the entries of \(b(1)\) have squared sum \(m\) and
hence have odd total. Finding \(U,b\) that satisfy the integrality
condition in this second case for every odd \(m\) remains open.

At denominator two there is an additional restriction on the
input. Write \(W=2U\), and suppose \(W(1)\) is a sign Hadamard
matrix. The integer coefficients in each row of \(W\) have squared
sum four by \(WW^*=4I\). Each of that row's four entries sums
to an odd number, so each entry is a single signed monomial.
If the quotient test succeeds, any one row of \(Wb=2x\) takes
odd values at every site. Apply the four monomial shifts in this
row to the four input words. Each site of the shifted input must
contain a nonzero integer. Its total squared norm is still \(m\),
so at each site exactly one entry is a sign and the other three
are zero. The shifts preserve its full norm identity. Such an
input is already a periodic T-sequence. Conversely the constant
matrix \(H_4/2\) succeeds on every periodic T-sequence. This
characterizes what a denominator-two filter can obtain even when
its different taps mix distant sites.

## How long a filter with integral augmentation must be

Suppose a filter as above yields the quotient class of four
complementary sign words \(h\) divided by two. Then
\(x=h/2+vJ\) for some rational vector \(v\). If \(g=h(1)\) and
\(s=x(1)\), both \(s\) and \(g/2\) have Euclidean norm
\(\sqrt m\), so \(\|v\|=\|s-g/2\|/m\le2/\sqrt m\).
For an odd common denominator \(D\) of \(x\), the four coordinates
of \(2Dv\) are odd. Thus \(D\ge\sqrt m/2\). For an even
\(D<\sqrt m/2\) one has \(Dv\in\mathbb Z^4\) of norm less than
one, which forces \(x=h/2\) in the full group ring. These bounds
allow arbitrary rational augmentation \(U(1)\).

Now assume \(U(1)\) is integral. It is a signed permutation, and
\(s\in\mathbb Z^4\). All \(x_j\) have the same residue
\(c=v+\mathbf1/2\bmod\mathbb Z^4\). Its additive order \(t\)
divides \(m\), since \(mc=s\bmod\mathbb Z^4=0\). Put \(d=m/t\).
Since \(2mc\equiv2s-g\pmod m\) (using any lift of \(c\)),
\(d\) divides all four odd integers \(2s_i-g_i\). Hence
\[
      2d\le \|2s-g\|\le4\sqrt m,\qquad t\ge\sqrt m/2 .
\]
For \(m>4\), the output has a nonintegral coefficient vector at
every site. If the input occupies \(a\) sites and the impulse
response has \(b_0\) nonzero taps, their cyclic sumset contains
at most \(a b_0\) sites. Consequently \(a b_0\ge m\). A
four-square source placed at just one site requires every tap.

If the taps lie in \(L+1\) consecutive positions, then
\(16^L\ge t\ge\sqrt m/2\). To see this, set
\(y=(h+\mathbf1 J)/2\), which has four binary coordinates at
each site. The coefficient vectors of \(U^*y\) all have residue
\(-U(1)^Tc\) modulo integers, of order \(t\), since
\(U^*x=b\). Remove an overall shift so that the polynomial
\(T\) representing \(U^*\) has degree at most \(L\). Its
value at one is integral, and \(V=(T-T(1))/(X-1)\) has at most
\(L\) consecutive taps. At successive cyclic sites the residues
of \(Vy\) differ by a constant of order \(t\), by
\((X-1)Vy=Ty-T(1)y\). They take exactly \(t\) values. But
each is determined by a window of \(L\) letters from an
alphabet of size sixteen. This proves the bound, also on any
stride invertible modulo \(m\) by relabeling the cycle. The
bound uses the support of the combined filter and allows
intermediate vectors with unrestricted denominators.

For an exact check at \(m=33\), start with \((A,B)=(1,1)\)
and replace it four times by \((A\Vert B,A\Vert(-B))\), where
\(\Vert\) concatenates. Place the resulting two length-sixteen
Golay words on consecutive intervals on axes one and two,
then put a positive singleton on axis three. This gives a
T-sequence \(b\) with \(b(1)=(4,4,1,0)\). The Sylvester
matrix \(H_4\) gives sign sums \((9,1,7,-1)\) and zero joint
correlation at all 32 nonzero lags. The filter \(H_4/2\)
illustrates the half-integral augmentation case. The filter
\(H_4/2+(I-H_4/2)J/33\) instead acts as the identity at one
and agrees with \(H_4/2\) at every other character. Its output
has common residue \((16,20,14,17)/33\), of order 33.

## Which targets can a filter with denominator coprime to the length reach?

Let \(m\ge3\) be odd. Let \(B\) be the subring of \(\mathbb Q\) consisting
of fractions with denominator coprime to \(m\), and write \(S=B[C_m]\).
On matrices over \(S\), the star transposes and sends \(X\) to \(X^{-1}\).
Fix any primitive integer vector \(s\in\mathbb Z^4\) of squared length
\(m\), regarded as a constant polynomial. Here primitive means that the
four coordinates have greatest common divisor one. Such sources exist
for every odd \(m\). Jacobi's formula counts \(8\sigma(m)\) ordered,
signed four-square representations. Removing common factors by Möbius
inversion gives \(8m\prod_{p\mid m}(1+1/p)\) primitive ones. Indeed at
\(p^e\Vert m\) the divisor-sum factor becomes \(p^e+p^{e-1}\).
[Jacobi's formula](https://dlmf.nist.gov/27.13)

**Theorem.** A column \(y\in S^4\) with \(y^*y=m\) equals \(Us\)
for some \(4\times4\) matrix over \(S\) satisfying \(U^*U=I\) if
and only if its four coordinates generate the unit ideal of \(S\).
If \(m\) is squarefree and every coordinate of \(y\) is fixed by
\(X\mapsto X^{-1}\), this ideal condition holds automatically.

An invertible matrix preserves the ideal generated by the coordinates
of a column, which proves necessity. For sufficiency we first find an
orthogonal matrix \(Q\) with entries fixed by the involution such that
\[
                        a=m-y^*Qs
\]
is a unit. This requires a simultaneous choice at finitely many
residue fields. For \(p\mid m\) put \(t=m/p^{v_p(m)}\). The maximal
ideals of \(S\) over \(p\) correspond to the Frobenius orbits of
\(t\)-th roots \(\alpha\) over \(\mathbb F_p\), since modulo \(p\)
we have \(X^m-1=(X^t-1)^{p^{v_p(m)}}\) and \(X^t-1\) is separable.
These give all maximal ideals because \(S\) is finite integral over
\(B\). Write \(K=\mathbb F_p(\alpha+\alpha^{-1})\). Group the roots
under both Frobenius and inversion. On each resulting orbit we can
prescribe a residue in \(K\) at \(\alpha\), use the same value at
\(\alpha^{-1}\), and extend by Frobenius. To lift all these values
to a fixed element of \(S\), first use the Chinese remainder theorem
at the maximal ideals, then average the lift with its star. Division
by two is allowed in \(B\).

On one such orbit we need a null vector \(v\in K^4\) for the ordinary
dot product such that the two pairings
\(y(\alpha)\cdot v,\ y(\alpha^{-1})\cdot v\) are nonzero. Both
coefficient vectors are nonzero by the ideal hypothesis. Each
forbidden set lies in a proper \(K\)-hyperplane, even when the
pairing takes values in an extension of \(K\). Indeed any nonzero
linear functional to that extension has a nonzero scalar component
in a \(K\)-basis.

Here is the point count that permits both exclusions even for
\(|K|=3\). Put \(q=|K|\). There are \(b,c\in K\) with \(b^2+c^2=-1\),
since the two sets \(\{x^2:x\in K\}\) and \(\{-1-x^2:x\in K\}\)
each have \((q+1)/2\) elements. The vectors \((b,c,1,0)\) and
\((-c,b,0,1)\) span a totally isotropic plane. Thus the nondegenerate
four-dimensional form is split. In hyperbolic coordinates its null
quadric is the set of projective rank-one \(2\times2\) matrices.
Writing one as \(u v^{\mathsf T}\) identifies the quadric with
\(\mathbb P^1(K)\times\mathbb P^1(K)\), so it has \((q+1)^2\) points.
A hyperplane gives a nonzero bilinear equation in \(u,v\). For each
projective \(u\) there is at most one possible \(v\), with at most one
exceptional \(u\) for which all \(q+1\) values work. This gives at most
\(2q+1\) points per hyperplane, and \((q+1)^2>2(2q+1)\).

Choose \(v\) by this count. The residue of \(s\) is also a nonzero
null vector, since \(s\) is primitive and \(p\mid m\). Applying the
count again gives a null \(w\) with \(s\cdot w\ne0\) and
\(w\cdot v\ne0\). The vectors \(s-w,w-v\) then have nonzero squared
lengths. The orthogonal reflections in these vectors send \(s\) to
\(w\) and \(w\) to \(v\), respectively. Lift the two reflection vectors
over all orbits as above, obtaining fixed columns \(h_1,h_2\in S^4\).
Each \(h_j^{\mathsf T}h_j\) is a unit because it survives every
residue test. The product, in order of action, of the two reflections
\[
                I-\frac{2 h_j h_j^{\mathsf T}}{h_j^{\mathsf T}h_j}
\]
gives an orthogonal \(Q\) over \(S\). On each orbit \(Qs\) reduces to
the chosen \(v\). Both pairings were chosen nonzero, so \(a=m-y^*Qs\)
survives every residue test as well.

Set \(d=Qs-y\). The equalities \((Qs)^*Qs=y^*y=m\) give
\[
                 d^*Qs=a,\qquad d^*d=a+a^* .
\]
Consequently \(V=I-dd^*/a\) sends \(Qs\) exactly to \(y\). Expanding
\(V^*V\) gives \(I\) because the coefficient of \(dd^*\) is
\(-1/a-1/a^*+(a+a^*)/(aa^*)=0\). Thus \(U=VQ\) is the required
filter.

Finally assume squarefree \(m\) and symmetric \(y_i\). If all four
coordinates vanished at some residue root \(\alpha\), lift \(\alpha\)
to the root of unity \(\omega\) of the same prime-to-\(p\) order in
the unramified extension of \(\mathbb Q_p\) with residue field
\(\mathbb F_p(\alpha)\). Such a lift exists by Hensel's lemma applied
to \(X^t-1\). Since \(\omega^m=1\), we can evaluate the full
group-ring identity there. All four \(y_i(\omega)\) would be
divisible by \(p\) in the unramified integer ring. Symmetry gives
\(\sum_i y_i(\omega)^2=m\), forcing \(p^2\mid m\), a contradiction.

The same argument works for arbitrary \(y\) at any \(p\Vert m\)
where the Frobenius orbit of \(\alpha\) contains \(\alpha^{-1}\).
Vanishing at \(\alpha\) then implies vanishing at \(\alpha^{-1}\), so
each product \(y_i(\omega)y_i(\omega^{-1})\) is divisible by \(p^2\).
In particular, symmetry can be omitted for squarefree \(m\) when for
every \(p\mid m\) some power of \(p\) is \(-1\) modulo \(m/p\). At
prime length the only residue root is \(1\), so all columns of norm
\(m\) lie in the orbit.

For a complementary sign quartet \(H\), the target in this theorem
is \(y=H/2\), whose cyclic norm is \(m\). At squarefree odd length,
every reflection-symmetric such quartet can therefore be reached
from any primitive four-square source by a filter with denominator
coprime to \(m\). The proof constructs the filter from the target.
To deduce a Hadamard order, one still needs to produce a target with
the required half-sign coefficients, or a target meeting the
quotient-integrality and augmentation criterion above.
