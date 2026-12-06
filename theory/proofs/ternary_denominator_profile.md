# Which denominators remain after a two-sided descent?

For each sufficiently large multiple of four \(n\), put \(m=n/4\). The
[ternary descent](ternary_frame_descent.md) produces a rational square
of Gram \(nI\) whose entries have odd numerators. Each simultaneous
change of the row and column bases divides its common denominator by
three. We can choose which changes also affect the denominators in
the even part of the frame.

For a rational matrix \(Y\) over \(\mathbb Z[1/3]\), let
\[
 d_j(Y)=\min_{F\text{ integral}}\operatorname{rank}(3^jY-F),
 \qquad j=0,1,\ldots .
\]
Equivalently this counts the Smith factors of \(Y\) whose reduced
denominators exceed \(3^j\). Indeed, apply integral unimodular row
and column operations to a common numerator. In Smith coordinates
one can subtract the integral entries. In the reverse direction any
rank-\(r\) difference can supply at most \(r\) generators to the image
of \(3^jY\mathbb Z_3^n\) in \(\mathbb Q_3^n/\mathbb Z_3^n\). The
Smith form gives exactly the indicated number of generators there.
In particular a rank-\(r\) perturbation changes each \(d_j\) by at
most \(r\).

**A choice at each step.** Fix \(0<\eta<1\). Take
\(s=\lfloor(1-\eta)\log_{36}m\rfloor\) simultaneous steps and let
\(Y_s\) be the endpoint. All \(s\) steps lower the exact common
denominator, and its terminal value is of order \(\sqrt n\). With
just one step using left quaternion multiplication and the rest
using right multiplication, the same endpoint has
\[
   d_0(Y_s)=(3/8+o(1))n,\qquad d_1(Y_s)=(1/8+o(1))n,
   \qquad d_j(Y_s)\le4\quad(j\ge2).
\]
In particular its distance in rank from every integral matrix already
exceeds \(n/4\). Beyond denominator nine, all the remaining denominators
come from a correction of rank four. Using more left multiplications
spreads powers of three across more Smith factors, according to the
formula below. Replacing two already used left multiplications at each
new step then gives a descent in which both the maximum denominator
and the total index decrease for \(\Theta(\log n)\) consecutive steps.

## The even part of the frame

Use the choices in the [moving-base construction](ternary_frame_descent.md).
Write \(x=x_1+x_2i+x_3j+x_4k\), \(c=x_2+x_3+x_4\), and
\(x_\perp=x-x_1-(c/3)(i+j+k)\), with \(3\nmid c\).
Here one can require \(3\nmid c\) uniformly for either parity of
\(m\), while keeping \(t=\sum_i x_i\equiv m\pmod8\) and
\(\sqrt m/2\le t\le2\sqrt m\). For \(32\nmid m\) use the
[three-square progressions](odd_denominator_frames.md#a-square-root-denominator-at-every-sufficiently-large-order)
for \(t\). At each valuation from zero through four these are
progressions of bounded power-of-two modulus. Impose the additional
congruence \(t^2\ne m\bmod3\) by choosing \(t\) zero modulo three
if \(m\equiv1\bmod3\), and one modulo three otherwise. The Chinese
remainder theorem still permits \(t=2\sqrt m-O(1)\) below \(2\sqrt m\).
If every permutation had \(3\mid c\), all four \(x_i\) would equal
\(t\) modulo three and \(m\equiv4t^2\equiv t^2\bmod3\).

For \(32\mid m\), write \(m=16M\) with \(M\) even. There is an
integer quaternion \(z\) of norm \(M\) with some coordinate prime
to three. Indeed, write \(M=3^a M_0\) with \(3\nmid M_0\), take a
four-square quaternion of norm \(M_0\), and multiply it on the left
by \((1+i+j)^a\). Modulo three, \(u=1+i+j\) satisfies
\(u^2=2u\) and is nonzero. The norm-\(M_0\) factor is invertible
there. Choose nonnegative signs for the coordinates of \(z\).
If no permutation gives a three-coordinate sum prime to three,
all four coordinates have the same nonzero residue. Reverse the
sign of the smallest one. The coordinates now have distinct residues
among them, and their sum is at least half its previous value,
hence at least \(\sqrt M/2\). Permute to put a nonzero sum on the
imaginary coordinates. In both cases take \(x=4z\). The sum of the
coordinates of \(z\) is even since \(M\) is even, giving the required
congruence for \(t\). This establishes the stated uniform choice.

As in the descent construction, group \(m-b\) of the scalar indices
into sets of size \(4^s\), with the number of sets divisible by
\(3^s\) and \(3\le b<3+12^s=o(m)\). Take the least even power \(h\)
of three divisible by \(9^s\) satisfying
\(ht\ge 3^s m+(9^s-3^s)b\). Then \(h/3^s=\Theta(\sqrt m)\)
since \(36^s=o(m)\) and \(t\asymp\sqrt m\). Use left multiplication by \(i+j+k\)
on \(\ell\) tensor axes and right multiplication by \(i+j+k\) on the
other \(s-\ell\). For definiteness take the left steps first.
Both choices send the local frame to the same scalar tensor times a
quaternion multiplication matrix \(P\) satisfying \(PGP^{\mathsf T}=3G\).
Thus the proof of exact denominator descent applies at every step.
The right steps commute with both the even base and the preceding left
reflections, since they use different tensor axes and right
multiplication commutes with left multiplication.

The endpoint is of the form \(Y_s=E_s+R_s\) with
\(\operatorname{rank} R_s=4\). Apart from the original even integral
base, the changed base \(E_s\) is a direct sum of
\(k=(m-b)/4^\ell\) copies of
\[
       2(T^{\otimes\ell}-I)\otimes L(x_\perp),\qquad
       T=(-1)\oplus(I_3-2J_3/3),
\]
and a zero block on the remaining sites. Here \(L\) is the four-by-four
matrix of left quaternion multiplication. This follows from (4) of
the descent proof and also covers the right steps on the unused axes.

For \(1\le\ell\le s\), put \(N=4^\ell\) and define
\[
 b_0'=\tfrac12\binom{2\ell}{\ell},\qquad
 b_i'=\binom{2\ell}{\ell-i}\quad(1\le i\le\ell).
\]
An empty sum below is zero. Then
\[
 \left|d_j(Y_s)-
     2k\left(\sum_{i\ge j}b_i'+\sum_{i\ge j+1}b_i'\right)\right|
     \le4.                                                     \tag{1}
\]
For \(\ell=1\) the two nonempty sums give six nonintegral Smith
factors per sixteen coordinates, of which two have denominator nine.
For \(\ell\to\infty\), \(d_0(Y_s)=(1/2+o(1))n\).

To see the full distribution, \(T\) has local Smith exponents
\(-1,0,0,1\) at three. The symmetric involution \(T^{\otimes\ell}\)
therefore has exponent \(-i\) with multiplicity
\(\binom{2\ell}{\ell-i}\). Subtracting \(I\) preserves the finite
image modulo the integral lattice, hence preserves all its negative
exponents with multiplicity. Moreover
\((I-T^{\otimes\ell})/2\) is a projection of rank \(N/2\):
\(T\) has trace zero and eigenvalues \(1,-1\). Its image of the
integral lattice contains every integral vector in its rational image,
because the projection fixes each such vector. Thus its nonzero Smith
factors have exponents at most zero. The factor two is a unit at three.
It follows that the nonzero exponents of \(T^{\otimes\ell}-I\) are
precisely \(-i\) with multiplicities \(b_i'\), including \(i=0\).

The quaternion \(3x_\perp\) has norm \(3(3\sum_{r=2}^4x_r^2-c^2)\)
of valuation one. Its multiplication matrix has rank two modulo
three and determinant of valuation two, as checked in the descent
proof. Thus \(L(x_\perp)\) has exponents \(-1,-1,0,0\). Adding these
to the exponents in the preceding paragraph proves (1) for \(E_s\)
with equality inside the absolute value. The rank-four correction
allows the error shown for \(Y_s\).

When \(\ell\) is even this error can be determined exactly. Let \(j_0\)
be the total number of processed axes, with \(\ell\) of them using
left multiplication. Put \(H=h/3^{j_0}\) for the current height in
the descent construction. On each packet one may choose a scalar
site with index zero in all \(\ell\) left axes and index one in
all other axes, counting from zero. The scalar factor of the
current four-column panel \(V\) at that site is a unit sign, since
\((u_0)_0=1\) and both \((u_0)_1,(v_0)_1\) are unit signs. Also
\(T e_0=-e_0\). Hence all rows and columns of \(E_{j_0}-E\) at its
four quaternion coordinates vanish: \((-1)^\ell=1\).

Use one such site. After reordering and adjusting the overall panel
sign, \(V\) has the form \([I_4;V_2]\), while the corresponding
four rows and columns of \(E_{j_0}-E\) are zero. Here \(E\) is the
original even integral base. Subtract integral multiples of these four
rows and columns to clear \(V_2\). These unimodular operations leave
\(E_{j_0}-E\) fixed and put \(-VGV^{\mathsf T}/H\) into the separate
four-by-four block \(-G/H\). The matrix \(G\) is invertible over
\(\mathbb Z_3\). Thus, for every \(j\ge0\),
\[
 d_j(Y_{j_0})=d_j(E_{j_0})+4\,\mathbf1_{\{3^j<H\}}.              \tag{2}
\]
This includes \(\ell=0\), when \(E_{j_0}=E\). It separates the four
large denominators exactly from all the other Smith factors.

## The total index

Define \(D(Y)=\sum_{j\ge0}d_j(Y)\), the base-three logarithm of the
order of the finite image of \(Y\mathbb Z_3^n\) modulo \(\mathbb Z_3^n\).
The terminal denominator has exponent \(O(\log n)\), so summing (1)
gives
\[
       D(Y_s)= k\left(4^\ell+
                    2\ell\binom{2\ell}{\ell}\right)+O(\log n).
\]
Indeed \(\sum_{i\ge1}i\binom{2\ell}{\ell-i}
=\tfrac{\ell}{2}\binom{2\ell}{\ell}\), by telescoping adjacent
coefficients of \((1+z)^{2\ell-1}\). In the one-left-step path this
is \((1/2+o(1))n\). If \(\ell\to\infty\), it is
\((1/(2\sqrt\pi)+o(1))n\sqrt\ell\). In contrast, the initial
rank-four correction of an integral base has \(D(Y_0)=O(\log n)\).

The index also bounds what later changes must accomplish. For
invertible rational \(A,B\), \(D(AB)\le D(A)+D(B)\). With
\(\Lambda=\mathbb Z_3^n\), insert \(\Lambda+A\Lambda\) between
\(\Lambda\) and \(\Lambda+A(\Lambda+B\Lambda)\). The second index
is at most \([\Lambda+B\Lambda:\Lambda]\) by the map induced by
\(A\), and the larger lattice contains \(\Lambda+AB\Lambda\).
For an orthogonal matrix \(O\), transposition preserves the Smith
factors, so \(D(O^{-1})=D(O)\). Therefore any further left and right
orthogonal transformations taking \(Y_s\) to an integral frame
must have total index cost at least \(D(Y_s)\), summed over the
individual transformations. Odd integral entries with row norm
\(\sqrt n\) would then all be signs.

## A descent that lowers both quantities

Choose \(s=3a\), with \(a\) the largest integer for which
\(3a\le (1-\eta)\log_{36}m\). First apply \(2a\) left steps and use
the resulting square as the start of the following path. At each of
the next \(a\) steps replace two of the existing left reflections by
right reflections on their respective axes, and process one fresh
axis using a right reflection. On both sides of all packets use the
same imaginary quaternion \(p=i+j+k\).

This replacement is an explicit orthogonal change of the current
square. Write \(H_{L,t},H_{R,t}\) for the two choices on axis \(t\),
extended by the identity on the leftover sites. On different axes
all the required matrices commute. Their quaternion blocks are
linear combinations of \(I,L(p),R(p)\), which commute with one
another. On replacing a left axis \(t\), conjugate by
\(H_{R,t}H_{L,t}^{\mathsf T}\). The old reflection cancels exactly.
Composing the two replacements and one new right reflection uses
five explicitly given factors. Each has denominator three, so the
basis change on either side has denominator dividing \(3^5\).
After \(v\) such changes the square is precisely the frame with
\(2a+v\) processed axes and \(\ell=2(a-v)\) left axes. Both Gram
matrices and the odd numerators hold at each of these frames by the
descent construction.

Equation (2) makes the common denominator \(h/3^{2a+v}\) throughout:
the even base has height at most \(3^{\ell+1}\), below the common
denominator in this parameter range. Every step divides the maximum
by three. Each \(d_j\) is nonincreasing throughout the path. To see
this for the even base, normalize the two sums in (1) by \(4^\ell\).
For \(j\ge1\) these are the tails at \(j\) and \(j+1\) of
\(\operatorname{Bin}(2\ell,1/2)-\ell\). Adding a new axis adds an
independent symmetric variable taking values \(-1,0,1\). For a
symmetric unimodal distribution the mass of a centered integer
interval is maximal among its translates. The probability of any
such interval therefore cannot increase under this convolution.
By symmetry each of the two tails cannot decrease as \(\ell\)
increases. At \(j=0\) use the explicit count
\((2-\binom{2\ell}{\ell}/4^\ell)(m-b)\); the central binomial
probability decreases with \(\ell\). The last transition to an integral
base sets all these counts to zero. The separate term in (2) loses
four at the outgoing maximum level. Consequently the total index
strictly decreases at every step.

The initial square on this path has total index
\((1/(2\sqrt\pi)+o(1))n\sqrt{2a}\). Its minimum rank distance
to an integral square is \((1/2+o(1))n\). After \(a\)
steps the sole denominators are four Smith factors of equal height
\(H=h/3^{3a}=\Theta(\sqrt n)\). Thus the total index is exactly
\(4\log_3 H\). The final square differs from the even integral base
by rank four. If a frame of height \(H\) in this last form has odd
numerators, its rank-four difference from the even base has Frobenius
norm at least \(n/H\) and operator norm at most \(2\sqrt n\).
Hence \(H\ge\sqrt n/4\). More generally, suppose further changes
of the row and column bases are orthogonal over \(\mathbb Z[1/3]\),
with cumulative products \(L,R\) of denominators \(3^u,3^v\).
Write \(H'\) for the new common denominator. Orthogonality over
\(\mathbb F_2\) fixes the all-ones vector, as follows by taking
the diagonal of either Gram identity. Therefore the moved numerator
is still odd, and \(LER\) is even at two. At the common scale
\(\max(H',3^{u+v})\) the rank-four difference from \(LER\) has odd
integer entries. The same norm estimate proves
\[
                     \max(H',3^{u+v})\ge\sqrt n/4 .
\]
A continuation that crosses this bound must therefore accumulate a
product of row and column denominators at least \(\sqrt n/4\), even
if its intermediate ranks or heights vary. The remaining task is to
find such transformations that take the four deep factors to height one.

## Why conjugation cannot finish this descent

Write \(S(Y)=(Y+Y^{\mathsf T})/2\). In the starting frame,
\(S(L(x))=x_1I_4\) and \(S(G)=I_4\), so
\[
  S(Y_0)=2x_1 I_n-(vv^{\mathsf T}/h)\otimes I_4,
  \qquad \frac{\operatorname{tr}Y_0}{n}=2x_1-\frac{t}{m}.
\]
For \(m>4\), the inequalities \(0<t\le2\sqrt m<m\) give
\(0<t/m<1\). If \(x_1\ne0\), the absolute mean diagonal entry
exceeds one. Every sign matrix has mean diagonal in \([-1,1]\).
If \(x_1=0\), the symmetric part is negative semidefinite, a
property preserved by real orthogonal conjugation. Every diagonal
entry of a sign matrix in that orbit would have to be \(-1\). Its
mean diagonal would then be \(-1\), whereas the orbit has mean
diagonal \(-t/m\). This exhausts the possibilities for \(x_1\).
Every stage proved above is orthogonally conjugate to \(Y_0\).
Consequently even unrestricted sequences of further orthogonal
conjugations of these frames cannot produce a Hadamard matrix.

An independent change of the column basis can leave this orbit
without affecting a single denominator. Put \(Q=I_m\otimes R(i)\),
a signed permutation. For every square \(Y\) on the mixed-axis
path, each diagonal quaternion block is left multiplication by some
quaternion. For the even base this follows from the displayed tensor
formula for its change. For the correction, the block is a scalar
multiple of \(G\) on a packet. At a leftover site the panel block
is a scalar times a product of the transposes of \(L(i+j+k)\)
and \(R(i+j+k)\). Those factors commute with \(G\), and each has
Gram \(3I_4\), so the same conclusion holds there.

The quaternion multiplication table gives
\(\operatorname{tr}(L(q)R(i))=0\) on each of the four basis
quaternions and hence for every \(q\). Thus \(YQ\) has trace zero,
while the trace of \(Y_0\) is nonzero. All entries of \(YQ\) still
have odd numerators. Its diagonal must therefore take both signs,
so its symmetric part is indefinite. The same switch preserves both
Gram identities and all Smith factors. A subsequent step
\(Y\mapsto UYU^{\mathsf T}\) transfers to the switched frames by
using \(U\) on the left and \(Q^{\mathsf T}U^{\mathsf T}Q\) on the
right. This gives the same verified descent with independent bases.
It reaches the same four denominator exponents. A further move that
reduces these exponents remains to be found.

[Integer checks of the profile and the compound move](../tests/test_ternary_denominator_profile.py)
