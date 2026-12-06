# Quaternary Legendre equations on a specified quotient

Let \(h\) be odd, \(q=2h+1\), and \(k\mid h\). For all sufficiently
large \(h\) and every \(k\le q^{1/4}/4\), there are two words of length
\(2h\) over \(\{1,-1,i,-i\}\) satisfying the quaternary Legendre
power equations at **every character of \(C_2\times C_k\)**. The words
are indexed by \(C_2\times C_h\cong C_{2h}\), and characters of the
quotient act by pullback. At the trivial character their two sums are
\((1+i,0)\). At every other tested character the sum of their squared
Fourier magnitudes is \(2q\). The integer \(q\) need not be a prime power.

The construction allows independent choices of the two Fourier values for
each character of \(C_2\) and each order \(d\mid k\) of a character of
\(C_k\), apart from the prescribed trivial value. Characters of the same
order in the same sector receive the same pair. There are at least
\[
        \left(\frac{\sqrt q}{4k^2}\right)^{2\tau(k)-1}             \tag{1}
\]
distinct labelled Fourier profiles, where \(\tau(k)\) counts the positive
divisors of \(k\). The result concerns one chosen quotient at a time.

For a full Legendre pair of length \(2h\), the joint periodic
autocorrelation is \(-2\) at every nonzero shift. Fourier inversion makes
this equivalent to the stated powers at **all** \(2h\) characters.
Kotsireas and Winterhof give a quaternary Hadamard matrix of order \(2q\)
from such a pair. Our quotient equations give exact singular values of a
bordered matrix, as calculated below. They leave the other characters open.
[Kotsireas and Winterhof, Sections 2–3](https://arxiv.org/pdf/2212.10953#page=3) ·
[Jedwab and Pender, Section 2](https://arxiv.org/html/2408.08472#S2)

## Four squares in the required residue class

Identify \(\mathbb Z^4\) with \(\mathbb Z[i]^2\) in real, imaginary order.
We need several representations of \(q\) as the squared length of a vector
\(z\) with the same residue modulo \(4k\). At the odd modulus \(k\)
prescribe \((1,0,0,0)\). At modulus four prescribe \((e,1,1,1)\),
where \(e=0\) if \(q\equiv3\pmod8\) and \(e=2\) if \(q\equiv7\pmod8\).
These prescriptions specify a single class modulo \(4k\).

Choose the first coordinate \(x\equiv1\pmod k\) so that
\(x^2\equiv q\pmod{k^2}\). Writing \(x=1+ka\) gives the linear
congruence \(2a\equiv(q-1)/k\pmod k\). Add \(x\equiv e\pmod4\) by the
Chinese remainder theorem. This gives one class modulo \(4k^2\).
For each such \(-\sqrt q<x<\sqrt q\), the positive integer
\[
                              (q-x^2)/k^2
\]
is \(3\pmod8\). It is a sum of three squares, all odd. Choose the sign
of each root \(v_j\) so that \(kv_j\equiv1\pmod4\). Then
\(z=(x,kv_1,kv_2,kv_3)\) has the required norm and residue.
The number of possible first coordinates is at least
\(\sqrt q/(2k^2)-1\), which exceeds \(\sqrt q/(4k^2)\) in our range.
[The three-square theorem of Gauss and Legendre](https://doi.org/10.1017/mag.2020.42)

## Fourier values and actual words

Let \(U=(1+i,0)\), and write \(\sigma=+,-\) for the two characters of
\(C_2\). Set \(M_{+,1}=U\). Independently for every other \((\sigma,d)\),
choose a vector \(z_{\sigma,d}\) as above and set
\(M_{\sigma,d}=(1+i)z_{\sigma,d}\), multiplying both Gaussian coordinates.
Its squared norm is \(2q\).

Write \(c_d(r)=\sum_{(a,d)=1}\exp(2\pi iar/d)\), summing over residues
modulo \(d\). This Ramanujan sum is an integer because it also equals
\(\sum_{j\mid (r,d)}j\mu(d/j)\). On \(C_k\) define
\[
  F_\sigma(r)=\frac1k\sum_{d\mid k} M_{\sigma,d}\,c_d(r),
  \qquad G_0(r)=\frac{F_+(r)+F_-(r)}2,\qquad
         G_1(r)=\frac{F_+(r)-F_-(r)}2.                            \tag{2}
\]
The Fourier transform on \(C_k\) of \(c_d/k\) is one at characters of
order \(d\) and zero elsewhere. Thus \(G_b(r)\) are exactly the cell sums
that give the prescribed Fourier profile on \(C_2\times C_k\).

We check that each of their two coordinates can be a sum of \(h/k\)
fourth roots. Start by assigning one common value \(M=(1+i)z\) to all
free modes. Since \(\sum_{d\mid k}c_d(r)=k\mathbf1_{r=0}\), (2) then
gives
\[
 G_1(r)=(U-M)/(2k),\qquad G_0(r)=(U-M)/(2k)+M\mathbf1_{r=0}.
\]
In each Gaussian coordinate write
\(z-(1,0)=k(a+ib)\), interpreted componentwise with reference
vector \((1,0)\in\mathbb Z[i]^2\). In both components the integers
\(a,b\) are odd by the residue modulo \(k\) and the prescribed even/odd
coordinate pattern. Hence each component of \((M-U)/(2k)\) is
\(((a-b)+i(a+b))/2\), integral with real and imaginary parts summing
to the odd integer \(a\). Adding \(M\) preserves that parity because
\(1+i\) divides it. Independently changing the free vectors alters each
\(z\) by a multiple of \(4k\), so (2) alters every physical cell sum by
an even Gaussian integer. Integrality and odd parity persist.

For either sign sector, \(\|F_\sigma(r)\|_2\le\sqrt{2q}\) since
\(|c_d(r)|\le\varphi(d)\) and \(\sum_{d\mid k}\varphi(d)=k\). Both
\(G_b\) obey the same bound. Thus in any single Gaussian component
\(s+it\) we have \(|s|+|t|\le2\sqrt q\). Each physical cell contains
\(h/k\) positions, an odd number exceeding \(2\sqrt q\) for sufficiently
large \(q\) throughout our stated range. Use \(|s|\) real units and
\(|t|\) imaginary units with the specified signs. Fill the remaining,
even number of positions with opposite pairs. This constructs both
words. Distinct choices of first coordinates in any free mode give
distinct Fourier profiles, proving (1).

## Independent directions below the one-sixth exponent

For fixed \(0<\varepsilon<1/6\) and \(k\le q^{1/6-\varepsilon}\),
one can also prescribe a direction in \(S^3\) separately for every free
\(z_{\sigma,d}\). There is a choice within Euclidean distance
\(O(q^{-\varepsilon/2})\) of each prescribed direction after normalization
by \(\sqrt q\). Apply Sardari's four-variable theorem to the sum of four
squares, with odd target \(q\), modulus \(4k\) and radius
\(r=q^{-\varepsilon/2}\). The residue vector is primitive modulo the
modulus: its first coordinate is a unit at each odd prime dividing \(k\)
and its last coordinate is odd. The exact local norm conditions hold
there as well. At odd \(p\mid k\) the unit root \(1\bmod p\) lifts to a
square root of \(q\) congruent to one modulo \(p^{v_p(k)}\). At two, use
\((e,1,1,s)\) with \(s^2=q-e^2-2\equiv1\pmod8\), choosing the root
congruent to one modulo four. At unconstrained primes there is already
an integral representation from the three-square argument. If a primitive
point there is desired, Möbius inversion in Jacobi's four-square formula
gives \(8q\prod_{p\mid q}(1+1/p)>0\) primitive representations for odd
\(q\). For the exponent \(6+\varepsilon\) in the theorem,
\((4k/r)^{6+\varepsilon}=o(q)\). The real centers may vary on the compact
unit sphere. All congruences in (2) remain the same from one choice to
the next.
[Sardari, Theorem 1.2](https://arxiv.org/pdf/1510.00462#page=2) ·
[Jacobi's four-square formula](https://dlmf.nist.gov/27.13)

## What the projected equations give at order \(4q\)

Interchange the two words to call the one with sum zero \(a\) and the one
with sum \(1+i\) \(b\). Let \(A,B\) be their circulants on \(C_2\times C_h\)
and let \(e\) be the all-ones column of length \(2h\). Form the ordinary
quaternary array of order \(2q\)
\[
 Z=\begin{pmatrix}
 -1&i&e^{\mathsf T}&e^{\mathsf T}\\
 -i&1&e^{\mathsf T}&-e^{\mathsf T}\\
 e&e&A&B\\
 e&-e&B^*&-A^*
 \end{pmatrix}.
\]
The two border coordinates together with the two constant core vectors
span a four-dimensional complex subspace on which both Grams are
\(2qI\). Indeed, in the normalized constant-vector basis the diagonal
blocks of this restriction are the displayed two-square corner and
\(\left(\begin{smallmatrix}0&1+i\\1-i&0\end{smallmatrix}\right)\); the
two off-diagonal blocks are \(\sqrt{2h}\) times the ordinary order-two
Walsh matrix. Multiplication gives the stated Grams. Each nontrivial
tested character has a two-dimensional core subspace on which the
matrix acts by
\(\left(\begin{smallmatrix}\widehat a&\widehat b\\
\overline{\widehat b}&-\overline{\widehat a}\end{smallmatrix}\right)\).
Both Grams there are the tested joint power times the identity.

Consequently at least \(4+2(2k-1)=4k+2\) singular values of this
quaternary array equal \(\sqrt{2q}\). Realifying each scalar as its
two-square real multiplication matrix and multiplying on the right by a
Walsh matrix of order two in every fibre gives a sign square of order
\(4q\). Its squared singular values include \(4q\) with multiplicity at
least \(8k+4\). This count concerns singular subspaces; individual
physical rows need not be orthogonal. The full Hadamard conclusion would
require the remaining Fourier equations.
[Kotsireas and Winterhof, Theorem 1](https://arxiv.org/pdf/2212.10953#page=4)

## Every odd target and every small cyclic quotient

The same argument works at order \(4q\) for every sufficiently large odd
integer \(q\). It also allows the quotient to contain the full power of
two in \(q-1\). Let \(L\mid q-1\), \(L\le q^{1/4}/4\), and put
\(f=(q-1)/L\). There are two quaternary words on \(C_{q-1}\) with sums
\((1+i,0)\) and joint Fourier power \(2q\) at every nontrivial
character factoring through \(C_L\). The bordered real sign square then
has at least \(4L+4\) singular values equal to \(2\sqrt q\), by the same
two-dimensional character calculation.

We can choose the Fourier pair independently on every nontrivial Galois
orbit over \(\mathbb Q(i)\). The number of these orbits is
\[
 g(L)=\tau(L)-1+\#\{d\mid L:4\mid d\}.
\]
There are at least \((\sqrt q/(8L^2))^{g(L)}\) labelled profiles. For
\(L\le q^{1/6-\varepsilon}\) their normalized four-square vectors can
instead be chosen in independently prescribed directions as above.

For the proof, first choose a collection of vectors \(z\) of squared
norm \(q\) in one residue class modulo \(2L\). Let \(z_0=(1,0,0,0)\).
The residue must satisfy one of two conditions:
\[
 \begin{array}{ll}
 f\text{ even}:& z\equiv z_0\pmod L,\\
 f\text{ odd}: & L=2k,\qquad z\equiv z_0+(k,k,k,k)\pmod{2k}.
 \end{array}                                                        \tag{3}
\]
In the second line \(k\) may be even. We construct one common class and
many possible first coordinates inside it.

* If \(f\) is odd, take \(x\equiv1+k\pmod{2k}\) and
  \(x^2\equiv q-3k^2\pmod{8k^2}\). At every odd prime dividing \(k\),
  the root congruent to one modulo the corresponding prime power in
  \(k\) lifts to a root modulo its square, since the derivative is a
  unit. If \(k\) is odd, \(q-3k^2\equiv0\) or \(4\pmod8\) and an even
  root supplies the entire 2-part. If \(a=v_2(k)\ge1\),
  \(q-3k^2-(1+k)^2=2k(f-1)-4k^2\) is divisible by \(2^{a+2}\).
  An odd integer \(x_0\) can be lifted inside its class modulo
  \(2^{a+1}\) to have any square congruent to \(x_0^2\pmod {2^{a+2}}\)
  modulo a higher two-power: writing \(x=x_0+2^{a+1}t\) reduces
  the lifting equation to one in \(x_0t+2^a t^2\) with odd derivative.
  Combining these choices gives one class for \(x\) modulo \(8k^2\).
  For every such \(|x|<\sqrt q\), write \((q-x^2)/k^2\equiv3\pmod8\)
  as three odd squares. Choose all three roots congruent to one modulo
  four by their signs; multiplying them by \(k\) gives the other
  coordinates in fixed classes modulo \(4k=2L\).
* If \(f\) is even, take \(x\equiv1\pmod L\) and
  \(x^2\equiv q-cL^2\pmod{8L^2}\). We use \(c=1,2\) or \(3\).
  At odd primes dividing \(L\), lift the root one as in the first case.
  For odd \(L\) take \(c=1,2,1,3\) for \(q\equiv1,3,5,7\pmod8\)
  respectively. Then \(q-cL^2\) has a square root modulo eight. For
  \(v_2(L)=1\), the two possible residues of \(q\) are one and five
  modulo eight. Choose \(c=2,1\) respectively, so \(q-cL^2\equiv1\pmod8\)
  has a 2-adic square root. For \(v_2(L)\ge2\), use \(c=1\);
  \(q-L^2\equiv1\pmod{2^{1+v_2(L)}}\), so a root congruent to one
  modulo the 2-part of \(L\) exists by the preceding lifting formula.
  Fix one resulting class of \(x\) modulo \(8L^2\).
  For \(|x|<\sqrt q\), write \((q-x^2)/L^2\equiv c\pmod8\) as three
  squares. Exactly \(c\) of their roots are odd, by reduction modulo
  four. Put the odd roots first and multiply all three by \(L\).
  Their classes modulo \(2L\) are now fixed.

Both constructions give at least \(\sqrt q/(4L^2)-1\ge\sqrt q/(8L^2)\)
first coordinates, and (3) holds. This also supplies the local solutions
in the chosen class for Sardari's directional refinement with modulus
\(2L\). Primitivity at each prime dividing \(2L\) follows from the odd
norm at two and the first coordinate at the odd primes.

Let \(\mathcal O\) range over Galois orbits of characters of \(C_L\)
over \(\mathbb Q(i)\), and set
\(c_{\mathcal O}(r)=\sum_{\chi\in\mathcal O}\chi(r)\). Each sum is a
Gaussian integer: it is integral over \(\mathbb Z\) and fixed by every
automorphism of \(\mathbb Q(i,\zeta_L)\) over \(\mathbb Q(i)\). Primitive
characters of order \(d\) form one orbit if \(4\nmid d\) and two
if \(4\mid d\). Indeed for odd \(d\), specifying an exponent modulo
\(d\) and exponent one modulo four is compatible by CRT; for \(d\)
twice odd the exponents already agree modulo two. For \(4\mid d\),
multiplication by the units congruent to one modulo four preserves and
acts transitively on each of the two classes of primitive exponents
modulo four.

For the trivial orbit prescribe \(M_{\mathcal O}=U=(1+i,0)\). For each
other orbit choose \(M_{\mathcal O}=(1+i)z_{\mathcal O}\) independently
as above. With the Fourier transform using conjugate characters, the
inverse table is
\[
                          G(r)=L^{-1}\sum_{\mathcal O}
                                  M_{\mathcal O} c_{\mathcal O}(r).
\]
When all free values equal \(M\), this table is
\((U-M)/L+M\mathbf1_{r=0}\). If \(f\) is even, each coordinate of
\((U-M)/L\) is a multiple of \(1+i\) in \(\mathbb Z[i]\). If \(f\) is
odd, (3) gives the same odd Gaussian parity calculation as in (2).
The term at zero changes neither parity. Varying the free vectors
within the chosen class modulo \(2L\) changes cell sums by even
Gaussian integers. Finally \(\sum_{\mathcal O}|c_{\mathcal O}(r)|\le L\)
gives \(\|G(r)\|_2\le\sqrt{2q}\), while \(f>2\sqrt q\) for sufficiently
large \(q\). The earlier physical filling rule gives the words. This
proves the count and includes quotients for which \(C_2\times C_{L/2}\)
would not be cyclic.
