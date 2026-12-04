# Prescribing the class parities with two Fourier delays

Let \(m,m'\) be positive odd integers and let \(q\ge1\). Write
\(J_m=1+X+\cdots+X^{m-1}\). We construct a four-by-four Laurent
polynomial matrix \(U\) over \(\mathbb Z[1/3]\). On the unit circle it
preserves Euclidean norm. If an integer four-square vector \(z\) of
norm \(m'\) has the parities specified below, its four output streams
satisfy
\[
              \sum_{j=1}^4 (Uz)_j=J_m
                \quad\text{in }\mathbb F_2[X]/(X^q-1).
\]
Only \(\lfloor q/2\rfloor\) powers of three are needed to clear the
denominators, even when \(m\) and \(m'\) have different residues
modulo four. This distinction allows the four-square norm to be scaled
after the parities have been set.

## How to choose the delays

Let \(e_i\) be the standard basis vectors and put \(f=e_1+e_2+e_3\).
For \(v\in\{e_1,e_2,f\}\) and \(d\in\mathbb Z\), use
\[
 D_v(d)=I+(X^d-1)\frac{vv^{\mathsf T}}{v^{\mathsf T}v}.
\]
It multiplies the component along \(v\) by \(X^d\) and fixes its
perpendicular. Thus \(D_v(d)^*D_v(d)=I\), where star transposes
and sends \(X\) to \(X^{-1}\). Only the direction \(f\) introduces a
denominator, which divides three.

Write \(a=e_2+e_3\) and \(\beta=(m'-1)/2\bmod2\). Require
\(z\equiv e_1+\beta a\pmod2\). This parity condition admits a local
four-square representative over \(\mathbb Z_2\). For \(\beta=0\)
there is one odd coordinate, and for \(\beta=1\) there are three.
Set all odd coordinates provisionally to one, and set the fourth
coordinate to either zero or two to obtain the desired norm modulo
eight. The remaining target for the square of the first coordinate
is one modulo eight and hence has an odd square root in \(\mathbb Z_2\).

Over \(\mathbb F_2\), both \(e_1\) and \(f=e_1+a\) have norm one.
Their inner products with \(\lambda e_1+\mu a\) both equal \(\lambda\).
Each delay in these two directions replaces \(\lambda\) by
\(X^d\lambda\). The \(e_1\) delay leaves \(\mu\) alone, and the \(f\)
delay adds \((1+X^d)\lambda\) to it.

Choose \(s\in\{0,1\}\) with \(s+\beta=(m-1)/2\pmod2\). Put
\[
             G=\frac{J_m+X^s}{1+X}\quad\text{in }\mathbb F_2[X].
\]
The quotient is a polynomial since the numerator vanishes at one.
Differentiation there gives \(G(1)=(m-1)/2+s=\beta\). Reduce
\(G+\beta\) modulo \(X^q-1\) to degree less than \(q\). It has an
even number of nonzero coefficients because its value at one is zero.
Pair their exponents arbitrarily. Starting with \(\lambda=1\) and
\(\mu=\beta\), process a pair \(i,j\) with the following three operations.

1. Apply \(D_{e_1}(i)\), giving \(\lambda=X^i\).
2. Apply \(D_f(j-i)\). This adds \(X^i+X^j\) to \(\mu\) and gives
   \(\lambda=X^j\).
3. Apply \(D_{e_1}(-j)\), returning \(\lambda\) to one.

After all pairs, \(\mu=G\bmod(X^q-1)\). Apply \(D_{e_1}(s)\), then
\(D_{e_2}(1)\). Just before the last delay the coordinates are
\((X^s,\mu,\mu,0)\), so their sum after it is
\(X^s+(X+1)\mu=J_m\bmod(X^q-1)\), as required. The number \(L\)
of \(f\) delays equals the number of pairs, at most \(\lfloor q/2\rfloor\).
The construction also covers \(q=1\), where the list of pairs is empty.

## Integrality and a common comparison at odd primes

The plane
\[
              V=\{(0,u,-u,v):u,v\in\mathbb Q\}
\]
is perpendicular to both \(e_1\) and \(f\). Every delay before the final
\(D_{e_2}(1)\) fixes this plane pointwise. Let \(L\) count the delays
in direction \(f\). If an integer vector \(z\) is congruent modulo
\(3^L\) to a vector in \(V(\mathbb Z_3)\), then \(Uz\) has integer
Laurent coefficients. Indeed \(3^LU\) is integral, and on the vector
in the plane \(U\) acts by the integral delay \(D_{e_2}(1)\). This
also gives a common congruence for several choices of the circuit.
Given an odd prime \(p\), precision \(b\ge1\) and
\(w\in V(\mathbb Z_p)\), assume
\[
  z\equiv w\pmod {p^{b+L\mathbf 1_{p=3}}}.
\]
Then \(Uz\equiv D_{e_2}(1)w\pmod{p^b}\) coefficientwise. At three
the extra \(L\) digits absorb the possible denominator. At every
other odd prime the entire matrix is already integral.

The norm on \(V\) is \(2u^2+v^2\). At three it factors as
\((v-\alpha u)(v+\alpha u)\) with \(\alpha^2=-2\) in
\(\mathbb Z_3^\times\). The change of variables is invertible, so
the plane represents every \(3\)-adic integer. At any odd prime it
represents every unit. Over the residue field the form is a split
product or the norm from the quadratic extension, and a solution of
unit norm is nonsingular and lifts.

Finally, let \(c\) be an integral quaternion of odd norm \(T\). Each
column of left multiplication by \(c\) has odd sum, since its entries
are the four coordinates of \(c\) up to signs and permutation. Thus
left multiplication preserves the coordinate sum over \(\mathbb F_2\)
and multiplies squared norm by \(T\). An odd integer scalar \(H\)
preserves the same parity and multiplies squared norm by \(H^2\).
Consequently the construction can start from the smaller norm
\(m'\) and finish with norm \(m=H^2Tm'\) while keeping the desired
length-\(m\) class parities.
