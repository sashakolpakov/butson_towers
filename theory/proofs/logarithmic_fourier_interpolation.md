# Exact Fourier power through logarithmic order

Let \(\log\) denote the natural logarithm. For every sufficiently large
odd \(m\), there are four length-\(m\) polynomials \(P_i\) with
coefficients in \(\{-1,1\}\) such that
\[
   \sum_{i=1}^4 |P_i(w)|^2=4m
   \qquad\text{whenever }\operatorname{ord}(w)\le (\log m)/40.
   \tag{1}
\]
The same four words work at every indicated root. The cutoff measures
the order of the root of unity. In the cyclic construction at index
\(m\) one needs the identity at every \(m\)-th root. At prime \(m\),
only the root \(1\) belongs to both sets.

We prove (1) by prescribing four integer sums in each residue class
modulo the least common multiple of the tested orders. The
[fixed-grid argument](fixed_fourier_interpolation.md) explains how
these sums encode binary words. The estimates below allow the number
of tested orders to grow with \(m\).

## A common four-square vector

Take \(B=\lfloor(\log m)/40\rfloor\), put \(Q=\operatorname{lcm}(1,\ldots,B)\)
and write \(Q=2^b U\) with \(U\) odd. We may assume \(B\ge3\).
The prime number theorem in the form
\(\log Q=\sum_{p^a\le B}\log p\sim B\) gives \(\log Q\le2B\)
for all sufficiently large \(m\).

For \(p>3\) with \(p^j\Vert Q\), put \(p^j\) into \(H\) if
\(p^{2j}\mid m\). Otherwise put \(p^{v_p(m)}\) into \(T\). Take
\(H,T\) to be the respective products and put \(m'=m/(H^2T)\).
All three integers are odd, \(H^2T\le Q^2\), and at any
\(p>3\) dividing \(Q\) but not \(H\), \(m'\) is a \(p\)-adic unit.

We use one vector \(z\in\mathbb Z^4\) of squared length \(m'\).
At two it must have parity \(e_1+\beta(e_2+e_3)\) where
\(\beta=(m'-1)/2\bmod2\). This parity occurs over \(\mathbb Z_2\).
Take the required odds initially equal to one and use zero or two in
the fourth coordinate to obtain the required sum modulo eight.
The first coordinate can then be replaced with an odd square root
to give the exact sum.

At odd primes the relevant plane is
\[
 V=\{(0,u,-u,v)\},\qquad \|(0,u,-u,v)\|^2=2u^2+v^2 .
\]
For each odd \(p^j\Vert Q\) with \(p\nmid H\) choose \(w_p\in
V(\mathbb Z_p)\) of squared length \(m'\). For \(p>3\) the target
is a unit. The binary form represents every nonzero residue since it
is a split product or a finite-field norm. Each such representation
lifts by Hensel's lemma. At three take \(\alpha\in\mathbb Z_3^\times\)
with \(\alpha^2=-2\). The equations \(v+\alpha u=1\) and
\(v-\alpha u=m'\) give a solution even if \(3\mid m'\).
All these local vectors are primitive. Require
\[
       z\equiv w_p\pmod {p^{\,j+B{\boldsymbol 1}_{p=3}}}.
       \tag{2}
\]
At the remaining odd primes place no restriction on the residue of
\(z\). Four squares over \(\mathbb Z_p\) represent \(m'\) primitively
there because the unimodular rank-four form is split.

The combined congruence modulus \(M\) divides \(2Q3^B\).
Sardari's four-variable strong approximation theorem applies to
the ordinary sum of four squares with odd target \(m'\), these local
solutions, a fixed real ball on the unit sphere and exponent
\(6+\delta=7\). It gives the required integer \(z\) once \(m'\gg M^7\).
Indeed
\[
 \log\!\big(Q^2(2Q3^B)^7\big)
    \le (18+7\log 3)B+7\log 2 < 26B+7\log 2 .
\]
Since \(m'\ge m/Q^2\), choosing \(B\le(\log m)/40\) gives
\(m'/M^7\to\infty\). The form and real ball are fixed as \(B\) grows.
[Sardari, *Optimal strong approximation for quadratic forms*, Theorem 1.2](https://arxiv.org/pdf/1510.00462#page=2)

## Choosing the tested values

For each odd \(t\le B\), take
\[
        q_t=t\,2^{\lfloor\log_2(B/t)\rfloor}.
\]
Every tested order with odd part \(t\) divides \(q_t\). The
[delay construction](fourier_delay_gates.md) supplies a unitary
Laurent polynomial matrix \(D_t(X)\) over \(\mathbb Z[1/3]\).
Its denominator divides \(3^{\lfloor q_t/2\rfloor}\). Take a constant
integer quaternion of norm \(T\) by the four-square theorem and write
\(C\) for its matrix of left multiplication. Thus \(C^TC=TI\).
Define
\[
           A_t(X)=H C D_t(X)z,\qquad J_m=1+X+\cdots+X^{m-1}.
\]
The parity input to the delay construction is that of \(z\), and its
target word length is \(m\). The construction gives
\[
  \sum_{i=1}^4 A_{t,i}(X)=J_m(X)\pmod{(2,X^{q_t}-1)},\qquad
  \sum_{i=1}^4|A_{t,i}(w)|^2=m\quad(|w|=1).
  \tag{3}
\]
For the first equality, \(H\) is odd and every column of \(C\) has odd
sum, since the sum of the quaternion entries is its norm modulo two.

In fact all coefficients of \(A_t\) are integers. On \(V\) every
\(D_t\) acts by the same integral delay \(E=\operatorname{diag}(1,X,1,1)\).
By (2), \(D_tz-D_tw_3\) is divisible coefficientwise by
\(3^{v_3(Q)}\), even after the denominator of \(D_t\) is paid.
This proves integrality at three. At the other primes the delay
itself is integral. The same argument gives a reference polynomial
\(a^{(p)}\) for each odd \(p^j\Vert Q\), independent of \(t\). It is
zero if \(p\mid H\) and \(HCEw_p\) otherwise. In both cases
\[
          A_t\equiv a^{(p)}\pmod {p^j}
          \quad\text{coefficientwise}.
          \tag{4}
\]

## A common reference at two

Work in \(R_2=\mathbb Z_2[X]/(X^Q-1)\). For \(t\mid U\) let \(e_t\)
be the idempotent for characters whose odd part has exact order \(t\).
These idempotents are integral at two. Indeed the subgroup of order
\(U\) is generated by \(Y=X^{2^b}\). The factors \(\Phi_t(Y)\) of
\(Y^U-1\) have pairwise coprime reductions modulo two because \(U\)
is odd. Their Chinese remainder idempotents map into \(R_2\), sum to
one and pick out precisely the stated characters.

For \(t\le B\), (3) gives a Laurent polynomial \(K_t\) over
\(\mathbb F_2\) satisfying
\[
        J_m-\sum_i A_{t,i}=(X^{q_t}-1)K_t\pmod 2 .
\]
Lift its coefficients to integers. Add
\((X^{q_t}-1)\widetilde K_t\) to the first component of \(A_t\).
Call the resulting column \(A'_t\). Its sum is \(J_m\) modulo two
already as a Laurent polynomial. Its values at every \(q_t\)-th
root agree exactly with those of \(A_t\). For \(t\mid U,\ t>B\)
put \(A'_t=(J_m,0,0,0)^T\). Then
\[
   a^{(2)}=\sum_{t\mid U} e_t A'_t\in R_2^4,\qquad
   \sum_i a_i^{(2)}\equiv J_m\pmod{2R_2}.
   \tag{5}
\]
On each cyclotomic component of order \(d\le B\), this reference
agrees with the tested vector \(A_t\) there, with \(t\) the odd
part of \(d\). The idempotents allow different delays for different
odd parts even when their powers of two overlap.

## Integer reconstruction and binary signs

Use representatives of degree less than \(Q\) for the local reference
polynomials. For each coefficient choose a centered integer modulo
\(2Q\) which agrees with (5) modulo \(2^{b+1}\) and with (4) modulo
\(p^{v_p(Q)}\) at each odd \(p\mid Q\). Denote the four resulting
integer polynomials by \(a\). Their coefficients have absolute value
at most \(Q\), and their sum reduces to \(J_m\) in
\(\mathbb F_2[X]/(X^Q-1)\).

For each \(d\mid Q\) fix a primitive \(d\)-th root \(\zeta_d\).
Assign to it a column \(v_d=A_t(\zeta_d)\) when \(d\le B\), using
the odd part \(t\) of \(d\). For \(d>B\) assign \(v_d=a(\zeta_d)\).
Use conjugate values at conjugate roots. By (4), (5), and coefficient
CRT, in either case
\[
          v_d-a(\zeta_d)\in 2Q\,\mathbb Z[\zeta_d]^4 .
\]
The inverse Fourier coefficient at class \(r\) of the difference
between the assigned values and \(a\) is
\[
       \frac1Q\sum_{d\mid Q}
          \operatorname{Tr}_{\mathbb Q(\zeta_d)/\mathbb Q}
          \!\left((v_d-a(\zeta_d))\zeta_d^{-r}\right).
\]
This is an even integer vector. Adding it to the class coefficient of
\(a\) gives four integer profiles \(S_i\) on \(\mathbb Z/Q\mathbb Z\)
with exactly the assigned evaluations and with
\(\sum_i S_i=J_m\bmod2\).

Take the order-four Walsh matrix \(W\), with \(W^TW=4I\).
Every class sum in each row of \(WS\) has the parity of the number
of positions in that class. At each tested root the total squared
modulus of the four rows is \(4m\) by (3). Their individual
evaluations have modulus at most \(2\sqrt m\) there. At an untested
root each entry of \(Wa\) has modulus at most \(4Q^2\). The
inverse Fourier coefficients in \(WS\), being normalized sums of
these values, have absolute value at most
\(\max(2\sqrt m,4Q^2)\). Now \(Q\le e^{2B}\le m^{1/20}\), so for
large \(m\) this bound is below \(\lfloor m/Q\rfloor\). In a class
of size \(n\), an integer \(s\) of this size and of parity \(n\)
is realized using \((n+s)/2\) plus signs and \((n-s)/2\) minus
signs. Filling all classes in the four rows proves (1).

## A denominator bound for a single transformation

Suppose a single four-by-four rational Laurent polynomial matrix \(M\)
satisfies \(M^*M=I\), where star transposes and sends \(X\) to \(X^{-1}\).
Let \(D\) be an odd common denominator of its coefficients, and let
\(z\in\mathbb Z^4\) have odd squared norm. Write \(r\) for the number
of odd entries of \(z\). Reduction of its norm modulo four gives
\(r=1\) or \(r=3\). Assume that the sum of the output coordinates
reduces to \(J_m\) in \(\mathbb F_2[X]/(X^q-1)\). This reduction
makes sense over \(\mathbb Z[1/D]\) even before testing integrality.
The same assumption after multiplication by the odd \(H\) and the
constant quaternion matrix \(C\) above is equivalent because both preserve
the coordinate sum modulo two. In that case \(r\) is counted in the
original vector \(z\).

Let \(w\) be the number of residue classes with odd size among
the positions \(0,\ldots,m-1\) modulo \(q\). Then
\[
                   w\le rD^2.                                      \tag{6}
\]
To prove this, fold \(DM\) modulo \(X^q-1\) and include only the \(r\)
columns indexed by odd entries of \(z\). In each column the sum of
the squares of all integer coefficients over the four rows and \(q\)
classes is exactly \(D^2\). This is the constant term of the folded
column's inner product with itself, since \(M^*M=I\) still holds
in the quotient. In class \(j\), let \(n_j\) count the odd coefficients
in these columns. As \(D\) is odd, \(n_j\) is odd exactly on the \(w\)
prescribed classes. Each odd coefficient uses at least one unit of
the squared norm. Summing proves (6).

There is also a bound sensitive to actual support. If \(s\) classes
contain any nonzero coefficient in these columns, the \(s-w\)
nonempty classes of even parity each use at least two units of squared
norm. Indeed they contain at least two odd coefficients or a nonzero
even coefficient. Thus \(2s-w\le rD^2\). If \(m=kq+b'\) with
\(0\le b'<q\), then \(w=b'\) for even \(k\), and \(w=q-b'\) for odd
\(k\). At the full cyclic grid \(q=m\), every class is odd, so a
single transformation needs \(D\ge\sqrt{m/r}\). A proof requiring
a source congruence modulus at least \(D\) would then be outside
Sardari's sufficient range \(m'\gg D^{6+\delta}\), since \(m'\le m\).

For a particular vector, each delay admits a finer integrality test.
Let the input have integer coefficient vectors \(v_j\) and take
\(f=(1,1,1,0)^T\). After \(D_f(d)\) the coefficient at \(j\) is
\[
         v_j+\frac f3\big(f^Tv_{j-d}-f^Tv_j\big).
\]
It is integral at every \(j\) if and only if
\(f^Tv_{j-d}\equiv f^Tv_j\pmod3\) at every \(j\). In the cyclic
group this means the residues are constant on the cycles of the shift
by \(d\). For a finite Laurent polynomial and \(d\ne0\), finite
support forces those residues to be zero. If the cyclic test holds
at each step on its actual input, the entire sequence stays integral
on that grid. Estimate (6) constrains the common denominator of the
matrix. It gives no lower bound on the congruence modulus needed
by such an individual trajectory.

## Consequence at every sufficiently large length

Write \(m=2^v h\) with \(h\) odd. For every sufficiently large \(m\)
at least one of the following statements holds.

- Four length-\(m\) binary words have total power \(4m\) at every
  root of order at most \((\log m)/80\).
- A real Hadamard matrix of order \(4m\) exists.

If \(h\ge\sqrt m\), apply (1) at length \(h\). Given two polynomials
\(F,G\) of the same length, the interleaved pair
\(F(X^2)+XG(X^2),\,F(X^2)-XG(X^2)\) consists of binary words of twice
that length. At \(w\) the new norm sum is twice the old one at \(w^2\).
Double both pairs \(v\) times. Since passage from \(w\) to \(w^{2^v}\)
can only decrease its order and \(\log h\ge(\log m)/2\), the first
statement follows.

If \(h<\sqrt m\), then \(v>\tfrac12\log_2 m\). Let \(\tau(h)\) be
the least exponent for which a matrix of order \(2^{\tau(h)}h\)
exists. Theorem 1 of the friable-orders manuscript gives
\(\tau(h)\le2^{C\sqrt{\log\log\log(16h)}}\). Uniformly for \(h\le m\),
this is \(o(\log m)\), so \(\tau(h)\le v+2\) for sufficiently large
\(m\). Sylvester doubling gives order \(2^{v+2}h=4m\). This branch
supplies the matrix itself. The four-word assertion in the other
branch establishes only its stated Fourier equations.
[Friable-orders manuscript, Theorem 1](../../manuscripts/hadamard_orders_in_short_intervals.tex)

The degree argument forces a full identity if the same words pass every
order through \((\pi\sqrt{2/3}+\epsilon)\sqrt m\). Establishing it at
those additional roots remains open. An independent construction uses
a separate four-square vector and one projection at each tested order.
A first-moment obstruction limits methods that prescribe arbitrary
residue sums before choosing signs.
[Degree argument](fixed_fourier_interpolation.md) ·
[Single-projection construction](quantitative_fourier_interpolation.md) ·
[First-moment obstruction](fourier_margin_obstructions.md) ·
[Exact delay and reconstruction checks](../tests/test_fourier_delay_gates.py)
