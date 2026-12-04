# Conditioning a reflection of the theta kernel

Let \(n=4m\ge12\), with \(m\) odd. For an isometry \(g\) in the
[normalized theta construction](normalized_theta_kernels.md), one can
test exactly whether a prescribed distribution on reflection normals
lowers the mean row energy. We consider the uniform distribution subject
to linear parity conditions and the quadratic condition defining a
reflection. If \(E(g)=o(n^3)\), prescribing \(o(n)\) parities still
gives a mean **increase** of \((1/4+o(1))n^3\). This estimate concerns
the average. Particular normals can give strict descent.

## The exact test

Write \(V=\mathbf1^\perp/\langle\mathbf1\rangle\) over \(\mathbb F_2\).
Its dimension is \(d=n-2\). The quadratic form \(Q(x)=\mathrm{wt}(x)/2
\pmod2\) has nondegenerate polar form \(B(x,y)=x\cdot y\) on \(V\).
Weights refer to even-word representatives. Replacing a word by its
complement preserves the squared quantity below. Write

\[
 R=\{e_i+e_j:i<j\},\quad P=\binom n2,\quad D=gR,\qquad
 E(g)=\sum_{a\in D}(n-2\mathrm{wt}(a))^2 .
\]

Put \(\chi_z(v)=(-1)^{B(z,v)}\), \(s_{ab}=(-1)^{B(a,b)}\), and
\(S=\sum_{a\in D,b\in R}s_{ab}\). For fixed \(a\), summing over
column pairs gives \(K_R(a)=\sum_{b\in R}s_{ab}
=((n-2\mathrm{wt}(a))^2-n)/2\). Thus \(S=(E(g)-nP)/2\).
Likewise put \(K_D(b)=\sum_{a\in D}s_{ab}\) and
\(M(z)=|D\cap(z+R)|\).

For \(Q(v)=1\), the reflection acts by \(T_v a=a+B(a,v)v\). It
reverses precisely the rectangle signs \(s_{ab}\) for which
\(B(a,v)=B(b,v)=1\). Consequently the energy decrease
\(F(v)=E(g)-E(T_vg)\) is given by

\[
 F(v)=S-\sum_{a\in D}K_R(a)\chi_a(v)-\sum_{b\in R}K_D(b)\chi_b(v)
            +\sum_z(-1)^{Q(z)}M(z)\chi_z(v).                 \tag{1}
\]

Indeed, each reversed sign contributes \(4s_{ab}\) to the decrease.
Expanding \((1-\chi_a)(1-\chi_b)\) gives (1), since
\(Q(a)=Q(b)=1\) implies \(Q(a+b)=B(a,b)\). We use the right side to
define \(F\) on all of \(V\) when taking Fourier averages.

Let \(A=v_0+W^\perp\) have codimension \(k=\dim W\), and let averages
on \(A\) be uniform. To average (1) on \(A\cap\{Q=1\}\), replace every
character (including the constant) by

\[
 \frac{\mathbb E_A\chi_z-\mathbb E_A[(-1)^Q\chi_z]}
      {1-\mathbb E_A(-1)^Q}.
 \tag{2}
\]

The denominator is positive exactly when an allowed normal exists. The
first average in the numerator is \(\chi_z(v_0)\mathbf1_{z\in W}\).
The second is a quadratic Gauss sum on the free coordinates of \(A\).
One can compute it by binary elimination. A nonzero linear term on
the polar radical gives zero. Otherwise each nonsingular two-variable
block \(xy+ux+vy\) contributes the normalized sum
\((-1)^{uv}/2\), with the constant sign carried separately. There are
at most \(1+2P+P^2\) terms in (1). If an affine slice gives positive
mean decrease, successively fixing one free coordinate to a child
with positive mean decrease produces a strict descent in polynomial
time. This criterion leaves open how to find such a slice.

## How many parities can change the sign of the drift?

**Proposition.** Uniformly for all \(g,A\), if
\(\epsilon=2^{k-d/2}<1\), then

\[
 \mathbb E[F\mid v\in A,\ Q(v)=1]
 =\frac{E(g)-nP}{2}
  +O\!\left(E(g)+n^2(k+1)+\frac{P^2\epsilon}{1-\epsilon}\right).
 \tag{3}
\]

In particular, for \(E(g)=o(n^3)\) and \(k=o(n)\), the conditional
mean of \(E(T_vg)-E(g)\) is \((1/4+o(1))n^3\).

**Proof.** First average over \(A\) alone. To control the two linear
sums in (1), lift \(W\) to its full preimage in the even words. It has
dimension \(h=k+1\). Choose \(h\) coordinate positions \(J\) on which
projection of this code is injective. In any coset of \(W\), two
weight-two representatives agreeing on \(J\) coincide, because their
difference lies in the lifted code. In particular each coset contains
at most \(1+h+\binom h2\) roots. The same bound holds for roots in
\(D\) using information positions \(I\) for the lift of \(g^{-1}W\).
The first sum in (1), restricted to \(a\in W\), has absolute value at
most \((E(g)+n|D\cap W|)/2\). The second has the same bound with
\(R\cap W\) in place of \(D\cap W\), since symmetry of the rectangle
sum gives \(E(g^{-1})=E(g)\).

The last sum in (1) after averaging is

\[
 L=\sum_{\substack{a\in D,\,b\in R\\a+b\in W}}
             s_{ab}\chi_{a+b}(v_0).
\]

Classify a row pair by the number of endpoints in \(I\), and a column
pair by the number in \(J\). Every coset has at most one pair of type
zero and at most \(h\) pairs of type one on either side, by coordinate
injectivity. Pairs of type one number at most \(nh\) overall on each
side, and pairs of type two number at most \(h^2/2\). Terms involving
a type-zero pair thus number at most \(2P\). The type \((1,1)\) terms
number at most \(nh^2\), and the types \((1,2),(2,1)\) together at
most \(h^3\).

For type \((2,2)\) we use the signs. Put \(u_i=e_i+e_n\), including
\(u_n=0\), and \(H_{ij}=(-1)^{B(gu_i,u_j)}\). Its rectangle signs
are \(s_{ab}\), and the off-diagonal entries of \(H^{\mathsf T}H\)
have total squared norm \(2E(g^{-1})=2E(g)\). Averaging
\(\chi_{a+b}(v)\) over \(A\) imposes \(a+b\in W\) with the required
sign. Before averaging, the type \((2,2)\) sum therefore has the form

\[
 \frac12\sum_{i<j\in I}\xi_i\xi_j
    \left[\left(\sum_{c\in J}\zeta_c H_{ic}H_{jc}\right)^2-h\right],
 \qquad \xi_i=\chi_{gu_i}(v),\quad\zeta_c=\chi_{u_c}(v).
\]

For every choice of the signs, the sum of the displayed squares over
\(i<j\in I\) is bounded by

\[
 \|H_{*,J}\operatorname{diag}(\zeta)H_{*,J}^{\mathsf T}\|_F^2
 =\sum_{a,b\in J}\zeta_a\zeta_b(H^{\mathsf T}H)_{ab}^2
 \le n^2h+2E(g).
\]

The constant \(h\) summed over row pairs contributes \(O(h^3)\).
Since \(h\le n\), all four sums together give
\(\mathbb E_A F=S+O(E(g)+n^2h)\).

Finally, the normalized Fourier coefficients of \((-1)^Q\) on \(V\)
have magnitude \(2^{-d/2}\). This follows by squaring each coefficient
and summing the character \(B(x,t)\) over \(x\), which vanishes for
every nonzero \(t\). The character expansion of the affine constraint
gives \(|\mathbb E_A[(-1)^Q\chi_z]|\le 2^k2^{-d/2}=\epsilon\) for
every \(z\). In (1) the sum of the absolute coefficients is at most
\(4P^2\), by its rectangle expansion. Formula (2) therefore changes
\(\mathbb E_A F\) by at most \(8P^2\epsilon/(1-\epsilon)\). This proves
(3). \(\square\)

## Frequency of strict descent

For a uniform anisotropic normal, \(E(g)=o(n^3)\), and every fixed
\(\delta>0\), there is \(c_\delta>0\) such that for all sufficiently
large \(n\),

\[
 \Pr\!\left\{\left|E(T_vg)-E(g)-\tfrac14n^3\right|>\delta n^3\right\}
 \le \exp(-c_\delta\sqrt n).
 \tag{4}
\]

In particular the chance of a strict descent is at most
\(\exp(-c\sqrt n)\) for some absolute \(c>0\).

**Proof.** Start with \(v\) uniform on \(V\). Write
\(U(v)=\sum_{b\in R}\chi_b(v)=(Z^2-n)/2\), where \(Z\) is the
sum of the \(n\) signs of an even-word representative. We may choose
the representative uniformly among even words since \(Z^2\) is
unchanged by complementation. For independent signs the usual bound
\(\Pr(|Z|>t)\le 2\exp(-t^2/(2n))\) follows from
\((\cosh s)^n\le\exp(ns^2/2)\). Even parity costs at most a factor two.
Integrating this bound gives \(\|U\|_p\le Cnp\) for every integer
\(p\ge1\) and some absolute \(C\).

For the first linear sum in (1), the formula for \(K_R(a)\) gives
the pointwise bound \(E(g)/2+n|U(g^{-1}v)|/2\). The second sum has
the same bound with \(U(v)\). At any fixed positive multiple of
\(n^3\), each tail is \(O(\exp(-c_\delta n))\).

For the remaining term write \(L(v)=\sum_{a\in D,b\in R}s_{ab}
\chi_{a+b}(v)\). Let \(N_X(t)\) be the number of ordered \(2l\)-tuples
from \(X\) of sum \(t\). Expanding the \(2l\)-th moment and bounding
the surviving signs by one gives

\[
 \mathbb E L^{2l}\le\sum_t N_D(t)N_R(t)
 \le\sum_t N_R(t)^2=\mathbb E U^{4l}.
\]

The inequality uses \(N_D(t)=N_R(g^{-1}t)\) and Cauchy–Schwarz. Thus
\(\|L\|_{2l}\le(C' n l)^2\) for an absolute \(C'\). Choose \(l\) a
sufficiently small positive multiple of \(\sqrt n\), rounded down.
Markov's inequality then bounds
\(\Pr(|L|>\delta n^3/4)\) by \(\exp(-c_\delta\sqrt n)\), after
adjusting the constant. Combining these estimates with
\(S=-n^3/4+o(n^3)\) proves (4) on \(V\). Restriction to \(Q(v)=1\)
costs at most \(2+o(1)\) by the Gauss sum above. \(\square\)
