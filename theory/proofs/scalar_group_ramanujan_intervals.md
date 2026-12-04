# Arbitrary logarithmic savings in every long interval

Fix \(A,E>0\). Every interval \([x,x+H]\) with \(x\ge0\) and \(H\)
sufficiently large contains at most \(O_{A,E}(H/(\log H)^E)\) positive
multiples of four that fail the following conclusion. There is a rational
square of Gram \(nI_n\) in which at least \(n(1-(\log H)^{-A})\) entire
rows and as many entire columns consist of signs. In particular
\(r(n)\ge n(1-(\log H)^{-A})\). The constants are independent of \(x\).

We first prove the assertion in dyadic intervals, keeping the rational
square supplied by the [scalar group construction](scalar_group_density_one.md).
The [transfer on a prescribed progression](scalar_group_uniform_intervals.md)
then gives the result for \(H\) arbitrarily small compared with \(x\).

## Approximation of the smaller prime sum

Write \(e(z)=\exp(2\pi i z)\), \(L=\log X\), and let
\(c_d(m)=\sum_{a\bmod d,\ (a,d)=1}e(am/d)\) be the Ramanujan sum,
with \(c_1=1\). Let \(P=X^{1/2+o(1)}\), and let \(I\) be an interval
of length \(U\ge P/L^J\) with endpoints comparable to \(P\), for fixed
\(J\). Given \(T>0\), take \(K=2T+4,\ R=L^K\) and put
\[
 \omega_R(u)=\sum_{\substack{d\le R\\d\ {\rm odd,\ squarefree}}}
                        \frac{\mu(d)}{\varphi(d)}c_d(4u+3).
\]
Uniformly in \(I\) and \(\theta\in\mathbb R\),
\[
 \left|\sum_{u\in I\cap\mathbb Z}
       \bigl(\Lambda(4u+3)/2-\omega_R(u)\bigr)e(\theta u)\right|
                           \ll_{T,J} U L^{-T}.                    \tag{1}
\]

To prove this, on the integer interval \(I'=4I+3\) compare \(\Lambda(m)\)
with
\[
 G_R(m)=2{\bf1}_{m\ {\rm odd}}
        \sum_{\substack{d\le R\\d\ {\rm odd,\ squarefree}}}
                                 \frac{\mu(d)c_d(m)}{\varphi(d)}.
\]
Its frequencies are all reduced fractions of denominator \(q=d\) or
\(2d\) for the indicated \(d\), each with coefficient \(\mu(q)/\varphi(q)\).
Indeed \(2{\bf1}_{m\ {\rm odd}}=1-e(m/2)\), and adding \(1/2\) to the
reduced fractions of odd denominator \(d\) gives those of denominator
\(2d\). The sum of the absolute coefficients is at most \(2R\).

Take \(V=10(K+J+T+10)\). Suppose \(\alpha=a/q+\beta\bmod1\), where
\((a,q)=1,\ q\le L^V,\ |\beta|\le2L^V/P\). Siegel–Walfisz on the
reduced classes modulo \(q\) and partial summation give
\[
 \sum_{m\in I'}\Lambda(m)e(\alpha m)
 =\frac{\mu(q)}{\varphi(q)}\int_{I'}e(\beta v)\,dv
       +O_{T,J}\bigl(P L^{-(J+T+2)}\bigr).                       \tag{2}
\]
The prime estimate on each prefix allows any fixed logarithmic saving,
so it absorbs the \(q\) classes and the factor \(O(1+P|\beta|)\) for
partial summation. The nonreduced classes contribute at most
\(\omega(q)\log(O(P))\) from powers of primes dividing \(q\).
The principal coefficient is \(c_q(a)/\varphi(q)\).
[Thorner and Zaman, §1.2, Siegel–Walfisz theorem](https://arxiv.org/html/2108.10878#S1.SS2)

Every model frequency other than \(-a/q\) has distance modulo one
at least \(1/(2Rq)\) from that fraction. The shift \(\beta\) is
\(o(1/(Rq))\), so by the geometric-sum bound their total weighted
contribution is \(O(R^2L^V)\). The matching frequency, if present,
reproduces the main term of (2) up to \(O(1+P|\beta|)\) by summation
against the integral. If absent, then \(\mu(q)=0\) or \(q>R\), so the
main term is \(O(U/\sqrt R)\) by \(\varphi(q)\ge\sqrt{q/2}\).
Together these give the error in (1) at this stage.

Elsewhere Dirichlet approximation with cutoff \(\lfloor P/L^V\rfloor\)
gives \(|\alpha-a/q|\le q^{-2}\) and \(L^V<q\le P/L^V\): a smaller
denominator would put \(\alpha\) on one of the preceding arcs.
Vaughan's bound on each prefix with endpoint comparable to \(P\) is
\[
 O\bigl((P/\sqrt q+P^{4/5}+\sqrt{Pq})L^4\bigr)=O_{T,J}(UL^{-T}).
\]
Each model frequency is more than \(2L^V/P\) from \(-\alpha\), since its
denominator is at most \(2R\le L^V\). The total contribution of the
model is therefore \(O(RP/L^V)\).
[Vaughan, *The Hardy–Littlewood Method*, Chapter 3, Theorem 3.1](https://www.cambridge.org/core/books/abs/hardylittlewood-method/goldbachs-problems/E49244D482D09C24007BC8895CDC0161)

Finally \(G_R(4u+3)=2\omega_R(u)\). The identity
\({\bf1}_{m\equiv3\bmod4}=\tfrac14\sum_{j=0}^3e(j(m-3)/4)\)
expresses the sum in (1), up to a factor of modulus \(1/2\), as an
average of four sums just estimated, with frequencies \((\theta+j)/4\)
and constant factors of modulus one.

## The fixed-modulus estimates

Fix dyadic exponents \(A_0,E_0>0\) for the row deficit and the exceptional
count. Use the cells in the [density-one proof](scalar_group_density_one.md#choosing-both-paley-inputs)
with \(a_*=\max(A_0,E_0)+3\). Here \(\ell\asymp L^{a_*}\) is prime,
\(\ell\equiv3\bmod4\), \(g\asymp\sqrt X L^{a_*+3}\) is dyadic, \(D=\ell g\),
and \(B=X/L^{2a_*+2}\) is the cell scale. For a target \(n\) put
\(N=n/4-D-1\); we seek \(N=Du+v\) with \(4u+3,4v+3\) prime powers.
The first interval \(I\) has length \(U\asymp B/D\) and satisfies the
hypotheses of (1) for some fixed \(J\). A smooth weight \(0\le f\le1\)
restricts \(4v+3\) to a window of length \(O(B)\) at scale
\(x_0\asymp X/(\ell+1)\), with \(I_f=\int f\asymp B\).
Its support in each target cell forces \(u\in I\) when \(N=Du+v\).

Let \(F\) denote the convolution with weights \(\Lambda(4u+3)/2\) on
\(I\) and \(\Lambda(4v+3)f(4v+3)\). Replacing the first weight by
\(\omega_R\) on \(I\) gives \(F_R\). Parseval and (1) give
\[
                    \sum_N|F(N)-F_R(N)|^2\ll BU^2L^{1-2T}.       \tag{3}
\]
Here the Fourier frequency on the first factor is multiplied by \(D\).
The squared norm of the second factor is \(O(BL)\), by the prime number
theorem on windows of length \(x_0/(\log x_0)^{O(1)}\).
Take \(T>E_0+2\) and fix \(R\) as above.

For each odd squarefree \(d\le R\) sum first over \(u_0\bmod d\).
The possible \(4v+3\) run through exactly the class
\[
            b(u_0)=4N+3-4Du_0\pmod{q_d},\qquad q_d=4Dd .
\]
Inside a target cell the support condition permits omission of the
restriction \(u\in I\) in this step. Write
\(S_b=\sum_{m\equiv b\bmod q_d}\Lambda(m)f(m)\).
The coefficients \(\mu(d)c_d(4u_0+3)/\varphi(d)\) have magnitude at
most one. The \(d\) classes are distinct, and the nonreduced classes
can only contain powers of primes dividing \(q_d\) with positive
von Mangoldt weight. Removing them costs \(O(\omega(q_d)L)\) at each
\(d\), or \(O(RL^2)=o(U)\) in total, pointwise.

For every reduced class write \(S_b=I_f/\varphi(q_d)+E_{d,b}\).
The [fixed-modulus variance theorem](scalar_group_prime_variance.md)
gives uniformly for \(d\le R\)
\[
     \sum_{(b,q_d)=1}|E_{d,b}|^2
         \ll\frac{B^2}{\varphi(q_d)}
                          \exp[-c(\log X)^{1/5}].                \tag{4}
\]
Indeed \(q_d=x_0^{1/2+o(1)}\) and
\(\log\operatorname{rad}(q_d)=O(\log L)\). Any exceptional real
character has primitive conductor at most \(8\ell d\), a fixed power
of \(L\). Siegel's bound gives \(1-\beta\gg L^{-1/2}\) uniform in those
conductors, with a possibly ineffective constant. Its contribution to
any class is \(O(B\exp(-c\sqrt L)/\varphi(q_d))\), which is absorbed in
(4). Different \(d\) need not have the same exceptional character.
[Thorner and Zaman, Remark 1.2 and equation (1.2)](https://arxiv.org/html/2108.10878#S1)

Extend \(E_{d,b}\) by zero on nonreduced classes. At each \(d\), the
error after combining the \(d\) weighted classes has period \(Dd\)
in \(N\). For fixed \(u_0\), the map \(N\mapsto b(u_0)\) is injective
on this period. By the triangle inequality in the Euclidean norm the
squared error on a period is at most \(d^2\sum_b|E_{d,b}|^2\). There are
\(O(B/(Dd))\) periods in a cell counting the ends, since \(Dd=o(B)\).
The squared error at this \(d\) is therefore
\(\ll BU^2L^{O(1)}\exp(-cL^{1/5})\). Here one can use
\(\varphi(4Dd)\ge Dd/L^{O(1)}\), since \(D\) is dyadic times a prime
and \(d\le L^K\). A final triangle inequality over the at most \(R\)
moduli leaves a squared error \(o(BU^2L^{-E_0})\).

## A uniform lower bound for the truncated series

Discard \(N\) with \((4N+3,D)>1\). Only \(\ell\) can divide this gcd,
so at most \(O(B/\ell+1)=O(BL^{-E_0})\) targets are lost. For each
remaining \(N\), divide the principal term for \(F_R\) by
\(I_f/\varphi(4D)\) and put \(K_N=4N+3+3D\). The result is
\[
          \sum_{\substack{d\le R,\ (d,2D)=1\\d\ {\rm squarefree}}}
                              \frac{c_d(K_N)}{\varphi(d)^2}.     \tag{5}
\]
To verify (5), factor the finite sum over \(u_0\bmod d\) by the Chinese
remainder theorem. If a prime \(s\mid(d,D)\), the gcd condition at \(s\)
is independent of \(u_0\), and \(\sum_{u_0\bmod s}c_s(4u_0+3)=0\).
Otherwise, for each \(s\mid d\), omit the unique residue \(v_s\) with
\(4Dv_s\equiv4N+3\bmod s\). The remaining local sum is
\(-c_s(4v_s+3)=-c_s(K_N)\), because \(D\) is a unit modulo \(s\).
The coefficient \(\mu(s)/\varphi(s)\) and the modulus totient ratio
\(1/\varphi(s)\) give \(c_s(K_N)/\varphi(s)^2\).

There is an absolute positive lower bound in (5), for every \(K_N\)
and \(R\ge1\). Split \(d=d_1d_0\) according as its prime factors
divide \(K_N\) or are coprime to it. Every \(d_1\)-factor contributes
the positive weight \(1/\varphi(d_1)\). For each fixed \(d_1\le R\),
the \(d_0=1\) term contributes one, and the other \(d_0\) terms
together have absolute sum at most
\[
 \prod_{s\ge3\ {\rm prime}}\bigl(1+(s-1)^{-2}\bigr)-1
     \le \exp\!\left(\sum_{j\ge1}(2j)^{-2}\right)-1
     = \exp(\pi^2/24)-1<1.
\]
The restriction \(d_0\le R/d_1\) can only reduce this absolute bound.
Keeping \(d_1=1\) proves the claim. Thus the principal term is
\(\gg B/D\asymp U\) throughout the retained targets.

From (3), (4), and Chebyshev's inequality, \(F(N)>0\) for all but
\(O(BL^{-E_0})\) targets per cell. A positive value supplies two
prime powers usable in the scalar group construction. Summing over
\(O(X/B)\) cells shows that at most
\(O_{A_0,E_0}(X/(\log X)^{E_0})\) admissible lengths in \([X,2X]\)
fail to have the rational square with every entry outside a corner
of side at most \(n/(\log n)^{A_0}\) equal to a sign. Indeed at the
represented lengths the construction bounds the corner by
\(O(X/L^{a_*}+L^{a_*}B)=o(n/(\log n)^{A_0})\).

## Passing to arbitrary translated intervals

For a large dyadic \(Q\) stop the
[residue-preserving iteration](scalar_group_uniform_intervals.md#iteration-and-the-exceptional-classes)
at \(m/Q\le B_Q=(\log Q)^b\), where \(b=16(A+2)\).
Use the dyadic result at the terminal length with \(A_0=A+2\) and
\(E_0=E+b+2\). Mark the residues modulo \(Q\) of all admissible lengths
below \(\sqrt Q\) and all exceptional terminal lengths in
\([\sqrt Q,QB_Q]\). Dyadic summation bounds the number of marked classes by
\[
 O\!\left(\sqrt Q+\frac{QB_Q}{(\log Q)^{E_0}}\right)
                              =O_{A,E}(Q/(\log Q)^{E+2}).
\]
The total fractional loss on any chain of transfers is \(O(B_Q^{-1/16})\).
At an unmarked terminal it is \(O((\log Q)^{-A_0})\). Consequently
every positive admissible \(n\) in every unmarked class has the
simultaneous rational square with relative deficit
\(O_{A,E}((\log Q)^{-A-2})\), including when no transfer was needed.
Taking \(H/2<Q\le H\) gives at most three representatives of each
marked class in the interval. The two spare logarithmic powers absorb
the multiplicative constant in the deficit and the difference between
\(\log H\) and \(\log Q\). This proves the theorem. Full sign completion
of the remaining coordinates is open.
