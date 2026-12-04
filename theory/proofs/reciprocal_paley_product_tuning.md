# Choosing two Paley factors at a prescribed reciprocal width

Let \(n\) be a sufficiently large multiple of four, \(x=n^{1/3}\), and
\(X=\sqrt{x}\). Fix any power of two \(K\in[64x,128x]\). Choose a
power of two \(Q=x^{o(1)}\) tending to infinity such that every positive
multiple of \(Q\) up to \(x\) is a symmetric Hadamard order. Such a
\(Q\) exists by taking the maximum dyadic exponent needed for all odd
parts up to \(x\), and increasing that exponent if necessary.
[Uniform dyadic construction](symmetric_hadamard_orders.md#gaps-and-a-principal-submatrix-at-any-large-order)

Put \(z=n/(KQ)\), \(\epsilon=10^{-7}\), and \(\delta=\epsilon/Q\).
Choose \(p,r\) independently and uniformly among primes congruent to
three modulo four in \([X,2X]\), and put \(m=(p+1)(r+1)\). Then
\[
 \Pr\!\left(0\le\left\{\frac z{m-1}\right\}<\delta\right)
       =(1+o(1))\delta.                                      \tag{1}
\]
Here the limit is over all admissible orders, uniformly in \(K\).
Thus a suitable choice exists at every sufficiently large order.
The probability concerns the choice of widths.

## An exponential sum over the two primes

Write \(e(y)=\exp(2\pi i y)\), \(I=[X,2X]\), and let \(\mathcal P\)
be the set of primes specified above. The prime number theorem for
the fixed modulus four gives \(|\mathcal P|\sim X/(2\log X)\).
[Kedlaya, *Notes on Analytic Number Theory*, §5.4](https://kskedlaya.org/ant/chapter-5.html)

For \(1\le v\le Q^3\), write \(G(P,s)=((P+1)(s+1)-1)^{-1}\) and
\(S_v=\sum_{p,r\in\mathcal P}e(vzG(p,r))\). Cauchy–Schwarz in \(p\)
and extension of the nonnegative outer sum to all integers in \(I\) give
\[
 |S_v|^2\le |\mathcal P|\sum_{r,r'\in\mathcal P}
  \left|\sum_{P\in I\cap\mathbb Z}
   e\bigl(vz[G(P,r)-G(P,r')]\bigr)\right|.                 \tag{2}
\]
The \(O(X^{3/2})\) ordered pairs with \(|r-r'|\le X^{1/2}\)
contribute \(O(X^{5/2})\) inside the outer factor. For all other
pairs write \(f(P)=vz[G(P,r)-G(P,r')]\). Direct differentiation gives
\[
 \partial_s\partial_P^3G(P,s)=
 \frac{6(s+1)^2((P+1)(s+1)+3)}{((P+1)(s+1)-1)^5}
 \asymp X^{-6}.
\]
Integrating in \(s\) shows that \(f'''\) has constant sign and
magnitude comparable to \(vz|r-r'|X^{-6}\). The comparison constants
are absolute on \(I^2\). For \(1\le h\le H=\lfloor X^{1/8}\rfloor\),
let \(g_h(P)=f(P+h)-f(P)\) on the overlap of the two intervals.
Integrating \(f'''\) over the shift shows that \(|g_h''|\asymp\lambda_h\),
where, since \(z\asymp X^4/Q\),
\[
 X^{-3/2-o(1)}\le\lambda_h=hvz|r-r'|X^{-6}\le X^{-7/8+o(1)}.
\]
The second-derivative estimate bounds the difference sum by
\(O(X\sqrt{\lambda_h}+1/\sqrt{\lambda_h})=O(X^{4/5})\).
Van der Corput differencing, extending the sequence by zero beyond
\(I\), now gives
\[
 \frac{|\sum_{P\in I\cap\mathbb Z}e(f(P))|^2}{X^2}
    \ll H^{-1}+\max_{1\le h\le H}
        \frac{|\sum_{P,P+h\in I\cap\mathbb Z} e(g_h(P))|}{X}
    \ll X^{-1/8}.
\]
[The derivative and differencing estimates](crt_pair_spectral_concentration.md#choosing-the-number-of-classes)

Substitution into (2) gives \(|S_v|\ll X^{2-1/32}\). Dividing by
\(|\mathcal P|^2\) gives \(|\mathbb E e(vz/(m-1))|\ll X^{-1/40}\)
for all the indicated \(v\). Negative frequencies follow by conjugation.

## Counting the successful choices

Set \(M=Q^3\). The Fejér kernel
\(F_M(y)=M^{-1}|\sum_{j=0}^{M-1}e(jy)|^2\) has integral one, degree
\(M-1\), and all its coefficients have magnitude at most one. Write
\(Y=\{z/(m-1)\}\). The preceding estimate gives, uniformly in \(w\),
\[
       \mathbb E F_M(Y-w)=1+O(MX^{-1/40})=1+o(1).
\]
Choose \(\eta=\delta Q^{-1/8}\). The geometric sum bound
\(F_M(y)\ll 1/(M\|y\|^2)\) shows that its integral outside
\(\|y\|<\eta\) is \(O(1/(M\eta))=o(\delta)\).
Integrate \(F_M(Y-w)\) in \(w\) over \([\eta,\delta-\eta]\). Its
expectation is \((\delta-2\eta)(1+o(1))\), while for \(Y\) outside
\([0,\delta)\) this integral is at most the tail just bounded. Since
the kernel is nonnegative and has mass one, the result gives the
lower bound in (1). For the upper bound integrate over
\([-\eta,\delta+\eta]\) on the circle. For \(Y\in[0,\delta)\) the
integral is at least one minus the same tail, and its expectation
is \((\delta+2\eta)(1+o(1))\). This proves (1). Conditioning on
\(p\ne r\) leaves (1) unchanged because \(1/|\mathcal P|=o(\delta)\).

## Integer widths after choosing the factors

Take any successful pair and put
\[
 t=Q\left\lfloor z/(m-1)\right\rfloor,\qquad
 a=2\left\lfloor n/(2t)\right\rfloor,\qquad u=a-(m-1)K,
 \qquad b=(n-ta)/4,
\]
\[
 d=tmK-n,\qquad \ell=mK-d.
\]
For all sufficiently large \(n\), we have \(x\le m-1\le5x\) and
\(x/641\le t\le x/64\). Indeed
\(0\le\alpha=n/((m-1)K)-t<\epsilon\). The size bounds follow by
using the endpoint bounds on \(K\) and subtracting \(\epsilon\) at the
lower endpoint. In particular, \(t\) is a symmetric Hadamard order,
\(4\mid t\), and \(16\mid m\). Put \(E=n-t(m-1)K=\alpha(m-1)K\).
Since \((m-1)K\) is even,
\[
 u=2\lfloor E/(2t)\rfloor,\qquad 4b=E-tu,\qquad d=tK-E.
\]
Consequently \(u\) is nonnegative and even, \(b\) is an integer with
\(0\le b<t/2\), and
\[
 0\le \frac{u}{K}\le\frac E{tK}< 3205\epsilon<1/3000,
 \qquad (1-1/3000)tK<d\le tK,\qquad
 (63/64)mK\le\ell<mK.
\]
Here \(t/m\le1/64\) gives the last lower bound. Also \(4\mid d,\ell\),
\(\ell\le a\) because \(a-\ell=d-K+u\), and
\(n=ta+4b=(t-1)mK+\ell\). In particular \(m,t,K\asymp n^{1/3}\)
and \(a,d,\ell\asymp n^{2/3}\).
