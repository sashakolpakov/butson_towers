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

## A one-sided shrinking window

The deleted width can be tuned to a specified dyadic fraction of \(mK\).
Keep \(x=n^{1/3}\), choose any power of two \(64x\le K\le128x\), and
let \(v\) be the least power of two at least \(\log n\), with natural
logarithm. For every sufficiently large \(4\mid n\), there are distinct
primes \(p,r\equiv3\bmod4\) and widths \(m,t,a,u,b,d\) as above such that
\[
 \begin{gathered}
 m\asymp x\sqrt v,\qquad t\asymp x/\sqrt v,\qquad
 d_0=mK/v\asymp n^{2/3}/\sqrt v,\\
 0\le d-d_0\ll n^{2/3-1/96},\qquad
 \frac{d-d_0}{d}+\frac uK\ll n^{-1/96},\qquad
 0\le\frac bK\ll v^{-1/2}.
 \end{gathered}
\]
The implied constants are uniform in \(K\). In particular the excess
\(d-d_0\) is a nonnegative integer since \(v\mid K\).

Set \(P=(vn/K)^{1/4}\), \(\eta=P^{-1/16}\), \(N=\eta P=P^{15/16}\)
and \(I=[(1-2\eta)P,(1-\eta)P]\). The number \(L\) of primes congruent
to three modulo four in \(I\) is asymptotic to \(N/(2\log P)\). The
short-interval prime number theorem applies at the upper endpoint
\((1-\eta)P\) with modulus four and length \(N\); in particular \(N\)
exceeds \(P^{7/12+1/10}\log P\). [Thorner and Zaman, Theorem 1.1,
Remark 1.2 and the short-interval corollary on p. 3](https://arxiv.org/pdf/2108.10878#page=3)

Use the earlier dyadic grid \(Q=x^{o(1)}\). Choose the two primes
independently and uniformly from these \(L\) primes. We claim that
\[
 \Pr\!\left(0\le Y<\delta\right)=(1+o(1))\delta,\qquad
 Y=\left\{\frac{z}{(p+1)(r+1)-1}\right\},\quad
 z=\frac{P^4}{vQ},\quad \delta=\frac{\eta}{10vQ}.
\]
Notice that \(vQ=P^{o(1)}\). Shrinking the prime interval and the target
interval simultaneously requires a bound on the normalized exponential
sums. Put \(J=\lfloor P^{1/7}\rfloor\) and \(H=\lfloor P^{1/3}\rfloor\).
For \(1\le j<J\) use the Cauchy–Schwarz bound (2) with these primes
and the interval \(I\). For two primes \(r,r'\) in that bound let
\(\Delta=|r-r'|\). There are \(O(LP^{1/2})\) ordered pairs with
\(\Delta\le P^{1/2}\). Each inner sum there has magnitude at most
\(N+1\).

For the other pairs write \(f(s)=jz[G(s,r)-G(s,r')]\), with the same
reciprocal function \(G\) as in (2). The mixed derivative computed
above gives \(|f'''(s)|\asymp jz\Delta P^{-6}\), with constant sign
on \(I\), since every argument is comparable to \(P\).
For \(1\le h<H\), the shifted phase \(f(s+h)-f(s)\) on the overlap
of the intervals consequently has second derivative of magnitude
comparable to
\[
 \lambda_h=\frac{hj\Delta}{vQP^2},\qquad
 hP^{-3/2-o(1)}\le\lambda_h\le
 P^{1/3+1/7+15/16-2}=P^{-197/336}.
\]
The second-derivative estimate bounds the shifted sum, divided by \(N\),
by \(O(\sqrt{\lambda_h}+1/(N\sqrt{\lambda_h}))\).
In averaging over \(h\), use \(H^{-1}\sum_{h<H}h^{-1/2}=O(H^{-1/2})\).
The two terms give \(O(P^{-197/672})\) and
\(P^{3/4+o(1)}/(N\sqrt H)=P^{-17/48+o(1)}\), respectively.
The squared original inner sum divided by \(N^2\) is bounded by a
constant times \(H^{-1}\) plus this average. This follows by averaging
\(H\) translates of the sequence extended by zero and applying
Cauchy–Schwarz; the weight of each nonzero shift is at most \(2/H\)
after normalization, since \(H\le N\). Thus the original inner sum is
at most \(N P^{-197/1344+o(1)}\).
[Second-derivative and differencing estimates with proofs](crt_pair_spectral_concentration.md#choosing-the-number-of-classes)

After division of (2) by \(L^4\), the close-pair contribution is
\(O(P^{1/2}N/L^2)\) and the other pairs contribute at most
\((N/L)P^{-197/1344+o(1)}\). Taking square roots gives the uniform bound
\[
             |\mathbb E e(jY)|\le P^{-197/2688+o(1)}
                     \qquad (1\le j<J).
\]
Here \(197/2688>1/16\), and conjugation covers the negative frequencies.

For completeness, smooth the target interval with the Fejér kernel
\(F_J\) defined above. For any interval \(B\) of the unit circle the
expected value of \(\int_B F_J(Y-w)\,dw\) differs from \(|B|\) by at
most \(O(P^{-197/2688+o(1)}\log J)=o(\delta)\). Indeed the nonzero
Fourier coefficients of the interval indicator have magnitude at most
\(1/(\pi |j|)\), and those of the kernel have magnitude at most one.
Take \(\xi=\delta/\log P\). The kernel mass outside distance \(\xi\)
is \(O(1/(J\xi))=o(\delta)\), since \(1/7>2/16\). For the lower bound
integrate over \([\xi,\delta-\xi]\): a point outside the target contributes
at most that tail, while any point contributes at most one. For the upper
bound integrate over \([-\xi,\delta+\xi]\): each point in the target
contributes at least one minus the tail. Both intervals have length
\((1+o(1))\delta\). This proves the claimed probability. Equal primes
have probability \(1/L=o(\delta)\), so a successful distinct pair exists.

Choose such a pair and put \(m=(p+1)(r+1)\). For large \(P\) the placement
of \(I\) gives \(1-4\eta\le m/P^2\le1-\eta\), including the two shifts
by one. Set \(t_*=n/[K(m-1)]\) and \(t=Q\lfloor z/(m-1)\rfloor\).
Then \(0\le\alpha=t_*-t<\eta/(10v)\), while
\(vt_*/m=P^4/[m(m-1)]\) lies between \(1+2\eta\) and \(1+12\eta\).
After subtracting \(v\alpha/m\) this gives, for all sufficiently large \(n\),
\[
                      1+\tfrac32\eta\le vt/m\le1+12\eta .
\]
In particular \(t\asymp x/\sqrt v\) is positive and at most \(x\),
so the grid provides a symmetric Hadamard matrix at \(t\).

Finally take \(a=2\lfloor n/(2t)\rfloor\), \(u=a-(m-1)K\),
\(b=(n-ta)/4\), \(E=n-t(m-1)K=\alpha(m-1)K\), and \(d=tmK-n\).
The integer identities above give \(0\le u/K\le E/(tK)<\eta/10\)
and \(0\le b<t/2\). Most importantly the subtraction has the correct
direction:
\[
 \frac{d}{d_0}=\frac{vt}{m}\left(1-\frac{E}{tK}\right)
       \ \in\ \big[(1+\tfrac32\eta)(1-\eta/10),\,1+12\eta\big].
\]
Its lower endpoint exceeds one. Since \(P\asymp n^{1/6}v^{1/4}\),
we have \(\eta=O(n^{-1/96})\), which proves all the stated bounds.

## A polynomial choice of the dyadic fraction

The same construction works with \(v\) the least power of two at least
\(n^{1/1000}\). For every sufficiently large multiple of four and every
allowed \(K\), distinct primes in the same interval give \(m\asymp
n^{1/3}\sqrt v\), \(t\asymp n^{1/3}/\sqrt v\), and
\[
 d_0=mK/v\asymp n^{2/3-1/2000},\qquad
 0\le d-d_0\ll d_0 n^{-2003/192000},\qquad
 0\le u/K\ll n^{-2003/192000},\qquad 0\le b/K\ll n^{-1/2000}.
\]

Indeed, \(P=(vn/K)^{1/4}\asymp n^{2003/12000}\). Write
\(\rho=12/2003\), so \(vQ=P^{\rho+o(1)}\) and
\(\delta=P^{-(1/16+\rho)+o(1)}\). The short-interval prime count still
uses length \(P^{15/16}\). In the differencing estimate the lower bound
on \(\lambda_h\) becomes \(hP^{-3/2-\rho-o(1)}\), while its upper bound
\(P^{-197/336}\) still holds. Thus the averaged inverse-square-root term
is at most \(P^{-17/48+\rho/2+o(1)}\). Since
\(17/48-\rho/2>197/672\), the Fourier bound remains
\(P^{-197/2688+o(1)}\). Both error estimates in the interval count are
still \(o(\delta)\), because
\[
 1/16+\rho<197/2688,\qquad 2(1/16+\rho)<1/7.
\]
The first inequality absorbs the Fourier error times \(\log J\). The
second gives \(J\delta^2/\log P\to\infty\), as required for the kernel
tail. Equal primes have probability \(O(P^{-15/16}\log P)=o(\delta)\).
The one-sided bounds on \(d/d_0\) therefore apply with
\(\eta=P^{-1/16}\asymp n^{-2003/192000}\), and \(b<t/2\) gives the last
bound. The dyadic divisibility \(v\mid K\) and the grid condition
\(0<t\le n^{1/3}\) both hold for all sufficiently large \(n\).
