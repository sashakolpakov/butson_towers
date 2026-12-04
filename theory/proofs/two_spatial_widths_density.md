# Two growing Paley factors in the spatial width

Fix \(a>2\) and set \(L=\log X\). Outside a set of
\(O_a(X L^{-2/5})\) multiples of four in \([X,2X]\), there are
\[
 h_1=3^j+1,\quad h_2=p+1,\quad h=h_1h_2,\quad M=q+1,
 \qquad n=\ell g h+M,\qquad (h_1,h_2)=4,
\]
where \(j\) is an odd prime, \(p,q\equiv3\pmod4\) are primes,
\(L^a\le h_1\le L^{3a}\), \(\ell\equiv3\pmod4\) is a prime in
\([L^a/2,L^a]\), and \(g\asymp X^{1/2}L^{2a+4}\) is a power of two.
The width \(h_2=X^{1/2+o(1)}\) also grows. The gap satisfies
\[
 d=gh-M=(1+o(1))\frac{n}{L^{3a+3}},\qquad
 \frac{\ell^2d}{n}=O_a(L^{-a-3}).                         \tag{1}
\]
These are representations of widths. A conference matrix of order
\(h_1h_2\) is not an input to the argument.

## Locating the primes

Choose \(\ell\) as above using the prime number theorem at modulus four,
and fix \(g\) as above. Let \(t=\ell+1\), \(K=\lfloor g/L^{3a+3}\rfloor\),
\(B=X/L^{3a+3}\) and \(b=B/L\). Set \(J=a\log L/\log3\), take any
prime \(j\in[J,2J]\), and write \(H=3^j+1\). For large \(X\),
\(L^a\le H\le L^{3a}\), \(H\equiv4\pmod8\) and \((3,H)=1\).
Put \(p=Hu+3\), \(q=4v+3\), and
\[
 D=\ell gH^2/4,\qquad N=n/4-\ell gH-1.
\]
The desired representation is \(N=Du+v\); we have
\((H,p+1)=(H,4)=4\).

Cover \([X,2X]\) by \(O(X/b)\) cells of radius \(b/100\) with
centers \(n_0\in[X,2X]\). As in the
[density-one construction](scalar_group_density_one.md#choosing-both-paley-inputs), put
\[
 h_0=\frac{n_0}{t(g-K)},\qquad d_0=tKh_0,\qquad M_0=gh_0-d_0.
\]
Then \(n_0=\ell g h_0+M_0\). Take a nonnegative rescaled smooth bump
\(f\le1\) supported on \(|q+1-M_0|\le b/100\), with
\(I_f=\int f\asymp b\) and \(\|f^{(k)}\|_\infty\ll_k b^{-k}\).
Use the interval \(I\) defined by \(|H(Hu+4)-h_0|\le b/(10\ell g)\).
It has length \(U\asymp b/D\). For \(n\) in the target cell the support
of \(f\) and the linear relation already imply \(u\in I\). Write
\(P_0\asymp X/(tgH^2)\) for the scale of \(u\), \(P=HP_0\) for the
smaller-prime scale, and \(x\asymp X/t\) for the larger-prime scale.
Then \(P_0,P=X^{1/2+o(1)}\), \(U\gg P_0/L^{O_a(1)}\), and
\(b\gg x/L^{O_a(1)}\), uniformly in the allowed \(H\).

Every representation in these windows satisfies \(d=d_0+O(b+b/\ell)\).
Since \(d_0/n_0=K/(g-K)=(1+o(1))L^{-3a-3}\), this gives (1).
The integers \(a_0=\lfloor n/(th)\rfloor\), \(c_0=(n-t a_0 h)/4\),
\(b_0=g-a_0-c_0\) are nonnegative: \(g-a_0=\lceil d/(th)\rceil\asymp K\)
and \(0\le c_0<th/4\ll X/g=o(K)\).

## Fourier approximation in the moving progression

Write \(z=L^{7/10}\), \(W=\prod_{2<s\le z,\ s\nmid H}s\), over primes,
and \(e(y)=\exp(2\pi i y)\). Uniformly in real \(\alpha\),
\[
 \left|\sum_{u\in I\cap\mathbb Z}
 \left(\frac{\varphi(H)}{H}\Lambda(Hu+3)
       -\frac W{\varphi(W)}{\bf1}_{(Hu+3,W)=1}\right)e(\alpha u)\right|
       \ll_a U/z.                                               \tag{2}
\]
The same estimate holds for the weight on actual primes: removing proper
prime powers costs \(O(\sqrt P\log^2 P)=o(U/z)\). Here \(\Lambda\) is
the von Mangoldt function.

We give the changes to the [fixed-progression Fourier proof](scalar_group_prime_fourier.md).
Take a fixed \(T\) sufficiently large in terms of \(a\). A major arc has
\(\alpha=c/m+\beta\) with \((c,m)=1\), \(m\le L^T\) and
\(|\beta|\le2L^T/P_0\). Siegel–Walfisz on the progressions modulo
\(Hm\), followed by partial summation, gives the main term
\[
 \frac{\varphi(H)}{\varphi(Hm)}
 \sum_{v\bmod m:\,(Hv+3,Hm)=1} e(cv/m)\int_I e(\beta u)\,du.
\]
The error is \(O_{a,T,C}(P L^{-C})\) for any fixed \(C\), since
\(Hm\) and the partial summation losses are bounded powers of \(L\).
Prime powers in nonunit classes have bases dividing \(Hm\) and total
weight \(O(\log(Hm)\log P)\).

The coefficient is zero if \(m\) has a prime factor dividing \(H\):
at that factor all residues of \(v\) are allowed. It is also zero when
\(m\) has a square factor, as the unit conditions depend only on residues
modulo the radical. In the remaining case \(m\) is squarefree and
coprime to \(H\), and changing variables to \(Hv+3\) gives the coefficient
\(e(-3cH^{-1}/m)\mu(m)/\varphi(m)\), with the value one at \(m=1\).
For \(m\mid W\) this equals the Fourier coefficient of the periodic
model. The other grid frequencies together contribute \(O(W\log(2W))\)
by geometric summation; \(W=\exp(O(z))=P_0^{o(1)}\). When \(m\nmid W\),
the nearest grid point contributes \(O(mW)\), using frequency separation
at least \(1/(mW)\) from \(c/m\). A nonzero prime-weight coefficient in
this case has a prime divisor of \(m\) above \(z\), and hence magnitude
\(O(1/z)\). Replacing the integral by the corresponding unweighted
exponential sum costs \(O(1+U|\beta|)\).

On minor arcs expand \({\bf1}_{y\equiv3\ (H)}\) by its \(H\) additive
characters. The total of the absolute coefficients is one, and the
resulting frequencies on \(y\asymp P\) are \(\theta=(\alpha+k)/H\).
None has a reduced approximation with denominator at most \(L^T\) and
error at most \(2L^T/P\), since multiplication by \(H\) would put
\(\alpha\) on a major arc (take \(P=HP_0\) exactly). Dirichlet
approximation with cutoff \(\lfloor P/L^T\rfloor\) and Vaughan's prime
sum bound then give \(O(P L^{4-T/2}+P^{4/5}L^4)\) for each endpoint
sum. Choose \(T\) so this is \(o(U/z)\). For the model, the nearest
frequency with reduced denominator \(m>L^T\) contributes at most
\(O(U/\sqrt m)\). A nearest frequency of smaller denominator is at
distance greater than \(2L^T/P_0\), and contributes \(O(P_0/L^T)\).
The remaining frequencies again cost \(O(W\log(2W))\). This proves (2)
with constants independent of \(j\).

## Prime variance and the main term

Let \(F(N)\) be the convolution at \(N=Du+v\) of the smaller-prime
weight from (2), restricted to primes in \(I\), with
\(\Lambda(4v+3) f(4v+3)\). Let \(F_0\) use the periodic model
\(\omega(u)=W{\bf1}_{(Hu+3,W)=1}/\varphi(W)\) in its place.
Parseval and (2) give
\[
       \sum_N|F(N)-F_0(N)|^2\ll_a bU^2 L^{-2/5}.
\]
Indeed the larger-prime weight has squared norm \(O(bL)\) by the
prime number theorem on a window of length at least \(x/L^{O_a(1)}\).
[Convolution estimate](scalar_group_density_one.md#replacing-the-weight-on-the-smaller-prime)

The period \(W\) gives the modulus \(Q=4DW=x^{1/2+o(1)}\) with
\(\log\operatorname{rad}(Q)=O_a(L^{7/10})\). Apply the
[smoothed variance estimate](scalar_group_prime_variance.md) to this
modulus. In computing the model at \(N\), each \(u_0\bmod W\)
specifies the residue \(b_0'=4N+3-4Du_0\bmod Q\) for \(q\).
Dropping nonunit classes gives a lower bound. The total variance
error on a period \(DW\) is at most \(W^2\sum_{b_0'}|E_{b_0'}|^2\)
in squared norm, since \(\sum_{u_0\bmod W}\omega(u_0)=W\).
The cell costs \(O(b/(DW))\) periods. After division by \(bU^2\)
the variance bound is \(O_a((DW/\varphi(Q))\exp(-c(\log x)^{1/10}))\),
which is \(o(L^{-2/5})\).

Keep \(n\) with \((n-1,\ell H)=1\). Then \(4N+3\) is coprime to
\(D\), since \(4N+3=n-4\ell gH-1\). Every odd prime of \(D\) therefore
sees \(b_0'\) as a fixed unit. At a prime \(s\mid W\), \(\omega\)
forbids one class of \(u_0\) and the requirement on \(b_0'\) forbids at
most one additional class. Write \(\nu_s\) for the size of this union.
The principal weight divided by \(\varphi(Q)\) is
\[
 \frac1{2D}\prod_{s\mid W}
       \frac{1-\nu_s/s}{(1-1/s)^2}
   \prod_{s\mid D,\ s>2,\ s\nmid W}(1-1/s)^{-1}
 \ \ge\ \frac1{2D}\prod_{s>2}\left(1-\frac1{(s-1)^2}\right),
\]
where products run over primes. The last product is positive and
independent of \(H\). In particular the denominator is \(D\), with no
further factor from the restriction on \(p\).

If a primitive real exceptional conductor has some prime divisor
\(s\ge5\) outside \(D\), then \(s\mid W\) and \(H\) is a unit there.
The Legendre-symbol average at this prime has magnitude at most
\(1/(s-2)\le1/3\): the zero of \(b_0'\) contributes zero to the complete
sum, and excluding the other forbidden class removes at most one sign.
Otherwise the primitive conductor divides \(24\operatorname{rad}(\ell H)\)
and is \(O(L^{4a})\), since a primitive real conductor has squarefree
odd part and its two-part divides eight. Siegel's theorem with exponent
smaller than \(1/(8a)\) gives \((1-\beta_*)\log x\to\infty\) uniformly
in this range, so \(\int f(y)y^{\beta_*-1}\,dy=o(I_f)\). Thus the
principal term after subtracting the possible exception is at least
\(cU\), with an absolute \(c>0\) after fixing the bump. The threshold
in \(X\) may be ineffective. [Exceptional-character argument](scalar_group_density_one.md#a-lower-bound-for-the-main-term)

For this fixed \(j\), the squared errors leave at most
\(O_a(bL^{-2/5})\) retained integers per cell without a positive
representation. To require that \(q\) also be prime, remove every target
represented with \(q\) a proper prime power. There are at most
\(O(\sqrt{x}\log x)\) such powers up to the end of its support. For
each there are \(O(U)\) possible \(u\) in the cell. The extra loss is
\(O(b\sqrt{x}\log x/D)=o_a(bL^{-2/5})\). Summing over the cells
gives \(O_a(XL^{-2/5})\), uniformly in the chosen prime exponent.

## Removing the forced residue classes

Every odd prime \(s\mid 3^j+1\) has \(\operatorname{ord}_s(3)=2j\):
the order divides \(2j\) but not \(j\), and order two would force
\(s\mid4\). In particular \(s\equiv1\pmod{2j}\). There are \(O(j)\)
such primes by the size of \(H\), and the \(i\)-th smallest is at least
\(2ji+1\). Hence the fraction of classes with \((n-1,H)>1\) among
multiples of four is at most \(O(\log j/j)\) on a full period of the
odd part \(A_j=(3^j+1)/4\). The odd parts \(A_j\) are pairwise coprime
for distinct prime exponents, again by the multiplicative order.

Remove \(n\equiv1\pmod\ell\), at a cost of \(O(X/\ell+1)\).
Over all primes \(j\in[J,2J]\) the product of the odd moduli is at most
\(\exp(O(J^2))=X^{o(1)}\). On its complete periods the Chinese
remainder theorem makes the exclusions independent. Their simultaneous
relative frequency is at most
\[
   (C\log J/J)^{\pi(2J)-\pi(J)+O(1)}
              \le \exp(-(1+o(1))J)=L^{-a/\log3+o(1)},
\]
by the prime number theorem. The incomplete period costs \(X^{o(1)}\)
lengths. In fact most lengths have many available exponents. Write
\(k\sim J/\log J\) for the number of primes in this range. Over a period,
the fraction excluded by at least half the exponents is at most
\(2^k(C\log J/J)^{k/2}\), by summing the CRT bound over the subsets.
This is \(\exp(-(1/2+o(1))J)=o(L^{-2/5})\), since \(a>2\). The
incomplete period still costs at most its full length. The sum of the
analytic exceptional counts over the \(k\) exponents is
\(O_a(kXL^{-2/5})\). Thus at most \(O_a(XL^{-2/5})\) lengths occur in
at least one quarter of those analytic exceptional sets. Every other
retained length has a representation for at least \(k/4\) exponents.

## A smaller exceptional set

The same widths can be obtained outside
\(O_a(X(\log L)^2/L)\) multiples of four in the interval. In the proof
above take \(J=5a\log L/(4\log3)\) and
\(z=L/(C_a\log L)\), with \(C_a\) a sufficiently large fixed constant.
This choice still has \(L^a\le H\le L^{3a}\). Now \(W=\exp(O(z))=P_0^{o(1)}\),
so the major-arc grid separation, minor-arc estimate and proof of (2)
are unchanged at this larger cutoff. The convolution variance divided
by \(bU^2\) is \(O_a(L/z^2)=O_a((\log L)^2/L)\).

For the fixed-modulus variance use the proof of the
[nonexceptional zero estimate](scalar_group_prime_variance.md#the-nonexceptional-zeros)
with the new radical bound \(\log\operatorname{rad}(Q)\le C_0z+O_a(\log L)\),
where \(C_0\) is absolute. In that proof the exponent \(1.35\) in the
zero count uses only \(Q\le x^{0.51}\), still true since \(\log W=o(L)\).
The explicit-formula errors and the fixed power \(L^{O_a(1)}\) in its
bound (4) do not depend on \(C_a\). The zero-free width \(\Delta\) through
height \(x^{1/20}\) satisfies \(\Delta\log x\gg C_a\log L\) for large
\(X\), because \(L^{3/4}(\log L)^{3/4}=o(z)\). After the density integral
the resulting bound contains \(\exp(-0.65\Delta\log x)\). Choose \(C_a\)
to make this absorb the fixed power of \(L\), the factor \(DW/\varphi(Q)\),
and a further \(L^2\). The normalized variance error is then \(O_a(L^{-2})\).
The exceptional real character is treated as before.
[Thorner and Zaman, equations (2.1) and (3.1)](https://arxiv.org/html/2108.10878#S3.SS1)

The prime-power loss and the \(\ell\) exclusion are both \(o(X/L)\)
after summing the cells for each exponent. The CRT bound for losing
at least half the exponents is now
\(\exp(-(1/2+o(1))J)=L^{-5a/(8\log3)+o(1)}=o(1/L)\), since \(a>2\).
Averaging the analytic exceptional counts over the exponents proves
the sharpened estimate, again with at least one quarter of them
supplying representations at each retained length.
