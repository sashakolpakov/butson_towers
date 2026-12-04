# A smoothed prime count averaged over residue classes of one modulus

Let \(L=\log x\), let \(C>0\) be fixed, and suppose
\[
   xL^{-C}\le B\le x,\qquad 2\le Q\le x^{0.51},\qquad
   \log\operatorname{rad}(Q)\le C L^{7/10}.
\]
Here \(\operatorname{rad}(Q)\) is the product of the distinct prime
divisors of \(Q\). Let \(0\le f\le1\) be smooth, supported in
\([x,x+B]\), with \(\|f^{(k)}\|_\infty\le C_k B^{-k}\) for each
\(k\). Write \(F(s)=\int_0^\infty f(u)u^{s-1}\,du\). For a reduced
residue \(a\bmod Q\) set
\[
 E_a=\sum_{k\equiv a\ (Q)}\Lambda(k)f(k)
       -\frac{F(1)-\chi_*(a)F(\beta_*)}{\varphi(Q)} .
\]
The second term in the numerator is present only for the possible
simple real exceptional zero \(\beta_*\) of the product of the
Dirichlet \(L\)-functions modulo \(Q\), with its unique real character
\(\chi_*\). Uniformly in these parameters, for some \(c>0\),
\[
      \sum_{(a,Q)=1}|E_a|^2
      \ll \frac{B^2}{\varphi(Q)}\exp\{-c L^{1/5}\}.              \tag{1}
\]
The constants can depend on \(C\) and on the derivative bounds.
The sum runs over the reduced classes of this one modulus. In
particular, (1) applies when \(Q=x^{1/2+o(1)}\) in the stated range
of radicals. [Definition of the exceptional zero and character](https://arxiv.org/html/2108.10878#S1.SS1)

## The character sums

Let \(\psi_f(\chi)=\sum_k\Lambda(k)\chi(k)f(k)\).
If \(\chi\bmod Q\) is induced by the primitive character
\(\chi'\bmod q\), their sums differ by at most
\(\omega(Q)\log(2x)=O(L^2)\). Indeed only prime powers at primes
dividing \(Q\) enter the difference, and the sum of their weights
at a given prime is at most \(\log(2x)\). Each primitive character
of conductor dividing \(Q\) induces exactly one character modulo
\(Q\). In the open critical strip their zeros agree, with
multiplicities, since the omitted Euler factors vanish only on
\(\Re s=0\).

For a primitive character, Mellin inversion applied to
\(-L'/L(s,\chi')\) gives
\[
  \psi_f(\chi')=\mathbf 1_{q=1}F(1)-\sum_{\rho} F(\rho)+O(L^{O_C(1)}).
                                                               \tag{2}
\]
The sum is over nontrivial zeros. To see the error in (2), integrate
first on \(\Re s=2\) and move to \(\Re s=-1/2\). A trivial zero
at zero contributes at most \(|F(0)|\ll B/x\).
The functional equation, Stirling's formula and absolute convergence
on the reflected line \(\Re s=3/2\) bound the logarithmic derivative
on \(\Re s=-1/2\) by \(O(\log(2q(|\Im s|+2)))\).
Repeated integration by parts in the Mellin integral gives, uniformly for
\(-1/2\le\sigma\le2\) and every fixed \(j\),
\[
 |F(\sigma+i\gamma)|
       \ll_j Bx^{\sigma-1}(1+|\gamma|B/x)^{-j}.                 \tag{3}
\]
This controls the integral on the new line and makes the zero sum
absolutely convergent. The same shift for the conductor-one character
uses the pole of the zeta function. [Helfgott, smoothed explicit formulas for Dirichlet characters](https://arxiv.org/abs/1305.2897)

Put \(T=x^{1/20}\). For each primitive character, the number of zeros
with \(v\le |\Im\rho|<v+1\) is
\(O(\log(2Q(v+2)))\), by differencing the usual zero count; the
classical zeta zero count gives this also at conductor one. By (3)
the zeros above \(T\) contribute at most
\[
  O_j\!\left(B(x/B)^j T^{1-j}\log(2QT)\right)=O(Bx^{-2})
\]
per character on taking, for instance, \(j=80\) and \(x\) sufficiently
large. The sum of the squares of these errors and the errors in (2)
over at most \(x^{0.51}\) characters is \(o(B^2 x^{-1/4})\).
[Bennett, Martin, O'Bryant and Rechnitzer, zero counts in terms of conductor and height](https://arxiv.org/abs/2005.02989)

## The nonexceptional zeros

Remove \(\beta_*\) from (2) if it is present. For each character,
apply Cauchy–Schwarz to the remaining zeros up to \(T\), using
\(\sum_\rho(1+|\Im\rho|)^{-2}\ll\log(2Q)\), by the same unit
interval count. Bound the other factor using (3) with \(j=2\) and
\(x/B\le L^C\). Thus their total squared contribution over all
characters, divided by \(B^2\), is at most
\[
             L^{O_C(1)}
             \sum_\chi\sum_{\substack{|\gamma|\le T\\\rho\ne\beta_*}}
                                     x^{-2(1-\beta)},            \tag{4}
\]
where \(\rho=\beta+i\gamma\). Zeros with \(\beta\le1/2\) contribute
at most \(O(x^{-1}QT\log(2QT))\) inside (4), since the sum of their
counts over all characters is \(O(QT\log(2QT))\).

For the remaining zeros write \(N_Q(\sigma,T)\) for their count,
including all characters and, for an upper bound, including the
exceptional zero. Thorner and Zaman's log-free estimate gives
\[
  N_Q(\sigma,T)\ll (QT)^{(12/5+0.01)(1-\sigma)}
                  \le x^{1.35(1-\sigma)}
                  \qquad(1/2\le\sigma\le1).
\]
Here \(QT\le x^{0.56}\), and \(0.56(12/5+0.01)<1.35\).
Their form of Iwaniec's zero-free region, applied to the same fixed
modulus, places every nonexceptional zero of height at most \(T\)
in \(\beta\le1-\delta\), with
\[
  \delta\gg\big[\log\operatorname{rad}(Q)
           +(\log(QT))^{3/4}(\log\log(QT))^{3/4}\big]^{-1}.
\]
In particular \(\delta L\gg L^{1/5}\) under our hypotheses.
[Thorner and Zaman, Theorem 2.1, equation (2.1)](https://arxiv.org/html/2108.10878#S2) ·
[Iwaniec's zero-free region, equation (3.1) and the exception specified in Theorem 2.3](https://arxiv.org/html/2108.10878#S3.SS1)

For \(1/2<\beta\le1-\delta\), expand the summand in (4) as
\(x^{-1}+2L\int_{1/2}^{\beta}x^{-2(1-\sigma)}\,d\sigma\).
After summing, the integral term is at most
\[
       O\!\left(L\int_{1/2}^{1-\delta}x^{-0.65(1-\sigma)}
                    \,d\sigma\right)
       \ll \exp(-0.65\delta L).
\]
The boundary terms are bounded by the same \(O(x^{-1}QT\log(2QT))\)
as before. Reducing \(c\) absorbs the fixed power of \(L\) in (4).
Together with (2) this proves
\[
 \sum_{\chi\bmod Q}
   \left|\psi_f(\chi)-\mathbf1_{\chi=\chi_0}F(1)
                    +\mathbf1_{\chi=\chi_*}F(\beta_*)\right|^2
        \ll B^2\exp(-cL^{1/5}).
\]
When the exceptional zero exists its single contribution has been
retained explicitly. Parseval for characters of
\((\mathbb Z/Q\mathbb Z)^\times\) divides the last bound by
\(\varphi(Q)\), which proves (1).
