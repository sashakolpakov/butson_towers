# Scalar transfer with a dyadic width below the square root

Write \(r(n)\) for the greatest number of mutually perpendicular sign
rows of length \(n\). Fix \(7/15<\gamma<1/2\), \(\alpha>0\) and
\(J>2\alpha\). At every sufficiently large multiple of four \(n\),
put \(L=\log n\), take a power of two \(t\asymp L^\alpha\), set
\(X=n/t\), and take a power of two \(g\asymp X^\gamma\). These choices
can be made before looking for a prime. There are
\[
               \gg_{\gamma,\alpha,J}\frac{g}{t L^{2J+1}}
\]
distinct primes \(p\equiv3\bmod4\) giving the following transfer.
Here and below the constants in the comparisons defining \(t,g\)
are fixed. Put
\[
 h=p+1,\qquad \ell=t-1,\qquad G=gh,\qquad M=n-\ell G.
\]
Then \(4\mid M\), \(M\sim n/t\), and each prime gives a distinct \(M\).
If \(u\) orthogonal sign rows are available at length \(M\), the
transfer gives \(\ell u\) orthogonal sign rows at length \(n\). In
particular,
\[
           \frac{r(n)}n\ \ge\
           \bigl(1-O(L^{-\alpha}+L^{\alpha-J})\bigr)
           \frac{r(M)}M.                                      \tag{1}
\]
The estimate concerns a single transfer. An application of (1) with
a full donor at every target would also require a Hadamard order
among the resulting values of \(M\).

## Which primes give nonnegative design weights?

Let \(K=\lfloor g/L^J\rfloor\), \(P=X/g\), and \(B=K/t\).
Take the interval \(I\) of \(p\) defined by
\[
            \frac{X}{g-K}\ \le\ p+1\ \le\ \frac{X}{g-2K}.
\]
It lies in \([P,2P]\) for large \(n\) and has length
\(\asymp P K/g\). Count primes in \(I\) for which
\[
        \left\lfloor\frac{X}{p+1}\right\rfloor
        -\left\lfloor\frac{X-B}{p+1}\right\rfloor=1.           \tag{2}
\]
Since \(B/P\to0\), the left side is always zero or one. At a hit
put \(a=\lfloor X/h\rfloor,\ c=(n-tah)/4,\ b=g-a-c\). These are
integers because \(4\mid n,t\). The intervals give
\[
           K\le g-a\le 2K+1,\qquad 0\le c<tB/4=K/4.
\]
Thus \(a,b,c\) are nonnegative, sum to \(g\), and satisfy
\(tah+4c=n\). The symmetric Walsh matrix of order \(t\), the Paley
input of order \(h\), and the order-\(g\) orthogonal design with these
weights give the scalar group construction. Its physical square has
Gram \(nI-M(I_G\otimes J_\ell)\). For \(u\le r(M)\), append one
length-\(M\) sign row to all the physical rows of a group, using
distinct orthogonal tails on \(u\) groups. This gives the stated
\(\ell u\) rows. [Scalar group construction](scalar_group_deficit.md)

For the sizes, \(d=tG-n\asymp nK/g>0\),
\(G=(n+d)/t\) and \(M=G-d\). In particular
\[
             n-\ell M=M+\ell d=O(n/t+t n K/g).
\]
As \(tK/g\to0\) this proves that \(M\sim n/t>0\), and it yields (1).
Also \(4\mid G,M\) and \(M\le G\), as required for assigning groups.

## A reciprocal exponential sum in the residue class

Write \(e(v)=\exp(2\pi i v)\) and
\(W(d)=\Lambda(d)\mathbf1_{d\equiv3\bmod4}\). The von Mangoldt
function is denoted by \(\Lambda\) in this note. For a real \(x\)
equal to \(X\) or \(X-B\), take
\[
          H=\left\lceil(P^2/x)(\log X)^C\right\rceil
\]
with any fixed \(C>0\). We have \(x\sim X,\ P^2/x\to\infty\) and
\(P\le x^{8/15}\) for all sufficiently large \(n\), by the strict
inequalities on \(\gamma\). For each interval \(I'\subseteq[P,2P]\)
and each dyadic frequency block \(v\asymp V\) in \(1\le v\le H\),
\[
 \frac1V\sum_{v\asymp V}
      \left|\sum_{d\in I'} W(d)e(vx/d)\right|
                  \ll_{\epsilon,C} x^{7/15+\epsilon}.          \tag{3}
\]
A truncated last block is allowed by setting the omitted coefficients
to zero. The frequency \(v=1\) can be written as \(2(x/2)\) in the
numerator of the phase, so a block with integer lower endpoint one
also covers that case.

Here are the details of (3). On odd integers the indicator in \(W\)
is half the difference of the principal and nonprincipal characters
modulo four. Both characters vanish on even integers. Apply Vaughan's
identity to \(\Lambda\) with both cutoffs \(P^{1/3}\). In the
convolutions \(\mu_{\le P^{1/3}}*\log\) and
\(\mu_{\le P^{1/3}}*\Lambda_{\le P^{1/3}}*1\), combine the short
factors in the second convolution, obtaining a coefficient at an
index at most \(P^{2/3}\). If this index is at most \(P^{1/3}\), keep
it as the outer factor of a Type I sum. Otherwise both factors have
sizes between constant multiples of \(P^{1/3}\) and \(P^{2/3}\).
The convolution \(\mu_{>P^{1/3}}*(\Lambda_{>P^{1/3}}*1)\) also
has two factors in that range on the product interval. Their
coefficients are \(O_\epsilon(P^\epsilon)\). The term
\(\Lambda_{\le P^{1/3}}\) has no support in \(I'\).

For Type I write \(d=ms\) with \(m\le P^{1/3}\). Sum over \(s\) in
its allowed interval, splitting modulo four and removing a possible
\(\log s\) weight by partial summation. Put \(F=vx/P\). On this
interval the second derivative of the phase in the long variable
has magnitude \(\asymp F/(P/m)^2\), also after passing to the
progression with fixed step four. The second-derivative test and
summation over \(m\) give
\[
       \ll P^\epsilon(P^{1/3}\sqrt F+P/\sqrt F).
\]
Here \(x/P\le F\ll P(\log X)^C\), so this is
\(O_\epsilon(x^\epsilon(P^{5/6}+P^{3/2}/\sqrt x))\).

For Type II use dyadic factor lengths \(U\le V_2\), with
\(UV_2\asymp P\) and \(U\gg P^{1/3}\). Each character factors into
the two coefficients. To handle the absolute value in (3), allow
an arbitrary coefficient of modulus at most one on each frequency.
The product restriction \(d\in I'\) can be removed by truncated
Perron summation at the two half-integer endpoints enclosing its
integer indices. Use height \(x^{10}\) and real part \(1/\log x\).
The multiplier on each factor separates into a power of that
factor, bounded in modulus, and the integral costs \(O(\log x)\).
The half-integer distances to products make the truncation error
\(O(x^{-2})\) after summing the coefficients. This works for every
subinterval occurring in partial summation.

The phase on a resulting box is the monomial \(v x/(ms)\) of size
\(\asymp Vx/P\). Both trilinear estimates below permit arbitrary
bounded coefficients on the isolated variable and on the other two
variables jointly. The exponents on the two factor variables are
\(-1,-1\), and that on the frequency is \(1\). In particular the
isolated exponent is neither zero nor one, and all three are
nonzero. All three lengths are at least one and all parameters are
bounded by powers of \(x\). The factor \(P^\epsilon\) in the arithmetic
coefficients can be absorbed by taking a smaller \(\epsilon\) in the
estimates. [Zhang, Lemmas 2.1 and 2.5](https://arxiv.org/pdf/2303.12347#page=5)

For \(U\le P^{3/8}\), isolate the **longer** factor in the
Cao–Zhai estimate with exponent pair \((1/2,1/2)\). In the notation
of their Lemma 7 take \(\alpha=-1,\ \beta_1=-1,\ \beta_2=1\),
putting the frequency last. These choices also satisfy
\(\alpha\notin\mathbb N\) and \(\alpha(\beta_1-1)\beta_2\ne0\).
After dividing
by \(V\), the bound, up to \(x^\epsilon\), is
\[
 (x^{1/2}U^2 V_2^{3/2})^{1/3}
   +U\sqrt{V_2}+\sqrt U\,V_2+P^{3/2}/\sqrt x
 \ \ll\ x^{1/6}P^{9/16}+P^{5/6}+P^{3/2}/\sqrt x.
\]
Negative powers of \(V\) were bounded by one.
[Cao and Zhai, Lemma 7](https://www.numdam.org/article/JTNB_1998__10_2_287_0.pdf)

For \(U\ge P^{3/8}\) isolate the **shorter** factor in the
Robert–Sargos estimate. In the same normalization it gives
\[
 (xU V_2^2)^{1/4}
   +U V_2^{3/4}+\sqrt U\,V_2+P^{3/2}/\sqrt x
 \ \ll\ x^{1/4}P^{13/32}+P^{7/8}+P^{3/2}/\sqrt x.
\]
Since \(P\le x^{8/15}\), all terms in both estimates and the
Type I estimate are \(O(x^{7/15})\) before the \(x^\epsilon\)
factor. The logarithmic number of boxes is absorbed into that
factor, proving (3). [Robert and Sargos, Theorem 1](https://perso.univ-st-etienne.fr/rool6510/robert-2006-crelle.pdf#page=2)

## Counting the primes

For the required denominator \(d+1\), multiply the summand of (3)
by \(e(-vx/[d(d+1)])\). Partial summation on \(d\), followed by the
triangle inequality and (3) on the initial subintervals, costs
\(O(1+Vx/P^2)\). Indeed the multiplier is bounded by one and its
derivative has magnitude \(O(Vx/P^3)\) throughout \([P,2P]\).
This factor is at most a fixed power of \(\log X\). Thus (3) holds
with \(d+1\) in place of \(d\) after enlarging \(\epsilon\).

Let \(\psi(u)=u-\lfloor u\rfloor-1/2\). Vaaler's trigonometric
approximation through frequency \(H\) has nonconstant coefficients
\(O(1/|v|)\). Its pointwise error is bounded by a nonnegative
Fejér polynomial with constant term \(O(1/H)\) and the other
coefficients \(O(1/H)\). This includes integer arguments. Since
\(W\ge0\), the bound on blocks of frequencies, also valid for
negative frequencies by conjugation, gives uniformly in \(I'\)
\[
 \left|\sum_{d\in I'} W(d)\psi(x/(d+1))\right|
     \ll_{\epsilon,C} P\log P/H+x^{7/15+\epsilon}.              \tag{4}
\]
[Vaaler's bounds in Zhang, Lemma 2.3](https://arxiv.org/pdf/2303.12347#page=6)

Apply (4) on \(I\) at \(x=X\) and at \(x=X-B\). The \(W\)-weighted
sum of the left side of (2) equals
\[
     B\sum_{d\in I}\frac{W(d)}{d+1}
      +O_{\epsilon,C}\bigl(gL^{1-C}+X^{7/15+\epsilon}\bigr).
\]
The prime number theorem modulo four with an arbitrary logarithmic
saving applies on \(I\), whose length is comparable to \(P/L^J\).
The main term is therefore \(\asymp B K/g\asymp g/(tL^{2J})\).
Take \(C>2J+\alpha+3\) and \(0<\epsilon<\gamma-7/15\). The error
is smaller than the main term. Proper prime powers have total weight
\(O(\sqrt P\,(\log P)^2)\) in this range, and (2) counts each at
most once. Removing them and dividing by \(O(\log P)\) proves the
asserted lower bound for distinct primes.
