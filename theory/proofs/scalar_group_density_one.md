# Almost every admissible length has a near-full partial Hadamard matrix

Let \(r(n)\) be the maximum number of mutually orthogonal sign rows
of length \(n\). For each fixed \(A>0\),
\[
 \#\{X\le n\le 2X:\ 4\mid n,\quad n-r(n)>n/(\log n)^A\}
       \ll_A X/(\log X)^{2/5}.
                                                               \tag{1}
\]
At the lengths covered by the proof there is also a rational square
of Gram \(nI_n\) with all its entries outside one square of side at
most \(n/(\log n)^A\) equal to signs. The count in (1) gives relative
density one in every fixed admissible residue class modulo a power
of two, and in every fixed-ratio interval. A separate argument
gives the smaller deficit \(n^{7/8+o(1)}\) on a positive proportion
of lengths. [Positive proportion with a power saving](scalar_group_interval.md)

## Choosing both Paley inputs

Write \(L=\log X,\ a_*=A+2\). Take a prime \(\ell\equiv3\bmod4\)
between \(L^{a_*}/2\) and \(L^{a_*}\), using the prime number
theorem at modulus four. At order \(t=\ell+1\) the Paley conference
matrix and the signed involution from the scalar group proof give
a symmetric Hadamard matrix. Take a power of two
\(g\asymp X^{1/2}L^{a_*+3}\). Put
\[
 D=\ell g,\qquad K=\lfloor g/L^{2a_*+2}\rfloor,\qquad
 B=X/L^{2a_*+2}.
\]
We count representations
\[
          n=D(p+1)+(q+1),\qquad p,q\equiv3\pmod4              \tag{2}
\]
by primes or prime powers. Both supply Paley matrices. The fact
that \(q+1\) is a Hadamard order will allow us to take all the rows
in the [smaller-order transfer](scalar_group_deficit.md).

Cover \([X,2X]\) by \(O(X/B)\) intervals of radius \(B/100\)
with centers \(n_0\) in \([X,2X]\). Within one such interval use
the real reference values
\[
 h_0=\frac{n_0}{t(g-K)},\qquad d_0=tKh_0,\qquad
 M_0=gh_0-d_0,\qquad n_0=Dh_0+M_0 .
\]
Here \(d_0/B\) lies between \(1-o(1)\) and \(2+o(1)\).
Take a fixed rescaled smooth bump \(f\), between zero and one, supported
on \(|q+1-M_0|\le B/100\), of integral \(I_f\asymp B\) and with
\(\|f^{(k)}\|_\infty\ll_k B^{-k}\). Set \(p=4u+3,\ q=4v+3\)
and take \(u\) in the interval \(\mathcal I\) defined by
\(|4u+4-h_0|\le B/(10D)\). Its length is \(U\asymp B/D\).
For any represented \(n\) in the target interval, the support of
\(f(q)\) already forces \(u\in\mathcal I\). The \(u\) have size
\(P\asymp X/(tg)\), with \(U\asymp P/L^{2a_*+2}\). The \(q\)
have size \(x\asymp X/t\), and \(B\ge x/(\log x)^{O_A(1)}\).

For such a representation put \(h=p+1,\ M=q+1,\ d=gh-M\).
Then \(d=d_0+O(B/100+Bg/(10D))\asymp B\), so
\(0<d=o(gh)\). The integers
\[
 a=\lfloor n/(th)\rfloor,\qquad c=(n-tah)/4,\qquad b=g-a-c
\]
satisfy \(g-a=\lceil d/(th)\rceil\asymp K\), whereas
\(0\le c<th/4\ll X/g=o(K)\). This gives the full orthogonal
design with nonnegative weights needed for the transfer. Consequently
\[
 r(n)\ge\ell M,\qquad n-\ell M=M+\ell d
       \ll X/t+tB=o\bigl(X/L^A\bigr).
\]
The same transfer gives the claimed rational square. It remains to
prove that (2) has a representation for all but \(O_A(BL^{-2/5})\) of the
admissible lengths in each interval, uniformly in the center.

## Replacing the weight on the smaller prime

Put \(N=n/4-D-1\), so (2) becomes \(N=Du+v\). Write \(\Lambda\)
for the von Mangoldt function. Let \(W\) be the product of the odd
primes at most \(L^{7/10}\), and put
\[
       \omega(u)=\frac{W}{\varphi(W)}\,{\bf1}_{(4u+3,W)=1}.
\]
Let \(F(N)\) be the convolution along \(N=Du+v\) with weights
\({\bf1}_{\mathcal I}(u)\Lambda(4u+3)/2\) and
\(\Lambda(4v+3) f(4v+3)\). Write \(F_0\) for the convolution after
replacing \(\Lambda(4u+3)/2\) by \(\omega(u)\). The Fourier
approximation on \(\mathcal I\) has uniform error \(O_A(U/L^{7/10})\).
The sum of squares of the second weight is \(O(BL)\), by
\(\Lambda(y)\le\log y\) and the prime number theorem on an interval
of length \(B\ge x/(\log x)^{O_A(1)}\). In the Fourier transform of
the convolution the first frequency is multiplied by \(D\).
Parseval therefore gives
\[
                 \sum_{N\in\mathbb Z}|F(N)-F_0(N)|^2\ll_A BU^2L^{-2/5}.
                                                               \tag{3}
\]
[Uniform approximation on the prime interval](scalar_group_prime_fourier.md)

## The model on residue classes

Put \(Q=4DW\). This modulus satisfies
\[
        Q=x^{1/2+o(1)},\qquad
        \log\operatorname{rad}(Q)=O((\log x)^{7/10}).
\]
Indeed \(\ell\le L^{a_*}\) is the only odd prime dividing \(D\), and
\(\log W=O(L^{7/10})\). For any reduced class \(b\bmod Q\) let
\(S_b=\sum_{y\equiv b\ (Q)}\Lambda(y)f(y)\). The fixed-modulus
mean-square estimate gives
\[
 S_b=\frac{I_f-\chi_*(b) I_*}{\varphi(Q)}+E_b,\qquad
 \sum_{(b,Q)=1}|E_b|^2
       \ll_A\frac{B^2}{\varphi(Q)}\exp(-c(\log x)^{1/10}).     \tag{4}
\]
The starred term occurs only for a possible exceptional real
character and its zero \(\beta_*\), with \(I_*=\int f(y)y^{\beta_*-1}dy\).
In particular \(0\le I_*\le I_f\).
[Proof of the smoothed prime variance estimate](scalar_group_prime_variance.md)

For \(N\) in the target interval, the support of \(f\) ensures the
condition \(u\in\mathcal I\). At a fixed residue \(u_0\bmod W\)
the variable \(y=4v+3\) runs over the class
\(b=4N+3-4Du_0\bmod Q\). Dropping nonreduced classes gives a
lower bound for \(F_0(N)\), since both weights are nonnegative.
Extend \(E_b\) by zero on those classes. The accumulated error
\(\mathcal E(N)=\sum_{u_0\bmod W}\omega(u_0)E_{4N+3-4Du_0}\)
is periodic modulo \(DW\). The triangle inequality for the
Euclidean norm on these residues and \(\sum_{u_0}\omega(u_0)=W\)
give
\[
 \sum_{N\bmod DW}|\mathcal E(N)|^2\le W^2\sum_{(b,Q)=1}|E_b|^2 .
\]
The target \(N\)-interval has length \(\asymp B\gg DW\). Summing
over its periods, the upper bound from (4), divided by \(BU^2\),
is \(O_A((DW/\varphi(Q))\exp(-c(\log x)^{1/10}))=o_A(L^{-2/5})\).

## A lower bound for the main term

First omit those \(N\) with \((4N+3,D)>1\). This excludes one
class modulo \(\ell\), hence \(O(B/\ell+1)=o_A(BL^{-2/5})\)
integers, uniformly in the center.

For any remaining \(N\), let \(T_N\) be the sum of \(\omega(u_0)\)
over \(u_0\bmod W\) for which \(b=4N+3-4Du_0\) is coprime to
\(Q\). At each \(s\mid W\), let \(\nu_s\) count the forbidden
residues. The weight excludes one value of \(u_0\), and \(b\)
excludes at most one more. If \(s\mid D\), only the first
exclusion occurs. By the Chinese remainder theorem,
\[
 \frac{T_N}{\varphi(Q)}
  =\frac1{2D}
    \prod_{s\mid W}\frac{1-\nu_s/s}{(1-1/s)^2}
    \prod_{\substack{s\mid D,\ s\ {\rm odd\ prime}\\s\nmid W}}
                                  (1-1/s)^{-1}
  \ \ge\ \frac1{2D}\prod_{s>2\ {\rm prime}}
                          \left(1-\frac1{(s-1)^2}\right).
\]
Here and in the first product \(s\mid W\) refers to prime divisors.
The last product converges to a positive number. Thus the principal
contribution to \(F_0(N)\) is at least a fixed multiple of \(B/D\).

If an exceptional real character occurs, let \(q_*\) be its primitive
conductor. Suppose some odd prime \(s\ge5\) divides \(q_*\) but
does not divide \(D\). Then \(s\mid W\). On this factor the
primitive character is the Legendre symbol. As \(u_0\) varies
modulo \(s\), the value \(4N+3-4Du_0\) takes every residue once.
Among the allowed residues its Legendre symbols sum to zero or
to a number of absolute value one. Indeed the zero of this linear
form contributes zero to the complete character sum, and the other
excluded point removes at most one sign. There are at least \(s-2\)
allowed residues. The character average on this factor has absolute
value at most \(1/(s-2)\le1/3\). The Chinese remainder theorem makes
this factor independent of all the others. At the two-part of the
conductor the argument is constant because \(8\mid4D\).
Consequently the exceptional contribution has magnitude at most
one third of the principal contribution.

Otherwise the primitive real conductor satisfies
\(q_*\le24\operatorname{rad}(t-1)\le24(t-1)\), since its odd part
is squarefree and its two-part divides eight. Siegel's theorem gives
\(1-\beta_*\gg_\delta q_*^{-\delta}\) for every fixed \(\delta>0\).
Taking \(\delta<1/(2a_*)\) gives \(I_*/I_f=o_A(1)\) uniformly
in this case. The resulting lower bound is asymptotic and can have
an ineffective threshold. [Thorner and Zaman, discussion of Siegel's bound](https://arxiv.org/html/2108.10878#S1)

We have now bounded the main term below by \(cU\) for an absolute
\(c>0\) and every retained \(N\) in the cell. The two mean-square
error estimates show that at most \(O_A(BL^{-2/5})\) of these \(N\) can
have \(F(N)<cU/2\), after decreasing the absolute constant if needed.
A positive \(F(N)\) supplies two prime powers,
both \(3\bmod4\), so (2) gives the claimed sign rows. Summing the
uniform exceptional count over the \(O(X/B)\) cells proves (1).
For fixed \(C>0\) the conclusion also holds in every interval
\([X,X+Y]\) with \(X/(\log X)^C\le Y\le X\), with \(O_{A,C}(Y/L^{2/5})\)
exceptions. Apply the proof with \(A\) replaced by \(A+C+1\);
then \(B=o(Y)\), and \(O(Y/B)\) of the same cells cover the interval.

## The pair probability at these lengths

There is also a sampling statement at each of the lengths satisfying
\(F(N)\ge cU/2\). Every term of \(F(N)\) is \(O(L^2)\), and each
choice of \(u\) determines \(v=N-Du\). Thus at least
\(\gg U/L^2\) different integers \(u\in\mathcal I\) give eligible
Paley inputs at that particular length. Sampling \(u\) uniformly
and testing the two inputs has success probability \(\gg1/L^2\)
per draw. With \(\lceil L^3\rceil\) independent draws the probability
of finding parameters for the partial matrix is at least \(1-X^{-c'}\)
for some \(c'>0\). This sampling probability is distinct from the
probability of choosing a represented length in (1).

For each represented \(n\), write \(w=n-\ell M\). Duplicate \(w\)
different rows of the partial matrix to make a full sign square.
Exactly \(w\) unordered row pairs fail orthogonality. Hence
\[
     p_{\rm row}=\frac{2w}{n(n-1)}
         \le\frac{2}{(n-1)(\log n)^A}
\]
for all sufficiently large represented \(n\). For the uniform
choice between the row and column axes, the other Gram matters.
The \(w\) duplicate pairs force at least \(n^2/(4w)\) failed column
pairs, so this particular square cannot cross the mixed threshold.
The density in (1) refers to choosing a length. Obtaining the
mixed estimate on full squares at each prescribed length remains open.
[Pair bound on both axes](gram_pair_threshold.md#proof)

Verheiden proved that a partial Hadamard matrix missing at most
seven rows extends to a full matrix under the admissible order
condition. The partial matrix constructed here still has
\(w\ge M\asymp X/t\) rows to fill. Reaching the fixed-codimension
completion theorem would require a further reduction in that number.
[Verheiden, *Arithmetical Properties of Combinatorial Matrices*](https://thesis.caltech.edu/2899/)
