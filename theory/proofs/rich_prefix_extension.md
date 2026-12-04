# Extending a prescribed orthogonal sign frame

Let \(P\) have \(t\ge2\) perpendicular sign rows of length \(n\), where
\(4\mid n\). Normalize its first row to all plus signs by multiplying
columns by signs. There are \(M=2^{t-1}\) possible column patterns in
this normalization. Write \(f_\alpha\) for the multiplicity of pattern
\(\alpha\), including zero counts, and \(d=\binom{t-1}{2}\).

**Theorem.** Suppose \(\min_\alpha f_\alpha\ge d\) and
\(n/M\ge\max(2d,C)\) for a sufficiently large absolute constant \(C\).
Set \(K\) to the largest power of two at most \(n/(32M)\). One can append
\(K-1>n/(64M)-1\) mutually perpendicular sign rows perpendicular to
every row of \(P\), retaining all original entries. There are at least
\(2^{(n-4M-6K)/2}\) distinct choices of the next labelled sign row that
admit this many appended rows in total.

For any fixed \(\epsilon>0\), a uniformly chosen labelled \(t\)-row
orthogonal frame satisfies the hypotheses with probability
\(1-\exp(-\Omega(n/M))\) whenever \(M\le n^{1-\epsilon}\) and \(n\)
is sufficiently large. The theorem guarantees a continuation of a
prescribed prefix. The size of that continuation falls short of the
known unconditional near-half bound for freely chosen rows.
[The near-half construction](partial_row_join.md)

There is also a guarantee for choosing rows one at a time. Starting
from the all-plus row, uniform sampling among perpendicular sign rows
reaches \(c\sqrt{n/\log n}\) rows with probability \(1-\exp(-\Omega(n))\)
for an absolute \(c>0\). Its proof appears in the last section.

## Matching columns of two frames

Write \(A\) for the matrix of the \(M\) normalized column patterns of
\(P\). We first find an integer vector \(u\) such that
\[
 Au=0,\qquad u_\alpha\equiv f_\alpha\bmod2,\qquad
 |u_\alpha|\le d,\qquad \|u\|_1\le4M .                        \tag{1}
\]
Index the patterns by the \((t-1)\)-bit cube, using a bit one for a
minus sign. Over \(\mathbb F_2\), \(f\bmod2\) is orthogonal to every
affine function. Its total is even, and each coordinate bit is one
on exactly \(n/2\) columns since its row is perpendicular to the first.
The indicators of coordinate square faces span the orthogonal
complement of the affine functions. Indeed, a function orthogonal to
every face has all mixed second differences zero. Its difference in
each coordinate is then constant, so the function is affine. This
also handles the one-dimensional cube, where the complement is zero.

Choose a basis from these face indicators and express \(f\bmod2\) as
a sum of at most \(M\) distinct members. On each selected face assign
coefficients \(+1,-1,-1,+1\) in binary order on its two varying
coordinates. The resulting four columns of \(A\) sum to zero with
these signs, coordinate by coordinate. Adding the signed indicators
gives (1), since at most \(d\) coordinate square faces meet any vertex.

Consider another normalized sign frame of the same width, whose
distinct column patterns are the columns of \(B\) and have counts
\(g_\beta\). Suppose \(Bv=0\), \(v\equiv g\bmod2\), and
\(|v_\beta|\le g_\beta\). Choose types \(\alpha_0,\beta_0\) satisfying
\[
 f_{\alpha_0}-|u_{\alpha_0}|\ge\|v\|_1,\qquad
 g_{\beta_0}-|v_{\beta_0}|\ge\|u\|_1 .
\]
Build the integer table \(D=u e_{\beta_0}^{\mathsf T}
+e_{\alpha_0}v^{\mathsf T}\). Its row and column sums have parities
\(f\) and \(g\), because the all-plus first pattern coordinates give
\(\sum u_\alpha=\sum v_\beta=0\). Its absolute entries fit within both
sets of multiplicities. Match \(|D_{\alpha\beta}|\) columns of the two
types with orientation \(\operatorname{sgn}D_{\alpha\beta}\) on the
second frame. The unused margins on both sides are even and have equal
total. Pair equal types on each side, match the pairs arbitrarily, and
use opposite orientations on the two matches in each pair.

This assigns every column of the second frame to a physical position
and a sign. The cross Gram is exactly \(ADB^{\mathsf T}=0\). All row
inner products within the second frame are preserved. Independently
reversing the two orientations on any unused pair changes its first
appended row and preserves every required inner product.

## Choosing the second frame

Take \(h=2\lfloor(n-4K)/(2K)\rfloor\) copies of an order-\(K\)
Sylvester matrix, keeping \(K-1\) rows including the all-ones row.
There remain \(R=n-hK\) positions, where \(4K\le R<6K\) and \(4\mid R\).
At every sufficiently large such \(R\) there are \(R/2-o(R)\) mutually
orthogonal sign rows of length \(R\), so we can choose \(K\). Normalize
their first row to all ones and retain their first \(K-1\) rows.
Concatenate the \(h\) Walsh pieces and this residual frame.
[Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

In the residual frame let \(v_\beta\) be the sum of the omitted
\(K\)-th row over positions of type \(\beta\). Its orthogonality gives
\(Bv=0\), and \(\|v\|_1\le R\). Since the Walsh pieces occur an even
number of times, \(v\equiv g\bmod2\). Their all-plus columns supply
at least \(h\ge n/K-6\ge4M\) occurrences of one type \(\beta_0\)
beyond \(|v_{\beta_0}|\). A most frequent type \(\alpha_0\) of \(P\)
has \(f_{\alpha_0}\ge n/M\). From \(d\le n/(2M)\) we obtain
\(f_{\alpha_0}-|u_{\alpha_0}|\ge n/(2M)\ge16K>R\). The matching
therefore applies. Undoing the first column normalization on both
frames restores the original \(P\).

At most \(\|u\|_1+\|v\|_1\le4M+R\) positions were used before
matching the pairs. Flipping those pairs independently proves the
claim about possible next rows. This count distinguishes labelled
rows, including rows related by symmetries of the fixed prefix.

## A uniform initial frame

First choose all entries independently and normalize the first row.
The \(n\) column patterns are independent and uniform on the \(M\)
types. A binomial tail estimate and a union bound give
\(\Pr(\min f_\alpha<n/(2M))\le M\exp(-n/(8M))\).
Conditioning on row orthogonality produces the normalized pattern
counts of a uniform labelled partial Hadamard matrix.

Write \(s=\binom t2\). The conditioning event has probability
\[
 (1+o(1))\,2^{2s-t+1}(2\pi n)^{-s/2}
\]
for fixed \(t\ge2\) as \(n\) tends to infinity through multiples of
four, by de Launey and Levin. For growing \(t\), Davis's Theorem 1.1
gives the same asymptotic when \((n/4)/t^3\to\infty\). His row-count
parameter is \(t\) here and his width parameter is \(n/4\). Thus
conditioning costs at most \(\exp(O(t^2\log n))\) in our range
\(t=O(\log n)\). Since \(n/M\ge n^\epsilon\), the conditional chance
of a deficient count is \(\exp(-\Omega(n/M))\). On the complementary
event \(n/(2M)\) eventually exceeds \(d\), proving the assertion.
[de Launey and Levin, Theorem 2](https://arxiv.org/abs/1003.4003) ·
[Davis, Theorem 1.1 and Corollary 4.1](https://arxiv.org/html/2603.30013v1#S1)

There are more possible first steps under this stronger multiplicity
bound. In type \(\alpha\), choose any \((f_\alpha+u_\alpha)/2\) places
for a plus sign. The resulting row is perpendicular to \(P\) by (1).
The lower bound \(f_\alpha\ge n/(2M)\) and \(|u_\alpha|\le d\) put
each binomial coefficient within a constant factor of its central
one for large \(n\). Moving at most \(d+1\) places costs a factor
\(\exp(-O((d+1)^2/f_\alpha))\), by the consecutive coefficient ratios.
The product over all types gives at least \(2^{n-O(M\log n)}\) distinct
next rows. Each one splits every type into counts
\((f_\alpha\pm u_\alpha)/2\). With \(M\le n^{1-\epsilon}\), the smaller
counts still exceed \(\binom t2\) for large \(n\), and the size
condition in the theorem holds with \(2M\) types. Every such next row
therefore has a certified continuation of at least \(n/(128M)-1\)
further rows. No assumption about the existence of a full matrix at
width \(n\) enters either extension.

## Choosing each next row uniformly

Start with the all-plus row. At each step choose uniformly from all
sign rows perpendicular to the rows already chosen, stopping if the
set is empty. There are absolute constants \(a,b,C>0\) such that, for
every sufficiently large \(n\) divisible by four and
\(s=\lfloor a\sqrt{n/\log n}\rfloor\), this process reaches \(s\) rows
with probability at least \(1-e^{-bn}\). On the same event every prefix
of length \(1\le j\le s\) has at least \(2^n e^{-Cj\log n}\) eligible
next rows. This is a statement about the exact uniform distribution
on eligible rows. One implementation proposes independent uniform
sign words. Cap the number of proposals at step \(j\) at
\(\lceil n e^{Cj\log n}\rceil\). At a prefix satisfying the bound,
the chance of using up the cap is at most \(e^{-n}\), and the first
accepted word is uniform among the eligible ones. The capped
algorithm therefore reaches \(s\) with the same exponential form
of success bound in at most \(\exp(O(\sqrt{n\log n}))\) bit operations,
including the inner-product checks.

For comparison, take an independent random \(j\)-row array with its
first row fixed at all plus. Its columns \(x_\ell\) are independent
copies of \(x=(1,\varepsilon_2,\ldots,\varepsilon_j)\), with the
\(\varepsilon_i\) independent uniform signs. Work on the torus
\((\mathbb R/2\pi\mathbb Z)^j\) with Euclidean distance modulo periods.
Let \(G\) consist of the points \(g=(\pi/2)k\) with \(k\) integral and
\(\sum_i k_i\) even. Set \(\rho=\pi/(4\sqrt j)\). Except on an event
of probability at most \(\exp(C_1j\log(2j)-b_1n)\),
\[
 \frac1n\sum_{\ell=1}^n\sin^2(\theta\cdot x_\ell)\ \ge\ b_2/j
 \qquad\text{whenever }\operatorname{dist}(\theta,G)\ge\rho.       \tag{2}
\]
All constants here and below can be taken absolute.

To prove (2), write \(Y=\sin^2(\theta\cdot x)\). Independence gives
\(2\mathbb EY=1-\prod_i\cos(2\theta_i)\). Choose a nearest grid
point \((\pi/2)k\) without a parity restriction, and write \(u\) for
the displacement, so \(|u_i|\le\pi/4\). If \(\sum k_i\) is odd,
\(\mathbb EY\ge1/2\). If it is even, write \(r=\|u\|_2\). The bound
\(\cos(2u_i)\le e^{-2u_i^2}\) gives
\(\mathbb EY\ge(1-e^{-2r^2})/2\). For \(r\le1\), we also have
\(\mathbb EY^2\le\mathbb E(u\cdot x)^4\le3r^4\): each
\(((\pi/2)k)\cdot x\) is a multiple of \(\pi\), and expanding the fourth
power gives the stated moment even with \(x_1=1\). Paley–Zygmund now
gives \(\Pr(Y\ge c_1r^2)\ge c_2\) when \(0<r\le1\). In the remaining
cases with a mean bounded below, \(0\le Y\le1\) gives
\(\Pr(Y\ge c_1)\ge c_2\). Consequently, wherever
\(\operatorname{dist}(\theta,G)\ge\rho/2\), at least a fixed fraction
of the \(n\) independent columns satisfy \(Y\ge c_3/j\), except with
probability \(e^{-c_4n}\), by the binomial tail bound.

Use a torus grid of coordinate spacing at most \(\gamma j^{-2}\),
with \(\gamma>0\) a sufficiently small absolute constant. It has
\(\exp(O(j\log(2j)))\) points. Every point at distance at least \(\rho\)
from \(G\) has a grid point within \(\gamma j^{-3/2}\) and at distance
at least \(\rho/2\) from \(G\). Each summand in (2) is
\(\sqrt j\)-Lipschitz. Extending the lower bound on the grid to the
whole region proves (2).

Now fix an orthogonal prefix satisfying (2). The fraction \(p_j\) of
sign words perpendicular to it is the normalized torus integral of
\(\Phi(\theta)=\prod_{\ell=1}^n\cos(\theta\cdot x_\ell)\), by Fourier
inversion on \(\mathbb Z^j\). Outside the \(\rho\)-balls about \(G\),
\(|\Phi|\le e^{-b_2n/(2j)}\) by (2). Inside these balls every factor
has the sign it has at the center, since
\(|(\theta-g)\cdot x_\ell|\le\sqrt j\,\rho=\pi/4\). Their product at
the center equals \(\exp(i g\cdot\sum_\ell x_\ell)=\exp(i n g_1)=1\),
using the first all-plus row, row orthogonality and \(4\mid n\).
Thus discarding contributions from these balls away from zero costs
nothing in a lower bound.

The cube \(\|\theta\|_\infty\le1/\sqrt{nj}\) lies in the ball about
zero for the stated \(j\le s\) at large \(n\). Here each
\(|\theta\cdot x_\ell|\le\sqrt{j/n}\), and orthogonality gives
\(\sum_\ell(\theta\cdot x_\ell)^2=n\|\theta\|_2^2\le1\). Since
\(\log\cos z\ge-z^2\) for \(|z|\le1/2\), we obtain
\[
 p_j\ \ge\ e^{-1}(\pi\sqrt{nj})^{-j}-e^{-b_2n/(2j)}
       \ \ge\ e^{-Cj\log n}.
\]
The last inequality holds uniformly for \(1\le j\le s\) after choosing
\(a\) sufficiently small. Multiplying by \(2^n\) counts eligible rows.

Finally, relative to the independent array with first row fixed,
the probability of any particular orthogonal history of length \(j\)
under the sequential law is weighted by \(\prod_{i<j}p_i^{-1}\).
If \(j\) is the first failure of (2), all earlier prefixes have the
lower bound above, so this weight is at most \(\exp(Cj^2\log n)\).
By (2) the probability of a first failure at \(j\) is therefore at
most \(\exp(Cj^2\log n+C_1j\log(2j)-b_1n)\). Taking \(a\) smaller if
necessary and summing up to \(s\) gives \(e^{-bn}\). At every earlier
prefix satisfying (2), the positive value of \(p_j\) permits a next
step. This proves both assertions for the sequential law.

## How close is sequential row sampling to a uniform orthogonal frame?

Keep the first row fixed at all plus signs. For \(2\le t\le
a\sqrt{n/\log n}\), the law of the sampler through row \(t\) has total
variation distance \(O(t^4/n^2+e^{-bn})\) from the uniform law on
labelled orthogonal frames with this first row. Count early termination
as a separate outcome. Independent uniform column signs give the same
comparison for frames with an unrestricted first row.

In fact, the number of labelled \(t\times n\) orthogonal sign frames
with unrestricted first row is
\[
 2^{nt+(t-1)^2}(2\pi n)^{-t(t-1)/4}
 \exp\!\left(-\frac{t(t-1)(2t-1)}{24n}\right)
 \left(1+O(t^4/n^2+e^{-bn})\right).
\]
At the cubic scale \(t^3/n\to\lambda\) the exponential tends to
\(e^{-\lambda/12}\). Davis obtained the first correction to the
Gaussian count in this regime by estimating the Fourier integral for
all row pairs at once. Here the Fourier integral involves one row at a
time. [Davis, Theorem 1.1](https://arxiv.org/html/2603.30013v1#S1)

To evaluate the integral at a prefix \(X\) of \(j\) rows satisfying
(2), translate each peak ball to the origin. All \(2^{2j-1}\) integrals
are equal because their factors pick up signs with product one.
Let \(Z\sim N(0,I_j/n)\), \(v=X^{\mathsf T}Z\), and
\(T=\sum_\ell v_\ell^4/12\). Orthogonality gives
\(\sum_\ell v_\ell^2=n\|Z\|^2\). The integral on one ball, divided by
\((2\pi n)^{-j/2}\), is therefore the Gaussian expectation of
\(\exp(\sum_\ell[\log\cos v_\ell+v_\ell^2/2])\) restricted to
\(\|Z\|\le\rho\). Here \(|v_\ell|\le\pi/4\).
On this interval \(\log\cos u+u^2/2=-u^4/12+O(|u|^6)\), and
both \(\log\cos u+u^2/2\) and \(-u^4/12\) are nonpositive. The
exponential is 1-Lipschitz on that half-line. Replacing the integrand
by \(e^{-T}\) thus costs \(O(\mathbb E\sum_\ell |v_\ell|^6)
=O(j^3/n^2)\). Removing the ball restriction now costs at most
\(\Pr(n\|Z\|^2>n\rho^2)\le 2^{j/2}e^{-n\rho^2/4}\), by the Gaussian
moment generating function.

The covariance \(D=X^{\mathsf T}X/n\) of \(v\) is a rank-\(j\) orthogonal
projection with diagonal \(j/n\). Hence \(\mathbb E T=j^2/(4n)\).
For two coordinates the Gaussian fourth-moment covariance is
\[
 \operatorname{Cov}(v_k^4,v_l^4)
 =72(j/n)^2D_{kl}^2+24D_{kl}^4 .
\]
This follows by pairing the eight Gaussian factors, with either two
or four pairs crossing between coordinates. Since
\(\sum_{kl}D_{kl}^2=j\) and \(|D_{kl}|\le j/n\), we get
\(\operatorname{Var} T=O(j^3/n^2)\). Taylor expansion about
\(\mathbb ET\), using \(0\le(e^{-x})''\le1\) for \(x\ge0\), gives
\(\mathbb E e^{-T}=e^{-j^2/(4n)}+O(j^3/n^2)\).
The Gaussian tail and the integral outside all peak balls are
negligible even relative to \((2\pi n)^{-j/2}n^{-3}\), after
decreasing \(a\) if necessary. This proves, uniformly at each such
orthogonal prefix,
\[
 p_j = L_j\bigl(1+O(j^3/n^2)\bigr),\qquad
 L_j=2^{2j-1}(2\pi n)^{-j/2}e^{-j^2/(4n)} .
\]

Let \(G\) mean that (2) holds at every prefix through \(t\).
Under independent signs with the first row fixed,
\(\Pr(G^c)\le e^{-b_0 n}\) by the grid estimate. For the sampler the
preceding section gives the same form of bound. The probability under
independent signs of an orthogonal history in \(G\) equals
\(\mathbb E_{\rm seq}[\mathbf 1_G\prod_{j<t}p_j]\).
On \(G\) the product is \(\prod_{j<t}L_j\) to relative error
\(O(t^4/n^2)\). Since \(\log\prod_{j<t}L_j\ge-Ct^2\log n\),
the independent probability of orthogonal histories outside \(G\)
is exponentially small even relative to this product when \(a\)
is small enough. Multiplying by the number \(2^{nt}\) of unrestricted
arrays yields the count above. On \(G\) the uniform orthogonal law
and the sequential sampler now give each history the same probability up to that
relative error. Both laws give exponentially small mass to its
complement, proving the total variation bound.

## An exact second moment with every column pattern present

Let \(P\) be a prescribed \(k\times n\) matrix of mutually perpendicular
sign rows, with \(4\mid n\). Normalize its first row to all plus signs.
The \(M=2^{k-1}\) possible column patterns then have multiplicities
\(f_i\). If \(n\) is sufficiently large and **every \(f_i\ge64\)**, there
is a probability distribution on sign rows \(v\) perpendicular to \(P\)
such that
\[
 \mathbb E v=0,\qquad
 \mathbb E vv^{\mathsf T}
     =\frac{n}{n-k}\left(I_n-\frac{P^{\mathsf T}P}{n}\right).       \tag{3}
\]
Here \(v\) is written as a column. Thus every unit vector in the
orthogonal complement of the prefix has the same expected squared
inner product with the new row. The distribution has finite support.
On every supported row the imbalance \(s_i\), the sum of the new signs
on the \(f_i\) positions of type \(i\), satisfies
\[
 |s_i|\le \tfrac32\sqrt{f_i}+\epsilon_n f_i+32
             \le \tfrac34 f_i,\qquad
 \epsilon_n=O\!\left((\log n)^{3/2}/\sqrt n\right).                 \tag{4}
\]
The constants are uniform over \(k\) and the prescribed entries.
Multiplying each coordinate of the new row by the original first-row
sign undoes the normalization and conjugates (3) by the same diagonal
sign matrix. This restores the prescribed prefix.

### A basis of square faces with at most eight faces at each vertex

Put \(h=k-1\). Index the types by vertices \(x\) of the \(h\)-cube
and form the integer matrix whose column at \(x\) is \((1,x)\). On a
coordinate square, the coefficients \(+1,-1,-1,+1\) in binary order
annihilate this matrix. There is a set of \(2^h-h-1\) such signed
faces which forms a kernel basis over \(\mathbb R\) and, after reduction,
over \(\mathbb F_2\). At most eight of the chosen faces meet any vertex.

Start with the empty basis in dimension zero. To pass from dimension
\(h\) to \(h+1\), copy the basis into both layers. In each of the \(h\)
old coordinate directions, choose one edge of the old cube and join
its two copies to make a new square. At every stage the degrees in the
two layers agree. In one layer the total degree before the last choice
is at most \(4(2^h-h-1)+2h<4\cdot2^h\). Fewer than \(2^{h-1}\)
vertices can therefore have degree eight. The \(2^{h-1}\) edges in the
chosen direction are disjoint, so some edge has both endpoints below
degree eight. Use that edge. Dimension zero requires no edge choice.

To see independence, apply the old column matrix \((1,x)\) to the
restriction of a proposed relation to the first layer. Each old face
maps to zero, and the new square in direction \(j\) maps to the signed
unit vector in that bit coordinate. The new coefficients all vanish,
over either field. The two copied bases then give independence of the
old faces. The resulting count is \(2^{h+1}-(h+1)-1\). It equals the
kernel dimension since the zero vertex and the single-bit vertices
give affine rank \(h+2\) in dimension \(h+1\).

Write \(V\) for the real matrix of chosen signed face columns, \(U\) for
the sign-pattern matrix with columns \((1,(-1)^{x_1},\ldots,(-1)^{x_h})\),
and \(F=\operatorname{diag}(f_i)\). The real kernel of \(U\) equals
that of \((1,x)\), so the columns of \(V\) span it. The vector
\(f\bmod2\) lies in the bit-matrix kernel. Indeed the total is \(n\)
and each bit is one at \(n/2\) positions, all even integers. Choose
coefficients in \(\{0,1\}\) for \(f\bmod2\) in the face basis. Adding
the corresponding signed faces over the integers gives
\[
 Uu=0,\qquad u\equiv f\bmod2,\qquad |u_i|\le8 .
\]
Also \(\|VV^{\mathsf T}\|_\infty\le32\), where this norm denotes the
largest absolute row sum. Each row meets at most eight face columns
and each such column has four entries of magnitude one.

### Rounding cell sums with a specified covariance

Given a real \(y\in\ker U\), write \(y=u+2Vt\). Independently round
each \(t_j\) to an integer \(b_j\) with mean \(t_j\), variance exactly
\(1/4\), and \(|b_j-t_j|\le2\). For this, the two-point distribution
on \(\lfloor t_j\rfloor,\lceil t_j\rceil\) with the required mean
has variance at most \(1/4\), with variance zero at an integer. The
distribution with the same mean on
\(\lfloor t_j\rfloor-1,\lceil t_j\rceil+1\) has variance at least one.
A mixture attains variance \(1/4\). Then \(s=u+2Vb\) has the required
parities, lies in \(\ker U\), and satisfies
\[
  \mathbb E[s\mid y]=y,\qquad
  \operatorname{Cov}(s\mid y)=VV^{\mathsf T},\qquad
  |s_i-y_i|\le32 .                                                  \tag{5}
\]
The middle identity allows us to subtract the rounding contribution
in advance.

Let \(\lambda=n/(n-k)\). The desired second moment of the cell sums is
\[
 \Sigma=\lambda\left(F-FU^{\mathsf T}UF/n\right).
\]
We construct a centered real \(y\) of covariance
\(\Sigma-VV^{\mathsf T}\). Put
\[
  J=I_M-F^{1/2}U^{\mathsf T}UF^{1/2}/n,\qquad
  R=F^{-1/2}VV^{\mathsf T}F^{-1/2}/\lambda .
\]
The prefix identity \(UFU^{\mathsf T}=nI_k\) makes \(J\) an orthogonal
projection. Since \(UV=0\), \(JR=RJ=R\). Moreover
\(\|R\|_\infty\le32/\min_i f_i\le1/2\). For
\(H=(I_M-R)^{1/2}-I_M\), the convergent binomial series gives
\(\|H\|_\infty\le1-\sqrt{1-\|R\|_\infty}<0.3\) and \(JH=HJ=H\).
Consequently \((J+H)^2=J-R\).

Let \(W\) be the Walsh sign matrix with \(WW^{\mathsf T}=MI_M\).
Choose fixed signs \(\sigma_i\) so that for all \(M\) rows \(z\) of
\(W\) and all \(k\) rows \(r\) of \(U\),
\[
  \left|\sum_i U_{ri}\sqrt{f_i}\,\sigma_i W_{zi}\right|
                  \le\sqrt{2n\log(4kM)} .                          \tag{6}
\]
Independent fair signs satisfy each inequality except with probability
at most \(1/(2kM)\), by the sign-sum tail bound and \(\sum_i f_i=n\).
The union bound proves existence. Choose \(z\) uniformly and set
\(\xi_i=\eta\sigma_iW_{zi}\) with a common independent fair sign \(\eta\).
Then \(\mathbb E\xi=0\), \(\mathbb E\xi\xi^{\mathsf T}=I_M\). Define
\[
              y=\sqrt\lambda\,F^{1/2}(J+H)\xi .
\]
It lies in \(\ker U\), and the square of \(J+H\) gives its claimed
covariance. To bound its entries, the \(I_M+H\) part before the
projection subtraction costs at most \(1.3\sqrt{\lambda f_i}\).
By (6) the subtracted part costs at most
\(f_i k\sqrt{2\lambda\log(4kM)/n}\).
Every type occurs, so \(k\le1+\log_2 n\) and \(\lambda=1+o(1)\)
uniformly. We can take \(\epsilon_n\) in (4) to be the maximum of
\(k\sqrt{2\lambda\log(4kM)/n}\) over this range. For all sufficiently
large \(n\) we have \(\epsilon_n\le1/16\) and
\(1.3\sqrt{\lambda}\le3/2\). Now (5) proves (4), since \(f_i\ge64\).
The rounded sums therefore fit in their cells, with mean zero and
second moment exactly \(\Sigma\).

Within each cell independently, place its \((f_i+s_i)/2\) plus signs
uniformly and fill the remaining positions with minus signs. The new
row is perpendicular to the prefix because \(Us=0\). For positions in
distinct cells \(i,j\), its expected sign product is
\(\Sigma_{ij}/(f_i f_j)=-\lambda (U^{\mathsf T}U)_{ij}/n\).
For two distinct positions in cell \(i\), it is
\((\Sigma_{ii}-f_i)/(f_i(f_i-1))=-\lambda k/n\), since
\((U^{\mathsf T}U)_{ii}=k\) and \(\lambda-1=\lambda k/n\).
Each diagonal entry is one. These are exactly the entries of (3).

### How many successive rows retain this exact moment?

Starting from a prefix with least multiplicity \(f_*\ge64\), the
construction gives at least
\(\max(0,\lfloor\log_2 f_*\rfloor-11)\) successive rows with (3)
conditional on the entire previous history. Every supported choice
retains all types through this depth. Starting from the all-plus row
at any sufficiently large multiple of four, we have \(f_*=n\).
We can therefore reach \(\lfloor\log_2 n\rfloor-11\) splits with the
exact moment at each step. At that point the number of types is between
\(n/4096\) and \(n/2048\), each still present at least 64 times.

Indeed, a cell of size \(f\ge64\) splits into sizes \(f'=(f\pm s_i)/2\).
Both satisfy \(f'\ge f/8\) by (4), and
\[
       f'\ge (1-\epsilon_n)f/2-\tfrac34\sqrt f-16 .
\]
Write \(q=\sqrt{(1-\epsilon_n)/2}\). If \(\sqrt{f'}<q\sqrt f\),
the difference is at most
\[
 \frac{(3/4)\sqrt f+16}{q\sqrt f+\sqrt{f'}}
 \le \frac{3/4+16/\sqrt f}{\sqrt{15/32}+1/\sqrt8}<3 .
\]
Thus \(\sqrt{f'}\ge q\sqrt f-3\) for both children. Iterating down
any branch gives \(\sqrt{f_t}\ge q^t\sqrt{f_*}-3/(1-q)\) as long as
the preceding cells have size at least 64. Here \(3/(1-q)<11\), and
\((1-\epsilon_n)^{t/2}\ge1/2\) uniformly for \(t\le\log_2 n\), since
\(\epsilon_n\log n\to0\). For \(t\le\lfloor\log_2 f_*\rfloor-11\)
the resulting lower bound on \(\sqrt{f_t}\) exceeds
\(2^{11/2}/2-11>8\). This closes the induction for every branch.
The statement describes a weighted choice of perpendicular rows.
The uniform sampler above has its own estimates, and full completion
at every sufficiently large admissible order remains open.

## A prefix of square-root length with an exact complementary second moment

At every sufficiently large \(n\) divisible by four, one can choose
\(k>\sqrt n/100\) mutually perpendicular sign rows and a probability
distribution on the sign rows perpendicular to them satisfying (3).
Equivalently, there is an isotropic law on projective sign rows in
which each of these \(k\) directions has weight exactly \(1/n\).
This theorem constructs the prefix and the law together. Equation (3)
controls the second moment of one further row. The support need not
contain a full orthogonal basis.

### A criterion for integer sums in the cells

Group the positions of a prescribed \(k\times n\) prefix \(P\) into
\(s\) nonempty cells, each having a constant sign column \(u_i\).
Identical columns may occupy separate cells. Put \(U=[u_1,\ldots,u_s]\),
\(f_i=\#\{\text{positions in cell }i\}\), \(F=\operatorname{diag}(f_i)\)
and \(f_*=\min_i f_i\). Then \(UFU^{\mathsf T}=nI_k\). Suppose
there is an integer \(t_0\in\ker U\) with \(t_0\equiv f\bmod2\).
Let \(V\) consist of independent integral columns spanning the real
kernel of \(U\), and let \(m\) be the least power of two at least \(s\).
If \(n\ge2k\) and
\[
 f_*\ \ge\
 \max\{\|V\|_{\rm op}^2,\ 8\|V\|_\infty,\ 16\log(4sm),\ 2\},        \tag{7}
\]
then (3) holds for a centered finite law on perpendicular sign rows.
Here \(\|V\|_\infty\) is the maximum absolute row sum, and \(\log\)
is natural. The criterion requires no integral spanning property.

Indeed, put \(\lambda=n/(n-k)\) and
\(\Sigma=\lambda(F-FU^{\mathsf T}UF/n)\), the required second
moment for the cell sums. The matrix
\(J=I-F^{1/2}U^{\mathsf T}UF^{1/2}/n\) projects orthogonally onto
\(\ker(UF^{1/2})\), which contains the columns of \(F^{-1/2}V\).
Since \(\|F^{-1/2}V\|_{\rm op}^2\le1\), we have
\(\lambda J\succeq F^{-1/2}VV^{\mathsf T}F^{-1/2}\). Thus
\(C=(\Sigma-VV^{\mathsf T})^{1/2}\) is real, has range in \(\ker U\),
and each squared row norm is at most \(\Sigma_{ii}\le2f_i\).

Retain \(s\) columns of the order-\(m\) Walsh matrix. Choose fixed
column signs so that for every resulting Walsh row \(z\) and each \(i\),
\[
                 |(Cz)_i|\le\sqrt{4 f_i\log(4sm)}\le f_i/2 .
\]
Independent fair column signs violate any one of these \(sm\)
inequalities with probability at most \(1/(2sm)\), by Hoeffding's
inequality. Now choose a row \(z\) uniformly and multiply it by an
independent fair sign. The resulting \(z\) is centered with second
moment \(I_s\), so \(y=Cz\) has covariance \(\Sigma-VV^{\mathsf T}\).

Write \(y=t_0+2Vx\). Use the coordinate rounding from (5), with
conditional mean \(x_j\), variance \(1/4\) and error at most two,
independently over \(j\). The resulting cell sums \(t=t_0+2Vb\)
have mean zero and covariance \(\Sigma\). They satisfy \(Ut=0\),
\(t\equiv f\bmod2\), and
\(|t_i|\le f_i/2+4\|V\|_\infty\le f_i\). Place the plus signs
uniformly in each cell, independently given \(t\). The calculation
after (6) gives (3) for these cells as well. Give this law mass
\((n-k)/n\) and each projective row of \(P\) mass \(1/n\).
The two second moments add to \(I_n\), as asserted.

### Choosing the prefix at every admissible order

Take \(k\) to be the largest power of two at most \(\sqrt n/50\).
Let \(A\) be a skew Hadamard matrix of order \(k\), so that
\(A+A^{\mathsf T}=2I_k\). Such a matrix exists at every dyadic order.
Starting from \([1]\), use the block rows \((A,A)\) and
\((-A^{\mathsf T},A^{\mathsf T})\) to double the order while
preserving both identities. Then \(A'=A-2I_k=-A^{\mathsf T}\)
is also Hadamard. Take \(q=3^{2j+1}\) to be the smallest such power
at least \(k\), with \(j\ge0\). Paley I gives a matrix of order
\(b=q+1\), where \(k<b\le10k\) and \(b\equiv4\bmod8\).
Let \(B\) be any \(k\) of its rows.
[Paley, *On orthogonal matrices*](https://doi.org/10.1002/sapm1933121311)

Use \(U=[A,A',B]\) and \(s=2k+b\le12k\). With the \(s\times k\)
matrix \(T\) formed by stacking \(I_k,-I_k,0\), we have \(UT=2I_k\).
The integral matrix \(2I_s-TU\) takes values in \(\ker U\) and acts
as \(2I_s\) on this kernel. Choose independent columns spanning its
image to form \(V\). Since \(UU^{\mathsf T}=sI_k\) and
\(\|T\|_{\rm op}=\sqrt2\),
\[
 \|V\|_{\rm op}^2\le(2+\sqrt{2s})^2,\qquad
 \|V\|_\infty\le 2+s .
\]
All terms on the right of (7) are at most \(200k\) for large \(k\).

Repeat each column of \(A,A'\) exactly \(f\) times and each column
of \(B\) exactly \(g\) times. We need \(2kf+bg=n\) with \(f\) even
and \(f,g\ge200k\). First reserve \(200k\) copies in every cell.
The residual \(n-200ks\) is divisible by four and at least \(kb\),
since \(n\ge2500k^2\). As \(\gcd(k,b/4)=1\), the two-integer
Frobenius bound expresses the residual as \(4kx+by\) with
\(x,y\ge0\) integers. Take \(f=200k+2x,\ g=200k+y\). The resulting
rows have Gram matrix \(nI_k\). For the parity condition of (7)
use zero in all cells if \(g\) is even. If \(g\) is odd, use zero
on the first two groups and an omitted Paley row on the last group.
This proves the assertion for the chosen \(k>\sqrt n/100\).

## At least \(cn/\log n\) rows with an exact complementary second moment

There is an absolute \(c>0\) such that at every sufficiently large
multiple of four \(n\), an isotropic law on projective sign directions
of length \(n\) gives at least \(cn/\log n\) directions weight \(1/n\).
The construction chooses these orthogonal rows and a finite law on
their common perpendicular sign rows. If \(P\) denotes the chosen
\(r\)-row prefix, the latter law has second moment
\[
               \lambda(I_n-P^{\mathsf T}P/n),\qquad
               \lambda=\frac{n}{n-r}.
\]
Giving this law mass \((n-r)/n\) and the chosen rows weight \(1/n\)
proves the assertion. Completing the prefix to a Hadamard matrix would
require \(n-r\) mutually orthogonal rows from its complement.

### Choosing the orders and multiplicities

Fix \(F=10^6\). For \(L\ge1\) put \(t=L+1,\ H=4\cdot9^L\), and
choose \(L\) maximal subject to \(n\ge2(F+16)tH\). Take \(r=H/2\).
For \(0\le j\le L\) set
\[
     k_j=\lceil(L-j)\log_2 9\rceil,\qquad h_j=4\cdot2^{k_j}9^j.
\]
All \(h_j\) lie in \([H,2H)\). Turyn constructed Hadamard matrices
of order \(4\cdot3^{2j}\), and repeated Walsh doubling supplies
each \(h_j\). Fix such a matrix \(A_j\), and select its first \(r\)
rows. The next possible value of \(tH\) is \(9(t+1)H\). Thus
maximality gives \(r\gg n/t\gg n/\log n\).
[Turyn, *A special class of Williamson matrices and difference sets*](https://www.sciencedirect.com/science/article/pii/0097316584900839)

We can repeat each column of \(A_j\) an integer \(f_j\ge F\) times
so that \(\sum_j h_j f_j=n\). First reserve \(F\) copies in every
group. The greatest common divisor of \(h_0,\ldots,h_j\) is
\(g_j=4\cdot2^{k_j}\), since \(h_0\) is a power of two and \(9^j\)
is odd. Work backwards with a residual divisible by \(g_j\), starting
with \(g_L=4\). Subtract \(b_j h_j\) to make it divisible by
\(g_{j-1}\), using \(0\le b_j<g_{j-1}/g_j\le16\). This is possible
because \(h_j/g_j\) is odd and \(k_{j-1}-k_j\) is three or four.
The subtractions cost at most \(15\sum_{j=1}^Lh_j\), which fits
in the reserved width bound above. The remaining nonnegative multiple
of \(g_0=h_0\) supplies the final copies. Repeating the selected rows
of the \(A_j\)'s with these multiplicities gives \(PP^{\mathsf T}=nI_r\).

### A sign row in the complement

Index the cells by \((j,b)\), where \(b\) is a column of \(A_j\) and
the cell contains its \(f_j\) copies. Let \(U\) be the first \(r\)
rows of the concatenated matrices \(A_j\), before repetition, and
put \(\mathcal F=\operatorname{diag}_j(f_j I_{h_j})\).
As in the cell calculation above, we need integer cell sums \(z\)
with \(Uz=0\), with the right parity and capacity in each cell, and
with second moment
\[
                \Sigma=\lambda(\mathcal F-
                        \mathcal F U^{\mathsf T}U\mathcal F/n).
\]
For such sums, independently fill each cell uniformly with signs
of that sum. Between different cells the moment is the product of
the cell sums divided by the product of their sizes, averaged over
the sums. Within a cell of size \(f\), the off-diagonal moment is
\((\mathbb E z^2-f)/(f(f-1))\). These formulas give exactly the
asserted second moment on the physical coordinates.

Choose one common row index \(i\) uniformly from \(1,\ldots,r\).
In each group \(j\), choose \(s_j\) uniformly among the unused rows
of \(A_j\). We shall take the vector of cell sums in group \(j\) to be
\[
                      z_{j,*}=u_j A_{j,i*}+w_j A_{j,s_j*}.
\]
The even amplitudes \(u_j\) will satisfy \(\sum_j h_j u_j=0\).
The unused rows are perpendicular to every selected row, so \(Uz=0\).
Independently of all row choices and of \(u\), take independent
symmetric integer amplitudes \(w_j\equiv f_j\bmod2\) with
\[
                  \mathbb E w_j^2=\lambda f_j(h_j-r)/h_j .
\]
The target lies between \(f_j/2\) and \(2f_j\). Interpolate between
the two bracketing squares of nonnegative integers having the required
parity, then choose a fair sign. This gives
\(|w_j|\le\sqrt{2f_j}+2\).

Write \(h=(h_j)_j,\ f=(f_j)_j\) as columns. The required second
moment of \(u\), chosen independently of the row indices, is
\[
          C=r\lambda\left(\operatorname{diag}(f_j/h_j)
                                  -ff^{\mathsf T}/n\right).
\]
Indeed, each common row index contributes \(C_{jk}/r\) times the
outer product of its rows in groups \(j,k\). Each unused row of
group \(j\) contributes \(\lambda f_j/h_j\) times its own outer
product there. The cross terms involving \(w_j\) vanish by symmetry
and independence. Summing all the rows of each \(A_j\) uses
\(A_j^{\mathsf T}A_j=h_jI\), leaving exactly \(\Sigma\).

### Rounding the common amplitudes

Take the \(t\)-by-\((t-1)\) integer matrix \(V\) whose column \(j\),
for \(0\le j<L\), is \(9e_j-2^{k_j-k_{j+1}}e_{j+1}\), with \(e_j\)
the coordinate unit vectors. These independent columns span
\(\ker h^{\mathsf T}\) over the reals. Both its maximum absolute
row sum and its maximum absolute column sum are at most 25.

Put \(D=\operatorname{diag}(r\lambda f_j/h_j)\),
\(\alpha_j=\sqrt{h_j f_j/n}\) and \(Q=I-\alpha\alpha^{\mathsf T}\).
Then \(\|\alpha\|=1\) and \(C=D^{1/2}QD^{1/2}\). For
\(R=D^{-1/2}VV^{\mathsf T}D^{-1/2}\) we have \(R\alpha=0\),
since \(D^{-1/2}\alpha\) is proportional to \(h\).
Also \(f_j/4\le D_{jj}\le2f_j\). In the maximum absolute row-sum
norm this gives \(\rho=\|R\|_\infty\le2500/F<1\). Define
\(S=(I-R)^{1/2}-I\). The binomial series, whose nonconstant
coefficients all have the same sign when expanded in \(R\), gives
\(\|S\|_\infty\le1-\sqrt{1-\rho}\le\rho\). We have \(Q S=S Q=S\).
For a vector \(\epsilon\) of independent fair signs set
\[
                         y=D^{1/2}(Q+S)\epsilon .
\]
Since \((Q+S)^2=Q-R\), this centered vector has covariance
\(C-VV^{\mathsf T}\). Also \(h^{\mathsf T}y=0\), because
\(D^{1/2}h\) is proportional to \(\alpha\).

The coordinate bound is uniform even when one multiplicity is large.
Indeed \(\|\alpha\|_1\le\sqrt t\) and
\(\sqrt{D_{jj}}\alpha_j=f_j\sqrt{r\lambda/n}\). Since
\(n\ge F tH\) and \(r=H/2,\ \lambda\le2\), this gives
\[
                   |y_j|\le (1+\rho)\sqrt{2f_j}+f_j/\sqrt F .
\]
Write \(y=2Vx\). Conditionally round the coordinates of \(x\)
independently to integers \(b_j\), with mean \(x_j\), variance
\(1/4\), and error at most two. For fractional part \(p\), ordinary
floor-or-ceiling rounding has variance \(p(1-p)\). Add independent
centered noise on \(\{-1,0,1\}\) of variance \(1/4-p(1-p)\).
Thus \(u=2Vb\) is even, belongs to \(\ker h^{\mathsf T}\), and has
conditional mean \(y\) and conditional covariance \(VV^{\mathsf T}\).
Its unconditional covariance is \(C\). Each rounding error in \(u_j\)
has magnitude at most \(4\|V\|_\infty\le100\). At \(f_j\ge10^6\)
the displayed bounds give \(|u_j|+|w_j|\le f_j\). This proves the
capacity and parity requirements. All choices have finite support.
Alternatively, the fixed-trace outer products in the residual
\((n-r)\)-dimensional space give a support bound of
\((n-r)(n-r+1)/2\) there by Carathéodory's theorem.

### A determinant bound for this rounding method

The covariance reserved for integer rounding limits how far this
argument can go. Consider any \(t\ge2\) group orders \(h_j\ge r\)
with multiplicities \(f_j\ge1\) and \(\sum_j h_jf_j=n\). Suppose the
common amplitudes use an integral \(t\)-by-\((t-1)\) matrix \(V\) of
full column rank, satisfying \(h^{\mathsf T}V=0\) and
\(VV^{\mathsf T}\preceq C\) for the same \(C\) as above. Put
\(g=\gcd(h_0,\ldots,h_{t-1})\). The signed maximal minors of \(V\)
form a nonzero integer vector in \(\ker V^{\mathsf T}\), so they
are an integer multiple of the primitive vector \(h/g\). For any
deleted row \(j\), the determinant bound by row lengths gives
\[
 \frac{h_j}{g}
 \le\prod_{i\ne j}\|V_{i,*}\|_2
 \le\prod_{i\ne j}\sqrt{2f_i}
 \le 2^{\,\sum_i f_i/2}
 \le 2^{\,n/(2r)}.
\]
The second inequality follows from \(C_{ii}\le2f_i\), since \(n\ge2r\).
The third uses \(2f_i\le2^{f_i}\) for positive integers \(f_i\).
Consequently \(r\log_2(r/g)\le n/2\). At \(n=4p\) with \(p\)
an odd prime and all group orders divisible by four, \(g=4\) because
it divides \(4p\) and is strictly smaller than \(n\). Thus
\(r=O(n/\log n)\) at these orders. The lower bound above has the
right scale for this rounding construction on the full set of
admissible orders. The determinant argument imposes no upper bound
on arbitrary isotropic sign laws at those orders.

### Sampling several mutually orthogonal rows in the complement

Let \(d\ge4\) be a power of two. If \(4\mid n\) and \(n/d^2\) is
sufficiently large, we can choose a prefix \(P\) with
\[
       r\gg \frac{n}{d^2\log(2+n/d^2)}
\]
rows and sample \(d\) mutually orthogonal sign rows in its complement.
Each sampled row has the complementary law constructed above. In
particular, the assertion holds with \(r\gg n/(d^2\log n)\) whenever
\(d^3=o(n)\), as well as throughout the larger range \(d^2=o(n)\).
For fixed \(d\), the prefix still has order \(n/\log n\) rows.

Use the same construction with \(F=10^6d^2\). The maximal choice of
\(L\) gives \(r\gg n/(F(t+1))\) and \(t=L+1\ll\log(2+n/F)\).
Here \(n/d^2\) sufficiently large guarantees \(L\ge1\). Index the
physical cells by \(\ell\), write \(s\) for their number, and let
\(f_\ell\) be their widths. Sample the vector of cell sums
\(\tau=(\tau_\ell)_\ell\) from the complementary law before placing
any signs in the cells. Every width is at least \(F\), and
\(\sum_\ell f_\ell=n\). The estimates for \(u_j,w_j\) above give,
in every cell and for every possible outcome,
\[
 |\tau_\ell|\le(2+\rho)\sqrt{2f_\ell}+f_\ell/\sqrt F+102
               \le 5f_\ell/\sqrt F .
\]
We will give each of the \(d\) new rows the same prescribed cell
sums \(\tau\). This puts every row in the complement of \(P\).

We use two kinds of blocks. Take the least \(h=4\cdot 9^a>d\), so
\(h\le9d\). Normalize a Hadamard matrix of order \(h\) to have a
constant first row and choose \(d\) other rows. Each chosen row sums
to zero, and each pair differs in \(h/2\) positions. Since \(h/4\)
is odd, there is an \(x\) in \(0\le x<d/2\) with
\(x(h/4)\equiv n/4\bmod (d/2)\). Put \(q=xh\). These \(x\)
blocks have total width \(q\le9d^2/2\), and \(n-q\) is a nonnegative
multiple of \(2d\).

For the second block, take the \(d-1\) nonconstant columns of the
normalized Walsh matrix of order \(d\) and adjoin their negatives.
The width is \(M=2(d-1)\). Every row sums to zero, and every pair
differs in \(d\) positions. We need \(B=(n-q)/(2d)\) such blocks,
since the two kinds together give pairwise distance
\(q/2+dB=n/2\).

It remains to place all blocks without splitting one across cells.
The available width in cell \(\ell\) is
\(c_\ell=f_\ell-|\tau_\ell|\), leaving enough positions for columns
constant across the \(d\) rows to realize the required sum. Place
all \(x\) blocks of the first kind in one cell. Any cell can receive
them, because \(c_\ell\ge(1-5/\sqrt F)F>q\). Write \(c'_\ell\)
for the remaining available widths. The cells have room for at least
\(\sum_\ell\lfloor c'_\ell/M\rfloor\) blocks of the second kind.
This number is at least \(B\) if
\[
            \sum_\ell|\tau_\ell|+Ms+q/d\ \le\ n/d .
\]
Indeed, \(q+MB=(d-1)n/d+q/d\), and taking integer parts costs at
most \(M\) positions per cell. The inequality follows by multiplying
through by \(d\) and dividing by \(n\). Its three terms are then
at most \(5d/\sqrt F,\ 2d^2/F,\ 9d^2/(2n)\), respectively.
Their sum is less than one since \(F=10^6d^2\) and \(n\ge F\).
Distribute the \(B\) blocks within these integer capacities. Both
block widths are even, so the number of leftover positions in each
cell has the same parity as \(\tau_\ell\) and is at least
\(|\tau_\ell|\). Fill them with constant columns of the two signs
to get cell sum \(\tau_\ell\) in every row. These last columns
preserve all pairwise distances.

Conditional on \(\tau\), permute the physical positions uniformly
and independently within the cells, using the same permutations on
all \(d\) rows. Each individual row is then uniform among sign
patterns with those cell sums, exactly as in the complementary law.
If \(X\) is the resulting \(d\)-row matrix, \(XX^{\mathsf T}=nI_d\)
and \(XP^{\mathsf T}=0\) hold in every outcome. By the one-row
second moment and linearity of expectation, the orthogonal projection
onto its row span satisfies
\[
       \mathbb E\!\left[\frac{X^{\mathsf T}X}{n}\right]
       =\frac{d}{n-r}\left(I_n-\frac{P^{\mathsf T}P}{n}\right).
\]
For an arbitrary integer batch size \(d\ge4\), apply the construction
at the next power of two and retain the first \(d\) rows. The same
projection identity holds, and the lower bound on \(r\) changes by
at most an absolute constant factor.

### Successive exact second moments after a long prefix

Fix \(K\ge1\). There is an integer \(F=F(K)\le
\exp(CK\log(K+2))\) with the following property. If \(4\mid n\) and
\(n\ge C_0F(K)(K+1)\log(K+2)\), there is an orthogonal prefix with
\[
                    r\gg \frac{n}{F(K)\log(2+n/F(K))}
\]
rows from which we can sample \(K\) further orthogonal sign rows in
succession. After any supported history, let \(P_\ell\) consist of
the initial prefix and the \(\ell\) rows actually observed. For
\(0\le\ell<K\), the next row \(y\), written as a column, satisfies
\[
 P_\ell y=0,\qquad
 \mathbb E[yy^{\mathsf T}\mid P_\ell]
 =\frac{n}{n-r-\ell}
       \left(I_n-\frac{P_\ell^{\mathsf T}P_\ell}{n}\right).
\]
The law is recalculated after every row. The constants \(C,C_0\) and
the implicit constant in the lower bound for \(r\) are absolute.
For example, for every fixed \(\epsilon>0\) we can start with
\(r\ge n/(\log n)^{1+\epsilon}\) rows and take
\(K=\lfloor c_\epsilon\log\log n/\log\log\log n\rfloor\) such
steps at all sufficiently large admissible orders.

**How the observed rows divide the positions.** Set
\[
 B=[100(K+2)]^{10(K+1)},\qquad F=B^{12},
\]
and choose the orders \(h_j\), widths \(f_j\), number \(t=L+1\) of
orders, and \(r=H/2\) as in the construction above. Increasing the
absolute constant \(C_0\) guarantees \(H\ge8(K+1)\). Indeed, the
first candidate \(H=4\cdot9^L\) above \(8(K+1)\) is at most
\(72(K+1)\) and has \(L+1=O(\log(K+2))\). Maximality of \(L\)
gives the stated lower bound on \(r\).

At stage \(\ell\), each order \(h_j\) has the same set of group
labels \(c\). A group \((j,c)\) contains \(f_{jc}\) copies of
each column of a Hadamard matrix \(A_{jc}\) of order \(h_j\).
Initially there is one group per order. In each group, each observed
row agrees with a signed row of \(A_{jc}\), repeated on the copies.
The local row label and sign used by a given observed row depend on
\(c\) but are the same at every scale \(j\). The original \(r\) rows
use their own distinct positive labels everywhere. Only row labels
used in the construction have to be shared between orders.

After \(\ell\) steps we distinguish at most \(\ell\) original labels
and at most \(\ell\) additional labels. Put all these labels in
one component, and give each remaining original label its own
one-label component. The observed rows belonging to the first
component are the distinguished original rows and the \(\ell\)
sampled rows. Each of these uses a label from that component in
every group. Each one-label component accounts for its own original
row. Initially there are \(r\) one-label components and the first
component is empty. Let \(m\) be the number of nonempty components,
so \(r-K\le m\le r+1\).

**The next row on the current groups.** Select a component uniformly,
with probability \(p=1/m\). Write \(q\) for its number of labels and
\(a\) for its number of observed rows, both at most \(2(K+1)\).
Let \(T\) have these \(a\) rows and columns indexed by \((c,b)\),
where \(b\) runs through the component's \(q\) labels. For each \(c\),
each row of \(T\) has just one nonzero entry, the sign at its local
label. Write \(\widetilde T=[T\ \cdots\ T]\) with one copy per
scale. Subscripts \(i=(j,c,b)\) in the next formulas refer to the
columns of \(\widetilde T\). Set \(h_i=h_j,\ f_i=f_{jc}\) and
\(\lambda=n/(n-r-\ell)\). Local Hadamard orthogonality and the
observed row Gram give
\[
       \widetilde T\operatorname{diag}(h_i f_i)
       \widetilde T^{\mathsf T}=nI_a .
\]
We will choose an even, centered integer vector \(v\) in
\(\ker(\widetilde T\operatorname{diag}(h_i))\), with covariance
\[
 D-\frac{\lambda}{pn}\operatorname{diag}(f_i)
          \widetilde T^{\mathsf T}\widetilde T
          \operatorname{diag}(f_i),\qquad
 D=\frac{\lambda}{p}\operatorname{diag}(f_i/h_i).                 \tag{8}
\]

In group \((j,c)\) the cell-sum vector for the new row will be
\(\sum_b v_{jcb}A_{jc,b*}+w_{jc}A_{jc,s*}\). Here \(s\) is drawn
uniformly from all local labels outside **all** the components,
independently in each group. If there are \(b_{jc}\) such labels,
choose independent symmetric amplitudes \(w_{jc}\), independent
also of \(v\), with
\[
   w_{jc}\equiv f_{jc}\pmod2,\qquad
   \mathbb E w_{jc}^2=\lambda f_{jc} b_{jc}/h_j,\qquad
   |w_{jc}|\le\sqrt{2f_{jc}}+2 .
\]
There are at most \(r+K\) labels in the components, hence
\(b_{jc}\ge h_j-r-K\ge h_j/4\). Also \(1\le\lambda\le2\).
Interpolation between consecutive squares of the required parity
therefore gives these amplitudes.

The kernel condition on \(v\) makes the new row perpendicular to
every row in the selected component. Local orthogonality gives the
same conclusion for the other components. To see the physical second
moment, sum (8), with weight \(p\), over the components. The diagonal
term assigns each component label in group \((j,c)\) a local row
outer product of weight \(\lambda f_{jc}/h_j\). The independent
\(w_{jc}\) assign exactly the same weight to each remaining label.
Together the diagonal terms give \(\lambda f_{jc} I_{h_j}\) in that
group. For each observed row, the subtracted term is
\(-\lambda/n\) times the outer product of its vector of physical
cell sums with itself. Thus, if \(U\) lists the observed entries
before repetition and \(\mathcal F\) is diagonal with the cell
widths, the second moment of the new cell sums is exactly
\(\lambda(\mathcal F-\mathcal F U^{\mathsf T}U\mathcal F/n)\).
The within-cell sampling calculation above gives the claimed
conditional physical second moment once the cell sums fit.

**Integer amplitudes with room in every group.** Let \(C_\ell\)
denote the number of group labels \(c\). We maintain
\[
 C_\ell\le [4(K+2)]^\ell,\qquad
       f_*=\min_{j,c}f_{jc}\ \ge\ F/[24(K+2)]^\ell .
\]
In particular \(C_\ell\le B\) and \(f_*\ge F/B\). We first give an
integral basis over the reals for the kernel used in (8). Select
\(a\) pivot columns of \(T\) forming a nonsingular square matrix.
For each other column use Cramer's rule to express its dependence on
the pivots, multiplying through by the pivot determinant. This gives
an integral basis of \(\ker T\) with entries bounded by \(a^{a/2}\)
by the determinant bound. Use a copy of this basis in every scale.
For every pivot position \(b'\) join neighboring scales by the
column \(9e_{j,b'}-2^{k_j-k_{j+1}}e_{j+1,b'}\), using the exponents
in the definition of \(h_j\). These columns also lie in the required
kernel. Modulo the within-scale kernels, the pivot columns give
coordinates on \(t\) copies of \(\mathbb R^a\). For each pivot
position the joining columns have rank \(t-1\) and span the scalar
relation \(\sum h_j x_j=0\). Thus all the displayed columns together
form the promised basis \(V\). Both its maximum absolute row sum and
its maximum absolute column sum are at most \(B\). In fact \(T\)
has \(C_\ell q\) columns, and the joining columns add at most 25 to
either bound. These estimates do not grow with the number of scales.

Set
\[
 \begin{split}
 Q&=I-\operatorname{diag}(\sqrt{h_i f_i})\,
        \widetilde T^{\mathsf T}\widetilde T
        \operatorname{diag}(\sqrt{h_i f_i})/n,\\
 R&=D^{-1/2}VV^{\mathsf T}D^{-1/2}.
 \end{split}
\]
Here \(Q\) is an orthogonal projection, (8) is \(D^{1/2}QD^{1/2}\),
and \(QR=RQ=R\). As \(h_j\in[H,2H)\), \(r=H/2\) and
\(r-K\le 1/p\le r+1\), we have \(f_i/8\le D_{ii}\le2f_i\).
Consequently \(\rho=\|R\|_\infty\le8B^2/f_*\le1/4\).
The same binomial series as above gives
\(\|S\|_\infty\le\rho\) for \(S=(I-R)^{1/2}-I\).
For independent fair signs \(\xi_i\), put \(z=D^{1/2}(Q+S)\xi\).
This vector lies in the required kernel, and its covariance is (8)
minus \(VV^{\mathsf T}\).

For one row of \(\widetilde T\) the sum of the absolute values of
its entries weighted by \(\sqrt{h_i f_i/n}\) is at most
\(\sqrt{tC_\ell}\). Indeed there is one occupied label per group,
and the sum of the squared weights on that row is one. A column of
\(\widetilde T\) meets at most \(a\) rows. Since
\(n\ge2(F+16)tH\), this gives
\[
 \begin{split}
 |z_i|
 &\le (1+\rho)\sqrt{2f_i}+
      a f_i\sqrt{\lambda t C_\ell/(pn)}\\
 &\le (1+\rho)\sqrt{2f_i}+B^2f_i/\sqrt F .
 \end{split}
\]
Write \(z=2Vx\) and use the independent coordinate rounding of
variance \(1/4\) from (5). The result \(v\) has exactly (8) and
\(|v_i-z_i|\le4B\). Since \(F=B^{12}\), \(f_i\ge B^{11}\)
and \(q\le2(K+1)\), the sum of the \(q\) bounds for \(|v_i|\)
in any group, plus the bound for \(|w_{jc}|\), is at most
\(f_{jc}/2\).

**Refinement after the actual draw.** Given these cell sums, choose
the row uniformly and independently within its cells. To obtain
the groups for the next step, use both signs of each of the \(q\)
component labels and of the unused label just drawn. If its required
amplitude is \(b\), give its positive and negative types respectively
\(\max(b,0)\) and \(\max(-b,0)\) copies. The unused width is even,
by the parity of \(w_{jc}\), and is at least \(f_{jc}/2\).
Distribute these remaining copies in positive-negative pairs over
the \(q+1\) labels as equally as possible. Each signed child then
has width at least \(f_{jc}/(8(q+1))\). In each physical cell the
observed signs can be assigned to precisely these children, since
their prescribed entries total the observed cell sum. This assignment
only groups equal old columns and preserves all previously drawn
entries.

Relabel the unused Hadamard rows in each parent group so that its
fresh label has the same new name at all scales and groups. Previous
label assignments survive. The chosen original singleton, if any,
and this one new label enter the distinguished component. The new
row belongs to it in every child. This adds at most one distinguished
original label and one additional label. Each parent has
\(2(q+1)\) children. The bounds for \(C_{\ell+1}\) and the minimum
width follow since \(2(q+1)\le4(K+2)\) and \(8(q+1)\le24(K+2)\).
The representation is therefore available for every supported next
row. If the same physical history admits several representations,
each gives the identical second moment in the theorem, which
depends only on \(P_\ell\). Conditioning on the physical history
alone gives that moment as well.

Finally \(\log F=O(K\log(K+2))\). In the example stated above,
choosing \(c_\epsilon\) small gives \(F\le(\log n)^{\epsilon/2}\)
and leaves \(H\ge8(K+1)\) for large \(n\). The prefix bound then
implies \(r\ge n/(\log n)^{1+\epsilon}\).

### Taking many rows in each successive draw

Fix \(K\ge1\) and use \(F=F(K)\) and the lower bound on \(n\) from
the preceding theorem. There is a prefix of \(r\) orthogonal rows
from which we can take \(K\) successive batches of \(r\) rows each,
where \(r\gg n/[(K+1)F\log(2+n/F)]\). Write \(P\) for the observed
prefix before a draw, \(s\) for its height and \(X\) for the new
\(r\)-row matrix. Every draw has \(XP^{\mathsf T}=0\) and
\(XX^{\mathsf T}=nI_r\). After each completed batch,
\[
 \mathbb E\!\left[\frac{X^{\mathsf T}X}{n}\,\middle|\,\text{history before this draw}\right]
          =\frac{r}{n-s}\left(I_n-\frac{P^{\mathsf T}P}{n}\right)
\]
for the next draw whenever one remains. In particular, we can take
two successive batches of at least \(cn/\log n\) rows each, with this
identity holding also after the first batch has been seen.

Keep the same orders and multiplicities. Take
\(r=\lfloor H/(2(K+1))\rfloor\) and start one component for each
original row. After \(\ell\) batches each component has \(a=\ell+1\)
marked rows and \(a\) local labels. Different components use disjoint
labels in every group. In their own label coordinates all components
have the same incidence matrix \(T\). This holds initially and will
be preserved by drawing the rows together.

Draw one even vector \(v\) with (8), taking \(p=1/r\), and independent
amplitudes \(w_{jc}\) as in the preceding proof. Every component will
use these same amplitudes. Here \(\lambda=n/(n-ar)\) and group
\((j,c)\) has \(b_{jc}=h_j-ar\) unused labels. Uniformly assign
\(r\) distinct unused labels in that group, one per component,
independently between groups. There is room since \((a+1)r\le H\).
Each assigned label is individually uniform among the unused labels.

The diagonal bounds for (8) now read
\(f_i/[8(K+1)]\le D_{ii}\le2f_i\), using \(H\ge8(K+1)\).
Thus \(\rho\le8(K+1)B^2/f_*\le1/4\) with the same \(B,F\).
In the projection estimate \(\lambda/p=\lambda r\le2H\), so the
bound \(B^2f_i/\sqrt F\) remains valid. There are \(a\le K\)
component labels before a draw. The rounding and capacity estimates
again give total absolute amplitude at most \(f_{jc}/2\).

In each group divide its copies among the two signs of each of the
\(a\) label positions and the fresh label position by the paired
allocation in the preceding proof. Use this same division of the
copies for every component. In each copy all new rows use the
same label position and sign in their respective components, hence
distinct donor labels. Their pairwise inner products in that copy
vanish. Each new row is perpendicular to the old rows in its own
component by the kernel condition on \(v\), and to all other
components by disjointness. Permute the positions inside each
physical cell uniformly and independently, using the same permutation
for every new row. Order the rows by an independent uniform permutation.

An individual ordered row now has a uniform component. Conditional
on its sums, its signs are uniform within the cells, independently
between cells. The calculation following (8) gives its second moment
\(n(I_n-P^{\mathsf T}P/n)/(n-s)\). Sum over the \(r\) rows to obtain
the conditional projection identity. In each component mark its new
row and fresh label. The shared division gives every component the
same enlarged incidence matrix. The bounds on the number of children
and their widths carry over, proving the induction. Forgetting the
component labels leaves the identity intact since its right side
depends only on the observed prefix.

### How many rows can use these local Hadamard bases?

There is an upper bound on the total height of any frame built from
these copies, even if we choose a different local Hadamard basis in
every copy after seeing the rows. For \(n\equiv4\pmod8\) it is
\[
             \text{number of rows}\ \le h_L f_L
                    \le (F+15)H \le \frac{n}{2(L+1)} .
\]
For fixed \(F\) this is \(O(n/\log n)\). It applies as soon as a
common division into copies exists for the realized frame. The
earlier determinant bound concerned the covariance used for rounding.
Here the restriction comes directly from the row Gram and applies
regardless of how the rows were chosen.

To see this, partition the columns of any \(R\)-row partial Hadamard
matrix of order \(n\) into blocks \(S_b\) of widths \(h_b\).
Fix a prime \(p\), let \(v=v_p(n)\), and concatenate into a matrix
\(D\) the blocks for which some entry of \(S_b S_b^{\mathsf T}\)
is not divisible by \(p^{v+1}\). Since the full Gram is \(n I_R\),
\[
       DD^{\mathsf T}/p^v\equiv (n/p^v)I_R\pmod p .
\]
The matrix on the left is integral and has determinant prime to
\(p\). Thus \(D\) has rank \(R\) and these blocks contain at least
\(R\) columns between them.

If all rows on a copy of width \(h_j\) are signed rows of one local
Hadamard matrix, every inner product there is \(0\) or \(\pm h_j\),
including repeated rows. Take \(p=2\). At \(n\equiv4\pmod8\) only
copies of order \(h_L=H\) can occur in \(D\), since \(8\mid h_j\)
for \(j<L\). In the stated allocation \(f_L\le F+15\). This proves
the bound above.

One can also quantify how far the local inner products must depart
from this rule. Suppose each entry of every normalized block Gram
\(S_b S_b^{\mathsf T}/h_j\) has reduced denominator whose power
of two is at most \(2^u\). Then the block can contribute to \(D\)
only if \(2+k_j\le v+u\), where \(v=v_2(n)\). For \(v+u<2+k_0\)
this excludes the first order and leaves at most
\(1+\lfloor(v+u-2)/\log_2 9\rfloor\) final orders. Since
\(f_j\le F+15\) for \(j\ge1\) and \(h_j<2H\), the sum of their
widths bounds \(R\) by
\[
     2(F+15)H\left(1+\left\lfloor
                \frac{v+u-2}{\log_2 9}\right\rfloor\right).
\]
At fixed \(F\) and \(v\), a positive fraction of \(n\) rows on this
partition therefore requires some normalized inner product with
denominator divisible by \(2^{c\log n}\), for a positive \(c\)
depending on that fraction. This follows also when \(v+u\ge2+k_0\),
since \(k_0\) itself grows proportionally to \(\log n\). An
unrestricted Hadamard matrix may have precisely such inner products
on a proper subset of its columns.

The departure from local orthogonality must involve many row pairs.
For \(n\equiv4\bmod8\), keep the same partition of the columns and
write \(b=h_L f_L\). In any \(R\)-row orthogonal sign frame, join two
rows when their inner product on the other \(n-b\) columns is nonzero
modulo eight. The diagonal inner products there are multiples of
eight. Applied to an independent set in this graph, the rank argument
gives at most \(b\) rows. If the graph has \(e\) edges, a random
ordering yields an independent set by keeping the vertices preceding
all their neighbors. Its expected size is
\(\sum_i1/(1+\deg i)\ge R^2/(R+2e)\), so
\[
                         e\ge \frac{R(R-b)}{2b}.
\]
For a full Hadamard matrix on this partition that is
\(\Omega(n\log n)\) pairs at fixed \(F\). The two parts of the
columns must cancel these inner products in the complete row Gram.

Even two local bases cannot account for every row of a completed
matrix on a block whose width \(h\) does not divide \(n\). More
precisely, fix any \(h\) columns of a partial Hadamard matrix of
width \(n\), and any two order-\(h\) Hadamard matrices. At most
\(h\lfloor n/h\rfloor\) rows can restrict there to signed rows
from their union.

To prove this, assign each such row to one of the two bases that
contains its restriction. In the orthonormal coordinates of the first
basis, the Gram on these \(h\) columns divided by \(h\), using just
the assigned rows, is \(D_1+U D_2 U^{\mathsf T}\). The diagonal
entries of \(D_1,D_2\) are integer counts and \(U\) is the orthogonal
change of basis. The full row Gram \(nI_R\) bounds the column Gram
on any subset of rows and columns above by \(nI_h\). It follows that
\(D_1\preceq(n/h)I_h-U D_2 U^{\mathsf T}\). Order the counts
\(a_1\le\cdots\le a_h\) and \(b_1\le\cdots\le b_h\) in the two
bases. Monotonicity of ordered eigenvalues gives
\(a_i+b_{h+1-i}\le n/h\). Taking integer parts and summing proves
the bound. In a full matrix at least \(n\bmod h\) rows on these
columns must therefore lie outside any two proposed bases.

### A batch proportional to the least column multiplicity

Let \(P\) be a prescribed \(k\)-row orthogonal sign frame of width
\(n\), with \(4\mid n\). After normalizing its first row, suppose
every one of the \(M=2^{k-1}\) column types occurs, and let \(f_*\)
be their least multiplicity. There are absolute constants \(c,C>0\)
such that, whenever \(f_*\ge C\), one can draw a batch \(Y\) of
\(d\ge c f_*\) mutually orthogonal rows perpendicular to \(P\).
Each row \(y\) of the ordered batch has second moment
\[
         \mathbb E[yy^{\mathsf T}\mid P]=
         \lambda(I_n-P^{\mathsf T}P/n),\qquad
         \lambda=n/(n-k).
\]
In particular the expected projector onto the row span of the whole
batch is \(d(I_n-P^{\mathsf T}P/n)/(n-k)\). If every type occurs
at least \(\eta n\) times, the batch has at least \(c\eta n\) rows.
The conditioning here is on the prescribed prefix.

**Two distributions of cell sums.** Write \(U\) for the \(k\)-by-\(M\)
matrix of column types, \(f_i\) for their multiplicities and
\(F=\operatorname{diag}(f_i)\). By the within-cell calculation
following (6), it suffices to arrange second moment
\(\Sigma=\lambda(F-FU^{\mathsf T}UF/n)\) for the cell sums of a
uniformly selected row. We use one row with relatively large sums
and \(d-1\) rows with the same small sums. Fix \(d\) to be the
largest power of two at most \(c_0f_*\), for an absolute constant
\(c_0\) chosen below. Enlarge \(C\) so that \(d\) exceeds any
absolute threshold needed in the proof.

Use the bounded-degree square-face basis \(V\) constructed above.
Choose a subset \(S\) of its columns representing the parity vector
\(f\bmod2\). With independent fair signs \(\delta_b\) put
\[
             u=\sum_{b\in S}\delta_b V_b,\qquad
             G=\mathbb E uu^{\mathsf T}=V_SV_S^{\mathsf T}.
\]
Every choice gives \(Uu=0,\ u\equiv f\bmod2,\ \|u\|_\infty\le8\).
Both \(G\) and \(VV^{\mathsf T}\) have maximum absolute row sum at
most 32, since at most eight signed faces meet a vertex and a face
has four vertices. Randomizing these signs keeps the bound on \(G\)
independent of the number of types.

Independently construct a centered integer vector \(z\) with
\[
     Uz=0,\qquad z\equiv f\bmod2,\qquad |z_i|\le f_i/2,\qquad
     \mathbb E zz^{\mathsf T}=d\Sigma-(d-1)G .                    \tag{9}
\]
Here are the details needed for the larger covariance in (9).
Set \(Q=I-F^{1/2}U^{\mathsf T}UF^{1/2}/n\) and
\[
 R=\frac{F^{-1/2}((d-1)G+VV^{\mathsf T})F^{-1/2}}{d\lambda}.
\]
Then \(Q\) is a projection, \(QR=RQ=R\), and
\(\|R\|_\infty\le32/f_*\le1/2\). With \(S_0=(I-R)^{1/2}-I\)
we have \(\|S_0\|_\infty<0.3\) and \((Q+S_0)^2=Q-R\).
Use the signed Walsh law \(\xi\) in (6), with mean zero and
covariance \(I_M\). For \(z_0=\sqrt{d\lambda}\,F^{1/2}(Q+S_0)\xi\)
we have \(Uz_0=0\) and covariance \(d\Sigma-(d-1)G-VV^{\mathsf T}\).
The coordinate bound from (6) is
\[
 |(z_0)_i|\le1.3\sqrt{d\lambda f_i}
            +k f_i\sqrt{2d\lambda\log(4kM)/n}.
\]
Here \(\lambda\le2\), \(f_*\le n/M\), and
\(\sup_{k\ge1} k^2\log(4k\,2^{k-1})/2^{k-1}<\infty\).
Taking \(c_0\) sufficiently small bounds the right side by \(f_i/4\).
Use any fixed feasible parity vector from the faces as the origin
in (5), choosing it independently of the draw of \(u\).
That rounding adds \(VV^{\mathsf T}\) to the covariance, costs at
most 32 in each coordinate, and proves (9) for \(C\ge128\).

**Matching all the remaining rows.** Choose a first row \(x\) with
cell sums \(z\), and split cell \(i\) by its sign into sizes
\(f_{i,\pm}=(f_i\pm z_i)/2\). Both are at least \(f_i/4\).
Choose \(s_i=0\) where \(f_{i,+}\) is even. On the cells where
\(f_{i,+}\) is odd, take \(s_i=1\) on half and \(s_i=-1\) on
half. This is possible since \(\sum_i f_{i,+}=n/2\) is even.
On the two refined cells prescribe imbalances \(s_i,u_i-s_i\).
The resulting vector \(u'\) has the refined parities and capacities,
\(\|u'\|_\infty\le9,\ \|u'\|_1\le10M\). It annihilates the enlarged
prefix \((P,x)\), since \(Uu=0\) and \(\sum_i(2s_i-u_i)=0\).

Use the auxiliary frame from the column matching construction above,
with \(d-1\) rows. It has \(h=2\lfloor(n-4d)/(2d)\rfloor\) copies
of the same \(d-1\) Walsh rows and a remaining piece of width
\(4d\le R_0=n-hd<6d\). Choose \(d\) orthogonal rows on that last
piece, using the known \(R_0/2-o(R_0)\) bound for large multiples
of four. Normalize the first row to all plus signs, as in the Walsh
copies, and omit the last row. Write \(D\) for the distinct column
types of the resulting auxiliary frame, \(g\) for their counts,
and \(v\) for the omitted row's imbalances on the last piece,
indexed by these types. Thus \(Dv=0,\ v\equiv g\bmod2\) and
\(\|v\|_1\le R_0\). The all-plus Walsh type \(\beta_0\) has spare
width \(g_{\beta_0}-|v_{\beta_0}|\ge h\ge n/d-6\).
[Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

A most frequent refined prefix type \(\alpha_0\) has spare width at
least \(n/(2M)-9\). Taking \(c_0\le1/64\) gives \(d\le n/(64M)\),
so this width exceeds \(6d\) and \(n/d-6\ge10M\). The signed
matching table from the earlier construction is
\[
             T=u'e_{\beta_0}^{\mathsf T}
                        +e_{\alpha_0}v^{\mathsf T}.
\]
The spare widths allow its entries to be matched first and the even
remaining margins to be paired with opposite signs. In particular
the full matrix of refined cell sums of the \(d-1\) matched rows is
\[
                TD^{\mathsf T}
                  =u'(De_{\beta_0})^{\mathsf T}
                  =u'\mathbf 1_{d-1}^{\mathsf T}.
\]
Every matched row therefore has coarse cell sums exactly \(u\), and
all are perpendicular to \(P,x\) and to each other.

Permute coordinates uniformly and independently within the original
cells, using the same permutations for the entire batch. Then place
its rows in uniform random order. Each row, given its coarse sums,
is uniform in the cells with those sums. Its cell-sum second moment
is \((\mathbb E zz^{\mathsf T}+(d-1)G)/d=\Sigma\). This proves the
stated marginal and expected projection. Undoing the initial column
normalization restores the given prefix and conjugates its projector
by the same sign change.

**Two consequences.** From the all-plus row take the successive
one-row steps of (3) before drawing this batch. For
\(k\le\log_2 n-C_1\), with \(C_1\) an absolute constant, every
supported history at height \(k\) has
\(f_*\gg n/2^{k-1}\). Indeed, the bound after (4) gives
\(\sqrt{f_*}\ge\tfrac12\sqrt{n/2^{k-1}}-11\). A sufficiently large
\(C_1\) makes this at least a fixed multiple of
\(\sqrt{n/2^{k-1}}\) and ensures \(f_*\ge C\). From **each such
history** we can draw \(d\gg n/2^{k-1}\) mutually orthogonal rows
with the exact conditional marginal above.

For any three prescribed orthogonal rows, normalize the first one.
The two remaining sign bits are balanced individually and have
zero inner product. Solving these three equations with the total
width gives \(n/4\) occurrences of each of their four patterns.
Thus every prescribed triple at every sufficiently large admissible
width admits a batch of size \(d\gg n\) with the stated marginals.

### Nearly half the order from every prescribed triple

At every sufficiently large multiple of four \(n\), **any three
prescribed orthogonal sign rows** admit a batch of
\(n/2-O(n^{21/40})\) additional mutually orthogonal rows. Every
ordered row \(y\) in the batch has the exact complementary second
moment (3) for the prescribed triple. There is also an adaptive
version. Start at this same triple and reveal one further row at
a time. Up to height \(k\), with \(M=2^{k-1}\), the probability of
losing the construction is at most
\[
                      O\left(\frac{kM}{\sqrt n}+\frac{M^2}{n}\right).
\]
Thus the probability of reaching height \(k\) tends to one when
\(M=o(\sqrt n/\log n)\). At every surviving history the next row has
the exact second moment conditional on the observed prefix. At any
such history one may instead draw an entire batch, taking the total
height to \(n/2-O(n^{21/40})\). This last choice gives the conditional
marginal for each batch row given the prefix before the batch.

Take Hadamard orders \(a<b\) with \(a+b=n\) and
\(b-a=O(n^{21/40})\), available at every sufficiently large
admissible width. Fix complete Hadamard matrices of these two orders.
Normalize the first prescribed row and the first row of each source
to all plus signs. Select any two further rows in each source. All
four normalized column types of a triple occur exactly one quarter
of the time, so the columns of the two triples together can be
permuted to match the given triple entry for entry. Retain this
assignment of the source columns to the physical positions.
[Decomposition into two nearby Hadamard orders](partial_row_join.md)

**The finite coupling at a given prefix.** Suppose the current
normalized prefix \(P\) of height \(j\) consists of joined, distinct
source rows on each side, where source rows may carry signs. There
are \(m=a-j\) and \(l=b-j\) unused rows. Write \(M_j=2^{j-1}\),
let \(U\) be the \(j\)-by-\(M_j\) normalized column pattern matrix,
and put \(\mathcal K=\ker U\). Write \(f^a,f^b\) for the source
type counts and \(f^n=f^a+f^b\). For \(h=a,b,n\) put
\[
 D_h=\operatorname{diag}(f^h),\quad
 L_h=D_h-D_hU^{\mathsf T}UD_h/h,\quad
 S_h=\lambda_h L_h,\qquad \lambda_h=h/(h-j).
\]
Here \(UD_hU^{\mathsf T}=h I_j\) on all three widths. Let \(s_i\)
be the vector of cell sums of unused row \(i\) in the first source,
and \(t_\beta\) that of unused row \(\beta\) in the second. These vectors
belong to \(\mathcal K\). Their uniform second moments are \(S_a\)
and \(S_b\). Indeed the sum of the outer products using every
source row is \(hD_h\), by column orthogonality. The \(j\) used
rows contribute \(D_hU^{\mathsf T}UD_h\). Subtract and divide by
\(h-j\).

Assume the type counts are positive in both sources, and take all
inverses below on \(\mathcal K\). On that space \(L_h^{-1}\) is
the compression of \(D_h^{-1}\). For \(x\in\mathcal K\) we have
\(L_hD_h^{-1}x=x\), and \(L_h\) vanishes on \(\mathcal K^\perp\).
In particular the eigenvalues of \(L_h|_{\mathcal K}\) lie between
the smallest and largest entries of \(f^h\).

Set \(u_i=S_a^{-1/2}s_i,\ v_\beta=S_b^{-1/2}t_\beta\). Their uniform
second moments equal the identity on \(\mathcal K\), whence
\(\|u_i\|\le\sqrt m,\ \|v_\beta\|\le\sqrt l\). Define
\[
 W=\tfrac12 S_a^{-1/2}(S_n-S_a-S_b)S_b^{-1/2}.
\]
A deterministic sufficient test for the desired batch is
\[
                            \|W\|_{\rm op}\le1/\sqrt l .             \tag{10}
\]
To prove it, form the signed table \(Q_{i\beta}=u_i^{\mathsf T}Wv_\beta/(ml)\).
It can be calculated using only rational arithmetic. The formula
for \(L_h^{-1}\) on \(\mathcal K\) and \(ml\lambda_a\lambda_b=ab\)
give
\[
   Q_{i\beta}
      =\frac{s_i^{\mathsf T}D_a^{-1}(S_n-S_a-S_b)D_b^{-1}t_\beta}{2ab}.
\]
Cauchy–Schwarz and the identity second moments give
\(\sum_\beta|Q_{i\beta}|\le\|W^{\mathsf T}u_i\|/m\le1/m\) and
\(\sum_i|Q_{i\beta}|\le\|Wv_\beta\|/l\le1/l\). Fill the deficits of
\(|Q|\) with a nonnegative table having the remaining row and
column sums, for instance their normalized outer product if any
mass remains. Denote the resulting probability table by \(T\). It
has uniform marginals and dominates \(|Q|\) entrywise.

We can match every one of the \(m\) first-source rows to a distinct
second-source row with probabilities \(\Pr(i\mapsto\beta)=mT_{i\beta}\).
Indeed \(mT\) has row sums one and column sums \(m/l\). Add \(l-m\)
dummy rows of entries \(1/l\) and use the decomposition of a doubly
stochastic matrix into permutation matrices. For each matched pair
choose the relative sign \(\sigma\) with mean \(Q_{i\beta}/T_{i\beta}\).
An entry with \(T_{i\beta}=0\) is never drawn. In a uniformly ordered
matching each row has label pair law \(T\). Its signed mixed moment
in the transformed coordinates is
\[
       \sum_{i,\beta} Q_{i\beta}u_i v_\beta^{\mathsf T}
       = \left(\frac1m\sum_i u_i u_i^{\mathsf T}\right)
           W\left(\frac1l\sum_\beta v_\beta v_\beta^{\mathsf T}\right)=W .
\]
Consequently its joined cell sums \(s_i+\sigma t_\beta\) have second
moment \(S_n\), since the two mixed terms together equal
\(S_n-S_a-S_b\). Distinct matched rows are perpendicular in each
source separately. The same holds between each of them and every
prescribed row, so the new batch has row Gram \(nI_m\).

Permute the physical positions uniformly and independently within
the current prefix cells, transporting the source assignments along
with them and using the same permutations on all new rows. The old
rows stay fixed. An individual ordered row is uniform within its
cells given its sums. As after (6), its physical second moment is
\(\lambda_n(I_n-P^{\mathsf T}P/n)\). Summing over the \(m\) rows
gives the expected projector \(m(I_n-P^{\mathsf T}P/n)/(n-j)\).
To continue one step, retain only the first row and its two source
labels. This preserves a usable source assignment for the next
step, and each retained label is uniform on the unused labels of
its own source.

**A sufficient condition on the counts.** Write
\(e=f^a/a-f^b/b\). There is an absolute \(c>0\) such that (10)
holds, for all large \(n\) and \(j=O(\log n)\), whenever
\[
 \frac{h}{2M_j}\le f_i^h\le\frac{2h}{M_j}
   \quad(h=a,b),\qquad
               j n\|e\|_2^2\le c\sqrt n/M_j .                     \tag{11}
\]
To see the second condition's role, expand the three quadratic
terms. With \(D_e=\operatorname{diag}(e)\) the exact identity is
\[
            L_n-L_a-L_b=(ab/n)D_eU^{\mathsf T}UD_e .
\]
Every column of \(U\) has squared norm \(j\). Therefore
\(\|UD_e\|_{\rm op}^2\le\|UD_e\|_F^2=j\|e\|_2^2\).
The other contributions to \(S_n-S_a-S_b\) are
\((\lambda_n-\lambda_h)L_h\) for \(h=a,b\), because the displayed
identity is multiplied by \(\lambda_n\). Their norms are
\(O(j/M_j)\) under (11), since \(a,b\asymp n\) and
\(|\lambda_n-\lambda_h|=O(j/n)\). The smallest eigenvalues of
\(S_a,S_b\) on \(\mathcal K\) are \(\gg n/M_j\). It follows that
\[
             \|W\|_{\rm op}
             \ll \frac{M_j}{n}
                      \left(jn\|e\|_2^2+j/M_j\right).
\]
Take \(c\) small, then \(n\) large, to obtain (10). For a triple
both count vectors are exactly uniform, so (11) always holds.
Its \(m=a-3\) additional rows prove the first assertion.

**Probability along the adaptive construction.** For the probability
estimate, continue the source label process even at a failed test,
using independent uniform unused labels there. At a successful test
use the exact matching above. This defines an extension on which
each source label remains marginally uniform among unused labels
given the entire past. The exact-moment construction stops at the
first failed test.

For either source of order \(h\), Walsh inversion on its \(M_j\)
column types gives
\[
      \sum_i(f_i^h-h/M_j)^2
       =\frac1{M_j}\sum_{\varnothing\ne S\subseteq\{2,\ldots,j\}}
                      C_S^2 ,
\]
where \(C_S\) is the sum down the columns of the product of the
marked rows in \(S\). Subsets involving just the fixed triple have
zero sum by orthogonality. For every other \(S\), condition on the
history just before the latest row in \(S\). The product of its
earlier rows is a fixed sign word of squared norm \(h\). Parseval
over every source row gives a total of \(h^2\) for its squared
inner products. A uniform unused label therefore gives
\(\mathbb E C_S^2\le h^2/(h-j)\le2h\). Any sign on that row
disappears on squaring. Later rearrangements of coordinates preserve
these product sums within the transported source. Thus
\(\mathbb E\|f^h-(h/M_j)\mathbf1\|_2^2\le2h\) and
\(\mathbb E\|e\|_2^2=O(1/n)\).

Markov's inequality bounds the chance of violating one of the
count bounds in (11) by \(O(M_j^2/n)\) and that of violating the
last bound by \(O(jM_j/\sqrt n)\). Summing from height three to
height \(k\) gives the claimed probability since \(M_j=2^{j-1}\).
At each surviving state, the conditional second moment depends
only on its observed prefix. Averaging over possible assignments
of the source labels at that history preserves the same identity.
Finally reverse the initial normalization of the prescribed rows.

## A near-half batch that can still be extended after it is revealed

Fix three mutually perpendicular sign rows \(P\) at a sufficiently
large width \(4\mid n\). There is a random ordered batch of \(d\) further
rows perpendicular to \(P\) and to one another, with
\[
        \mathbb E[yy^{\mathsf T}\mid P]
           =\frac{n}{n-3}\left(I_n-\frac{P^{\mathsf T}P}{n}\right)
                    \quad\text{for each ordered row }y .
\]
Every batch in the support admits at least \(t-s\) further mutually
perpendicular sign rows, with all \(3+d\) rows kept. The parameters are
\[
       a+b=n,\qquad g=b-a,\qquad s=\lfloor t/4\rfloor,\qquad
       d=a-3+s .
\]
One may take \(g\asymp n^{9/10}\) and \(t\gg n^{1/40}\). Alternatively,
for each fixed \(0<\eta<13/60\) one may take \(g\asymp n/\log n\)
and \(t\ge n^{13/60-\eta}\). Both choices hold at every sufficiently
large multiple of four, including \(n\equiv4\pmod8\). In both cases
\(t=o(g)\), so the batch has \((1/2-o(1))n\) rows. The conditional
second moment above is with respect to the three prescribed rows.

**Two joins with further rows available.** Use the construction of
the extendible join at these widths. Its \(a\) rows are
\([A_i,-B_i]\), where \(A\) is an order-\(a\) Hadamard matrix and
the \(B_i\) are distinct oriented rows from
\(W_L\otimes H_K\otimes H_z\) of order \(b\). Its \(t\) designated
rows, called pivots, have distinct labels in each of the first two
tensor factors. After excluding all pivot labels and at most one
reserved label in each factor, at least \(b-g/2\) labels remain for
the \(a-t\) nonpivots. They can be paired in any order with the
remaining smaller rows. The construction fixes the row orientations.
For each pivot it supplies a family of extra rows, with the same
first \(a\) signs throughout that family. They come from its pivot
row of \(A\) by flipping one common column. Choosing one member of
each family extends the whole join, for any combination of choices.
[Join construction and both parameter ranges](sign_row_join_extension.md) ·
[Independent choices in the extra families](diffusion_from_extendible_join.md#independent-choices-of-which-columns-to-flip)

The Walsh row labels form a binary vector space of size \(L\), with
\(t+1=o(L)\) forbidden labels. The cosets of a fixed two-dimensional
subspace partition it into \(L/4\) affine planes. Choose a plane
avoiding the forbidden labels, and attach the same allowed \(K\)-label
and the same \(z\)-label to its four points. Mark three of the resulting
larger rows and denote the fourth label by \(\beta\). Up to an overall
sign, the coordinatewise product of the three rows is the row at
\(\beta\). The Walsh labels add to the fourth label, and cubing the
other two sign factors gives those factors again. Arbitrary row
orientations preserve this statement.

Pair the marked rows with three distinct smaller rows. Let \(p_A\)
be the product of these smaller rows and set \(u_i=p_A\cdot A_i\).
Parseval gives \(\sum_i u_i^2=a^2\); the three marked contributions
are zero by pairwise orthogonality. At most \(a/4\) indices have
\(|u_i|>2\sqrt a\). Thus one can choose a fourth, unmarked smaller
label with \(|u_i|\le2\sqrt a\), leaving it and the marked three
outside the \(t\) pivots. In the first join omit \(\beta\) entirely.
In the second include it at this fourth smaller label. The surplus
of allowed larger labels permits both choices.

**The fourth inner product.** In each join let \(p\) be the product
of the three marked full rows. For the \(a-3\) other join rows \(y\),
sum \((p\cdot y)^2\). In the first join this is exactly \(a^2\), since
the suffix product is orthogonal to every retained suffix. In the
second, just one term changes from \(u_i^2\) to \((u_i\pm b)^2\).
The sum is at least \(a^2+b^2-4b\sqrt a\).

In each join choose one reference row from each of its \(t\) extra
families. The squared inner products of \(p\) with all the join rows
and all these reference rows sum to at most \(n^2\), by Bessel's
inequality after dividing the rows by \(\sqrt n\). In the first join
include the \(s\) reference rows with the smallest squared inner
products. Together with the \(a-3\) unmarked join rows, their sum is at most
\[
                a^2+\frac{s}{t}(n^2-a^2)
                       \le (7/16+o(1))n^2 .
\]
In the second join include any \(s\) reference rows. The target sum
is \(d n^2/(n-3)=(1/2+o(1))n^2\). The first sum is below it. The
second exceeds it because
\[
    a^2+b^2-4b\sqrt a-\frac{d n^2}{n-3}
      = bg-4b\sqrt a-\frac{n(sn-3b)}{n-3}>0 .
\]
Here \(g/\sqrt n\to\infty\), \(s=o(g)\), and \(a,b\sim n/2\).
Mix the two finite constructions with the probability that makes the
expected sum exactly \(d n^2/(n-3)\). Each realized batch still has
one available row from each of the \(t-s\) unused families, and
these choices are jointly compatible with all its rows.

To put either marked triple on the prescribed \(P\), normalize its
first row by column signs. The other two rows give four sign patterns
\((\alpha,\gamma)\in\{\pm1\}^2\), each occurring \(n/4\) times.
Matching the four cells and undoing the normalization maps the triple
to \(P\). The fourth inner product is unchanged by these common
coordinate operations. In normalized coordinates permute positions
uniformly and independently inside the four cells, moving the whole
batch and its available continuations together. Give the batch rows
a uniform order. For any row \(y\) perpendicular to the triple, its
sum in cell \((\alpha,\gamma)\) is \(\alpha\gamma(p\cdot y)/4\),
by the three orthogonality equations. For each ordered row the mixture
has \(\mathbb E(p\cdot y)^2=n^2/(n-3)\), exactly the value required
by the displayed second moment since \(p\perp P\) and \(\|p\|^2=n\).
All cell-sum products are determined by this scalar. Between two
different cells their moment divided by the product of the cell
sizes gives the physical pair moment. Within one cell of size \(f\)
the off-diagonal moment is its expected squared sum minus \(f\),
divided by \(f(f-1)\). The diagonal entries are one. This proves
the claimed second moment and preserves every available continuation.

**The remaining families after one join is fixed.** Keep the realized
join, its two panels and the selected \(s\) extra rows fixed. The
remaining families have their first \(a\) signs in a space \(E\) of
dimension \(t-s\). The underlying pivot rows were orthogonal and
underwent the same column flip, so \(E\) is perpendicular to the heads
of the \(s\) installed extra rows. Write \(X_s\) for those \(s\) heads,
one per row. The full prefix now has height \(a+s\), including the
three marked rows. Its head Gram is \(aI_a+X_s^{\mathsf T}X_s\).
An exact isotropic law on its complement would therefore have head
second moment
\[
             \frac{bI_a-X_s^{\mathsf T}X_s}{b-s}.
\]
Its trace on \(E\) is \(b(t-s)/(b-s)\). Each word from one of the
remaining families contributes \(a\) to its squared projection on
\(E\), so an isotropic law at this fixed join can assign those families
total mass at most \(b(t-s)/(a(b-s))\). This tends to zero in both
parameter ranges. The families give genuine further rows on every
outcome. A later conditional isotropy statement would require other
directions or an argument that averages over compatible decompositions
of the observed prefix.

## How many orthogonal head directions can a fixed join admit?

Fix the join \(R=[A,-B]\), where \(A\) is an order-\(a\) Hadamard
matrix and \(B\) consists of \(a\) distinct oriented rows of an
order-\(b\) Hadamard matrix \(H_b\). Call a sign head \(x\) *eligible*
if some sign tail \(y\) makes \((x,y)\) perpendicular to every row
of \(R\). Count \(x\) and \(-x\) as one direction. If \(H_b\) has a
Walsh tensor factor \(W_L\) with \(L=2^\ell\), any orthogonal system
of eligible heads has size at most
\[
       K=\frac bL\sum_{j=0}^{\min(\ell,\,2v_2(a))}
                       \binom{\ell}{j}.
                                                               \tag{12}
\]
Here \(v_p(a)\) is the exponent of the prime \(p\) in \(a\).
Each head may use a different tail. The tails need satisfy only
their individual equations against the fixed join.

**Integral rank bound.** Stack \(k\) orthogonal eligible heads and
their tails as the rows of \(X\) and \(Y\). The join equations give
\[
       AX^{\mathsf T}=BY^{\mathsf T},\qquad
       XA^{\mathsf T}BY^{\mathsf T}=aXX^{\mathsf T}=a^2I_k .
\]
For any prime \(p\), set \(t=2v_p(a)\). Suppose that
\(H_b=C+p^{t+1}E\) with \(C,E\) integral. Let \(S\) select and
orient the rows giving \(B=SH_b\). The integer matrix
\(M=XA^{\mathsf T}SCY^{\mathsf T}\) is congruent to \(a^2I_k\)
modulo \(p^{t+1}\). Every entry of \(M\) is divisible by \(p^t\),
and \(M/p^t\) is a nonzero scalar multiple of \(I_k\) modulo \(p\).
Its determinant is nonzero over the rationals, so
\(k\le\operatorname{rank}C\).

In particular one may take \(\operatorname{rank}C\) equal to the
number of Smith invariant factors \(s_i\) of \(H_b\) with
\(v_p(s_i)\le t\). In its Smith form keep just those diagonal
entries and undo the integral changes of basis. Since
\(bH_b^{-1}=H_b^{\mathsf T}\), reversing the Smith factors of the
inverse gives \(s_i s_{b+1-i}=b\). If \(v_p(b)>4v_p(a)\), at most
half of these factors have valuation at most \(t\), hence \(k\le b/2\).
[Peter Sin, introduction, p. 1](https://people.clas.ufl.edu/sin/files/paley-hadamard.pdf#page=1)

For the Walsh bound write \(H_b=W_L\otimes H'\), allowing signed
row and column permutations. The order-two Walsh matrix reduces by
integral row and column operations to \(\operatorname{diag}(1,2)\).
Taking \(\ell\) tensor powers reduces \(W_L\otimes H'\) to blocks
\(2^jH'\) with multiplicity \(\binom{\ell}{j}\). At \(p=2\), keep
the blocks with \(j\le t\). The others are divisible by \(2^{t+1}\),
and each retained block has rank \(b/L\). Undoing the changes of
basis gives (12).

**Consequence for a conditional law.** Suppose a random eligible
head has second moment \(\mathbb E[xx^{\mathsf T}]=I_a\), with the
join fixed and \(x\) now written as a column. This is the head block
of the required full residual moment
\((nI_n-R^{\mathsf T}R)/b\), where \(n=a+b\).
For any sign head \(h\), its direction contributes \(a\) to
\((h^{\mathsf T}x/\sqrt a)^2\) whenever \(x=\pm h\). The expectation
is one. Thus a single direction has probability at most \(1/a\).
By (12), the mass on the union of any \(J\) orthogonal sign bases of
the head coordinates is at most \(JK/a\). The same argument after
the \(s\) extra rows above have been fixed gives \(JbK/[a(b-s)]\),
since the largest eigenvalue of the required head block is at most
\(b/(b-s)\) and every further row remains eligible for the original
join.

In either join construction above, \(a,b\sim n/2\) and
\(L\asymp n^\alpha\) for a fixed \(\alpha>0\). If
\(v_2(n)=o(\log n)\), then \(v_2(b)\ge\ell>v_2(n)\) eventually, so
\(v_2(a)=v_2(n)=o(\ell)\). For \(0<t\le\ell/2\),
\(\sum_{j=0}^t\binom{\ell}{j}\le(e\ell/t)^t\), which is
\(2^{o(\ell)}\) when \(t=o(\ell)\). For \(t=0\) the sum is one.
It follows that \(K\le n^{1-\alpha+o(1)}\). A union of \(J\)
head bases can therefore have probability at most
\(J n^{-\alpha+o(1)}\). In particular, covering the support of any
such law requires at least \(n^{\alpha-o(1)}\) bases. Here
\(\alpha=1/8\) for \(g\asymp n^{9/10}\) and
\(\alpha=13/60-\eta/2\) for the stated \(g\asymp n/\log n\) choice.
[Parameters of both joins](sign_row_join_extension.md)

The condition on \(v_2(n)\) includes all large orders left open by
the dyadic existence bound. Indeed, that bound constructs a full
matrix at \(n=2^e q\), with \(q\) odd, whenever
\(e\ge C3^{\log^*q}\). The remaining orders have
\(e<C3^{\log^*n}=o(\log n)\). The restriction in (12) concerns
head directions for a specified join. Orthogonality of full rows
allows a nonzero head inner product to cancel against the tail inner
product, so a completion can use heads from many bases.
[Dyadic existence bound](friable_packet_orders.md)
