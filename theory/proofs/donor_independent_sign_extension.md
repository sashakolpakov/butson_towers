# Extending a near-half frame with arbitrary Hadamard donors

Let \(A,H\) be any two real Hadamard matrices of orders \(a<b\), both
divisible by four. Write \(d=b-a\) and \(L=\log b\). Suppose
\[
       b^{7/8}L^{13/8}=o(d),\qquad d\le b/L^3 .
\]
From these fixed matrices one can sample sign words \(x,y\), of lengths
\(a,b\), and choose, sign and order \(a\) distinct rows of \(H\) to
form \(B\) such that \(Ax+By=0\). The probability of failure in one
trial is at most
\[
       O\!\left(b^{-3/2}+\frac{b^{7/2}L^{13/2}}{d^4}
                              +b\exp(-b/(8d))\right).                         \tag{1}
\]
The constants are absolute. The rows of \([A\ B]\) already have Gram
\((a+b)I_a\). Appending \((x,y)\) therefore gives \(a+1\) mutually
perpendicular sign rows of length \(a+b\). The choice of \(B\) uses
both sampled words. The matching is checked on integer scores. Repeating
independent trials until it succeeds terminates almost surely for all
sufficiently large orders under these hypotheses, in \(1+o(1)\) trials
on average.

In particular, for each fixed \(0<\epsilon<1/8\) and every
sufficiently large multiple of four \(n\), one may choose \(a+b=n\)
with \(a=n/2-\Theta(n^{7/8+\epsilon})\) and apply this construction.
The earlier histogram construction at a shrinking relative gap used
a Walsh factor in the larger donor and a gap of order \(n^{31/32}\).
The all-width conclusion here concerns a single new ordinary row.
[Earlier sign-row construction](sign_row_histograms.md)

## Choosing the distribution of the suffix

Normalize both donors by row and column signs. Such changes can be
undone on the two words and on the signed row selection. Each
normalized donor row has even weight, since each nonconstant row has
half its entries negative. Negating a whole row preserves that parity.
If a word has odd weight, every donor score has absolute value
\(r\equiv2\pmod4\). The matching succeeds precisely when, at each
such \(r>0\), \(Hy\) contains at least as many scores of magnitude
\(r\) as \(Ax\).

Draw \(x\) uniformly from the odd-weight words. In \(H\), mark any
\(s=\lfloor d/(8L)\rfloor\) rows, indexed for convenience by
\(1,\dots,s\). Set
\[
  \alpha_i=i\sqrt{d\big/\textstyle\sum_{j=1}^s j^2},\qquad
  \xi_i=\varepsilon_i\alpha_i,\qquad
  u=b^{-1/2}\sum_{i=1}^s \xi_i H_{i,*}^{\mathsf T},
\]
where the \(\varepsilon_i\) are independent fair signs.
Orthogonality gives \(\sum_j u_j^2=d\). The weighted sign-sum bound
and a union bound give
\(\Pr(\|u\|_\infty>1/2)\le2b\exp(-b/(8d))\). Declare failure in
that event. Otherwise draw independent signs \(y_j\) of means \(u_j\)
and condition the word on odd weight. This conditioning can be
sampled by rejection with expected cost \(2/(1-\prod_j u_j)\) draws.

Before the parity conditioning, every score in \(Hy\) has variance
\(b-\sum_j u_j^2=a\). The unmarked scores have mean zero, while
the marked score at \(i\), oriented by \(\varepsilon_i\), has mean
\(\sqrt b\,\alpha_i\). The next estimate controls how many scores
these two populations supply at each individual integer level.

## A fourth-moment estimate for counts of scores

Take an order-\(m\) normalized donor with any fixed row signs, and
denote its rows by \(h_i\). Before conditioning on odd weight let
the input signs be independent with arbitrary means
\(|u_j|\le 1/2\). Put \(\mu_i=\sum_j h_{ij}u_j\) and
\(\sigma^2=m-\sum_j u_j^2\). For each row prescribe a set \(E_i\)
of at most two integers congruent to \(2\bmod4\). An empty set omits
that row. Let \(N\) count the scores in their prescribed sets after
the parity conditioning. With \(\phi\) the standard normal density, put
\[
      p_i=\frac4{\sigma}\sum_{w\in E_i}
                   \phi\big((w-\mu_i)/\sigma\big),\qquad
      \nu=\sum_i p_i .
\]
Uniformly in the donor, means and target sets,
\[
                         \mathbb E(N-\nu)^4\le Cm.                          \tag{2}
\]
Here \(\nu\) is a Gaussian approximation to the mean. The additive
bound in (2) will suffice even where a relative approximation to a
rare bin would be poor.

To prove (2), fix \(1\le q\le4\) distinct row labels. Write \(v_j\)
for their \(q\) entries in column \(j\), and identify a pattern
\(v_j\) with \(-v_j\) when counting occurrences. Call a tuple
regular if each of the \(2^{q-1}\) possible projective patterns
occurs at least \(c_qm\) times, for a sufficiently small \(c_q>0\).
At most \(O_q(m^{q-1})\) ordered tuples are exceptional. Indeed the
nonconstant Fourier coefficients of these pattern counts on the
binary cube are sums of even products of the chosen rows. Pair
sums vanish by orthogonality. For each larger even subset, fix all
labels except one in it. Parseval gives a sum of squared
coefficients \(m^2\) over that last label, so at most \(O_q(1)\)
choices have magnitude greater than \(m/2^q\). Fourier inversion
gives the stated lower bound on every count for the remaining tuples.
For \(q=1\) the only pattern has frequency \(m\).

For a fixed tuple, let \(\Sigma=\sum_j(1-u_j^2)v_jv_j^{\mathsf T}\).
Its eigenvalues lie in \([3m/4,m]\), since
\(\sum_jv_jv_j^{\mathsf T}=mI_q\). Write \(g_\Sigma\) for the centered
Gaussian density with this covariance. For a regular tuple and any
allowed vector of targets \(w\), before conditioning we have
\[
 \Pr\left(\sum_j y_jv_j=w\right)
 =2^{2q-1} g_\Sigma(w-\mu)
  +O_q\!\left(m^{-q/2}\left[
          m^{-1}+m^{-3/2}\sum_{e,f,g=1}^q |\kappa_{efg}|\right]\right),     \tag{3}
\]
where \(\mu\) is the vector of selected means and
\(\kappa_{efg}=-2\sum_j u_j(1-u_j^2)v_{je}v_{jf}v_{jg}\).

For completeness, integrate the characteristic function on the
\(q\)-torus without a real tilt. The integer span of the regular
patterns is the lattice of vectors whose coordinates have the same
parity. It contains \(\mathbf1\) and each \(2e_i\), and all patterns
belong to that lattice. The differences between possible sums generate
twice this lattice, of index \(2^{2q-1}\). Every allowed \(w\) belongs
to the support coset modulo this difference lattice, since each
selected row sum is divisible by four and \(w_i\equiv2\bmod4\).
The inversion integrand therefore repeats with identical phase at
all \(2^{2q-1}\) dual periods.

The modulus of a single factor \(\cos z+i u_j\sin z\) is bounded by
\(\exp(-c\,\operatorname{dist}(z,\pi\mathbb Z)^2)\). Summing over the
frequent types bounds the product by
\(\exp(-c_qm\,\operatorname{dist}(\theta,\mathcal P)^2)\), where
\(\mathcal P\) is the period set on the torus. Near its points this
follows from the real span of the patterns, and on their complement
from compactness and the absence of any further common zero of the
squared distances. Outside balls of radius \(K_q\sqrt{\log m/m}\)
the integral is \(O_q(m^{-q/2-1})\) for large enough fixed \(K_q\).

Near zero, remove the mean phase. The logarithm of the product is
\(-\theta^{\mathsf T}\Sigma\theta/2\), plus the imaginary cubic
with coefficients \(\kappa_{efg}\) and remainder \(O_q(m|\theta|^4)\).
This is the Taylor expansion of the log characteristic function of
a bounded sign variable, with a uniform fourth derivative near zero.
On the specified ball both the cubic and remainder are \(o(1)\).
The absolute integral of the error from the quadratic approximation
is bounded by a constant times
\[
 \int_{\mathbb R^q} e^{-c_qm|\theta|^2}
       \bigg(|\theta|^3\sum_{e,f,g}|\kappa_{efg}|+m|\theta|^4\bigg)
       \,d\theta .
\]
The target phase has modulus one, so this bound is uniform in \(w\).
Gaussian integration and the identical periods give (3).

For any exceptional tuple its point probability is \(O_q(m^{-q/2})\).
Discard patterns of frequency below \(m/(2^{q+1}q)\). They remove
less than \(m/2\) from the Gram form on any unit vector, so \(q\)
linearly independent patterns of frequency \(\gg_q m\) remain.
Condition on the signs outside these \(q\) types. After orienting a
type, its coefficient is a sum of independent signs with biases of
magnitude at most \(1/2\). Its largest atom is \(O_q(m^{-1/2})\)
by integrating the preceding one-dimensional modulus bound. The
target determines the \(q\) coefficients uniquely, and they are
independent. This proves the claim.

Every target event in (3) already entails odd weight. Conditioning
therefore multiplies its probability by \(2/(1-\prod_j u_j)\),
which is \(2(1+O(2^{-m}))\). In particular the leading lattice factor
becomes \(4^q\), the same factor as in the product of the proxies
\(p_i\).

## Summing the errors over row labels

Let \(N_0\) be a sum of independent Bernoulli variables with
probabilities \(p_i\), which are at most \(C/\sqrt m\) and hence
less than one for large \(m\). We claim that for \(1\le q\le4\),
with \((N)_q=N(N-1)\cdots(N-q+1)\),
\[
                |\mathbb E(N)_q-\mathbb E(N_0)_q|
                         \le C_q m^{q/2-1}.                                  \tag{4}
\]
Expand each factorial moment over distinct tuples. The exceptional
tuples contribute at most \(O_q(m^{q/2-1})\) in total, since even
their maximum point mass is \(O_q(m^{-q/2})\).

For the cubic error in (3), every triple product has a label
occurring an odd number of times. With the other labels fixed,
the sum in \(\kappa_{efg}\) is an inner product of that row with
a vector of squared norm \(O(m)\). Parseval followed by
Cauchy–Schwarz bounds the sum of its absolute values over that label
by \(O(m^{3/2})\). Thus the cubic term summed over regular tuples
costs \(O_q(m^{-q/2}m^{-3/2}m^{q-1}m^{3/2})=O_q(m^{q/2-1})\).
There are at most \(2^q\) choices of targets per tuple.

It remains to compare the Gaussian in (3) to the product density.
For the full donor \(H_m\) form
\[
   K=\sigma^{-2}H_m\operatorname{diag}(1-u_j^2)H_m^{\mathsf T}-I_m .
\]
Its diagonal vanishes, \(\|K\|_{\rm op}\le C\) and
\(\sum_{i,l}K_{il}^2=O(m)\). For a tuple of labels \(I\), let
\(K_I\) be the principal submatrix and \(z_i=(w_i-\mu_i)/\sigma\).
After extracting \(\sigma^{-q}\), the density expands as
\[
 g_{I_q+K_I}(z)
  =\prod_i\phi(z_i)
     +\sum_{i<l}(K_I)_{il}\,z_i z_l\prod_j\phi(z_j)
     +O_q(\|K_I\|_F^2).
\]
Indeed the covariance matrices along the line from \(I_q\) to
\(I_q+K_I\) have eigenvalues bounded above and away from zero. Their
Gaussian densities have uniformly bounded second derivatives in
the covariance entries, since each derivative is a polynomial in
\(z\) times a decaying Gaussian. The first derivative has the
displayed form because the diagonal perturbation vanishes.

Summing the quadratic remainder over the tuples gives
\(O_q(m^{q-2}\sum_{i,l}K_{il}^2)=O_q(m^{q-1})\) before multiplying
by \(\sigma^{-q}\), for \(q\ge2\). In the linear term, allow all
ordered labels independently. Reinstating the repeats and exceptional
tuples costs \(O_q(m^{q-1})\), since the summands, including the
target sums, are bounded. For a fixed pair of positions the resulting
sum factors as
\[
 (f^{\mathsf T}Kf)\left(\sum_i h_i'\right)^{q-2},\qquad
 f_i=\sum_{w\in E_i}z_i(w)\phi(z_i(w)),\qquad
 h_i'=\sum_{w\in E_i}\phi(z_i(w)).
\]
All entries of \(f,h'\) are bounded. The operator norm bound gives
\(|f^{\mathsf T}Kf|=O(m)\). Thus the linear correction costs
\(O_q(m^{q/2-1})\) as well. At \(q=1\) there is no covariance
correction. The product term is precisely the independent proxy
after including the lattice and scale factors. This proves (4).

Finally \(\nu=O(\sqrt m)\). In the expansion of \((N-\nu)^4\) in
falling factorials, the coefficient of \((N)_q\) is
\(O((1+\nu)^{4-q})\). Equation (4) gives a total error \(O(m)\)
against the independent fourth moment. That fourth moment is at most
\(\nu+3\nu^2=O(m)\), proving (2).

## Matching every level

Fix good planting signs with \(\|u\|_\infty\le1/2\), and let
\(R=\sqrt{5aL}\). The probability that \(Ax\) has any score above
\(R\) in absolute value is \(O(b^{-3/2})\), by the sign-sum bound,
the parity conditioning and a union bound. For each allowed
\(0<r\le R\), the head count has proxy
\(\nu_A=8a\phi(r/\sqrt a)/\sqrt a\). The count on unmarked rows of
\(H\) has proxy \(8(b-s)\phi(r/\sqrt a)/\sqrt a\ge\nu_A\).

For this level use only the marked rows satisfying
\[
                  r/\sqrt b\le\alpha_i\le r/\sqrt b+1 .
\]
Their spacing is \(O(\sqrt L/s)\), and the largest \(\alpha_i\) is
\((1+o(1))\sqrt{24L}\). Thus at least \(c s/\sqrt L\) such rows
exist uniformly up to \(R\). Count the oriented score at \(+r\) on
each of them. Its distance from the mean is at most \(\sqrt b\),
so each contributes at least \(c/\sqrt b\) to the Gaussian proxy.
These rows supply a proxy of at least
\[
                          M=c\,d/(\sqrt b\, L^{3/2})
\]
for an absolute \(c>0\). They are disjoint from the unmarked rows.

By (2) each of the three counts differs from its proxy by less
than \(M/4\) except with probability \(O(b/M^4)\) per count.
On the simultaneous good event the larger donor dominates the head
count at \(r\). Summing over \(O(\sqrt{bL})\) possible levels gives
the middle term of (1). This argument needs no independence between
counts at different levels or within the donor. Selecting the
required number of distinct rows in each bin and signing them to
cancel \(Ax\) proves the theorem.

For the asserted all-width split, put \(D=n^{7/8+\epsilon}\) and
apply the prime-in-progression estimate for the near-half join in
an interval of length \((3n/4)^{21/40}\) ending at \(n/2-D-2\).
That estimate is uniform in this range of endpoints. It supplies a
prime \(p\) in the class \(n-1\) modulo the dyadic Hadamard-order
grid. Then \(a=p+1\) is a Paley order and \(b=n-a\) is on the grid.
The interval has length \(o(D)\), so \(d=(2+o(1))D\) meets both
hypotheses and the failure probability is \(O(n^{-4\epsilon}
(\log n)^{13/2})\).
[Near-half join and prime estimate](partial_row_join.md)

## Capping the planting energy for wider gaps

Let \(a<b\) be any two Hadamard orders divisible by four, with
\(b\to\infty\) and \(b^{7/8}L^{13/8}=o(d)\), where \(d=b-a\) and
\(L=\log b\). The one-row conclusion holds throughout this range.
Use planting energy
\[
       g=\min\{d,\lfloor b/L^3\rfloor\},\qquad s=\lfloor g/(8L)\rfloor .
\]
In the suffix construction choose \(\sum_{i=1}^s\alpha_i^2=g\), keeping
the amplitudes proportional to \(i\). Its one-trial failure bound is
\[
 O\!\left(b^{-3/2}+\frac{b^{7/2}L^{13/2}}{g^4}
                     +b\exp(-b/(8g))\right)=o(1).
\]
Indeed \(b^{7/8}L^{13/8}=o(g)\), since it is little-oh of both entries
in the minimum. The cap gives \(\sum_j u_j^2=g\) and the last term in
the bound. The score variance before parity conditioning is now
\(\sigma^2=b-g\), with \(a\le\sigma^2\le b\).

At every level \(r\ge0\), the unmarked donor rows still dominate the
head in the Gaussian count. Since \(s\le d/2\),
\[
        b-s\ge (a+b)/2\ge\sqrt{ab}\ge\sqrt a\,\sigma,\qquad
        (b-s)\frac{\phi(r/\sigma)}{\sigma}
                 \ge a\frac{\phi(r/\sqrt a)}{\sqrt a}.
\]
The same comparison holds for a single signed level and for its
absolute value, with the common lattice factor in each case.
The largest amplitude is again \((1+o(1))\sqrt{24L}\), and at least
\(cs/\sqrt L\) amplitudes belong to each interval
\([r/\sqrt b,r/\sqrt b+1]\) up to \(r=\sqrt{5aL}\). Each supplies
a Gaussian proxy of at least \(c/\sqrt b\), since its marked score
is within \(\sqrt b\) of the target and \(\sigma^2\ge b-b/L^3\).
This gives the uniform surplus \(cg/(\sqrt b\,L^{3/2})\). Applying
(2) and summing over the same levels proves the stated probability.

For a simultaneous new row and column, use this energy independently
in each larger donor. Each amplitude interval above contains at least
\(c s/\sqrt L\) marks of each planting sign except with probability
\(O(\sqrt{bL}\exp(-c' s/\sqrt L))\) over all intervals, by the
binomial tail bound. This term tends to zero. The signed bulk
comparison and the surplus now hold on both axes. Conditioning on
their first suffix signs and assembling the shared corner work as in
the two-axis proof. The sampler accepts \(g\) through its
\(\mathtt{planting\_energy}\) argument. The default remains \(d\).
[Two-axis construction](two_axis_score_extension.md) ·
[Single-trial sampler](../code/two_axis_score_extension.py)
