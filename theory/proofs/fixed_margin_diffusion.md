# Denoising a whole Hadamard core

Fix \(n=4m\ge8\). Let \(\Omega\) consist of the binary matrices of side
\(v=4m-1\) with every row and column sum \(r=2m-1\). Write
\[
 F(G)=\|GG^{\mathsf T}-mI-(m-1)J\|_F^2 .
\]
Zero energy gives a normalized Hadamard matrix of order \(n\).
Every positive energy is at least \(\Delta_m=4(\sqrt{m+1}-1)^2\).
[Energy and rigidity gap](signed_birkhoff_moments.md)

The diffusion below starts from a law on all regular cores and ends
at one binary core. The estimates of *all* entries evolve together.
Starting from the uniform law, let \(\mu\) and \(V\) denote the mean
and variance of \(F\). Choose any upper bound \(U>\max_\Omega F\), for
instance \(1+v(v-1)r^2\). We give a drift for which
\[
                  \mathbb E F(G_{\rm end})
                       =\mu-\frac{V}{U-\mu}<\mu .                 \tag{1}
\]
Three initial entry biases can make the expected energy start falling
at a strictly positive rate while preserving its initial distribution.
Both statements hold at every such \(n\). From the uniform prior a
single application lowers the mean by at most \(O(m^2)\). The terminal
mean is still of order \(m^3\), while \(\Delta_m\) is of order \(m\).
A different drift, obtained from exponential energy weights, gives a
finite-time output of energy \(n^{2+o(1)}\) with high probability at
every large order. Its sufficient score accuracy is stated below.
For the uniform reference drift, the least leading cost of making the
fraction of nonorthogonal pairs tend to zero is \(2(\log 2)n^2\) in
expected integrated squared drift correction. This holds for
maximum-weight exact-margin decoding at every positive observation
time. The [pair-count proof](fixed_margin_pair_diffusion.md) gives the
sharp lower bound and a guide that concentrates within \(o(n)\) of
the minimum total number of failing pairs.

## The noisy observation and its drift

Set \(X=G-(r/v)J\), and let \(L\) be the real matrix space with every
row and column sum zero, with the Frobenius inner product. For a
finite prior \(\pi\) on \(\Omega\) and a field \(\theta\in L\), define
\[
 \pi_\theta(G)=\frac{\pi(G)e^{\langle\theta,X\rangle}}{Z(\theta)},
 \qquad a(\theta)=\mathbb E_\theta X,\qquad
 e(\theta)=\mathbb E_\theta F,\qquad c(\theta)=\nabla e(\theta)
                 =\mathbb E_\theta[(F-e(\theta))X].
\]
For the ordinary Gaussian observation, draw \(X\) once from the prior
and put \(\Theta_t=tX+W_t\), where \(W\) is independent Brownian
motion on \(L\). The conditional law of the unknown matrix given the
observations up to \(t\) is \(\pi_{\Theta_t}\). Indeed, its likelihood
is proportional to \(\exp(\langle\Theta_t,X\rangle-t\|X\|^2/2)\), and
all cores have the same squared norm \(vr-r^2\). Equivalently,
\(d\Theta_t=a(\Theta_t)\,dt+dB_t\) with \(B\) Brownian in the observation
filtration. For \(t>0\), \(\Theta_t/t\) observes \(X\) with Gaussian
noise of variance \(1/t\) in each orthonormal direction.
[Montanari, *Sampling, Diffusions, and Stochastic Localization*, §1.3](https://arxiv.org/abs/2305.10690)

For energy guidance, keep the same noise and use the drift
\[
        d\Theta_t=\left(a(\Theta_t)-
                 \frac{c(\Theta_t)}{U-e(\Theta_t)}\right)dt+dB_t,
        \qquad \Theta_0=0 .                                       \tag{2}
\]
To identify its endpoint, weight the prior by \(U-F(G)\) and normalize
by \(U-\mu\), where \(\mu=\mathbb E_\pi F\). Its posterior mean of
\(X\) is exactly \(a-c/(U-e)\), by expanding the numerator. Thus (2)
is the Gaussian observation diffusion of that weighted prior. The
posterior mean plus \((r/v)J\) remains in the convex hull of regular
cores throughout. It converges almost surely to a binary core under
the weighted law, since \(W_t/t\to0\) and the support is finite.
Taking its expected energy proves the equality in (1) for any prior.
The same endpoint law can be sampled by accepting a prior draw with
probability \((U-F)/U\). Exact evaluation of the diffusion drift
requires posterior expectations. These formulas give no bound on
the cost of computing them at large orders.

The original posterior energy \(e(\Theta_t)\) tracks progress against
the reference prior. For its unguided generator
\(\mathcal L_0=\tfrac12\Delta+a\cdot\nabla\), we have \(\mathcal L_0 e=0\).
For example, both \(Z\) and \(eZ\) are exponential sums with Laplacian
\((vr-r^2)\) times themselves, and \(\nabla\log Z=a\).
Itô's formula for (2) now gives
\[
       de=c\cdot dB-\frac{\|c\|^2}{U-e}\,dt .                     \tag{3}
\]
In particular, \(e\) is the mean energy of *binary candidates* under
the reference posterior. Evaluating the quartic \(F\) at a fractional
posterior mean would give a different quantity. At the endpoint both
posteriors concentrate on the same sampled core.

## Starting with a nonzero energy gradient

Take the uniform reference prior, or any law invariant under row and
column relabelling. Write \(h=\binom v2\). Conditional on the
permutation orbit of a core, the mean of every monomial of degree at
most three in the entries is independent of that orbit. Its simple
bipartite graph is a forest, and regularity fixes the count, including
the corrections for identified labels. For a fixed rectangle \(R\),
the conditional mean of the product of its four entries is
\(C_4(G)/h^2\), where \(C_4\) counts all-one rectangles. The exact
identity \(F=4C_4-v(v-1)(m-1)(m-2)\) therefore gives
\[
 \operatorname{Cov}\!\left(F,\prod_{ij\in R}G_{ij}\right)
                         =\frac{V}{4h^2}.
\]
[Proof of the orbit counts](signed_birkhoff_moments.md)

Apply fields \(b_i\) to the four cells of one rectangle and put
\(z_i=e^{b_i}-1\). These fields may be projected onto \(L\) since the
discarded component only adds a constant on \(\Omega\). The raw tilt
has weight \(w=\prod_{i=1}^4(1+z_iG_i)\). Expanding the product gives
the exact response
\[
                e(b)-\mu=\frac{V}{4h^2}
                             \frac{z_1 z_2 z_3 z_4}{\mathbb E w}. \tag{4}
\]
At zero field the gradient vanishes. Instead put \(b_1=b_2=b_3=\log2\),
\(b_4=0\). The conditional mean of \(w\) is the same on every orbit,
so this initialization preserves the *entire* energy distribution,
including \(\mu,V\). Equation (4) gives
\(\partial e/\partial b_4=V/(4h^2\mathbb E w)\ge V/(32h^2)\).
The projected unit cell has norm at most one. Thus (3), started at
this field, gives the explicit initial rate
\[
  -\left.\frac{d}{dt}\mathbb E e(\Theta_t)\right|_{t=0}
       \ \ge\ \frac{V^2}{1024h^4(U-\mu)} .
\]
Starting at this field is equivalent to using the three-cell tilt
as prior. Formula (1) consequently gives the same terminal mean.

For the uniform prior \(V>0\) at every \(m\ge2\). To see it, index
rows and columns modulo \(v=2r+1\) and take row \(i\) to occupy
\(i,\ldots,i+r-1\). Switch the alternating rectangle on rows \(0,2\)
and columns \(1,r\). Among the other rows, exactly \(r-2\) contain
\(r\) but miss \(1\). They contain \(r+1\) and miss \(0\), so their
intersection with old row \(0\) is two less than with old row \(2\).
For the \(r-2\) rows with the opposite membership, the difference
is two. Each affected row reduces the full energy by four, giving
\(F_{\rm after}-F_{\rm before}=-8(r-2)<0\).
[Energy increment for a legal switch](signed_birkhoff_walk.md#one-switch-and-its-second-moment)

## How much does the uniform start gain?

The uniform prior has \(\mu=\Theta(m^3)\) and \(\mathbb E F^2=O(m^6)\).
These estimates follow from stationarity under the symmetric rectangle
proposal. We include the argument since it quantifies the shortfall
in (1). Write \(D=GG^{\mathsf T}-mI-(m-1)J\) and let \(P\) be its
column counterpart. Both have squared Frobenius norm \(F\).
Set \(\lambda=m-1\) and \(C=v(v-1)m^2\lambda\). The exact drift
identity, averaged in stationarity, gives
\[
 C=v\lambda\mu+
 \mathbb E\!\left[\operatorname{tr}(D^3)+\sum_{i,j}D_{ij}^3+
                                      \sum_{i,j}P_{ij}^3\right].
\]
The largest eigenvalue of \(D\) is at most \(r^2\) since \(G\) has
operator norm \(r\) and the subtracted matrix is positive semidefinite.
All entries of either defect are at most \(m\). Consequently
\(C\le(v\lambda+r^2+2m)\mu\), proving the cubic lower bound.
[Exact drift and one-step bounds](signed_birkhoff_walk.md#exact-global-drift)

For the same proposal its increment \(\delta\) in \(F\) satisfies
\(\mathbb E[\delta\mid G]\le A-BF\) with \(A/B=O(m^3)\),
\(B\asymp m^{-2}\), and \(|\delta|=O(m^2)\), by the cited bounds.
Stationarity of \(F\) gives \(\mu\le A/B\). Stationarity of \(F^2\)
gives \(0=\mathbb E[2F\delta+\delta^2]\), hence
\(\mathbb E F^2\le(A/B)\mu+O(m^4/B)=O(m^6)\).

For the cyclic interval core used above, row zero intersects row
\(i\) in \(r-i\) positions for \(1\le i\le r\), and the opposite
cyclic displacement has the same intersection. Therefore
\[
 F_{\rm cyc}=2v\sum_{i=1}^{2m-1}(m-i)^2
            =\tfrac{2v}{3}(m-1)m(2m-1).
\]
Every admissible \(U\) exceeds this quantity. Thus \(U-\mu\gg m^4\)
for large \(m\) and the improvement in (1) is at most \(O(m^2)\),
uniformly in \(U\). The same obstruction lasts through \(k=o(m)\)
successive linear tilts, even with different deterministic ceilings.
Their terminal energy law weights the original one by
\(w=\prod_{i=1}^k(1-F/U_i)\). Since \(0<w\le1\) and
\(w\ge1-F\sum_i 1/U_i\), its mean is at least
\(\mathbb E[Fw]\ge\mu-O(km^2)\) and at most \(\mu\) by (1).

## Finite-time denoising with exponential energy weights

Let \(g_*\) be the energy of any known core at the prescribed order.
Give all cores weight \(\exp(-\beta F)\), with \(\beta>0\), and use
the posterior mean of \(X\) under these weights as the drift. No
Hadamard at the prescribed order is needed to define this diffusion.
Its hidden binary core \(G\) satisfies, for \(u>0\),
\[
 \Pr\!\left(F(G)>g_*+\frac{v^2\log 2+u}{\beta}\right)\le e^{-u}.
\]
Indeed its partition sum includes a term \(e^{-\beta g_*}\), and
there are at most \(2^{v^2}\) cores. At time \(T\), round each entry of
\(\Theta_T/T+(r/v)J\) at \(1/2\). In the Gaussian observation
representation each entry has its true binary value plus centered
Gaussian noise of variance at most \(1/T\), since orthogonal
projection onto \(L\) contracts the norm of a unit cell.
A union bound gives probability at most \(v^2 e^{-T/8}\) of any
wrong entry. Hence with probability at least \(1-e^{-u}-v^2 e^{-T/8}\)
the rounded matrix has the exact margins and the stated energy bound.
For instance, \(\beta=1,\ u=v^2,\ T=32\log v\) give failure probability
at most \(e^{-v^2}+v^{-2}\). At every sufficiently large admissible
order a deterministic core supplies \(g_*\le n^{2+o(1)}\).
[Construction supplying the benchmark energy](cropped_core.md)

The time \(T\) is diffusion time. Computing its posterior drift is a
separate requirement. More precisely, let \(a_\beta\) be the exact
drift and let \(\widehat a_t\) be a bounded adapted approximation
using the same Brownian covariance and initial condition. On \([0,T]\)
the additional failure probability is at most
\[
 \frac12\left(\mathbb E_{\widehat a}
       \int_0^T\|\widehat a_t-a_\beta(\Theta_t)\|^2\,dt\right)^{1/2}.
\]
Girsanov's formula bounds the relative entropy of the approximate
path law by one half of the expected integrated squared error.
If the approximation uses auxiliary randomness, projecting onto the
matrix path can only decrease that entropy. Pinsker's inequality then
bounds the change in the probability of the event defined by the
rounded output.

This bound transfers a known energy benchmark to the diffusion.
It supplies no lower benchmark by itself. To use the linear guide
for existence, (3) would require an accumulated expected decrease
exceeding \(\mu-\Delta_m\). For either guide, reaching zero with
positive probability at every sufficiently large order remains open.

## How much observation time recovers the binary core?

There is a sharp leading constant when the decoder uses both margins.
Put \(v=n-1\). At time \(T=8\log v\), it recovers the hidden core
with probability tending to one, uniformly in the core and hence
under any of the exact guides above. At \(T=12\log v\) its error is
\(O(v^{-2}/\sqrt{\log v})\). Conversely, for any fixed \(0<\eta<8\),
at \(T=(8-\eta)\log v\) the same decoder fails with probability
tending to one, uniformly in the hidden core. Under the uniform
prior it is optimal among decoders given the full observation path.

Given the observation \(\Theta_T\), maximize
\(\langle\Theta_T,G'\rangle\) over the binary cores with the specified
margins. This is a bipartite minimum-cost flow problem with unit cell
capacities. All cores have the same norm, so it is also the
maximum-likelihood rule. The Gaussian likelihood of the whole path
depends on the hidden core only through \(\Theta_T\).

Fix a true core \(G\). In the difference from any alternative, direct
the deleted ones from row to column and the added ones from column to
row. Both margins agree, so this balanced graph is an edge-disjoint
union of simple directed cycles. The score gain adds over the cycles.
If an alternative wins, some alternating cycle has positive gain.
Ties have probability zero. For a single cycle involving \(\ell\)
rows and \(\ell\) columns, let \(C\) be its signed change. Then
\(\langle G,C\rangle=-\ell\) and \(\|C\|^2=2\ell\). Since \(C\)
has zero margins, the projected Brownian noise has full variance in
its direction. The chance of a gain is
\(\Pr\{Z>\sqrt{T\ell/2}\}\) for a standard normal \(Z\).
There are at most \(v^{2\ell}/\ell\) such cycles, since each ordered
list of distinct rows and columns specifies at most one cycle in
this orientation, and its \(\ell\) cyclic starting points give the
same change. The Gaussian tail bound and a union bound give
\[
 \Pr\{\widehat G\ne G\mid G\}
 \le {C_0\over\sqrt T}
       \sum_{\ell=2}^{v}
       {(v^2e^{-T/4})^\ell\over \ell^{3/2}} .
\]
At \(T=8\log v\) the series is bounded. At \(12\log v\) it is
\(O(v^{-2})\). For example the low-energy guarantee above transfers
to this decoder at \(12\log v\), with total error at most
\(e^{-v^2}+O(v^{-2}/\sqrt{\log v})\). This bounds the time to
recover the core selected by the guide. Its energy is determined
by the endpoint law.

For the chosen-pair test, already at \(T=8\log v\) we have
\[
       |p_{\rm decoded}-p_{\rm hidden}|
          =O\!\left(\frac{1}{v\sqrt{\log v}}\right)
\]
for every prior. Here the pair belongs to the normalized,
bordered sign square in both cases, and the same axis and labels
are used in both tests. In a cycle decomposition of the winning
change, every cycle has nonnegative gain, since reverting a
negative-gain cycle would improve the winner. A single cycle can
change the test only if the pair includes one of its \(\ell\)
affected labels on the chosen axis. This costs probability at most
\(2\ell/n\). Count simple alternating cycles more closely by starting
with any row, choosing each deleted entry among its \(r\) ones and
each subsequent row among the \(v-r\) zeros in its column. The last
row is fixed by closure. There are at most
\(v r^\ell(v-r)^{\ell-1}/\ell\le2[r(v-r)]^\ell/\ell\) cycles.
Sum their gain probabilities with the extra factor \(2\ell/n\).
Since \(r(v-r)e^{-T/4}<1/4\) at \(T=8\log v\), the remaining
series is bounded by a constant times \(\sum_{\ell\ge2}4^{-\ell}/\sqrt\ell\).
This proves the estimate uniformly in the hidden core. In particular
a hidden pair bound \((n-1)p_{\rm hidden}\le1-\delta\), for fixed
\(\delta>0\), survives finite observation and decoding for large \(n\).

For the converse, count the legal rectangles on which changing four
cells improves the likelihood. For rows \(i,j\), the number \(b_{ij}\)
of columns of type \((1,0)\) equals the number of type \((0,1)\).
Their pair contributes \(b_{ij}^2\) legal rectangles.
The mean of \(b_{ij}\) over unordered pairs is \(r(v-r)/(v-1)\)
by summing over columns. Thus every core in this note has
\(\Theta(v^4)\) legal rectangles, by Cauchy–Schwarz and \(r=(v-1)/2\).
Let \(Y\) count those that beat the true core. Each succeeds with
probability \(\Pr\{Z>\sqrt T\}\asymp e^{-T/2}/\sqrt T\) in the
stated logarithmic regime.

Distinct rectangles sharing no cell give independent Gaussian scores
because their signed changes belong to the zero-margin space and have
zero inner product. There are \(O(v^6)\) ordered pairs sharing one
cell and \(O(v^5)\) sharing two. Their standardized scores have
correlation \(1/4\) and \(1/2\), respectively, since every common
cell has the same signed change. For correlation \(\rho\) the
chance of two gains is at most \(e^{-T/(1+\rho)}\) by testing the
sum of the two normal scores. It follows that
\[
 {\operatorname{Var}Y\over(\mathbb EY)^2}
 \le {1\over\mathbb EY}
       +O\!\left(Tv^{-2}e^{T/5}+Tv^{-3}e^{T/3}\right).
\]
At \(T=(8-\eta)\log v\) the mean tends to infinity and the right
side tends to zero. With probability tending to one a legal
rectangle already has higher likelihood. This proves the converse
for this decoder and the uniform-prior optimality gives the stated
statistical lower bound. An informative energy prior can also enter
the decoding rule, so that lower bound need not hold for its optimal
decoder.

## Drift required to make most pairs orthogonal

Let \(a_U\) be the posterior drift for the uniform prior on \(\Omega\).
Run a controlled diffusion
\[
 d\Theta_t=(a_U(\Theta_t)+u_t)\,dt+dB_t,\qquad \Theta_0=0,
\]
and apply the maximum-weight exact-margin decoder at a deterministic
time \(T=T_n>0\). Border its output \(G\) by an all-plus row and column
around the sign core \(2G-J\). Let \(p_n\) be the probability that two
distinct uniformly sampled rows or columns of the bordered square
have nonzero inner product, choosing the axis with equal probabilities.
If \(p_n\to0\), then
\[
  \liminf_{\substack{n\to\infty\\4\mid n}}
  \frac{1}{n^2}\,\mathbb E_u\int_0^{T_n}\|u_t\|_F^2\,dt
  \ \ge\ \log 2.                                                   \tag{5}
\]
This holds for bounded adapted controls, including randomized ones,
and whenever the same Girsanov relative-entropy inequality holds.
In particular, an energy budget of at most \((\log2-\eta)n^2\) for
fixed \(\eta>0\) forces \(\liminf p_n>0\), by applying (5) on any
subsequence along which \(p_n\) would tend to zero.

**Counting sign squares.** Write \(R(H)\) for the number of nonorthogonal
unordered row pairs of an \(n\)-square sign matrix. For any \(e=o(n^2)\),
\[
       \#\{H:R(H)\le e\}\le 2^{n^2/2+o(n^2)} .                  \tag{6}
\]
First specify the graph of the failed row pairs and the rows retained
by taking a basis greedily in their given order. There are at most
\(2^n\sum_{j\le e}\binom{\binom n2}j=\exp(o(n^2))\) specifications,
by the binomial entropy bound. Suppose the previous basis has \(i\)
members and \(d\) of them are joined to the arriving row. The other
\(i-d\) impose independent orthogonality constraints. An independent
arrival therefore has at most \(2^{n-i+d}\) sign choices. A dependent
arrival lies in the previous span, on which these constraints still
have rank \(i-d\) because their normal vectors lie in that span.
It has at most \(2^d\) sign choices. In both steps we use the fact that
a dimension-\(k\) subspace has an injective projection onto some \(k\)
coordinates. The sum of the \(d\)'s is at most \(e\). Through the
independent arrivals the exponents \(n-i\) sum to at most
\(n(n+1)/2\), which proves (6), including for singular squares.

**A direct bound at long observation times.** Denote the uniform
reference path law by \(P_U\). For a candidate \(G'\in\Omega\) at Hamming
distance \(d\) from the hidden core \(G\), its score difference has
mean \(-Td/2\) and variance \(Td\) given \(G\). The zero margins of
\(G'-G\) give the stated variance for Brownian noise on \(L\).
Thus any set \(A\) of regular cores satisfies
\[
 P_U\{\widehat G_T\in A\}
 \le \frac{|A|}{|\Omega|}\big(1+e^{-T/8}\big)^{v^2}.              \tag{7}
\]
Indeed, sum the Gaussian bound \(e^{-Td/8}\) over all hidden cores
for each fixed candidate, allowing all \(\binom{v^2}d\) ways to change
\(d\) cells. The case \(d=0\) contributes one. Conditioning fair
independent bits on their margins costs at most \(O(n\log n)\) nats,
so \(\log|\Omega|=v^2\log2-O(n\log n)\). If \(T\to\infty\), (6)
and (7) give reference probability at most
\(2^{-n^2/2+o(n^2)}\) for \(R\le e=o(n^2)\). At the decoding time
\(T=8\log v\), the extra logarithm in (7) is at most \(v\).
[Elementary count for the margin conditioning](fixed_margin_diffusion_temperature.md#a-lower-tail-under-the-uniform-law)

**Why the bound also holds at short times.** First remove the conditioning
on the margins of the hidden bits, at the same cost \(O(n\log n)\).
Before conditioning we may use independent scores
\(Y_{ij}=T G_{ij}+\sqrt{T}\,Z_{ij}\), with independent fair bits and
standard normals. Conditional on the margins, their orthogonal
projection onto \(L\) has exactly the law of \(\Theta_T\) under \(P_U\).
Projection subtracts row and column fields and hence leaves every
comparison of feasible scores unchanged. Before conditioning, the
scores have a common continuous distribution function \(D_T\).

For a fixed optimal core with sign pattern \(\sigma\), there exist row
and column potentials \(\alpha_i,\beta_j\) such that a one requires
\(Y_{ij}\ge\alpha_i+\beta_j\) and a zero requires
\(Y_{ij}\le\alpha_i+\beta_j\). Indeed, direct each one from column to
row with cost \(Y_{ij}\), and each zero back with cost \(-Y_{ij}\).
A negative cycle would improve the score. Shortest distances from
an extra vertex joined to every vertex by a zero-cost outgoing edge
give feasible potentials, with the column distances negated.
The thresholds \(P_{ij}=D_T(\alpha_i+\beta_j)\) are nondecreasing
along both axes after sorting rows and columns. The variables
\(D_T(Y_{ij})\) are independent uniforms before margin conditioning.

When \(R(H)\le e=o(n^2)\), the operator norm of its core sign matrix
satisfies
\[
 \|\sigma\|_{\rm op}^2\le\|H\|_{\rm op}^2
 \le n+\|HH^{\mathsf T}-nI\|_F\le n+n\sqrt{2e}=o(n^2).
\]
This implies, uniformly in the sorted thresholds and permutations,
\[
             \left|\sum_{ij}\sigma_{ij}(P_{ij}-1/2)\right|
                      =o(n^2).                                     \tag{8}
\]
To see this, each level set of a monotone array consists of nested
column suffixes in row order. Divide the sorted rows into \(k\)
consecutive groups of size at most \(\lceil v/k\rceil\). Use the
smallest suffix in each group to approximate the set by \(k\)
rectangles. The number of missed cells is at most \(v\lceil v/k\rceil\)
because the increases in suffix sizes sum to at most \(v\).
The sum of the absolute sign discrepancies on the rectangles is at most
\(\|\sigma\|_{\rm op}v\sqrt{k}\), by Cauchy–Schwarz on the group
sizes. Taking \(k\to\infty\) slowly makes both bounds \(o(n^2)\).
Integrating the level sets proves (8), with the whole square handled
by the same discrepancy bound.

Round each threshold down to the nearest multiple of \(1/K\), with
\(K=\lceil\sqrt v\rceil\), and call the rounded array \(Q\).
There are at most \((v!)^2\binom{2v}{v}^K=\exp(o(n^2))\) possibilities,
since each nontrivial level set of a sorted array is specified by a
monotone lattice path. For fixed \(Q\), a prescribed one requires
the uniform observation to be at least \(Q_{ij}\), and a prescribed
zero requires it to be at most \(Q_{ij}+1/K\). Independence bounds
their joint probability by a product of \(v^2\) factors. Their
arithmetic mean is at most
\[
        \frac12 + \frac{1}{v^2}
              \sum_{ij}\sigma_{ij}(1/2-Q_{ij})+\frac1K
            =\frac12+o(1)
\]
by (8), which applies to \(Q\) as well. The arithmetic–geometric mean
inequality, followed by a union bound over the arrays, gives probability
at most \(2^{-v^2+o(n^2)}\) for each such prescribed core. Restoring
the margin conditioning and summing over (6) gives
\(P_U\{R\le e\}\le 2^{-n^2/2+o(n^2)}\), uniformly in \(T>0\).

Finally, \(\mathbb E_u R\le n(n-1)p_n\). If \(p_n\to0\), Markov's
inequality gives an \(e=o(n^2)\) for which the controlled probability
of \(A=\{R\le e\}\) tends to one. Data processing for the indicator
of \(A\) gives
\[
 D_{\rm KL}(P_u\|P_U)\ge P_u(A)\log(1/P_U(A))-\log 2
       \ge (\tfrac12\log 2-o(1))n^2 .
\]
The path entropy is at most \(\tfrac12\mathbb E_u\int_0^T\|u_t\|_F^2dt\).
This proves (5). If a binary core is instead drawn from the uniform
reference posterior at the stopped field, the reference output is
exactly uniform by conditional expectation, so (6) gives the same
conclusion directly. The bound specifies the size of the required
drift change. Constructing one that reaches the pair threshold at all
large admissible orders remains open.

## Attaining the sharp action bound at any positive observation time

Fix any deterministic observation times \(T_n>0\), which may tend to zero.
For the maximum-weight exact-margin decoder, there are bounded adapted
drifts for which the mixed pair failure probability is \(O(n^{-2/3})\) and
\[
 \mathbb E_u\int_0^{T_n}\|u_t\|_F^2\,dt
       \le 2v^2\log 2+O(v^{3/2}\log v).
\]
The rectangular Gram count gives the matching lower bound
\((2\log 2-o(1))n^2\) for every sequence of controls with \(p_n\to0\).
Thus the leading constant is the same even when the available time
shrinks. The bound on the magnitude of each drift may depend on \(n\)
and \(T_n\). [Rectangular Gram count and action lower bound](fixed_margin_pair_diffusion.md)

We first bound the reference probability of decoding any prescribed
\(G_*\in\Omega\). Write \(T=T_n\). Before conditioning on the margins,
the hidden bits \(G_{ij}\) are independent and fair, and the observed
scores \(Y_{ij}=TG_{ij}+\sqrt{T}Z_{ij}\) have median \(T/2\). With
probability \(2^{-v^2}\), the scores exceed this median exactly at the
ones of \(G_*\). On this event \(G_*\) uniquely maximizes the score
over \(\Omega\), since every competitor replaces some of these higher
scores by lower ones. Projecting the observations onto \(L\) preserves
the comparison.

Given that event, the hidden bits are independent flips of \(G_*\)
with common probability \(s=\Phi(-\sqrt T/2)\), where \(\Phi\) is the
standard normal distribution function. Uniformly for \(0\le s\le1/2\),
the probability that the flipped matrix has the required margins is
at least \(\exp(-O(v^{3/2}\log v))\). For \(s\le1/v\), the event of no
flips alone has probability at least \((1-1/v)^{v^2}\). Otherwise each
row or column sum has mean \(r+s\), because \(v-2r=1\), and variance
at most \(v/4\). With probability at least \(1/2\), the sum of all
absolute margin deviations is therefore at most \(C v^{3/2}\).

Repair each such matrix by first balancing its rows using one flip per
unit of row deviation. Each flip increases the total column deviation
by at most one. Now take a surplus column and a deficit column. The
surplus column has a one in some row where the deficit column has a
zero, since its sum is larger. Swapping the two entries keeps the row
balanced and reduces the total column deviation by two. These operations
reach \(\Omega\) in at most \(C'v^{3/2}\) flips. Fix the choices
deterministically. Each repaired matrix has at most
\(\sum_{j\le C'v^{3/2}}\binom{v^2}{j}=\exp(O(v^{3/2}\log v))\)
preimages. A flip changes the likelihood under the independent noise
law by at most a factor \((1-s)/s\le v\) in either direction. Summing
the likelihoods over the repair fibres proves the margin estimate.
Conditioning the original fair bits on their margins now shows that
the uniform reference path law satisfies
\[
 \pi_*:=P_U\{\widehat G_T=G_*\}
       \ge 2^{-v^2}\exp(-O(v^{3/2}\log v)).
\]
The implied constant is independent of \(G_*\) and \(T>0\).

To realize the control with bounded drift, let \(A\subset L\) be the
open set of fields at which \(G_*\) wins strictly. Ties have probability
zero. Choose a smooth compactly supported \(f\) in \(A\) with
\(0\le f\le1\) and \(\mathbb E_{P_U} f(\Theta_T)\ge\pi_*/2\).
Set \(w=f+\pi_*/n^2\) and tilt the reference path law by
\(w(\Theta_T)/\mathbb E_{P_U}w(\Theta_T)\), obtaining \(Q\). Then
\[
 Q(\Theta_T\notin A)\le 2/n^2,\qquad
 D(Q\|P_U)\le \log\!\left(\frac{2(1+\pi_*/n^2)}{\pi_*}\right).
\]
If \(P_s\) denotes the reference transition semigroup, the Doob
transform adds \(u_t=\nabla\log P_{T-t}w(\Theta_t)\) to the drift.
Indeed \(P_{T-t}w(\Theta_t)\) is the conditional expectation of
the terminal weight, and Itô's formula gives its stochastic
logarithm. The uniform posterior drift \(a_U\) is globally Lipschitz
because its derivative is a covariance on a finite set. With
Lipschitz constant \(L_a\), synchronous coupling gives
\(\|\nabla P_s w\|_\infty\le e^{L_a s}\|\nabla w\|_\infty\).
The positive lower bound on \(w\) now bounds \(u_t\) throughout
\([0,T]\). Girsanov's formula gives
\(\mathbb E_Q\int_0^T\|u_t\|_F^2\,dt=2D(Q\|P_U)\).

Choose \(G_*\) from the fixed-margin construction with pair failure
\(O(n^{-2/3})\). Since the decoder returns it except with probability
at most \(2/n^2\), the same pair bound holds for the controlled output.
This argument uses the decoder's deterministic choice at a given field.
Sampling a core from the reference posterior at that field introduces
another source of randomness, so the arbitrary-time upper bound
established here is specific to maximum-weight decoding.
[Fixed-margin witness at every sufficiently large multiple of four](flat_fixed_margin_pairs.md)
