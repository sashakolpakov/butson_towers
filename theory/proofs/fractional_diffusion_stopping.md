# When a fractional diffusion state certifies a Hadamard matrix

Let $n=4m$, $v=n-1$, and $r=2m-1$. Consider any real
$v$-square matrix $x$ with entries in $[0,1]$ and all margins
equal to $r$. Its continuous energy is

$$
 E(x)=\|xx^{\mathsf T}-mI-(m-1)J\|_F^2.
$$

Round each entry to its nearest bit, breaking ties in any fixed way.
Write $G$ for the rounded matrix. Let $L_r,L_c$ be the largest
row sum and column sum, respectively, of the entrywise rounding
distances $b_{ij}=\min(x_{ij},1-x_{ij})$. A sufficient stopping test is

$$
 L_r<1,\qquad L_c<1,\qquad E(x)< n(1-L_r)(1-L_c).                 \tag{1}
$$

Whenever (1) holds, bordering $2G-J$ with a positive row and column
gives a Hadamard matrix of order $n$. For example, if each row and
column needs at most $1/2$ in total rounding distance, continuous
energy below $n/4$ suffices. The assertion holds at every multiple of
four and for any path used to reach $x$.
An independent test requires just $E(x)\le\sqrt n/160$, regardless
of how the rounding distances are distributed.
[Proof using an orthogonal completion](fractional_energy_gap.md)

## Proof of the stopping test

The difference between a rounded margin and $r$ is an integer.
Its absolute value is bounded by the corresponding sum of rounding
distances. Hence both sets of margins of $G$ are exact. If $z$
has sum zero, its scalar product with any vector in $[0,1]^v$
has absolute value at most $\|z\|_1/2$, by summing separately over
the positive and negative parts. For rows $i,j$, apply this to
the two terms of

$$
 G_i G_j^{\mathsf T}-x_i x_j^{\mathsf T}
     =(G_i-x_i)G_j^{\mathsf T}+x_i(G_j-x_j)^{\mathsf T}.
$$

The absolute error is at most half the sum of the two row rounding
distances. A failed distinct row pair has integer intersection
different from $m-1$. Its contribution to the continuous row
Gram therefore has absolute value at least $1-L_r$.
The column estimate is the same with $L_c$.

In fact define $d_i=\sum_j x_{ij}(1-x_{ij})$ and
$d'_j=\sum_i x_{ij}(1-x_{ij})$. The row Gram defect has diagonal
$-d_i$ and its column analogue has diagonal $-d'_j$.
The two defects have equal squared Frobenius norms because
$xx^{\mathsf T}$ and $x^{\mathsf T}x$ have the same eigenvalues and both act by $r^2$
on the constant vector. If $e_r,e_c$ count failed unordered pairs
of the rounded, bordered square, each contributes twice off the
diagonal. Thus

$$
 2e_r(1-L_r)^2\le E(x)-\sum_i d_i^2,\qquad
 2e_c(1-L_c)^2\le E(x)-\sum_j (d'_j)^2.
$$

The boundary row and column introduce no failed pairs because the
margins are exact. Every non-Hadamard sign square satisfies
$4e_re_c\ge n^2$. Consequently the stronger sufficient test replaces
$E(x)$ in (1) by

$$
 \sqrt{\big(E(x)-\sum_i d_i^2\big)
             \big(E(x)-\sum_j(d'_j)^2\big)} .
$$

This also explains the strict inequality in (1).
[Pair-product gap and its proof](gram_pair_threshold.md)

## Observing the continuous state at finite time

For the Brownian observation diffusion, choose any prior on regular
binary cores. Let $G_*$ be its hidden draw and $x_t$ the matrix of
posterior means of its entries. At $T=8\log v$,

$$
 \Pr\{\text{(1) holds at }x_T\}
       =\Pr\{G_*\text{ is a Hadamard core}\}
          +O(1/\sqrt{\log v})
$$

uniformly in the prior. More precisely, outside an event of that
probability, the test holds exactly when the hidden core is Hadamard
and, on success, rounding recovers that core.

To see this, let $\widehat G$ maximize the linear score of the
observed field among regular cores. Its symmetric difference from
the hidden core is a union of alternating cycles of nonnegative
score gain. A simple cycle on $\ell$ row labels changes $2\ell$
cells. The count and Gaussian tail estimate for such cycles give

$$
 \mathbb E\|\widehat G-G_*\|_1
 \le \frac{C}{\sqrt T}\sum_{\ell\ge2}
          \frac{[r(v-r)e^{-T/4}]^\ell}{\sqrt\ell}
 = O(1/\sqrt{\log v}).
$$

Here and below the matrix norm with subscript 1 is the sum of absolute
entries. The expectation bound holds conditional on each hidden core.
It follows by summing the lengths of all cycles with nonnegative
gain, even though the maximizing difference uses only some of them.
[Cycle count for the observation process](fixed_margin_diffusion.md#how-much-observation-time-recovers-the-binary-core)

Conditionally on the observations, a bit of posterior mean $p$
has expected distance $2p(1-p)$ from that mean. This is at most
twice its expected distance from either bit. Summing and comparing
with $\widehat G$ gives
$\mathbb E\|x_T-G_*\|_1=O(1/\sqrt{\log v})$.
Except with probability $O(1/\sqrt{\log v})$, this distance is
less than $1/4$, by Markov's inequality. Then rounding recovers
$G_*$ and $L_r,L_c<1/4$.

If $G_*$ is a Hadamard core, let $D=x_T-G_*$. Every row and column
sum of $D$ vanishes, and the singular values of $G_*$ on the
perpendicular space to the constants all equal $\sqrt m$. Hence

$$
 \sqrt{E(x_T)}
 \le 2\sqrt m\,\|D\|_F+\|D\|_F^2
 \le \sqrt n/4+1/16 .
$$

This is less than $3\sqrt n/4$, so (1) holds. If $G_*$ fails,
the same rounding recovers that failed core and the deterministic
test cannot hold. This proves the probability estimate.

The stopping test can be monitored along any continuous path in the
polytope, including a reflected diffusion without a hidden core. The
probability estimate above uses the observation model. For existence at
every sufficiently large admissible order, an unconditional lower bound
on the probability of reaching the stopping region at each such order
is still needed.

## How cold must the reflected Gram diffusion be?

Here the state is the matrix \(x\) itself. Give the reflected diffusion
generator \(\Delta-\beta\nabla E\cdot\nabla\) on the fixed-margin
affine space, with normal reflection. Its equilibrium measure has
density proportional to \(e^{-\beta E}\) with respect to uniform
relative volume. At orders admitting a Hadamard matrix, there are
absolute constants \(a,A,C>0\) such that for \(d=(n-2)^2\) and
\(\beta\ge C/n\),

$$
 \Pr_{\beta}\{a d/\beta \le E \le A d/\beta\}
       \ \ge\ 1-2e^{-d}.
$$

In particular, an inverse temperature \(\beta\ge C_1 n^{3/2}\) for
sufficiently large absolute \(C_1\) puts equilibrium below the
energy-only rounding threshold with probability at least \(1-2e^{-d}\)
at each such order. If \(\beta\le c_1 n^{3/2}\) for sufficiently small
absolute \(c_1>0\), that probability is at most \(2e^{-d}\). At orders
without a Hadamard matrix the threshold region is empty for every
temperature. These estimates describe equilibrium. The time required by
a trajectory from a chosen starting point is a separate question.

For the proof let \(V(u)\) be the fraction of the polytope with
\(E\le u\). The upper volume bound holds at all orders and all \(u>0\):
\(V(u)\le(K_+\sqrt u/n^{3/2})^d\). At Hadamard orders there is also a
lower bound \((K_-\sqrt u/n^{3/2})^d\) for \(0<u\le c_0 n^3\), with
absolute positive constants. [Volume estimates](fractional_diffusion_volume.md)

Put \(u_0=d/\beta\) and \(q=\sqrt{u_0}/n^{3/2}\). Choose \(C\) so
that \(u_0\le c_0 n^3\). The partition function \(Z_\beta\), with
uniform relative volume as reference probability, satisfies
\(Z_\beta\ge e^{-d}V(u_0)\ge(K_-q/e)^d\). Conversely, integrating
the volume bound against an exponential gives

$$
 Z_{\beta/2}=\int_0^\infty (\beta/2)e^{-\beta u/2}V(u)\,du
 \le \left(\frac{K_+\sqrt{2/\beta}}{n^{3/2}}\right)^d
       \Gamma(1+d/2)\le (K q)^d
$$

for an absolute \(K\), by Stirling's bound. The lower-tail probability
at \(au_0\) is at most \(V(au_0)/Z_\beta\), which is at most \(e^{-d}\)
for small enough \(a\). The upper-tail probability at \(Au_0\) is
at most \(e^{-Ad/2}Z_{\beta/2}/Z_\beta\), at most \(e^{-d}\) for
large enough \(A\). Comparing \(u_0\) with \(\sqrt n/160\) gives the
two temperature claims for all sufficiently large \(n\). For smaller
\(\beta<C/n\), decreasing \(\beta\) can only decrease the probability
of any fixed lower-energy interval, by the ordering of the exponential
weights. Obtaining the lower volume bound at an arbitrary order at the
rounding scale would itself prove existence there.

There is an all-order version that does not require a Hadamard core.
Write \(w=\min_{x\in P}E(x)\), \(t=d/\beta\). At every sufficiently
large admissible order and every \(\beta\ge C/n\), the equilibrium law
satisfies, with probability at least \(1-e^{-d}\),

$$
 0\le E-w\le A t\,[1+\log(1+w/t)]                                \tag{2}
$$

for a universal \(A\). In particular \(\beta/(n^{3/2}\log n)\to\infty\)
brings the energy to within \(o(\sqrt n)\) of its minimum with
probability tending to one, uniformly in the order. It leaves open
whether the minimum is zero.

Indeed, the minimum is attained by compactness, and the all-order
crop gives \(w\le n^{2+o(1)}\). Taking \(C\) large enough ensures
\(w+t\le c_0 n^3\) at all large orders. Comparing volume with a
minimizing fractional core in (2a) of the volume proof gives

$$
 Z_\beta\ge e^{-\beta(w+t)}
  \left[\frac{K_-(\sqrt{w+t}-\sqrt w)}{n^{3/2}}\right]^d.
$$

For \(z\ge t\) the numerator of \(\Pr_\beta(E\ge z)\) is at most
\(\int_z^\infty\beta e^{-\beta y}V(y)\,dy\).
Since \((y/z)^{d/2}\le e^{\beta(y-z)/2}\) for \(y\ge z\),
the numerator is at most \(2e^{-\beta z}(K_+\sqrt z/n^{3/2})^d\).
Use \(\sqrt{w+t}-\sqrt w\ge t/(2\sqrt{w+t})\). Set
\(h=w/t\) and \(z=w+At(1+\log(1+h))\), so \(z/t\le(1+A)(1+h)\)
for \(A\ge1\). The logarithm of the ratio is at most

$$
 \log 2 + d\,[1-A(1+\log(1+h))+
       \log(2K_+/K_-)+\tfrac12\log(1+A)+\log(1+h)] .
$$

Choosing \(A\) sufficiently large proves (2).
For the stated \(o(\sqrt n)\) conclusion, the function
\(t[1+\log(1+w/t)]\) increases with \(t\). One may therefore truncate
\(\beta\) from above at \(n^2\) when estimating the error, after which
\(\log(1+w/t)=O(\log n)\) by the crop bound.
[Volume lower bound around a fractional minimizer](fractional_diffusion_volume.md) ·
[All-order crop bound](complementary_matrix_orders.md)
