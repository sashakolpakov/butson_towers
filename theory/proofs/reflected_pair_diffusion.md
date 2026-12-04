# A diffusion that stays inside the fixed-margin polytope

At order \(n=4m\ge8\), put \(v=n-1\) and \(r=2m-1\). The state is a
real \(v\)-square \(x\) with entries in \([0,1]\) and every row and column
sum \(r\). Call this polytope \(P\). Let \(S(G)\) count all nonorthogonal
unordered row and column pairs after bordering the binary core \(G\) in
the usual way. Write \(S_0\) for its minimum over binary \(G\in P\).

There is a reflected diffusion on \(P\) whose decoded matrix attains
\(S_0\) with probability at least \(1-2e^{-n^2}\), for all sufficiently
large multiples of four. Its drift is an explicit function of its current
matrix and a time schedule. One evaluation uses \(O(n^3)\) real arithmetic
operations. The proved time bound is exponential in \(n^2\). The argument
requires neither a known minimizer nor a sum over the binary cores.

## The drift and the exact test

Let \(L\) be the space of matrices with row and column sums zero. In a
stage with integer threshold \(k\), use the reflected Langevin diffusion
with generator \(\Delta_L-\nabla_L V_k\cdot\nabla_L\) and normal reflection
on the boundary of \(P\). Thus the Brownian coefficient is \(\sqrt2\)
on \(L\). Projection of a gradient onto \(L\) subtracts its row and
column means and adds back its grand mean. In the relative interior
the drift is \(-\nabla_L V_k\). Normal reflection keeps the same margins
on boundary faces. The invariant density relative to volume on the
margin affine space is proportional to \(e^{-V_k}\), by the Neumann
Dirichlet form \(\int\|\nabla_L f\|^2 e^{-V_k}\).
[Tanaka, reflected diffusions in convex regions](https://doi.org/10.32917/hmj/1206135203)

For a real core \(x\), let \(H(x)\) have positive border and interior
\(2x-J\). Start with the continuous Gram energy
\[
 V_{\rm base}(x)=n^{-2}\|H(x)H(x)^{\mathsf T}-nI\|_F^2.
\]
It lies in \([0,n^2]\) since each entry of the defect has magnitude
at most \(n\). At zero energy every row of \(H(x)\) has squared norm
\(n\). Since its \(n\) entries lie in \([-1,1]\), they must all be
signs, so a zero in \(P\) already gives a Hadamard matrix. More generally,
as soon as \(V_{\rm base}(x)\le 1/(10n^{3/2})\), the current state
rounds entrywise to a Hadamard core. This follows from
\(n^2 V_{\rm base}=16E(x)\) and the
[energy-only rounding theorem](fractional_energy_gap.md).
To reward
fields that decode to a core with \(S\le k\),
use two levels \(a=r/(4v)\), \(b=a+3/4\), and let \(\delta=1/32\).
The centre for \(G\) is \(c_G=aJ+(3/4)G\). Its margins are exactly \(r\).
The intervals of radius \(\delta\) about the levels are disjoint and
inside \((0,1)\).

Choose a \(C^2\) bump \(\kappa\) supported on \([-\delta,\delta]\),
equal to one on \([-\delta/2,\delta/2]\), with values in \([0,1]\).
Put \(M(x)=\prod_{ij}(\kappa(x_{ij}-a)+\kappa(x_{ij}-b))\).
Use a \(C^2\) quantizer \(h\) equal to zero throughout the interval
at \(a\), one throughout the interval at \(b\), and between zero and
one elsewhere. If \(M>0\), every entry of \(h(x)\) is binary.

Multiply \(M\) by the following two tests. For the margins use the
product of bumps in each row and column sum of \(h(x)\) minus \(r\).
Each bump equals one at zero and vanishes for absolute value at least
\(1/2\). For the pairs, form \(H(h(x))\) and sum a \(C^2\) function of
every distinct pair inner product on both axes. This function lies in
\([0,1]\), equals zero at zero, and equals one at absolute value at least
one. Apply to the sum a cutoff that equals one up to \(k\) and zero from
\(k+1\) onwards. Denote the product of \(M\) and the two tests by
\(\Psi_k\in[0,1]\). All the cutoffs may be made with the polynomial
\(10s^3-15s^4+6s^5\) on a transition interval scaled to \([0,1]\),
with constant continuations. Set
\[
                 V_k=V_{\rm base}-10n^2\Psi_k .
\]
Computing both Grams and differentiating these products takes \(O(n^3)\)
operations, using the product rule in a forward and a backward pass.

If \(\Psi_k(x)>0\), the entries of \(G=h(x)\) are binary. The margin
tests then force its row and column sums to equal \(r\), and the pair
test reads the integer \(S(G)\) exactly. Thus \(S(G)\le k\). Conversely,
for each binary core with \(S(G)\le k\), the entire part of the margin
affine space within entrywise distance \(\delta/2\) of \(c_G\) is in
\(P\) and has \(\Psi_k=1\). In particular \(\Psi_k\) is identically zero
when the threshold is infeasible.

## What Brownian motion can do before decoding

There is a simple initialization for which the ratio of final to initial
continuous Gram energy converges to \(1/2\) in probability as \(n\) grows
through the multiples of four.
It can be used before the reflected stages. It does not need a binary
core of low energy as input.

Write \(Q=I-J/v\) and \(Y=x-(r/v)J\). With orthonormal bases adapted to
the constant vector, \(H(x)\) decomposes into
\(\left(\begin{smallmatrix}1&\sqrt v\\ \sqrt v&-1\end{smallmatrix}\right)\)
and \(2Y\) on the two copies of \(\mathbf1^\perp\). The first block
has Gram \(nI\). Consequently, with \(h=v-1\),
\[
 V_{\rm base}(x)=h-\frac8n\|Y\|_F^2+
                     \frac{16}{n^2}\operatorname{tr}((YY^{\mathsf T})^2).
                                                                    \tag{1}
\]
For the reflected process itself, in the interior wherever the threshold
force vanishes, its generator gives the exact drift
\[
 \mathcal L V_{\rm base}=-16h^2/n+
          64(2h+1)\|Y\|_F^2/n^2-\|\nabla_L V_{\rm base}\|_F^2 .
\]
Indeed in \(h\)-square orthonormal coordinates the gradient of the fourth
power trace is \(4YY^{\mathsf T}Y\), and its Laplacian is
\(4(2h+1)\|Y\|_F^2\). In particular the expected instantaneous change
is strictly negative throughout the interior region with inactive
threshold and \(\|Y\|_F^2<h^2n/[4(2h+1)]\).

For the half-energy initialization use independent standard scalar
Brownian motions \(Z_{ij}\) from zero, each stopped on first reaching
either \(-a_0\) or \(a_0\), where \(a_0=1/(2\sqrt2)\).
Start with \(Y_0\) independent and uniform on the radius-\(1/64\)
ball of \(L\), and evolve \(Y=Y_0+QZQ\). Stop the whole displacement
if \(\|QZQ\|_\infty\) reaches \(5/12\), where this norm is the largest
absolute entry. The margins are exact throughout, and the choice of
stop keeps the process inside \(P\) for all sufficiently large \(n\).

With probability \(1-O(v e^{-c v})\) the whole-displacement stop never
acts. Each row mean of \(Z\) is a bounded martingale ending in the mean
of \(v\) independent fair signs times \(a_0\). Its terminal exponential
moment at parameter \(s\) is at most \(\exp(s^2a_0^2/(2v))\). Applying
Doob's inequality to the exponential and to its negative-parameter
counterpart bounds the chance of an absolute excursion beyond \(1/64\)
by \(2e^{-cv}\). The column means obey the same bound, and the grand
mean is the average of the row means. On the simultaneous event,
\(\|QZQ\|_\infty\le a_0+3/64<5/12\).
Also, by time \(C\log n\) all \(v^2\) individual motions have reached
their two-point boundaries with probability tending to one. In every
unit time interval a Brownian displacement of magnitude greater than
\(2a_0\) forces an exit from any starting point in the interval.
The Markov property gives a geometric upper tail and a union bound
gives the claim for an absolute \(C\).

It remains to compute (1) with \(Z=a_0R\), where \(R\) is a square of
independent uniform signs. We have \(\|R\|_F^2=v^2\) and
\(\operatorname{tr}((RR^{\mathsf T})^2)/v^3\to2\) in probability.
Indeed the diagonal contributes \(v^3\). Each squared row-pair inner
product has mean \(v\) and variance \(2v(v-1)\). Two different pairs
have zero covariance, even if they share a row, by conditioning on
that row. This gives variance \(O(v^4)\) for the trace.
Moreover \(\|R\|_{\rm op}=O(\sqrt v)\) except with probability
\(e^{-\Omega(v)}\). For fixed unit vectors \(u,w\), \(u^{\mathsf T}Rw\)
has tail at most \(2e^{-t^2/2}\) at \(t\); take \(1/4\)-nets of
size at most \(9^v\) on the two spheres and then take \(t=C'\sqrt v\).
Replacing \(R\) by \(QRQ\) changes it by a matrix of rank at most two.
On this norm event the two row Grams differ by rank at most four and
have operator norm \(O(v)\). If they are \(A,B\), then
\(|\operatorname{tr}(A-B)|=O(v)\) and
\(|\operatorname{tr}((A-B)(A+B))|=O(v^2)\), by the trace norm bound
for a finite-rank matrix. Adding \(Y_0\) after projection changes the Frobenius square
by \(O(v)\) and the fourth power trace by \(O(v^2)\), using its bounded
Frobenius norm and the gradient \(4YY^{\mathsf T}Y\).
Equation (1) consequently gives
\[
 \frac{V_{\rm base}(x_{\rm start})}{n}\longrightarrow 1,\qquad
 \frac{V_{\rm base}(x_{C\log n})}{n}
 \longrightarrow 1-8a_0^2+32a_0^4=\tfrac12
 \quad\hbox{in probability}.
\]
This measures energy on the fractional state. In fact, on the same
high-probability event, rounding its entries at \(1/2\) just returns
the original independent sign pattern in binary form. Its margins
still require decoding. Conditional on the stopped displacement the
final state is still uniform on a translate of the radius-\(1/64\)
ball, since its stop is independent of \(Y_0\). Its density relative
to uniform volume on \(P\) is thus bounded by \((64v)^d\), where
\(d=(v-1)^2\). This is sufficient for the same finite-time decoding
guarantee below.

## A finite time that suffices

Let \(d=(v-1)^2\) and \(K=L\cap[-1,1]^{v\times v}\). For each accepted
core, \(P\subseteq c_G+K\), while \(c_G+(\delta/2)K\) is contained in its
inner box. The volume ratio is at most \((2/\delta)^d=64^d\). The weight
on \(\{\Psi_k=0\}\) is at most one per unit volume. On this inner box
it is at least \(\exp(9n^2)\). Hence, as soon as one core qualifies,
the stationary probability of \(\Psi_k=0\) is at most
\(64^d e^{-9n^2}\le e^{-2n^2}\).

Start uniformly on the radius-\(1/4\) Euclidean ball about \((r/v)J\)
in the margin affine space. It is contained in \(P\) and can be sampled by
a Gaussian direction in \(L\) and a radius with distribution function
\((4s)^d\) on \(0\le s\le1/4\). As \(P\) is contained in a radius-\(v\)
ball there, the initial density relative to uniform volume on \(P\) is at
most \((4v)^d\). Its density relative to the stationary law for
\(V_{\rm base}\) is at most \(e^{n^2}(4v)^d\).

The uniform Neumann spectral gap on a convex set of diameter at most
\(v\) is at least \(\pi^2/v^2\). Comparing the Dirichlet integrals and
variances for uniform and weighted volume gives a gap of at least
\(\pi^2v^{-2}\exp(-\operatorname{osc}V_k)\), with
\(\operatorname{osc}V_k\le11n^2\).
[Payne and Weinberger's convex-domain inequality](https://doi.org/10.1007/BF00252910)

Use thresholds \(k=0,1,\ldots,n(n-1)\) in that order. At the end of
each stage decode only on \(\{\Psi_k>0\}\), and check the margins and
the pair count in integers. Stop at the first successful check. If every
stage misses, return the regular core with \(G_{ij}=1\) exactly when
\((j-i)\bmod v<r\). Until \(k=S_0\) the process follows the same
base diffusion throughout and can never pass the test. Its density bound
relative to base stationarity persists by the Markov property. At the
first feasible stage, changing the reference density to that of \(V_k\)
costs at most \(e^{10n^2}\) in that bound. Thus the log of the initial
\(L^2\) density norm at this stage is \(O(n^2\log n)\).
Exponential \(L^2\) contraction at the displayed gap bounds the total
variation distance to stationarity by \(e^{-2n^2}\) after, for instance,
\(v^2 e^{12n^2}\) units of time for large \(n\). This duration is
prescribed before the run and may be used at every stage.
Except with probability at most \(2e^{-2n^2}\), the check succeeds at
the first feasible stage and returns \(S=S_0\). There are at most \(n^2\)
stages. This proves the claimed continuous-time bound.

The part of the drift that rewards a threshold first acts inside boxes
that already decode to a qualifying core. The large time allowance pays
for finding such a box. At an order admitting a Hadamard matrix the first
stage succeeds with high probability. For an arbitrary order, this proof
finds the optimum but leaves its value undetermined. The stopping
inequality still requires \(S_0<n\). The time estimate concerns the
continuous process and gives no bit bound for a discretized simulation.
[Stopping inequality](gram_pair_threshold.md) ·
[Observation diffusion and discrete sampling complexity](fixed_margin_pair_diffusion.md)

## The chance of visiting a well by a prescribed time

Keep one stage \(k\) running, and let \(\mathcal A\) be a nonempty class of
binary cores containing every core with \(S\le k\). Watch the open set
\(U=\{M(x)>0,\ h(x)\in\mathcal A\}\). Each visit decodes a binary core
whose margins and membership can be checked exactly. For the class
\(\{S\le k\}\), this set is precisely \(\{\Psi_k>0\}\).
For every \(x\in P\) and \(T>0\), there is an absolute \(C\) such that
\[
 \mathbb P_x\{\text{some }t\in[0,T]\text{ has }X_t\in U\}
 \ \ge\ p_T:=\exp[-C n^2(1+T+1/T)] .                              \tag{2}
\]
A visit during the interval can be recorded and retained. The process
may have left the well by time \(T\), so (2) makes a different assertion
from the exact-time observation bound in the previous section.

First consider reflected Brownian motion without drift, with generator
\(\Delta_L\). For every nonnegative smooth \(f\) supported in the relative
interior of \(P\), its expectation at \(T\) from \(x\) is at least the
free Brownian expectation from \(x\). Indeed, convolve \(f\) with the free
heat kernel at time \(T-s\) on the margin affine space. At a boundary
point \(z\) the outward derivative of this convolution is nonpositive.
For every outward normal \(\nu\) and \(y\in P\), convexity gives
\((z-y)\cdot\nu\ge0\), and the kernel derivative has the opposite sign.
Itô's formula up to \(T\) therefore contributes a nonnegative term from
inward reflection. Approximation gives the comparison on the open inner
box about any \(c_G\), \(G\in\mathcal A\).

Write this box as \(c_G+D\), with \(D=L\cap(-\delta/2,\delta/2)^{v\times v}\).
Its free Gaussian probability is at least
\[
 \exp[-\|x-c_G\|_F^2/(4T)]\,
 \mathbb P\{\sqrt{2T}\,QZQ\in D\},
\]
where \(Z\) has independent standard normal entries and
\(Q=I-J/v\). This follows by pairing \(u,-u\) in the centered Gaussian
integral over \(D\). The distance \(\|x-c_G\|_F\) is at most \(v\).
The largest entry magnitude of \(QZQ\) is at most four times that of
\(Z\). Requiring each of the \(v^2\) scalar normals to have magnitude
less than \(\delta/(8\sqrt{2T})\) consequently bounds the last
probability below by \(\exp[-C n^2(1+\log(1+T))]\).

The base drift \(b=-\nabla_L V_{\rm base}\) has \(\|b\|_F\le Cn\)
everywhere on \(P\), by (1) and \(\|Y\|_{\rm op}\le\|Y\|_F\le n\).
Girsanov's formula and Cauchy–Schwarz give
\(\mathbb P_b(A)\ge e^{-Cn^2T}\mathbb P_0(A)^2\) on each interval
of length \(T\). Indeed, under the base drift the second moment of the
density that removes \(b\) is at most \(e^{Cn^2T}\) by the exponential
martingale bound. The normal reflection is the same for both laws.
Apply this inequality to the event of visiting \(U\), using the
driftless endpoint estimate on the inner box. Outside \(U\), the
nonnegative differentiable function \(\Psi_k\) and its gradient vanish.
Under a common Brownian driver, a path that avoids \(U\) thus solves both
the base and stage equations throughout the interval. Pathwise uniqueness
on the convex polytope gives the same probability of avoiding \(U\) for
both processes. This proves (2).

The bound is uniform in the current point. By the Markov property, the
chance of missing \(U\) throughout \(j\) successive unit intervals on
one trajectory is at most \((1-p_1)^j\). At \(k=0\), the class of
Hadamard cores is either empty, with visit probability zero, or satisfies
(2). Two larger target classes are known to be nonempty at every
sufficiently large multiple of four. One allows \(S\le C_1 n^{4/3}\)
and the other allows binary energy \(E\le n^2\exp(C_2(\log\log n)^3)\),
for suitable absolute constants. Each contains every Hadamard core, so
either test can be applied to the unchanged stage-zero process. Each
bound concerns its own target class.
[Fixed-margin pair construction](flat_fixed_margin_pairs.md) ·
[All-order energy bound](complementary_matrix_orders.md)

For the central initialization the dependence on short time in (2) is
sharp up to absolute constants. Every decoding well is at Frobenius
distance at least \(\gamma n\) from \(x_c=(r/v)J\) for some absolute
\(\gamma>0\), since every one of its entries is a fixed distance from
\(r/v\). Stop at first radius \(R=\gamma n\) about \(x_c\), or at \(T\).
Before then the threshold drift vanishes. Itô's formula for the squared
radius bounds its increase by \(2dT+2RCnT\) plus a martingale with
quadratic variation at most \(8R^2T\). Inward reflection contributes
a nonpositive term by convexity. The initial radius is at most \(1/4\).
For \(T\) below a sufficiently small absolute constant and \(n\)
sufficiently large, reaching \(R\) requires a martingale increase of at
least \(R^2/2\). The exponential martingale inequality bounds this
probability by \(\exp(-c n^2/T)\). Together with (2) this gives
\(-\log\mathbb P(\text{visit }U\text{ by }T)=\Theta(n^2/T)\) in that
time range for every nonempty target class above.
