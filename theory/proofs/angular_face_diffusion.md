# An energy-decreasing diffusion on a fixed face

Let \(n=4m\ge8\), \(v=n-1\), \(k=2m-1\) and \(h=v-1=n-2\).
Let \(x\in[0,1]^{v\times v}\) have all row and column sums equal to
\(k\). An entry is *pinned* when it equals zero or one. Let \(p\) be
their number. Every full-rank fractional point of positive energy with
\(p<h-1\) admits a feasible strict descent. At a first-order stationary
point the descent can be made by a one-dimensional Brownian motion that
preserves the face and stops at a strictly smaller energy almost surely.
A spectral count below extends this conclusion to some faces with a
positive fraction of their entries pinned.

Here rank refers to the action on the \(h\)-dimensional space perpendicular
to the constant vector. Write \(Q=I-J/v\), \(Y=x-(k/v)J\), and put
\[
 D=YY^{\mathsf T}-mQ,
 \quad E=\|D\|_F^2,
 \quad L=\sum_{ij}x_{ij}(1-x_{ij}),
 \quad T=Y^{\mathsf T}DY.
\]
The operator \(D\) is the binary Gram defect
\(xx^{\mathsf T}-mI-(m-1)J\). The trace of \(D\) is \(-L\), and
\(\operatorname{tr}T=E-mL\). These identities and the margin-space
gradient \(4DY\) are derived in the
[rectangle descent proof](continuous_rectangle_descent.md).

## Counting angular directions

Take any skew-symmetric operator \(K\) on the contrast space, extended
by zero on the constants. The matrix \(Z=YK\) has zero row and column
sums. Its first-order contribution to the row Gram is zero, since
\(YZ^{\mathsf T}+ZY^{\mathsf T}=0\). Write \(C=ZZ^{\mathsf T}\). At every
real \(t\) the energy has the exact expansion
\[
 E(x+tZ)=E(x)+2t^2\operatorname{tr}(TKK^{\mathsf T})+t^4\|C\|_F^2.
 \tag{1}
\]
In an orthonormal eigenbasis of \(T\) on the contrast space, with
eigenvalues \(\mu_1,\ldots,\mu_h\), the quadratic coefficient divided by
two is \(\sum_{i<j}(\mu_i+\mu_j)K_{ij}^2\). Let
\[
 I_-=\#\{i<j:\mu_i+\mu_j<0\}.
\]
Skew matrices supported on these pairs form an \(I_-\)-dimensional
negative subspace. Imposing \(Z_{ab}=0\) at every pin costs at most \(p\)
linear equations on \(K\). Whenever \(p<I_-\), there is a nonzero such
\(K\) for which every pinned entry stays fixed. Negativity ensures
\(Z\ne0\). The same argument works with any number of pins when the
actual rank of these equations on the negative subspace is less than
\(I_-\). This test only uses the current matrix.

Suppose \(\operatorname{tr}T=-A<0\). Then
\[
 I_-\ge h-1,\qquad
 I_-\ge\frac{(h-1)^2 A^2}{(h-2)\|T\|_F^2+A^2}.
 \tag{2}
\]
For the first bound, partition the edges of the complete graph on the
even number \(h\) of vertices into \(h-1\) perfect matchings. Explicitly,
label the vertices by \(\infty\) and the residues modulo \(h-1\). In
matching \(t\), pair \(\infty\) with \(t\), and pair \(t+j\) with \(t-j\)
for \(1\le j\le(h-2)/2\). Each matching has total pair sum \(-A\), so
it contains a negative pair. For the second bound, the sum of all pair
sums is \(-(h-1)A\), and the sum of their squares is
\((h-2)\|T\|_F^2+A^2\). The negative pairs therefore have total absolute
value at least \((h-1)A\). Cauchy–Schwarz gives the claimed count.

In particular, suppose \(0<E\le m^2/4\), \(L\ge a\sqrt{h E}\) for
\(0<a\le1\), and \(h\ge a^{-2}\). Then
\[
                  I_-\ge a^2(h-1)^2/13.                         \tag{3}
\]
Indeed \(A=mL-E\ge (ma/2)\sqrt{hE}\). By the singular decomposition,
\(\|T\|_F\le(m+\sqrt E)\sqrt E\le (3m/2)\sqrt E\). Also
\(L=|\operatorname{tr}D|\le\sqrt{hE}\), so \(A^2\le hm^2 E\).
Substitution in (2) proves (3). The extra hypothesis on \(L\) matters
when the trace deficit is concentrated in a few singular directions.

## A stopped Brownian segment

For any \(K\) found above, choose \(a_0>0\) small enough that
\[
 a_0<\min_{Z_{ij}\ne0}\frac{\min(x_{ij},1-x_{ij})}{|Z_{ij}|},\qquad
 a_0^2<\frac{-2\operatorname{tr}(TKK^{\mathsf T})}{\|C\|_F^2}.
\]
Both right sides are positive. For a standard one-dimensional Brownian
motion \(B_t\) from zero, stop at \(\tau=\inf\{t:|B_t|=a_0\}\) and set
\(x_t=x+B_{t\wedge\tau}Z\). The covariance before stopping is the
rank-one operator \(Z\otimes Z\) on the matrix coordinates. Every state
stays in the relative interior of the original face, including both
possible endpoints. Brownian motion exits this bounded interval almost
surely and \(\mathbb E\tau=a_0^2\), by the usual stopped second-moment
identity. Formula (1) shows that both endpoints have the same strictly
smaller energy. At every intermediate time with \(B_t\ne0\) the energy
is also strictly below its starting value. It may fluctuate within
that range. Either deterministic endpoint gives the same decrease.

The escape also works from nearby interior states. This matters for a
diffusion that approaches a face only in the infinite-time limit. Fix
the point \(x\) and a direction \(Z\) obtained above. At \(x\), (1)
gives \(\partial_Z^2E<0\). Choose \(a>0\), \(\gamma>0\), and a
neighborhood \(U\) of \(x\) in the polytope so that for all
\(y\in U\) and \(|r|\le a\), the entire segment \(y+rZ\) is feasible
and \(\partial_Z^2 E(y+rZ)\le-\gamma\). This follows by continuity:
\(Z\) vanishes on all pins of \(x\), and the finitely many cells
where it is nonzero have positive slack at \(x\).

At any \(y\in U\) choose \(\sigma\in\{-1,1\}\) with
\(\sigma\partial_Z E(y)\le0\). Run \(y+\sigma |B_t|Z\) until
\(|B_t|=a\). Here \(|B_t|\) is scalar Brownian motion reflected at
zero, started at zero. Integrating the second derivative gives
\[
 E(y+\sigma rZ)\le E(y)-\gamma r^2/2
 \qquad(0\le r\le a).
\]
The whole excursion stays below or at its starting energy. On stopping,
the drop is at least \(\gamma a^2/2\) and the mean duration is \(a^2\),
uniformly over \(U\). One can start this excursion upon entering \(U\)
at finite time. It changes the driving equation during the excursion.

Finally, a first-order stationary point for minimization over the whole
polytope satisfies \(\langle 4DY,z-x\rangle\ge0\) at every feasible
\(z\). If \(Y\) has full contrast rank and \(E>0\), then \(DY\ne0\).
The centre \(z_0=(k/v)J\) is strictly interior, so the pairing with
\(z_0-x\) must be strictly positive. Otherwise the nearby feasible
point \(z_0-\varepsilon DY\) would give a negative pairing. Since
\(\langle DY,z_0-x\rangle=-\operatorname{tr}T\), (2) applies. A point
that fails first-order stationarity already has a feasible linear
descent. This proves the opening assertion and rules out a positive
local minimum with fewer than \(n-3\) pins at energy below \(m^2\),
where a zero singular value would itself contribute \(m^2\) to \(E\).
The estimates give no uniform bound on the number or total size of
successive descents before a Hadamard rounding threshold is reached.

## Iterating the face test in continuous time

There is a controlled diffusion for which *every* limiting point is
first-order stationary on the polytope and has nonnegative Hessian on
its face. In particular, from any starting state of energy below
\(m^2\), each limiting point is a Hadamard core or has at least
\(n-3\) pins and passes the angular test (its pins kill every negative
angular subspace direction). The direction rule uses the current point
and does not require knowing any stationary point. It changes the
driving direction at stopping times. The smooth energy-tangent
diffusion in the [preceding work](continuous_rectangle_descent.md)
has a different driving equation.

Here are the directions. Write \(g=4DY\), \(H_y=\nabla^2E(y)\),
\(M_2=12v^2+4m\), \(M_3=24v\), and \(\gamma=1/(2M_2)\). On the
polytope \(\|H_y\|_{\rm op}\le M_2\) and
\(\|H_y-H_z\|_{\rm op}\le M_3\|y-z\|_F\). Indeed the derivative
of \(g\) in the direction \(U\) is
\(4(UY^TY+YU^TY+YY^TU-mU)\) on the margin space, where
\(\|Y\|_{\rm op}\le v\). Subtracting this expression at two points
gives the stated Lipschitz bound.

* Take the candidate displacement
  \(d=\Pi_P(y-\gamma g)-y\), using Euclidean projection onto the
  whole polytope. Along this feasible chord,
  \(\langle\nabla E(y+t d),d\rangle\le-M_2\|d\|_F^2\) for
  \(0\le t\le1\), by the projection inequality and the Hessian
  bound. Its decrease at the midpoint is at least
  \(M_2\|d\|_F^2/2\). The continuous function \(d(y)\) vanishes
  exactly at the constrained stationary points.
* Sort all cells by their slack \(\min(y_{ij},1-y_{ij})\), breaking
  ties in coordinate order. For each initial set \(S\) in this
  list, including the empty set, freeze its coordinates. On the
  remaining zero-margin space compute the least Hessian eigenvalue
  \(\lambda\), skipping a zero-dimensional space. If \(\lambda<0\),
  take a unit eigenvector \(U\), with sign chosen so that
  \(\langle g,U\rangle\le0\). Put
  \[
    a=\min\{1,\ \min_{ij\notin S}\min(y_{ij},1-y_{ij}),
                 |\lambda|/(2M_3)\}.
  \]
  The candidate displacement is \(aU\). Its segment is feasible
  because every coordinate of \(U\) has modulus at most one. The
  directional second derivative stays at most \(-|\lambda|/2\)
  along the segment. Energy decreases by at least
  \(|\lambda|a^2/16\) at its midpoint.

Choose a displacement \(V\) giving the largest actual midpoint
decrease. Fix any measurable rule at ties (for a repeated eigenvalue,
one can project the coordinate vectors onto its eigenspace and
normalize the first nonzero projection). From \(y\) run
\(y+|B_t|V\), where \(B\) is a fresh standard scalar Brownian
motion, until \(B\) first leaves \((-1/2,1)\). The next state is
\(y+V/2\) or \(y+V\). Both possible endpoints realize at least the
midpoint decrease. Along the excursion, energy can rise from its
most recent value, but stays at or below its value at departure.
The exit times are independent with mean \(1/2\), by stopping
\(B_t\) and \(B_t^2-t\) in this bounded interval. Their sum
diverges almost surely. If the largest decrease is zero the process
may absorb at its current state.

To prove the limit assertion, let \(y_j\) be the successive departure
points. Their energies decrease to a limit, so the realized drops
and the largest midpoint drops tend to zero along every infinite
sequence. The projection bound forces \(d(y_j)\to0\), giving
first-order stationarity at every cluster point \(y_*\). Its pins
form an initial set of the slack ordering at every sufficiently
nearby point, since all remaining cells of \(y_*\) have strictly
positive slack. On the fixed space that freezes these pins, a
strictly negative least eigenvalue at \(y_*\) would stay uniformly
negative nearby. The corresponding radii \(a\) would stay bounded
away from zero, contradicting the vanishing midpoint drops. This
also proves both stationarity assertions at an absorbing state.

The same conclusions hold between the stopping times. Otherwise
some chosen displacements would have Frobenius norm bounded away
from zero infinitely often. By compactness, take a subsequence
with \((y_j,V_j)\to(y_*,V_*)\) and \(V_*\ne0\). The energy
polynomial along \(y_*+tV_*\) is nonincreasing on \([0,1]\) and
has equal values at zero and \(1/2\), so is constant on the line.
Its leading coefficient is \(\|V_*V_*^T\|_F^2>0\), a contradiction.
Combining the resulting face Hessian test with (1) and (2) gives
the assertion about pins below \(m^2\).

The rule has a finite expected time bound for prescribed tolerances.
Fix \(\epsilon,\rho,\kappa>0\), put
\(a_0=\min(1,\rho,\kappa/(2M_3))\), and set
\[
 \delta=\min(M_2\epsilon^2/2,\,\kappa a_0^2/16).
\]
Within at most \(1+\lfloor E(y_0)/\delta\rfloor\) departures there
is one with \(\|d(y)\|_F<\epsilon\) and Hessian bounded below by
\(-\kappa I\) on the directions fixing all cells of slack at most
\(\rho\). At every departure failing either test, one of the
midpoint bounds forces a drop of at least \(\delta\). The mean time
through this many excursions is half their number. Each departure
uses one convex projection and at most \(v^2+1\) symmetric
eigenvalue problems. These bounds concern the tests at the chosen
tolerances. They leave open whether a positive limiting energy is
possible at large admissible orders.

At a departure with \(0<E(y)\le\sqrt n/160\), the control also has
a geometric rate of capture. For the unique rounded Hadamard core
\(G\), put \(W=y-G\). The [capture estimate](continuous_rectangle_descent.md#exponential-capture-after-rounding)
gives \(\langle g,W\rangle\ge E\) and \(\|W\|_F^2\le2E\).
Compare the projected candidate \(y+d\) with the feasible point
\(y-\gamma W/2\) in the projection objective. It follows that
\[
 -\langle g,d\rangle-\|d\|_F^2/(2\gamma)\ge\gamma E/4.
\]
Taylor's upper bound with Hessian norm \(M_2\) at the midpoint
therefore yields \(E(y)-E(y+d/2)\ge\gamma E/8\), since
\(1/(4\gamma)-M_2/8\ge0\). Every subsequent departure value
contracts by a factor at most \(1-\gamma/8\). The intervening
excursions stay in the rounding region and continuity fixes \(G\).

## A correlated diffusion below the target Gram

Here the noise acts on many entries through one Brownian coordinate.
At every sufficiently large \(n=4m\) there is an interior fixed-margin
core from which a single such diffusion reaches the exact Gram
eigenvalue \(m\) on at least \(c u/\log n\) contrasts on both axes.
The starting squared singular value is \(m-u\) on all \(h=n-2\)
contrasts, with \(u=n^{1/2+o(1)}\). During this step the two Grams
stay bounded above by their targets. A continuation gives a pathwise
decrease of at least \(c' u^3\) in the squared core Gram error from
its initial value \(h u^2\).

To choose the starting point, write the [all-order interior frame](approximate_packet_energy.md#a-fixed-margin-fractional-starting-point-with-equal-singular-values)
as \(\mu J+s' O\), with \(O\) orthogonal on the contrasts and zero on
constants. Let
\[
 \alpha=\max\{n^{-1/2},1-(s')^2/m\},\qquad
 s=(1-\alpha)s',\qquad u=m-s^2 .
\]
Then \(u\asymp n\alpha=n^{1/2+o(1)}\). The new core
\(x_0=\mu J+sO\) mixes the old core with the constant core
\(\mu J\) in proportion \(\alpha\). Thus every entry has distance
at least \(\delta=c_0u/n\) from the boundary for an absolute \(c_0>0\).

Take an even integer \(r\asymp c_1 u/\log n\), with \(c_1>0\)
sufficiently small. Choose an \(r\)-dimensional subspace \(S\)
of the contrasts so that both \(P_S\) and \(OP_SO^T\) have diagonal
entries at most \(C r/n\). Such a subspace can be sampled uniformly
and checked. For any one of the \(2(n-1)\) projected coordinate
vectors, its squared projection divided by its squared norm has
the law of \(\sum_{i\le r} g_i^2/\sum_{i\le h}g_i^2\) for independent
standard Gaussians. The Gaussian moment generating function bounds
the chance that the numerator exceeds \(2r\) or the denominator is
below \(h/2\) by \(2e^{-c_2r}\). A union bound suffices since
\(r/\log n\to\infty\).

On \(S\), conjugate the direct sum of \(r/2\) quarter-turns by a
uniform orthogonal transformation. Extend the resulting
skew-symmetric isometry \(J_S\) by zero on \(S^\perp\). For two
vectors \(a,b\) in \(S\), \(J_S b\) is uniform on the sphere of
radius \(\|b\|\) in \(S\cap b^\perp\) when \(b\ne0\), by rotational
invariance. The same normalized-Gaussian representation gives
\(|\langle a,J_S b\rangle|\le C\|a\|\|b\|\sqrt{\log n/r}\)
simultaneously for the \(a=P_SO^Te_i,\ b=P_Se_j\), with probability
at least \(1-n^{-2}\) if \(C\) is large enough. In particular we can
choose \(J_S\) with
\[
 \|\sqrt u\,O J_S\|_{\max}
       \le C\sqrt{u r\log n}/n\le\delta/2 .
\]
Here the maximum is over individual entries. The projection and
entry bounds can both be verified before the diffusion starts.

For a standard Brownian motion stopped on hitting \(\{-1,1\}\), let
\(K_t=\sqrt u\,B_{t\wedge\tau}J_S\) and \(x_t=\mu J+O(sI+K_t)\)
on the contrasts, with zero contrast action on constants. Every
entry stays inside the cube and all margins stay fixed. Skew symmetry
cancels the linear part of the Gram exactly. In the right contrasts
the squared singular operator is \(s^2I+u B_{t\wedge\tau}^2P_S\).
On the left replace \(P_S\) by \(OP_SO^T\). At the almost surely
finite exit, exactly \(r\) directions on each axis attain \(m\);
the other squared singular values are still \(m-u\).

For the continuation allow any skew \(K\) on contrasts satisfying
\(\|K\|_{\rm op}\le\sqrt u\) and \(0\le x_0+OK\le1\) entrywise.
At each stage freeze the action on the space where \(-K^2=uI\)
and keep all entries already at zero or one fixed. On the remaining
space of dimension \(q\), choose any nonzero skew direction \(V\)
that satisfies the homogeneous pin constraints. Normalize
\(\|V\|_F=1\). The feasible line through \(K\) contains an open
interval around zero on that line, since all remaining spectral
and entry constraints have slack. Stop a scalar Brownian motion
when it leaves this bounded interval. At least one new independent
pin or a new saturated plane is gained. There are at most
\((n-1)^2+h/2\) such stages. Each stage preserves both spectral
bounds and leaves all previously saturated planes intact.

At termination write \(R=h-q\) and let \(p\) count pinned entries.
The lack of a further direction implies \(p\ge\binom q2\), since
each pin gives at most one equation on a skew operator of dimension
\(\binom q2\). Every pin is at least \(\delta\) from its initial
value. Thus
\[
 \|K\|_F^2=\|OK\|_F^2\ge
 \max\{Ru,\ \delta^2\textstyle\binom{h-R}{2}\}\ge c_3 u^2 .
\]
For the last bound split at \(R=u\) and use \(u=o(n)\).
The energy decrease at this endpoint is
\(\sum_j \sigma_j(K)^2(2u-\sigma_j(K)^2)\ge u\|K\|_F^2\).
This proves the claimed decrease. The remaining total core deficit
is \(hu-\|K\|_F^2\). The [trace test](fractional_energy_gap.md#a-trace-test-for-a-diffusion-under-a-spectral-bound)
would give a Hadamard matrix by rounding if this fell to \(\sqrt n/20\).
The argument guarantees a decrease of order \(u^2\) in that deficit.

There is a reason to release the saturated directions in a subsequent
stage. In *any* matrix martingale under this Gram upper bound,
a vector already at squared length \(m\|v\|^2\) keeps its image:
the conditional expected squared change of that image is its future
expected squared length minus \(m\|v\|^2\), hence zero. Conditional
on \(S\), the Haar choice above assigns a continuous distribution to
the image of a fixed nonzero \(v\in S\), including after rejection
on the entry bound. Only finitely many binary cores are possible.
Thus this choice almost surely precludes an exactly binary endpoint
of a continued capped martingale, even at an order admitting a
Hadamard matrix. Rounding a fractional state uses a separate
criterion. A control that releases the prescribed images could also
use a drift or allow the upper spectral bound to increase temporarily.
