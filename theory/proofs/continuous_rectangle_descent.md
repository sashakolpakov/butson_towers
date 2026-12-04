# Strict descent from binary cores and across fractional faces

Let \(n=4m\ge8\), \(v=n-1\), \(k=2m-1\), and let \(x\) belong to
the polytope of \(v\)-square matrices in \([0,1]\) with all margins \(k\).
Set \(Q=I-J/v\), \(Y=x-(k/v)J\), \(S=YY^T\), and
\[
 D=S-mQ=xx^T-mI-(m-1)J,\quad E=\|D\|_F^2,\quad
 L=\sum_{ij}x_{ij}(1-x_{ij}).
\]
Thus \(D\mathbf1=0\), \(\operatorname{tr}D=-L\), and
\(\operatorname{tr}(SD)=E-mL\). The gradient of \(E\) on the margin
affine space is \(4DY\). All norms and derivatives use the binary core
coordinates.

## A fractional step on one alternating rectangle

Choose a pair of unequal rows \(i,j\). Write \(u=e_i-e_j\), let \(a_p>0\)
be the positive differences \(x_{ip}-x_{jp}\), and let \(b_q>0\) be
the magnitudes of the negative differences. Both lists sum to the same
number \(s\). To the rectangle on \(i,j,p,q\) assign
\[
 Z=u(e_q-e_p)^T,\qquad h=\min(a_p,b_q),\qquad
 \omega=(m-D_{ij})\frac{a_p b_q}{s h}.
\]
The segment \(x+t hZ\), \(0\le t\le1\), preserves the margins and stays
in the cube. For example, both \(x_{ip}\) and \(1-x_{jp}\) are at least
\(a_p\). Also \(m-D_{ij}=k-x_i x_j^T\ge0\). If the rows differ, this
quantity is positive: equality would require row \(j\) to be one on
the support of row \(i\), and their equal sums would make the rows
identical binary words. Discard equal row pairs. Normalize the weights
over the remaining rectangles by their sum \(M_x\); it is positive
unless all rows equal the center row. At a binary core \(G\), \(h=1\),
\(s=m-D_{ij}\), and every legal rectangle has weight one.

The conditional mean increment has a closed form:
\[
 M_x\,\mathbb E[hZ\mid x]=-(mvQ+D)Y .
 \tag{1}
\]
Indeed \(a_pb_q/s\) transports the positive differences to the negative
ones with the prescribed totals. For each row pair the weighted
direction sum is consequently \(-(m-D_{ij})uu^Tx\); the same formula
is zero for an equal pair. The weighted Laplacian
\(\sum_{i<j}(m-D_{ij})uu^T\) is \(mvQ+D\), as is seen off the diagonal
and then from its zero row sums.

Put \(B(x)=mv(E-mL)+\|DY\|_F^2\). The expected first derivative for
one proposal is \(-4B(x)/M_x\) by (1). For all \(0\le t\le1\),
\[
 \mathbb E[E(x+t hZ)\mid x]-E(x)
 \ \le\ -4t B(x)/M_x+(24m+24)t^2 .                              \tag{2}
\]
For the bound, write \(z=e_q-e_p\), \(w=xz\), and first use unit
amplitude. The change in row Gram is
\(t(wu^T+uw^T)+2t^2uu^T\). The quadratic energy coefficient is
\(4\|w\|^2+2(u^Tw)^2+4u^TDu\). Here \(\|w\|^2\le v\),
\(|u^Tw|\le2\), and \(u^TDu=\|x_i-x_j\|^2-2m\le 2k-2m\).
The cubic coefficient \(16u^Tw\) is nonpositive by orientation, and
the quartic coefficient is 16. Replacing \(t\) by \(th\le t\) gives (2).
Whenever \(B(x)>0\), taking
\(t=\min(1,\,2B(x)/(M_x(24m+24)))\) strictly decreases the conditional
mean. At binary \(G\), \(L=0\), so this holds for every \(E(G)>0\) under
the uniform legal proposal. A full integer switch can increase energy.
[Exact drift for full integer switches](signed_birkhoff_walk.md)

There is also a deterministic single-rectangle certificate at a binary
core. For \(D\ne0\), its zero diagonal and zero row sums give
\(a=\max_{i\ne j}(-D_{ij})\ge1\). Pick a pair attaining this value.
The direction swapping the entire two rows is \(-uu^TG\). Its derivative
is \(-4u^T(mD+D^2)u\le-8ma\). Pair the \(m+a\) disagreements of one
orientation bijectively with those of the other. Their legal rectangle
directions sum to this swap, so one has derivative at most
\(-8ma/(m+a)\le-4a\). Along a binary rectangle the cubic and quartic
terms sum to \(-32t^3+16t^4\le0\). The quadratic coefficient is at most
\(24m+8\). A step \(t=a/(12m+4)\) on that rectangle decreases the energy
by at least \(a^2/(6m+2)\).

## Continuous paths and the first boundary faces

The random proposal in (1) chooses one feasible segment given the
current state. Its unnormalized mean also defines the deterministic
ordinary differential equation
\[
 \dot Y=-(mvQ+D)Y=-\bigl(m(v-1)Q+YY^T\bigr)Y .
\]
This polynomial vector field preserves the polytope. Indeed
\(mvQ+D\) is a graph Laplacian with weights in \([0,k]\). For
\(0\le\tau\le 1/(vk)\), an Euler step left multiplies \(x\) by the
doubly stochastic matrix \(I-\tau(mvQ+D)\). Thus the Euler polygonal
paths stay in the polytope, as does their ordinary differential
equation limit by local Lipschitz continuity.
Along this flow \(\dot E=-4B(x)\) exactly. Its singular values all
contract, so following this flow indefinitely takes the state to the
center. The useful descent region is precisely \(B(x)>0\).

A different path gives continuation from a binary core. Let \(h_0=v-1\).
Because \(\operatorname{tr}S=mh_0\) at a binary core \(G\), its segment
toward the center, \(x(s)=(k/v)J+\sqrt{1-s}(G-(k/v)J)\), has energy
\[
 (1-s)^2 E(G)+s^2h_0m^2 .
\]
For \(E(G)>0\) the minimizing \(s=E(G)/(E(G)+h_0m^2)\) produces a
strictly interior point with smaller energy. In the relative interior,
use the ordinary negative gradient \(\dot Y=-4DY\). On \(\mathbf1^\perp\)
its singular vectors stay fixed, and each initially positive singular
value obeys
\[
 s_j(t)^2=\frac{m}{1+(m/s_j(0)^2-1)e^{-8mt}} .
\]
If there are zero singular values, first add a sufficiently small
multiple \(\epsilon\) of an isometry from the right kernel onto the
left kernel on \(\mathbf1^\perp\). This stays in the interior and
changes the energy by \(({-2m\epsilon^2+\epsilon^4})\) per zero.
From full rank, the gradient flow either meets a boundary face in
finite time or converges inside the closed polytope to its scaled polar
factor plus \((k/v)J\). In the latter case \(D=0\); then \(L=0\)
forces all entries to be binary and the normalized border is Hadamard.

**Descent on a face.** At a fractional \(x\), assume \(Y\) has full
rank on \(\mathbf1^\perp\) and fewer than \(h_0/2\) entries are pinned
at zero or one. There is a strict energy decrease along the current
face. Consequently a positive local minimum of energy below \(m^2\)
has at least \(\lceil h_0/2\rceil\) pinned entries: energy below \(m^2\)
already precludes a zero singular value. Binary vertices of positive
energy were excluded above.

To prove the face statement, let \(p\) be the number of pinned entries.
The two-sided tangent space consists of zero-margin matrices vanishing
on these entries. Unless the gradient is perpendicular to this space,
its negative projection gives a strict decrease. In the perpendicular
case, \(DY\) is a linear combination of \(p\) matrices
\(Qe_i e_j^TQ\), one per pinned cell. Its rank is at most \(p\).
Full rank of \(Y\) implies that at least \(h_0-p\) singular values
of \(Y\) equal \(\sqrt m\). Since \(x\) is fractional,
\(\operatorname{tr}S=mh_0-L<mh_0\); take another singular value
\(0<s_i<\sqrt m\).

Write \(u_j,v_j\) for left and right singular vectors. For every
\(j\) with \(s_j=\sqrt m\) take \(Z_j=u_i v_j^T-u_j v_i^T\).
The Hessian of \(E\) has quadratic form
\[
 2\|YZ^T+ZY^T\|_F^2+4\langle D,ZZ^T\rangle .
\]
In singular coordinates it separates on the two-coordinate spaces
spanned by \(u_i v_j^T,u_j v_i^T\). Each displayed \(Z_j\) has
curvature divided by its squared norm equal to
\(4(s_i^2+s_j^2-s_i s_j-m)=4s_i(s_i-\sqrt m)<0\).
Thus their span is negative definite. Its dimension is at least
\(h_0-p>p\), so it contains a nonzero vector vanishing at all
\(p\) pinned cells. Both sufficiently small steps along this vector
stay on the face; the vanishing first derivative and negative second
derivative give strict decrease. In particular a full-rank first
boundary contact with a single pinned cell permits continuation.
Faces with many pinned entries still prevent a general descent theorem.

With a single pinned entry the conclusion of feasible strict descent
also holds for singular \(Y\). If the gradient has a nonzero projection
onto the face tangent, take that descent as before. Otherwise \(DY\) is
a scalar multiple of \(Qe_r e_c^TQ\), where \((r,c)\) is the only pin.
If that scalar is nonzero, \(Qe_r\) lies in the image of \(Y\) and
\(Qe_c\) lies in the image of \(Y^T\), by the singular decomposition of
\(DY\). Choose unit zero-sum left and right null vectors \(u,v\). Then
\(u_r=v_c=0\), so \(uv^T\) vanishes at the pin. If the scalar is zero,
take whichever sign of \(uv^T\) is inward at the pin; the other cells
are free. In both cases the energy change along that sign is exactly
\(-2mt^2+t^4<0\) for sufficiently small \(t>0\). The segments used here
may leave the face into the interior when its gradient vanishes.

## An Itô diffusion with decreasing energy on every finite interval

At every prescribed \(n=4m\ge8\), start at any imperfect binary regular
core. There is a diffusion on the fixed-margin polytope \(P\) for which,
almost surely, \(E(x_t)\) is strictly decreasing for every finite time.
For every \(t>0\) all entries are interior and the instantaneous noise
covariance has rank \(d-1\), where \(d=(v-1)^2\) is the dimension of
\(P\). Every accumulation point as \(t\to\infty\) is a constrained
first-order stationary point. The energy at such a point may be positive.

Use the Euclidean projection \(\Pi_P\), let \(\mu=k/v\), and set
\[
 g=4DY,\qquad z=\Pi_P(x-g),\qquad
 \alpha=\frac{[\langle g,Y\rangle]_+}{1+\|Y\|_F^2},\qquad
 b=z-x-\alpha Y,\qquad \mathcal D=-\langle g,b\rangle .
\]
The projection inequality gives
\[
 \mathcal D\ge \|z-x\|_F^2+
 \frac{[\langle g,Y\rangle]_+^2}{1+\|Y\|_F^2}.
\]
In particular \(\mathcal D=0\) holds exactly when
\(\langle g,y-x\rangle\ge0\) for all \(y\in P\). Indeed, this condition
is equivalent to \(z=x\), and the feasible point \(y=\mu J\) then
gives \(\alpha=0\).

Index a basis of the zero-margin space by the \(d\) rectangles
\(Z_i=(e_a-e_v)(e_c-e_v)^T\), \(a,c<v\). Multiply \(Z_i\) by
\(\prod_{(r,s)\in\operatorname{supp}Z_i}x_{rs}(1-x_{rs})\) to obtain
\(U_i\). Write \(\gamma_i=\langle g,U_i\rangle\), \(s=\sum_i\gamma_i^2\),
\(W=\sum_i\gamma_i U_i\), and \(F_i=sU_i-\gamma_i W\). With independent
standard scalar Brownian drivers \(B_i\), take the Itô equation
\[
 dx=\left(b+\tfrac12\sum_i (DF_i)F_i\right)dt+\sum_i F_i\,dB_i .
 \tag{3}
\]
Here \(DF_i\) is the derivative of the vector field. Each \(F_i\) is
tangent to the energy level because \(\langle g,F_i\rangle=0\).
Differentiating this identity in direction \(F_i\) cancels the Hessian
term in Itô's formula, leaving the pathwise identity
\[
 E(x_t)=E(x_0)-\int_0^t\mathcal D(x_s)\,ds .                       \tag{4}
\]
In particular, the first time with \(\mathcal D\le\eta\) is at most
\(E(x_0)/\eta\) for each \(\eta>0\).

All the fields and the Itô correction have zero margins. The projection
is Lipschitz and the remaining coefficients are locally Lipschitz, so
a unique strong solution exists up to explosion. To check its entry
bounds, fix a cell and write \(\xi\) for its value. That component of
every \(F_i\) contains the factor \(\xi(1-\xi)\). The same is true of
\((DF_i)F_i\): differentiation in the cell itself can remove the factor,
but the multiplier in that direction contains it. The scalar equation
for \(\xi\) thus has nonnegative forcing \(z_{rs}+\alpha\mu\) in its
drift, with all remaining drift and Brownian terms proportional to
\(\xi\). For \(1-\xi\) the forcing is \(1-z_{rs}+\alpha(1-\mu)\).
The scalar integrating factor is a strictly positive stochastic
exponential. Variation of constants, first on bounded neighborhoods,
keeps both quantities nonnegative and proves global existence by
compactness. At the starting vertex \(\langle g,Y\rangle=4E(x_0)>0\).
Hence both forcings are positive on some initial interval on each path.
Every cell and its complement are strictly positive at every later
finite time.

It remains to check the nonzero noise and strictness assertions.
On \(P\), \(\|b\|_F\le2\|g\|_F\) by nonexpansiveness of projection,
and \(F_i=O(\|g\|_F^2)\), \(DF_i=O(\|g\|_F)\) for fixed \(n\).
The drift and noise coefficients of \(g(x_t)\) are consequently
\(O(\|g\|_F)\) and \(O(\|g\|_F^2)\), respectively, by Itô's formula
and bounded derivatives of \(g\). Until \(g=0\), applying the formula
again to \(\log\|g\|_F^2\) gives bounded drift and bounded quadratic
variation rate. It cannot tend to minus infinity at a finite time.
Since \(g(x_0)\ne0\), the gradient stays nonzero. At interior points
the \(U_i\) form a basis. In that basis the noise coefficient matrix
is \(sI-\gamma\gamma^T\), of rank \(d-1\) when \(g\ne0\). An interior
point with \(g\ne0\) has \(\mathcal D>0\), proving strict descent in (4).

Finally \(\mathcal D(x_t)\to0\) almost surely. For any \(\eta>0\),
uniform continuity and bounded coefficients on \(P\) give a fixed
\(\delta\in(0,1)\) such that after any stopping time with
\(\mathcal D\ge\eta\), the conditional chance of staying above
\(\eta/2\) for the next \(\delta\) units is at least one half.
Indeed the drift displacement is \(O(\delta)\) and the conditional
mean squared maximum of the martingale displacement is \(O(\delta)\)
by Doob's inequality. Count visits with waiting times of at least
one between them. Their expected number is at most
\(4E(x_0)/(\eta\delta)\) by summing their disjoint expected
contributions to (4). Applying this to a sequence \(\eta\downarrow0\)
proves the assertion about accumulation points.

There is also a bound for reaching a lower energy while away from the
boundary. Suppose \(0<E\le E_*<m^2\) and every entry belongs to
\([\rho,1-\rho]\). Then \(\|g\|_F^2\ge16(m-\sqrt{E_*})E\) and
\(\|g\|_F\le K=4\sqrt{E_*}\sqrt{m+\sqrt{E_*}}\), by the singular
values of \(Y\). With \(\lambda=\min(1,\rho/K)\), the point
\(x-\lambda g\) is feasible. Comparing it with \(z\) in the projection
problem yields \(\mathcal D\ge(\lambda/2)\|g\|_F^2\).
Until that interior region is left, (4) therefore gives exponential
decay at rate at least \(8\lambda(m-\sqrt{E_*})\). More generally, once
\(E(x_{t_0})\le E_*<m^2\), put \(\rho_t=\min_{ij}\min(x_{ij}(t),
1-x_{ij}(t))\). Integration along each path gives
\[
 E(x_t)\le E(x_{t_0})\exp\!\left[-8(m-\sqrt{E_*})
       \int_{t_0}^t \min(1,\rho_s/K)\,ds\right].
\]
For \(0<u<E(x_{t_0})\), a finite accumulated value of at least
\(\log(E(x_{t_0})/u)/[8(m-\sqrt{E_*})]\) in this integral certifies
that \(E(x_t)\le u\). Whether this budget or the corresponding energy
level is reached at every order remains open.

## Exponential capture after rounding

At the first time \(t_1\) when \(E(x_{t_1})\le\sqrt n/160\), round
each entry to its nearest bit. The resulting core \(G\) gives a
Hadamard matrix after bordering, and for every \(t\ge t_1\),
\[
        E(x_t)\le E(x_{t_1})e^{-(t-t_1)/4},\qquad
        \|x_t-G\|_F^2\le2E(x_t).                                    \tag{5}
\]
This is conditional on reaching the cutoff. The
[energy-only rounding theorem](fractional_energy_gap.md) gives a
Hadamard core for every nearest rounding at that energy. A tie would
give two valid cores differing at a single cell, contradicting their
equal row sums. By (4) the energy remains below the cutoff, so continuity
keeps the rounding fixed.

To prove the rate, let \(W=x-G\), \(A=G-\mu J\) and \(B=WW^T\).
Denote the row and column sums of \(|W|\) by \(l_i,c_j\), respectively.
Since \(G\) is a nearest rounding, \(l_i\le2b_i\) with
\(b_i=-D_{ii}=\sum_j x_{ij}(1-x_{ij})\). The row and column Gram
defects have equal squared Frobenius norms by their singular values.
Thus \(\sum_i l_i^2,\sum_j c_j^2\le4E\). The rows of \(W\) sum to
zero, so in each row the positive and negative parts each have sum
\(l_i/2\). In particular \(\|W\|_F^2\le\sum_i l_i^2/2\le2E\).

The Hadamard identity \(A^T A=AA^T=mQ\) and both zero margins of
\(W\) give
\[
              DA=mW+AW^TA+BA .
\]
Write \(b=\max_{ij}|W_{ij}|\). Each entry of \(DA\) has modulus at
most \(\sqrt{mE}\). In \(AW^TA\) and \(BA\) we may replace \(A\)
by \(G-J/2\), whose entries have modulus \(1/2\). These terms are
therefore bounded entrywise by \(\sum_i l_i/4\le\sqrt{vE}/2\) and
\((\max_i l_i)(\max_j c_j)/2\le2E\), respectively. Dividing by
\(m=n/4\) gives
\[
          b\le4\sqrt{E/n}+8E/n\le5\sqrt{E/n}
          \quad\text{whenever } E/n\le1/64 .                      \tag{6}
\]
Put \(M=|W|\), with absolute value taken entrywise. Each entry of
\(MM^T\) is bounded by \(b\max_i l_i\le2b\sqrt E\), and the sum of
its entries is \(\sum_j c_j^2\le4E\). Since \(MM^T\) dominates
\(|B|\) entrywise,
\[
       \|B\|_F^2\le8bE^{3/2}\le40E^2/\sqrt n\le E/4
                       \qquad (E\le\sqrt n/160).
\]

Expanding the Gram at \(G\) gives the radial derivative
\[
          \langle g,W\rangle=2E+2\langle D,B\rangle\ge E .
\]
In the projection problem for \(z\), compare it to the feasible
midpoint \(x-W/2\). The term \(\alpha\langle g,Y\rangle\) in
\(\mathcal D\) is nonnegative, so
\[
          \mathcal D\ge \tfrac12\langle g,W\rangle
                       -\tfrac18\|W\|_F^2\ge E/4 .
\]
Equation (4) gives (5).

The same rate holds when an independent test already certifies that
the nearest rounding at \(t_1\) is a Hadamard core and
\(E(x_{t_1})\le n^{2/3}/256\). For example one can use the
[margin and pair stopping test](fractional_diffusion_stopping.md).
To verify this extension, \(MM^TM\le b\,l c^T\) entrywise, where
\(l,c\) are the vectors defined above. Taking operator norms gives
\(\|M\|_{\rm op}^3\le b\|l\|_2\|c\|_2\le4bE\), by nonnegativity.
Also \((MM^T)_{ij}\le b l_i\), and hence
\[
 \|B\|_F^2\le\|MM^T\|_F^2\le b\,l^T M c
        \le 4bE\,\|M\|_{\rm op}\le(4bE)^{4/3}.
\]
In this range (6) gives
\(\|B\|_F/\sqrt E\le20^{2/3}\sqrt E/n^{1/3}\le20^{2/3}/16<1/2\)
when \(E>0\). Moreover \(b\le5\sqrt{E/n}<1/2\). If any cell reached
a first rounding tie, \(G\) would still be a nearest rounding there,
so the same strict bound would exclude it. The preceding projection
argument therefore applies at all subsequent times.

There is also an elementary test useful at smaller orders. If
\(E\le u<1/4\), then each row and column rounding distance is at most
\(2\sqrt u<1\), so every rounding has the exact integer margins and a
tie is impossible. Against a vector in \([0,1]^v\), a zero-sum error
changes a dot product by at most half its \(\ell^1\) norm. For distinct
rows \(i,j\) of the rounded matrix, the intersection differs from
\(m-1\) by at most
\[
          |D_{ij}|+b_i+b_j\le\sqrt{5E/2}<1 ,
\]
using \(2D_{ij}^2+b_i^2+b_j^2\le E\). Thus the rounding gives a
Hadamard core. Here \(\|B\|_F\le\|W\|_F^2\le2E\). Comparing the
projection with \(x-(1-2\sqrt u)W\) in the same way yields
\(\mathcal D\ge(1-2\sqrt u)^2 E\).

The finite accumulated-slack criterion above can be used up to the
first crossing of a positive target. In fact the total future least
slack is always finite once \(E(x_{t_0})\le E_*<m^2\). If the path
never reaches \(\sqrt n/160\), the energy inequality preceding (5)
bounds the total slack integral because the energy stays bounded away
from zero. If it reaches that cutoff, \(\rho_t\le\|x_t-G\|_F\) is
integrable thereafter by (5). Since \(0\le\rho_t\le1/2\) and \(K>0\)
is fixed, finiteness of the clock and of
\(\int_{t_0}^{\infty}\rho_t\,dt\) are equivalent.
