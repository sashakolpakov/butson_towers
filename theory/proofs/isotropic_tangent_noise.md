# A diffusion with prescribed decrease of the common line deficit

Let \(n=4m,\ v=n-1,\ h=n-2,\ Q=I-J/v\) and \(\mu=(2m-1)/v\).
Start with a core \(x_0=\mu J+s_0O_0\) in the unit cube, where
\(O_0O_0^T=O_0^TO_0=Q\). Take \(s_0=(1-o(1))\sqrt m\) along the orders
considered. Strictly interior cores of this kind are available at every
sufficiently large multiple of four.
[Starting construction](approximate_packet_energy.md#a-fixed-margin-fractional-starting-point-with-equal-singular-values)

**Theorem.** Take \(a=1/250\). There is a continuous controlled
Itô martingale \(x_t\) in the fixed-margin cube with the following
property. Until the first time \(\tau\) with either \(a n\) boundary
entries on one line or \(a n^{3/2}\) boundary entries in total, its
centered matrix \(Y_t=x_t-\mu J\) satisfies
\[
             Y_tY_t^T=Y_t^TY_t=(s_0^2+t)Q .
\]
This holds at \(\tau\) as well. A boundary entry equals zero or one.
The common deficit of every row and column at time \(t\le\tau\) is
\[
 b(t)=\sum_j x_{ij}(t)(1-x_{ij}(t))=\frac{h}{v}(m-s_0^2-t).
\]
In the original normalization the Gram energy consequently satisfies
\[
 E(t)=\|x_tx_t^T-mI-(m-1)J\|_F^2
     = h(m-s_0^2-t)^2=\frac{v^2}{h}\,b(t)^2,
\]
since the core Gram defect equals \((s_0^2+t-m)Q\).
Therefore, by time \(\max(0,m-s_0^2-11v/(20h))\), either nearest-bit
rounding recovers a Hadamard matrix or one of the contact counts is
reached, almost surely. The latter event can intervene in the estimate
while the deficit is positive. In fact, on the explicit start from a
positive crop, the chance of successful rounding anywhere before this
stop is at most \(\exp(-c n^{3/2})\). The proof uses the covariance of
this martingale. The drifted continuations below have a different law.
[Rounding at the stated cutoff](half_grid_row_intersections.md) ·
[Probability bound for a positive crop](crop_diffusion_rounding_probability.md)

## Prescribing the covariance of the tangent noise

Let \(\mathcal S\) be the skew operators on the \(h\)-dimensional
contrast space, with the Frobenius metric. A subspace
\(\mathcal L\subset\mathcal S\) specifies the allowed rotations.
Denote its orthogonal projection by \(P\), and put \(R=I_{\mathcal S}-P\).
In an orthonormal skew basis \(K_i\), define on symmetric operators
\(C\) on \(\mathcal S\) the symmetric \(h\)-square
\[
 A(C)=\sum_{ij} C_{ij} K_i K_j^T .
\]
This definition is independent of the basis. For a centered skew draw
of covariance \(C\), it equals the mean \(KK^T\). Write \(M=A(R)\)
and \(h_0=(h-1)/2\). Then \(A(I_{\mathcal S})=h_0 I_h\). We claim
for \(h\ge8\) that
\[
 \|M\|_{\rm op}\le h/50
 \quad\Longrightarrow\quad
 \exists C\succeq0,\quad C=PCP,\quad A(C)=I_h.                  \tag{1}
\]

The Frobenius adjoint of \(A\) sends a symmetric \(Z\) to the operator
\(K\mapsto(ZK+KZ)/2\), of norm at most \(\|Z\|_{\rm op}\). Diagonalize
\(Z\) and take the normalized coordinate-plane rotations as the skew
basis. One gets
\[
 F_0(Z)=AA^*(Z)=\tfrac14((h-2)Z+\operatorname{tr}(Z)I_h).
\]
Thus \(F_0^{-1}(W)=4(W-\operatorname{tr}(W)I_h/(2h-2))/(h-2)\)
has norm at most \(7/(h-2)\) for the operator norm on symmetric
matrices. Put \(B=A^*(Z)\) and \(F_P(Z)=A(PBP)\).
Extend \(A\) by its basis formula to all operators on \(\mathcal S\).
For an orthonormal basis \(K_r\) of the range of \(R\), write
\(\Phi(Z)=\sum_r K_r Z K_r^T\), so \(\Phi(I_h)=M\). Then
\(A(RB)=(MZ+\Phi(Z))/2\), by inserting \(BK_r=(ZK_r+K_rZ)/2\),
and \(A(BR)=A(RB)^T\). The map \(\Phi\) is positive, giving
\(\|\Phi(Z)\|_{\rm op}\le\|M\|_{\rm op}\|Z\|_{\rm op}\).
Similarly \(-\|Z\|_{\rm op}R\preceq RBR\preceq\|Z\|_{\rm op}R\),
and \(A\) takes positive operators to positive matrices. Subtracting
\(PBP=B-RB-BR+RBR\) therefore gives
\[
 \|F_0-F_P\|_{{\rm op}\to{\rm op}}\le3\|M\|_{\rm op}.
\]
Under (1), the Neumann series for \(F_P^{-1}\) converges. The solution
\(Z=F_P^{-1}(M)\) has norm at most
\(7\|M\|_{\rm op}/(h-2-21\|M\|_{\rm op})<1/2\). Now
\[
                   C=h_0^{-1}P(I_{\mathcal S}+A^*(Z))P
\]
is positive on \(\mathcal L\), and \(A(C)=I_h\), proving (1).
In particular \(\operatorname{tr}C=h\). To realize \(C\), choose one
of its unit eigenvectors with probability equal to its eigenvalue
divided by \(h\), give it a random sign, and scale it by \(\sqrt h\).

For orientation \(O\) and marked cells \(D\), impose \((OK)_{ij}=0\)
on \(D\). Write \(p=|D|\), let \(\Delta\) be the largest number on
one line, and put \(w=\max|O_{ij}|\). The contact normal estimate
gives \(\|M\|_{\rm op}\le4\Delta+8p^2w^4\) when \(\Delta\le v/8\).
Thus \(a=1/250\) suffices for (1) at all large \(n\) whenever
\(w\le2/\sqrt n,\ \Delta<a n,\ p<a n^{3/2}\).
Indeed \(4a+128a^2=0.018048<1/50\).
[Contact normal estimate](isotropic_contact_covariance.md)

## Keeping the entries in the cube

Fix \(n\) and \(T>m-s_0^2\). At each live point on a time mesh, let
\(O\) be the orthogonal polar factor of \(Y\) on contrasts, extending
it orthogonally on a zero singular subspace if needed. Extend all
contrast operators by zero on constants. Mark every entry of \(x\)
at distance at most \(\sqrt{h\,dt}\) from zero or one. Stop if
the marked set meets either count in the theorem or if
\(\max|O_{ij}|>2/\sqrt n\). Otherwise draw \(K\) from (1) for these
marked cells and use the increment
\[
                         \Delta Y=\sqrt{dt}\,O K .
\]
The finite-dimensional projections, inverses and spectral choices admit
Borel implementations by resolving basis choices against a fixed
ordered basis. Both margins are preserved. Marked entries are unchanged,
and the coordinate increments have modulus at most \(\sqrt{h\,dt}\).
Thus every point of the mesh is feasible. After stopping, hold it fixed.

Write \(u_j\) for the elapsed live time at mesh point \(j\), and put
\(H_j=Y_jY_j^T-(s_0^2+u_j)Q\). This is a matrix martingale, since
the draw is centered and \(\mathbb E[KK^T\mid\mathcal F_j]=I_h\)
before the stop. To control the linear term in its increment, write
\(Y_j=D_j O\), where \(D_j=(Y_jY_j^T)^{1/2}\) on contrasts. The term
is \(\sqrt{dt}\,[OKO^T,D_j]\). Subtracting
\(\sqrt{s_0^2+u_j}I_h\) from \(D_j\) costs at most \(\|H_j\|_F/s_0\),
by diagonalization. The centered quadratic term has norm at most
\(C_n dt\). Hence the conditional squared Frobenius increment is at
most \(C_n dt\,\|H_j\|_F^2/s_0^2+C_n dt^2\). Summing orthogonal
martingale increments, discrete Gronwall and the martingale maximal
inequality give
\[
            \mathbb E\max_{j\,dt\le T}\|H_j\|_F^2=O_{n,s_0,T}(dt).
\]
The same Frobenius estimate holds on the column axis by singular values.
It follows uniformly over these mesh times, at fixed \(n\), that
\(\|Y_j-\sqrt{s_0^2+u_j}\,O\|_F=o_{\mathbb P}(1)\). The cube gives
\(\max|O_{ij}|\le(1-\mu)/s_0+o_{\mathbb P}(1)\). The deterministic
term is strictly below \(2/\sqrt n\) for sufficiently large \(n\),
so the auxiliary stop has vanishing probability as the mesh shrinks.

Keep the stopped clock and the predictable quadratic covariation of
the vector of entries along with the mesh martingale. The bracket
interpolants are uniformly Lipschitz at fixed \(n\), since
\(\|\Delta Y\|_F^2\le h\,dt\). Martingale fourth-moment bounds give
\(\mathbb E\|Y_j-Y_i\|_F^4\le C_n((j-i)dt)^2\). Linear interpolation
gives tightness with continuous limits. The martingale identities for
entries and products of entries minus their brackets pass to the
joint limit by boundedness on \([0,T]\), testing against the joint
history up to the earlier time. The limit is a continuous martingale
with absolutely continuous bracket, hence has an Itô representation
on a possibly enlarged Brownian probability space.

The limiting clock is \(t\wedge\sigma\) for some \(0\le\sigma\le T\).
The Gram identity holds for all \(t\) with this clock by the uniform
estimate. Feasibility gives \(s^2\le m\) from the line deficits, so
\(\sigma\le m-s_0^2<T\). At that stop the limiting matrix meets one
of the two contact counts. Indeed the counts hold within a shrinking
boundary neighborhood at every mesh count stop, there are finitely
many masks for fixed \(n\), and evaluation at the stopping times
passes to the limit by continuity. Stop instead at the first actual
occurrence of the counts. This is a hitting time of a closed set and
is at most \(\sigma\). The identity persists up to this first hit.
A bounded martingale coordinate that hits zero or one stays there.
Until stopping, the trace of the vector bracket increases at rate
\(h\), by the martingale decomposition of
\(\|Y_t\|_F^2=h(s_0^2+t)\). The rounding assertion follows from the
line deficit formula and continuity. At the rounding time every
off-diagonal core Gram error equals \(b(t)/h\) on both axes, below
\(10^{-3}\) for sufficiently large \(n\), as the rounding theorem
requires.

## Continuation at a dense set of contacts

The proof also gives a diffusion whose stopping rule considers the
positions and signs of the contacts. Write \(\kappa=1/50\). For
each nonempty set \(D\) of marked cells take the Gram matrix \(G_D\)
of its skew normals, and put \(\theta=8\Delta/(\kappa h)\). Continue
whenever fewer than \(\lceil\kappa h\rceil\) eigenvalues of \(G_D\)
lie in \([0,\theta]\), irrespective of the number of contacts. Indeed
the bound (2a) for the removed covariance is then at most
\(2\Delta/\theta+\kappa h/2=3\kappa h/4\). With no marked cells
the full covariance is available. One may also continue whenever the
original sparse-count criterion holds.
[Gram matrix and spectral bound](isotropic_contact_covariance.md)

Use the same mesh and stop only when both tests fail. A nonempty mask
that stops the mesh has at least \(\lceil\kappa h\rceil\) eigenvalues
at or below its prescribed threshold. This inequality is closed for a
fixed mask, since its eigenvalues vary continuously with \(O\). There
are only finitely many masks at a fixed order. At the limiting stop
all cells of the limiting mask are contacts. Adding any other contacts
only increases \(\Delta\), and interlacing of principal submatrices
preserves the required count below the enlarged threshold. Thus the
stopping alternative for this control imposes **both** the contact
count in the theorem and this spectral condition. It allows progress
through dense contact sets whose normals remain sufficiently
independent. This additional rule uses the same covariance bound as
the original control before either stops.

There is a further local test for a diffusion allowed a drift. Suppose
the current contact normals are linearly independent, and fewer than
\(h(h-1)/2\) cells are pinned. Near \((s,O)\), write the pin equations as
\(\mu+s'O'_{ij}=x_{ij}\). Their derivative in the angular directions
is \(K\mapsto(s(OK)_{ij})_{(i,j)\in D}\), which has full row rank by
hypothesis. The implicit function theorem therefore gives smooth local
coordinates consisting of \(s'\) and the remaining angular variables
on this fixed-pin manifold. Set \(s'=\sqrt{s^2+t}\), run Brownian
motion in the free coordinates, and stop before leaving the chart or
meeting a new contact. Shrinking the chart keeps all unpinned entries
inside the cube. Itô's formula gives a diffusion with nonzero noise,
the same radial clock, and a generally nonzero drift. It runs for
strictly positive time almost surely. This construction also works
at a dense mask with arbitrarily small positive eigenvalues of its
contact Gram. It gives a local continuation and does not bound the
sum of the resulting time intervals.

A drift can also *reopen* the entire contact set. Give an upper
contact sign \(+1\) and a lower contact sign \(-1\), denoted by
\(\epsilon_{ij}\). Test the finite linear system
\[
       \epsilon_{ij}(OK)_{ij}<0\quad ((i,j)\in D),\qquad K^T=-K.
\]
If it has a solution, multiply \(K\) by a large enough positive
constant that along \(x(t)=\mu J+\sqrt{s^2+t}\,O\exp(tK)\) every
contact initially moves strictly inward. All other entries have
positive slack. At any sufficiently small positive time the frame
is strictly interior with larger squared scale. The martingale
construction can restart there. This gives a controlled diffusion
with a deterministic drift interval even on some faces with
dependent contact normals. Linear separation proves the alternative
to the strict system: there are nonnegative weights of sum one with
\(\sum_{ij\in D}\lambda_{ij}\epsilon_{ij}(OK)_{ij}=0\) for all
skew \(K\). Consequently the mere number of contacts is insufficient
to show the drifted process is trapped. Controlling the accumulation
of such restarts, or excluding a blocking contact configuration at
positive deficit, remains open.
[First-order test at a scale maximum](exact_isotropic_radial_escape.md)

## A positive time interval before the contact stop

For the diffusion constructed above, let \(\delta>0\) be the least
distance of an initial cell from either endpoint of \([0,1]\). Put
\(k=\lceil an\rceil\), with the same \(a\) as in the contact alternative,
and define
\[
      t_*=\frac{(h-1)\delta^2}{24\log(2\mathrm e\,v^2/k)} .
\]
Then
\[
 \Pr(\tau\le t_*)\le (2\mathrm e\,v^2/k)^{-3k}
                      =\exp[-\Omega(n\log n)].                     \tag{3}
\]
Thus, except with the probability in (3), the squared scale increases
by \(t_*\) and every line deficit decreases by \(h t_*/v\).

The covariance actually used in the mesh satisfies
\(C\preceq 3I_{\mathcal S}/(h-1)\): this follows from the displayed
formula for \(C\), \(h_0=(h-1)/2\), and \(\|A^*(Z)\|_{\rm op}<1/2\).
Left multiplication by \(O\) preserves Frobenius norms on contrasts.
Consequently the predictable bracket of the vector of all entries,
in any deterministic unit Frobenius direction \(V\), increases on a
mesh interval by at most \(3\,dt/(h-1)\). This bound passes to the
joint continuous limit above: the increment inequality for the
bracket interpolants is closed under uniform convergence. Stopping
at the first actual contact count can only reduce the bracket.
The scalar exponential martingale inequality therefore gives
\[
 \Pr\!\left(\langle V,x_{t\wedge\tau}-x_0\rangle_F\ge u\right)
          \le \exp[-(h-1)u^2/(6t)] .
\]
At the contact stop at least \(k\) cells are on the boundary. Each
has moved by at least \(\delta\). On \(\{\tau\le t\}\), some choice of
\(k\) cells and signs gives a unit \(V\), equal to those signs divided
by \(\sqrt k\) on the chosen cells, with displacement at least
\(\sqrt k\,\delta\). The union bound over at most
\(2^k\binom{v^2}{k}\le(2\mathrm e\,v^2/k)^k\) directions gives (3).

For the [explicit interior start](approximate_packet_energy.md#a-fixed-margin-fractional-starting-point-with-equal-singular-values),
write \(r=s_0/\sqrt m=\mu/(\mu+2e+1/n)\), where the preliminary
core is contained in \([-e,1+e]\). Contracting it towards \(\mu J\)
gives the lower bound \(\delta\ge(1-r)\mu-re=r(e+1/n)\) on the
lower slack; the upper slack has the same bound since \(1-\mu\ge\mu\).
With \(b_0=hm(1-r^2)/v\) and \(\mu v=h/2\), this gives
\[
 \delta\ge\frac{\mu(1-r)}2+\frac r{2n}
         =\frac{b_0}{n(1+r)}+\frac r{2n}
         \ge \frac{b_0}{2n}.
\]
In particular, \(h t_*/v\ge c\,b_0^2/(n\log n)\) for an absolute
\(c>0\) at all sufficiently large admissible orders. If the algorithm
stops at the scheduled rounding time
\(t_{\rm round}=(m-s_0^2-11v/(20h))_+\), it uses
\(\min(t_*,t_{\rm round})\) in this conclusion. When the scheduled
time comes first, the same event gives exact rounding at that time,
including at time zero if the starting deficit already suffices.
Otherwise (3) bounds the probability of interruption during this
first interval. On a positive crop, reaching the later rounding time
requires changing many of its rounded entries. The probability bound
above shows why it cannot be inferred by iterating (3).

## Reopening contacts by a second-order rotation

Fix a feasible frame \(\mu J+sO\) with \(s>0\). Give each contact
\(\alpha=(i,j)\) its outward sign \(\epsilon_\alpha\), and put
\(L(K)_\alpha=\epsilon_\alpha(OK)_{ij}\) on the skew operators on
contrasts. A stress is a vector \(\lambda\ge0\) on the contacts with
\(\sum_\alpha\lambda_\alpha=1\) and \(L^*\lambda=0\). Suppose at
least one stress exists, so the strict first-order test above fails.
Extend \(M_\lambda=(\epsilon_\alpha\lambda_\alpha)\) by zero off
the contacts. Then \(S_\lambda=O^TQ M_\lambda Q\) is symmetric on
contrasts by the stress equation, and
\(\operatorname{tr}S_\lambda=\sum_\alpha\lambda_\alpha|O_{ij}|>0\).

Suppose a skew \(K\in\ker L\) satisfies
\[
                \operatorname{tr}(S_\lambda KK^T)>0
                \qquad\hbox{for every stress }\lambda.                 \tag{4}
\]
Then an exactly isotropic path opens all contacts and increases the
scale. Indeed, compactness gives \(\gamma>0\) for which (4) exceeds
\(\gamma\operatorname{tr}S_\lambda\) for every stress. The strict
linear alternative then gives a skew \(H\) such that, for each contact,
\[
       L(H)_\alpha+\epsilon_\alpha[O(K^2+\gamma I_h)]_{ij}<0.
\]
To see this, any separating nonnegative vector would normalize to
a stress, whose scalar product with the second term is
\(\gamma\operatorname{tr}S_\lambda-\operatorname{tr}(S_\lambda KK^T)<0\).
On the arc
\[
   \Gamma(z)=\mu J+s\sqrt{1+\gamma z^2}\,
                O\exp(zK+z^2H/2)
\]
the signed first derivative is zero at every contact and the signed
second derivative is strictly negative. The scales increase away
from \(z=0\) in both directions. For sufficiently small \(a>0\), the
arc is strictly interior at \(0<|z|\le a\), since all other cells
already have slack. Composing with scalar Brownian motion stopped at
\(\pm a\) gives an Itô diffusion that reaches the interior at squared
scale \(s^2(1+\gamma a^2)\) in mean time \(a^2\). Its radius can
decrease on the way.

Two directions suffice to keep a deterministic radial clock throughout
this step. Suppose \(K_1,K_2\in\ker L\) span a plane on which (4) holds
for every nonzero \(K\). Write \(K(z)=z_1K_1+z_2K_2\). Compactness on
the unit circle and stress set gives a common \(\gamma>0\). For each
unit \(u\), a correcting \(H\) for \(K(u)\) works on an open arc
around \(u\), by strictness. A smooth partition of unity on a finite
cover gives a smooth correcting \(H(u)\), since the inequalities are
linear in \(H\). Use the disk
\[
   \Gamma(z)=\mu J+s\sqrt{1+\gamma |z|^2}\,
      O\exp\!\left(K(z)+\tfrac12 |z|^2 H(z/|z|)\right)
\]
with center \(\mu J+sO\). The same expansion is uniform in \(u\), so a
punctured closed disk of some radius \(a>0\) maps into the interior.
The first derivatives are bounded and the second derivatives are
bounded off zero because the angular correction is homogeneous of
degree two with smooth angular part.

Take stationary circular Brownian motion \(U\) indexed by real time,
and put \(Z_t=\sqrt t\,U_{\log t}\), with \(Z_0=0\). If \(J_2\) is
rotation by a right angle, the circle equation has noise \(J_2 U\)
and drift \(-U/2\). Differentiating \(\sqrt t\) cancels that drift
after the time change, giving \(dZ_t=J_2 U_{\log t}\,dW_t\) for
\(t>0\). The representation extends to zero by square integrability
of its bounded integrand and \(|Z_t|=\sqrt t\). Itô's formula for
\(\Gamma(Z_t)\) also extends to zero by the derivative bounds. This
controlled diffusion has bounded drift and noise, fixed margins,
and squared scale \(s^2(1+\gamma t)\) through time \(a^2\). All
entries are interior at every \(0<t\le a^2\). A constant time change
gives unit squared-scale speed before the martingale control restarts.

When the normalized stress is unique, the test needs only a rank and
an eigenvalue count. If \(\sigma_i\) are the eigenvalues of its
\(S_\lambda\), let \(p_+\) count the pairs \(i<j\) with
\(\sigma_i+\sigma_j>0\). In this eigenbasis
\(\operatorname{tr}(S_\lambda KK^T)=
\sum_{i<j}(\sigma_i+\sigma_j)K_{ij}^2\). Its positive subspace meets
\(\ker L\) in dimension at least \(p_+-\operatorname{rank}L\).
A lower bound of one gives the arc, and two gives the disk. In fact
\(p_+\ge h-1\) at every admissible order. The complete graph on the
even number \(h\) of eigenvalue labels splits into \(h-1\) perfect
matchings, each with pair-sum total \(\operatorname{tr}S_\lambda>0\).
For example, label the vertices by \(\infty\) and the residues mod
\(h-1\). In matching \(j\), pair \(\infty\) with \(j\) and pair
\(j+i\) with \(j-i\) for \(1\le i\le(h-2)/2\). Thus a unique
stress and \(\operatorname{rank}L\le h-3\) suffice for the disk.
The same constructions apply whenever every stress has positive definite
\(S_\lambda\) and \(\ker L\) has the requisite dimension. These are
local criteria. Establishing passage through every contact set met
before rounding remains open.
