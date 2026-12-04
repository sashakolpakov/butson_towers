# A martingale that reduces Gram energy under the spectral cap

Let $n$ be a sufficiently large multiple of four. One can start from a
normalized fractional sign matrix of order $n$ with exact design margins
and run a continuous bounded martingale inside the sign cube with
operator norm at most $\sqrt n$. At its endpoint let $h$ be the number
of squared singular values strictly below $n$, and let $b$ be the number
of initially interior cells that have reached a sign. Then

$$
                         b\ \ge\ \binom h2 .
$$

Thus the process either fixes a positive fraction of all entries or brings
a positive fraction of the singular values exactly to $\sqrt n$. The
initial exactly orthogonal rows and columns remain orthogonal on every
sample path. The Gram energy at successive stops strictly decreases, and
its expected total decrease has an explicit lower bound below.

## A chord through a capped matrix

Write $X$ for the current real square and $T=nI-XX^{\mathsf T}$ for its
positive semidefinite deficit. Suppose $X$ is invertible. Let
$V=\operatorname{im} T$ and consider the real skew matrices $K$ supported
on $V$, meaning $K=P_V K P_V$ for the orthogonal projector $P_V$. For
each such $K$ set $D=KX^{-\mathsf T}$. On the entire line,

$$
 (X+sD)(X+sD)^{\mathsf T}
       =XX^{\mathsf T}+s^2 DD^{\mathsf T}.
 \tag{1}
$$

Indeed, $DX^{\mathsf T}=K$ is skew. Every left singular vector $u$ at
scale $\sqrt n$ satisfies $D^{\mathsf T}u=0$. Its right partner
$v=X^{\mathsf T}u/\sqrt n$ satisfies $Dv=Ku/\sqrt n=0$. The line
preserves the actions of $X$ and $X^{\mathsf T}$ on all these directions.
In particular a row or column already orthogonal to all others and
having squared norm $n$ stays fixed, together with its orthogonality.

Impose $D_{ij}=0$ at every cell already fixed to a sign. A fixed row
or column supplied by a saturated coordinate direction imposes no
further constraints. If a nonzero direction is available, scale it
to $\|D\|_F=1$. The full interval of $s$ inside the spectral cap is
given by

$$
      |s|\le \| (T|_V)^{-1/2}D\|_{\rm op}^{-1},
$$

where $D$ takes values in $V$. Intersect this interval with the
constraints $|X_{ij}+sD_{ij}|\le1$. It is a bounded closed interval
$[-a,c]$ with $a,c>0$. Run a standard scalar Brownian motion from zero
until its first exit from $(-a,c)$ and move $X$ along the chord by that
coordinate. At either endpoint a fresh cell reaches a sign or a new
squared singular value reaches $n$. Contacts and saturated directions
are retained in later steps. Formula (1) bounds the Gram energy
$\|nI-XX^{\mathsf T}\|_F^2$ throughout each step by its value at the
beginning of the step. A Brownian path can return towards the centre of
the chord before exit, so monotonicity is asserted at the successive
endpoints.

Repeat until the space of admissible directions is zero. For example,
project the coordinate skew matrices onto the space of admissible $K$
and take the first nonzero projection in a fixed order. The projections
are Borel functions of the state, by the finite-dimensional
pseudoinverse formula. This gives an adapted construction driven by a
fresh Brownian increment at each stop. There are at most $n^2+n$ steps,
each almost surely finite. The smallest singular value stays positive
by (1). The concatenation, held constant after its last stop, is a
bounded martingale. This choice of direction couples the cells across
the matrix and sets the covariance anew at each stop.

## How the process can stop

Assume at the start that the only cells already at signs belong to
rows or columns fixed by saturated coordinate directions. At termination
the remaining skew space on $V$ has dimension $\binom h2$ before
imposing the $b$ new contact equations. Their joint kernel is zero,
which gives the stated count. The positions of the contacts matter too.
If they could be covered by $r$ rows and $c$ columns with $r+c<h-1$,
the space $V$ would still contain a two-dimensional plane orthogonal to
all the listed $e_i$ and $X^{-\mathsf T}e_j$. A nonzero skew matrix on
this plane would preserve every contact. Thus the new contact graph
has minimum vertex cover at least $h-1$, or equivalently a matching of
at least that size by the bipartite matching theorem.

Write $X_0,X_*$ for the initial and terminal matrices, and put
$T_0=nI-X_0X_0^{\mathsf T}$, $T_*=nI-X_*X_*^{\mathsf T}$.
Formula (1) gives $0\preceq T_*\preceq T_0$. If $V_0=\operatorname{im}T_0$
and $T_0|_{V_0}\succeq\lambda I$, set $U=T_0-T_*$. Then

$$
 \|T_0\|_F^2-\|T_*\|_F^2
       =\operatorname{tr}\bigl(U(T_0+T_*)\bigr)
       \ge\lambda\,\operatorname{tr}U.                         \tag{2}
$$

The same identity applied to each chord gives strict decrease at both
endpoints of every nonconstant step. If $h_0=\dim V_0$, the $h_0-h$
newly saturated dimensions lie in $V_0$. Taking the trace on that
space gives $\operatorname{tr}U\ge\lambda(h_0-h)$. If every initially
interior cell is at distance at least $\rho$ from the two signs, then
bounded optional stopping also gives

$$
 \mathbb E\operatorname{tr}U
 =\mathbb E\|X_*-X_0\|_F^2\ \ge\ \rho^2\,\mathbb E b.           \tag{3}
$$

The inequality follows by counting the displacement in each newly fixed
cell at the final state. These bounds allow different terminal faces on
different sample paths.

## A start at each prescribed order

Take the fractional matrix $S$ of the
[multiple-anchor construction](multiple_donor_anchors.md#a-fractional-matrix-with-all-designated-actions),
before its integer-degree rounding. In the notation of that proof choose
any admissible $t\ge1$, set $k=d+t$ and $\alpha=C_1k^3/\sqrt n$.
Here $d=(\log n)^{o(1)}$ is the size of the deleted Hadamard corner.
All $t$ designated rows and columns are signs. Each is orthogonal to
all the others on its axis, including the undesignated lines. Dephase
one such row and column to ones. Their fixed actions then give the
normalized design margins throughout the process. The original donor
panel actions are also fixed, in these same orientations.

There are exactly $d+2t$ initially saturated dimensions, since on the
complement the squared singular values of $S$ lie between
$(1-\alpha)^2(N-O(tk^{3/2}\sqrt n))$ and $(1-\alpha)^2N$, where
$N=n+d$. Thus $h_0=n-d-2t=(1-o(1))n$ and the eigenvalues of $T_0$
on $V_0$ are between $c\alpha n$ and $C\alpha n$ for absolute positive
constants. All other cells have slack at least $\rho=\alpha/2$.
These facts hold also at the near-maximal choice
$t=\tfrac12\log_2 n-d-O(\log\log n)$ supplied by that construction.

On outcomes with $h<h_0/2$, the trace gain is at least
$c\alpha n^2$ by saturation. On the complementary outcomes the contact
count gives $b\ge c n^2$. Combining the former bound with (3) yields
$\mathbb E\operatorname{tr}U\ge c'\alpha^2 n^2$, irrespective of the
probability of either outcome. Applying (2) gives

$$
 \mathbb E\bigl[\|T_0\|_F^2-\|T_*\|_F^2\bigr]
          \ \ge\ c''\alpha^3 n^3 .
$$

The initial energy has order $\alpha^2 n^3$. The guarantee allows a
terminal state with many entries fixed and positive Gram deficit. It
does not give the probability of reaching zero deficit or of reaching
the sufficient [trace threshold for sign rounding](fractional_energy_gap.md#a-trace-test-for-a-diffusion-under-a-spectral-bound).

## Decreasing energy at every time

There is also a continuous martingale for which the **row Gram increases in
Loewner order along the entire path**. Its two Frobenius Gram energies
are equal and strictly decrease until it stops. In diffusion time \(s\),
\[
 \operatorname{tr}(nI-X_sX_s^{\mathsf T})
       =\operatorname{tr}T_0-s .
\]
If it stops with \(h\) unsaturated singular directions and \(b\) new
sign entries, then \(2b\ge p(p-1)\), where \(p=\lfloor h/2\rfloor\).
The expected energy decrease has the same order of lower bound as (2)–(3).

At the beginning of a stage write \(X=P O\) with \(P=(XX^{\mathsf T})^{1/2}\)
and \(O\) orthogonal. Choose a \(2p\)-dimensional subspace of the unsaturated
left space. On it let \(L\) be an orthogonal complex structure, so
\(L^{\mathsf T}=-L\) and \(L^2=-I\). The skew operators \(J\) on this space
with \(JL=-LJ\) form a real vector space of dimension \(p(p-1)\).
In complex coordinates they are \(z\mapsto C\overline z\) with
\(C^{\mathsf T}=-C\). Extend them and \(L\) by zero on the complement.
Then \(LJ\) is skew, and \(JJ^{\mathsf T}\) commutes with \(L\).

Require both \(D_1=PJO\) and \(D_2=PLJO\) to vanish at the new sign
entries. The initial fixed rows and columns already have this property
because their singular directions are saturated. Each additional contact
imposes at most two real conditions. Whenever a nonzero \(J\) remains,
scale it so that \(\|D_1\|_F=1\), and let \(B=D_1D_1^{\mathsf T}\).
For \(z\in\mathbb R^2\) the identity on the entire disk is
\[
 H(z)=X+z_1D_1+z_2D_2,\qquad
 H(z)H(z)^{\mathsf T}=P^2+|z|^2 B,\qquad \operatorname{tr} B=1 .
\]
Indeed the linear terms vanish by skewness,
\(D_2D_2^{\mathsf T}=B\), and the two cross terms cancel by commutation
with \(L\). Both directions preserve the actions on every saturated
left and right vector.

Take stationary Brownian motion \(U_u\) on the unit circle, indexed by
all real \(u\), with generator one half the angular second derivative.
Set \(z_s=\sqrt{s}\,U_{\log s}\) for \(s>0\) and \(z_0=0\).
It is continuous at zero. For \(s\ge v>0\), the first angular Fourier
mode gives \(\mathbb E[U_{\log s}\mid\mathcal F_{\log v}]
=\sqrt{v/s}\,U_{\log v}\), so \(z_s\) is a martingale. In polar
coordinates its noise is tangent to the circle with unit variance rate.
This supplies a weak Itô diffusion also at zero by square integrability.
Stop at the first new cube contact or the first new spectral saturation.
Restart with fresh angular noise and repeat. Bases and directions can be
selected measurably by projecting standard basis vectors in a fixed order.

Each stage begins strictly inside the remaining constraints, lasts positive
time, and ends by time \(\operatorname{tr}T\). There are at most \(n^2+n\)
stages. The elapsed time is the total trace gain. On any stage, up to
its endpoint the deficit is \(T-sB\succeq0\); before the endpoint its
restriction to the active left space is positive definite. Thus
\(d\|T-sB\|_F^2/ds=-2\operatorname{tr}((T-sB)B)<0\) in the open
stage. The column Gram has the same Frobenius energy by its singular
values. The dimension count at termination proves the claimed contact
bound. Using this bound in the split at \(h=h_0/2\) in (2)–(3) proves
the expected reduction from the same initial matrix.

## Which saturation angles can lead to signs?

For the circular martingale just defined, the probability of reaching
a full Hadamard matrix is **zero** from the stated fractional start.
This follows from the law at the first new spectral saturation.
Condition on the state and disk chosen at the start of a stage. Its
spectral contact time \(s_c>0\) is determined by \(T\) and \(B\).
Choose a deterministic unit vector \(u\) in the newly saturated left
space there, perpendicular to the old saturated space. Then
\(s_c u^{\mathsf T}Bu=u^{\mathsf T}Tu>0\). The two vectors
\(D_1^{\mathsf T}u,D_2^{\mathsf T}u\) are orthogonal with that same
positive squared length \(u^{\mathsf T}Bu\). At \(s_c\) the vector
\[
 H(z_{s_c})^{\mathsf T}u
     =X^{\mathsf T}u+\sqrt{s_c}\bigl(
          \cos\theta\,D_1^{\mathsf T}u+\sin\theta\,D_2^{\mathsf T}u\bigr)
\]
therefore has no atoms. This holds for the fresh unrestricted disk. The
event of a cap contact before or together with a cube contact is a subset
of the events just considered at that fixed time. At a cap contact every
subsequent stage preserves this vector. It would have to agree with
\(H^{\mathsf T}u\) for one of the finitely many sign matrices \(H\).
That event has probability zero, also allowing for simultaneous contacts.
There are finitely many restarts, and attaining a Hadamard matrix from
this start requires at least one new spectral saturation. The same
argument excludes a later binary endpoint under any *martingale*
continuation respecting the cap: the bounded vector \(X_s^{\mathsf T}u\)
has reached the boundary of its Euclidean ball, where strict convexity
forces it to remain fixed by conditional Jensen equality.

One can impose the arithmetic condition on the angular endpoint while
retaining the formula for the Gram. At the deterministic cap time above,
choose any coordinate where \(D_1^{\mathsf T}u\) or \(D_2^{\mathsf T}u\)
is nonzero. Enumerate the signed sums \(\sum_i\epsilon_i u_i\),
\(\epsilon_i\in\{-1,1\}\), and solve the displayed scalar sinusoidal
equation for each one. There are at most \(2^{n+1}\) possible angles.
Discard those with \(H(\sqrt{s_c}\,w)\) outside the cube, where \(w\)
is the unit vector at the proposed angle. This finite test is a
necessary condition; every compatible sign completion at this contact
passes it. The enumeration here makes no efficiency claim.

For any surviving \(w\) one can reach its contact **with a continuous
drifted diffusion**. Write \(w=(\cos\theta_0,\sin\theta_0)\),
\(r=\sqrt{s/s_c}\), and take the phase
\(\theta(s)=\theta_0+\epsilon(1-r)\tanh W_s\), with scalar Brownian
motion \(W\). Use \(z_s=\sqrt{s}(\cos\theta(s),\sin\theta(s))\).
The straight radial path interpolates between the start and the feasible
endpoint. Every movable cell therefore has slack at least
\((1-r)\rho\), where \(\rho>0\) is the minimum initial slack among those
cells. The angular perturbation changes any entry by at most
\(\sqrt{s_c}\epsilon(1-r)\max_{ij}\sqrt{D_{1,ij}^2+D_{2,ij}^2}\).
Choose \(\epsilon>0\) to make this less than half the available slack.
The trajectory stays feasible until it reaches the prescribed phase
at \(s_c\); using the clock \(s=s_c r^2\) removes the square-root
singularity at the start. Its row Gram follows exactly the same formula.
This construction changes the drift and hence the endpoint law. A
general proof would have to give compatible angles through subsequent
contacts or a way to release a prior singular constraint. Membership
in a single signed-sum list establishes neither property.

## A first phase that improves both Grams

From the same fractional start \(S\), both Grams can increase in Loewner
order through a deterministic time \(s_0=c\alpha^2 n^2/\log n\), with
no new contact. On each axis the increase is exactly \(s_0/m\) on a
subspace of dimension \(m=n-O(d+t)\) and zero on its complement.

Indeed, write \(S=PO\), and use the matrices \(R,Q_L,Q_R,A\) from
the [fractional construction](multiple_donor_anchors.md#a-fractional-matrix-with-all-designated-actions).
On \((\operatorname{im}R)^\perp\) the column Gram is
\((1-\alpha)^2(NI-C^{\mathsf T}C)\), where
\(C=Q_L A|_{(\operatorname{im}R)^\perp}\). This follows by expanding
the compression of \(A\) and using \(\|Ax\|^2=N\|x\|^2\) there.
Both \(R\) and \(Q_L\) have rank \(d+2t\). Hence \(P\) has eigenvalue
\(\sigma=(1-\alpha)\sqrt N\) with multiplicity at least \(n-2(d+2t)\).
Choose a subspace \(M\) of that eigenspace of dimension \(m=n-O(d+t)\)
divisible by four, and write \(\Pi\) for its orthogonal projection.

On \(M\), take two anticommuting skew orthogonal operators \(J_1,J_2\).
On each real four-dimensional summand use left multiplication by the
quaternion units \(i,j\). Extend them by zero outside \(M\). A common
orthogonal change of basis in \(M\) can ensure that
\[
       \max_{a,i,j}|(J_aO)_{ij}|\le C_0\sqrt{\log n/m}.
\]
To see this, conjugate the pair by a uniformly random orthogonal map
of \(M\). For fixed \(v=\Pi Oe_j\ne0\), the vector \(J_av/\|v\|\)
is uniform on the unit sphere of \(M\cap v^\perp\), by invariance under
the stabilizer of \(v\). Its inner product with \(\Pi e_i\) exceeds
\(x\) in absolute value with probability at most
\(2(1-x^2)^{(m-2)/2}\) for \(0<x<1\). This bound follows by writing a
uniform direction as a normalized Gaussian and conditioning on all
but its first coordinate. A union bound over \(2n^2\) choices proves
the claim. Fix one such basis.

Use the circular martingale \(z_s\) above with directions
\(D_a=J_aO/\sqrt m\). Since \(P\) is scalar on \(M\), both first-order
Gram terms vanish. Anticommutation then gives the exact formulas
\[
 H_s H_s^{\mathsf T}=P^2+(s/m)\Pi,\qquad
 H_s^{\mathsf T} H_s=O^{\mathsf T}(P^2+(s/m)\Pi)O .
\]
The original saturated actions stay fixed. Every free entry moves by at
most \(C_0\sqrt{2s\log n}/m\), less than its slack \(\alpha/2\) for
\(s\le s_0\) if \(c\) is sufficiently small. Also \(s_0/m=o(\alpha n)\)
while \(n-\sigma^2\asymp\alpha n\), so the spectral cap stays strict on
\(M\). At \(s_0\) either Frobenius Gram energy has fallen by exactly
\(2(n-\sigma^2)s_0-s_0^2/m\), at least a constant times
\(\alpha^3n^3/\log n\) on every path. The general row-Gram process can
start from that point.

### A polynomial-size signed-sum test for the first spectral contact

There is an alternative choice of the first disk if the purpose is to
test its arithmetic at the cap. Let \(a=2(d+2t)+4\). The
\(\sigma\)-eigenspace above has codimension at most \(a-4\), so its
intersection with any \(a\) coordinate axes has dimension at least four.
Choose a four-dimensional subspace \(M_4\) in that intersection and use
the two quaternion units on \(M_4\). Then the first spectral contact
*of the unrestricted disk* saturates exactly \(M_4\) in addition to the
old saturated space. Its radius is fixed because the Gram increases by
a scalar multiple of the projection onto \(M_4\).

Let \(U\) have four orthonormal columns spanning \(M_4\), supported
on the chosen set \(I\) of \(a\) rows. For a sign completion at that
contact, every column of \(U^{\mathsf T}H(z)\) must belong to the list
\[
             \{U_{I,:}^{\mathsf T}\epsilon:\epsilon\in\{-1,1\}^a\}.
\]
In fact this membership in every column is equivalent to the existence
of some sign array with the four specified left actions: for each column,
place a passing word in the chosen rows and fill the other entries with
arbitrary signs. A Hadamard completion must also respect the other
singular actions and its full Gram. Use a nonconstant scalar coordinate
of \(H(z)^{\mathsf T}u\) for one basis vector \(u\) to produce at most
\(2^{a+1}\) candidate angles, then test the four-coordinate list in
every column and check the cube at each surviving angle. If a cube
endpoint passes, the drifted radial path reaches it as proved above.
By \(2^{d+t-1}\le\sqrt n/\log^{20}(2n)\), one has \(a\le2\log_2 n+O(1)\).
Both the word list and the angle list therefore have \(O(n^2)\) entries,
and the tests take polynomially many arithmetic operations and comparisons
on the supplied disk data. The test can also return an empty list.
For the present near-sign initial matrix, the cube test in fact eliminates
every cap angle at all sufficiently large orders, as the next bound shows.

### Support, amplitude and cube feasibility at the spectral cap

Let \(M\) be any \(m\)-dimensional subspace of the \(\sigma\)-eigenspace
of \(P\), supported on a set \(I\) of \(a\) row labels. Write \(\Pi\)
for its projection, and let \(J\) be skew and orthogonal on \(M\), zero
on its complement. This includes each angular direction in a quaternion
disk. Its radial displacement from \(S\) is
\[
       Y=\gamma JS=\gamma\sigma JO,\qquad
       \gamma_{\rm cap}=\sqrt{n-\sigma^2}/\sigma\asymp\sqrt{\alpha}.
\]
Take \(\gamma\ge0\), absorbing its sign into \(J\). All entries of
\(S\) have magnitude at least \(1-\eta\), where \(\eta=C\alpha<1/2\).
This uses the entry approximation on the ordinary interior. On a
designated row or column the magnitude is exactly one.

Suppose \(S+Y\) lies in the cube. In each row \(i\), the sum of magnitudes
of the displacements pointing toward the starting sign is at most \(n\eta\).
Moreover \(\langle S_{i,:},Y_{i,:}\rangle=0\), since \(JSS^{\mathsf T}
=\sigma^2J\) is skew. The sum of magnitudes pointing away from the
starting sign is at most \(n\eta/(1-\eta)\). Thus
\(\|Y_{i,:}\|_1\le3n\eta\), with either orientation of every sign.
On the other hand,
\[
 \|Y_{i,:}\|_2^2=\gamma^2\sigma^2\Pi_{ii},\qquad
 \|Y_{i,:}\|_\infty\le\gamma\sqrt{a\Pi_{ii}}.
\]
The second inequality uses the \(a\) possible row coefficients of \(J\)
and \(|S_{ij}|\le1\). Some \(i\in I\) has \(\Pi_{ii}\ge m/a\).
On this row \(\|Y_{i,:}\|_2^2\le\|Y_{i,:}\|_1\|Y_{i,:}\|_\infty\)
gives
\[
            \gamma\le\frac{3n\eta a}{\sigma^2\sqrt m}
                      =O(\alpha a/\sqrt m).
\]
Consequently reaching the spectral cap requires \(a\ge c\sqrt{m/\alpha}\).
For the four-dimensional disk above \(a=O(\log n)\) and
\(\alpha a^2=o(1)\). Every feasible point attains at most an
\(O(\alpha a^2)\) fraction of the squared radial gain required for
saturation.

Even with unrestricted row support, the amplitude matters. At the cap
the squared displacement is \(m(n-\sigma^2)\), whereas the sum of the
entry magnitudes of \(Y\) is at most \(3n\eta a\). Entries of magnitude
less than \(m(n-\sigma^2)/(6n\eta a)\asymp m/a\) can therefore carry
at most half the squared displacement. Every feasible entry has
\(|Y_{ij}|\le2\), so at least \(m(n-\sigma^2)/8\) entries must reach
that amplitude. For \(m\asymp n\) this requires order \(\alpha n^2\)
entries to move a distance bounded below by an absolute constant, away
from their starting sign. The large-dimensional basis used in the first
phase above gives maximum displacement \(O(\sqrt{\alpha\log n})=o(1)\)
at the unrestricted spectral cap. It too must hit a cube wall first.

A different rank choice gives a full spectral contact inside the cube.
In a common \(\sigma\)-eigenspace of dimension \(h=n-O(d+t)\), conjugate
a pair of quaternion units of rank \(m\) by a uniformly random orthogonal
map. Both act on the same random \(m\)-space \(M\) and vanish outside it.
For \(v_j\) the projection of \(Oe_j\) onto the eigenspace, with
positive probability the resulting pair satisfies
\[
      \max_{a=1,2;\ i,j}|e_i^{\mathsf T}J_a v_j|
                 \le C_2\frac{\sqrt{(m+\log n)\log n}}{h}.
\]
Indeed \(\|J_av_j\|=\|\Pi v_j\|\). For fixed nonzero \(v_j\), its
squared projection length divided by \(\|v_j\|^2\) has the law of
the sum of the first \(m\) squared independent standard Gaussians
divided by the sum of all \(h\) squares. With failure probability
\(O(n^{-4})\) the numerator is \(O(m+\log n)\) and the denominator
is at least \(h/2\), by the Gaussian moment generating function.
Conditional on its length, the direction of \(J_av_j\) is uniform on
the unit sphere perpendicular to \(v_j\) in the eigenspace, by the
same stabilizer argument as above. The spherical tail bound and a union
bound over \(2n^2\) entries prove the display. Zero vectors require
no estimate.

Choose \(m\) to be the largest multiple of four below
\(c\alpha n/\log n\), for a sufficiently small fixed \(c>0\).
Here \(m\gg\log n\). Since \(\gamma_{\rm cap}\sigma=\sqrt{n-\sigma^2}\),
the display bounds the cap displacement of every angle by \(\alpha/4\)
in every entry. Designated lines stay fixed and every free entry has
initial slack at least \(\alpha/2\). The whole disk therefore stays
inside all free cube walls through spectral contact. At every angle
the two Grams acquire \(m\) new saturated directions, and the squared
Gram energy falls by exactly \(m(n-\sigma^2)^2\).

For a Haar choice of the support \(M\) with \(m<h\), almost surely
**no angle** gives even the same new saturated actions as a sign array.
To prove this fix any sign array \(H\), and set \(D=OH^{\mathsf T}\).
At a compatible cap angle its angular unit \(J\) would satisfy
\[
              Du=\sigma u-\sqrt{n-\sigma^2}\,Ju
                      \qquad (u\in M).
\]
In particular \(Du\) belongs to \(M\) and is not parallel to \(u\)
for every nonzero \(u\in M\). To generate the random \(M\), first
choose a unit \(u\) uniformly in the eigenspace. Complete it by a
uniform \((m-1)\)-plane in the orthogonal complement there. Conditional
on \(u\), either \(Du\) is parallel to \(u\), or the probability that
\(Du\in M\) is zero because \(m<h\). Taking the finite union over
all sign arrays proves the assertion, including on the positive-probability
event of cube feasibility. It applies even to an angle chosen after
inspecting the whole disk, and does not require \(H\) to be Hadamard.

There is also a necessary condition on the initial shrinkage \(\alpha\)
that applies to *every* choice of support. The displayed restriction
of \(D=OH^{\mathsf T}\) forces
\[
          \lambda=\sigma+i\sqrt{n-\sigma^2}
\]
to be an eigenvalue of \(D\) of geometric multiplicity at least \(m/2\),
since \(J\) is an orthogonal complex structure on \(M\). Fix the donor
and all the designated words. The polar factor \(O\) is independent
of \(\alpha\): on the designated subspaces the map is fixed, and on
their orthogonal complements only the positive scalar \(1-\alpha\)
changes. Thus the possible values of \(\alpha\) lie in the finite list
\(1-\operatorname{Re}\lambda/\sqrt N\) obtained from the spectra of
\(OH^{\mathsf T}\) for sign arrays \(H\), keeping \(|\lambda|=\sqrt n\).
This necessary test does not give cube feasibility or an invariant
subspace in the required eigenspace. In particular the shrinkage
cannot be varied through an interval while preserving compatibility.
The donor, the words and the polar factor all have algebraic entries:
one can evaluate the unchanged polar factor at an algebraic shrinkage
using the positive definite matrix square root. A transcendental
shrinkage therefore excludes every compatible quaternion contact of
this form.

## Successive contacts with prescribed sign rows and columns

The donor construction supplies a sequence for which the correct contact
angles can be chosen in advance. Start from its matrix \(S\) with \(t\)
designated rows and \(t\) designated columns. Leave one designated line on
each axis fixed. For each of the other \(t-1\) designated rows, choose
two undesignated rows with the same augmented type \([E;U^{\mathsf T}]\).
Form disjoint triples. Do the same on the columns using
\([F;V^{\mathsf T}]\). The lower type counts \(n/(2G)\gg t\) give room for
every choice. The switches for normalization may be made at the end, or
applied at the start to the entire trajectory.

On a triple let \(T(z)\) act as identity on constants and as complex
multiplication by \(z\) on the real two-dimensional space of contrasts.
Choose the complex orientation in which the cyclic permutation acts by
\(\omega=\exp(2\pi i/3)\). For \(z\) in the triangle with vertices
\(1,\omega,\omega^2\), this is the convex combination of the three
cyclic permutations with the barycentric coordinates of \(z\).
In particular it is doubly stochastic, its norm is one, and
\[
 T(z)^{\mathsf T}T(z)=T(z)T(z)^{\mathsf T}
       =P_{\mathrm{const}}+|z|^2P_{\mathrm{contrast}} .
\]
Put these blocks on the two axes of \(S\), initially with \(z=0\) for
every triple and identity on the other coordinates. The resulting matrix
is in the sign cube under the cap. Open one triple at a time, first on
the rows and then on the columns. A bounded continuous martingale can open
it by running planar Brownian motion in the triangle to its boundary
and then Brownian motion on the hit side to a vertex. The vertex is
uniform since barycentric coordinates are martingales starting at \(1/3\).
Use fresh noise for each triple. Interior changes of the noise at triangle
edges allow these stages to reach the three discrete compatible phases.

A drifted version gives monotone energy along the same repairs. Select a
vertex \(w=e^{i\theta_0}\) uniformly and use
\[
 z_r=r\exp\!\big(i[\theta_0+\varepsilon(1-r)\tanh B_r]\big),
 \qquad 0\le r\le1,
\]
with \(B\) scalar Brownian motion. The triangle contains the disk of
radius \(1/2\) around the origin, so by convexity it contains the disk
of radius \((1-r)/2\) around \(rw\). The perturbation has magnitude
at most \(\varepsilon r(1-r)\), so \(0<\varepsilon<1/2\) suffices.
Every intermediate matrix stays in the cube and under the cap. On a row
stage the column Gram increases by \(r^2 Y^{\mathsf T}
P_{\mathrm{contrast}}Y\) from its starting value, with \(Y\) the square
before putting that triple's averaging block on the left and with all
other current factors included. On a column stage the row Gram has the
transposed formula. The two Frobenius Gram energies agree, hence decrease
on both kinds of stage.

The selected row of \(S\) is constant on each column triple, because its
word is present in the augmented column types. Its inner products with the
other rows therefore remain zero after column averaging: the transpose of
each averaging or interpolation block fixes that word as well. At a row
vertex the selected sign row occupies one of the three positions and is
orthogonal to every other row. Within that triple all rows initially equal
the average of three rows, including this row and two distinct rows
orthogonal to it, all of norm at most \(\sqrt n\). The average has norm
strictly below \(\sqrt n\). Thus the stage gains an actual coordinate
direction at the cap. The other row stages have disjoint supports and leave
it fixed. The same reasoning applies to every column stage. Type equality
preserves the donor panel actions throughout. The fixed normalized row
and column retain the exact design margins.

There is a quantitative distinction between the start and end of each
stage. Every line of the moving triple has squared norm at most
\(n(1+2r^2)/3\) by the cap and the formula for \(T^{\mathsf T}T\).
At a completed row stage let \(v\) be the nominal designated word, of
norm \(\sqrt n\). Then \(Yv=ne_i\), where \(i\) is its designated
position in that triple before the final permutation. The positive
column Gram increment \(D=Y^{\mathsf T}P_{\mathrm{contrast}}Y\)
satisfies \(v^{\mathsf T}Dv/n=2n/3\). Its trace is at least \(2n/3\);
the energy falls by at least \(\|D\|_F^2\ge4n^2/9\), since the terminal
Gram still obeys the cap. Transposition gives the same estimates on a
column stage. These gains are measured from the deliberately averaged
triples.

At all sufficiently large multiples of four this produces \(t-1\)
successive coordinate repairs on each axis, with \(t=(1/2-o(1))\log_2 n\).
The terminal matrix is \(S\) up to row and column permutations. This
procedure realizes previously constructed compatible lines by diffusion.
Continuing beyond them would require additional compatible sign words.
