# Repairing the directions lost in a crop

Take a sufficiently large order \(n=4m\) and the fractional
fixed-margin core \(x\) made by deleting \(d=n^{o(1)}\) rows and
columns from a normalized packet. Partition the packet as
\[
              \begin{pmatrix}A&B\\ C&S\end{pmatrix},
       \qquad A\in\{\pm1\}^{n\times n},\quad S\in\{\pm1\}^{d\times d}.
\]
Retain the positive border in \(A\). Write \(P_B,P_C\) for the
orthogonal projections onto the column space of \(B\) and the row
space of \(C\). For \(d=0\) take both projections to be zero. For
a core \(z\) with the prescribed margins write
\[
 H(z)=\begin{pmatrix}1&\mathbf1^T\\\mathbf1&2z-J\end{pmatrix}.
\]
The centered singular values of \(x\) equal \(r\sqrt m\) with
\(1-r=O((d+1)/\sqrt n)\). Its common line deficit is
\(b=O((d+1)\sqrt n)\). The core of \(A\) gives the nearest bits of
\(x\), and their largest distance from \(x\) tends to zero.
[Starting frame](approximate_packet_energy.md#a-fixed-margin-fractional-starting-point-with-equal-singular-values)

**Theorem.** A continuous martingale \(z\) from \(x\) finishes almost
surely in finite time at a binary core \(G\), preserving every row
and column margin. Throughout, including at the endpoint,
\[
 \|P_B(H(z)-H(x))\|_{\rm op}
       +\|(H(z)-H(x))P_C\|_{\rm op}=O((d+1)^{3/2}).              \tag{1}
\]
For every fixed \(a>0\), with probability at least \(1-n^{-a}\),
\[
 \sup_t\|H(z_t)-H(x)\|_{\rm op}
       =O_a(\sqrt{b\log n}+\log n)\le n^{1/4+o(1)}.               \tag{2}
\]
In particular all singular values of the binary endpoint are within
\(n^{1/4+o(1)}\) of \(\sqrt n\) on this event. For a positive crop
\(d\ge1\), on every completed path, **each** nonborder row and column
of \(H(G)\) changes \((1+o(1))b\) of the signs of \(A\). The same
diffusion supplies all these conclusions.

The [earlier matching walk](biased_matching_walk.md) already gave
the full-spectrum exponent. Here one controls the specified lost
directions more tightly, keeps every line's edit count near its
prescribed value, and reaches a binary endpoint by continuous motion.

## Proof

Use the [spectral rounding diffusion](spectral_degree_rounding_diffusion.md)
on \(x\). On each core column prescribe the \(d\) forms from the columns
of \(B\) restricted to the core coordinates. On each core row prescribe
the \(d\) corresponding forms from the rows of \(C\). These sign
coefficients have modulus one. The same construction includes, on
each line, its distance from its initially rounded bits as an auxiliary
affine form. Each of these quantities differs from its initial value
by at most \(4(d+2)-1\) throughout. The signed border does not change,
and signing the core multiplies differences by two. Thus every entry
of \(B^T(H(z)-H(x))\) and \((H(z)-H(x))C^T\) is \(O(d+1)\).

For \(d>0\), the source Gram estimates and \(\|S\|_{\rm op}\le d\) give
\(B^TB,CC^T\succeq(n-o(n))I_d\). Hence, writing \(W=H(z)-H(x)\),
\[
 \|P_BW\|_{\rm op}
 \le\|(B^TB)^{-1/2}\|_{\rm op}\,\|B^TW\|_F
 \le O(n^{-1/2})\,O((d+1)\sqrt{dn}).
\]
The transposed estimate proves (1). The spectral rounding theorem
gives (2) directly with the factor two from the signed core. The
singular values of \(H(x)\) equal \(\sqrt n\) on the plane spanned
by the border and the constant core vector and \(r\sqrt n\) on the
contrasts. Thus (2) gives the asserted endpoint spectrum. Equation
(1) has a different scope. For every unit vector \(u\) in the range
of \(B\), it controls \(H(z)^Tu-H(x)^Tu\); for every unit vector in
the row space of \(C\), it controls \(H(z)u-H(x)u\). Those spaces
need not be singular subspaces of the binary endpoint.

For the edit count, if \(\alpha=\max_{ij}\min(x_{ij},1-x_{ij})=o(1)\),
the initial distance \(l\) from the nearest bits on every line satisfies
\(b\le l\le b/(1-\alpha)\). For \(d\ge1\) the crop has a vanishing
smallest singular value relative to \(\sqrt n\), and the deterministic
sign-region bound gives \(b\ge(1/2-o(1))\sqrt n\) at this initial
point, using the same \(\alpha=o(1)\). The allowed affine-form error
\(O(d+1)\) is \(o(b)\). At a binary endpoint the line distance is
the number of changed signs, proving the claim. [Sign-region bound
and necessary changes](crop_diffusion_rounding_probability.md)

The original crop acts with norm \(o(\sqrt n)\) on the missing right
subspace, and its transpose has the same defect on the missing left
subspace. On these subspaces the endpoint lengths on unit vectors
are within \(O((d+1)^{3/2})\) of \(\sqrt n\) by (1) and the initial
singular values. Controlling these directions and reaching a binary
matrix still leaves the exact inner products of the full matrix to
be proved.

## Starting with the exact Gram on the missing directions

At every sufficiently large target we can instead use a strictly larger
*exact* Hadamard source with \(d=N-n=n^{o(1)}\). With this choice one
can make the fractional starting Gram equal to the desired Gram on
both missing spaces before rounding. With the choice of local constraints
below, the expected squared length on every unit vector in either missing
space after rounding lies in \([n,n+O(d)]\). This interval describes the expectation of the
squared length. Individual outcomes have the directional action bound
(1). [All-order bound for a strictly larger exact source](complementary_matrix_orders.md)

Write \(Q=I-J_v/v,\ \mu=(2m-1)/v\). Let \(A_1\) be \(A\) without its
border, \(B_1\) be \(B\) without its border row, and \(C_1\) be \(C\)
without its border column. Define contrast subspaces
\(U=\operatorname{ran}(QB_1)\), \(V=\operatorname{ran}(QC_1^T)\).
The \(d+1\) full source columns consisting of the border and the deleted
columns are orthogonal. Deleting \(d+1\) coordinates removes a sign
square with operator norm at most \(d+1\). Thus the Gram of
\([\mathbf 1,B_1]\) is at least \((N-(d+1)^2)I\). Minimizing
\(\|B_1z+c\mathbf1\|^2\) over \(c\) gives the same lower bound for
the Gram of \(QB_1\); the row version applies to \(QC_1^T\). Both
spaces have dimension \(d\), and every diagonal entry of either
orthogonal projection \(P_U,P_V\) is \(O(d/n)\), since the centered
sign rows have squared lengths at most \(4d\).

On the contrast space perpendicular to \(V\), \(A_1/\sqrt N\) maps
isometrically onto the contrast space perpendicular to \(U\). Indeed
the discarded source rows annihilate such a vector. The retained
output is perpendicular to the discarded source columns, including
the constant one, by source orthogonality. The two spaces have the
same dimension. Consequently
\[
                 L=N^{-1/2}Q A_1 Q(Q-P_V)
\]
is a partial isometry with those initial and final spaces. The other
block \(Q A_1 Q P_V\) has operator norm \(O(d+1)\). To see this,
write \(D=[\mathbf1,C_1^T]\), \(F=[\mathbf1,B_1]\) and use
\(A_1D=-F S_*^T\), where \(S_*\) is the deleted \((d+1)\)-square
after the border is also removed. Its norm is at most \(d+1\),
\(\|F\|_{\rm op}\le\sqrt N\), and the least singular value of \(D\)
is at least \(\sqrt{N-(d+1)^2}\). Also \(V\subseteq\operatorname{ran}D\)
and this block takes values in \(U\). Its maximum entry is therefore
\(O(d(d+1)/n)\) by the projection diagonal bounds. Centering \(A_1\)
changes each entry by \(O((d+1)/n)\), since its margins have absolute
value at most \(d+1\).

Choose an isometry \(J_0:V\to U\), extended by zero on the perpendicular
space. One can achieve
\[
                \|J_0\|_{\max}\le C\min(d,\sqrt{d\log n})/n .
\]
The bound \(Cd/n\) holds for every choice by the projection diagonals.
For the other bound, use a uniform orthogonal map between the two
spaces. Each tested entry is an inner product of two vectors of
length \(O(\sqrt{d/n})\) after a uniform rotation in \(d\) dimensions.
The spherical coordinate bound
\(\Pr(|u_1|\ge z)\le2\exp(-c d z^2)\) for \(u\) uniform on the
unit sphere and \(0\le z\le1\) gives the claim by a union bound.
When \(d\le\log n\) the first bound suffices.

Now set
\[
 x_*=\mu J+t\sqrt m\, L+\sqrt m\,J_0,\qquad
 1-t=C_0\left(\frac{\min(d,\sqrt{d\log n})}{\sqrt n}
                         +\frac{(d+1)^2}{n}\right).
\]
For a sufficiently large absolute \(C_0\), \(0<t<1\) and \(x_*\)
is strictly interior. Indeed \(\sqrt m L\) differs entrywise from
\(A_1/2\) by \(O((d+1)^2/n)\), including the factor \(\sqrt{n/N}\).
The term \(\sqrt m J_0\) has the preceding bound multiplied by
\(\sqrt m\). Both errors and \(|\mu-1/2|\) are strictly below the
available margin \((1-t)/2\) in total. The nearest bits are again
those of \(A_1\).

The right Gram on contrasts now equals
\(m[P_V+t^2(Q-P_V)]\); on the left replace \(V\) by \(U\).
The largest line deficit is at most \(m(1-t^2)=n^{1/2+o(1)}\).
In the bordered signing the two-dimensional border and constant
space has both Grams \(nI\), independently of the contrast blocks.
Each column of \(B\) lies in the sum of that plane and the embedded
\(U\), and each row of \(C\) in the corresponding sum with \(V\).
Hence \(H(x_*)H(x_*)^T B=nB\) and \(H(x_*)^T H(x_*)C^T=nC^T\).

Run the same protected rounding from \(x_*\). Estimates (1) and
(2) hold with its largest line deficit in (2). Write
\(W=H(G)-H(x_*)\). Since the diffusion is a bounded martingale,
\(\mathbb E W=0\). It follows that
\[
 0\preceq P_B\big(\mathbb E[H(G)H(G)^T]-nI\big)P_B
           = P_B\mathbb E[WW^T]P_B
           \preceq O(d^3)P_B ,
\]
and similarly on the right with \(P_C\). The last inequality is
pathwise before taking expectation, by (1) applied to \(W\).
The estimate controls the Gram compressed to the prescribed
subspace. The cross terms and the Gram on the remaining contrasts
are still relevant to existence at the requested order.

### Expected Gram excess on the two prescribed subspaces

The original rounding rule gives a trace bound of \(O(d^2)\) for each
positive semidefinite excess. Randomizing the order in which a line
releases its scores gives operator norm \(O(d)\) on both axes, with
the same pathwise guarantee (1) and the same probability in (2).

Here is the variance estimate used on a single line. At a stopping
time let \(R\) be its set of still fractional cells. Fix coefficients
\(w_e\) on those cells, allowed to depend on the history at that time.
Up to any later stopping time, the conditional variance of the
increment in this binary-core score is at most
\[
                   12\sum_{e\in R} w_e^2 X_e(1-X_e),               \tag{3}
\]
where \(X_e\) denotes the value at the initial stopping time.
In fact the compressed path covariance is bounded above by six
times its diagonal, and each path meets the line in at most two
cells. Cauchy–Schwarz bounds the instantaneous score bracket by
\(12\sum w_e^2\,d\langle X_e\rangle\), including after path mergers.
For a bounded martingale cell, the conditional mean of its remaining
bracket to binary absorption is \(X_e(1-X_e)\). The martingale
isometry proves (3).

Use the \(d\) original sign probes at degrees at least \(D=4(d+2)\),
as in the main proof. Once the degree of a column falls below \(D\),
that column's score for any one probe can accumulate variance at most
\(3(D-1)\), by (3) with coefficients of modulus one. These coefficients
are the entries of a column of the original \(B\) after removing its
border coordinate; the fixed border contributes zero error. In the full
signed score \(B^TW\), the variance bound is multiplied by four,
since the signed interior is \(2G-J\). Summing this bound over the
\(d\) probes and \(v\) nonborder columns gives
\(\mathbb E\|B^TW\|_F^2=O(nd^2)\). Thus
\[
   \operatorname{tr}(P_B\mathbb E[WW^T]P_B)
      =\mathbb E\|(B^TB)^{-1/2}B^TW\|_F^2=O(d^2).
\]
On the other axis one uses each row of \(C\) without its border
coordinate to test a row of the binary core. This gives
\(\mathbb E\|WC^T\|_F^2=O(nd^2)\) and
\(\operatorname{tr}(P_C\mathbb E[W^TW]P_C)=O(d^2)\).

For the operator bound, use the orthonormal full-length probe bases
\(L=B(B^TB)^{-1/2}\) and \(K=C^T(CC^T)^{-1/2}\). Their row norms
squared are at most \(C_0d/n\), by the Gram bounds and the fact that
a row of either unnormalized probe matrix has squared norm \(d\).
In these bases the two excess matrices are
\[
    M_L=\mathbb E[L^TWW^TL],\qquad M_K=\mathbb E[K^TW^TWK].
\]
Fix positive semidefinite test matrices \(T_L,T_K\) of size \(d\) whose
traces sum to one. Order each test matrix's eigenvectors by decreasing
eigenvalue. On each core column, protect the scores for the first
\(j\) eigenvectors of \(T_L\), expressed through \(L\), as long as the
live degree is at least \(4(j+2)\). Use \(K\) and \(T_K\) on each row.
These coefficients omit the fixed border coordinate, as above. At
degree at least \(D\) all \(d\) scores are preserved and span the
original forms; also preserve the nearest-bit cost there. At any
degree where \(j\ge1\) directions are retained, their number plus
the margin and even the nearest-bit cost is at most one quarter of
the degree. At a branching line where no scores are retained, its
margin alone uses at most one third. At degree two the margin is
already encoded by the path coordinate. This is precisely the rank
budget of the spectral rounding proof. Once the degree falls below
\(D\), every original unnormalized score and the nearest-bit cost can
still change by at most \(D-1\).

For a prefix of length \(j\ge1\) on a given column, take the first
time its live degree is below \(4(j+2)\), including time zero if the
initial degree already qualifies. At that time all its prefix scores
still equal their starting values by continuity, even if the degree
has dropped past several thresholds. At most \(4j+7\) cells remain.
Let \(P_j\) be the prefix projector in the coefficient space. Sum (3)
over its orthonormal basis: the sum of squared binary-core coefficients
on a remaining cell \(i\) is \(\|P_jL^Te_i\|^2\le C_0d/n\), with
\(i\) its full, nonborder row label. Thus the expected sum of squared
score errors on this column, after restoring the signed factor four,
is at most \(12(4j+7)C_0d/n\). Summing over the nonborder columns
gives \(\operatorname{tr}(P_j M_L)\le C_1 d j\). Applying the same
argument to rows gives the corresponding prefix bound for \(M_K\).

If \(\lambda_1\ge\cdots\ge\lambda_d\ge\lambda_{d+1}=0\) are the
eigenvalues of \(T_L\), then
\(T_L=\sum_j(\lambda_j-\lambda_{j+1})P_j\) and
\(\sum_j j(\lambda_j-\lambda_{j+1})=\operatorname{tr}T_L\).
The two prefix bounds therefore imply
\[
       \operatorname{tr}(T_L M_L)+\operatorname{tr}(T_K M_K)
                               \le C_1 d .
\]
To choose priorities without knowing any diffusion's expected errors,
record from each completed draw the observed block diagonal matrix
\[
     S_i=\operatorname{diag}(L^TW_iW_i^TL,\ K^TW_i^TW_iK).
\]
The deterministic bounds on the unnormalized scores give
\(0\preceq S_i\preceq \Lambda I\), where one can use
\[
 \Lambda=\frac{4(D-1)^2dv}
        {\min\{\lambda_{\min}(B^TB),\lambda_{\min}(CC^T)\}}=O(d^3).
\]
Take \(m_0=\max(1,\lceil\Lambda\log(2d)/d\rceil)\). Choose
\(J\) uniformly from \(1,\ldots,m_0\) **before** drawing any
trajectories, independently of all driving randomness. In round
\(i\), put \(A_{i-1}=\sum_{k<i}S_k\) and use the two blocks of
\[
               T_i=e^{A_{i-1}/\Lambda}/\operatorname{tr}e^{A_{i-1}/\Lambda}
\]
as the test pair. Run each round from \(x_*\) with fresh Brownian
motion. The first \(J-1\) trajectories privately determine the
priorities for round \(J\). Report only that last trajectory, which
starts at the same deterministic \(x_*\) and remains a martingale
conditional on its preliminary draws.

For the bound, couple this procedure to the full \(m_0\)-round run.
The prefix estimate gives
\(\mathbb E[\operatorname{tr}(T_i S_i)\mid A_0,\ldots,A_{i-1}]
\le C_1d\). By Golden–Thompson and
\(e^{S_i/\Lambda}\preceq I+(\mathrm e-1)S_i/\Lambda\), the conditional
expectation of \(\operatorname{tr}e^{A_i/\Lambda}\) is at most
\(\operatorname{tr}e^{A_{i-1}/\Lambda}
\exp((\mathrm e-1)C_1d/\Lambda)\). Iteration, followed by Jensen's
inequality for the logarithm, gives
\[
 \lambda_{\max}(\mathbb E S_J)
   \le \frac{\mathbb E\lambda_{\max}(A_{m_0})}{m_0}
   \le \frac{\Lambda\log(2d)}{m_0}+(\mathrm e-1)C_1d = O(d).
\]
Here \(\mathbb E S_J=\mathbb E A_{m_0}/m_0\) because the reported
round was selected independently. This proves both expected operator
bounds using at most \(O(d^2\log(2d))\) draws. All priority choices
share the spectral tail, completion-time tail and deterministic score
bounds for the reported path. [Golden’s trace inequality](https://doi.org/10.1103/PhysRev.137.B1127)

### Exact expected Grams from a nearby fixed mean

For the same exact larger source and \(1\le d=n^{o(1)}\), there is
a single deterministic starting core \(x_-\) and a continuous bounded
martingale from \(x_-\) to a binary core \(G\) such that
\[
 P_B\,\mathbb E[H(G)H(G)^T]\,P_B=nP_B,\qquad
 P_C\,\mathbb E[H(G)^TH(G)]\,P_C=nP_C.                           \tag{4}
\]
The margins remain exact. The deterministic bound (1) and the
\(n^{1/4+o(1)}\) high-probability bound (2) hold throughout with
\(x_-\) as reference. Its signed operator distance from \(x_*\)
is \(O(d/\sqrt n)\).

We work on contrasts, where the signed matrix of a core
\(\mu J+F/2\) acts by \(F\). The fixed border plane is orthogonal
to both contrast spaces and its two Grams equal \(nI\).
Fix \(\ell=K d\), with an absolute \(K\) chosen below, and set
\[
     F_-=t\sqrt n\,L+\sqrt{n-\ell}\,J_0,\qquad
     x_-=\mu J+F_-/2 .
\]
Here \(n>\ell\) at all sufficiently large orders. The norm change
from the previous signed mean is \(\sqrt n-\sqrt{n-\ell}=O(d/\sqrt n)\).

We need another \(d\)-dimensional space \(U'\) perpendicular to \(U\)
in the left contrasts, and \(V'\) perpendicular to \(V\) on the
right. Adjoin \(d\) further retained source columns to
\([\mathbf1,B_1]\), using the same \(v\) coordinates. Their joint
Gram is at least \((N-(d+1)(2d+1))I\), since the \(d+1\) discarded
rows form a sign matrix of squared Frobenius norm \((d+1)(2d+1)\).
The added span perpendicular to \(\operatorname{ran}[\mathbf1,B_1]\)
has dimension \(d\). Use it for \(U'\). Its diagonal projection
entries are bounded by those of the joint span, which are \(O(d/n)\)
because every row of the joint matrix has squared norm \(2d+1\).
Retained source rows give \(V'\) with the same bound. Thus each of
\(U,U',V,V'\) has diagonal projection entries \(O(d/n)\).

Take arbitrary symmetric \(D_L:U\to U\) and \(D_R:V\to V\) with
norms at most \(\ell\). Choose maps \(E:V'\to U\) and \(J_1:V\to U'\),
extended by zero, with
\[
            EE^T=\ell I_U+D_L,\qquad J_1^TJ_1=\ell I_V+D_R .
\]
Positive square roots and isometries between the indicated
equal-dimensional spaces give these maps, of norm at most
\(\sqrt{2\ell}\). For any signs \(\epsilon,\delta\) put
\(F=F_-+\epsilon E+\delta J_1\). In \(P_UF\) the two nonzero blocks
have perpendicular input spaces \(V,V'\). In \(FP_V\) the two
nonzero blocks have perpendicular output spaces \(U,U'\). Hence
\[
         (P_UFF^TP_U)|_U=nI_U+D_L,\qquad
         (P_VF^TFP_V)|_V=nI_V+D_R.                               \tag{5}
\]

From the common \(F_-\), run a scalar Brownian motion in direction
\(E\) until its coefficient first reaches \(\pm1\), then run an
independent one in direction \(J_1\) to the same endpoints. These
stages sample the two signs by a continuous martingale. Every
intermediate matrix is \(F_-+aE+cJ_1\) with \(|a|,|c|\le1\).
Each added block has maximum entry \(O(d\sqrt{\ell}/n)\) by the
four projection bounds. This is \(o(1-t)\) for the \(t\) chosen above,
since \(d=n^{o(1)}\). The reduction of the \(J_0\) coefficient changes
each entry by \(O(d^2/n^{3/2})\). Taking the original absolute
constant \(C_0\) large enough to leave a fixed fraction of \((1-t)/2\)
free keeps all these cores strictly inside the cube in their original
nearest-bit regions. All added blocks act on contrasts, so every margin
stays fixed. Each added block has row and column Euclidean norms
\(O(\sqrt{d\ell/n})\), hence absolute sums \(O(d)\) on every line.
This controls changes in every original signed probe and nearest-bit
cost even during the two preliminary stages. Their operator
displacement is \(O(\sqrt d)\). Both exit times have exponential tails.
From anywhere in \([-1,1]\) the mean exit time is at most one, so
the Markov inequality can be iterated at intervals of length two.

At a sampled mean \(z=\mu J+F/2\), run the preceding rounding law
conditionally. Its proof of the \(O(d)\) expected excess applies
directly on \(U,V\), using their \(O(d/n)\) projection diagonals.
The original probes are equivalent to these bases on each fixed-margin
line, because centering only adds a multiple of the margin. Writing
\(W=H(G)-H(z)\), both conditional compressed quadratic moments of
\(W\) lie between zero and \(C_1 d I\) for an absolute \(C_1\),
uniformly over these means. Its conditional first moment is zero.
Equation (5) therefore gives expected deviations from \(nI\) of the
form \(D_L+N_L,D_R+N_R\), with \(0\preceq N_L,N_R\preceq C_1dI\),
also after averaging over the preliminary signs. The largest line
deficit has changed by \(O(d)\), by its Lipschitz bound in the line's
absolute sum. Adding the preliminary displacements to the rounding
bounds gives the claimed full-path estimates from \(x_-\).

Choose \(K>C_1\). Test the pair of expected deviations against any
pair of symmetric matrices \(T_L,T_R\) with combined nuclear norm
one. Set \(D_L=-\ell\,\operatorname{sign}(T_L)\) and
\(D_R=-\ell\,\operatorname{sign}(T_R)\), taking sign zero on a zero
eigenspace. The trace pairing with the offsets is \(-\ell\), and
the pairing with the noise is at most \(C_1d\). The sum is strictly
negative. For a fixed resulting law the strict inequality persists
on an open neighborhood of that test. Compactness of the entire test
sphere gives finitely many laws such that every test has a negative
pairing with at least one. If zero lay outside their finite convex
hull of expected deviations, separation would give a test with all
pairings positive. Thus a finite mixture has zero deviations on both
contrast subspaces. Select its constituent at time zero. Every path
starts at the same deterministic \(x_-\), so the mixture remains a
martingale and keeps the uniform bounds. Adding the fixed border
plane proves (4) on the original missing spaces.

The separation argument gives the existence of the mixing weights.
The explicit priority sampler in the preceding section gives the
\(O(d)\) bound without those weights.

Equation (4) fixes the expected squared length of each unit vector
in the specified spaces. Individual rounded matrices can still have
nonzero inner products. One sufficient next estimate is
\(\mathbb E\|H(G)H(G)^T-nI\|_F^2<16n\). Indeed, fixed binary
margins put every nonzero Gram defect on either axis in \(4\mathbb Z\).
The row–column projector inequality then gives energy at least
\(16n\) at every imperfect endpoint, so that estimate would force
positive probability of an exact one. It involves fourth moments
of the signs. The compressed second-moment identities in (4) do not
give it. [Projector inequality](fractional_energy_gap.md#a-linear-energy-gap-on-a-prescribed-rational-grid)

The full calculation for this diffusion gives expected squared
Frobenius defect \((8+o(1))n^2\bar b\), where \(\bar b\) is the
total initial cell variance divided by \(n\) at the rounding
stage. A uniformly chosen row pair and a uniformly chosen column
pair each have failure probability bounded below by a positive
constant. The missing directions controlled in (4) account for
only a small part of this error. [Full Gram and pair estimates](spectral_diffusion_gram_energy.md)
