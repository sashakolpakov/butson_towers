# The full Gram energy of the spectral rounding diffusion

Write \(H_0=H(x)\) for the normalized bordered signing of a fractional
\((n-1)\)-square core with integer margins. Let \(X\) be the
[rounding diffusion on paths](spectral_degree_rounding_diffusion.md),
let \(G\) be its binary endpoint, and put \(H=H(G)\). Write
\[
 B=\sum_e x_e(1-x_e),\qquad \bar b=B/n,\qquad
 b_{\max}=\max_{\text{line }L}\sum_{e\in L}x_e(1-x_e).
\]
Suppose, along a sequence of orders, that
\[
  \log n=o(\bar b),\quad \bar b=o(n),\quad b_{\max}=O(\bar b),
  \qquad \sigma_i(H_0)^2=(1+o(1))n\ \hbox{uniformly in }i,\qquad
  \|H_0H_0^T-nI\|_F^2=o(nB).                                    \tag{1}
\]
Keep the initial nearest-bit cost on each line until its fractional
degree falls below \(O(\bar b)\). Any of the priority rules in the
[protected rounding proof](protected_tail_diffusion.md) can be used
if its covariance on paths satisfies \(U\preceq6\operatorname{diag}U\),
\(U_{\pi\pi}\le1\), and its mean duration is \(O(\log n)\).

Then
\[
             \mathbb E\|HH^T-nI\|_F^2=(8+o(1))\,n^2\bar b.         \tag{2}
\]
The same energy holds on columns. For a uniformly chosen distinct
row pair, sampled independently of the diffusion, the probability
of a nonzero inner product stays bounded away from zero. This holds
for a uniformly chosen column pair as well. The lower bound may
depend on the constant in \(b_{\max}=O(\bar b)\). It concerns this
class of controls at every order satisfying (1).

## Which increments can cancel a Gram error?

Embed the core martingale \(X-x\) in the full square with zero border,
and denote its endpoint by \(Z\). Thus \(W=H-H_0=2Z\), and
\(\mathbb E\|Z\|_F^2=B\) by the Bernoulli variance of each cell. Write
\(s_e(t)=|X_e(t)-g^0_e|\), where \(g^0_e\) is a fixed nearest initial
bit. The degree rule gives the deterministic bound
\[
                         \sum_e s_e(t)\le C B                      \tag{3}
\]
at all times. Indeed its initial value is at most \(2B\), and each
of the \(n-1\) row costs can increase by at most \(O(\bar b)\).

Fix \(0<\rho<1\). Little cell variance is spent where \(s_e\le\rho\).
For any continuous \([0,1]\)-valued martingale \(s\) ending at a bit,
\[
    \mathbb E\int_0^\infty {\bf1}_{s_t\le\rho}\,d[s]_t
       =2\int_0^\rho (s_0\wedge y)(1-s_0\vee y)\,dy
       \le 2\rho s_0 .
\]
The displayed integral is the value at \(s_0\) of the function with
zero endpoint values and second derivative \(-2{\bf1}_{[0,\rho]}\).
Itô's formula, or a smooth approximation, gives the identity.
Summing over cells bounds the expected bracket on these shallow
cells by \(4\rho B\).

We also set aside edges on pieces longer than one edge. A path with
\(j\ge2\) edges uses \(j-1\) distinct degree-two interior vertices.
An isolated cycle uses as many degree-two vertices as edges. Thus all
these pieces together occupy at most \(4(n-1)\) edges at any time.
Each edge has bracket rate \(U_{\pi\pi}\le1\), so their total expected
bracket is \(O(n\log n)\) over the diffusion's lifetime.

Split \(Z=Z_D+Z_E\) by integrating only deep singleton cells into
\(Z_D\), and all other increments into \(Z_E\). Graphs are taken
before each increment. The split preserves the martingale property
and gives
\[
  \mathbb E\|Z_D\|_F^2\le B,\qquad
  \mathbb E\|Z_E\|_F^2=O(\rho B+n\log n).                         \tag{4}
\]
In particular, the contribution to
\(\mathbb E\operatorname{tr}((ZH_0^T)^2)\) of terms containing
\(Z_E\) is \(O(nB\sqrt{\rho+\log(n)/\bar b})\), by the Frobenius
Cauchy–Schwarz inequality and \(\|H_0\|_{\rm op}^2=O(n)\).

On the retained deep singleton cells the instantaneous covariance
\(C\) satisfies \(0\preceq C\preceq6D\), where \(D=\operatorname{diag}C\).
Indeed it is a signed principal submatrix of the path covariance. Write
\(C=D^{1/2}S D^{1/2}\) after omitting zero diagonal entries. Then
\(\|S\|_{\rm op}\le6\), its diagonal is one, and
\(\|S\|_F\le\sqrt{6q}\) for \(q\) retained cells. By (3),
\(q\le CB/\rho\), with an absolute constant whenever the degree rule
has an absolute constant. The symmetric coefficient matrix for
\(\operatorname{tr}((ZH_0^T)^2)\), restricted to these cells, has
entries
\[
               T_{(i,j),(k,l)}=(H_0)_{kj}(H_0)_{il}.
\]
Their moduli are at most one, so
\(\|D^{1/2}T D^{1/2}\|_F\le\operatorname{tr}C\).
It follows that \(|\operatorname{tr}(CT)|\le\sqrt{6q}\operatorname{tr}C\).
Integrating the covariance computes the expected quadratic form of
\(Z_D\), and \(\mathbb E\int\operatorname{tr}C\,dt\le B\). After division
by \(nB\), its absolute contribution is \(O(\sqrt{\bar b/(\rho n)})\).
Taking \(\rho=\sqrt{\bar b/n}\) in this bound and (4) proves
\[
                   \mathbb E\operatorname{tr}((ZH_0^T)^2)=o(nB).  \tag{5}
\]

## Fourth moments and pair failure

The linear part of \(HH^T-H_0H_0^T\) is
\(A=WH_0^T+H_0W^T\). Its two squared terms in the Frobenius norm
sum to \(2\mathbb E\|WH_0^T\|_F^2=(8+o(1))nB\) by (1).
The cross term \(2\mathbb E\operatorname{tr}((WH_0^T)^2)\) is \(o(nB)\)
by (5).

For the remaining term we need its fourth moment without an extra
dimension logarithm. At a binary endpoint the diagonal line-risk
matrix in the [matrix exponential estimate](spectral_degree_rounding_diffusion.md#spectral-error-along-the-path)
is zero. For \(Y=\mathcal D(Z)\), the symmetric dilation of \(Z\),
that estimate gives
\[
       \mathbb E\operatorname{tr}e^{\theta Y}
            \le 2n e^{24\theta^2 b_{\max}},\qquad 0<\theta\le1/24 .
\]
The zero border adds two zero eigenvalues to the core dilation.
The eigenvalues occur in opposite pairs, so the trace is at least
\(\theta^4\operatorname{tr}(Y^4)/24\). Taking
\(\theta=1/(24\sqrt{b_{\max}+1})\) gives
\[
       \mathbb E\|WW^T\|_F^2=O(n(b_{\max}+1)^2)=o(nB).             \tag{6}
\]
Combining (1), (5) and (6) by the triangle inequality in second mean
proves (2).

To pass from mean energy to pair counts, fix coefficients of modulus
at most one on a single line. Its terminal score error in binary-core
units has fourth moment \(O((b_{\max}+1)^2)\), uniformly in the
coefficients and line. Here is the scalar argument. If \(S_t\) is
the score error, \(r_t=\sum_{e\in L}X_e(1-X_e)\) has differential
\(dr=dm-v\,dt\), with \(v=\sum_{e\in L}d[X_e]/dt\).
The path covariance bound and the at most two incidences per line
give \(d[S]/dt,d[m]/dt\le12v\). Hence
\(\exp(\pm\theta S+24\theta^2r)\) is a supermartingale for
\(0<\theta\le1/24\), by the same drift computation as for the
matrix potential. At absorption take the same \(\theta\) as in (6)
and add the two estimates to bound the fourth moment.

Each \(A_{ij}\) is the sum of two such line scores in signed units,
because \(H_0\) has entries in \([-1,1]\). In particular the total
expected diagonal square is \(O(n(b_{\max}+1))=o(nB)\). For a uniformly
chosen ordered distinct pair \(I,J\) we therefore have
\[
 \mathbb E A_{IJ}^2=(8+o(1))\bar b,\qquad
 \mathbb E A_{IJ}^4=O((\bar b+1)^2).
\]
Paley–Zygmund applied to \(A_{IJ}^2\) shows that
\(|A_{IJ}|\ge c\sqrt{\bar b}\) with probability at least \(c'>0\).
The other two terms of \(HH^T-nI\) have combined mean square
\(o(\bar b)\) on this random pair by (1) and (6). Markov's inequality
then gives the claimed lower bound on pair failure. Transposing every
matrix gives the column conclusion.

## How much correlation would a different control need?

Consider any continuous martingale rounding with the same hypotheses
on its mean, the cost cap (3), and binary terminal entries. Suppose
\(\mathbb E\|WW^T\|_F^2=o(nB)\); this is the only fourth-moment bound
on the endpoint used here. At a fixed small \(\rho>0\), allow an
exceptional class of deep increments whose total expected scalar
bracket is \(o(B)\). Suppose on all other deep cells the raw coordinate
covariance density obeys
\[
                    C\preceq\kappa_n\operatorname{diag}C .
\]
One may take densities relative to the summed coordinate bracket,
so this condition does not depend on the choice of time parameter.
If the new control achieves \(\mathbb E\|HH^T-nI\|_F^2=o(nB)\), then
\[
                            \kappa_n\ge c\,n/\bar b                \tag{7}
\]
for sufficiently small fixed \(\rho\). Indeed its linear Gram must
have squared second mean \(o(nB)\) by the assumed endpoint bound and
(1). Thus the trace interference of the full \(Z\) must equal
\(-(1+o(1))nB\). The shallow-cell formula and the exceptional bracket
bound limit the part with a discarded factor to
\(O(\sqrt\rho)nB+o(nB)\). Choose \(\rho\) so this is below \(nB/2\).
On the remaining cells the preceding trace inequality, with 6
replaced by \(\kappa_n\), bounds the absolute interference by
\(B\sqrt{\kappa_n CB/\rho}\). This proves (7). The constant depends
on the cost cap and the fixed choice of \(\rho\). The conclusion is
a necessary correlation bound for this regime.

## The cropped starting frames

The all-order strictly larger exact source has \(1\le d=n^{o(1)}\).
For its common-deficit [isotropic warm start](crop_diffusion_rounding_probability.md),
\(c\sqrt n\le\bar b\le n^{1/2+o(1)}\) for an absolute \(c>0\).
Its squared singular values
differ from \(n\) by \(O(\bar b)\), so (1) holds. For the
[raised mean and the two preliminary Brownian blocks](protected_tail_diffusion.md#exact-expected-grams-from-a-nearby-fixed-mean),
condition on the two sampled signs and on the chosen mixture component
before the rounding phase. Before these blocks are added the bulk
squared-scale deficit is \(n(1-t^2)\), comparable to
\(\sqrt n\min(d,\sqrt{d\log n})+(d+1)^2\). On every core line the
bulk projector has diagonal \(1-O(d/n)\), so the line deficits are
uniformly comparable to this scale. The blocks change the deficit
on any line by \(O(d)\). Their combined operator norm is \(O(\sqrt d)\)
and their combined squared Frobenius norm is \(O(d^2)\). Thus the
initial signed Gram defect for conditional rounding has squared
Frobenius norm \(O(n\bar b^2+nd^2+d^4)=o(nB)\), and the squared
singular values are uniformly \((1+o(1))n\). The protected forms
release at degrees \(O(d)=O(\bar b)\). All estimates above are
uniform over these choices. Averaging gives (2) with \(\bar b\) the
average starting deficit for the rounding phase and the same positive
lower bound for either axis. Exact compressed expected Grams are
compatible with this lower bound on full pair failure.

## Energy and failure counts for one sampled square

Under (1), \(\|HH^T-nI\|_F^2/(nB)\to8\) in probability and in first
mean. Moreover, if \(p_r(H)\) and \(p_c(H)\) are the actual fractions
of failed distinct pairs on the two axes, then for every deterministic
\(\varepsilon_n\downarrow0\),
\[
          \Pr\{\min(p_r(H),p_c(H))\le\varepsilon_n\}\longrightarrow0 .
\]
This controls the exceptional output matrices as well as a fresh pair
from a random output.

Binarity gives the exact identity
\[
       \|Z\|_F^2-B=\sum_e(1-2x_e)(G_e-x_e).
\]
Split this scalar martingale into increments on singleton and longer
pieces. The singleton part has variance at most \(6B\) by the diagonal
covariance bound. For the other part the coefficient on each path
has absolute value at most its length. The sum of lengths on these
pieces is at most \(4n\), so their score has bracket rate \(O(n^2)\)
and variance \(O(n^2\log n)\). By (1) the sum of the two standard
deviations is \(o(B)\). Thus \(\|Z\|_F^2/B\to1\) in second mean.

We also need the trace in (5) itself to be small in probability.
The discarded terms there are \(o(nB)\) in absolute first mean by
(4) and Cauchy–Schwarz. For the deep singleton martingale let \(z_t\)
be the vector of its cumulative entries. The full symmetric operator
\(T\) defined above sends an array \(D\) to \(H_0D^TH_0\), so
\(\|T\|_{\rm op}\le\|H_0\|_{\rm op}^2=O(n)\) on the Frobenius space.
Itô's formula gives
\[
     z_t^T Tz_t=\int_0^t\operatorname{tr}(C_sT)\,ds
                      +2\int_0^t (Tz_s)^T\,dz_s ,
\]
with the covariance extended by zero to the other coordinates. The
drift was bounded in absolute first mean by \(o(nB)\).
The bracket rate of the last term is \(O(n^2\|z_s\|^2)\), since
\(C_s\preceq6I\). At all times \(\mathbb E\|z_s\|^2\le B\).
Up to \(T_0=\sqrt{B\log n}=o(B)\) this gives a standard deviation
\(O(n\sqrt{BT_0})=o(nB)\). The diffusion lasts beyond \(T_0\) with
probability \(o(1)\) by its mean time bound. Consequently
\(\operatorname{tr}((ZH_0^T)^2)/(nB)\to0\) in probability.

Now \(\|ZH_0^T\|_F^2/(nB)\to1\) by the singular-value assumption,
and the expansion for the linear Gram \(A\) gives
\(\|A\|_F^2/(nB)\to8\) in probability. Equations (1) and (6) show
the same convergence for the full energy. Convergence of its
expectation from (2) and nonnegativity then give convergence in
first mean.

For the failure count, discard diagonal pairs. Their expected linear
energy is \(O(n(b_{\max}+1))=o(nB)\). On every successful off-diagonal
pair the linear entry \(A_{ij}\) equals minus the remainder in the
Gram expansion. By (1) and (6) the sum of its squares over these
pairs is \(o_{\mathbb P}(nB)\). Hence the failed ordered row pairs
carry \((8+o_{\mathbb P}(1))nB\) of linear squared energy. On the
other hand \(\sum_{i\ne j} A_{ij}^4/(n^2\bar b^2)\) is bounded in
probability by the scalar fourth moment above. Cauchy–Schwarz on
the failed pairs now implies that for every \(\varepsilon_n\downarrow0\)
the probability of \(p_r(H)\le\varepsilon_n\) tends to zero.
Transposing gives the same statement for columns, and a union bound
gives the displayed two-axis conclusion.

## Rare favorable samples from the cropped starts

For the actual rounding diffusion in the crop application, absolute
constants \(c,c'>0\) give the stronger estimate
\[
 \Pr\!\left\{\min(p_r(H),p_c(H))<c/\sqrt{\bar b}\right\}
                          \le \exp(-c'\sqrt{\bar b}) .              \tag{8}
\]
Here constants can depend on the absolute constants of that construction.
In particular the chance of meeting the \(1/(n-1)\) pair-failure
threshold is at most \(\exp(-n^{1/4-o(1)})\). We use the exponential
completion-time bound for this particular diffusion.

Abbreviate \(\bar b\) by \(b\), and stop at time \(T=\sqrt b\).
The clock exceeds \(T\) with probability \(O(n^2e^{-cT})\). Any
scalar stochastic integral with predictable cell coefficients bounded
by \(a\) has variance rate \(O(a^2n^2)\). Indeed singletons give
at most \(6a^2n^2\), and on longer pieces the squared path
coefficients sum to at most \(a^2(4n)^2\) before the factor six.
Write \(V_t=\sum_e[X_e]_t\). Itô's formula gives
\(V_t=B-\sum_e X_e(t)(1-X_e(t))+M_t\) with cell coefficients of
\(M\) bounded by one. The scalar exponential martingale inequality
therefore bounds \(\Pr(V_T>2B)\) by \(\exp(-c b^2/T)\).
The same inequality applied to the linear score for
\(\|Z\|_F^2-B\) shows that this difference is at most \(B/10\)
in absolute value at absorption before \(T\), with the same order
of exceptional probability.

Set \(\rho=C_0 b/n\) with a sufficiently large fixed \(C_0\).
When \(V_T\le2B\), the absolute integrated trace drift on the
deep singleton cells is at most \(2B\sqrt{6CB/\rho}\le nB/20\)
by (3). For the shallow occupation let \(g\) be the nonnegative
Green function used in the proof of (4), with
\(g(z)\le2\rho z\) and \(|g'(z)|\le2\rho\). Its Itô formula shows
that the shallow bracket up to \(T\) is at most \(O(\rho B)\) plus
a martingale with variance rate \(O(\rho^2n^2)\). The bracket on
long pieces is at most \(4nT\). Both \(O(\rho B)\) and \(4nT\) are
\(o(B)\). Fix a small constant \(\delta>0\). The chance that the
total discarded bracket exceeds \(\delta B/2\) by time \(T\) is
at most \(\exp(-c_\delta b^2/(\rho^2T))\).

The covariance on raw discarded cells has operator norm \(O(n)\).
In fact the signed incidence vectors of paths have disjoint supports
and squared norms at most \(2n\), also after restriction to cells.
The covariance on paths has norm at most six. The martingale part of
\(\|Z_E(t)\|_F^2\) thus has bracket rate \(O(n\|Z_E(t)\|_F^2)\).
Stop it at squared norm \(\delta B\) or total discarded bracket
\(\delta B/2\), whichever comes first. Reaching the norm first
requires a martingale increase of at least \(\delta B/2\), with
bracket at most \(C\delta BnT\). Its probability is at most
\(\exp(-c_\delta b/T)\). Throughout the process,
\(\|X_t-x\|_F^2\le\sum_e(s_e(t)+s_e(0))=O(B)\) by (3).
Thus outside these events the discarded trace cross terms at
absorption are \(O(\sqrt\delta)nB\), and \(\|Z_D(t)\|_F^2=O(B)\)
through time \(T\). Up to exit from this last bound the stochastic
part of the deep trace has bracket \(O(n^2BT)\), by the preceding
proof. Its magnitude reaches \(nB/20\) with probability at most
\(2\exp(-cB/T)\).

Taking \(\delta\) small gives linear squared energy at least \(c nB\).
The initial Gram remainder is negligible by (1). The endpoint
spectral tail bounds the probability of \(\|W\|_{\rm op}>\delta\sqrt n\)
by \(2n\exp(-c_\delta\min(n/b,\sqrt n))\). Together with the
deterministic \(\|W\|_F^2=O(B)\), this makes the nonlinear squared
remainder at most \(C\delta^2 nB\) outside that event. Hence the
failed pairs carry at least \(c nB\) of linear squared energy:
the diagonal and the successful pairs have zero full Gram defect.
Finally the scalar exponential estimate for each linear entry \(A_{ij}\)
bounds the probability that any \(|A_{ij}|>C b^{3/4}\) by
\(O(n^2e^{-c\sqrt b})\). Dividing by the maximum squared entry
gives a failure fraction at least \(c/\sqrt b\). The same estimates
hold after transposition. Since \(b=n^{1/2+o(1)}\), their combined
exceptional probability is at most the right side of (8) after
adjusting its constant. For the raised means the conditional starting
deficits differ by \(O(d)=o(b)\), so averaging over the preliminary
signs and the finite mixture preserves (8).
