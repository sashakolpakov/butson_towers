# Square sign measurements in every dimension under Gaussian noise

Consider \(n\) unknown real signals \(x\), measured in \(n\) slots with
one binary coefficient per signal per slot. An ideal orthogonal scan
recovers \(x+\sigma Z/\sqrt n\), with \(Z\) standard Gaussian in
\(\mathbb R^n\), when the slot errors are independent \(N(0,\sigma^2)\).
We use this distribution as a benchmark at every width, including
widths at which an orthogonal sign matrix is impossible.

**Theorem.** At every sufficiently large integer \(n\) there is a
fixed invertible sign matrix \(M\) with the following property. Before
each scan, independently of the noise, uniformly permute the \(n\)
input labels and independently reverse each input polarity with
probability \(1/2\). Write \(P\) for the resulting signed permutation.
Apply the design \(MP\), record \(P\), and compute ordinary least squares,
\[
 y=MPx+\varepsilon,\qquad \widehat x=P^\mathsf T M^{-1}y,
 \qquad \varepsilon\sim N(0,\sigma^2 I_n).
\]
There are absolute constants \(c,C>0\) such that
\[
 \sup_{x\in\mathbb R^n,\,\sigma>0}
 d_{\rm TV}\!\left(\mathcal L(\widehat x),
                    \mathcal L(x+\sigma Z/\sqrt n)\right)
       \le C n^{-c}.
\]
The design uses \(n\) measurements, entries of magnitude one, and
squared energy \(n\) in each column. The decoder needs the design and
the recorded permutation. It can operate at an unknown noise level.
At an exact Hadamard width the two laws agree for each fixed permutation
when a Hadamard matrix is used. At \(\sigma=0\) both estimates equal
\(x\). An invertible sign matrix exists also at the finitely many
smaller widths. One can take \(J-2I\) except at \(n=2\), where the order-two
Hadamard matrix works. Enlarging \(C\) extends the inequality to those
widths, with a substantive rate only at large \(n\).

The law includes the randomization of the physical inputs. For any
decision rule applied to the decoded vector and any loss in \([0,1]\),
its risk differs from that of the same rule on the ideal observation
by at most \(Cn^{-c}\), for each fixed signal. This includes decisions
using all coordinates at once. The receiver uses \(P\) for decoding
and can ignore it thereafter. Conditional on \(P\), the covariance
is generally anisotropic. A rule that also uses \(P\) as side information
is outside this two-law comparison. For \(s\) independent scans with
fresh independent permutations, coupling each pair of observations
bounds the product-law error by \(sCn^{-c}\).

The reason the comparison works is that a nearby Hadamard matrix
accounts for nearly every noise direction. The border changes only a
small number of directions substantially. The random label and sign
assignment spreads those changes through the returned coordinates. The
proof bounds the change in the *joint* law, which controls even a
decision rule chosen to distinguish the two noise distributions.

For a simple calculation, suppose just one coordinate of a standard
Gaussian has variance \(1+b\), with \(0<|b|<1\), and its label is
uniformly randomized. Write \(l\) for the density ratio of \(N(0,1+b)\)
to \(N(0,1)\). The full density ratio is the average
\(n^{-1}\sum_{j=1}^n l(Z_j)\). Under standard Gaussian noise the
summands are independent, have mean one, and have second moment
\((1-b^2)^{-1/2}\) by Gaussian integration. The chi-squared divergence
is therefore exactly \(((1-b^2)^{-1/2}-1)/n\). For the actual sign
design, the exceptional directions can be arbitrary linear combinations
of coordinates. This is where randomizing the input signs also enters.

Alexeev, Jasper and Mixon proved that the best condition number of a
square sign matrix tends to one through all integer widths. The result
here uses a different property of the border, namely the multiplicity
of one singular value. The number-theoretic input needed below is just
a donor gap of size \(n^{o(1)}\). Mark's earlier gap estimate also
supplies this, by taking a starting point slightly below the desired
width. Priority for the statistical comparison remains unassessed.
[Alexeev, Jasper and Mixon](https://doi.org/10.1112/blms.70525) ·
[Mark, Theorem 6.1 and Corollary 7.2](https://aixiv.online/pdf/2611.00465#page=9)

## When the noise level varies between scans

Suppose the read noise in one scan is \(S Z\), where \(Z\) is standard
Gaussian in \(\mathbb R^n\) and the nonnegative random scale \(S\) is
independent of \(Z\) and the input assignment. All channels in the scan
share that scale. The ideal decoded observation is \(x+SZ/\sqrt n\).
The same binary design and decoder as in the theorem bring every
bounded-loss decision on the recovered signal within \(Cn^{-c}\) of
its ideal risk for losses in \([0,1]\). The bound holds for every
distribution of \(S\), even if its second moment is infinite or its
distribution is unknown to the receiver.

Indeed, given \(S=s>0\), the Gaussian theorem gives the same bound
for every \(s\). At \(s=0\) both decoders recover \(x\) exactly.
Integrating the conditional probability difference for any decision
event proves the bound, even for a rule given \(S\) in both experiments.
As in the theorem, the rule acts after the receiver has undone the random
assignment. One example is multivariate Student noise with a common
scale \(S=\sqrt{\nu/V}\), where \(V\) has the chi-squared law with
\(\nu>0\) degrees of freedom. [Multivariate Student representation](https://journal.r-project.org/articles/RJ-2013-033/)

Spherical symmetry by itself permits a different outcome. Take the
read noise uniform on a sphere of radius \(r>0\) in dimension \(n\ge2\).
The ideal reconstruction error has norm exactly \(r/\sqrt n\).
For any fixed invertible design \(M\), the binary protocol gives error
\(P^{\mathsf T}M^{-1}r u\), with \(u\) uniform on the unit sphere. Its
norm equals the ideal radius precisely when
\[
      u^{\mathsf T}(M^{-\mathsf T}M^{-1}-I/n)u=0 .
\]
For a non-Hadamard sign matrix, the symmetric matrix inside the
parentheses is nonzero. To see that equality has probability zero,
write \(u=g/\|g\|\) with \(g\) standard Gaussian. Diagonalize the quadratic
form and condition on all coordinates except one with a nonzero
coefficient. At most two values of that continuous coordinate solve the
equation. Orthogonality of \(P\) makes this true for every assignment.
Thus the two full decoded laws have total-variation distance one at
each signal. The distinction can be expressed as a bounded estimation
loss by testing whether the error norm equals the ideal radius exactly.
For readouts that vary continuously with the signal, a separate bound
controls the expected discrepancy even under this noise law.
[Bound for Lipschitz readouts](short_border_signal_variance.md#stable-signal-processing-with-one-fixed-binary-transform)

## Why the input assignment matters

There is a uniform lower bound on the full output distance if an
invertible square sign matrix \(M\) is fixed throughout the experiment
and the receiver uses ordinary least squares. At every odd width
\(n>1\) and every width \(n\equiv2\bmod4\) with \(n>2\), the distance
from the ideal decoded Gaussian law is at least \(1-\exp(-1/54)\).
This holds at every signal and every positive noise level. It also
holds conditional on a specified signed permutation, since that just
rotates the noise covariance.

To see this, translate the common mean to zero and scale both laws so
the ideal covariance is the identity. The other covariance is
\(G^{-1}\), where \(G=M^{\mathsf T}M/n\). For the eigenvalues
\(\lambda_j>0\) of \(G\), put \(t_j=(\lambda_j-1)/(\lambda_j+1)\).
In a common eigenbasis the Gaussian densities factor. In one coordinate
their square roots have product integral
\((2\sqrt{\lambda_j}/(1+\lambda_j))^{1/2}=(1-t_j^2)^{1/4}\).
The integral of the smaller density is at most the integral of their
geometric mean. Consequently
\[
 d_{\rm TV}\ \ge\ 1-\prod_j(1-t_j^2)^{1/4}
       \ \ge\ 1-\exp\!\left(-\tfrac14\sum_jt_j^2\right).
\]
At odd width every off-diagonal entry of \(nG\) is an odd integer,
so \(\|G-I\|_F^2\ge 1-1/n\). At width \(2\bmod4\), group the columns
by the parity of their number of minus signs. Two distinct columns
in the same class have inner product \(2\bmod4\). Even for equally
sized classes this accounts for \(n(n-2)/2\) ordered pairs, giving
\(\|G-I\|_F^2\ge 2(1-2/n)\). If some \(\lambda_j>2\) then
\(\sum_jt_j^2>1/9\). Otherwise it is at least \(\|G-I\|_F^2/9\).
Both cases give the stated bound. If \(\kappa(M)\to1\), all
\(\lambda_j=1+o(1)\) uniformly, since their mean is one. The same
calculation then gives limiting lower bounds \(1-e^{-1/16}\) at odd
widths and \(1-e^{-1/8}\) at widths \(2\bmod4\).

The lower bound concerns ordinary decoded observations in all \(n\)
coordinates at once. Individual detection tasks can still have a
vanishing error penalty on the same fixed design. The randomized
theorem above compares the full output after averaging over input
assignments, as the acquisition protocol specifies.
[Fixed-design detection and power bounds](near_binary_signal_transforms.md#how-much-signal-to-noise-ratio-does-a-fixed-binary-design-cost)

## The square sign matrix and its exceptional directions

The [short-border construction](short_border_signal_variance.md) starts
with a real Hadamard donor \(H\) of order \(h\) and appends \(d=n-h\)
rows and columns. The [short-interval bound](../../manuscripts/hadamard_orders_in_short_intervals.tex)
supplies a lower donor with \(d=n^{o(1)}\) at every sufficiently large
width. When \(d>0\), fix one border passing the construction's checks.
Those checks hold with probability tending to one over the choice of
border. Subsequently the matrix stays fixed. Put
\[
                      \Gamma=n(M^\mathsf T M)^{-1}.
\]
All but at most \(3d\) eigenvalues of \(\Gamma\) are \(n/h\). Its
spectrum also lies in a fixed positive interval. To check constants,
write the border blocks as \(B_0,C_0,D_0\) and
\(K_0=D_0-C_0H^{-1}B_0\). The construction gives
\[
 \|B_0/\sqrt h\|,\ \|C_0/\sqrt h\|\le\sqrt2,\qquad
 \sqrt h\,\|K_0^{-1}\|\le4\sqrt3,\qquad \|D_0/\sqrt h\|\le d/\sqrt h .
\]
Thus \(\|M/\sqrt h\|\) is bounded by the norm of the two-by-two
matrix with rows \((1,\sqrt2)\) and \((\sqrt2,d/\sqrt h)\), which
tends to \(2\). In the inverse block formula the update factors have
norms at most \(\sqrt{1+\|H^{-1}B_0\|^2}\le\sqrt3\) and
\(\sqrt{1+\|C_0H^{-1}\|^2}\le\sqrt3\). Hence
\(\|(M/\sqrt h)^{-1}\|\le 1+12\sqrt3\).
For all sufficiently large \(n\), these bounds place
\(\Gamma\)'s spectrum in \([0.24,500]\).

Write \(B=(\Gamma-I)_+\) and \(D=(I-\Gamma)_+\), taking the positive
part of a real symmetric matrix in its spectral basis. Then \(BD=0\),
\(\|D\|\le0.76<1\), and \(\|B\|\le500\). Both traces are \(O(d)\).
The common eigenvalue contributes at most \(nd/h\) to
\(\operatorname{tr}|\Gamma-I|\), and each exceptional one contributes a bounded
amount. The argument below applies to any spectra bounded above and
away from zero with these trace estimates.

## Two bounds for a random signed permutation

Let \(R\) be a uniform signed permutation. If \(a_{ij}\ge0\) and
\(A=\sum_{i,j}a_{ij}\), then for a uniform ordinary permutation \(\pi\)
\[
          \mathbb E_\pi\prod_i(1+a_{i,\pi(i)})\le \exp(eA/n).       \tag{1}
\]
Expand the product. A prescribed matching of \(k\) row-column pairs
occurs with probability \(1/(n)_k\), where \((n)_k=n(n-1)\cdots(n-k+1)\).
The sum of the products over those matchings is at most \(A^k/k!\).
The geometric mean of the largest \(k\) integers in \(1,\ldots,n\)
is at least \((n!)^{1/n}\ge n/e\). Summing the exponential series
proves (1).

First, suppose two fixed vectors \(v,w\) satisfy
\[
        \|v\|_\infty,\|w\|_\infty\le\sqrt{(\log n)/8},\qquad
        \|v\|_2^2,\|w\|_2^2\le n^{1/8}.
\]
Averaging the independent polarities in \(\exp(2v^\mathsf T Rw)\)
gives the product of \(\cosh(2v_iw_{\pi(i)})\). Since
\(\cosh u-1\le u^2e^{|u|}/2\), the sum over all \(i,j\) of the excesses
above one is at most \(2n^{1/4}\|v\|^2\|w\|^2\le2\sqrt n\). Thus
\[
                   \mathbb E_R e^{2v^\mathsf T Rw}
                         \le \exp(2e/\sqrt n).                    \tag{2}
\]

Second, for \(0\le D\le L I\), \(L<1\) fixed, and
\(\operatorname{tr}D=O(d)\), the overlap of the contracted directions obeys
\[
       \mathbb E_R\det(I-DRDR^\mathsf T)^{-1}
                                      \le\exp(O_L(d^2/n)).         \tag{3}
\]
Indeed the determinant is unchanged on replacing \(DRDR^\mathsf T\)
by \(D^{1/2}RDR^\mathsf T D^{1/2}\), whose eigenvalues lie in
\([0,L^2]\). Its reciprocal is at most
\(\exp(t\operatorname{tr}(DRDR^\mathsf T))\), \(t=1/(1-L^2)\).

Condition on the permutation and write \(D'\) for the permuted \(D\)
before signs are applied. Put \(K=D\circ D'\) (entrywise product),
\(T=\operatorname{tr}K=\sum_i D_{ii}D'_{ii}\), and let \(s\) be the
vector of independent signs. The trace in the exponent is \(s^\mathsf T
K s\). The matrix \(K\) is positive semidefinite because it is the compression
of \(D\otimes D'\) to the coordinates \((i,i)\). In particular
\(\|K\|\le L^2\), \(K\le L\operatorname{diag}(D_{ii})\), and
\(K\le L\operatorname{diag}(D'_{ii})\).

Choose \(\eta>0\) small enough that \(8tL\eta\le1/2\). At most
\(T/\eta^2\) coordinates have both diagonal entries exceeding \(\eta\).
Call this set \(H_0\). On its complement \(J_0\), split the coordinates
according to which diagonal entry is at most \(\eta\), choosing one side
for ties. The two diagonal blocks of \(K_{J_0,J_0}\) have norm at most
\(L\eta\). Positivity and Cauchy–Schwarz bound the norm of their joined
block by \(2L\eta\). The same inequality across \(H_0,J_0\) gives
\[
  s^\mathsf T K s\le 2L^2|H_0|+2s_{J_0}^\mathsf T K_{J_0,J_0}s_{J_0} .
\]
For a positive semidefinite \(A_0\), independent fair signs \(u\), and
\(2b\|A_0\|<1\) with \(b>0\), Gaussian integration gives
\[
       \mathbb E e^{b u^\mathsf T A_0 u}\le \det(I-2bA_0)^{-1/2}.
\]
To see this, take a standard Gaussian \(g\) and average
\(\exp(\sqrt{2b}\,u^\mathsf T A_0^{1/2}g)\). Averaging over \(g\) first
gives the left side. Averaging over signs first and using
\(\cosh z\le e^{z^2/2}\) gives the upper bound. With \(A_0=K_{J_0,J_0}\)
and \(b=2t\), we have \(4t\|A_0\|\le1/2\), so the logarithm of this
upper bound is \(O_L(\operatorname{tr}A_0)\). Therefore the conditional
expectation of \(\exp(t s^\mathsf T K s)\) is at most \(\exp(C_L T)\).
Finally \(e^{C_L D_{ii}D_{jj}}-1\le C'_L D_{ii}D_{jj}\). Equation (1)
proves (3), since the sum of these upper bounds is \(C'_L(\operatorname{tr}D)^2\).

## Comparing the output densities

By translation and scaling it suffices to compare the law of
\(\frac{\sqrt n}{\sigma}(\widehat x-x)\) with the standard Gaussian measure
\(\gamma\). Conditional on \(P\) this error is centered Gaussian of
covariance \(P^\mathsf T\Gamma P\). In distribution we can write it
as \(P^\mathsf T(V+Y)\), where \(V\sim N(0,B)\) and \(Y\sim N(0,I-D)\)
are independent of each other and of \(P\). This decomposes the noise
already present in the least-squares output. In particular \(V\) lies
in \(\ker D\).

Condition \(V\) on the bounds used in (2). The change in total variation
is at most the probability of discarding it. Markov's inequality gives
\(O(d n^{-1/8})\) for the squared norm exceeding \(n^{1/8}\). For the
coordinate maximum put \(M_0=500\) and \(b_i=B_{ii}\). A coordinate of
variance zero vanishes. Eventually \((\log n)/16\ge M_0\), and for
\(0<b_i\le M_0\),
\[
   \Pr(|V_i|>\sqrt{(\log n)/8})\le 2 e^{-(\log n)/(16b_i)}
          \le (2b_i/M_0)n^{-1/(16M_0)} .
\]
The last bound follows since \(e^{-u/b}/b\) increases on \(0<b\le u\).
Summing costs \(O(d)\), even if the coordinate variances are very unequal.

For two independent draws of the conditioned shifts and permutations,
write the resulting means as \(v,w\) and the corresponding deficit
matrices as \(D_1,D_2\). Let \(L_1,L_2\) be the densities of
\(N(v,I-D_1)\) and \(N(w,I-D_2)\) relative to \(\gamma\).
Put \(C_j=I-D_j\). We have \(C_1^{-1}v=v\) and \(C_2^{-1}w=w\).
Completing the square in the Gaussian integral gives
\[
 \int L_1L_2\,d\gamma
    \le \det(I-D_1D_2)^{-1/2} e^{v^\mathsf T w}.
\]
Indeed \(T_0=C_1^{-1}+C_2^{-1}-I\ge I\). The determinant under
the square root is \(\det(C_1T_0C_2)=\det(I-D_1D_2)\), and the
exponent is
\[
 \big((v+w)^\mathsf T T_0^{-1}(v+w)-\|v\|^2-\|w\|^2\big)/2
 \le v^\mathsf T w .
\]

Condition on both shifts in their original coordinates. The relative
permutation is a uniform signed permutation. Cauchy–Schwarz, (2), and
(3) bound the expected density product, uniformly in the shifts, by
\(\exp(O(d^2/n+n^{-1/2}))\). Integration over both draws bounds one plus
the chi-squared divergence of the truncated mixture from \(\gamma\) by
the same quantity. Total variation is at most half the square root of
that divergence. Restoring the discarded shifts gives
\[
 d_{\rm TV}\ll d n^{-1/8}+d n^{-1/(16M_0)}
                   +\sqrt{\exp(O(d^2/n+n^{-1/2}))-1}.
\]
Since \(d=n^{o(1)}\), this proves the theorem, for example with the
nonoptimized exponent \(c=1/20000\). This asymptotic exponent gives
no finite noise specification at a particular engineering width.

## A finite error bound from the actual design

Suppose the decision uses \(k\) specified orthonormal linear
combinations of the recovered signal. The columns of an \(n\)-by-\(k\)
matrix \(U\) describe these combinations and must be chosen independently
of the scan assignment. For *any* invertible square sign design, put
\(a=\operatorname{tr}\Gamma/n\). This is the relative mean variance
returned by the [exact border calculation](short_border_signal_variance.md#computing-the-actual-noise-cost).
For each signal, the total-variation distance for these \(k\) outputs
is at most
\[
                      \min\{1,\sqrt{k(a-1)/8}\}.
\]
This bound also holds if the decision rule receives the signed
permutation along with these outputs, provided the benchmark receives
the same independent permutation. Thus \(a-1\le8\epsilon^2/k\)
certifies an additive risk tolerance \(\epsilon\) at the actual width.
Taking \(k=n\) gives a finite bound
for the whole signal. The asymptotic theorem above gains substantially
by averaging the full-dimensional distributions before comparing them.

To prove the bound, normalize the noise by \(\sqrt n/\sigma\). Given
\(P\), the two marginal covariances are \(A=U^\mathsf T P^\mathsf T
\Gamma P U\) and \(I_k\). The means agree. The sum of the two directed
Gaussian relative entropies is \(\operatorname{tr}(A+A^{-1}-2I_k)/2\).
Pinsker's inequality in both directions gives squared total variation
at most \(\operatorname{tr}(A+A^{-1}-2I_k)/8\).
The upper-left block of the inverse of a positive block matrix is the
inverse of its Schur complement, hence
\(A^{-1}\preceq U^\mathsf T P^\mathsf T\Gamma^{-1}P U\).
Averaging signed permutations sends any symmetric matrix \(F\) to
\((\operatorname{tr}F/n)I_n\). Here \(\operatorname{tr}\Gamma=na\)
and \(\operatorname{tr}\Gamma^{-1}=n\), since the design has unit
entries in absolute value. Averaging the squared bound and taking a
square root gives the claim, also for the joint law with \(P\).

### A fixed binary transform for prescribed outputs

Suppose an instrument will always report the same \(k\) linear
combinations, such as the outputs of a bank of filters. There is then
one assignment of signs and input labels that can be set at calibration
and used for every acquisition. With this assignment the **joint**
law of the \(k\) decoded outputs lies within
\[
             \min\{1,\sqrt{k(a-1)/8}\}
\]
of the ideal in total variation, at the same noise level and energy.
Here \(a=\operatorname{tr}(G^{-1})/n\) and \(G=M^{\mathsf T}M/n\).
The error bound is uniform over the input signal and the Gaussian noise
level. It covers every decision based on those outputs, including a
decision made after inspecting them. For linearly dependent filters,
use an orthonormal basis for their span. Recovering the original filter
outputs by a fixed linear map can only decrease total variation.

Here is a deterministic way to choose the assignment. Set
\(D=G+G^{-1}-2I\) and let \(T=UU^{\mathsf T}\) project onto the
readout subspace. Both matrices are positive semidefinite. For any
signed permutation \(P\), the Gaussian comparison just proved bounds
the squared error in total variation by
\(\operatorname{tr}(DPTP^{\mathsf T})/8\).
Write \((Pv)_i=s_i v_{\pi(i)}\). First pair the largest diagonal
entry of \(D\) with the smallest of \(T\), and so on. This makes
the diagonal contribution at most its average over all permutations,
\(\operatorname{tr}(D)\operatorname{tr}(T)/n=k(a-1)\).
Choose the signs in order. At row \(i\) the contribution of pairs
whose larger index is \(i\) is
\[
            2s_i\sum_{j<i} s_j D_{ij}T_{\pi(i),\pi(j)} .
\]
One of the two signs makes this nonpositive. Summing gives the stated
bound for the fixed assignment. Once the two matrices are available,
sorting and choosing the signs takes \(O(n^2)\) operations.

For the short-border design with a donor of order \(n-d\), we have
\(a-1=O(d/n)\). Thus a fixed binary transform gives vanishing error
on the entire prescribed readout whenever \(kd/n\to0\). In particular
our donors have \(d=n^{o(1)}\), so the result covers any prescribed
bank of rank at most \(n^{1-\epsilon}\), for every fixed
\(0<\epsilon<1\), at all sufficiently large integer widths. The
choice of transform can depend on the filters. At finite width the
displayed formula uses the actual design's mean variance. For example,
\(a\le1.0001\) suffices to put the joint error probability for any
event on eight prescribed outputs within one percentage point of ideal.
The function `fixed_readout_assignment(M, U)` returns a single assignment
and a numerical estimate of the sharper bound from its actual trace.
The implementation uses a dense factorization for calibration.
[Implementation](../code/short_border_signal.py) · [Checks against the decoded covariance](../tests/test_short_border_signal.py)

## Noise with a varying scale

The same bound holds when the noise level changes unpredictably between
acquisitions. Let the error in one scan be \(T Z\), where \(Z\) is a
standard Gaussian vector and the nonnegative random variable \(T\) is
independent of \(Z\) and of the scan. The ideal decoded observation is
then \(x+TZ/\sqrt n\). Condition on \(T\), apply the uniform bound
above, and average. This allows any distribution of \(T\), including
the Gaussian scale mixtures that give multivariate Student noise.
Bounded-loss decisions require no moment assumptions on \(T\).

White covariance alone gives a different conclusion. Take read noise
uniform on the sphere of radius \(\sigma\sqrt n\), so its covariance
is \(\sigma^2 I\). At signal zero the ideal decoded vector has norm
exactly \(\sigma\). For a fixed nonorthogonal square design, ordinary
inversion gives that norm only if a nonconstant quadratic form on the
noise sphere takes one specified value. Its level set has spherical
measure zero. Randomly permuting and reversing input signs preserves
the decoded norm. Thus the ideal and decoded laws have total variation
one for this noise model, even with the same covariance in the readout.

## Running one acquisition

Given a verified sign Hadamard donor of order \(h<n\) and an input of
length \(n\), the following code uses the short border and its block
inverse. The same scan object supplies the signs for acquisition and
the permutation for decoding.

~~~python
from theory.code.short_border_signal import build_short_border

design = build_short_border(donor, len(x) - len(donor))
scan = design.randomized_scan()
y = scan.encode(x) + read_noise        # one measurement per row
x_hat = scan.decode(y)
~~~

For a physical scan, use each row returned by the mask method of the
scan object to obtain the corresponding measurement. Reuse the design
and draw a fresh scan object for an independent repetition. The
constructor verifies the border and reports exhaustion of its finite
retry budget. Its exact rational attribute
\(\texttt{design.relative\_mean\_variance}\) gives \(a\) for the
finite bound above. The statistical result concerns the returned vector
once a suitable design has been obtained. [Implementation](../code/short_border_signal.py) ·
[Independent checks against dense inverses](../tests/test_short_border_signal.py)
