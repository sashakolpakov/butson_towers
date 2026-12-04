# A tight cut can prevent a fixed-margin diffusion from reaching the bits

Let \(m\ge2\), \(v=4m-1\), and \(r=2m-1\). Work in
\([0,1]^{v\times v}\) with all row and column sums equal to \(r\).
Suppose every pair of distinct rows has intersection
\((XX^T)_{ij}\ge m-1\). This condition alone can prevent a matrix
martingale from reaching any binary point, even from a point strictly
inside the cube. With both row and column inequalities strict there
are starts from which the probability of ever reaching the bits
is arbitrarily small. These statements hold at every \(m\ge2\).

## The cut identity

Split the row labels into nonempty sets \(A,B\) of sizes \(a,b\). Let
\[
 u=\frac{\mathbf1_A-(a/v)\mathbf1}{\sqrt{ab/v}},\qquad
 s=X^T\mathbf1_A,\qquad z=X^Tu .
\]
The entries of \(s\) are the column sums over \(A\). Since every
column sums to \(r\), the sum of the row-intersection excesses across
the cut is
\[
 S_A(X)=\sum_{i\in A,j\in B}\bigl((XX^T)_{ij}-(m-1)\bigr)
       =r^2a-(m-1)ab-\|s\|_2^2
       =\frac{ab}{v}\bigl(m-\|z\|_2^2\bigr).
\]
The last equality uses \(s=(ar/v)\mathbf1+\sqrt{ab/v}\,z\),
\(z\perp\mathbf1\), and \(r^2/v=m-1+m/v\). In particular the lower
bound on intersections caps \(\|z\|_2^2\) at \(m\). Equivalently,
\(mI+(m-1)J-XX^T\) is the graph Laplacian with off-diagonal
edge weights \((XX^T)_{ij}-(m-1)\). The formula is its quadratic
form on the normalized cut vector.

For a bounded matrix martingale starting at deterministic \(X_0\),
the image \(z_t\) is a bounded vector martingale. At any bounded
stopping time \(\tau\),
\[
     \mathbb E\|z_\tau-z_0\|_2^2
       =\mathbb E\|z_\tau\|_2^2-\|z_0\|_2^2
       \le \beta_0,\qquad \beta_0=m-\|z_0\|_2^2.
\]
This holds for arbitrary correlations between the noise directions.
If the cut starts tight, the whole vector \(s_t\) stays fixed.
If the endpoint is binary, \(s_\tau\) must have integer coordinates.
Define
\[
         D_0^2=\frac{v}{ab}\operatorname{dist}(s_0,\mathbb Z^v)^2 .
\]
For continuous paths with \(D_0>0\), the probability of ever reaching
a binary matrix is at most \(\beta_0/D_0^2\). Stop at the first binary
point or a deterministic time \(T\), whichever comes first, and then
let \(T\) increase. The same bound applies to a binary limit by
bounded martingale convergence. Under the row lower bounds, every
binary point reached gives a Hadamard design because in each binary
row the excesses over its other rows are nonnegative and sum to
\(r-\|X_i\|_2^2=0\).

## An obstruction at every order

Use the same split on both axes, with \(a=r\), \(b=2m\), and set
\[
   P=\operatorname{diag}(J_a/a,J_b/b)-J_v/v=uu^T,\qquad
   X_\rho=(r/v)J_v+\rho P,\qquad |\rho|\le\sqrt m .
\]
The margins are exact. All entries are strictly inside the cube,
since \(\sqrt m\,b<a^2\) and \(\|P\|_{\max}=b/(av)\).
Both Grams equal \((m-1+m/v)J_v+\rho^2P\). Every cross-group
excess is \((m-\rho^2)/v\), and all within-group excesses are positive.
The normalized cut slack is exactly \(\beta_0=m-\rho^2\).

For \(0\le\rho\le\sqrt m\), the initial column totals over \(A\)
have value \(s_B=a(r-\rho)/v\) on \(B\) and \(s_A=s_B+\rho\) on
\(A\). Since \(2a=v-1\),
\[
       s_A+s_B=r-(r-\rho)/v,\qquad
       \operatorname{dist}(s_A+s_B,\mathbb Z)=(r-\rho)/v .
\]
The two individual distances to integers sum to at least this last
quantity. Weighted Cauchy therefore gives
\(D_0^2\ge((r-\rho)/v)^2\).
At \(\rho=\sqrt m\), the cut is tight and its nonintegral totals
are frozen. In fact every attainable state satisfies
\[
 \sum_{ij}\min(X_{ij},1-X_{ij})
     \ \ge\ \sum_j\operatorname{dist}(s_0(j),\mathbb Z)
     \ \ge\ a(r-\sqrt m)/v .
\]
Thus even the total distance to the bits stays of order at least
\(v\), outside the [trace finishing window](fractional_energy_gap.md).
For \(\rho^2=m-\epsilon\), \(0<\epsilon<m\), all the initial
inequalities on both axes are strict, but
\[
       \Pr(\text{ever binary})\le
       \epsilon\left(\frac{v}{r-\rho}\right)^2
       =(4+o(1))\epsilon
\]
as \(m\to\infty\), uniformly in this range.

A tight cut can still permit substantial noise. For large \(m\),
place \(\lfloor a/2\rfloor\) checkerboard rectangles in \(A\times A\)
with pairwise disjoint row labels and pairwise disjoint column labels.
On each rectangle add independent scalar Brownian motion times its
alternating sign pattern, stopping each coefficient at \(\pm1/8\).
The linear Gram variations vanish since \(X_{\sqrt m}\) is constant
on each block. The quadratic cross terms between distinct rectangles
also vanish. The only decreases in off-diagonal intersections are at
most \(2(1/8)^2\) inside a group with initial excess \(m/a\).
The initial entries are \(1/2+O(m^{-1/2})\), so the cube is preserved.
This martingale accumulates expected squared Frobenius displacement
of order \(v\) before all coefficients stop, while the obstruction
persists.

## Paying for a change in the cut totals

Allow a fixed-margin semimartingale \(X=X_0+M+K\) with martingale
part \(M\) and finite-variation drift \(K\), both initially zero.
At a stopping time \(\tau\) assume \(\mathbb E M_\tau=0\) and
\(\mathbb E\operatorname{Var}_F(K;[0,\tau])<\infty\), where the
variation uses the Frobenius norm. Write
\(\eta_\tau=(\|z_\tau\|_2^2-m)_+\) for excess beyond the cut cap.
If \(p\) is the probability of a binary output at \(\tau\), expanding
the squared displacement gives
\[
 \begin{aligned}
  pD_0^2
  &\le \beta_0+\mathbb E\eta_\tau
       -2\langle z_0,\mathbb E K_\tau^T u\rangle\\
  &\le \beta_0+\mathbb E\eta_\tau+
       2\|z_0\|_2\,\mathbb E\operatorname{Var}_F(K;[0,\tau]).
 \end{aligned}
\]
The first-hit application uses the same stopping convention as above
whenever the stated integrability holds. A uniform allowance
\((XX^T)_{ij}\ge m-1-\delta\) across the cut gives
\(\eta_\tau\le v\delta\). If the desired binary outputs are Hadamard
designs, \(\eta_\tau=0\) on those outputs. An earlier excursion that
returns inside the cap does not enter this endpoint inequality. From
the tight example, a success probability bounded below by a positive
constant therefore requires expected drift variation
\(\Omega(m^{-1/2})\) under the original cut cap, or expected cut
excess \(\Omega(1)\) in the absence of drift.

The available slack is an attainable variance budget. Starting at
\(X_{\sqrt m}\), reduce its scalar parameter to
\(\rho=\sqrt{m-\epsilon}\). This creates normalized slack \(\epsilon\)
at Frobenius drift cost \(\sqrt m-\rho=\epsilon/(\sqrt m+\rho)\).
That cost is minimal for reducing the length of this cut image to
\(\rho\), by the triangle inequality. Now let the parameter move
as one-dimensional Brownian motion from \(\rho\) up to its first
exit from \((-\sqrt m,\sqrt m)\), using \(X_{\rho_t}\) throughout.
The margins, cube and both intersection bounds hold on this entire
segment. The terminal cut image has squared length \(m\), so its
expected squared displacement equals all \(\epsilon\) units of
slack. This last motion uses the dense direction \(P\). It demonstrates
sharp use of the variance budget without supplying a binary endpoint.

## Many tight cuts increase the required drift

At every sufficiently large \(m\), the probability bound can tend
to zero even with a fixed positive normalized slack. Choose the even
integer \(a\) nearest to \(5\sqrt m\), put \(k=\lfloor v/a\rfloor\),
and partition the labels on each axis identically into \(k-1\) groups
of size \(a\) and a last group of size in \([a,2a)\). Let
\[
 P=\sum_{\ell=1}^k
 \frac{\mathbf1_{A_\ell}\mathbf1_{A_\ell}^T}{|A_\ell|}-J_v/v,
 \qquad X_0=(r/v)J_v+\rho P,\qquad \rho^2=m-\epsilon ,
\]
where \(\rho\ge0\) and \(0\le\epsilon\le\sqrt m\).
This rank-\((k-1)\) contrast projection has maximum entry at most
\(1/a\). The cube constraints are strict and both Grams give
cross-group excess \(\epsilon/v\). Within groups the excess is
larger. Write \(Q=I-J_v/v\) and \(e_\ell=\mathbf1_{A_\ell}/
\sqrt{|A_\ell|}\). These disjoint unit vectors satisfy
\(\sum_\ell(Qe_\ell)(Qe_\ell)^T=P\).

Consider an ordinary group of size \(a\). In every exterior column
its mass equals
\[
        s_*=\frac{a(r-\rho)}v
            =\frac a2-\frac{a(\rho+1/2)}v.
\]
The first term is an integer and the second tends to \(5/4\)
uniformly in the stated range. In particular
\(\operatorname{dist}(s_*,\mathbb Z)\ge1/8\) eventually.
For a binary outcome \(G\) with the required margins, each such
group contributes at least \((v-a)/(64a)\) to
\(\|(G-X_0)^TQe_\ell\|_2^2\). Summing over the \(k-1\) ordinary
groups yields \(\|P(G-X_0)\|_F^2\ge c k^2\) for an absolute \(c>0\).

Under the row lower barrier the Laplacian identity bounds all
contrast singular values by \(\sqrt m\). Since \(PX_0=\rho P\),
the same displacement expansion at a stopping time now gives
\[
    c p k^2
    \le (k-1)\epsilon
       -2\langle \rho P,\mathbb E K_\tau\rangle_F .
\]
In particular every martingale has binary hitting probability
\(O(\epsilon/\sqrt m)\). Taking \(\epsilon=1\) gives strict initial
inequalities on both axes and probability \(O(m^{-1/2})\). For
\(\epsilon=o(\sqrt m)\), a success probability bounded away from zero
requires expected Frobenius drift variation \(\Omega(m^{1/4})\),
since \(\|\rho P\|_F=\rho\sqrt{k-1}\) and \(k\asymp\sqrt m\).
If the row lower barrier is relaxed by \(\delta\) at every edge, the
right side gains at most \((k-1)v\delta\). This follows either by
summing the cut bounds or by adding the complete-graph Laplacian
with edge weight \(\delta\). For \(\epsilon=o(\sqrt m)\), a
drift-free process with \(\delta=o(m^{-1/2})\) still has vanishing
hit probability from these starts.

At \(\epsilon=0\) all group masses remain frozen. Summing their
distances to integers over the exterior columns of the ordinary
groups gives total entrywise distance to the bits
\(\sum_{ij}\min(X_{ij},1-X_{ij})\ge(k-1)(v-a)/8=\Omega(m^{3/2})\)
at every time.

## The initial cut budgets of the near-sign isometric start

The [all-order fractional start](approximate_packet_energy.md#a-fixed-margin-fractional-starting-point-with-equal-singular-values)
has a different cut profile. More generally, suppose
\(X_0=(r/v)J+sO\), where \(O\) is an isometry on the contrasts and
zero on constants. Write \(u_*=m-s^2\). If \(u_*\to\infty\) and
\(\delta=\max_{ij}\min(X_{0,ij},1-X_{0,ij})=o(1)\), then uniformly
over all nontrivial row cuts and column cuts,
\[
              \beta_0=u_*,\qquad D_0^2\le(1/2+o(1))u_* .
\]
For the explicit near-sign start one may ensure \(u_*\to\infty\)
by an additional scalar contraction of order \(n^{-1/2}\) towards
the constant matrix if needed.

Use the smaller side of the cut, \(a\le b\); its complementary
column totals sum with its own to the integer \(r\), so the lattice
distance is the same. Every row has
\(\sum_j X_{0,ij}(1-X_{0,ij})=(1-1/v)u_*\). Its sum of distances
to the nearest bits is at most this quantity divided by \(1-\delta\).
For each column, the distance of the cut total to the integers is
at most the sum of its individual distances and is at most \(1/2\).
Thus \(D_0^2/u_*\le(v-1)/(2b(1-\delta))\), giving the claim for
\(a\le v/\sqrt{u_*}\). For larger \(a\) use the elementary bound
\(D_0^2/u_*\le v^2/(4abu_*)=O(u_*^{-1/2})\).
The initial variance allowance therefore suffices for every
individual lattice-distance test above. Whether a process can retain
enough allowance on all cuts until binary capture remains open.
