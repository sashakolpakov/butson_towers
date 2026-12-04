# A scalar stopping test at every sufficiently large order

Write \(n=4m\), \(v=n-1\), \(h=v-1\), \(\mu=(2m-1)/v\) and
\(Q=I-J/v\). The state \(x\) is a real \(v\)-square in the unit cube
with all margins \(2m-1\). Set \(Y=x-\mu J\) and let \(S=YY^T\)
on the \(h\)-dimensional space perpendicular to the constant vector.
The mean row deficit is
\[
 b(x)=\frac1v\sum_{ij}x_{ij}(1-x_{ij}).
\]
It is also the mean column deficit. At every sufficiently large
multiple of four a controlled diffusion can start from an explicit
interior point with \(b(x_0)\le n^{1/2+o(1)}\). Throughout this
diffusion every row and every column deficit differs from \(b(x)\)
by at most \(n^{-5}\). A deficit of at most \(11/20\) on one line
suffices for exact nearest-bit rounding by the half-grid intersection
argument. The estimates below give the simpler threshold near \(1/2\)
directly. A separate control keeps the Grams exactly scalar and gives
a prescribed rate of decrease until enough entries reach zero or one.
For the dynamics defined in this note the hitting probability remains
unknown. For the separate prescribed-rate martingale, a positive crop
gives an exponentially small upper bound before its contact stop.
[Half-grid intersection argument](half_grid_row_intersections.md) ·
[Diffusion with prescribed rate](isotropic_tangent_noise.md) ·
[Rounding probability for that martingale](crop_diffusion_rounding_probability.md)

## Keeping the row and column Grams close to scalar

Let \(E=\|S-mI_h\|_F^2\). For positive definite \(S\) use
\[
 B=(\operatorname{tr}S)(\operatorname{tr}S^{-1})-h^2,\qquad
 F=E+n^{16} B .
\]
Here and below the traces and inverses act only on the contrast space.
If the eigenvalues are \(\lambda_i\), then
\[
 B=\sum_{i<j}\frac{(\lambda_i-\lambda_j)^2}{\lambda_i\lambda_j}.
\]
The [fractional starting construction](approximate_packet_energy.md#a-fixed-margin-fractional-starting-point-with-equal-singular-values)
gives \(S(x_0)=t^2mI_h\) with \(1-t\le n^{-1/2+o(1)}\).
Thus \(B(x_0)=0\) and
\(F_0=hm^2(1-t^2)^2\le n^{2+o(1)}\). The diffusion stays in
\(F\le F_0\). There \(B\le n^{-14+o(1)}\) and
\(m(1-O(1-t))\le\bar\lambda\le m\), where
\(\bar\lambda=\operatorname{tr}S/h\). The lower bound follows from
\(E\ge h(m-\bar\lambda)^2\), the upper one from the prescribed margins
and the unit cube. The smallest and largest eigenvalues have ratio
tending to one by the formula for \(B\). In particular all eigenvalues
lie in \([m/2,2m]\) for large \(n\); singular matrices are separated
from the entire sublevel.

Since \(\sum_{i<j}(\lambda_i-\lambda_j)^2
=h\sum_i(\lambda_i-\bar\lambda)^2\), both full Grams satisfy
\[
 \|YY^T-\bar\lambda Q\|_F
 =\|Y^TY-\bar\lambda Q\|_F
 \le \lambda_{\max}\sqrt{B/h}\le n^{-5}.                         \tag{1}
\]
No statistical independence of rows, columns or times is used.

## Rounding from one scalar

Let \(u=m-\bar\lambda\), so \(b=hu/v\). The row design defect is
\(D=xx^T-mI-(m-1)J=YY^T-mQ\). Its diagonal entries are minus the
individual row deficits. Thus (1) gives
\[
 |{-D_{ii}}-b|\le n^{-5},\qquad
 |D_{ij}-u/v|\le n^{-5}\quad(i\ne j),
\]
and likewise on the columns. At \(b\le 1/2-n^{-4}\) every row and
column needs strictly less than one in total nearest-bit rounding
distance, by \(\min(a,1-a)\le2a(1-a)\). Its integer margin is
unchanged. This argument applies to every choice at ties, so there
is no tie.

For two different rows, the change in their intersection is at most
half the sum of their row rounding distances. Indeed each error row
sums to zero and a vector with entries in \([0,1]\) pairs with it
in absolute value to at most half of its entrywise absolute sum.
The rounded intersection is therefore greater than
\(m-2\), using \(D_{ij}\ge-n^{-5}\) and the bound on each row
deficit. It is an integer and hence at least \(m-1\). Its average
over all row pairs is exactly \(m-1\) by the fixed binary column
margins. All intersections are therefore correct. Bordering the
signed rounding gives an ordinary Hadamard matrix of order \(n\).
The test using one line follows from (1). Equivalently, an energy
bound \(E\le(1/4-\delta)n\) with any fixed \(0<\delta<1/4\)
also suffices throughout this process for large \(n\), since
\(b^2\le hE/v^2\).

### When a line has deficit exactly one half

In fact, a line deficit at most \(1/2+10^{-8}/n^2\) suffices to
recover a Hadamard matrix for all sufficiently large orders. The
rounding at this boundary may involve alternating choices around
even cycles. By (1), the deficit of every line is at most
\(1/2+\xi\), where \(\xi=10^{-7}/n^2\). We may assume
\(b\ge1/4\), since the preceding nearest-rounding test handles the
smaller means.

For an entry let \(d=\min(x_{ij},1-x_{ij})\) and \(s=1/2-d\).
Put \(a=1/(1000n)\). We will mark all cells with \(s\le T\) at a
single cutoff \(T\in[a,2a]\) for which no line has exactly one mark.
Three cells with \(d>1/4\) cannot occur on a single line, since their
combined deficit would exceed \(9/16\).

Consider a line whose closest cell to a tie has \(s_1\le2a\).
Its total nearest rounding distance \(l\) is at least \(1-2s_1\):
the sum of the other cells has distance \(1/2-s_1\) from an
integer by the exact margin, and rounding those cells costs at
least that distance. Hence
\[
        e=\sum d(1-2d)=2\sum d(1-d)-l\le2(\xi+s_1).
\]
The total rounding distance of cells with \(d\le1/4\) is at most
\(2e\). Thus there is a second cell with \(d>1/4\), since
otherwise \(l\le1/2+2e<1-2s_1\). Its distance \(s_2\) from a tie
is at most \(2e\le9a\) for large \(n\), using \(2ds_2\le e\)
at that cell. If \(T_0\) denotes the total rounding distance of all
other cells, their deficit budget gives
\[
 T_0\le 2(\xi+s_1^2+s_2^2).
\]
The two close cells have sum \(1\pm s_1\pm s_2\), at distance at
least \(s_2-s_1\) from an integer. The other entries must absorb
that distance, so \(s_2-s_1\le T_0\le 2\xi+170a^2\).
Only the interval between these two distances can give a single
mark on the line. All \(2v\) lines together therefore exclude length
at most \(2v(2\xi+170a^2)<a\). Take a remaining cutoff, avoiding
endpoints.

The marked cells form disjoint even cycles in the bipartite graph
of rows and columns. Round all unmarked entries to nearest bits.
An unmarked line has \(\sum d(1-d)\ge(1/2+a)l\), hence \(l<1\)
and its margin is correct. On a marked line both marked values have
distance at most \(2a\) from a half, and the remaining rounding distance
is at most \(2\xi+16a^2\). The integer margin therefore requires
exactly one of the marked bits to be one. Alternating the bits
around each cycle meets all these requirements. The maximum row
and column rounding distance in the result is at most
\(1+4a+2\xi+16a^2\). For distinct rows the unrounded intersection
is at least \(m-1+b/h-n^{-5}\). Since \(b/h\ge1/(4h)\) exceeds
\(4a+2\xi+16a^2+n^{-5}\), each rounded intersection is strictly
greater than \(m-2\). Their common required value follows by the
integer average argument above.

In particular, a line containing at most two fractional entries
has deficit at most \(1/2\). If such a line occurs at an accumulation
point, a finite-time state already satisfies the slightly larger
cutoff, by continuity. A trajectory that never yields the certificate
must therefore retain at least three fractional entries on every
row and every column at all its accumulation points. In particular
the smallest face containing any such point has dimension at least
\(v+1=n\). Indeed its bipartite graph of fractional cells then has
\(2v\) vertices, at least \(3v\) edges, and \(k\ge1\) components.
The zero-margin variations on those edges form the cycle space,
of dimension \(\#\text{edges}-2v+k\). Reaching a face of dimension
at most \(n-1\), even in the limit, is sufficient for recovery.

For any almost surely finite observation time, let \(b_I\) be the
deficit of a chosen line, possibly selected using the observed
matrix. The decoder then succeeds with probability at least
\(1-2\mathbb E b_I\), by Markov's inequality. In particular a mean
deficit below one half on just that line would prove existence at
the prescribed order.

## The continuous dynamics and its limiting points

Use the [controlled Brownian excursions](angular_face_diffusion.md#iterating-the-face-test-in-continuous-time)
with gradient and Hessian of \(F\). At each departure compare a short
step along the projected gradient with the directions of negative
curvature obtained by fixing successively more of the coordinates
closest to their bounds. The chosen chord has nonincreasing \(F\) as a
function of distance along it. Along that chord the process follows the
absolute value of a scalar Brownian motion up to the exit rule in the
linked construction. Its objective can fluctuate during an excursion
and stays below or at its departure value.

For the derivative estimates one can take a Frobenius neighborhood of
radius \(\sqrt m/10\) about the sublevel in the margin space. On it
the smallest singular value of \(Y\) is at least
\((1/\sqrt 2-1/10)\sqrt m\). The gradient, Hessian and third
derivative are bounded there by polynomials in \(n\): differentiate
the traces using \(dS^{-1}=-S^{-1}(dS)S^{-1}\), and use the two
singular value bounds. Cap each candidate displacement at this radius.
For the projection this is achieved by decreasing its step parameter
so that the parameter times the gradient bound is at most the radius.
The descent and finite-tolerance stopping estimates of the excursion
proof then apply with these derivative bounds. The compact sublevel
contains the path and its accumulation points at every time.

Every accumulation point is first-order stationary for \(F\) with
nonnegative Hessian along its face. To justify the claim between
departures, no feasible nonconstant straight segment in the sublevel
can have constant \(F\). Along \(Y+rV\), \(F\) is rational in \(r\).
If constant on an interval it is identically constant wherever its
denominator is nonzero. For arbitrarily large real \(r\) the matrix
is nonsingular (its determinant polynomial is nonzero at the start),
\(B\ge0\), and the quartic in \(E\) has positive leading coefficient
\(\|VV^T\|_F^2\). This gives the required contradiction.

At such a stationary point with \(E>0\) there are at least \(n-3\)
entries equal to zero or one. Indeed the spectral derivative in the
\(i\)-th eigendirection is
\[
 c_i=2(\lambda_i-m)+n^{16}
       (\operatorname{tr}S^{-1}-\operatorname{tr}S/\lambda_i^2).
\]
With the two traces held at their current values this is strictly
increasing in \(\lambda_i\). Hence the full gradient vanishes only if
all eigenvalues coincide, in which case it vanishes only at \(m\).
The center of the polytope is strictly interior, and pairing the
nonzero gradient with the chord toward it must give a strictly positive
derivative at a stationary point. Although the center is singular,
every sufficiently short chord toward any feasible point is
nonsingular. Consequently \(\sum_i c_i\lambda_i<0\). For the
angular directions \(Z=YK\), \(K^T=-K\), the first-order Gram
change vanishes. The coefficient of the squared step is the sum of
\((c_i\lambda_i+c_j\lambda_j)K_{ij}^2\) in right singular coordinates.
The \(h-1\) edge-disjoint perfect matchings on the even number \(h\)
of labels each contain a negative pair. With fewer than \(h-1\)
pinned cells some negative direction vanishes on all pins, contradicting
the face Hessian condition. This reasoning needs no condition
\(E(x_0)<m^2\). A binary point of positive energy also fails the
stationarity test: along the chord that scales \(Y\) toward zero,
\(B\) is constant and the initial energy derivative is \(-4E\), since
a binary point has \(\operatorname{tr}S=hm\).

The objective controlled along these excursions is \(F\). A proof that
the mean deficit reaches the rounding region at every sufficiently
large order is still missing.
