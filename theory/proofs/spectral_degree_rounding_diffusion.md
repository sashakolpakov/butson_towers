# Spectral error when rounding a matrix with prescribed margins

Let \(x\in[0,1]^{v\times v}\) have integer row and column sums. Write
\[
 b=\max_{\text{row or column }L}\sum_{e\in L}x_e(1-x_e).
\]
On each row and column prescribe up to \(k\) linear forms, each with
coefficients of absolute value at most one on that line. Put \(D=4(k+2)\).
There is a continuous bounded martingale \(X\), starting at \(x\) and
ending at a binary matrix \(G\), with the following properties.

- Every margin stays fixed, and a cell stays fixed once it reaches zero
  or one. In particular \(\mathbb E G=x\).
- A prescribed form stays at its initial value while its line has at least
  \(D\) fractional cells. Its deviation at any later time is at most \(D-1\).
- For \(0<\eta<1\), with probability at least \(1-\eta\),
  \[
     \sup_{t\ge0}\|X_t-x\|_{\rm op}
          \le C\bigl(\sqrt{b\log(2v/\eta)}+\log(2v/\eta)\bigr)
  \]
  for an absolute \(C\). The process finishes in \(O(\log(2v/\eta))\)
  units of its diffusion time on the same event.

The spectral bound is independent of the number of protected forms. Thus
\(b\le v^{1/2+o(1)}\) gives spectral error
\(v^{1/4+o(1)}\) with polynomially small failure probability. Exact
orthogonality of the resulting sign rows requires an additional argument.

## One variable per path

Fix a nearest bit \(g^0_e\) to each initial entry. On each line also
protect the affine function \(\sum_{e\in L}|X_e-g^0_e|\) by the same
degree rule. It starts at most \(2b\) since
\(\min(u,1-u)\le2u(1-u)\). After a line drops below \(D\), only its
remaining fractional cells can move and each can change by at most one.
At every time, on every line,
\[
       \sum_{e\in L}X_e(1-X_e)
       \le\sum_{e\in L}|X_e-g^0_e|\le 2b+D-1.                  \tag{1}
\]
The same argument gives the deterministic bound on each prescribed form.

Use the bipartite graph whose edges are the fractional cells. No vertex
has degree one, since the remaining margin after removing integral
cells is an integer. At degree two the two entries sum to one. Split
the edges into maximal paths through degree-two vertices, with endpoints
of degree at least three. A path may return to its starting vertex.
An entire component of degree two is a single even cycle. Every edge is
in one such path or cycle. In each piece choose a coordinate \(z_\pi\)
equal to one of its entries. All entries on the piece are alternately
\(z_\pi\) and \(1-z_\pi\). Thus a displacement \(dz_\pi\) changes the
matrix by \(A_\pi dz_\pi\), where \(A_\pi\) has alternating entries
\(\pm1\) on the piece and is zero elsewhere.

For the \(m\) live pieces, let \(A\) give the constraints on their
increments. Include the margin at every branching vertex, and the \(k\)
forms and nearest-bit cost at every vertex of degree at least \(D\).
Degree-two margins already hold. A branching vertex of degree \(d<D\)
supplies one constraint, at most \(d/3\). At \(d\ge D\) it supplies at
most \(k+2\le d/4\). The branching degrees sum to at most \(2m\), by
counting endpoints with multiplicity. Hence \(\operatorname{rank}A\le2m/3\).

For each such graph choose a constant covariance \(U\) satisfying
\[
  U\succeq0,\qquad AU=0,\qquad U_{\pi\pi}\le1,\qquad
  \operatorname{tr}U\ge m/6,\qquad U\preceq6\operatorname{diag}(U).
                                                               \tag{2}
\]
The Bansal–Garg theorem gives this covariance. In its original
notation the independent constraint count is at most \(2m/3\) and
\(\beta=1/6<1-2/3\), giving trace at least
\((1-2/3-1/6)m\). Equivalently, in the subspace formulation take
\(G=\ker A\), \(\dim G/m\ge1/3\), \(\zeta=1/6\) and multiplier \(6\).
[Bansal and Garg, Theorem 6](https://arxiv.org/pdf/1611.01805#page=6) ·
[Bansal, Theorem 2.5](https://theoryofcomputing.org/articles/v020a006/v020a006.pdf#page=10)

Run \(dz=U^{1/2}dB\) until a path reaches an endpoint. The range of
\(U^{1/2}\) lies in \(\ker A\), so the constraints hold exactly. Freeze every cell that
has reached a bit and recompute the graph. At least one cell freezes
at each change, so there are at most \(v^2\) changes. Choices of path
orientation and \(U\) can be fixed for each of the finitely many graphs
in advance. Each piece of the process is thus stopped Brownian motion
with constant covariance. An old path disappears or becomes part of
a single new piece as branching degrees fall. It cannot split.
Reversing a coordinate replaces \(z\) by \(1-z\). After completion
keep \(X\) fixed.

## Completion time

For \(\Phi=\sum_\pi z_\pi(1-z_\pi)\) we have \(\Phi\le m/4\). Its
drift between graph changes is \(-\operatorname{tr}U\le-m/6\).
At a merger the old terms involved equal the new term, so their
replacement cannot increase \(\Phi\). Removed endpoint terms are
zero. It follows that \(\Phi_t+\int_0^t m(u)\,du/6\) and
\(e^{2t/3}\Phi_t\) are supermartingales on bounded time intervals.
Since \(m\) is nonincreasing,
\[
  \mathbb E\Phi_t\le (v^2/4)e^{-2t/3},\qquad
  \mathbb E m(t+1)\le\int_t^{t+1}\mathbb E m(u)\,du
      \le6\mathbb E\Phi_t .
\]
At \(T=1+\tfrac32\log(3v^2/\eta)\), the probability of any unfinished
cell is therefore at most \(\eta/2\). In particular \(G\) is reached
almost surely, and bounded martingale convergence gives \(\mathbb EG=x\).

## Spectral error along the path

Order the \(2v\) lines as rows followed by columns. Let \(R\) be the
diagonal matrix with \(R_{LL}=\sum_{e\in L}X_e(1-X_e)\), so
\(R\succeq0\) and \(R_0\preceq bI\). Write
\[
 dR=dM-V\,dt,\qquad V_{LL}=\sum_{e\in L\ \mathrm{live}}
                                      U_{\pi(e),\pi(e)} ,
\]
where \(V\) and the martingale \(M\) are diagonal and \(\pi(e)\)
contains \(e\). This is Itô's formula on each fixed graph.

For a matrix semimartingale with symmetric noise coefficients \(N_a\)
write \(\mathcal Q=\sum_aN_a^2\) for its matrix bracket density. Put
\[
  Y=\mathcal D(X-x),\qquad
  \mathcal D(B)=\begin{pmatrix}0&B\\B^T&0\end{pmatrix}.
\]
We claim \(\mathcal Q(Y)\preceq12V\) and
\(\mathcal Q(M)\preceq12V\). Indeed, (2) gives
\(\mathcal Q(Y)\preceq6\sum_\pi U_{\pi\pi}\mathcal D(A_\pi)^2\)
by testing the Gram matrix of the vectors \(\mathcal D(A_\pi)u\).
Each path uses at most two cells per line. Cauchy–Schwarz at each
column gives, for row coefficients \(w\),
\[
 \sum_\pi U_{\pi\pi}\|A_\pi^T w\|^2
        \le 2\sum_i w_i^2 V_{ii}.
\]
The transpose gives the corresponding column bound, proving the first
claim. For the second, the coefficient of \(dz_\pi\) in \(dM_{LL}\)
is a sum of at most two terms \(\pm(1-2X_e)\) over \(e\in L\cap\pi\).
Its square is at most \(2|L\cap\pi|\). Using (2) once more bounds the
scalar bracket density by \(12V_{LL}\). Since \(M\) is diagonal, these
scalar bounds give the asserted matrix bound.

Fix \(0<\theta\le1/24\) and let \(H=\theta Y+24\theta^2R\).
Its drift is \(-24\theta^2V\). By
\((S+T)^2\preceq2S^2+2T^2\) for symmetric matrices,
\[
 \mathcal Q(H)\preceq24\theta^2(1+24^2\theta^2)V
                  \preceq48\theta^2V.
\]
Thus \(\operatorname{tr}e^H\) is a nonnegative supermartingale.
Indeed,
\(D^2\operatorname{tr}\exp(H)[B,B]\le\operatorname{tr}(e^HB^2)\),
since \(\int_0^1e^{(1-t)a+tc}\,dt\le(e^a+e^c)/2\) in an eigenbasis.
In Itô's formula the drift term therefore offsets the second derivative.
Both \(Y\) and \(R\) are continuous at every change of graph.

The initial trace is at most \(2v e^{24\theta^2 b}\). At the first
time \(\|X-x\|_{\rm op}=u\), the largest eigenvalue of \(Y\) is \(u\).
Positive semidefiniteness of \(R\) then gives \(\operatorname{tr}e^H
\ge e^{\theta u}\). Stopping first on bounded time intervals and taking
their union gives, for \(b>0\) and \(u>0\),
\[
  \Pr\!\left(\sup_{t\ge0}\|X_t-x\|_{\rm op}\ge u\right)
  \le 2v\exp\!\left[-\min\!\left\{\frac{u^2}{96b},\frac{u}{48}\right\}\right].
\]
Here \(\theta=\min\{u/(48b),1/24\}\). For \(b=0\) the initial square
is already binary. Taking \(u=\max\{\sqrt{96b\log(4v/\eta)},
48\log(4v/\eta)\}\) and combining this tail with the clock estimate
proves the stated joint guarantee.
