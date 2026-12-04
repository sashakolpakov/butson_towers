# A fixed-margin diffusion that keeps every overlap above its target

For each sufficiently large \(n=4m\) there is a continuous bounded
matrix martingale starting at the constant fixed-margin core. By
its first boundary hit, order \(n^2\) entries are exactly zero or one.
Every pair of distinct rows and every pair of distinct columns has
intersection strictly greater than \(m-1\) throughout. At this
stopping time the total fractional variance
\[
 B(X)=\sum_{ij}X_{ij}(1-X_{ij})
\]
has fallen from order \(n^2\) to \((1+o(1))nd/2=n^{1+o(1)}\), where
\(h=n-d\) is an exact Hadamard order. One may take \(d\to\infty\) with
\(d=(\log n)^{o(1)}\). The remaining variance is concentrated in
two rectangles adjoining the old core. Reducing their variance by any
fixed fraction under the spectral cap requires reopening order \(nd\)
of the cells that just reached a wall. A drift can do this at expected
Frobenius cost of order \(d\).

## The first passage

Put \(v=n-1,\ k=n/2-1,\ \mu=k/v,\ b=m/v\). Use the analogous
subscripts \(h\) for the old order; in particular \(v_h=h-1\).
Put \(L=\lceil 2^{2^{K\sqrt{\log_2\log_2\log_2(16n)}}}\rceil\)
for a sufficiently large absolute \(K\).
Then \(L\to\infty\) and \(L=(\log n)^{o(1)}\).
Applying the nearby-order theorem at \(n-2L\) gives an exact Hadamard
order \(h\) between \(n-2L\) and \(n-L\), so \(L\le d\le2L\).
[Source order bound](friable_packet_orders.md)

Take a normalized Hadamard of
order \(h\), delete its positive row and column, and code positive
entries as ones to obtain \(G_h\). Both of its margins are \(k_h\);
its row and column Grams equal \(m_h I+(m_h-1)J\).

Embed \(G_h-\mu_hJ\) as a \(v_h\)-square block of a \(v\)-square
matrix \(U\), with zeros elsewhere. Its margins vanish. On that block
both Grams of \(U\) are \(m_h(I-J/v_h)\), and all other entries of
the Grams vanish. In particular the squared Frobenius norm is
\(m_h(h-2)\). Let \(W_t\) be a standard scalar Brownian motion
starting at zero. Stop it on first exit from the interval
\[
 \ell=-\frac{\mu}{1-\mu_h},\qquad r=\frac{1-\mu}{1-\mu_h},
 \qquad \tau=\inf\{t:W_t\notin(\ell,r)\},
\]
and put \(X_t=\mu J+W_{t\wedge\tau}U\). This is a fixed-margin
diffusion driven by one Brownian coordinate. Here
\[
 0<|\ell|=(1-2/n)r<r=\frac b{b_h}
      =1-\frac{d}{v h}<1 .
\]
All entries remain in \([0,1]\). At \(r\), the ones of \(G_h\) have
become one and its zeros have value \(\delta_+=1-r=d/(vh)\).
At \(\ell\), its ones have become zero and its zeros have value
\(1-\delta_-\), where \(\delta_-=1+\ell=(v+v_h)/(vh)\).
Every cell outside the old block keeps value \(\mu\). The native
ones account for \(v_hk_h=\Theta(n^2)\) simultaneous wall hits on
either arm. Brownian motion reaches an endpoint in finite time
almost surely, choosing \(r\) with probability \(\mu\).

Write \(t'\) for the stopped scalar value. For any distinct pair of
old rows its intersection minus \(m-1\) is
\[
 v\mu^2-(m-1)-b_h(t')^2=b-b_h(t')^2
             \ \ge\ b(1-r)>0 .
\]
For any other distinct pair the excess is \(b>0\). The column
formula is identical. The initial fractional variance is
\(v^2\mu(1-\mu)\). At either exit the two \(v_h\)-by-\(d\) wings
contribute \(2v_hd\,\mu(1-\mu)\sim hd/2\). The old block contributes
\(O(d)\) on the positive arm and \(O(h)\) on the negative arm.
The remaining \(d\)-square corner costs \(O(d^2)\). Since \(d\to\infty\)
and \(d=o(h)\), this proves the stated exit value.

## What a martingale continuation can change

Condition on either exit. Consider any continuation in \([0,1]\)
whose entries are martingales and whose margins stay \(k\). Let
\(G_0=G_h\) after the positive arm and \(G_0=J-G_h\) after the
negative arm. On the old block define the distance
\[
 Z_t=\sum_{i,j\ \mathrm{old}}|X_{ij}(t)-(G_0)_{ij}|.
\]
Each summand is either \(X_{ij}\) or \(1-X_{ij}\); hence \(Z_t\) is
a nonnegative bounded martingale. At exit its value \(Z_0\) is
\(O(d)\) on the positive arm and \(O(h)\) on the negative arm.

There is a deterministic inequality at any state where all row
intersections are at least \(m-1\). Border \(2X-J\) with a positive
row and column to get \(S\). The off-diagonal inner products of
nonborder rows are four times their intersection excesses and the
border row is orthogonal to them. Also \(SS^T\mathbf1=n\mathbf1\)
by the exact margins. Therefore \(nI-SS^T\) is the graph Laplacian
with nonnegative weights \((SS^T)_{ij}\) for \(i\ne j\). It is
positive semidefinite, so \(\|S\|\le\sqrt n\). In particular both
axis compressions satisfy the same spectral bound.

Let \(A\) be the old \(v_h\)-square signed interior block,
\(A_0=2G_0-J\), and \(D=A-A_0\). Then
\[
 A_0A_0^T=A_0^TA_0=hI-J,\qquad \|D\|_F\le2\sqrt{Z_t}.
\]
Let \(V\) be the signed \(v_h\)-by-\(d\) wing on the old rows and
let \(P\) project onto its column space. Compress
\(AA^T+VV^T\preceq nI\) and take the trace. Since
\(\operatorname{rank}P\le d\), \(\operatorname{tr}PJ\le v_h\)
and \(\|PA_0\|_F\le\sqrt{hd}\), expansion of \(A=A_0+D\) gives
\[
 \|V\|_F^2\le d^2+v_h+4\sqrt{hd Z_t}.                             \tag{1}
\]
The same argument with transposes bounds the other wing. If \(B_w\)
denotes the contribution of the two wings to \(B(X)\), the identity
\(4x(1-x)=1-(2x-1)^2\) gives
\[
 B_w\ \ge\ \frac{v_h d}{2}
          -\frac{d^2+v_h}{2}-2\sqrt{hd Z_t}.                       \tag{2}
\]
This estimate requires only the margins and the row overlap inequalities
at the state being tested.

For fixed \(0<\eta<1\), an admissible state with
\(B_w\le(1-\eta)v_h d/2\) requires \(Z_t\ge c_\eta hd\) by (2).
This only needs the spectral cap at the state in question.

### Which cells must leave the wall

Both arms hit the wall on the same set \(\mathcal F\) of native cells,
those where \(G_h=1\). For any subsequent state \(X\) with the prescribed
margins let \(A_{\mathcal F}(X)\) be the total displacement on these
cells from their wall values. Each contributes \(1-X_{ij}\) on the
positive arm and \(X_{ij}\) on the negative arm. Let \(c(X)\) be the
sum of the entries in the new \(d\)-square corner. Counting first the
old rows and then the new columns gives the following native total:
\[
 \sum_{i,j\ {\rm old}}X_{ij}
   =(v_h-d)k+c(X)=v_h k_h+c(X)-d(d-1)/2 .
\]
On the positive arm \(Z-2A_{\mathcal F}\) is this total minus the
number \(v_h k_h\) of ones in \(G_h\). On the negative arm it is the
number \(v_h(k_h+1)\) of ones in the complement of \(G_h\) minus
the same total. Consequently
\[
  |Z-2A_{\mathcal F}|\le v_h+d(d+1)/2=o(hd).
\]
If \(B_w\le(1-\eta)v_h d/2\) under the cap, (2) now gives
\[
 A_{\mathcal F}\ \ge\
 \frac{(\eta v_h d-d^2-v_h)_+^2}{32hd}
 -\frac{v_h+d(d+1)/2}{2}
 =\bigl(\eta^2/32-o(1)\bigr)hd
\]
for every fixed \(0<\eta\le1\), where \(x_+=\max(x,0)\). At binary
endpoints the pair count below sharpens this estimate.

Any process that keeps these contacts fixed has \(Z=o(hd)\). Its wing
variance stays at least \((1-o(1))v_h d/2\) whenever it is under the
cap. A bounded martingale in the cube fixes each coordinate that
reaches zero or one. Thus, conditional on either arm, its probability
of ever attaining the indicated reduction under the cap is **zero**.
This also excludes a Hadamard limit by continuity of the inequalities.
The conclusion allows excursions outside the spectral cap between
the first exit and the attempted completion.

### How far before the wall to stop

There is a way to keep the first stage strictly interior at the same
asymptotic cost. Stop the Brownian coefficient \(\varepsilon>0\)
short of either endpoint, at \(r-\varepsilon\) or
\(\ell+\varepsilon\). Use the original wall pattern for that arm to
define \(A_{\mathcal F}\). Its value at this earlier stop is exactly
\[
       A_{\rm start}=v_hk_h(1-\mu_h)\varepsilon .
\]
For every subsequent bounded martingale this affine nonnegative
quantity remains a martingale. The maximal inequality and the contact
bound therefore give a probability of at most
\(O_\eta(\varepsilon n/d)\) of ever attaining
\(B_w\le(1-\eta)v_hd/2\) under the spectral cap. Stopping
\(o(d/n)\) short of the wall still gives vanishing probability.

Instead fix \(\kappa>0\) and stop at distance
\(\varepsilon=\kappa d/h\). Then both possible initial states have
\[
 A_{\rm start}=(\kappa/4+o(1))hd,\qquad
 B(X_{\rm start})=(1+\kappa+o(1))hd/2 .
\]
Indeed \(B(\mu J+wU)=B(\mu J)-w^2m_h(h-2)\); replacing
\(|w|\) by \(|w|-\varepsilon\) at either exit increases \(B\)
by \((2|w|\varepsilon-\varepsilon^2)m_h(h-2)\).
The margins and strict pair inequalities hold throughout, and every
cell remains in the open interval \((0,1)\) at the stop. Thus the
all-order first stage can retain order \(nd\) of possible inward
movement on the affected cells while still reaching total variance
\(n^{1+o(1)}\). The estimate supplies the necessary amount of
initial freedom for this test. It leaves the covariance of a
successful continuation to be found.

## Which singular values must change

The closer exact orders above allow us to choose a smaller border \(d\).
For a given \(d\), there is also a necessary condition on any continuous
deformation of the smaller matrix that aims to lower the leading
variance. It applies pathwise, including at a stopping time.

In the full signed, bordered matrix \(S\), include the normalization
row and column in the old block and write
\[
 S=\begin{pmatrix}A&W\\ V&D\end{pmatrix},\qquad
 A\in\mathbb R^{h\times h},\quad D\in\mathbb R^{d\times d}.
\]
Suppose the entries lie in \([-1,1]\) and \(\|S\|_{\mathrm{op}}\le\sqrt n\).
Let \(\lambda_1\le\cdots\le\lambda_h\) be the squared singular values
of \(A\), let \(\bar\lambda\) denote their mean, and put
\[
 Z=h^2-\|A\|_F^2,\qquad
 \Gamma_d=\sum_{i=1}^{d}(\bar\lambda-\lambda_i).
\]
For \(d<h/2\), the total variance satisfies
\[
 4 B(X)\ \ge\ (1-2d/h)Z+2hd-2d^2-2\Gamma_d.                    \tag{3a}
\]
Indeed \(WW^{\mathsf T}\preceq nI-AA^{\mathsf T}\) and \(W\) has rank at
most \(d\). Its squared Frobenius norm is therefore at most the sum of
the largest \(d\) eigenvalues of the right side,
\(d(n-\bar\lambda)+\Gamma_d\). The other wing satisfies the same bound
by transposition. Now use
\(4B(X)=n^2-\|S\|_F^2\), \(\|D\|_F^2\le d^2\), and
\(\bar\lambda=h-Z/h\) to obtain (3a). Equivalently,
\[
             Z+2\sum_{i=1}^d\lambda_i\le4B(X)+2d^2 .
\]
Thus, when \(d=o(h)\), achieving \(B(X)=o(hd)\) requires both
\(Z=o(hd)\) and mean squared singular value \(o(h)\) on the weakest
\(d\) directions. At a binary Hadamard endpoint their mean is at most
\(d\).

In particular, as long as the old block has a scalar Gram, the variance
is at least \((hd-d^2)/2\), even if every entry of that block is allowed
to move. More generally, reaching \(B(X)\le(1-\eta)hd/2\) for any
fixed \(\eta>0\) requires \(\Gamma_d\ge\eta hd-d^2\). Thus a diffusion
under this spectral bound must open a gap below the mean in the weakest
\(d\) squared singular values of the old block before it can remove a
fixed fraction of the residual variance. This is a necessary test for
the diffusion at the prescribed order \(n\).

There is a version that keeps the spectrum of the corner. Write
\(\delta_i\) for the squared singular values of \(D\) in increasing
order, and \(v_i,w_i\) for those of \(V,W\) in decreasing order
(\(1\le i\le d\)). Then
\[
 \sum_{i=1}^d|\lambda_i-\delta_i|
 +\sum_{i=d+1}^h(n-\lambda_i)
 +\sum_{i=1}^d|v_i-w_i|\ \le\ n^2-\|S\|_F^2=4B(X).
\]
Indeed \(A^{\mathsf T}A+V^{\mathsf T}V\preceq nI\) and
\(DD^{\mathsf T}+VV^{\mathsf T}\preceq nI\) give
\(\max(\lambda_i,\delta_i)\le n-v_i\) by eigenvalue monotonicity.
Applying the same argument to \(S^{\mathsf T}\) replaces \(v_i\) by
\(w_i\). Now \(2\max(a,b)=a+b+|a-b|\), and summing gives the bound.
At zero variance the weakest \(d\) squared singular values of \(A\)
equal the entire spectrum of \(DD^{\mathsf T}\), all the other squared
singular values of \(A\) equal \(n\), and the wings have the same
singular values.

This gives a probability bound for a continuous martingale from a
prescribed state. Let \(A_0\) be its deterministic old block,
\(b_0=h^2-\|A_0\|_F^2\), and let \(m_0^2\) be the sum of its \(d\)
smallest squared singular values. To hit \(4B(X)\le t\) under the
spectral cap, the sum of these \(d\) squares in \(A\) must fall to at
most \(d^2+t\), since \(\sum_i\delta_i\le d^2\). Their square root is
\(\min_P\|AP\|_F\) over rank-\(d\) orthogonal projections \(P\).
For a minimizing \(P\), the triangle inequality gives
\(\|A-A_0\|_F\ge m_0-\sqrt{d^2+t}\).
At any bounded stopping time the martingale square identity gives
\(\mathbb E\|A-A_0\|_F^2=\mathbb E\|A\|_F^2-\|A_0\|_F^2\le b_0\).
Stop at the first hit or time \(T\) and let \(T\) increase. If
\(m_0>\sqrt{d^2+t}\), the probability of ever hitting is at most
\[
                  \frac{b_0}{(m_0-\sqrt{d^2+t})^2}.
\]
Apply this to the actual first-stage state \(X_0=\mu J+wU\).
On the \(h-2\) old interior contrasts, the squared singular values
of the bordered \(A_0\) equal \(hw^2\). On the border and the unit
constant interior vector, its two-by-two block is
\(\left(\begin{smallmatrix}1&\sqrt{h-1}\\
\sqrt{h-1}&-(h-1)/(n-1)\end{smallmatrix}\right)\). Hence
\[
 m_0^2\ge(d-2)hw^2,\qquad
 b_0=h(h-2)(1-w^2)+1-\bigl((h-1)/(n-1)\bigr)^2 .
\]
Here \(d\to\infty\) and \(d=o(h)\). With \(1-|w|=o(d/h)\), we get
\(b_0=o(hd)\), whereas \((m_0-\sqrt{d^2+\sqrt n/5})^2\ge(1-o(1))hd\).
Thus the probability of ever reaching the sufficient rounding window
\(4B(X)\le\sqrt n/5\) under the spectral cap tends to zero for a
drift-free continuation from this stop. Only the state being tested
needs to obey the cap. In particular, the same upper bound applies
to the probability of reaching an exact Hadamard matrix even if the
process exceeds the cap at intermediate times. It also covers a
Hadamard limit at infinite time, since the bounded martingale
converges in \(L^2\) and the same square identity holds at its limit.
The covariance may depend on the entire observed path.
[Rounding under the spectral cap](fractional_energy_gap.md#a-trace-test-for-a-diffusion-under-a-spectral-bound)

## Moving the residual variance with drift

On either arm put \(X_0=\mu J+wU\), \(w\in\{\ell,r\}\). There is a
continuous fixed-margin process that reduces the variance in the
*original* two wings to \(O(d^2+d)\) with probability one. It keeps
the signed spectral bound \(\|S(X)\|\le\sqrt n\) throughout and uses
expected total variation \(\Theta(d)\) of drift in Frobenius norm.
That order of drift is necessary for any fixed positive success
probability of removing a fixed fraction of the original wing variance.

To construct the endpoint, match the \(d\) new rows to a uniform
ordered sample of \(d\) distinct old rows and swap each matched pair.
Do this independently for the columns. Write \(P,Q\) for the two
permutations. The endpoint \(Y=PX_0Q^T\) has exactly the same global
variance and strict pairwise overlap bounds as \(X_0\). In each
original wing, only \(d^2\) cells now have value \(\mu\); the other
\((v_h-d)d\) cells come from the old block and are within \(O(1/n)\)
of a bit. This gives the stated bound for both wings combined.
The sets of entirely constant rows and columns identify the two
chosen old label sets, so the relabelling already gives at least
\(\binom{v_h}{d}^2\) distinct labelled endpoints.

Let \(\gamma=1-d/v_h\). In the mean, an old row of \(PU\) retains
\(\gamma\) times its original value, while every new row averages to
zero by the column margins of \(U\). Independence gives
\[
 \overline Y=\mathbb E Y=\mu J+w\gamma^2U,\qquad
 \|\overline Y-X_0\|_F=|w|(1-\gamma^2)\sqrt{m_h(h-2)}
                    =(1+o(1))d .
\]
First move from \(X_0\) to \(\overline Y\) along their chord. Constant
speed gives that drift length exactly. For a noisy version use
\(X_0+R_t(\overline Y-X_0)\), where
\(dR_t=2\sqrt{R_t}\,dW_t+3\,dt\) starts at zero and stops on reaching
one. Its expected stopping time is \(1/3\): optional sampling at the
time truncated by \(T\) bounds its expectation by \(1/3\), then
bounded convergence gives equality. The expected drift length is
again \(\|\overline Y-X_0\|_F\).

From \(\overline Y\), reveal the images in the two ordered samples one
at a time. Split the remaining choices for an image into two groups
as evenly as possible. Their conditional endpoint means have the
current mean as their probability-weighted barycenter. Run a scalar
Brownian motion along the segment between them until a child mean is
hit. Its hitting probabilities are the two conditional weights. If
the means coincide, draw the child with those weights while holding
the matrix fixed. At most \(2d\lceil\log_2 v_h\rceil\) splits reach an
endpoint, with zero additional drift. Each state is a convex combination
of \(X_0\) and its relabellings, so the entry bounds, margins and signed
spectral cap hold at every time. The first chord stays on the original
scalar line and preserves its strict overlap inequalities. The final
endpoint satisfies those same inequalities by relabelling.

In fact \(B(X_0)\le B(X_t)=O(nd)\) all along the continuation.
For a convex mixture, its variance equals the mean of its components'
variances plus their mean squared Frobenius distance from the mixture.
Every component has variance \(B(X_0)\) and differs from \(X_0\) in at
most \(4dv\) cells. This proves both bounds. The process moves the
residual into other locations; its endpoint has no decrease in total
variance.

The earlier interior stop gives a drift-free way to clear the original
wings. In the first Brownian stage stop at \(\gamma^2\ell\) or
\(\gamma^2r\), with \(\gamma=1-d/v_h\) as above. On either arm the
stopped state is already \(\overline Y\). Start the conditional
Brownian splits there. Every endpoint has only \(O(d^2+d)\) variance
in the original wings. The entire two-stage process is a continuous
martingale in the cube with exact margins and the signed spectral cap.
The first stage has strict overlap bounds, as does each final endpoint.
The scalar distance short of contact is
\(|w|(1-\gamma^2)=(2+o(1))d/h\) on both arms. Together with the
preceding maximal bound this proves the sharp **order of the early
stopping distance for clearing the original wings**.

Here the second stage also reduces total variance. At the split start
it exceeds the terminal value by exactly
\[
    (1-\gamma^4) w^2 m_h(h-2)=(1+o(1))hd .
\]
Thus the second stage takes total variance from \((3+o(1))hd/2\)
to \((1+o(1))hd/2\) on every draw. The remaining variance lies
on a new set of rows and columns. Repeating splits among these
same relabellings cannot reduce it further, by the convex-mixture
identity above.

For the drift lower bound, write a continuous continuation as
\(X=X_0+N+K\) with local martingale \(N\) and finite-variation
term \(K\) starting at zero. The contact displacement
\(A_{\mathcal F}\) starts at zero and is affine, with coefficient
matrix of Frobenius norm \(\sqrt{v_hk_h}\). Stop when it reaches the
lower bound from the preceding section. Optional sampling at bounded
truncations, followed by passage to the limit, gives
\[
 \bigl(\eta^2/32-o(1)\bigr)hd\,\Pr(\text{visit to the target})
       \ \le\ \sqrt{v_hk_h}\,\mathbb E\operatorname{TV}_F(K).
\]
For finite expected variation the scalar local martingale here is
dominated in absolute value by \(v_hk_h+\sqrt{v_hk_h}\operatorname{TV}_F(K)\),
which justifies the sampling step.

### What a drift must accomplish for rounding

Consider any stopped Itô diffusion \(dX=dK+\sigma\,dW\) in the
fixed-margin cube. Assume finite expected drift variation and finite
expected integrated squared noise. Itô's formula for the total cell
variance gives
\[
 B(X_0)-\mathbb E B(X_\tau)
  =\mathbb E\left[\int_0^\tau\|\sigma_t\|_{\rm HS}^2\,dt
              -\int_0^\tau\langle J-2X_t,dK_t\rangle_F\right].
\]
Here \(\|\sigma_t\|_{\rm HS}^2\) sums the squared Frobenius norms of the
Brownian coefficient matrices. For the relabelling diffusion the two
expected integrals agree at its final time. If the signed spectral cap
holds at \(\tau\), the [rounding test](fractional_energy_gap.md#a-trace-test-for-a-diffusion-under-a-spectral-bound)
certifies any state with \(4B(X_\tau)\le\sqrt n/5\). A positive gap
between \(\sqrt n/20\) and \(\mathbb E B(X_\tau)\) would therefore give
positive probability of constructing a Hadamard matrix at that order.
The current control proves the cost of moving the residual and leaves
this net decrease open.

### Failed pairs after binary rounding

Consider any binary core \(X\) with the prescribed margins, and border
\(2X-J\) as above. Write \(p_R,p_C\) for the proportions of distinct
row and column pairs whose inner product is nonzero and
\(p=(p_R+p_C)/2\). These tests use all \(n\) labels. For a random output
we average its proportions over the output law. The bounds below
require no spectral assumption.

On either arm the reference signs on the \(v_h\) old nonborder rows
and the \(h\) old columns, including the border column, form a matrix
\(T=[\mathbf1,2G_0-J]\) with \(TT^T=hI\). Restrict to \(L\) of those
rows and write \(A,W\) for their actual old and new columns, of widths
\(h,d\). Then \(\|A-T_I\|_F^2\le4Z\), where \(I\) is the chosen row set.

First suppose \(Z=o(h\sqrt d)\). Choose \(K=o(\sqrt d)\) with
\(Z/(hK)=o(1)\), and retain the rows having at most \(K\) changed
native entries. There are \(L=(1-o(1))h\) such rows. The rank and
trace of \(W^TW\) give
\[
 \sum_{i\ne j}\langle w_i,w_j\rangle^2\ge Ld(L-d).
\]
For every pair that passes the full row test, the two wing rows have
inner product of magnitude at most \(4K\), since the two native rows
differ from orthogonal reference rows in at most \(2K\) entries
combined. Every wing inner product has magnitude at most \(d\).
Consequently at least
\[
 \frac{Ld(L-d)-16K^2L(L-1)}{d^2}=(1-o(1))L^2/d
\]
ordered pairs fail. Applying the same proof to columns gives
\(p_R,p_C\ge(1-o(1))/d\). Frozen wall contacts force
\(Z=O(h+d^2)=o(h\sqrt d)\) in the stated range of \(d\), so this
bound holds uniformly for every binary output that retains them.

There is a stronger displacement bound when the output has few
failed pairs. Take any set \(I\) of \(L>d\) mutually orthogonal full
rows among the old nonborder labels. For the projection \(P\) onto
the column space of \(W\), of rank \(j\le d\), the identity
\(AA^T+WW^T=nI_L\) gives
\[
 \|PT_I\|_F^2=hj,\qquad \|PA\|_F^2=nj-Ld .
\]
The triangle inequality yields
\[
 2\sqrt Z\ \ge\ \sqrt{hj}-\sqrt{nj-Ld}
      \ \ge\ \sqrt d\,\bigl(\sqrt h-\sqrt{n-L}\bigr).
\]
The middle expression decreases with \(j\) on its domain. At a
Hadamard endpoint we can take \(L=h-1\). Since \(d=o(h)\), this gives
\(Z\ge(1/4-o(1))hd\). The native mass identity then requires at
least **\((1/8-o(1))hd\) wall contacts to reverse** on either arm.

More generally, if the graph of failed pairs on the old rows has
\(e\) edges, it has an independent set of size at least
\(v_h^2/(v_h+2e)\). Indeed, in a random ordering select each vertex
preceding all its neighbours and apply Cauchy–Schwarz to the expected
size. For a law with \(p\le C/n\) and fixed \(C>0\) we have
\(\mathbb E e\le Cn\). With probability at least one half,
\(e\le2Cn\), so \(L\ge c_C n\) for some \(c_C>0\).
The preceding inequality and the native mass identity now give
\(\mathbb E A_{\mathcal F}=\Omega_C(nd)\). Applied to a stopped
diffusion under the integrability hypotheses above, the affine
contact functional gives
\(\mathbb E A_{\mathcal F}\le\sqrt{v_hk_h}\,\mathbb E\operatorname{TV}_F(K)\).
Thus expected drift variation of order at least \(d\) is already
necessary for the binary pair target \(p\le C/n\).
From the earlier interior stop the same bound gains the additive
term \(A_{\rm start}\) on its right. In particular a drift-free
continuation with \(p\le C/n\) requires
\(\varepsilon=\Omega_C(d/n)\), even if it can leave the spectral cap.

## A second Brownian direction in the corner

Start at either endpoint \(X_0\) of the first passage. There is a continuous
martingale from this same state that reduces \(B\) by
\((1+o(1))d^2/4\) on every terminal branch. It preserves all margins and
keeps every distinct row and column overlap strictly above \(m-1\).

Take the largest multiple of the dyadic grid spacing at or below \(d\).
It gives a Hadamard order \(g\le d\) with \(0\le d-g\le d^{o(1)}\).
Embed its centred core \(U_g=G_g-\mu_g J\) as a \((g-1)\)-square in
the new corner. Let \(X=X_0+sU_g\), where \(s\) is an independent
Brownian motion started at zero and stopped at the endpoints of
\[
 \left[-\frac{\mu}{1-\mu_g},\,\frac{1-\mu}{1-\mu_g}\right],
\]
Every increment has zero margins, all entries remain in the cube,
and the stopping time is finite almost surely. [Dyadic grid proof](friable_packet_orders.md)

The disjoint row and column supports make all cross terms vanish in
both centred Grams. Pairs in the new packet block have overlap excess
\(b-b_gs^2\ge b(1-b/b_g)>0\), since \(|s|\le b/b_g<1\).
Old pairs keep their original excess, and every other pair has excess
\(b\). The signed spectral cap therefore holds throughout. At the terminal
time \(\tau\), orthogonality of the increments to the constant corner gives
\[
 B(X_0)-B(X_\tau)=s_\tau^2\,m_g(g-2)=(1+o(1))d^2/4 .
\]
Here \(s_\tau^2=1+O(1/g)\) on either branch. The corner variance falls
from \(d^2\mu(1-\mu)\) to \(O(d(d-g+1))=d^{1+o(1)}\). The two adjoining
wings keep their original contribution, asymptotic to \(nd/2\).
