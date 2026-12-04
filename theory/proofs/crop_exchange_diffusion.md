# Moving the deficient directions of a Hadamard crop

Let \(4\mid n\) be sufficiently large. Take a normalized Hadamard
matrix of order \(N=n+d\), where \(d/\log N\to\infty\) and
\(d=n^{o(1)}\). Such a parent exists at every prescribed order \(n\)
by applying the [nearby-order theorem](complementary_matrix_orders.md)
above \(n+(\log n)^2\). Put \(L=N-1\), \(v=n-1\), \(h=n-2\), and
write \(Q_j=I_j-J_j/j\).

We construct a continuous process in the exact-margin cube whose
terminal signed matrix \(X\) satisfies
\[
 \mathbb E[X^TX]\big|_{\rm contrasts}
 =\mathbb E[XX^T]\big|_{\rm contrasts}
 =\frac{h n}{N-2}(1-n^{-2})^2 I_h .
\]
Here the contrasts are the vectors supported off the border with
coordinate sum zero. On the complementary two dimensions both Grams
equal \(nI_2\) throughout the path. At every endpoint the signed
trace deficit \(T(X)=n^2-\|X\|_F^2\) equals \(nd+O((d+1)^2)\).
Along the entire path it is \(O(nd)\). All endpoints arise by changing the
omission of just \(d\) rows and \(d\) columns of the same parent.
The process changes \(\Theta(nd)\) signs on average after rounding.
Its expected total drift, measured in Frobenius norm, is
\(\Theta(d)\) and attains the minimum for this endpoint law.

## A balanced choice with exact inclusion probabilities

Use the \(L\) nonborder labels. A \(d\)-set of rows is called balanced
if its sum in each nonborder parent column differs from \(-d/L\) by
at most \(z=\lceil\sqrt{32d\lceil\log_2(2N)\rceil}\rceil\).
Use the transposed condition for columns. In either case there is
a finite rational distribution on balanced sets with the following
inclusion probabilities, equal to those of a uniform \(d\)-set.
\[
       \Pr(i\in D)=d/L,\qquad
       \Pr(i,j\in D)=d(d-1)/(L(L-1))\quad(i\ne j).
\]

To prove this, collect the single and pair indicators in a vector
\(f(D)\). Under uniform sampling, center the vector and multiply by
the inverse square root of its covariance on its range, of dimension
\(m\le L(L+1)/2\). The resulting \(g\) has mean zero and covariance
\(I_m\). Permutations act orthogonally on these centered coordinates
and transitively on \(d\)-sets, so \(\|g\|_2^2=m\) identically.
The [sampling-without-replacement bound](cropped_core.md#a-strictly-interior-fixed-margin-start-with-trace-deficit-of-order-nd)
and a union bound give probability \(O(N^{-15})\) for an unbalanced set.
For each unit vector \(w\), the positive and negative parts of \(w^Tg\)
both have mean at least \(1/(2\sqrt m)\), since
\(\mathbb E(w^Tg)^2=1\) and \(|w^Tg|\le\sqrt m\).
Removing the unbalanced sets therefore leaves both signs in every
direction. The uniform mean of \(f\) belongs to the convex hull of
the balanced feature vectors.

One can find the law in expected polynomial time from the parent.
Draw \(K\ge 200m^2\) sets, taking \(K=200\lceil L(L+1)/2\rceil^2\)
if the rank is unknown. With probability bounded away from zero
all are balanced, \(\|\bar g\|_2<1/(4\sqrt m)\), and the empirical
second moment is at least \(I_m/2\). Indeed the expectations of
\(\|\bar g\|_2^2\) and
\(\|K^{-1}\sum g_i g_i^T-I_m\|_F^2\) are \(m/K\) and
\((m^2-m)/K\). Apply Markov's inequality and the union bound for the
balance tests. If a unit \(w\) had \(w^Tg_i\ge0\) throughout this
sample, its empirical mean would be at least \(1/(2\sqrt m)\) by
its empirical second moment. Thus the sampled convex hull contains
the required mean. In implementation one only needs the rational
linear program on the original inclusion indicators. Test balance,
solve for nonnegative weights with the displayed inclusion marginals,
and resample if necessary. A basic feasible solution has at most
\(m+1\) positive weights.

## Exchanging the omitted labels

Fix an initial balanced crop, its original ordering of the retained
labels, and its positive border. Draw independent omitted sets on
the two axes from the corresponding balanced laws. On each axis
keep every common retained label in its original slot. Fill the newly
vacant slots with the formerly omitted labels now retained, in their
increasing order. Thus the row ordering depends only on the row draw,
and the column ordering only on the column draw.

If \(A\) is the resulting \(v\)-square sign core, set
\[
       B=tQ_v A Q_v-J_v/v,\qquad t=\sqrt{n/N}(1-n^{-2}).
\]
Border \(B\) with ones to get \(X\). The same rule gives the original
state \(X_0\). By the [strictly interior crop construction](cropped_core.md#a-strictly-interior-fixed-margin-start-with-trace-deficit-of-order-nd),
the binary-coordinate core \((B+J_v)/2\) has all margins \(n/2-1\).
Its entries are strictly inside the cube, its signed bordering has
operator norm \(\sqrt n\), and \(T(X)=nd+O((d+1)^2)\) uniformly.
Also \(\|B-A\|_{\max}=O(d/n)\), so rounding returns exactly the
literal sign crop, whose binary margins can differ from \(n/2-1\).
At most \(2nd\) signs of that crop differ from
the original one, all on the replaced row or column slots.

Condition on the retained column labels and their ordering. Let \(F\)
consist of all \(L\) nonborder parent rows on those \(v\) columns.
Then \(F^TF=NI_v-J_v\) and \(F^T\mathbf1=-\mathbf1\). With \(S\) the
retained-row restriction in its new ordering, \(A=SF\). Each
entry of \(S^TQ_vS\) is a polynomial of degree at most two in the
omitted-set indicators, independent of the ordering. Its expectation
is the same as under uniform omission, where permutation symmetry,
the zero row sums and its trace \(h\) give
\[
                  \mathbb E[S^TQ_vS]=\frac{h}{N-2}Q_L.
\]
It follows that
\(\mathbb E[(Q_v A Q_v)^T(Q_v A Q_v)]=hNQ_v/(N-2)\).
Multiplication by \(t^2\) gives the stated right Gram. Interchanging
rows and columns gives the left one.

## A diffusion in the exact-margin cube

The endpoint law has polynomially many support points. One direct
realization draws an endpoint \(X_1\) and follows
\((1-z)X_0+zX_1\), where \(z\) is the squared radius of standard
three-dimensional Brownian motion started at zero and stopped when
it reaches one. Before absorption \(dz=3\,dt+2\sqrt z\,d\beta_t\).
The mean absorption time is \(1/3\) by the stopped squared-radius
martingale.

Alternatively, the process can select its endpoint during the motion.
Use the same initial chord to the barycenter of the finite law.
Split its support into two groups of nearly equal cardinality with
conditional barycenters \(M_1,M_2\) and probabilities \(a,1-a\).
From the current position \(aM_1+(1-a)M_2\), use the matrix
\(bM_1+(1-b)M_2\), where \(b\) is a new scalar Brownian motion
started at \(a\) and stopped at zero or one. Descend into the group
selected at exit and repeat. Brownian exit probabilities give exactly
the prescribed endpoint law in \(O(\log N)\) stages. The matrix may
stay still during a branch between identical barycenters. Only the
initial chord uses drift.

Both realizations stay inside the convex hull of \(X_0\) and the
endpoints. The margin equations, entry bounds and spectral cap hold
throughout by convexity. Any two vertices differ by \(O(nd)\) in
squared Frobenius distance, since their literal sign crops differ in
at most \(4nd\) bits and each signed entry is within \(O(d/n)\) of
its literal sign. For a convex combination the trace deficit is the
weighted mean of the vertex deficits plus half the weighted mean of
the pairwise squared distances. This proves the pathwise \(O(nd)\)
bound. The squared distance to the original literal crop is also
\(O(nd)\). Any nearest signing along the path therefore changes at
most \(O(nd)\) bits of that reference.
The entrywise sum of absolute displacements from \(X_0\) stays
\(O(nd)\) as well, by the endpoint Hamming bound and convexity.

**Drift cost.** Let \(\bar X\) be the endpoint barycenter.
An original nonborder row slot receives a different label with
probability \(d/L\), and likewise for each column slot. Thus each
physical signed entry changes in the literal crop with probability
at most \(2d/L\). The fractional corrections at both ends have
maximum entry \(O(d/n)\), giving
\(\|\bar X-X_0\|_{\max}=O(d/n)\) and
\(\|\bar X-X_0\|_F=O(d)\).
Conversely, each replaced row differs from the incoming parent row
on \(N/2\) parent columns, by their orthogonality. All but at most
\(2d+1\) of these columns are retained in unchanged nonborder slots.
Summing over the original \(v\) row slots gives
\[
  \mathbb E k \ \ge\ v\,\frac dL\,(N/2-2d-1)=\Omega(nd)
\]
for the number \(k\) of changed signs at the rounded endpoint.

Apply the [bulk drift bound](cropped_core.md#how-much-trace-a-bounded-martingale-can-gain-from-this-start)
at squared spectral cap \(n\). It gives
\(\mathbb E k\le8\zeta-16\langle B_b,\bar X-X_0\rangle_F\),
where \(\zeta=O(1)\) is the original bulk headroom and \(B_b\) is
the original signed bulk action, extended by zero on the border
and constants. Since \(\|B_b\|_F\le n\), this proves
\(\|\bar X-X_0\|_F=\Omega(d)\).
Any semimartingale realization with a mean-zero stopped martingale
part must spend expected total drift at least \(\|\bar X-X_0\|_F\),
by the triangle inequality. In the barycenter construction the drift
before the first exit is \(3(\bar X-X_0)\,dt\). The mean exit time
\(1/3\) gives equality, and the remaining stages are martingales.

## What happens to a previously deficient direction

For two such endpoints whose omitted row sets are disjoint, the
operator norm of the product of their right exceptional projections
is \(O(d^2/n)\). To see this, let \(C_i\) contain the \(d\) omitted
parent rows on the retained physical slots of endpoint \(i\), centered
on the right by \(Q_v\). The [exceptional-space formula](cropped_core.md#how-much-trace-a-bounded-martingale-can-gain-from-this-start)
gives \(P_i=C_i^T(C_iC_i^T)^{-1}C_i\), with smallest Gram eigenvalue
at least \(n/2\). Two distinct omitted parent rows have inner product
zero at full width. Restricting both to the original slots costs
at most \(d+1\) in this product, and the new slot assignments change
at most \(2d\) terms. Centering costs at most \((d+1)^2/v\), by the
parent row sums. Thus \(\|C_i C_j^T\|_{\rm op}=O(d^2)\). Normalizing
each row space proves the projection estimate.

Every unit vector in the old right exceptional space consequently
has squared image norm at least
\[
            t^2N\,[1-O(d^4/n^2)]=n-O((1+d^4)/n)
\]
at the new endpoint. The transposed conclusion holds when the omitted
column sets are disjoint. Both disjointness conditions with the
original hold with probability at least \(1-2d^2/L\) by the single
inclusion probabilities. The new endpoint still has its own \(d\)
exceptional directions.

## Exact pair moments after rounding

For any two fixed distinct physical columns, including a pair with
the border, condition on their parent labels. Their entrywise
products \(y_a\) on the \(L\) nonborder parent rows sum to \(-1\)
by full parent orthogonality. Their rounded dot product is
\(Z=-\sum_{a\in D}y_a\). The two inclusion probabilities give
\[
 \mathbb E Z=\frac d{N-1},\qquad
 \mathbb E Z^2=d-\frac{d(d-1)}{N-1}=\frac{nd}{N-1}.
\]
These formulas also hold for every fixed pair of rows. Since
\(|Z|\le d\), each such pair fails with probability at least
\(n/[d(N-1)]\). This exceeds \(1/(n-1)\) for all sufficiently
large orders here. Exact isotropy of the mean fractional Grams
therefore coexists with failure of the proposed probability target
for the rounded sign matrices.

## A binary endpoint with both margins exact

There is a second way to finish the same diffusion. Conditional on
its fractional endpoint, apply the [continuous rounding with fixed
margins](spectral_degree_rounding_diffusion.md) to \(x=(B+J_v)/2\)
with no additional prescribed scores. It reaches a binary core almost
surely. Its bordered signing \(H\) has the prescribed margins, and
on both axes its expected Gram differs from \(nI\) in operator norm
by \(O(d)\). Every output has full squared Gram error
\(\Theta(n^2d)\). On each axis at least a fraction \(c/d\) of distinct
pairs fail on **every** output. These claims describe the appended
rounding law; the preceding exact dot-product moments apply to the
literal sign crop. The signed process can leave the spectral cap
during this final stage.

To prove the expectation bound, let \(W=H-X\). Each entry of \(B\)
is within \(O(d/n)\) of its crop sign. Thus on each line
\(\sum x_{ij}(1-x_{ij})=O(d)\). Conditional on \(X\), the mean of
\(W\) is zero. In binary coordinates the bracket estimate in the
[matrix rounding proof](spectral_degree_rounding_diffusion.md#spectral-error-along-the-path)
bounds the matrix bracket of the symmetric dilation by twelve
times the diagonal line brackets. At absorption, each cell's
expected total bracket equals its initial Bernoulli variance.
Integrating and multiplying by four for the signed coordinates gives
\[
 0\preceq\mathbb E[WW^T\mid X]\preceq C d I,\qquad
 0\preceq\mathbb E[W^TW\mid X]\preceq C d I .
\]
Adding the previously computed mean Gram on each axis proves the
assertion, since its contrast scalar differs from \(n\) by \(O(d)\).
The rounding adds no drift. The terminal barycenter is still
\(\bar X\), so the same minimum expected total drift is attained for
this binary law.

Let \(A_0\) denote the **full** literal sign crop belonging to this
draw. The nearest-bit cost on each line starts at \(O(d)\) and
increases by at most seven under the degree rule. Hence \(H-A_0\)
has absolute row and column sums \(O(d)\), giving operator norm
\(O(d)\), and its squared Frobenius norm is \(O(nd)\). Relative
to the original reference crop the total sign change is still \(O(nd)\).
The bound per line is relative to \(A_0\).

For the literal crop,
\(\|A_0 A_0^T-nI\|_F^2\le n^2d\) and \(\|A_0\|_{\rm op}\le\sqrt N\).
Expanding the Gram about \(A_0\) gives
\(\|HH^T-nI\|_F=O(n\sqrt d)\). Conversely its \(d\) smallest singular
values are \(O(d)\): the corresponding singular values of \(A_0\)
are those of the deleted \(d\)-square and the perturbation has
operator norm \(O(d)\). These \(d\) singular values alone contribute
at least \(d(n-O(d^2))^2\) to the squared error. Every off-diagonal
row or column dot product of \(A_0\) has absolute value at most
\(d\). Editing \(O(d)\) signs on each line raises that bound to
at most \(C'd\). Dividing the squared error by the maximum squared
dot product proves the lower bound \(c/d\) on the failure fraction
on each axis. [Crop singular values and Gram identities](cropped_core.md#what-the-deletion-costs)

### Full energy of the binary output

For this particular rounding diffusion the leading constant is determined.
With \(d/\log n\to\infty\) and \(d=n^{o(1)}\),
\[
             \frac{\|HH^T-nI\|_F^2}{n^2d}\longrightarrow3
\]
in probability and in first mean. On either axis, let \(p(H)\) be
the fraction of distinct pairs with a nonzero inner product. For
every \(\varepsilon_n\downarrow0\), the probability that either
fraction is at most \(\varepsilon_n\) tends to zero. In particular,
a fresh uniform pair fails with probability bounded below by a
positive constant.

Condition on the fractional signing \(X\). Its total binary
variance is \(\mathcal B=T(X)/4=(1+o(1))nd/4\), with maximum line
variance \(O(d)\). Uniformly over the omissions, \(\|W\|_{\rm op}=O(d)\)
and \(\|W\|_F^2=O(nd)\) along the terminal draw by the nearest-bit
bound and \(\|X-A_0\|_{\max}=O(d/n)\). The completion-time and
covariance estimates in the [single-square Gram calculation](spectral_diffusion_gram_energy.md#energy-and-failure-counts-for-one-sampled-square)
give
\[
     \|W\|_F^2/(4\mathcal B)\to1,\qquad
     \operatorname{tr}((WX^T)^2)/(n\mathcal B)\to0
\]
in probability. The first estimate uses binarity and the variance
bounds for singleton edges and longer paths. The second uses
\(\|X\|_{\rm op}=O(\sqrt n)\), bounded entries, and the line-cost cap.
Neither step uses a lower bound on the smallest singular value of
\(X\), or small initial Gram error. For expectations the first
squared norm equals \(4\mathcal B\) exactly, and the trace is
\(o(n\mathcal B)\) by the same interference estimate.

There are \(d\) exceptional singular values of \(X\), all \(O(d)\)
by its \(O(d)\) operator distance from the literal crop. The other
squared singular values equal \(t^2N=n+O(1/n)\) on the bulk
contrasts and \(n\) on the border plane. In the exceptional right
space the squared Frobenius norm of \(W\) restricted to that space
is at most \(d\|W\|_{\rm op}^2=O(d^3)\). Hence
\[
 \left|\|WX^T\|_F^2-n\|W\|_F^2\right|=O(nd^3+d)=o(n^2d).
\]
Set \(D_0=XX^T-nI\) and \(L_1=WX^T+XW^T\). Expanding the squared
norm of \(L_1\) now gives \(\|L_1\|_F^2/(n^2d)\to2\) in probability
and in expectation. The exceptional singular values give
\(\|D_0\|_F^2=(1+o(1))n^2d\). Its cross term with \(L_1\) is small
on every path: in singular coordinates each contribution to
\(\langle D_0,WX^T\rangle_F\) is bounded by
\(|\sigma_i^2-n|\sigma_i\|W\|_{\rm op}\). The exceptional and bulk
sums together are \(O(nd^3+d\sqrt n)=o(n^2d)\). Also
\(\|WW^T\|_F^2\le\|W\|_{\rm op}^2\|W\|_F^2=O(nd^3)=o(n^2d)\).
Thus \(D=HH^T-nI=D_0+L_1+WW^T\) has the claimed leading constant.
The preceding deterministic energy upper bound gives convergence
in first mean as well.

In the same expansion \(\langle D,L_1\rangle_F/(n^2d)\to2\) in
probability. Since \(D\) is zero on the diagonal and on all successful
pairs, Cauchy–Schwarz implies that the failed ordered pairs carry
at least \((4/3-o_{\mathbb P}(1))n^2d\) of \(\sum_{ij}(L_1)_{ij}^2\).
Each linear entry has fourth moment \(O(d^2)\) by the single-line
estimate in the [Gram calculation](spectral_diffusion_gram_energy.md#fourth-moments-and-pair-failure).
Thus \(\sum_{ij}(L_1)_{ij}^4/(n^2d^2)\) is bounded in probability.
Cauchy–Schwarz on the failed pairs gives
\(\Pr(p(H)\le\varepsilon_n)\to0\) for every \(\varepsilon_n\downarrow0\).
The scalar exponential estimate also gives
\(\max_{ij}|(L_1)_{ij}|=O(\sqrt{d\log n})\) with probability tending
to one, by a union bound and \(d/\log n\to\infty\). Consequently at
least \(c/\log n\) of the pairs fail with probability tending to one.
All estimates are uniform under the conditioning, and transpose gives
the conclusions for columns.
