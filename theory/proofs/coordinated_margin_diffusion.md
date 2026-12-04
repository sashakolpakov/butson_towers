# How many cells must a diffusion coordinate?

Let \(n=4m\), \(v=n-1\) and \(r=n/2-1\). Work in the polytope of real \(v\)-by-\(v\) matrices with entries in \([0,1]\) and every row and column sum \(r\). Its center is \(rJ/v\). Bordering a binary endpoint \(G\) with a row and column of ones after replacing its entries by \(2G-J\) gives an ordinary sign square. All distances below count individual binary cells.

## A diffusion with drift

Consider a continuous semimartingale \(X=M+A\) from the center, where \(A\) is the finite-variation part and \(M\) is the local martingale part. Suppose \(X\) stays in the polytope and has a binary terminal value \(Y\), possibly as a limit. Write \(V\) for the sum over coordinates of the total variations of \(A\). This includes any boundary reflection. Suppose the covariance density of \(M\) satisfies \(\Gamma\preceq k\operatorname{diag}\Gamma\), relative to its trace clock. This holds, for example, when each independent Brownian direction moves at most \(k\) entries at a time.

For each \(B\ge0\) one has
\[
 \Pr\{Y\text{ borders a Hadamard matrix},\ V\le B\}
 \ \le\ 2\exp\!\left[-\frac{n}{(e+1)k}+\frac{(e-1)B}{k}\right].
\]
Thus even an energy-dependent drift with a pathwise budget \(B=o(n)\) leaves the success probability exponentially small in \(n/k\) for \(k=o(n)\). A random budget adds the tail probability \(\Pr(V>B)\) to the bound. The stronger exponent for zero drift is proved in [Local diffusion and Hadamard probability](local_diffusion_hadamard_probability.md).

To prove this, fix a binary target \(h\), set \(q_i=|X_i-h_i|\), \(z=\sum_i q_i\), and write \(D\) for the terminal Hamming distance to \(h\). Use
\[
 F_\theta(q)=\prod_i(1+q_i(e^{k\theta}-1))^{1/k}.
\]
For \(\theta=\pm1/k\), the absolute value of each partial derivative of \(\log F_\theta\) is at most \(L=(e-1)/k\). The covariance term in Itô's formula is nonpositive by the Hessian calculation in the linked proof. Hence \(F_\theta(q_t)\exp(-L V_t)\) is a nonnegative supermartingale. At a stopping time \(\tau\) the same statement applies with variation counted from \(\tau\). Optional sampling and the nonnegative limit estimate give
\[
 \mathbb E\!\left[e^{\theta D}\,{\bf1}_{\{V_T-V_\tau\le B\}}\mid\mathcal F_\tau\right]
 \ \le\ \exp\!\left[\frac{z(e^{k\theta}-1)}{k}+LB\right]
\]
on a finite hit. Here \(z\) is evaluated at \(\tau\). The argument also applies over infinite terminal time by Fatou's lemma.

Distinct Hadamard cores have distance at least \(n\). The center is at distance \(2r(v-r)\) from each core. Stop on first entry to the closed balls of radius \(z=n/(e-e^{-1})<n/2\) about those cores, with an empty collection giving success probability zero. At entry the center \(h\) of the ball is uniquely determined. A successful endpoint either has \(D=0\) or has \(D\ge n\). For the first possibility use the negative value of \(\theta\), and for the second use the positive value with Markov's inequality. The two exponents before the variation term are equal because \((1-e^{-1})z=n-(e-1)z=n/(e+1)\). Every successful continuous path enters such a ball, which proves the bound. [Distance between Hadamard matrices](https://arxiv.org/abs/1502.02353)

There is also a direct obstruction to the pair estimate with drift. Suppose \(V\le B\) almost surely. On first approaching any Hadamard core to distance \(z\in(B,n/2)\), the conditional expected terminal distance to the chosen core is at most \(z+B\). The mismatch coordinates are affine and their total finite-variation increment is at most \(B\). To bound the conditional probability of hitting that core, take \(\theta=-s/k\) in the product above. Each logarithmic derivative is bounded by \((e^s-1)/k\). The same discounted supermartingale gives
\[
 \Pr(D=0\mid\mathcal F_\tau)
 \le \exp\{[-z(1-e^{-s})+B(e^s-1)]/k\}
 \le \exp\{-(\sqrt z-\sqrt B)^2/k\}
\]
at \(e^s=\sqrt{z/B}\), with the limit covering \(B=0\).

Write \(S\) for the terminal count of failed unordered row and column pairs combined. When \(D>0\), the [distance and pair-count bound](local_diffusion_hadamard_probability.md) gives \(S\ge2(n-D)\). On a hit it follows that
\[
  \mathbb E[S\mid\mathcal F_\tau]\ \ge\
  2n\left(1-\frac{z+B}{n}-e^{-(\sqrt z-\sqrt B)^2/k}\right).
\]
For example, if \(k\le n/10\) and \(B\le n/100\), take \(z=n/4\). The right side exceeds \(n\), since \(1/4+1/100+e^{-1.6}<1/2\). Paths which never enter a ball have \(S\ge n\) by the [unconditional pair-count gap](gram_pair_threshold.md). Thus this class of diffusions cannot meet the strict mixed-pair criterion at any \(4\mid n\), even when the drift depends on the current Gram matrix. The variation budget here is the sum over all physical binary cells.

If \(B=o(n)\), success probability tending to one requires \(k\ge(1-o(1))n\). Here is a second-moment proof which allows the drift to change direction. Assume \(k<n\), and stop at distance \(z=(n-k)/2\) from the first Hadamard core approached. Conditional on a hit, write \(D=z+N+U\), where \(N\) is the increment of the summed mismatch martingales and \(|U|\le B\). Itô's formula for \(\sum_i q_i(1-q_i)\), which is zero at absorption, bounds the expected remaining sum of the coordinate brackets by
\[
 \sum_i q_i(\tau)(1-q_i(\tau))+
 \mathbb E\!\left[\sum_i\int_\tau^T(1-2q_i)\,dA_i^{(q)}
             \,\middle|\,\mathcal F_\tau\right]\le z+B .
\]
Here \(A^{(q)}\) is the finite-variation part in mismatch coordinates. The covariance bound gives \(\mathbb E[N^2\mid\mathcal F_\tau]\le k(z+B)\). Thus the conditional mean of \(D\) is at least \(z-B\), and its conditional second moment is at most \((\sqrt{z^2+k(z+B)}+B)^2\) by the triangle inequality in \(L^2\). On a successful path \(D=0\) or \(D\ge n\), so \(D(n-D)\le0\); everywhere \(D(n-D)\le n^2/4\). Combining the two moment bounds gives conditional failure probability at least
\[
  \frac{4z(n-k-z)}{n^2}-O(B/n)
  = (1-k/n)^2-O(B/n).
\]
The error is uniform for \(0\le B\le n\) because \(z,k\le n\). A path that never enters a ball also fails. This proves the claimed necessary condition.

## Transferring a given core from the center with two moving rows

For any given regular binary core \(G\), there is a continuous martingale from the same center whose endpoint is a uniformly random permutation of the rows of \(G\). It keeps both margins exact throughout. Only two physical rows move at a time. The direction across their columns can involve as many as \(2v\) cells. In particular, any endpoint bound on the number of failed pairs on each axis transfers with exactly the same count. This construction can use the [explicit cores with pair failure \(O(n^{-2/3})\) on both axes](fixed_margin_pair_bound.md) at every sufficiently large admissible order.

Initially every physical row equals the average of all donor rows of \(G\). In one stage, a set of \(s\) physical positions carries the average of a pool of \(s\) labelled donors. Split the donors into two pools of sizes \(a,b>0\), with \(a+b=s\) and means \(u,w\). Write each physical row in this group as \(y_i u+(1-y_i)w\), starting all weights at \(a/s\). Their sum is \(a\). Choose two fractional weights uniformly and move them by opposite increments of a scalar Brownian motion until a weight reaches zero or one. Repeat within this group. Each step ends almost surely and fixes at least one more weight. There cannot be only one fractional weight because the sum is an integer. The row sums stay \(r\) and the two moving rows have opposite changes in every column. Convexity keeps each entry between zero and one.

The group finishes with precisely \(a\) positions assigned to \(u\) and \(b\) to \(w\). The \(a\)-subset is uniform by permutation symmetry, including when two donor means coincide. In that case the latent weights can move while the physical rows stay fixed. Recurse on the two groups using fresh randomness until all pools are singletons. A balanced split takes at most \(v\lceil\log_2 v\rceil\) one-dimensional Brownian intervals over the full tree. The physical process is a bounded martingale by concatenation. The successive uniform assignments give a uniform permutation of labelled donors.

As a consequence, if a cost depends only on the numbers of failed row and column pairs, its minimum over binary cores equals the infimum of its expected endpoint cost over these two-row diffusions. Every diffusion is bounded below by the static minimum, and the construction realizes it from a minimizing donor. This equality isolates the remaining existence question. Proving the strict \(1/(n-1)\) mixed-pair bound still requires a donor or a terminal law with that bound at the prescribed order.

## Choosing a new sign row from the current matrix

There is also a diffusion that uses only the rows already installed. Suppose \(P\) consists of \(j\) perpendicular sign rows of length \(n\), normalized to have first row and column positive. Write \(h=n-j\ge2\) and set
\[
 g=(nI-P^{\mathsf T}P)e_1/h.
\]
Start at the canonical square \(X_j\) whose \(h\) unused rows are \(g^{\mathsf T}\). For \(j=1\) its binary core is precisely the constant center. In one stage the diffusion installs a uniformly chosen perpendicular sign word \(v\) with \(v_1=1\), at a uniformly chosen unused row. The other unused rows finish at the new canonical mean. The process holds both margins and the spectral cap throughout. Each Brownian direction moves at most two full rows or two full columns. In particular this stage uses at most \(2n\) physical cells per direction.

Here the available choices, including exhaustion, can be computed from \(P\). Partition the coordinates by their column vectors \(a\) in \(P\), treating the marked first coordinate as a separate singleton. Write \(f_a\) for the size of a class, allowing two separately indexed classes to have the same column vector. If \(s_a\) of these entries in \(v\) are positive, then
\[
                \sum_a (2s_a-f_a)a=0,\qquad 0\le s_a\le f_a .
\]
Fix \(s=1\) at the marked singleton. Sample such a profile with weight \(\prod_a\binom{f_a}{s_a}\). To do this exactly, start a table at score zero with count one. For each class convolve with the possible score increments \((2s-f_a)a\) with their binomial weights. The final count at zero is the number of eligible oriented words. Trace back through the tables with probabilities proportional to the counts. The table has at most \((2n+1)^j\) scores per layer. This gives a finite conditional sampler without proposing and rejecting full words. The bound is polynomial in \(n\) for fixed \(j\) and becomes expensive as \(j\) grows.

Given the sampled profile, put \(\mu_c=2s_a/f_a-1\) on its class and \(\nu=(hg-\mu)/(h-1)\). Every allowed word has mean \(\mu\) under uniform permutations within classes. For an eligible word \(v\), putting \(v\) in one physical slot and \((hg-v)/(h-1)\) in all other free slots gives exactly \(X_{j+1}\) for the enlarged prefix. This follows from the formula for \(g\) applied after adding \(vv^{\mathsf T}\) to \(P^{\mathsf T}P\). Both states lie in the cube with the same margins and operator norm \(\sqrt n\). [Canonical centers and spectral bound](prefix_gram_diffusion.md#the-center-for-a-given-prefix)

First give the unused positions weights \(\rho_i=1/h\), and put \(\rho_i\mu+(1-\rho_i)\nu\) in position \(i\). Select two fractional weights uniformly and evolve them by opposite increments of a scalar Brownian motion up to the first boundary hit. Continue with unfrozen weights. Their sum stays one. At absorption a single position \(I\) has weight one, uniformly by symmetry. During this stage just two physical rows move. Conditional on any profile the starting physical matrix is always \(X_j\).

Next put \(p_c=s_a/f_a\) on each class. Within each class use the same two-coordinate Brownian motion, this time keeping the sum \(s_a\), until all weights are zero or one. Use independent randomness in different classes. At every time let \(w_c=2p_c-1\), put \(w\) in slot \(I\) and \((hg-w)/(h-1)\) in the other free slots. Only two physical columns move in a Brownian interval. The number of fractional weights falls at every stop and cannot equal one within a class, since that class has integer sum. The terminal subset of size \(s_a\) is uniform by exchangeability, including the deterministic singleton or saturated cases. This gives the claimed word law. Both stages are affine in bounded martingales. Each physical state is a convex combination of the eligible canonical endpoints, which proves the margin, cube and cap assertions.

The Gram energy has a simple pathwise bound. Throughout the two stages the free rows differ from \(g\) by multiples of a single vector \(b\) perpendicular to the rows of \(X_j\), with coefficients summing to zero. Indeed \(Pw=0\), \(w_1=1\), and \(g^{\mathsf T}w=\|g\|^2=n/h\), with the same identities for \(\mu\). Thus the column Gram is \(X_j^{\mathsf T}X_j\) plus a positive matrix of rank at most one supported in its kernel. The cap bounds its eigenvalue by \(n\). The energy \(\|nI-X^{\mathsf T}X\|_F^2\) never exceeds the energy at the start of the stage. At sign contact it has fallen by exactly \(n^2\). If \(h=1\), the last canonical row is already a sign row.

An alternative makes the continuation after the first draw certain. Use one minimum-\(\ell_1\) feasible imbalance profile of the unmarked column types, choose its overall sign so the first coordinate can be positive, and condition the marked class on that entry being positive. Every word in the resulting orbit can start the simultaneous continuation in the [prescribed-frame theorem](extendible_prefix_row_law.md#appending-many-rows-at-once). The profile can be found by enumerating the integer vectors of norm at most \(2(j+1)j^{j/2}\) and checking parity, capacity and \(\sum_a u_a a=0\). For fixed \(j\) the number of candidate vectors is bounded independently of \(n\). This variant samples uniformly on its chosen orbit.

For the uniform law on *all* eligible words, repeat the two-stage diffusion at each new canonical center. The row-by-row bounds for a [prescribed extendible prefix](extendible_prefix_row_law.md#a-polynomial-number-of-uniform-steps) now hold for this physical fixed-margin diffusion. Orienting each sampled word to start positive leaves subsequent orthogonality tests unchanged. For instance, starting with any fixed number \(j\) of prescribed orthogonal rows admitting one more, with probability \(1-\exp(-\Omega(n))\) the process makes at least \(c_j\sqrt{n/\log n}\) further sign contacts. The estimate concerns complete sign **rows** at a fractional square. To obtain a full matrix this rule still needs to reach the last canonical row.

## A diffusion with decreasing energy along every path

For every extendible prefix, the same law on the new sign row and its physical label can be realized with
\[
             \Psi(X)=\|nI-X^{\mathsf T}X\|_F^2
\]
nonincreasing along each sample path. We need no prescribed next word. There is Brownian noise on the higher-dimensional faces and outward drift on the last edge of each of the two stages. At most three physical rows or four physical columns move together. The process retains the fixed margins, the spectral cap and the exact energy drop \(n^2\) per installed row.

Here is a rounding rule for both stages. Its state \(x\) belongs to a product of polytopes of the form
\(0\le x_i\le1,\ \sum_{i\in A}x_i=s_A\), with each \(s_A\) an integer. For allocating a row label there is just one class and the sum is one. For choosing a word, the classes and sums come from its sampled profile. Freeze a coordinate when it reaches zero or one. In the current face, differences \(e_i-e_k\) between free coordinates in the same class span the directions of motion. While the dimension is at least two, select a plane spanned by two independent such differences. This involves at most four coordinates. In the label simplex we can take two differences with an index in common, involving only three labels. Choose equivariantly under permutations within classes, for example by breaking ties with uniform random label priorities.

Hold the orthogonal projection onto the complement of this plane fixed. In orthonormal coordinates on the plane let \(z\) be the projection of the current point, with radius \(r_0\). Run a planar martingale whose squared radius is \(r_0^2+t\) until the first new boundary contact. For \(r_0>0\) its explicit law in polar coordinates is
\[
 r(t)=\sqrt{r_0^2+t},\qquad
 \theta(t)=\theta(0)+B_{\log(1+t/r_0^2)}.
\]
Itô's formula cancels the radial drift from the changing length against the angular quadratic variation. If \(r_0=0\), take stationary Brownian motion \(U_s\) on the unit circle for \(-\infty<s<\infty\), and set \(z_t=\sqrt t\,U_{\log t}\), with \(z_0=0\). This is continuous at zero and is a martingale, since \(\mathbb E[U_b\mid\mathcal F_a]=e^{-(b-a)/2}U_a\). Both laws are invariant under orthogonal changes of plane coordinates. Each planar piece increases \(\|x\|^2\) at unit speed, so it must hit the boundary of the bounded face in finite time. There are only finitely many such hits.

A final edge has two free coordinates \((p,1-p)\) in one class. Move at constant speed to the nearer endpoint, using a fair coin at the midpoint. The function \(p^2+(1-p)^2\) increases on that segment. This last piece is a drift. At a vertex we are finished. The law at absorption is invariant under all permutations within each class because the initial point is constant on each class and the whole rule respects these permutations. This group acts transitively on the allowable vertices. The terminal label is therefore uniform, and the terminal sign word is uniform conditional on its profile. This symmetry argument also covers profiles that already determine all the signs. The [exact row sampler](../code/prefix_row_profiles.py) computes the resulting endpoint law with integer counts.

To check the energy, write \(\lambda\) for the one additional eigenvalue of the column Gram above its value at \(X_j\). On the label simplex and on the word polytope, respectively, its value is
\[
 \lambda=\|\mu-\nu\|^2\|\rho-\mathbf 1/h\|^2,
 \qquad
 \lambda=\frac{h}{h-1}\|w-g\|^2
         =\frac{h}{h-1}\left(\|w\|^2-\frac nh\right).
\]
In the first expression the sum of the weights is fixed. In the second \(w=2p-\mathbf 1\), and \(\sum p_c\) is fixed as well. Increasing the squared length of the weights therefore increases \(\lambda\) weakly in each stage. The two formulas agree at the transition. At every point \(0\le\lambda\le n\), and
\[
              \Psi(X)=\Psi(X_j)-2n\lambda+\lambda^2 .
\]
This proves pathwise descent. At the first completed row \(\lambda=n\). The direction of the new Gram action can change during the choice of signs, so the monotonicity asserted here is for the scalar energy.

The physical drift can be bounded explicitly. Count total variation in binary cells, under the map \(X\mapsto(X+J)/2\) on the core. In the final label edge at most half a unit of weight moves from one row to another. The total cell variation there is at most \(\|\mu-\nu\|_1/2\). On the last word edge only two columns change. The motion of the selected row is offset across the other rows, giving at most two units of total cell variation. All earlier pieces are martingales in physical coordinates. Thus the entire row costs at most
\[
               2+\frac{h}{2(h-1)}\|\mu-g\|_1
\]
in drift variation. For the minimum-imbalance profile above, \(\|\mu\|_1\le B_j+2\), including the marked entry. The formula for \(g\) gives \(\|g\|_1\le1+(n-1)j/h\). In particular the drift budget per installation is bounded independently of the width for a fixed number of prescribed rows.

Starting at the constant center, this diffusion reaches at least \(c\sqrt{n/\log n}\) orthogonal sign rows with probability \(1-e^{-\Omega(n)}\) at every sufficiently large multiple of four. The estimate uses the uniform profile law at successive stages. At the other end, once it reaches \(n-7\) rows, every further eligible choice leads to a full matrix, by Verheiden's completion theorem applied again after each choice. A general bound for the probability of crossing the intervening ranks is still missing. [Uniform prefix bound](extendible_prefix_row_law.md#a-polynomial-number-of-uniform-steps) · [Verheiden, Theorem 4.5](https://thesis.caltech.edu/2899/01/Verheiden_ep_1978.pdf#page=25)
