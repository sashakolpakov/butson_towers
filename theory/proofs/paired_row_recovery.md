# Recovering pairs of sign rows from their means

At every sufficiently large order \(4\mid n\), take the [all-order Fourier square](crt_auxiliary_fourier_planes.md). There is an absolute constant \(d\) such that one can erase at least \(n^2/(\log n)^d\) signs by replacing disjoint pairs of rows by their means. From this fractional square and the original candidate matching (including pairs that were restored), a polynomial-time calculation recovers all signs up to exchanging the two rows in each pair. Independent stopped Brownian coordinates fill all pairs simultaneously. Every endpoint has the original row and column failure counts. No Hadamard matrix at the prescribed order is needed to form the starting point.

The argument works for any \(n\)-square sign matrix \(Y\) for which the graphs of nonorthogonal row pairs and nonorthogonal column pairs both have maximum degree at most \(\Delta=(\log n)^{O(1)}\). It gives a way to reconstruct many erased orientations. Since the endpoints are row permutations of \(Y\), their pair-failure rate equals that of \(Y\).

## Estimating the hidden Gram matrix

Write \(\ell=\log(2n)\). Fix \(a\ge1\) with \(1+\Delta\le\ell^a\), and take \(Q=\lfloor n/\ell^{2a+30}\rfloor\). Choose \(2Q\) distinct row labels in uniformly random order and group successive labels into pairs. We will retain most of these pairs. First consider replacing *all* of them by their means. For pair \(i\), write \(a_i=(u_i+v_i)/2\), \(z_i=(u_i-v_i)/2\). Its agreement set \(J_i=\{j:|a_{ij}|=1\}\) is visible, and \(z_i\) vanishes there. Let \(A_*\) and \(Z_*\) have rows \(a_i\) and \(z_i\), let \(U_*\) contain the unpaired rows, and put
\[
 C=Y^{\mathsf T}Y,\qquad C_*=U_*^{\mathsf T}U_*+2A_*^{\mathsf T}A_*,
 \qquad G_*=Z_*^{\mathsf T}Z_*.
\]
Then \(C=C_*+2G_*\). The column sums \(s_j=\sum_rY_{rj}\) are visible. Expanding the four products in the difference of two distinct uniformly drawn rows gives
\[
 \mathbb E(G_*)_{jk}=\frac{Q}{2(n-1)}
        \left(C_{jk}-\frac{s_js_k}{n}\right).
\]
Transposing two labels in the sampled permutation changes at most two summands in \((G_*)_{jk}\), each by at most two. Exposing the first \(2Q\) labels gives a martingale with increments bounded by four, since a transposition couples the completions for any two choices of the next label. Azuma's inequality and a union bound over \(j,k\) give maximum deviation at most \(20\sqrt{Q\log n}\) with probability tending to one. Substituting \(C=C_*+2G_*\) and rearranging, we obtain a predictor computed from the midpoint,
\[
 g_{jk}=\frac{Q}{2(n-1-Q)}
             \left((C_*)_{jk}-\frac{s_js_k}{n}\right),
 \qquad |g_{jk}-(G_*)_{jk}|\le T:=40\sqrt{Q\log n}.
\]
For an off-diagonal entry, use \(-(C_*)_{jk}/2\) when it lies within \(T\) of \(g_{jk}\), and \(g_{jk}\) otherwise. For the diagonal use the visible number of disagreements. The resulting symmetric matrix is exact on all perpendicular column pairs. Its error on each remaining entry is at most \(2T\). The maximum absolute row sum bounds the operator norm, giving error \(2T\Delta=o(\sqrt n/\ell)\).

When only some pairs are erased, the decoder receives both the original candidate labels and the retained labels. It temporarily replaces the discarded pairs by their means too, to reproduce \(C_*\). It then subtracts the discarded pairs' exactly known difference Gram from the estimated \(G_*\). The result \(M\) estimates \(G=Z^{\mathsf T}Z\) for the retained difference rows with the same error. This step allows the retained pairs to be chosen after inspecting \(Y\), without conditioning the concentration estimate on that choice.

## A restriction estimate for one pair

Condition on the two row labels of one candidate pair. Suppose the rows are perpendicular, so their agreement set \(J\) has size \(n/2\). The aim is to keep the other pair differences linearly independent when restricted to \(J\), with smallest singular value at least \(c\sqrt n/\ell\) for an absolute \(c>0\). All probability bounds below are uniform in the two conditioned labels and in their agreement set.

On the remaining \(n-2\) rows form
\[
 B=(2/n)Y_{:,J}Y_{:,J}^{\mathsf T}-I,
\]
where the two conditioned rows are omitted. This real symmetric matrix has zero diagonal and entries bounded in absolute value by one. Also \(\|B\|\le 2(1+\Delta)+1\) in operator norm, since the maximum absolute row sum of \(Y^{\mathsf T}Y\) is at most \(n(1+\Delta)\). Split \(B=H+L\), putting entries of absolute value greater than \(\theta=\ell^{-6}\) in \(H\) and the rest in \(L\). The graph supporting \(H\) has maximum degree \(D\le \|B\|^2/\theta^2\le\ell^{2a+14}\) eventually. The maximum row Euclidean norm of \(L\) is at most \(\|B\|\), and \(\|L\|\le \|B\|+D\).

Let \(S\) be the other \(2Q-2\) sampled row labels. Then \(\|L_{SS}\|\le\ell^{-3}\) with probability tending to one. Here are details of the random restriction bound. For any symmetric zero-diagonal matrix \(L\), with maximum row Euclidean norm \(b\) and maximum entry modulus \(\theta\), independent Bernoulli selectors of density \(\rho\) on the diagonal of \(P\) give
\[
 \mathbb E\|PLP\|\le C\left(\rho\|L\|+
          \sqrt{\rho\log(2n)}\, b+\theta\log(2n)\right).
\]
First restrict the rows and columns independently, using \(R,R'\). For deterministic \(A\) with maximum row norm \(b_A\), applying matrix Bernstein to the centered sum of its independently selected row outer products gives
\(\mathbb E\|RA\|\le C(\sqrt\rho\,\|A\|+\sqrt{\log(2n)}\,b_A)\).
Indeed its jump bound is \(b_A^2\), the variance is at most \(\rho b_A^2\|A\|^2\), and taking square roots after integrating the tail gives the displayed estimate. Scalar Bernstein and a union bound on the row squared norms give
\(\mathbb E b_{LR'}\le C(\sqrt\rho\, b+\theta\sqrt{\log(2n)})\).
Apply the row estimate conditionally to \(LR'\), and use its transpose version to bound \(\mathbb E\|LR'\|\). This proves the claimed right side for \(\mathbb E\|RLR'\|\). For the principal restriction choose an independent fair bipartition \(E,E^c\). The conditional expectation of \(P_EPLPP_{E^c}\) equals \(PLP/4\), because the diagonal is zero. On the two disjoint parts the Bernoulli selectors are independent. Convexity therefore gives \(\mathbb E\|PLP\|\le4\mathbb E\|RLR'\|\). [Tropp, matrix Bernstein inequality, Theorem 1.4](https://tropp.caltech.edu/papers/Tro11-User-Friendly-preprint.pdf)

For the uniform set \(S\), choose \(\rho=2|S|/(n-2)\). A Bernoulli set has size at least \(|S|\) with probability tending to one. Conditional on that event it contains a uniform \(|S|\)-set by sampling without replacement. The norm of a symmetric principal restriction cannot increase upon further restriction. The displayed expectation bound is \(O(\ell^{-5})\) for this \(\rho=O(\ell^{-2a-30})\). Markov’s inequality gives the assertion.

It remains to handle the entries of \(H\). Make a graph on the \(Q-1\) other *pair labels*. Two are adjacent if any two of their physical endpoints share an edge of \(H\). Put \(h=\lceil\ell\rceil\). The probability that this graph contains a connected set of \(h\) labels is at most
\[
 \binom{Q}{h} h^{h-2}\left(\frac{4D}{n-2h-2}\right)^{h-1}=o(1).
\]
For a given labeled spanning tree, expose each parent before its children. At least one of a child's endpoints must be among the at most \(2D\) neighbors of its parent's endpoints. The bound tends to zero because \(QD/n\le\ell^{-16}\) and \(h^h/h!\le e^h\). Thus every connected component contains fewer than \(h\) pairs with probability tending to one.

Within one such component, contract each connected component of the *physical* graph of heavy edges to one vertex, including its isolated endpoints as singleton vertices. Each sampled pair is now an edge, possibly a loop, between two contracted vertices. This multigraph is connected. If it contains a cycle, its \(t\) paired edges span at most \(t\) contracted vertices. On the original \(2t\) endpoints the heavy graph therefore contains a forest with at least \(2t-t=t\) edges. For any given set of \(t\) pair labels, there are at most \((2t)^{2t}\) choices of \(t\) labeled physical edges. For a forest, exposing the roots and then their descendants bounds the probability that all these edges are heavy by \((D/(n-2h-2))^t\). Summing over \(1\le t<h\) and the choices of pair labels gives at most
\[
 \sum_{t=1}^{h}\left(\frac{(2h)^2QD}{n-2h-2}\right)^t=o(1).
\]
With probability tending to one every contracted component is consequently a tree. This argument allows heavy cycles entirely within a contracted vertex.

Let \(T_S=I+B_{SS}\), the normalized restricted physical Gram. Form \(T_0\) by keeping its principal block on each contracted vertex and zeroing entries between them. All heavy entries are within the blocks, so \(\|T_S-T_0\|\le2\|L_{SS}\|\). Each block of \(T_0\) is a Gram matrix with diagonal one. At a contracted vertex \(V\), choose unit vectors \(b_{V,j}\) representing the physical labels in that block. For a unit vector \(v\) with opposite coefficients \(\pm\alpha_e\) on the two endpoints of each pair \(e\), put \(r_V=\sum_{j\in V}v_j b_{V,j}\). Then \(v^{\mathsf T}T_0v=\sum_V\|r_V\|^2\).

Root each tree. For its parent edge \(e\) at vertex \(V\), the triangle inequality gives
\[
 |\alpha_e|\le\|r_V\|+
          \sum_{f\text{ a child edge of }V}|\alpha_f|,
\]
because the vector multiplying each coefficient has norm one. Induction from the leaves bounds \(|\alpha_e|\) by the sum of \(\|r_W\|\) over the subtree below that edge. A tree here has at most \(h\) edges and \(h+1\) vertices. Cauchy–Schwarz and summation over its edges give \(\sum_e|\alpha_e|^2\le h(h+1)\sum_W\|r_W\|^2\). Sum over trees. Since \(2\sum_e|\alpha_e|^2=1\), also
\[
 v^{\mathsf T}T_Sv\ge\frac{1}{2h(h+1)}-2\ell^{-3}
       \ge\frac{1}{4h(h+1)}
\]
eventually. The half-differences of the paired rows of \(Y_{S,J}\) now have Gram matrix at least \(nI/(16h(h+1))\). Indeed their signed half-coefficient map scales squared norms by \(1/2\), and the physical Gram equals \((n/2)T_S\).

## Choosing and recovering the pairs

Discard every pair having an endpoint nonorthogonal to another selected row. Of all \(O(n\Delta)\) failed row edges, the expected number with both endpoints selected is \(O(Q^2\Delta/n)=o(Q)\). Also discard candidate pairs failing the restriction test just proved, using the other candidate differences before any discards. A random candidate pair itself is nonperpendicular with probability at most \(\Delta/(n-1)\); the conditional failure probability for a perpendicular pair tends uniformly to zero. Thus the expected fraction discarded tends to zero, and the fraction tends to zero in probability. Removing other rows preserves the lower bound for each retained restriction Gram. With probability tending to one \(q=(1-o(1))Q\) pairs remain and the estimate \(\|M-G\|=o(\sqrt n/\ell)\) also holds. Each pair erases \(n/2\) signs in each of its two rows.

The retained \(2q\) original rows are mutually perpendicular, so \(ZZ^{\mathsf T}=(n/2)I_q\). Let \(P\) project onto their difference row space and \(\widehat P\) onto the top \(q\) eigenvectors of \(M\). Those eigenvalues exceed \(n/4\) eventually. Projecting their eigenvector equations onto \(\ker P\) and multiplying on the right by their inverse diagonal matrix gives
\[
 \eta:=\|\widehat P-P\|=\|(I-P)\widehat P\|
       \le4\|M-G\|/n=o(n^{-1/2}/\ell).
\]
The equality uses the equal ranks of the projectors. For retained \(i\), find a unit vector \(w\) in the estimated space minimizing \(\|w|_{J_i}\|_2\). Normalizing the projection of \(v_i=z_i/\sqrt{n/2}\) into that space gives a competitor of restricted norm at most \(2\eta\). Hence \(\|(Pw)|_{J_i}\|_2\le3\eta\). The component of \(Pw\) perpendicular to \(v_i\) lies in the span of the other normalized difference rows. Its norm is \(O(\ell\eta)\) by the restriction lower bound, since \(v_i\) vanishes on \(J_i\). Also \(\|(I-P)w\|\le\eta\). Consequently \(w\) is within \(O(\ell\eta)\) of one of \(\pm v_i\). Rescaling by \(\sqrt{n/2}\) and rounding on the disagreement positions recovers every sign. These spectral calculations need only inverse-polynomial precision. The restriction Gram on the normalized true difference space has one zero eigenvalue and the others are bounded below by a constant times \(\ell^{-2}\), and the Gram estimate has a gap of order \(n\) after its first \(q\) eigenvalues.

For each recovered word use two rows \(a_i+\gamma_i z_i\) and \(a_i-\gamma_i z_i\), where the independent \(\gamma_i\) are standard Brownian motions started at zero and stopped at \(\pm1\). This continuous martingale reaches its terminal square in finite time almost surely. Column sums are constant throughout. Row sums are constant as well when the paired original rows have equal sums. The endpoints differ only by independent row interchanges, so the failed-pair counts on both axes are preserved pathwise.

For the all-order Fourier square, the mean number of failed partners on each axis is \(O((\log n)^{5/2}\log\log n/\sqrt{\log\log\log n})\). Its maximum degree is also polylogarithmic. In the [regular blocks](crt_private_rectangles.md#the-matrix-and-the-pair-count), a fixed row has at most \(T_iU_{ij}\) candidates through each column type \(j\). These factors and the number of types are polylogarithmic. In the [outer assignment](crt_pair_transfer.md#reserving-one-word-and-retaining-n-on-independent-rows) there are only polylogarithmically many physical copies. Within each copy a required common-coordinate match leaves at most a product of omitted sizes, again polylogarithmic. For an exceptional row the [Fourier support count](crt_auxiliary_fourier_planes.md#the-bank-and-the-all-order-count) is polylogarithmic too. Symmetry gives the same maximum-degree bound on columns. This verifies the hypotheses at every sufficiently large multiple of four.
