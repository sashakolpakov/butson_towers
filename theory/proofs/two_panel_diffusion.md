# Brownian motion on balanced sets of row choices

At every sufficiently large order divisible by four, one can move both halves of a row by continuous diffusion while keeping its inner product with its assigned row identically zero. For the construction below, a uniformly sampled pair of distinct rows has probability \(O(n^{-c})\) of **ever** having nonzero inner product along the path. The same bound holds for columns. The positive constant \(c\) depends on how far the two halves are required to move. The final signs still have too many failed column pairs for the Hadamard existence test.

## The state and its Brownian drivers

Use the independent choices in the [two-panel construction](two_panel_motion.md#different-masks-and-what-the-common-support-costs). Its parameters have \(n=2a+d\), \(d\asymp n^{0.98}\), \(s\asymp n^{1-\rho}\) for fixed small \(\rho>0\), and \(s\gg d\). The first \(a\) rows are the native rows. Each of the next \(a\) rows has \(2s/T\) disjoint sets of \(T\) head entries and \(2s/L\) disjoint sets of \(L\) suffix entries available to reverse. An additional skew signed permutation on \(d\) suffix positions is fixed throughout. The last \(d\) rows are fixed as well.

For an even number \(m\) of sets, start \(y=(1/2,\ldots,1/2)\) in \([0,1]^m\) with \(\sum y_i=m/2\). Given the indices \(F\) of the unfrozen coordinates, use the stochastic differential
\[
             dy_i=dW_i-|F|^{-1}\sum_{j\in F}dW_j
             \quad (i\in F).
\]
Here the \(W_i\) are independent standard Brownian motions. Freeze coordinates when they reach zero or one, then use the new \(F\) on the next face. Frozen coordinates have zero differential. The sum stays fixed. If any coordinates are free there are at least two, since the sum and all frozen values are integral. Each finite face stage is well defined as a stopped linear Brownian motion. In particular there are at most \(m\) changes of face.

Give each middle row two independent copies of this diffusion, one on each panel, with drivers independent between rows as well. On set \(i\), multiply its original signs by \(1-2y_i\). Cells outside the selectable sets retain their assigned values. This affine map gives a continuous matrix martingale in the sign cube. Its starting matrix has zero entries on exactly the selectable sets and equals the prescribed signs elsewhere. No terminal law is used to define the coefficients.

Each free coordinate has instantaneous variance \(1-1/|F|\ge1/2\). A coordinate started at \(1/2\) is a Brownian motion run on its quadratic-variation clock until it hits an endpoint. If it is unfrozen at time \(t\), this Brownian motion has stayed inside \((0,1)\) for at least \(t/2\). On any unit time interval the probability of staying there is at most \(q=\Pr(|N(0,1)|<1)<1\), uniformly in the starting point. Consequently the probability that any coordinate of the matrix remains unfrozen is at most \(n^2 q^{\lfloor t/2\rfloor}\), by a union bound over the drivers. In this normalization absorption occurs in \(O(\log n)\) diffusion time with probability at least \(1-n^{-A}\) for every fixed \(A>0\), with a constant depending on \(A\). This is a bound on Brownian time. At absorption, permutation symmetry and the fixed sum give a uniform subset of size \(m/2\) in each panel of each middle row.

## Which inner products stay zero throughout

For an assigned pair the head correlation is \(a-2T\sum y_i=a-2s\). The suffix correlation before taking the native minus sign is \(b-d-2L\sum y_i=a-2s\). This proves the assigned orthogonality at every time. At absorption the distances from every signed native row in the respective panels are at least \(s\) and \(s+d/2\), as in the [distance proof](two_panel_motion.md#the-signed-square).

For a pair of different source labels outside the exceptional set of the [cube calculation](two_panel_motion.md#cubes-on-which-most-row-pairs-cancel), its original head inner product on each selectable cube is zero. The two multipliers are constant on the cube even when the rows have reached different faces, so the contribution is still zero. On a selectable suffix fibre the same argument applies to rows with different factor labels. The fixed skew part of the suffix has the two possible factor-label exceptions computed in the source proof. Thus every pair of source labels outside those exceptions has its original zero inner product for the whole trajectory, including pairs in the middle bank. Pairs incident with one of the last \(d\) rows have total probability \(O(d/n)\). On the column axis a pair outside the selectable and skew positions has exactly the same score at every time, so the column count in that proof applies unchanged. These are bounds for the event that the chosen pair fails at *some* time, with the pair sampled from the whole square. In particular they hold at arbitrary stopping times.

This diffusion chooses its middle rows independently once the native and bottom rows are fixed. In the terminal square the column-pair failure probability is \(\Theta(s/n)\). The upper bound counts pairs meeting the changed columns. For the lower bound, resampling one middle row changes the relative signs in many column pairs while every other row's contribution is fixed. The [conditional resampling argument](two_panel_motion.md#different-masks-and-what-the-common-support-costs) gives \(p_c\ge(2-o(1))s/n\). Speeding up this diffusion cannot change its terminal probabilities.

## How many columns can a group of rows change near the target?

Consider two terminal sign squares \(X,Y\) which agree outside the same \(k\) rows. This includes two possible continuations after the other rows have been fixed. Let \(R,S\) be the two \(k\)-row arrays and assume \(RR^{\mathsf T}=nI_k\). Join two column labels when their inner products in \(R\) and \(S\) differ, and let \(E\) be the number of edges. Since the exterior is the same, every edge is a failed column pair in \(X\) or \(Y\). If \(k^2E<n^2\), there is an orthogonal matrix \(U\) of order \(k\) such that
\[
    \#\{j:S_{:,j}\ne U R_{:,j}\}
        \le \frac{2kE/n}{1-k^2E/n^2}.
\]
For example, if each square has at most \(Cn\) failed column pairs and \(k=o(\sqrt n)\), one common orthogonal transformation accounts for the changes on all but \(O_C(k)\) columns. The number of entries that change sign can still be large. The estimate measures changes of the relative column vectors within these rows.

To find \(U\), sample \(k\) columns \(I\) with weight \(\det(R_{:,I})^2/n^k\). Cauchy–Binet gives their generating polynomial
\[
        \det\big(R\,\operatorname{diag}(t_1,\ldots,t_n)\,R^{\mathsf T}/n\big)
          =\sum_I \frac{\det(R_{:,I})^2}{n^k}\prod_{j\in I}t_j .
\]
At \(t_j=1\) the determinant is one. Differentiating once there gives \(\Pr(j\in I)=k/n\). Differentiating in two distinct variables gives \(\Pr(j,l\in I)=(k/n)^2-(R_{:,j}^{\mathsf T}R_{:,l}/n)^2\). Thus with probability at least \(1-Ek^2/n^2\) the sample has no internal edge. The expected sum of degrees of sampled columns is \(2kE/n\), so some sample without an internal edge has degree sum at most the ratio displayed above.

The sampled columns span \(\mathbb R^k\), and their Gram matrices in \(R\) and \(S\) agree, including the diagonal because the entries are signs. Consequently \(U=S_{:,I}R_{:,I}^{-1}\) is orthogonal. For any column \(j\) having no edge into \(I\), its inner products with this basis also agree. This forces \(S_{:,j}=UR_{:,j}\). All exceptional columns belong to the union of the sampled neighborhoods, whose size is bounded by the degree sum. This argument applies to any coupling of the \(k\) rows and permits the other rows to be arbitrary.

If each column has few discrepancies, **every column** must agree after a common orthogonal transformation. More generally, let \(P\) be the orthogonal projection onto the row span of \(R\), let \(\mu=\max_j P_{jj}\), and let \(\Delta\) be the maximum degree of the graph above. The two column Grams are equal whenever \(4\mu\Delta<1\). This form allows an arbitrary row Gram for \(R\). For \(RR^{\mathsf T}=nI_k\) it says that changing the Gram requires some column to acquire discrepancies with at least \(n/(4k)\) other columns. If each full square has at most \(D\) failed partners at every column, then \(8kD<n\) guarantees equal column Grams.

Here is a certificate that proves the assertion. Put \(V=I-P\). Write \(\Omega\) for the symmetric set of directed edges and \(\Pi_\Omega\) for the operation which keeps entries on \(\Omega\) and sets all others to zero. On symmetric matrices \(W\) supported on \(\Omega\), the linear map
\[
       W\longmapsto \Pi_\Omega(PW+WP-PWP)
\]
has norm at most \(3\mu\Delta\) for the maximum-entry norm. The two single products have this bound with coefficient one because \(|P_{ij}|\le\mu\). For the double product use \(\|Pe_i\|\le\sqrt\mu\) and \(\|W\|_{\rm op}\le\Delta\|W\|_{\max}\). Thus the equation \(W=\Pi_\Omega P+\Pi_\Omega(PW+WP-PWP)\) has a symmetric solution with \(\|W\|_{\rm op}\le\mu\Delta/(1-3\mu\Delta)<1\).

The matrix \(Z=V(I+W)V\) is positive semidefinite, has kernel \({\rm im}(P)\), and vanishes on \(\Omega\) by the equation for \(W\). Hence \({\rm tr}(ZS^{\mathsf T}S)={\rm tr}(ZR^{\mathsf T}R)=0\). Positivity puts the row span of \(S\) in \({\rm im}(P)\). Every column of \(S^{\mathsf T}S-R^{\mathsf T}R\) now belongs to that space and has at most \(\Delta\) nonzero entries. For \(v=Pv\), each \(|v_i|^2\le\mu\|v\|^2\), so a nonzero such vector needs at least \(1/\mu\) entries. The Gram difference vanishes. Equality of the two Grams gives an isometry between the column spans, which extends to an orthogonal transformation on the full \(k\)-dimensional row-coordinate space.
