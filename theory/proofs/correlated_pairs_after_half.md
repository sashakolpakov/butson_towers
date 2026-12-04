# Signing a half-size row frame with few failed pairs on both axes

For every fixed \(0<x<1/4\) and all sufficiently large \(4\mid n\), a controlled diffusion can install \(a=n/2-\Theta(n^{1-x})\) orthogonal sign rows and \(q=\Theta(n^{1-x})\) orthogonal sign columns at the same order. Their canonical fractional completion \(X\) has \(a+q\ge n/2+c n^{1-x}\) singular values equal to \(\sqrt n\). From \(X\) a continuous bounded martingale finishes at a sign matrix \(Y\), with every installed entry fixed and \(\mathbb E Y=X\). For uniform distinct pairs chosen independently of this **same** terminal matrix,
\[
 p_r=O(n^{-x}),\qquad p_c=O(n^{-x/2}\sqrt{\log n}).
 \tag{1}
\]
The probabilities count ordinary nonzero inner products. Signs and permutations used to put ones on a prescribed border preserve them. A variation also preserves the exact design margins throughout the final diffusion. [Fixed margins](correlated_pair_margins.md)

## Source orders and the three blocks of columns

Put \(D=n^{1-x}\). Take the uniform dyadic \(Q=(\log n)^{o(1)}\), divisible by four, for which every positive multiple of \(Q\) through \(n\) is a Hadamard order. Choose a prime \(t\) in \([n^x/(200Q),n^x/(100Q)]\) and put \(m=Qt\). We can choose \(t\) together with a prime \(p\) such that \(n/2-2D<a=p+1\le n/2-D\) and \(p\equiv n-1\bmod Q^2t\). Then \(a\) is a Paley order and \(b=n-a=mq\), where both \(m,q\) are Hadamard orders. Write \(d=b-a\). We have \(2D\le d<4D\) and \(4d<q=O(d)\) for large \(n\). [Uniform dyadic order bound](friable_packet_orders.md#the-uniform-bound)

To see the simultaneous prime choice, discard \(t\mid n-1\), which excludes \(O_x(1)\) primes. At the other moduli the residue is reduced. In the notation of Perelli, Pintz and Salerno, use interval exponent \(1-x>3/5\), and choose a level exponent strictly between \(x\) and \(1/2-x\). This is possible precisely in the asserted range. Take their large parameter to be \(n\), their left endpoint \(n/2-2D-1\), and their tested length \(D\). All the moduli \(Q^2t\) are below their level, even with its logarithmic divisor. Their equation (2) bounds the sum of the absolute progression errors by \(O_A(D/(\log n)^A)\). The prime number theorem on the interval for \(t\) gives total main term \(\gg_x D/(Q^2\log n)\). Higher prime powers in the \(p\)-interval contribute \(O_x(\sqrt n\log^2 n)\) across these moduli. Indeed a prime power \(j\) can occur only at primes \(t\mid n-1-j\), a positive integer at most \(n\) with \(O_x(1)\) prime divisors of this size. The main term exceeds both errors. [Perelli, Pintz and Salerno, pp. 529–530](https://www.numdam.org/article/ASNSP_1984_4_11_4_529_0.pdf#page=3)

Take \(H_b=H_m\otimes H_q\), with the first column of \(H_m\) all ones. Call the first physical coordinate in this tensor product the tag. Each of the other tag columns is balanced, and the product of two distinct tag columns is balanced. These are the only tag identities used below. The \(q\) columns \(J\) with first label zero are shared by \(m\) copies of every row \(w_g\) of \(H_q\). Call these \(m\) larger rows class \(g\). Write \(h_i\) for the larger-source row at label \(i\) before orienting it. Retain \(a\) labels, put \(B_i=\rho_i h_i\) there, and collect the \(d\) omitted rows in \(D_1\). The fixed native rows are \([A_i,-B_i]\), where the \(A_i\) are all the rows of a Hadamard matrix of order \(a\). For this construction the \(\rho_i\) can be chosen as independent fair signs.

Fix the remaining entries of \(J\) to the stacked panels \(T\) and \((D_1)_J\). In the \(a\)-row panel \(T\), place \(m-3\) copies of each \(w_g\), followed by \(u=3q-d\) rows. On the last \(u\) rows use any \(q\) orthogonal sign columns of length \(u\), with independent random column signs there. Such columns exist by the general partial frame theorem, since \(4\mid u\) and \(q\le4u/11\). This gives \(T^{\mathsf T}T=aI\). Together the installed columns have Gram \(nI\), and the native rows have Gram \(nI\). [Partial frames](partial_row_join.md)

## The fractional center

Put \(P=[A,-B]\), \(F=[T;(D_1)_J]\), and \(G=F^{\mathsf T}F=aI+(D_1)_J^{\mathsf T}(D_1)_J\). With the native rows on top, the canonical completion has lower block
\[
                   FG^{-1}(nE_J^{\mathsf T}-P_J^{\mathsf T}P).
\]
Here \(E_J\) includes the named column positions in the full coordinate space. The two summands of the full square act on orthogonal initial spaces, the first the row span of \(P\) and the second the span of \((I-P^{\mathsf T}P/n)E_J\). The Gram of the latter frame is \(G/n\). This verifies the singular values, the prescribed columns, and orthogonality of the installed lines to all other lines at \(X\). [Canonical completion and path](diffusion_across_half.md#the-canonical-completion)

If \(s_g\) labels of class \(g\) are omitted, \(G w_g^{\mathsf T}=(a+s_gq)w_g^{\mathsf T}\). For \(l\notin J\), expand \(-P_J^{\mathsf T}P_l=\sum_g c_g(l)w_g^{\mathsf T}\). At a head column \(c_g(l)=\sum_{i\in g\ {\rm retained}}\rho_i A_i(l)\). At a suffix column it is the negative of the retained sum of a noninitial tag column, times a common sign. For the omissions below we may arrange simultaneously
\[
 \max_{g,l}|c_g(l)|=O(\sqrt{m\log n}),\qquad
 \max_l\sum_g c_g(l)^2=O(n).
 \tag{2}
\]
For heads, Hoeffding gives the first assertion. For a fixed head the class sums are independent, and for \(0<\lambda<1/2\) the Gaussian integral and \(\cosh z\le e^{z^2/2}\) give \(\mathbb E\exp(\lambda c_g(l)^2/m)\le(1-2\lambda)^{-1/2}\). Multiplying across \(q\) classes gives an exponentially small upper tail at \(Cmq=C b\), sufficient for every head. The estimates for the suffix are given below.

On copies of \(w_g\), including omitted donor traces, the free entries therefore have magnitude at most \(q\max|c_g|/a=O(\sqrt{\log n/m})\). For every residual row of \(T\), its independent column signs give the same bound with high probability on all cells, since
\[
 \|G^{-1}P_J^{\mathsf T}P_l\|^2
   =\sum_g q c_g(l)^2/(a+s_gq)^2=O(1/m).
\]
Fix successful choices. Every free entry of \(X\) is \(O(\sqrt{\log n/m})\). After dephasing at a native row and a column of \(J\), the one-row, one-column canonical center has nested action spaces in those of \(X\). The chord to \(X\) stays in the cube and under the spectral cap. The rotation by a bounded Brownian angle on two new directions described in the linked construction gives a continuous stochastic path to the same \(X\). The terminal signing below uses the cube without a spectral cap. [Path to the center](diffusion_across_half.md#a-continuous-path-through-the-centers)

## A sign square whose two sets of failures can be counted

First form the square
\[
             Y_0=\begin{pmatrix}
                  A&-B\\ A&B\\ U&V
                  \end{pmatrix},
 \tag{3}
\]
with \(d\) bottom rows. Before any edits the column Gram has diagonal blocks \(2aI+U^{\mathsf T}U\) and \(2bI-2D_1^{\mathsf T}D_1+V^{\mathsf T}V\), and off-diagonal block \(U^{\mathsf T}V\).

Omit \(\lfloor d/m\rfloor-1\) complete tag classes. Split the remaining \(r=m+(d\bmod m)\) omissions as evenly as possible between two fresh classes. Thus \(m\le r<2m\), \(4\mid r\), and \(r=o(d)\). Choose the required subsets of tags in those two classes uniformly. At every nonzero tag column its sums on these subsets are \(O(\sqrt{m\log n})\) simultaneously by sampling without replacement and a union bound. The other classes have zero sum at such a column. This proves (2) for the suffix.

For each of these \(r\) individual omitted rows \(h_v\), use two bottom rows \([z_v,h_v]\) and \([-z_v,h_v]\). Construct the columns of the \(r\)-by-\(a\) array of \(z_v\)'s by repeating the members of an orthogonal sign frame of length \(r\) and size \(\gg r\) as evenly as possible. This part of the bottom exactly cancels the \(r\) individual contributions to \(-2D_1^{\mathsf T}D_1\), and contributes zero across panels. In the remaining \(d-2r\) rows take the columns of \(U,V\) from disjoint halves of an orthogonal sign frame of that length and size \(\gg d\), balancing repetitions on each panel. Both lengths here tend to infinity through multiples of four, so the cited partial-frame bound applies. In particular \(U^{\mathsf T}V=0\) in (3). The only column pairs still able to fail share a repeated frame word on one of the panels, or share the same physical tag on the suffix. Distinct tag columns have zero inner product on a complete omitted class. These events have combined frequency \(O(1/m+1/r+1/d)=O(1/m)\).

In every complete retained class assign \(m-3\) distinct native labels \(v\) uniformly to the prescribed middle positions of trace \(w_g\). At each such position put the row \(\rho_v[A_v,B_v]\). It already has the required trace. Fill all other middle positions by the remaining native partners from (3) in any bijective order, applying independent fair whole-row signs. Give each bottom row an independent fair whole-row sign as well. Now overwrite just the entries on \(J\) of these exceptional middle and bottom rows with the prescribed columns. The edits lie in \(O(q+d+m)=O(q)\) rows and the \(q\) columns of \(J\). Row permutations and whole-row signs preserve pair counts on both axes. Before the edits the first two panels of rows have only matched native-partner failures, apart from pairs involving bottom rows. Consequently the resulting raw law has
\[
                 p_r^{\,0}=O(q/n),\qquad p_c^{\,0}=O(1/m+q/n)
\]
on every outcome. This step uses the same signs and the same square for both counts.

## Restoring the exact martingale mean

Write \(Z\) for the raw mean. On a good middle row in a completely retained class, the suffix mean outside \(J\) is zero, as it is at \(X\). On the head it is \(m^{-1}\sum_{i\in g}\rho_i A_i\), while the corresponding row of \(X\) has coefficient \(q/a\). The discrepancy is at most \(d/a\) per entry. The other free rows have mean zero off \(J\) by their fair row signs. On them the discrepancy is \(O(\sqrt{\log n/m})\) by (2). All installed entries have exactly the required values.

There is a way to correct the mean while retaining the better row estimate. For each free row \(i\) put \(\theta_i=2\|X_i-Z_i\|_\infty\). Draw a single uniform number \(U_*\) independent of the raw square. Replace row \(i\) only if \(U_*\le\theta_i\), using a sign row of mean \(Z_i+(X_i-Z_i)/\theta_i\). A zero threshold needs no replacement. Every requested mean lies in the cube for large \(n\), since the raw free means are \(o(1)\) there, and the installed coordinates still have their prescribed signs. This yields mean \(X\) exactly. The chance that a uniform row pair is touched is at most \(2\sum_i\theta_i/n=O(q/n)\). The chance of any replacement is at most \(\max_i\theta_i=O(\sqrt{\log n/m})\). Applying these bounds on the two axes proves (1). A finite sign law with this mean has a continuous martingale realization by Brownian conditional expectation. [Construction of the signing martingale](weighted_line_rounding.md#a-continuous-martingale-and-full-support)

## Variant using two smaller factors

The fixed-margin proof uses a dyadic tag width in the same interval for $m$, together with a different omission pattern. Take \(L\) dyadic and \(K=4\cdot9^j\), both \(\asymp n^y\), with \(x+y<13/60\), and use \(H_q=H_L\otimes H_K\otimes H_z\). In the prime step take \(a=h(p+1)\) with \(h\in\{1,2\}\) different from \(n\bmod3\), in the progression modulo \(mLKQ/h\) from the [fixed-radical prime progression](diffusion_across_half.md#the-words-and-the-fixed-columns). The interval divided by the totient has exponent at least \(1-2x-2y-o(1)>17/30\). Write \(d=u_LL+u_KK\) with \(0\le u_K<L/4\), using \(\gcd(L,K)=4\) and \(d\gg LK\). In disjoint sets of \(z\)-slices choose \(u_L\) disjoint whole \(L\)-fibres and \(u_K\) disjoint whole \(K\)-fibres in the base of size \(q\). There is room to do this since \(d<q/4\), \(LK=o(q)\), and a half of the slices suffices for either collection. Choose one Walsh row tag for each fibre and omit its rows at that tag. Thus every class loses at most one label. At a nonzero tag column \(|c_g|\le1\) and \(\sum_g c_g^2\le d\). Equation (2) follows. In (3) all \(d\) bottom rows can now use two disjoint frame palettes, since the omission Gram vanishes for pairs differing on both the \(L\) and \(K\) coordinates. The raw column bound gains an \(O(1/L+1/K)\) term.

Here take \(m-3\) distinct retained labels in **every** class. The mean over its \(m-s_g\) retained labels, \(s_g\in\{0,1\}\), differs from the appropriate coefficient \(q/(a+s_gq)\) by \(O(d/n+1/m)\) per head entry after summation. Both suffix means off \(J\) are \(O(1/m)\). Only the residual middle and bottom rows require the larger mean correction. This proves the same two-axis bounds with \(O(n^{-y})\) added on columns. The fixed-margin construction makes a different choice of the row signs and performs one more repair.

## Why this signing rule still misses exact orthogonality

A good middle word and its own native row have inner product of magnitude \(d\) in every raw outcome. There are \(a-O(q)=(1/2-o(1))n\) such disjoint pairs. Changing other rows leaves all these failures in place. To repair the raw square to any Hadamard matrix while keeping its native rows, at least \(d/2\) positions in each of those middle rows must change, since a single sign flip changes its inner product by two. Even when edits to both members are permitted, at least \((1/4-o(1))nd\) edits are necessary in total. In the exact-mean law above all good rows survive together whenever \(U_*>\max_{\rm good}\theta_i=O(d/n+1/m)\). Its full-matrix success probability is therefore at most \(O(n^{-x})\). Neither a positive lower bound on that probability nor the strict mixed-pair bound \(1/(n-1)\) has been obtained. [Pair criterion](gram_pair_threshold.md)

## Measuring the effect of the diffusion on an actual pair

At a matrix of means \(z\in[-1,1]^{n\times n}\), let \(\Phi(z)\) be the probability of orthogonality for a fair choice of axis and a uniform distinct pair under **independent** sign rounding. This is a polynomial, affine in each physical entry. For row indices \(i,j\), their summand before averaging is the coefficient of \(v^{n/2}\) in
\[
       \prod_{\ell=1}^n
       \left(\frac{1-z_{i\ell}z_{j\ell}}2+
             \frac{1+z_{i\ell}z_{j\ell}}2\,v\right).
\]
Use transposes for a column pair. At a sign matrix this polynomial gives the actual fraction of orthogonal pairs.

Let \(M_t\) be any continuous bounded coordinate martingale from \(X\) to a sign matrix \(Y\). Write \([M_u,M_v]\) for the quadratic covariation of two distinct cell coordinates. Itô's formula gives the exact change in success probability
\[
       \mathbb E\Phi(Y)-\Phi(X)
        =\sum_{u<v}\mathbb E\int \partial_{uv}\Phi(M_t)\,
                                      d[M_u,M_v]_t .
\]
There are no diagonal terms. The polynomial derivatives are bounded at fixed order, and each coordinate has integrable quadratic variation by boundedness, which justifies the terminal limit. In particular changing the individual clocks alone while keeping all cross-variations zero cannot change the probability. More generally, any subset of coordinates with pathwise zero pairwise cross-variations ends at independent signs. Apply the product rule to every squarefree monomial on the subset. Its expectation at absorption is the product of the starting means, which determines the joint law of those signs.

In the present construction \(\Phi(X)=1/8+o(1)\). Indeed, two installed rows or two installed columns are orthogonal. Every other tested pair contains a free line. On the free coordinate positions of that line, of which there are at least \(c n\), the pair products under independent rounding are independent signs with probabilities bounded away from zero and one. Their sum has largest atom \(O(n^{-1/2})\): for indicators of the positive products the modulus of the characteristic function is bounded by \(\exp(-c'n\sin^2(t/2))\), whose integral on \([-\pi,\pi]\) is \(O(n^{-1/2})\). The independent products at the other positions cannot increase the largest atom. The installed pairs contribute \((\binom a2+\binom q2)/(n(n-1))\to1/8\). By (1) the actual martingale has \(\mathbb E\Phi(Y)=1-o(1)\). Its integrated cross-variation with the displayed weights is therefore \(7/8+o(1)\). The disjoint failing pairs above explain why even this increase is insufficient for existence.
