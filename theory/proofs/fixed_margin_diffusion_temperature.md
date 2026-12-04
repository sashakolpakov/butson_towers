# How strongly must the diffusion weight energy?

Let \(n=4m\), \(v=n-1\), and let \(U\) be the uniform law on labelled
binary \(v\)-by-\(v\) cores with every row and column sum \(2m-1\).
Write \(F=\|GG^{\mathsf T}-mI-(m-1)J\|_F^2\) and \(M=n^2(n-1)/16\).
The endpoint of the exponential energy guide has law
\(\pi_\beta(G)\propto e^{-\beta F(G)}\), with \(\beta\ge0\).
At every sufficiently large admissible order, its energy satisfies
\[
 \begin{array}{ll}
 F/M\longrightarrow1\text{ in }L^1, & \beta n\longrightarrow0,\\
 F/M\longrightarrow0\text{ in }L^1, & \beta n\longrightarrow\infty .
 \end{array}
\]
For every fixed \(B<\infty\), if \(\beta n\le B\), the probability of
\(F<c_B n^3\) is at most \(e^{-c_B n}\) for some \(c_B>0\) and all
sufficiently large \(n\). Thus \(\beta n\to\infty\) is necessary and
sufficient for subcubic energy in probability. The proof leaves the
limiting fraction at \(\beta n\to c\in(0,\infty)\) undetermined.
A polynomial improvement, \(F\le n^{3-\gamma}\) with fixed \(\gamma>0\)
and probability bounded away from zero, requires
\(\beta n=\Omega_\gamma(\log n)\). The result
concerns the exact endpoint law and gives no algorithm for evaluating
its posterior drift. [Definition of the diffusion](fixed_margin_diffusion.md)

## A lower tail under the uniform law

For \(0<\delta<1\), there are absolute \(c,C>0\) such that
\[
 U\{F\le(1-\delta)M\}
       \le \exp(Cn\log n-c\delta^2n^2).                            \tag{1}
\]
First take an \(n\)-square matrix \(H\) of independent uniform signs.
Put \(D=\|HH^{\mathsf T}-nI\|_F^2\). If \(D\le(1-\delta)n^2(n-1)\),
split the rows into two sets \(A,B\) of size \(n/2\). Averaging over
the splits, each unordered pair crosses with probability
\(n/[2(n-1)]\). Some split therefore satisfies
\(\|AB^{\mathsf T}\|_F^2\le(1-\delta)n^3/4\).

For any fixed split let \(K=A^{\mathsf T}A\). The top-half Gram
defect is at most \(D\), so \(\operatorname{tr}K=n^2/2\) and
\(\operatorname{tr}K^2\le n^3/2+D\le3n^3/2\). Condition on \(A\);
only values with this latter bound can contribute. Discard the
eigenvalues of \(K\) above \(12n/\delta\), obtaining \(K'\).
The lost trace is at most \(\delta\operatorname{tr}K^2/(12n)
\le\delta n^2/8\). Stack the remaining rows into an independent sign
vector \(x\) and put \(Q=I_{n/2}\otimes K'\). Its quadratic form
\(x^{\mathsf T}Qx\) is at most \(\|AB^{\mathsf T}\|_F^2\), whereas
\[
 \mathbb E[x^{\mathsf T}Qx\mid A]=\operatorname{tr}Q
       \ge(1-\delta/4)n^3/4,\qquad
 \|Q\|_{\rm op}\le12n/\delta,\qquad \|Q\|_F^2\le3n^4/4 .
 \]
The Hanson–Wright inequality bounds the chance of the required downward
deviation by \(2e^{-c\delta^2 n^2}\). The union over splits costs at
most \(2^n\). [Rudelson and Vershynin, Theorem 1.1](https://arxiv.org/abs/1306.2872)

Now condition \(H\) on an all-plus first row and column and on the
required margins of its binary core \((H_{\rm core}+J)/2\). The
border costs \(2^{-(2n-1)}\) in probability. Each core row has the
required weight with probability at least \(1/(v+1)\), since this
weight is a binomial mode. Given the row sums, the most frequent
column-sum vector is the balanced one. Indeed, for two columns whose
sums differ by at least two, fix every other entry. Rows needing
exactly one further one give a binomial coefficient for allocating
these ones between the two columns. Moving one unit toward balance
increases that coefficient. Summing over the fixed entries and
iterating gives the assertion. There are at most \((v+1)^v\)
column-sum vectors, so the full conditioning event has probability
at least \(2^{-(2n-1)}(v+1)^{-2v}\). Under this conditioning the
core is uniform and \(D=16F\), proving (1).

## Mean energy and the cost of guidance

The stationary switch estimate gives
\[
 \mathbb E_U F\le
 \frac{v(v-1)m^2(m-1)}{(2m-1)(2m-3)}
     = M\left(1+\frac{1}{2m-3}\right).
\]
With \(Y=(1-F/M)_+\), integrating (1) gives
\(\log\mathbb E_U e^{c'n^2Y^2}\le C'n\log n\) for an absolute
\(0<c'<c\). The entropy inequality then gives, for every endpoint law
\(\nu\) on the same cores,
\[
 \mathbb E_\nu Y^2
 \le\frac{D_{\rm KL}(\nu\|U)+C'n\log n}{c'n^2}.                    \tag{2}
\]
Entropies use natural logarithms. In particular,
\(\mathbb E_U|F/M-1|=O(\sqrt{\log n/n})\), by the identity
\(|F/M-1|=F/M-1+2Y\). A fixed proportional decrease in mean energy
therefore needs \(\Omega(n^2)\) relative entropy.
[Stationary drift bound, (9)](signed_birkhoff_walk.md#a-uniform-drift-bound-above-cubic-energy)

The same cost applies to a controlled observation stopped at any time
\(T\). Given its final field, sample a core from the ordinary uniform
prior's posterior at that field. Under the ordinary observation the
output law is exactly \(U\). Under a bounded adapted additional drift
\(b_t\), Girsanov's formula and data processing bound the output's
relative entropy by \(\tfrac12\mathbb E\int_0^T\|b_t\|^2\,dt\), with
expectation under the controlled law. Equation (2) thus rules out a
fixed proportional decrease with \(o(n^2)\) integrated squared drift.
[Observation law and path entropy](fixed_margin_diffusion.md)

For \(\beta n\to0\), Jensen's inequality gives
\[
 D_{\rm KL}(\pi_\beta\|U)
 =-\beta\mathbb E_{\pi_\beta}F-\log\mathbb E_U e^{-\beta F}
 \le\beta\mathbb E_U F=o(n^2).
\]
The decreasing weight gives \(\mathbb E_{\pi_\beta}F\le\mathbb E_U F\).
Equation (2) and the same absolute-value identity prove the first limit.
For the other limit, a constructed core has energy \(g_*\le n^{2+o(1)}\).
The Gibbs variational inequality, with that point mass as competitor,
gives \(\mathbb E_{\pi_\beta}F\le g_*+\log|\Omega|/\beta\), where
\(\Omega\) is the set of cores. Since \(|\Omega|\le2^{v^2}\), the
right side is \(o(n^3)\) when \(\beta n\to\infty\). This proves the
second limit. Existence of a zero-energy state at all these orders
remains open. [Construction of the benchmark core](cropped_core.md)

## Counting cores of subcubic energy

For any \(\epsilon_n\to0\), the sharper counting bound is
\[
 U\{F\le\epsilon_n n^3\}\le 2^{-(1/2-o(1))n^2}.                   \tag{3}
\]
To see this, consider first a rank-\(s\) orthogonal projector \(P\) on
\(\mathbb R^n\). At most \(2^{n-s+o(n)}\) sign vectors \(x\) satisfy
\(\|Px\|^2\le\epsilon n\) as \(\epsilon\to0\), uniformly in \(s,P\).
Write \(P=A^{\mathsf T}A\) with orthonormal rows. By Cauchy–Binet
some set \(I\) of \(s\) pivot columns has
\(|\det A_I|\ge\binom ns^{-1/2}\ge2^{-n/2}\). Put
\(L=\log(1/\epsilon)\). All singular values are at most one, so only
\(O(n/L)\) can be below \(e^{-L/4}\). Fix the signs outside \(I\)
and subtract one feasible word from all others, omitting empty fibers.
The pivot differences have norm at most \(2\sqrt n\). Their projections
onto the right singular directions above the cutoff have norm at most
\(2\sqrt{\epsilon n}\,e^{L/4}=2\sqrt n\,e^{-L/4}\).
In the remaining \(O(n/L)\) directions a ball of radius \(2\sqrt n\)
has a net of mesh \(\sqrt n\,e^{-\sqrt L}\) with
\(\exp(O(n/\sqrt L))\) points, by volume comparison. Words assigned to
the same point differ at \(o(n)\) positions, since their squared
Euclidean distance is four times their Hamming distance. Each such
ball contains \(\exp(o(n))\) sign words. Counting the free signs
outside \(I\) proves the projector bound. In particular the error in
the exponent has the uniform form \(\omega(\epsilon)n+O(1)\) with
\(\omega(\epsilon)\to0\).

If \(D\le\epsilon n^3\), each prefix of \(j\) rows has at least
\(j-4\epsilon n\) squared singular values at least \(n/2\).
Each smaller value contributes \(n^2/4\) or more to the prefix Gram
defect. The sum over arriving rows of their squared inner products
with all earlier rows is \(D/2\). Thus all but \(O(\sqrt\epsilon\,n)\)
arrivals have this sum at most \(\sqrt\epsilon\,n^2\). Their projections
onto the preceding right singular subspace for values at least \(n/2\)
have squared norm at most \(2\sqrt\epsilon\,n\), where the cutoff
refers to *squared* singular values. After choosing the exceptional
positions in at most \(2^n\) ways, the projector bound allows
\(2^{n-j+o(n)}\) next rows at each ordinary prefix of \(j\) rows,
and \(2^n\) at each exceptional one. Multiplication gives at most
\(2^{(1/2+o(1))n^2}\) labelled squares. The fixed-margin conditioning
above preserves this exponential rate, proving (3) after setting
\(\epsilon=16\epsilon_n\) (one may increase it to \(1/n\) if needed).
In particular, any law putting probability \(1-o(1)\) on such a band
costs at least \((\log2/2-o(1))n^2\) nats relative to \(U\), by
applying data processing to the indicator of the band.

This count also gives a bound at fixed temperature scale. Since
\(d\pi_\beta/dU\le e^{\beta\mathbb E_U F}\), if
\(\limsup\beta n<8\log2\), every band \(F\le\epsilon_n n^3\) with
\(\epsilon_n\to0\) has Gibbs probability \(e^{-\Omega(n^2)}\) or
less. Indeed \(\beta\mathbb E_U F=(\beta n)(1+o(1))n^2/16\), so the
tilt cannot offset the exponent in (3). In the other direction, when
\(\beta n\to b>0\), the variational upper bound above gives
\(\limsup\mathbb E_{\pi_\beta}F/M\le\min(1,16\log2/b)\).

## The cost of lowering energy within two rows

Write \(B=\beta n\). Choose a uniformly random pair of
nonborder rows of the bordered sign square \(H\), independently of
the square. Condition on the pair labels and all the other rows.
The column sums determine the two entries in each agreement column
and the set \(T\) of disagreement columns. On \(T\) one row is a sign
word \(z\) and the other is its negative. The common row sums require
exactly \(t/2\) plus signs in \(z\), with \(t=|T|\); every such word
gives a valid core. Let \(A\) be the matrix of the other rows on \(T\).
Writing the chosen rows as their common part plus and minus \(z\)
(extended by zero outside \(T\)), their squared inner products with
any other row sum to twice the square from the common part plus twice
the square from \(z\). Their inner product with one another is fixed.
Since \(D=16F\) counts ordered pairs, the conditional Gibbs law is
proportional to \(\exp(-\beta\|Az\|^2/4)\).

If \(D\le\epsilon n^3\), the following three conditions hold with
probability at least \(1/2\) over the row pair, uniformly for
sufficiently small \(\epsilon>0\) and large \(n\).

1. \(t\ge n/3\). Otherwise the two rows have inner product \(n-2t>n/3\).
   The fraction of such pairs is \(O(\epsilon/n)\) by the bound on \(D\).
2. \(\|Az\|^2\le\sqrt\epsilon\,n^2\). Each entry of \(Az\) is half
   the difference of the inner products of the corresponding row with
   the chosen pair. If \(W_i\) is the sum of squared off-diagonal inner
   products of row \(i\), then \(\|Az\|^2\le(W_i+W_j)/2\).
   Averaging gives at most \(D/(n-1)\), and Markov's inequality applies.
3. \(A^{\mathsf T}A\) has at least \(t-4\epsilon n-1\) eigenvalues
   at least \(n/2\). Indeed the squared Gram defect of the \(t\)
   selected columns of \(H\) is at most \(D\). Deleting the two
   chosen rows subtracts the rank-one matrix \(2zz^{\mathsf T}\).
   The claim follows by restricting the high-eigenvalue subspace
   to \(z^\perp\).

We bound the conditional probability of these three conditions.
The first and third depend only on the fixed rows. Assume that some
balanced \(z_0\) realizes the second as well. For any word satisfying
the second, its squared projection onto the subspace in the third
is at most \(2\sqrt\epsilon\,n\). In the complementary subspace,
of dimension at most \(4\epsilon n+1\), cover the radius-\(\sqrt n\)
ball by a net of mesh \(\epsilon^{1/4}\sqrt n\). Its cardinality is at
most \((1+2\epsilon^{-1/4})^{4\epsilon n+1}\). Two words assigned to
the same point differ in \(O(\sqrt\epsilon\,n)\) positions. Counting
that Hamming ball bounds the log number of such words, and hence the
log of their total unnormalized Gibbs weight, by
\[
 C\sqrt\epsilon\log(1/\epsilon)n+C\log(1/\epsilon).
\]

To lower-bound the conditional partition sum, fix \(0<q<1/2\).
Starting from \(z_0\), independently flip a uniform choice of
\(\lfloor qt/2\rfloor\) plus sites and the same number of minus sites.
This gives at least \(\exp(t h(q)-O(\log n))\) equally likely balanced
words \(z'\), where \(h(q)=-q\log q-(1-q)\log(1-q)\).
The error is uniform in \(q\): for \(k=t/2\) and \(\ell=\lfloor qk\rfloor\),
\(\log\binom k\ell\ge k h(\ell/k)-\log(k+1)\) and rounding changes
\(k h(q)\) by at most \(k h(1/k)=O(\log n)\).
Their mean is a scalar multiple of \(z_0\) of magnitude at most one.
Their covariance has operator norm at most \(8q\): in each half of
size \(k=t/2\) the diagonal variance is at most \(4q\) and each
off-diagonal covariance is minus that variance divided by \(k-1\).
The two halves are independent. Since \(\operatorname{tr}(A^{\mathsf T}A)
=(n-2)t\), we get
\[
 \mathbb E\|Az'\|^2\le \sqrt\epsilon\,n^2+8qnt .
\]
By Jensen's inequality the log partition sum is therefore at least
\[
 t\,[h(q)-2Bq]-(B/4)\sqrt\epsilon\,n-O(\log n).
\]
Choose \(q=e^{-2B-2}\), so \(h(q)-2Bq\ge2q\). With
\(\epsilon=e^{-K(B+1)}\) for a sufficiently large absolute \(K\),
both \(C\sqrt\epsilon\log(1/\epsilon)\) and \(B\sqrt\epsilon\) are
less than \(q/10\). Comparing the two weights and using \(t\ge n/3\)
bounds the conditional probability of the three conditions. When no
\(z_0\) exists this probability is zero. Every square with
\(D\le\epsilon n^3\) meets them for at least half its row pairs.
Thus for \(0\le B\le\log n\),
\[
 \pi_\beta\{16F\le e^{-K(B+1)}n^3\}
     \le \exp[-c n e^{-2B}+C'\log n] .
\]
Fixed \(B\) gives the claimed cubic lower bound. For a polynomial
improvement of exponent \(\gamma>0\), take
\(B\le\min(1/4,\gamma/(2K))\log n\). The cutoff then exceeds
\(16n^{3-\gamma}\) at large \(n\), and the probability tends to zero.

For the probability of an exact Gibbs endpoint there is a simpler
explicit constant. Each zero-energy core has exactly
\(\binom{n-1}{2}m^2\) legal rectangle switches, all giving energy
\(8(m-1)\). The resulting squares differ in four cells from that
core. Since two distinct labelled Hadamard matrices differ in at
least \(n\) cells, these sets of neighbors are disjoint when \(n>8\).
Comparing just their Gibbs weights with those of the exact cores gives
\[
 \pi_\beta(F=0)\le
 [1+\tbinom{n-1}{2}m^2 e^{-8(m-1)\beta}]^{-1}.
\]
It also holds if there is no exact core. A probability bounded away
from zero therefore requires \(\beta n\ge2\log n-O(1)\) for the
raw endpoint. A decoder can change the success probability by
recovering a nearby matrix. [Switch count and increment](signed_birkhoff_walk.md)
· [Minimum Hamming distance and decoding](hadamard_decoding_radius.md)

## A uniformly chosen row or column pair

Choose the axis with equal probabilities and then two distinct labels
uniformly on that axis of the bordered \(n\)-square, including the
border label. Let \(S\) be the sum of the numbers of failed unordered
pairs on the two axes. The failure probability is
\(p_\beta=\mathbb E_{\pi_\beta}S/[n(n-1)]\). Every imperfect square
has \(S\ge n\). [Pair-count inequality](gram_pair_threshold.md)

The one-switch count above gives a temperature requirement for
\(p_\beta<1/(n-1)\) even if the probability of an exact square is
small. Put \(a=\pi_\beta(F=0)\) and
\(R=\binom{n-1}{2}m^2e^{-8(m-1)\beta}\). The one-switch neighbors
have Gibbs mass \(aR\). Each has \(4(m-1)\) failed row pairs: each of
the two switched rows gains one failed pair with each of the \(2(m-1)\)
other rows that distinguish the switched columns. Transposition gives
the same count for columns. Thus \(S=2n-8\) on those neighbors, and
\[
 n(n-1)p_\beta\ \ge\ n(1-a)+(n-8)aR .
\]
For \(n>8\) the strict pair target requires \(a>0\) and
\(R<n/(n-8)\). Equivalently it requires
\[
 \beta n>
 \frac{n}{8(m-1)}
 \log\!\left[\binom{n-1}{2}m^2(1-8/n)\right]
 =2\log n-\tfrac12\log32+o(1).
\]

There is a sufficient bound **conditional on existence**. Fix
\(\delta>0\) and consider any sequence of orders admitting a Hadamard
matrix. At \(\beta\ge(\tfrac12\log2+\delta)n\), the exact endpoint
has both \(p_\beta\le e^{-c_\delta n^2}\) and
\(\pi_\beta(F=0)\ge1-e^{-c_\delta n^2}\) for all sufficiently large
orders in the sequence. To see this, normalize an existing matrix;
its core contributes weight one to the partition sum. Every positive
core energy is at least \(n\). In the range \(0<F\le n^2\), (3) and
\(|\Omega|\le2^{v^2}\) bound the number of cores by
\(2^{(1/2+o(1))n^2}\). Their total weight is at most this count times
\(e^{-\beta n}\). The total weight of cores with \(F>n^2\) is at most
\(2^{v^2}e^{-\beta n^2}\). Divide by the partition sum and use
\(p_\beta\le\pi_\beta(F>0)\). The unconditional benchmark
\(F\le n^{2+o(1)}\) supplies neither the weight-one term nor the
strict chosen-pair estimate. [Fixed-margin energy gap](gram_pair_equality.md#the-regular-binary-design-energy)

A recent fixed-Gram count improves the sufficient inverse temperature
to \(\beta\ge A n/\log n\) for an absolute \(A\), still conditional on
existence. Indeed \(F=k\) permits at most \(k/2\) unordered row failures,
since each nonzero integral row-intersection defect occurs twice in \(F\).
Each failure specifies a position and an integer inner product of magnitude
at most \(n\) in the bordered row Gram. Listing these pairs with blank
padding gives at most \((Cn^3)^k\) Grams at energy \(k\ge1\). Each fixed
Gram has at most \(\exp(C_0 n^2/\log n)\) labelled integer realizations
by Blackthorn's Theorem 2.2. If \(F=0\) is attainable, the partition sum
is at least one. All positive energies are at least \(n\), so
\[
 \pi_\beta(F>0)
 \le \exp(C_0 n^2/\log n)
        \sum_{k\ge n}\exp[-(\beta-\log(Cn^3))k]
 \le \exp(-c n^2/\log n)
\]
for large \(n\) and sufficiently large \(A\). In particular the exact
endpoint has \(p_\beta=o(1/n)\) along every sequence of orders admitting
a Hadamard matrix. The stronger estimate counts the possible nonzero
Grams and the realizations of each separately.
[Blackthorn, Theorem 2.2](https://doi.org/10.5281/zenodo.24643017) ·
[Direct guide for the total pair count](fixed_margin_pair_diffusion.md)
