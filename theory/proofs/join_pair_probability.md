# Pair failures when joining two nearby Hadamard orders

Let \(a<b\) be Hadamard orders, \(n=a+b\), and \(d=b-a\). Fix an
order-\(a\) Hadamard matrix \(A\) and two \(a\times b\) sign matrices
\(B,C\) with \(BB^{\mathsf T}=CC^{\mathsf T}=bI_a\). Write
\[
 H=\begin{pmatrix}U&B\\ C^{\mathsf T}&Z\end{pmatrix},
 \qquad U=SAT ,
\]
where \(S,T\) are diagonal sign matrices. Write \(p(H)\) for the fraction
of the \(n(n-1)\) unordered pairs, counting both axes, whose ordinary
inner product is nonzero. A sampler uses one square for all its pair
tests. The [pair bound](gram_pair_threshold.md) gives
\(\Pr(HH^{\mathsf T}=nI)\ge 1-(n-1)\mathbb E p(H)\).

**Independent orientations.** Suppose \(a,b\to\infty\) and \(a/b\to1\).
Choose all \(2a\) signs in \(S,T\) independently and uniformly. With
probability at least \(1-\exp(-c n)\), **every** sign choice for \(Z\)
satisfies \(p(H)>1/200\), for an absolute \(c>0\) and all sufficiently
large orders along the sequence. The three initial arrays can vary
arbitrarily with the order. In particular, searching the entire corner
after observing the switches still leaves a positive fraction of failed
pairs. The [nearby-order result](partial_row_join.md) supplies splits
with \(a/b\to1\) at every sufficiently large \(4\mid n\).

## Reaching the pair threshold on one axis

There is a nonsingular square at every sufficiently large multiple of
four in which a uniformly chosen column pair fails with probability
\((1+o(1))/(n-1)\). Its column defects consist entirely of disjoint
pairs and triangles. The row defects admit an exact description in
the same square.

Use the [near-half decomposition](partial_row_join.md) to choose
Hadamard orders \(a<b\) with \(a+b=n\) and \(d=b-a=o(n)\).
In particular \(0<d\le a\) for large \(n\). Write \(H\) for a Hadamard
matrix of order \(a\), and \([J\;K]\) for one of order \(b\), with
\(J\) of width \(a\) and \(K\) of width \(d\). Let \(D\) consist of
any \(d\) distinct columns of \(H\), in any order. Put
\[
     Y=\begin{pmatrix}H&H&D\\J&-J&K\end{pmatrix},\qquad
     V=\begin{pmatrix}D\\K\end{pmatrix}.
\]
Sums and differences of the first \(a\) pairs of columns span the
whole top coordinate space and the copy of \(\operatorname{im}J\)
in the bottom space. The bottom projections of the remaining columns
are the independent columns of \(K\), perpendicular to \(J\).
This proves that \(Y\) is nonsingular.

Write \(L=H^tD/a\), a coordinate inclusion. Direct multiplication gives
\[
     Y^tY=\begin{pmatrix}
       nI_a&-dI_a&aL\\
       -dI_a&nI_a&aL\\
       aL^t&aL^t&nI_d
     \end{pmatrix}.
\]
The graph of nonorthogonal columns has \(a-d\) isolated edges and
\(d\) triangles. Thus
\[
       e_c=a+2d=\frac{n+3d}{2},\qquad
       (n-1)p_c=1+\frac{3d}{n}.
\]
For fixed \(0<\epsilon<13/30\) the near-half bound gives
\(d=O_\epsilon(n^{17/30+\epsilon})\), hence an excess
\(O_\epsilon(n^{-13/30+\epsilon})\) in the last display.

There is an exact cost on the other axis. Between two different rows
the inner product in \(Y\) equals the inner product of the corresponding
rows of \(V\), with its sign reversed if both rows are in the bottom
part. This follows from \(HH^t=aI_a\) and \(JJ^t+KK^t=bI_b\).
Since \(V^tV=nI_d\), for each row \(v_i\) of \(V\),
\[
            \sum_j |\langle v_i,v_j\rangle|^2=nd .
\]
Each term is at most \(d^2\). Counting the term at \(i\) shows that
every row of \(Y\) has at least \(\lceil n/d\rceil-1\) failed partners.
In particular \((n-1)p_r\ge\lceil n/d\rceil-1\). When \(d=o(n)\)
the normalized column probability tends to one from above, while the
normalized row probability diverges. This conclusion holds for every
choice of the two source matrices and their selected columns.

The small components of the column graph cannot be repaired independently.
Their column spans are mutually perpendicular and fill \(\mathbb R^n\).
Each contains one direction supported in the top \(a\) coordinates.
An edge contains one direction supported in the bottom \(b\) coordinates,
and a triangle contains two. This follows by taking the sum and
difference of the first two columns and, for a triangle, subtracting
its top part from the third column. Consider the direct sum of \(m\)
component spans, \(t\) of them triangles. It has dimension \(2m+t\).
The trace of top-coordinate projection on it is \(m\). Every unit
vector obtained by normalizing a sign column has squared top mass
\(a/n\), so an orthonormal sign basis of this sum would give
\[
                       m=\frac{a(2m+t)}n,\qquad md=at.
\]
Every nonempty collection repaired as a separate block must therefore
contain a multiple of \(a/\gcd(a,d)\) components. In particular it
contains at least \(a/d\) components, a quantity tending to infinity
in the near-half decomposition. This counts how many old subspaces a
repair block must connect; it places no lower bound on the number
touched by a single new column.

### Small correlations while approaching the column threshold

Fix \(0<\sigma<13/60\) and \(17/30+\sigma<\eta<1-\sigma\).
At every sufficiently large \(4\mid n\) there is a nonsingular square
\(Y\) with
\[
 (n-1)p_c=1+O(n^{\eta+\sigma-1}),\qquad
 \max_{i\ne j}|(Y^{\mathsf T}Y)_{ij}|
       =O\big(\max(n^\eta,n^{1-\sigma/2})\big)=o(n).
\]
At the same time every off-diagonal row inner product is
\(O(n^{\eta/2}\sqrt{\log n})\). The column statement counts the
nonorthogonal pairs and bounds the size of every one.

Choose a power of four \(s\asymp n^\sigma\), and put
\(Q=2^{\lceil C\log n/\log\log n\rceil}\) with \(C\) large enough
for the dyadic Hadamard existence bound. In the interval
\((n/2+n^\eta-1,n/2+2n^\eta-1]\) choose a prime
\(p\equiv n-1\bmod sQ\). Indeed \(sQ\) is a power of two and the
residue is odd. For some fixed \(\delta>0\),
\(n^\eta/\phi(sQ)\ge n^{17/30+\delta}\) at all large \(n\).
Corollary 1.5 of Chen, Gupta and Li gives von Mangoldt weight
asymptotic to \(n^\eta/\phi(sQ)\) in this interval and residue class.
The total weight of higher prime powers is \(O(\sqrt n\log^2 n)\).
Thus \(b=p+1\) is a Paley order, \(a=n-b\) is divisible by \(sQ\),
and \(a/s\) is a Hadamard order. We have \(2n^\eta<d=b-a\le4n^\eta\).
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1) ·
[Dyadic existence bound](symmetric_hadamard_orders.md)

Write \(s=2^{2t}\). Index the Walsh matrix \(H_s\) by pairs
\((x,y)\in\mathbb F_2^t\times\mathbb F_2^t\) and put
\(f(x,y)=(-1)^{x\cdot y}\). Its Walsh transform at \((u,v)\) is
\(2^t(-1)^{u\cdot v}\), by summing first over \(y\). Take a Hadamard
matrix \(F\) of order \(a/s\) and form the two order-\(a\) matrices
\[
       H=H_s\otimes F,\qquad H'=(\operatorname{diag}(f)H_s)\otimes F.
\]
The entries of \(H_s^{\mathsf T}\operatorname{diag}(f)H_s\) are
Walsh coefficients of \(f\) at sums of two labels. Since
\(F^{\mathsf T}F=(a/s)I\), each column of \(H^{\mathsf T}H'\)
has exactly \(s\) nonzero entries, all of magnitude \(a/\sqrt s\).

For the square \(Y\) above take \(D\) to be a uniformly sampled list
of \(d\) distinct columns of \(H'\). Independently choose \(d\) distinct
columns \(K\) of the order-\(b\) source in uniform random order and give
them independent fair signs. Let \(J\) contain the other \(a\) columns.
Every resulting \(Y\) has full rank by the same sums-and-differences
argument. The first \(2a\) columns give exactly \(a\) nonzero inner
products, all equal to \(-d\) on matched labels. The last \(d\)
columns are mutually orthogonal. Since \(J^{\mathsf T}K=0\), their
inner products with each copy of the first \(a\) are \(H^{\mathsf T}D\).
Consequently
\[
   e_c=a+2ds,\qquad (n-1)p_c=1+\frac{(4s-1)d}{n},\qquad
   \max_{i\ne j}|(Y^{\mathsf T}Y)_{ij}|=\max(d,a/\sqrt s).
\]
The total squared correlation on the \(2ad\) pairs between the first
\(2a\) and last \(d\) columns is \(2\|H^{\mathsf T}D\|_F^2=2a^2d\).
This identity holds for any sign choice of \(D\) when \(H\) is Hadamard
and \(J^{\mathsf T}K=0\). If at most \(2ds\) of those pairs are nonzero,
their maximum magnitude is at least \(a/\sqrt s\). The construction
attains this lower bound for every choice of labels.

For two different top rows, the inner product is given by their
restrictions to \(D\). It is a sample without replacement from the
\(a\) pointwise products of the two complete rows of \(H'\), half of
each sign. The bottom row inner products, up to a minus sign, have
the same description with \(b\) in place of \(a\). A cross pair is a
sum of \(d\) independent fair signs conditional on the chosen columns,
by the signs on \(K\). Hoeffding's bound and a union bound show that,
with probability tending to one, the maximum absolute value over all
distinct row pairs is at most \(C_1\sqrt{d\log n}\) for an absolute
\(C_1\). For each row the sum of its squared off-diagonal correlations
is \(d(n-d)\), by the identity for \(V\) above. Hence, on this event,
every row has at least \((n-d)/(C_1^2\log n)\) nonorthogonal partners.
In fact each row pair is orthogonal with probability \(O(d^{-1/2})\).
For a balanced population of size \(N=a\) or \(b\) the probability is
\(\binom{N/2}{d/2}^2/\binom Nd=O(d^{-1/2})\) by Stirling's formula
since \(d=o(N)\). The cross-pair probability is
\(2^{-d}\binom{d}{d/2}\). Thus \(p_r\) tends to one in probability.
[Hoeffding, §6](https://doi.org/10.1080/01621459.1963.10500830)

The Gram eigenvalues are independent of the sampled columns. In the
top space perpendicular to \(D\) the eigenvalue of \(YY^{\mathsf T}\)
is \(2a\), with multiplicity \(a-d\). In the bottom space perpendicular
to \(K\) it is \(2b\), with multiplicity \(b-d\). In the remaining
space, pair the normalized columns of \(D\) and \(K\) by their common
index. The resulting \(d\) two-dimensional blocks are
\[
                \begin{pmatrix}3a&\sqrt{ab}\\\sqrt{ab}& b\end{pmatrix}.
\]
Indeed the two diagonal blocks in row coordinates are
\(2aI+DD^{\mathsf T}\) and \(2bI-KK^{\mathsf T}\), and the cross
block is \(DK^{\mathsf T}\). As \(b/a\to1\), the two eigenvalues
of each displayed block divided by \(n\) tend to \(1\pm1/\sqrt2\).
The singular-value condition number of \(Y\) therefore tends to
\(1+\sqrt2\).

### How many columns must change on both sides?

Fix the column bases of the two source matrices of orders \(a<b<2a\).
In any Hadamard matrix of order \(n=a+b\), at least \(\lceil a/2\rceil\)
columns have both their top \(a\) entries and their bottom \(b\) entries
outside the respective signed source bases. When \(b/a\to1\), this
requires new patterns on both sides in at least \((1/4-o(1))n\) columns.

First take all columns whose top segment is a signed source column.
Their contributions to the top row Gram, divided by \(a\), sum to an
operator \(M\) on \(\mathbb R^a\). In the normalized top source basis
it is diagonal, with integer entries counting uses of each direction.
Among the remaining columns take those with a bottom source segment.
Two such columns cannot use the same bottom direction because a bottom
inner product of magnitude \(b\) cannot be cancelled by the top \(a\)
entries. Their bottom segments are therefore mutually orthogonal, so
their top segments are too. Their contribution after division by \(a\)
is an orthogonal projector \(P\) on \(\mathbb R^a\).

Let \(Z\) contain the top segments of the \(t\) remaining columns. It has
size \(a\times t\), and the full top row Gram gives
\[
               ZZ^{\mathsf T}/a=(n/a)I_a-M-P .
\]
Since \(2<n/a<3\), neither \(n/a\) nor \(n/a-1\) is an eigenvalue of
\(M\). Thus \(\ker Z^{\mathsf T}\) meets both \(\ker P\) and
\(\operatorname{im}P\) trivially. Its dimension is at most
\(\min(\operatorname{rank}P,a-\operatorname{rank}P)\le\lfloor a/2\rfloor\).
Consequently \(t\ge\operatorname{rank}Z\ge\lceil a/2\rceil\).

### The exact optimum if only columns are tested

At any order \(n\), let \(k\) be the largest number of mutually
orthogonal sign vectors of length \(n\), and write \(n=sk+u\) with
\(0\le u<k\). Over **all** square sign matrices, allowing singular
ones, the minimum possible number of nonorthogonal column pairs is
\[
              (k-u)\binom{s}{2}+u\binom{s+1}{2}.                 \tag{2}
\]
Indeed, the graph joining orthogonal columns contains no clique of
size \(k+1\). Turán's theorem bounds its edge count by that of the
complete \(k\)-partite graph with part sizes as equal as possible.
Taking \(s\) or \(s+1\) copies of each vector in a largest
orthogonal set realizes every edge in that bound. This proves (2).
For the nonsingular join above, its own maximum orthogonal subset
has size \(a\), and its disjoint edges and triangles attain precisely
the Turán count for that value of \(a\).

In particular, a law on unrestricted square sign matrices can have
\(p_c<1/(n-1)\) at an even order if and only if there exist more than
\(n/2\) mutually orthogonal sign vectors of that length. A direct
proof of necessity deletes one endpoint of every bad edge of a draw
with fewer than \(n/2\) bad edges. For sufficiency, duplicate
\(n-k\) different vectors of an orthogonal \(k\)-set, keeping the
originals. This creates exactly \(n-k\) bad column pairs. Strict
control after sampling the axis uniformly requires control of both
Grams of the same draw.

## How many cross pairs must fail?

Put \(X=UC\), \(G=X+BZ^{\mathsf T}\), and \(M=C^{\mathsf T}U^{\mathsf T}B\).
The entries of \(G\) are the inner products between a top row and a
bottom row of \(H\). Let \(K\) count its nonzero entries, let \(T_X(k)\)
be the sum of the \(k\) largest squared entries of \(X\), and let
\(\|M\|_1\) denote the sum of the absolute values of all entries. Set
\(R=\langle X,G\rangle_F\) and \(L=(a^2 b-\|M\|_1)_+\).
The row Grams give \(\|X\|_F^2=a^2 b\) and
\(\|BZ^{\mathsf T}\|_F^2\le b\|Z\|_F^2=b^3\). Hence
\[
 R\ge a^2b-\|M\|_1,\qquad
 \|G\|_F^2\le 2R+bnd,\qquad
 R^2\le T_X(K)\|G\|_F^2 .
\]
The first inequality pairs \(M\) with the signs of \(Z\). The second
follows by expanding \(\|G-X\|_F^2\). For \(L>0\), the function
\(r^2/(2r+bnd)\) is increasing for \(r\ge L\). Including the trivial
bound at \(L=0\) gives
\[
                      T_X(K)\ \ge\ \frac{L^2}{2L+bnd}.             \tag{1}
\]
This deterministic inequality also applies when the switches and corner
are chosen together. Transposition gives the same test for cross pairs
of columns, with \(U^{\mathsf T}B\) in place of \(X\).

## The independent-switch estimate

Write \(F=\|M\|_1/(ab^2)\). Its expectation tends to
\(s=\sqrt{2/\pi}\), uniformly in the initial arrays. Indeed, each
entry of \(M/a\) has the law of \(y^{\mathsf T}Ax/a\) for two independent
uniform sign vectors. Conditional on \(x\), the coefficients \(Ax/a\)
have squared sum one. Their maximum absolute value tends to zero in
probability by the sign-sum tail bound and a union bound over \(a\)
coordinates. The product formula for the conditional characteristic
function then gives a standard normal limit. The second moment is one,
so the absolute first moment converges as well.
[Derivation for the three blocks](partial_row_join.md#an-absolute-value-test-before-solving-for-the-corner)

For any fixed \(\eta>0\), the probability of
\(|F-\mathbb EF|>\eta\) is at most \(C_\eta\exp(-c_\eta a)\).
With either switch vector fixed, \(F\) is convex and
\(1/\sqrt a\)-Lipschitz in the other vector for Euclidean distance.
A change \(h\) in that vector changes \(M\) by a matrix of Frobenius
norm \(b\sqrt a\,\|h\|_2\), and the sum of its absolute entries is
at most \(b\) times this norm. Apply convex Lipschitz concentration on
the sign cube conditionally on the first vector, then apply it to the
conditional mean as a function of the first vector. That function too
is convex with the same Lipschitz constant. The mean and median forms
of the concentration bound differ by \(O(1/\sqrt a)\) here.
[Talagrand, concentration in product spaces](https://www.numdam.org/item/PMIHES_1995__81__73_0/)

Consequently the right side of (1), divided by \(a^2b\), is at least
\((1-s)/2-\eta\) except on an exponentially small event, for every
fixed \(\eta>0\) and all sufficiently large \(n\). Here
\(L/(a^2b)=(1-(b/a)F)_+\), \(b/a\to1\), and \(nd/a^2\to0\).

We can bound how much of \(\|X\|_F^2\) a small set of entries carries.
Take \(k=\lfloor\gamma ab\rfloor\). The statistic
\(V=\sqrt{T_X(k)}/(a\sqrt b)\) depends only on \(T\), since the signs
in \(S\) multiply whole rows. It is the maximum of Euclidean norms of
coordinate restrictions of a linear function of \(T\). It is convex
and \(1/\sqrt a\)-Lipschitz because
\(\|A\,\mathrm{diag}(h)C\|_F=\sqrt{ab}\,\|h\|_2\). Thus it also
concentrates about its mean with exponentially small tails for fixed
deviations. Each entry of \(X\) in absolute value has the law of
\(|W_a|\), where \(W_a\) sums \(a\) independent signs. For any \(t>0\),
the sum of the largest \(k\) squares is at most \(kat^2\) plus the sum
of all excesses over \(at^2\). Consequently
\[
 \limsup(\mathbb EV)^2\le \limsup\mathbb EV^2
        \le \gamma t^2+\mathbb E(N^2-t^2)_+ ,
\]
where \(N\) is standard normal. For the last step \(W_a/\sqrt a\)
converges in law to \(N\) and has fourth moment at most three.

Take \(t=5/2\) and \(\gamma=1/90\). With \(\phi\) the normal density
and \(\overline\Phi\) its upper tail, integration gives
\(\mathbb E(N^2-t^2)_+=2[t\phi(t)+(1-t^2)\overline\Phi(t)]\).
The bound \(\overline\Phi(t)\ge t\phi(t)/(1+t^2)\) follows by
integration by parts. It puts our upper bound below
\(t^2/90+4t\phi(t)/(1+t^2)<0.094\), whereas \((1-s)/2>0.101\).
Outside an event of probability \(\exp(-\Omega(a))\), (1) therefore
forces \(K>k\) for every corner. Transposing and taking a union bound
gives the same count for cross pairs of columns. These two counts
contribute more than \(2\lfloor ab/90\rfloor/[n(n-1)]\) to \(p(H)\),
which exceeds \(1/200\) for large \(n\).

A coupling that succeeds must change the distribution of the switches
substantially. Let \(P\) be the independent-switch law and \(Q\) any
law on the same orientations for the fixed three arrays. If a choice
of corners under \(Q\) has \(\mathbb E_Q p(H)=o(1)\), then with
\(Q\)-probability \(1-o(1)\) the switches admit a corner with
\(p(H)\le1/200\). The \(P\)-probability of this event is exponentially
small. Applying the log-sum inequality to the event and its complement
gives \(D(Q\|P)=\Omega(n)\). If the two switch vectors each remain
uniform, this divergence equals their mutual information. This gives
a necessary amount of dependence for this sampler. Which coupling
could achieve the strict pair bound remains open.

## Switching the two banks with the same random signs

Let \(x\) be uniform on \(\{-1,1\}^a\). Use \(x\) as the diagonal of \(S\) and \(Px\) as the diagonal of \(T\), for any fixed signed permutation \(P\). The two banks then determine one another, but the absolute-sum limit is the same as for independent switching. With \(M=C^{\mathsf T}(SAT)^{\mathsf T}B\), put
\[
             F=\frac{1}{ab^2}\sum_{i,j}|M_{ij}|.
\]
For each fixed \(\eta>0\), uniformly in \(A,B,C,P\), we have
\[
 \Pr\!\left(\left|F-\sqrt{2/\pi}\right|>\eta\right)
          \le C_\eta e^{-c_\eta a}
\]
for all sufficiently large \(a\), for sign donors satisfying the displayed Gram identities. In particular, if \(a/b\to1\), every sign corner has mixed pair-failure rate greater than \(1/200\) with probability \(1-\exp(-\Omega(n))\). The proof of the cross-pair estimate used only concentration of \(F\) and the separate one-bank bounds on the largest squared entries of \(UC\) and \(U^{\mathsf T}B\). Those one-bank statistics have the same marginal laws here.

**The size of a typical entry.** Absorb the fixed permutation and signs of \(P\) into the row orders and signs of the donors. This writes \(M=C^{\mathsf T}\operatorname{diag}(x)G\operatorname{diag}(x)B\), where \(G\) is an order-\(a\) Hadamard matrix and \(CC^{\mathsf T}=BB^{\mathsf T}=bI\) still hold. For independent uniform column labels \(i,j\), let \(c=C_{:,i}\), \(v=B_{:,j}\), \(w_k=c_kv_k\), and \(H=\operatorname{diag}(c)G\operatorname{diag}(v)\). The selected entry divided by \(a\) is \(x^{\mathsf T}Hx/a\). We have \(\mathbb E_{i,j}ww^{\mathsf T}=I\) by the row Gram identities. The diagonal term \(m=\sum_k G_{kk} w_k/a\) therefore has mean square \(1/a\) over the labels.

Let \(K\) be hollow with \(K_{kl}=G_{kl}G_{lk}\) for \(k\ne l\). Conditional on the labels, the remaining quadratic form has mean zero and variance
\[
  v_{ij}=\frac1{a^2}\sum_{k<l}(H_{kl}+H_{lk})^2
         =1-\frac1a+\frac{w^{\mathsf T}Kw}{a^2}.
\]
By Cauchy–Schwarz and isotropy,
\(\mathbb E_{i,j}(w^{\mathsf T}Kw)^2\le a\,\operatorname{tr}(K^2)\le a^3\).
Thus \(v_{ij}\to1\) and \(m\to0\) in probability over the labels, uniformly in the donors.

To check the normal limit, write \(L=(H+H^{\mathsf T})/2-\operatorname{diag}(H)\), where the last term is the diagonal matrix formed from \(H\). The centered form is \(x^{\mathsf T}Lx/a\). Replace the signs one at a time by independent standard normal variables. Conditional on the other coordinates, the form depends affinely on the coordinate being replaced, with random slope \(2\sum_{l\ne k}L_{kl}x_l/a\). This slope has absolute third moment \(O(a^{-3/2})\) for every mixture of remaining signs and normals. Indeed its squared coefficient sum is at most \(4/a\), and its fourth moment is at most three times the square of that sum. For any fixed frequency, Taylor expansion of the characteristic function to second order cancels the first two moments of each replacement. The sum of the absolute remainders over all \(a\) replacements is \(O(a^{-1/2})\), with the constant depending only on the frequency.

Let \(\lambda_k\) be the eigenvalues of \(L\). The fully Gaussian form has the law of \(\sum_k(\lambda_k/a)(g_k^2-1)\) for independent standard normals \(g_k\), since \(\operatorname{tr}L=0\). Its variance is \(2\sum_k\lambda_k^2/a^2=v_{ij}\). Also \(\|L\|_{\rm op}\le\sqrt a+1\), and \(v_{ij}\le2\) directly from the entry formula. Hence \(\sum_k|\lambda_k/a|^3=O(a^{-1/2})\). Expanding the independent Gaussian factors gives characteristic function \(\exp(-t^2 v_{ij}/2)+O_t(a^{-1/2})\) at fixed frequency \(t\). Averaging over the labels and restoring \(m\) now gives a standard normal limit for \(M_{ij}/a\). The absolute first moments converge as well. In fact \(\|M\|_F^2=a^2b^2\) for every switch vector, so the normalized entry has second moment one after averaging over the labels. This proves \(\mathbb EF\to\sqrt{2/\pi}\), and the estimates are uniform in the initial arrays.

**Concentration with one switch vector.** For sign arrays \(R\) of side \(b\), define
\[
      N_R=G\circ(CRB^{\mathsf T})/(ab^2),
\]
where \(\circ\) denotes entrywise multiplication. The dual expression for the entrywise absolute sum is \(F(x)=\max_R x^{\mathsf T}N_R x\). The Hadamard signs preserve Frobenius norm under entrywise multiplication, and
\[
 \|N_R\|_{\rm op}\le\|N_R\|_F\le
 \frac{\|C\|_{\rm op}\|R\|_F\|B\|_{\rm op}}{ab^2}=\frac1a .
\]
Adding \(\|x\|_2^2/a\) to \(F(x)\) replaces the symmetric part of each \(N_R\) by \((N_R+N_R^{\mathsf T})/2+I/a\). Each resulting matrix is positive semidefinite with operator norm at most \(2/a\). On the real cube \([-1,1]^a\) their gradients have norm at most \(4/\sqrt a\). Taking the supremum of the tangent planes of these quadratic forms at points of the cube extends the maximum to a globally convex \(4/\sqrt a\)-Lipschitz function agreeing on the cube. At sign vectors the added term equals one. Convex Lipschitz concentration therefore gives tails of size \(C\exp(-ca\eta^2)\) around the mean at a fixed deviation \(\eta\). [Talagrand’s concentration inequality](https://www.numdam.org/item/PMIHES_1995__81__73_0/)

Conditional on the donors, \(P\) may itself be random provided the switch vector remains uniform given \(P\). This includes every endpoint law invariant under simultaneous coordinate switches on the two banks with a fixed matching of their labels. Indeed, write \(\pi\) for the corresponding permutation and condition on the relative sign vector \(q=t\circ(\pi s)\). Each such fiber is a single orbit of the simultaneous switches, so \(s\) is uniform on it and \(t=\operatorname{diag}(q)\pi s\). The law of \(q\) is arbitrary. For a fixed collection of \(\exp(o(a))\) signed permutations, a union bound gives the same exponentially small probability that even one of them admits a corner with \(p(H)\le 1/200\) when \(a/b\to1\). This permits selecting the permutation from that collection after seeing \(x\).

For an arbitrary endpoint law \(Q\) on \((s,t)\), keep the donors fixed and fix any matching \(\pi\). Define \(Q^\circ\) by retaining the law of \(q=t\circ(\pi s)\) and taking \(s\) conditionally uniform given \(q\). Since \((s,q)\) determines \((s,t)\), relative entropy in natural logarithms satisfies
\[
       D(Q\|Q^\circ)=a\log 2-H_Q(s\mid q).
\]
Let \(V\) be the event that some corner has \(p(H)\le1/200\). At large near-half splits, \(Q^\circ(V)\le e^{-cn}\) for an absolute \(c>0\). The log-sum inequality for \(V\) and its complement gives
\[
       a\log2-H_Q(s\mid q)\ge c n\,Q(V)-\log2 .
\]
Thus a fixed positive chance of reaching such a corner requires a loss of order \(n\) in the conditional entropy of the common signs, even after revealing all relative signs. This holds for every fixed matching of the two banks.

For the [distance to a sign corner](sign_window_join.md#a-distance-test-for-choosing-the-exterior), \(Z_0=-M/b\), and hence \(\|Z_0\|_{1,\mathrm{entry}}/b^2=(a/b)F\). When \(b-a=o(b)\), optimizing over all residual orientations and signs again gives \(T_*/b^2\to2(1-\sqrt{2/\pi})\) in probability, with exponentially small tails at each fixed deviation. The estimate excludes these endpoint laws even if the residual diffusion is chosen after observing both banks.
