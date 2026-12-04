# Pair crossings in fixed-margin cycle diffusion

At every sufficiently large order \(n=4m\), a continuous martingale
starting at the constant binary-coordinate core can freeze
\(\Theta(n^{3/2})\) cells at zero while every row and column pair
intersection stays strictly above its design value. The construction
uses one alternating cycle at a time. At a binary endpoint all
intersections on each axis have mean exactly the design value.
This note gives a crossing estimate for the rest of the path and a
two-row example in which the choice of noise determines the outcome.
At a near-half join of two Hadamard orders, a centered starting
table gives a general obstruction. Even with adaptive cycle choices,
more than one pair in twenty fails with probability tending to one.
For correlated diffusion one can bound how much positive covariation
a successful row would require.
[Pair count and covariance estimates](#what-local-cycle-noise-does-at-a-near-half-join)

## The crossing budget

Put \(v=4m-1,\ r=2m-1,\ \mu=r/v\). Let \(X\) be a continuous
martingale in the \(v\)-square unit cube, with every margin \(r\).
For two distinct rows \(i,k\) define
\[
 Z_{ik}=\sum_j X_{ij}X_{kj}-(m-1).
\]
Define \(Z_e\) analogously for each unordered column pair. At binary
absorption \(T\), write \(S\) for the number of these pairs with
\(Z_e(T)\ne0\). Bordering \(2X_T-J\) by positive signs makes the
corresponding inner products \(4Z_e(T)\). The uniform mixed pair
failure probability is \(p=\mathbb ES/[n(n-1)]\).

Let \(D_C\) have alternating entries \(+1,-1\) on a simple cycle of
the bipartite row-column graph and zeros elsewhere. Suppose the
instantaneous covariance is \(\sum_C a_C D_C\otimes D_C\), where the
rates \(a_C\ge0\) may depend predictably on the past. The second-order
term on a smooth function \(f\) is
\(\tfrac12\sum_C a_C\,\partial_{D_C}^2 f\).
For a row pair set \(b_{eC}=-\sum_j(D_C)_{ij}(D_C)_{kj}\), and
transpose for a column pair. These integers are nonnegative because
the two occupied entries of a cycle in a column have opposite signs.
Itô's formula gives
\[
 dZ_e=dM_e-dA_e,\qquad dA_e=\sum_C b_{eC}a_C\,dt.
\]
Thus every intersection is a supermartingale. In particular a cycle
martingale that ends almost surely in Hadamard cores must have
\(Z_e(t)\ge0\) for every pair throughout its path. Indeed
\(Z_e(t)=\mathbb E[Z_e(T)+A_e(T)-A_e(t)\mid\mathcal F_t]\) before
absorption. Bounded coordinates have integrable total quadratic
variation, which justifies stopping and passage to a binary limit.

Start at \(X_0=\mu J\). Here \(Z_e(0)=b=m/v\) for every pair.
At absorption each \(Z_e\) is an integer. On either axis their sum
is zero by counting pairs of ones in each line. Hence
\(\sum_e\mathbb E A_e(T)=\sum_e b\). For symmetric local time
\(L_e^u\) of \(Z_e\) at level \(u\), Tanaka's formula yields
\[
 \mathbb ES\ \le\ \sum_e\mathbb E\left[
 L_e^0(T)+\int_0^T
 \big(2\mathbf1_{\{Z_e<0\}}+\mathbf1_{\{Z_e=0\}}\big)\,dA_e\right].
 \tag{1}
\]
Indeed \(S\le\sum_e|Z_e(T)|\). The symmetric derivative of
\(|z|\) is zero at zero, so subtracting its drift from the initial
sum gives the integral in (1). A right side below \(n\) implies
\(p<1/(n-1)\). Censoring every cycle for which an affected pair
with \(b_{eC}>0\) has \(Z_e\le0\) removes the integral. Other cycles
can still move that pair through their martingale terms.

There is an exact count as well. Take \(g(z)=\min(1,|z|)\) and define
\(g'_s\) by averaging the one-sided derivatives at its three corners.
Then \(g(b)=b\) and \(g(Z_e(T))\) is the failure indicator. The same
calculation gives
\[
 \mathbb ES=\sum_e\mathbb E\left[
 \int_0^T(1-g'_s(Z_e))\,dA_e+
 L_e^0(T)-\tfrac12L_e^{-1}(T)-\tfrac12L_e^1(T)\right].
 \tag{2}
\]

## A conditional lower bound from cell variances

At any stopping time before absorption write \(x=X_t\).
Use only cycles in the graph of cells with \(0<x_{ij}<1\).
A cell at either endpoint of its interval stays there by the
martingale property. For each remaining cycle define
\(\lambda_C=\mathbb E[\int_t^T a_C\,ds\mid\mathcal F_t]\).
The terminal Bernoulli variance of each cell gives
\[
 \sum_{C\ni(i,j)}\lambda_C=x_{ij}(1-x_{ij}).
 \tag{3}
\]
Over all nonnegative \(\lambda\) satisfying (3) minimize
\[
 D(x)=\min_\lambda\sum_e\left|Z_e(x)-\sum_C b_{eC}\lambda_C\right|.
 \tag{4}
\]
This is a finite linear program. The actual future brackets are
feasible, and their residuals in (4) equal
\(\mathbb E[Z_e(T)\mid\mathcal F_t]\). Since
\(|Z_e(T)|\le m\), we have \(\mathbb E[S\mid\mathcal F_t]\ge D(x)/m\).
A positive minimum rules out almost-surely exact completion by
these cycle martingales. Giving each rectangle weight
\(\mu(1-\mu)/(v-1)^2\) attains zero at the barycenter.
Each cell lies in \((v-1)^2\) rectangles, and the pair total is
\(2\binom v2\mu(1-\mu)/(v-1)^2=m/v\) on either axis. This verifies
the initial moment conditions. Future feasibility involves the
actual faces reached by the process.

## Freezing cells before the first crossing

Index both axes by \(\mathbb Z/v\mathbb Z\).
Choose an even set \(B\) of \(\Theta(\sqrt v)\) shifts whose nonzero
ordered differences are distinct. For an explicit choice, take a
prime \(\sqrt v/8<q<\sqrt v/4\) and the \(q-1\) integers
\[
             2qi+(i^2\bmod q),\qquad 0\le i<q-1 .
\]
All lie below \(v/4\), so equality of two differences modulo \(v\)
is integer equality. From the separation by \(2q\) it implies
\(i-j=k-l\). For a nonzero difference, reduction modulo \(q\)
then gives \(i+j\equiv k+l\pmod q\), forcing \(i=k,\ j=l\).
This is the elementary construction of a Sidon set by
[Erdős and Turán](https://www.renyi.hu/~p_erdos/1941-01.pdf).

Pair the shifts in \(B\) arbitrarily. For each pair \(a,b'\), let
\(P_a,P_{b'}\) be their permutation matrices. The support of
\(P_a-P_{b'}\) splits into simple alternating cycles, and cells from
different pairs are disjoint. On each cycle in succession, add a
scalar Brownian motion times its signed cycle matrix, starting at
zero and stopping on first reaching \(-\mu\) or \(\mu\).
All margins remain fixed and all entries stay in the cube. Throughout,
two distinct rows of \(X-\mu J\) have at most one common occupied
column, by uniqueness of the shift differences. The same holds for
columns. The centered lines sum to zero, so every pair satisfies
\[
                Z_e\ge b-\mu^2=(3m-1)/v^2>0 .
\]
At the end exactly \(v|B|/2\) cells are zero and the same number equal
\(2\mu=1-1/v\). The squared displacement from \(\mu J\) is
\(v|B|\mu^2=\Theta(n^{3/2})\), which is also the decrease in
\(\sum_{ij}X_{ij}(1-X_{ij})\). Both terms of (1) have accumulated
zero. A continuation to binary absorption must account for the
remainder of the initial variance \(v^2\mu(1-\mu)=\Theta(n^2)\).

## Two rows where the choice of noise matters

Let \(G\) be any binary fixed-margin core with two native rows
orthogonal in the bordered signing. Let \(e_c\) be its number of
failed column pairs and let \(G'\) exchange these rows. Start the
continuous process at \((G+G')/2\). There are \(m\) columns of each
orientation \((1,0)\) and \((0,1)\) in the two original rows.
Write \(B_1\) for the first set. All other cells are integral and
freeze. On this face each available simple cycle is a rectangle.
Its increments in the top row have opposite signs in two columns.

Let \(Y_j\) denote the top-row coordinate on \(B_1\). For each
\(D\subseteq B_1\), the products \(\prod_{j\in D}Y_j\) and
\(\prod_{j\in D}(1-Y_j)\) are supermartingales. Their mixed second
derivatives on distinct coordinates are nonnegative, their pure
second derivatives vanish, and every off-diagonal top-row covariance
is nonpositive. This is the continuous version of the negative
correlation inequality for edges incident to one vertex in bipartite
dependent rounding. [Gandhi, Khuller, Parthasarathy and Srinivasan, property P3](https://www.cs.umd.edu/~srin/PDF/2005/depround-dec05.pdf#page=1)

At binary absorption put \(K=\sum_{j\in B_1}Y_j(T)\).
Expanding \(\prod_{j\in B_1}(1+(e^\theta-1)Y_j(T))\) for
\(\theta\ge0\) bounds its expectation by \(((1+e^\theta)/2)^m\).
The complement product gives the other tail. Thus
\[
 \Pr\{|K-m/2|\ge z\}\le2e^{-2z^2/m},\qquad
 \mathbb E K=m/2,\qquad \operatorname{Var}(K)\le m/4 .
\]
The variance bound also follows by summing the nonpositive pair
covariances.

Among the \(2m\) active columns, \(2(m-K)\) switch their old
assignment and \(2K\) keep it. Every pair with one of each changes its
column intersection by one in absolute value, so at least
\(4K(m-K)-e_c\) column pairs now fail. Their expected number is
at least \(m^2-m-e_c\). At every sufficiently large \(4\mid n\) one
can take \(G\) with \(o(n^2)\) failures on both axes. Such a core
has the required orthogonal native row pair. The mixed failure
probability of its cycle rounding is at least \(1/16-o(1)\), and
the realized mixed fraction obeys the same lower bound with
probability tending to one. [All-order fixed-margin construction](fixed_margin_pair_bound.md)

If \(G\) is Hadamard after bordering, exact completion on this face
requires \(K=0\) or \(K=m\). The two product bounds give probability
at most \(2^{1-m}\), even with adaptive cycle selection. For a
correlated process, take a single Brownian scalar \(U\) starting
at \(1/2\), stop at
\(0\) or \(1\), and follow \((1-U)G+UG'\). This preserves the same
margins and returns one of the two equivalent inputs with probability
one. Its increments synchronize all columns of each orientation.

The loss already has the scale of the pair target at a bounded
entrywise distance from a good core, at every sufficiently large
\(4\mid n\). Start at \((1-q)G+qG'\), with \(0<q<1/2\). Now
\(\mathbb E K=m(1-q)\) and \(\operatorname{Var}(K)\le mq(1-q)\).
Each active column switches its old assignment with marginal
probability \(q\). An old failed column pair has probability at most
\(2q\) to change its intersection. Compared to the \(4K(m-K)\)
changed pairs, a change in a previously failed pair costs at most
two in the net increase. Therefore
\[
 \mathbb E[S_{\rm col}(T)-e_c]\ge4m(m-1)q(1-q)-4q e_c.
\]
For a core with \(o(n^2)\) failures on each axis, choose the two
orthogonal rows to have \(o(n)\) old failed partners each. Such a
pair exists because a majority of rows have degree at most four
times the mean, and only \(o(n^2)\) row pairs fail. The row count
can decrease by at most the sum of these two degrees. Taking
\(q=1/m\), the starting mean has total entrywise distance \(nq=4\)
from \(G\). Immediate rounding gives \(G\), whereas cycle absorption
increases the expected mixed failure probability by at least
\((1-o(1))/(n-1)\).

If \(G\) is Hadamard after bordering, the two product bounds give
\[
 \Pr(\text{exact at absorption})\le (1-q)^m+q^m,\qquad
 \mathbb E S\ge4m(m-1)q(1-q).
\]
For \(q=(\log n)/m\), the bordered signed starting matrix is a
convex combination of two Hadamard matrices, with operator norm
at most \(\sqrt n\). They differ in \(4m=n\) entries, giving the
mixture trace deficit \(4nq(1-q)=O(\log n)\). Immediate rounding
recovers \(G\). Continuing to binary absorption gives success
probability \(O(1/n)\) and mixed pair failure probability at least
\((1-o(1))\log n/n\).
[Trace criterion for stopping before absorption](fractional_energy_gap.md#a-trace-test-for-a-diffusion-under-a-spectral-bound)

### The cost of guiding local noise on this face

The upper bound \((1-q)^m+q^m\) on exact recovery is attained. Pair
each column in \(B_1\) with a different column of the other orientation.
Run the resulting rectangles to their binary ends using independent
scalar Brownian motions. The \(m\) top-row bits on \(B_1\) are
independent Bernoulli variables of mean \(1-q\). Recovery occurs
precisely when all \(m\) agree.

At the midpoint \(q=1/2\), the minimum expected quadratic drift
action needed to force exact recovery, relative to a local-cycle
martingale, is \(2(m-1)\log 2\). Here the action is measured in the
driving Brownian coordinates, under the controlled law. As usual for
a drift change, assume the controlled path entropy relative to the
reference is at most half its action. Every local reference gives the
recovery event probability at most \(2^{1-m}\), so a law supported on
that event has relative entropy at least \((m-1)\log 2\).

For equality, use the independent rectangles just described. Let the
first exit choose the orientation freely. Guide each subsequent
Brownian bit to this same orientation. For the target one, Brownian
motion in \((0,1)\) conditioned to exit at one has drift \(1/y\),
by the Doob transform with \(h(y)=y\). The expected integral of
\(1/y^2\) until exit, starting from \(y=1/2\), is \(2\log 2\).
Indeed, apply Itô's formula to \(\log y\) until hitting \(\epsilon\)
or one. The conditioned probability of hitting \(\epsilon\) first is
\(\epsilon/(1-\epsilon)\), by the same transform, so its contribution
\(\epsilon\log\epsilon/(1-\epsilon)\) tends to zero. Reflection gives
the same cost for the target zero. The \(m-1\) guided exits attain
the lower bound.

## What local cycle noise does at a near-half join

Fix a successful signed boundary at the split \(n=a+b\) with
\(a\sim b\) and \(d=b-a=o(b)\). The first \(a\) full rows and columns
are fixed. Use the binary gauge of the free corner and start at the
table constructed close to \(1/2\). The proportion of all unordered
row and column pairs that fail at absorption is, with probability
tending to one, at least
\[
                 \tfrac12 H_2^{-1}(1/2)-o(1).
\]
Here \(H_2(x)=-x\log_2x-(1-x)\log_2(1-x)\), with the inverse on
\([0,1/2]\). In particular the fraction exceeds \(1/20\) for large
orders with probability tending to one. The bound holds for any
continuous coordinate martingale reaching signs with nonpositive
covariations between distinct entries in each row and each column.
Choosing local Brownian cycles using the observed path has this
property. [Construction of the starting table](global_join_marks.md#starting-the-diffusion-close-to-the-constant-table)

For all but \(o(b)\) of the lower rows, the starting binary marginals
on the suffix satisfy \(\sum_{j=1}^b|x_j-1/2|=o(b)\) uniformly.
Indeed the total deviation over the free corner is \(o(b^2)\),
and the pinned bit adds only \(1/2\) per row. For any prescribed
terminal word, take whichever of its ones and zeros are more numerous.
The product of those cell coordinates, or of their complements,
is a bounded supermartingale. By Itô's product formula all drift
terms are nonpositive. At absorption that product is one on the
prescribed event. Each selected factor initially is at most
\(1/2+|x_j-1/2|\); therefore the probability of any particular
word on such a row is at most \(2^{-b/2+o(b)}\).

How many terminal suffixes can have at most \(t<a/2\) failed inner
products against the fixed top \(a\) rows? Let that count be \(N_t\).
Temporarily omit each of the \(a\) equations independently with
probability \(q\). A word counted by \(N_t\) survives with probability
at least \(q^t\). If the omitted set is \(I\), the remaining
coefficient matrix has independent rows by \(BB^{\mathsf T}=bI_a\).
Changing the signs to the binary gauge preserves this rank. The
solutions lie in an affine space of dimension \(d+|I|\), on which
some \(d+|I|\) coordinates determine all the others. There are at
most \(2^{d+|I|}\) binary words. Taking expectations gives
\[
          N_t q^t\le 2^d(1+q)^a,\qquad N_t\le 2^{d+aH_2(t/a)}
\]
by choosing \(q=t/(a-t)\) for \(t>0\); for \(t=0\) the rank bound
alone suffices.

For any fixed \(0<\rho<H_2^{-1}(1/2)\) use
\(t=\lfloor\rho a\rfloor\). Multiplying the atom and count bounds
gives probability \(2^{-\Omega_\rho(b)}\) that a given such row
has at most \(t\) failures. The same argument applies to the right
columns and the native columns using \(CC^{\mathsf T}=bI_a\).
A union bound therefore certifies more than \(t\) failures on every
one of the selected \(b-o(b)\) lines of each axis. Each counted pair
has just one lower row or one right column and is counted once.
There are \(n(n-1)\) pairs across both axes, giving a fraction at
least \(2(b-o(b))t/[n(n-1)]=\rho/2-o(1)\). Taking fixed \(\rho\)
arbitrarily close to the root gives the stated asymptotic bound
in probability. Its constant is approximately \(0.055014\).

### The cost of steering the rectangle diffusion

There are \(G=2^k\) row types with \(G\to\infty\) at the stated
near-half split. The centered starting table has one lower row per
type with \(o(b)\) total deviation from \(1/2\). Indeed the bound
\(O((b/G)T_0)\) per rectangle in the starting-table proof gives
\(O(bT_0)\) over a row type of size \(\asymp b/G\), where
\(GT_0=o(d)\); here \(T_0\) denotes the error parameter in that proof.
Fix one such representative per type. When the noise covariance
is a sum of individual rectangle-cycle covariances, cells in
different representatives have zero covariation. The product
argument therefore applies at once to their \(bG\) bits. Every
prescribed pattern has probability at most \(2^{-bG/2+o(bG)}\).

On these representatives the \(aG\) native equations have independent
coefficient rows, with one physical suffix per representative.
For \(u=\lceil n\sqrt G\rceil=o(aG)\), at most
\(\binom{aG}{u}2^{dG+u}=2^{o(bG)}\) binary patterns fail at most
\(u\) equations. Consequently the reference diffusion has probability
at most \(2^{-(1/2-o(1))bG}\) of ending with at most \(u\) failures
in the whole square. Any controlled law with at most \(n\) expected
failures assigns this event probability at least \(1-n/u=1-o(1)\).
If \(P\) is that law and \(Q\) the reference, applying relative
entropy to the indicator of this event gives
\[
                      D(P\|Q)\ge (\log 2/2-o(1))bG .
\]
Indeed the binary entropy term in the two-outcome divergence is
at most \(\log 2\). This bound measures the change of law needed
from this particular rectangle diffusion. Shared noise across distinct
rectangles can give the representatives nonzero covariation.

### How much positive covariation successful diffusion would need

One can also test a proposed correlated noise directly, including
when it has a different covariance from the local cycles. Consider
one lower row whose initial binary marginals \(x\) have
\(D_x=\sum_j|x_j-1/2|=o(b)\) in the corner gauge. Let \(Y\) be its
terminal binary word under any continuous coordinate martingale, and
let \(p\) be the probability that it satisfies all \(a\) native
equations. Write \(K=\operatorname{Cov}(Y)\). Counting ordered pairs
of distinct coordinates, one has
\[
 \sum_{j\ne l}(K_{jl})_+
       \ \ge\ \frac{p b^2}{8d}
             \left(1-\frac{4D_x}{b}-\frac{2}{\sqrt d}\right)-\frac b4 .
\]
To verify this, let \(L\) and \(x+m\) be the conditional covariance
and mean on success, assuming \(p>0\). Set \(V=\operatorname{tr}L\)
and \(R=\|m\|^2\). The martingale has \(\mathbb EY=x\), and every
binary word satisfies \(\|Y-x\|^2\ge b/4-D_x\). Hence
\(V+R\ge b/4-D_x\) and \(K\succeq p(L+mm^{\mathsf T})\).

Let \(P_0\) project onto the kernel of the \(a\) native equations
in these binary coordinates. Their coefficient matrix after removal
of a common scalar is a signed version \(B'\) of \(B\).
The projection \(I-(B')^{\mathsf T}B'/b\) has constant diagonal
\(d/b\), so all its entries have absolute value at most \(d/b\).
The conditional fluctuations lie in its range, giving
\(\operatorname{tr}(P_0K)\ge pV\).
Writing \(T_K=\sum_{jl}|K_{jl}|\), we therefore have
\(T_K\ge pbV/d\). Also \(T_K\ge m^{\mathsf T}Km\ge pR^2\), since
\(\|m\|_\infty\le1\). If \(R\ge b/(2\sqrt d)\), the second bound
gives \(T_K\ge pb^2/(4d)\). Otherwise the first gives
\(T_K\ge (pb/d)(b/4-D_x-b/(2\sqrt d))\).
The sum of all entries of \(K\) is the variance of the total number
of ones and is nonnegative. Taking half the sum of the absolute
values plus half the sum of the entries, then subtracting the
diagonal trace (at most \(b/4\)), proves the bound.

For a bounded continuous martingale \(X\) with these endpoints,
\(K_{jl}=\mathbb E\langle X_j,X_l\rangle_T\). The expected positive
variation of the bracket, summed on the same ordered pairs, therefore
obeys the bound as well. At the near-half split \(d\to\infty\) and
\(d=o(b)\). A fixed positive chance of satisfying all native equations
on this row already requires positive covariation of order \(b^2/d\).
If the full square succeeds with probability tending to one, all but
\(o(b)\) of its lower rows and right columns must each receive at least
\((1-o(1))b^2/(8d)\) in expected positive variation. This requirement
is in binary entry units and permits arbitrary simultaneous noise.

## The role of the initial coordinate uncertainties

Consider a fixed join \(X=[A\ B;C^{\mathsf T}\ Z]\) with \(a<b\),
\(BB^{\mathsf T}=bI_a\), \(d=b-a\) and \(n=a+b\). Keep the native
lines and the exterior fixed. In binary coordinates for the corner,
suppose the cells are continuous martingales ending at a binary table
at time \(T\). The covariance of the cycle diffusion above has
nonpositive off-diagonal covariations within every physical row:
a simple cycle visits that row on two edges with opposite signs.
Predictable choices of cycles and their rates preserve this property.
The estimates below only need this within-row covariation condition.

At any stopping time \(\sigma\le T\), fix a physical lower row. Write
\(x_j\) for the current binary marginals of its \(b\) suffix bits, let
\(e_j=\min(x_j,1-x_j)\), and put \(M=\sum_j e_j\). A pinned bit
contributes zero. Conditional on the current information, let \(N\)
count the native rows with which this row has nonzero inner product
at the binary endpoint. For any \(0\le t\le a\),
\[
 \Pr(N\le t\mid\mathcal F_\sigma)
 \le \binom at\exp\!\left(-\frac M2+
                            (d+t)\sqrt{\frac{2M}{b}}\right).             \tag{6}
\]
The bound applies to a specified nonpivot row even when the other
rows evolve using its observed history. A random choice of row or
exterior known at \(\sigma\) can be conditioned on in the same way.

To see this, the product of any subset of the binary cells in the row
is a supermartingale. Its Itô drift is a sum of within-row pair
covariations times nonnegative products of other cells. The same
applies to a product of their complements. These bounded processes
allow conditional optional stopping, including by taking limits at
absorption. For any proposed binary word \(w\), the probability of
that entire word is bounded both by the initial product over its
required ones and by the product of the complementary marginals over
its required zeros. Taking the geometric mean gives
\[
          \Pr(w\mid\mathcal F_\sigma)
                \le \prod_{j=1}^b p_j(w_j)^{1/2},
       \qquad p_j(1)=x_j,\quad p_j(0)=1-x_j.                             \tag{7}
\]

Fix \(a-t\) native inner products to be zero and write \(r=d+t\).
The allowed binary suffixes lie in an affine subspace of dimension
\(r\), or the set is empty. Indeed the physical equations on signs
use \(a-t\) rows of \(B\). Passing to the gauged corner bits only
changes column signs, a common row sign, a nonzero scalar, and the
constant term. With this scalar removed the coefficient matrix \(H\)
still satisfies \(HH^{\mathsf T}=bI_{a-t}\), with sign entries. The
orthogonal projection onto its kernel therefore has diagonal entries
\[
       (I-H^{\mathsf T}H/b)_{jj}=1-(a-t)/b=r/b .
\]

Choose a \(b\)-by-\(r\) matrix \(V\) with orthonormal columns spanning
this kernel. Give each set \(J\) of \(r\) coordinate labels weight
\(\det(V_{J,*})^2\). Cauchy–Binet makes these weights sum to one.
The chance that a particular \(j\) belongs to \(J\) is exactly
\(\|V_{j,*}\|^2=r/b\). In fact multiplying row \(j\) by
\(\sqrt{1+s}\) changes the sum of squared minors to
\(1+s\Pr(j\in J)\), while the new Gram determinant is
\(\det(I+sV_{j,*}^{\mathsf T}V_{j,*})=1+s\|V_{j,*}\|^2\).
For every positive-weight \(J\), restriction to \(J\) is injective on
the affine subspace, since \(V_{J,*}\) is invertible.

Sum (7) over the words in that subspace. On coordinates outside \(J\)
bound each probability by \(1-e_j\), and on \(J\) sum over all binary
patterns, each of which permits at most one word. For each such \(J\),
the logarithm of the probability of satisfying the fixed equations is
at most
\[
       \frac12\sum_j\log(1-e_j)+
          \sum_{j\in J}\log\!\left(1+\sqrt{\frac{e_j}{1-e_j}}\right).
\]
This deterministic upper bound can be averaged over the auxiliary
choice of \(J\). Use \(\log(1-e_j)\le-e_j\),
\(\log(1+\sqrt{e_j/(1-e_j)})\le\sqrt{2e_j}\), and
\(\sum_j\sqrt{e_j}\le\sqrt{bM}\). The resulting upper bound is
\(-M/2+r\sqrt{2M/b}\). A set of at most \(t\) failed tests is contained
in some set of \(t\) native labels. Taking the union over these
choices proves (6).

For a fixed starting table, a probability at least \(\alpha>0\)
of a full Hadamard endpoint requires, in every free row,
\[
          M\le \max\{32d^2/b,\ 4\log(1/\alpha)\}.
\]
Indeed (6) at \(t=0\) is at most \(e^{-M/4}\) when
\(M\ge32d^2/b\). If the same covariance hypothesis holds for columns,
the bound holds on that axis too. Here \(M\) is the sum of the
distances of the starting entries of a line from their nearer binary
values.

In particular assume \(d=o(b)\), \(d\gg\log b\), and \(M\ge c_0d\)
for a fixed \(c_0>0\). Put
\[
          t=\left\lfloor\frac{c_1d}{\log(eb/d)}\right\rfloor
\]
for a sufficiently small positive \(c_1\) depending only on \(c_0\).
The positive square-root term in (6) is \(o(M)\), since
\((d+t)/\sqrt{bM}=O(\sqrt{d/b})\). Also
\(\log\binom at\le t\log(ea/t)\le(c_1+o(1))d\).
Thus the conditional probability of at most \(t\) failures is
\(e^{-\Omega(d)}\).

At the strictly interior start of the marked join, **every** free
cell has binary value in \([\delta,1-\delta]\) with
\(\delta\asymp d/b\). Each of the \(b-1\) nonpivot lower rows
therefore has \(M\ge(b-1)\delta\ge c_0d\) for an absolute \(c_0>0\). The probability that even one such
row finishes with at most \(t\) failed native pairs is
\(O(be^{-c d})\), by a union bound. In particular, with probability
tending to one these rows alone give mixed pair-failure fraction
\[
             \Omega\!\left(\frac{d}{n\log(eb/d)}\right),
\]
which exceeds \(1/(n-1)\) by a factor tending to infinity.
The same lower order holds for the expected mixed-pair fraction.
Already a single such row with \(t=0\) bounds the probability of a
Hadamard endpoint by \(e^{-\Omega(d)}\). This conclusion applies to
the unsteered cycle martingale from that interior table, including
adaptive cycle scheduling. It leaves open which signed completions
the fixed boundary admits. [Interior table and continuous cycle sampler](global_join_marks.md#a-continuous-martingale-from-the-interior-to-signs)
