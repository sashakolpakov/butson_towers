# Correcting the small singular values by perfect matchings

Let $n=4m$, $v=n-1$, and $r=2m-1$. A state consists of a binary
$v$-by-$v$ matrix $G$ with every row and column sum $r$. Border the sign
core $K=2G-J$ with a row and column of ones to obtain $Y$. A step removes
a perfect matching of ones from $G$ and inserts a perfect matching of
zeros. It preserves the alphabet, the border and every margin.

**Theorem.** For every sufficiently large multiple of four, there is a
walk of this form for which, with probability at least $1-n^{-2}$,

$$
\max_{1\le i\le n}|\sigma_i(Y)-\sqrt n|
   = O\!\left(d^2+\sqrt{d\sqrt n\log n}\right)
   \le n^{1/4+o(1)}.
$$

Here $n+d$ is a constructed Hadamard order with $1\le d=n^{o(1)}$.
The walk takes $O(d\sqrt n)$ steps. A deterministic choice of the
matchings gives the same bound. In particular, the condition number
of the output is at most $1+n^{-1/4+o(1)}$. On the same high-probability
event, every inner product of two distinct rows, and of two distinct
columns, has absolute value at most $O(d^2+\sqrt{d\sqrt n\log n})$
throughout the random walk.

The condition-number exponent for unrestricted sign matrices follows
from Mark's Corollary 7.2, building on Alexeev, Jasper and Mixon's
rounding theorem. Here every sampled matrix has the prescribed margins,
and its path starts at a regularized crop of a single larger Hadamard
matrix. The probability concerns all singular values of the output. The
conclusion allows some of them to differ from $\sqrt n$.
[Alexeev, Jasper and Mixon, Theorem 1](https://arxiv.org/html/2511.14653v2)
· [Mark, Theorem 6.1 and Corollary 7.2](https://aixiv.online/pdf/2611.00465)

The argument also works with the older Du–Jiang order bound. In that
case one takes $d=O(n^{3/23})$ and obtains condition number at most
$1+O(n^{-17/92}\sqrt{\log n})$. In the proof below this choice still
gives $d^2=o(\sqrt n)$ and $T=o(n)$. The larger gap enters only in
the final error estimate. [Gap deduction, Lemma 5](https://arxiv.org/html/2511.14653v2)

One way to express the decrease is to use the spectral energy

$$
  \Phi(Y)=1-\sigma_{\min}(Y)^2/n.
$$

It lies in $[0,1]$ for every square sign matrix, since its squared
singular values have mean $n$. Equality $\Phi=0$ forces all of them
to equal $n$. The estimates below give
$\Phi(Y_0)\ge1-O(d^2/n)$ at the initial state and
$\Phi(Y_T)\le n^{-1/4+o(1)}$ with probability at least $1-n^{-2}$.
This is a net decrease over the scheduled steps. Individual moves
can increase the energy.

## Prepare the crop with bounded changes on each row and column

Take a normalized sign Hadamard matrix of order $h=n+d$, keeping its
first row and column. Mark's gap bound supplies $d=n^{o(1)}$ for every
sufficiently large target. Write the retained and deleted blocks as

$$
\begin{pmatrix}A&B\\ C&S\end{pmatrix},
\qquad A\in\{\pm1\}^{n\times n},\quad S\in\{\pm1\}^{d\times d}.
$$

The ordinary row and column sums of $A$ differ from zero by at most $d$
away from the border. Thus the raw binary core margins differ from $r$
by at most $d/2$. Its total absolute margin deviations on each shore
are at most $\frac12\sqrt{(n-1)nd}$. For instance, the squared norm of
the full source times the indicator of the $d$ deleted columns is $hd$.
The first coordinate contributes $d^2$. Apply Cauchy–Schwarz to the
$n-1$ retained nonfirst rows and divide their sign sums by two.
Transposition gives the column estimate.

First correct each row sum. At each cell change choose a column with
the fewest previous edits among the allowed columns. There are at least
$v/3$ options for large $n$, since the current row degree stays between
its raw degree and $r$. This phase uses $O(n\sqrt d)$ edits in total,
so no column receives more than $O(1+\sqrt d)$ edits. Every row
receives at most $d/2$. The remaining column deviations are $O(d)$
individually and $O(n\sqrt d)$ in total.

Next pair a surplus column with a deficit column and exchange a one
and a zero in a common row. Each column moves monotonically to its
required sum, and receives $O(d)$ further edits. For any two distinct
nonfirst source columns there are exactly $h/4$ rows on which their
entries are respectively $+1,-1$. This follows by their balance and
orthogonality. Deletion and removal of the border lose at most $d+1$
such rows. At any point the edits already made in these two columns
exclude at most $O(d)$ further rows. At least $v/5$ choices therefore
remain for large $n$. Choose an eligible row with the fewest edits so
far, counting both phases. The total number of edits is $O(n\sqrt d)$,
so each selected row has at most $O(1+\sqrt d)$ previous edits when
it receives its next two. A row left untouched in this phase still has
at most $d/2$ edits. At termination every row and column of the
regularized crop $Y_0$ differs from $A$ in at most $O(d)$ places.
The total Hamming distance is $O(n\sqrt d)$. In particular,

$$
\|Y_0-A\|_{\rm op}\le
\sqrt{\|Y_0-A\|_1\,\|Y_0-A\|_\infty}=O(d).
$$

The two induced norms here are the maximum absolute column and row
sums. The total-edit estimate also gives
$\|Y_0Y_0^{\mathsf T}-nI\|_F^2=O(n^2d)$, by the Gram expansion for
the [fixed-margin crop](cropped_core.md).

## The singular directions to correct

Source orthogonality gives

$$
B^{\mathsf T}B=hI-S^{\mathsf T}S,\qquad
CC^{\mathsf T}=hI-SS^{\mathsf T},\qquad
AC^{\mathsf T}=-BS^{\mathsf T},\qquad B^{\mathsf T}A=-S^{\mathsf T}C .
$$

Since $\|S\|_{\rm op}\le d$ and $d^2=o(n)$, both $B$ and $C$ have
rank $d$. The map $A$ takes $\operatorname{col}(C^{\mathsf T})$ into
$\operatorname{col}(B)$ and takes the orthogonal complement to the
corresponding orthogonal complement. On the first subspace its norm is
at most $d\sqrt{h/(h-d^2)}$. On the complement it multiplies lengths
by $\sqrt h$, since $A^{\mathsf T}A=hI-C^{\mathsf T}C$. The map
$BC/\sqrt n$ acts between the first two subspaces, with its $d$
singular values in $[(h-d^2)/\sqrt n,h/\sqrt n]$. It vanishes on the
complement. The singular value perturbation inequality now gives

$$
W=A+BC/\sqrt n,\qquad
\max_i|\sigma_i(W)-\sqrt n|=O(d+d^2/\sqrt n).                 \tag{1}
$$

The first subspace is nonempty since $d>0$. Before the walk, its unit
vectors have images under $Y_0$ of norm $O(d)$ by the repair bound.
This proves the assertion about $\Phi(Y_0)$.

The walk approximates each term of $BC/\sqrt n$ in turn. Let $u_j$ be
column $j$ of $B$ without its first entry, and let $w_j$ be the transpose
of row $j$ of $C$ without its first entry. The core of $BC$ equals
$\sum_{j=1}^d u_j w_j^{\mathsf T}$. The border correction obtained by
removing the first row and first column of $BC/\sqrt n$ has operator
norm at most $2\sqrt{hd/n}$ when embedded back in the full square.
Indeed, each removed row or column has Euclidean norm at most
$\sqrt{hd/n}$ by $\|B\|_{\rm op},\|C\|_{\rm op}\le\sqrt h$.

## Give a matching the required bias

Schedule

$$
\ell=\left\lfloor\frac{v}{4\sqrt n}+\tfrac12\right\rfloor
\quad\text{steps for each }(u_j,w_j),\qquad T=d\ell .
$$

Fix the history after $t<T$ moves and write $u,w$ for the current pair.
Each move changes two cells per row and column. Thus the current $K$
differs from the raw sign core in $O(d+t)$ places per row and column,
uniformly over all these histories. In particular,

$$
\|K\|_{\rm op}=O(\sqrt n+d+t).
$$

Both $u$ and $w$ have sum $O(d+1)$, by the balance of their full
source column and row. Every inner product of a current row of $K$
with $w$ is $O(d+t+1)$. In the source it vanishes by orthogonality,
and the crop has omitted $d+1$ coordinates. Each subsequent cell
change alters the inner product by at most two. The same bound holds
for the inner product of each current column with $u$.

Consider first the binary graph of ones $G$ and favor the edges
$u_i w_k=-1$. Separately consider the graph of zeros $J-G$ and favor
the edges $u_iw_k=+1$. In either favored graph every row and column
degree lies in $[v/4-L,v/4+L]$, where one can choose a positive integer
$L=O(d+t+1)$ uniformly for both graphs. Indeed, the indicators of their
edges are respectively $(1+K_{ik})(1-u_iw_k)/4$ and
$(1-K_{ik})(1+u_iw_k)/4$. Sum along a row or column and use the
preceding bounds and $K\boldsymbol1=K^{\mathsf T}\boldsymbol1=-\boldsymbol1$.

We need a distribution on perfect matchings in the full allowed graph.
Write its adjacency matrix as $H$ and its regular degree as $b$, equal
to $r$ or $v-r$. Its centered operator norm satisfies

$$
\|H-(b/v)J\|_{\rm op}
   \le (\|K\|_{\rm op}+1)/2=o(v),
$$

uniformly for $t<T=O(d\sqrt n)$. For large $n$ each nonempty vertex
set $U$ of size at most $v/2$ on either shore has at least
$(4/3)|U|$ neighbors. If $|U|\le v/3$ this follows from $b\ge(v-1)/2$.
For $v/3<|U|\le v/2$, a failure would leave at least $v/3$ vertices
on the opposite shore with no edges to $U$. For sets $U,V$ of these
sizes the number of edges is

$$
(b/v)|U||V|+
O\bigl(\|H-(b/v)J\|_{\rm op}\sqrt{|U||V|}\bigr)>0,
$$

which proves the expansion.

Let $F$ be the favored adjacency matrix inside $H$. Put
$s=(\lceil v/4\rceil+10L)^{-1}$ and initially give each favored edge
weight $s$. With $\theta=\lceil v/4\rceil-v/4$, the residual demands
lie between $(9L+\theta)s$ and $(11L+\theta)s$ and have equal totals.
The ratio of these upper and lower bounds is at most $11/9$.
They can be transported through $H$ with
nonnegative weights. For row sets $U$ of size at most $v/2$, the
supply on $U$ is at most $(11L+\theta)s|U|$, and the demand on its
neighbors is at least $(9L+\theta)s(4/3)|U|$. For larger $U$, apply expansion on the
column shore to $V$ outside the neighbors of $U$. This $V$ has size
at most $v/2$, since the displayed edge estimate excludes an empty cut
between two sets larger than $v/2$. Its neighbors lie outside $U$.
Hence the demand on $V$ is at most the supply outside $U$, which is
the required inequality by equality of totals. These are all the
cut conditions for a flow from row supplies to column demands.

Add any such residual flow to $sF$. The result $M_H$ is doubly
stochastic and supported on $H$. The residual matrix has norm at most
$(11L+\theta)s$ by its row and column sums. Also
$|s-4/v|\,\|F\|_{\rm op}=O(L/v)$ by the favored degree bounds.
Consequently

$$
\|M_H-(4/v)F\|_{\rm op}=O(L/v).
$$

Decompose $M_H$ as a convex combination of supported permutation
matrices. This can be done by repeatedly extracting a perfect matching
from the positive entries and subtracting its smallest weight on those
entries. Equal remaining margins give Hall's condition at every
extraction, and each subtraction exhausts an edge. A draw from this
decomposition has mean $M_H$. All demands and edge weights can be
chosen rational. Fixed tie choices for the flow and decomposition
define a conditional law after each history.

Draw $P$ in the ones and $Q$ in the zeros using these distributions,
conditionally independently, and perform $G\gets G+Q-P$. Subtracting
the two favored indicators gives $(u_iw_k-K_{ik})/2$ at each cell.
The conditional mean sign increment therefore satisfies

$$
\mathbb E_t[2(Q-P)]=(4/v)(uw^{\mathsf T}-K)+R_t,\qquad
\|R_t\|_{\rm op}=O((d+t+1)/v).                               \tag{2}
$$

Equation (2) identifies the correction in the missing directions while
allowing every realization to have integer signs and the exact margins.

## Control all singular values after the last step

The difference of (2) from $(4/v)uw^{\mathsf T}$ has norm
$O((\sqrt n+d+t)/v)$. Summing these predictable errors on any history
costs $O(T(\sqrt n+d+T)/v)=O(d^2)$. Rounding the number of steps in
each direction costs at most $2d$ in norm, since
$|4\ell/v-1/\sqrt n|\le 2/v$ and $\|uw^{\mathsf T}\|_{\rm op}=v$.

The remaining increments $X_t=2(Q-P)-\mathbb E_t[2(Q-P)]$ have
conditional mean zero and norm at most eight. Their symmetric dilations
$\left(\begin{smallmatrix}0&X_t\\ X_t^{\mathsf T}&0\end{smallmatrix}\right)$
have dimension $2v$, squared matrices bounded by $64I$, and the
largest eigenvalue of their sum is $\|\sum_t X_t\|_{\rm op}$. Matrix
Azuma therefore gives

$$
\Pr\left(\left\|\sum_{t<T}X_t\right\|_{\rm op}\ge x\right)
\le 2v\exp\left(-x^2/(512T)\right).
$$

Taking $x=\sqrt{512T\log(2vdn^2)}$ gives failure probability at most
$n^{-2}$ simultaneously at all $d$ ends of scheduled groups of moves.
Indeed the same tail bound with $T$ in its denominator bounds each
earlier partial sum, and a union bound contributes the factor $d$.
[Tropp, Theorem 7.1 and Remark 7.3](https://doi.org/10.1007/s10208-011-9099-z)

Under this bound, add the initial $O(d)$ margin repair, the border
error, the predictable error and the martingale error. The final sign
matrix has

$$
\|Y_T-W\|_{\rm op}=O(d^2+\sqrt{d\sqrt n\log n}).
$$

Singular value perturbation and (1) prove the theorem. The estimate is
$o(\sqrt n)$ and therefore bounds the smallest singular value away
from zero on the scale $\sqrt n$.

There is a count that improves at *each* completed group of moves.
At time $j\ell$, keep only the first $j$ columns of $B$ and the first
$j$ rows of $C$ in $W$, writing the result as $W_j=A+B_jC_j/\sqrt n$.
The same predictable error and border estimates hold at this time,
as do the simultaneous martingale bounds. The product $B_jC_j/\sqrt n$
has rank $j$ and its positive singular values are between
$(h-d^2)/\sqrt n$ and $h/\sqrt n$, by the bounds on the principal
submatrices $B_j^TB_j$ and $C_jC_j^T$. On the original deficient
$d$-dimensional subspace, adding $A$ perturbs those $j$ values and
the remaining $d-j$ zeros by at most $O(d)$. On the complementary
subspace, $W_j$ still scales lengths by $\sqrt h$ and its image is
orthogonal to the images of the deficient subspace. Thus, with the
same probability $1-n^{-2}$, simultaneously for $0\le j\le d$,

$$
 \#\{i:\ \sigma_i(Y_{j\ell})<\sqrt n/2\}=d-j.
$$

Here the cutoff $\sqrt n/2$ separates values within $o(\sqrt n)$ of
zero from those within $o(\sqrt n)$ of $\sqrt n$ for all sufficiently
large orders. It can be replaced by any fixed positive fraction of
$\sqrt n$ smaller than one.

The start has squared Gram error $O(n^2d)$. The walk controls an
operator norm and need not decrease the Frobenius energy along its
path. At the endpoint the singular value bound yields only
$\|Y_TY_T^{\mathsf T}-nI\|_F^2\le n^{5/2+o(1)}$.
Certifying exact orthogonality by the
[fixed-margin rigidity threshold](signed_birkhoff_walk.md) requires
the squared Gram error to be on a linear scale with the stated
constant. A further argument would have to remove the remaining
singular value deviations or certify an exact completion.

There is a simple exact test in terms of $\Phi$ itself. For a
fixed-margin state, $YY^T-nI$ has the block $4D$ below its zero border,
where $D$ has integral entries and zero diagonal. If $D_{ij}\ne0$,
its principal submatrix on $i,j$ has least eigenvalue
$-|D_{ij}|\le-1$. Hence $\Phi<4/n$ forces a Hadamard matrix. The
proved probabilistic bound is still far above this test. Indeed, one
legal two-switch from an actual Hadamard core at $m>1$ already gives a
nonzero $\Phi=8\sqrt{m-1}/n$. Its defect is the sum of two transposed
rank-one matrices on orthogonal vectors of norms $\sqrt2$ and
$\sqrt{2(m-1)}$, by the one-switch formula in the walk proof.

## Individual correlations throughout the random walk

Fix distinct core rows $i,j$ and write $g_{ij}=1+K_i K_j^T$ for their
full sign inner product. Use $g_{ij}(t)$ when the time matters. The raw
crop has $|g_{ij}|\le d$ because the omitted coordinates are signs and
the source rows are orthogonal. The margin repair edits $O(d)$ cells per
line and each subsequent matching move edits two. Thus on every history
at time $t$, $|g_{ij}(t)|=O(d+t+1)$. The transposed bound also holds.

For a single step let $L=2(Q-P)$. In (2) every row **and** every
column of the residual $R_t$ has absolute sum $O((d+t+1)/v)$.
Indeed the added transport is nonnegative with residual margins of
that order. Changing the prescribed edge weight from $s$ to $4/v$
costs $|s-4/v|$ times the favored degree on each line. Both bounds
hold before taking an operator norm. Consequently

$$
 \left|\mathbb E_t[L_i]K_j^T\right|
 \le (4/v)(|w^TK_j^T|+|K_iK_j^T|)+O((d+t+1)/v)
 = O((d+t+1)/v).
$$

Here $w$ is the vector from the currently selected deleted source row.
Its correlation with each current row was bounded above using source
orthogonality. Interchanging $i,j$ controls the other linear term.
For the quadratic term, the rows of a single permutation occupy
distinct columns. Hence $L_iL_j^T$ is minus four times the sum of
the indicators that $Q_i$ meets $P_j$ or that $P_i$ meets $Q_j$.
Conditional independence of $P,Q$ gives each such collision probability
as a dot product of two probability vectors. Each entry of either vector
is $O((d+t+1)/v)$, since it is at most $s$ plus the entire residual
on one row. It follows that

$$
  |\mathbb E_t[g_{ij}(t+1)-g_{ij}(t)]|=O((d+t+1)/v).
$$

The same proof works for columns of the two permutations. A move can
change a pairwise inner product by at most eight, since at most four
products of signs change. Its centered change has magnitude at most
16. For any fixed pair and prefix, scalar Azuma bounds the probability
that the accumulated centered changes have magnitude at least $x$ by
$2\exp(-x^2/(512T))$. There are fewer than $n^2$ row and column pairs
combined and $T$ nonempty prefixes. Taking
$x=\sqrt{512T\log(4n^4T)}$ gives a total failure probability at most
$1/(2n^2)$. The accumulated conditional means cost
$O(T(d+T+1)/v)=O(d^2)$. Starting with the $O(d)$ correlations proves
the claimed uniform bound. Taking twice the argument of the logarithm
in the earlier matrix Azuma estimate allows both conclusions to hold
on the same event of probability at least $1-n^{-2}$.

This gives an arithmetic target for exactness. If all off-diagonal
row correlations of the **same endpoint** have a common divisor larger
than their maximum absolute value, they vanish. A modulus exceeding
the bound just proved would suffice. Maintaining that modulus throughout
these matching moves cannot serve as a rounding argument. For a modulus
$q>8$, two consecutive row Grams congruent modulo $q$ must coincide
entry by entry, by the eight-unit change bound. More generally, two
such checkpoints with different row Grams must be separated by at least
$\lceil q/8\rceil$ moves. A scheme that increases the modulus must
therefore control what happens between its checkpoints. The present
sampling law imposes no growing modulus.

## Deterministically choosing the matchings

Take $q=2v$, put $p=2\lceil\log_2 q\rceil$, and write
$\tau(Z)=\operatorname{tr}(Z)/q$. At a given step let $X$ be the
symmetric dilation of the candidate sign increment $2(Q-P)$ minus its
fractional mean, with the centering performed before dilation. Let
$S_t$ be the sum of the first $t$ centered dilations, initially zero.
Every candidate satisfies $\|X\|_{\rm op}\le8$. On the current
state the two fractional matching laws give $X$ mean zero.

Choose the matchings to minimize $\tau(S_t^{p-1}X)$. Only the
off-diagonal block of $S_t^{p-1}$ enters this score. The removed and
inserted matching scores are linear and can be optimized separately
over their supports, or over their two finite matching decompositions.
Their minimum combined score is at most their zero average. Fixed
tie choices determine a path independently of any sampling seed.

To bound its deviations, consider a single chosen step, put
$A(s)=S_t+sX$, and set $f(s)=\tau(A(s)^p)$. The even power gives
$f(s)\ge0$. Differentiating under the trace gives

$$
f'(0)=p\tau(S_t^{p-1}X)\le0,\qquad
f''(s)=p\sum_{j=0}^{p-2}\tau(A(s)^j X A(s)^{p-2-j}X).
$$

Diagonalize $A(s)$ with eigenvalues $\lambda_i$, writing $X_{ik}$ in
the same orthonormal basis. Each trace in the sum is
$q^{-1}\sum_{i,k}\lambda_i^j\lambda_k^{p-2-j}X_{ik}^2$. Apply the
weighted arithmetic-geometric mean inequality to the absolute values
with weights $j/(p-2)$ and $1-j/(p-2)$. Since $X_{ik}^2=X_{ki}^2$,
the result is bounded above by
$q^{-1}\sum_i|\lambda_i|^{p-2}\sum_k X_{ik}^2$. Each inner sum is
at most $\|X\|_{\rm op}^2$. The normalized scalar power-mean
inequality then yields

$$
f''(s)\le p(p-1)\|X\|_{\rm op}^2 f(s)^{1-2/p}.
$$

For $\epsilon>0$, the second derivative of $(f+\epsilon)^{2/p}$
has a nonpositive term involving $(f')^2$. The other term is at most
$2(p-1)\|X\|_{\rm op}^2$, since
$(f/(f+\epsilon))^{1-2/p}\le1$. Its first derivative at $s=0$ is
nonpositive. Integrate on $0\le s\le1$ and take $\epsilon\downarrow0$.
Writing $\Psi(A)=\tau(A^p)^{2/p}$ gives
$\Psi(S_{t+1})\le\Psi(S_t)+(p-1)\|X\|_{\rm op}^2$, including the
step from $S_t=0$. Consequently, at **every** prefix,

$$
\|S_t\|_{\rm op}\le q^{1/p}\sqrt{\Psi(S_t)}
  \le 8 q^{1/p}\sqrt{(p-1)t}=O(\sqrt{t\log n}).
$$

This replaces the probabilistic estimate above for both the completed
walk and its intermediate stages. The choice rule needs integer
matrix powers and comparisons. At step $t$, use denominator
$D_t=\lceil v/4\rceil+10L$ in both flows. Favored weights are $1/D_t$, and an
integer flow after scaling gives the residual weights with that same
denominator. A common denominator for $S_t$ divides the product of
the previous $D_j$, with bit length $O(t\log(n+t))$. Clearing it
before computing $S_t^{p-1}$ multiplies every score by the same
positive number. The resulting integer entries and matching scores
have polynomial bit length, since $p=O(\log n)$. Thus the
deterministic walk has polynomial bit cost in $n$ given its literal
larger source and its crop. The exact-margin and singular-value
conclusions are the same as for the biased random walk.

## How closely signs can track this particular real matrix

The scale $n^{1/4}$ in the tracking estimate has a geometric source.
For the real matrix $W=A+BC/\sqrt n$ in (1), **every** sign matrix
$Y$ satisfies $\|Y-W\|_{\rm op}\ge c n^{1/4}$ for some absolute $c>0$
at sufficiently large $n$ and $1\le d=o(\sqrt n)$. Here the comparison
is to this specific matrix in these coordinates.

To see this, form the two orthonormal column frames
$L=B(B^TB)^{-1/2}$ and $R=C^T(CC^T)^{-1/2}$. The matrix $U=LR^T$
has nuclear norm $d$ and every entry has magnitude at most
$d/(h-d^2)$, by Cauchy–Schwarz applied to its row factors. Moreover

$$
\langle W-A,U\rangle=
\operatorname{tr}\big((B^TB)^{1/2}(CC^T)^{1/2}\big)/\sqrt n
  \ \ge\ d(h-d^2)/\sqrt n .
$$

Both positive square roots have least eigenvalue at least
$\sqrt{h-d^2}$, which gives the trace bound. Suppose first that
$\|Y-W\|_{\rm op}\le\sqrt n/4$; larger errors already suffice.
Nuclear norm duality now gives $\langle Y-A,U\rangle\ge c_1d\sqrt n$.
Every sign change from $A$ contributes at most $2d/(h-d^2)$ to
this inner product. Hence $Y$ differs from $A$ in at least
$c_2 n^{3/2}$ cells. At each of those cells $Y$ differs from $W$
by at least $2-d/\sqrt n$, since $(BC)_{ij}$ is a sum of $d$ signs.
It follows that $\|Y-W\|_{\rm op}\ge\|Y-W\|_F/\sqrt n\ge c n^{1/4}$.
Thus closer operator-norm tracking of the same target cannot by
itself deliver arbitrarily accurate spectral estimates. A Hadamard
matrix may have different singular vectors and exactly the target
singular values.

The [bounded replay](../code/biased_matching_walk.py) takes a literal
normalized source of order at most 64. It keeps the transition weights
as integers over a common denominator. The random policy uses seeded
integer draws, and the deterministic policy uses integer matching
scores. Both record every removed and added position.
If a favored weighting at a small order admits no flow, the replay
records a fallback to the regular support. The expansion argument
above proves feasibility at every scheduled step for sufficiently
large orders. Singular-value diagnostics use floating point. Both
final Gram energies use integer arithmetic. So does the count below
$\sqrt n/2$ at each completed stage. It is the number of positive
eigenvalues of $-3nI-16D$, since the nonborder part of $YY^T$ is
$nI+4D$. The characteristic polynomial has only real roots, so
Descartes' rule counts its positive roots with multiplicity exactly,
discarding zero coefficients. The border contributes no positive root.

For seed 20261201 with leading minors of Sylvester sources, the exact
checkpoint counts were as follows. Each run deleted four columns and
four rows, giving four groups of matching moves.

| Target order | Source order | Count at start and after each group | Initial and final core energy |
|---:|---:|---|---:|
| 12 | 16 | 2, 3, 2, 2, 3 | 52 → 80 |
| 28 | 32 | 4, 5, 7, 6, 7 | 504 → 976 |
| 60 | 64 | 4, 8, 11, 14, 16 | 2,692 → 10,132 |

All margins held throughout. None of these small runs exhibited the
large-order conclusion, and none produced a Hadamard matrix.
With deterministic choices the cores at the same three orders ended
at energies 84, 1,080, and 10,404, respectively. The order-28 run
had exact counts 4, 6, 7, 6, 6. The theorem gives no numerical onset
for the decreasing count in these controls.
