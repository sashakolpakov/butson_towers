# Exact orthogonality on selected rows and columns

Let $n$ tend to infinity through multiples of four. Choose any integer
$k=k(n)\ge 3$ with $k=o(\log n)$. There is a normalized square sign
matrix $Y$ of order $n$ in which each of $k$ designated rows is orthogonal
to every other row, and each of $k$ designated columns is orthogonal to
every other column. The same matrix satisfies

$$
\max_i|\sigma_i(Y)-\sqrt n|\le n^{1/4+o(1)},\qquad
\max_{i\ne j}\max\{|(YY^T)_{ij}|,\ |(Y^TY)_{ij}|\}
\le n^{1/4+o(1)}.
$$

One can take $k=\lfloor\log n/\log\log n\rfloor$. The first designated
row and column are all ones, so deleting them gives the usual signed
core with row and column sums $-1$. The random rounding below succeeds
with probability at least $1-n^{-2}$ for all sufficiently large $n$.
Its success event concerns exactly the assertions above. The remaining
$(n-k)$-by-$(n-k)$ part of either Gram matrix can still have nonzero
off-diagonal entries.

## Choose the sizes of the blocks

Put $q=2^{k-1}$ and index its Walsh matrix
$F_{st}=(-1)^{s\cdot t}$ by binary vectors of length $k-1$. Let
$D=(0,e_1,\ldots,e_{k-1})$ and let $W$ consist of the corresponding
rows of $F$. Its columns are all sign patterns with first entry $+1$.
We want positive class sizes $c_t$, the same on the two axes, with

$$
\sum_t c_t=n,\qquad W\operatorname{diag}(c)W^T=nI_k,\qquad
c_t=n/q+O(q+k^2).
$$

Let $a$ be the least power of two at least $k$, and let $b=3^u+1$
with $u$ the least positive odd exponent giving $b\ge k$. Orders $a$
and $b$ admit Sylvester and Paley matrices, respectively. We have
$a<2k$, $b\le 9k+1$ and $\gcd(a,b)=4$. The last identity uses
$3^u+1\equiv4\bmod8$. Every multiple of four exceeding $ab/4$ is
therefore a nonnegative combination of $a$ and $b$, by the two-coin
formula applied after dividing by four. [Paley, *On Orthogonal Matrices*](https://doi.org/10.1002/sapm1933121311)

Choose an integer $L_0$ so $10k^2\le r=n-qL_0<10k^2+q$.
Concatenate the first $k$ rows of normalized matrices of orders $a$
and $b$ to obtain $k$ orthogonal sign rows of length $r$. If $r_t$
counts their columns of type $t$, then $c_t=L_0+r_t$ has all three
properties. Here and below all powers of $q$, $k$, and $\log n$ of
fixed degree are $n^{o(1)}$.

Use Mark's larger-order bound at $\lceil\max_t c_t\rceil+1$ to obtain
a normalized Hadamard matrix $H_0$ of order $h_0\ge\max_t c_t$.
Then $h=qh_0=n+d$ with $1\le d=n^{o(1)}$. In each class $t$ of
$F\otimes H_0$ retain the same $c_t$ row and column indices including
index zero. Call this one index in each class *distinguished* and the
other indices *ordinary*. All deleted indices are ordinary. The
distinguished row of class $s$ has constant sign $F_{st}$ on class
$t$, and likewise for distinguished columns. Those in $D$ will remain
unchanged. [Mark, Theorem 6.1](https://aixiv.online/pdf/2611.00465)

## Prescribe simultaneous integer row and column sums in each block

A row with sign sums $u_t$ over the column classes has inner products
$Wu$ with the $k$ designated rows. We shall prescribe $Wu=0$ on each
other row and the corresponding identities on columns. Totals prescribed
from the two sides must agree in every block.

Let $Z$ be the $q$-by-$k$ matrix selecting the indices $D$, so that
$E=WZ$ is symmetric. Write $\delta_t$ for a coordinate vector of
length $q$. Define a $q$-by-$k$ integer matrix $T$ by its columns

$$
T_j=\delta_0-\delta_{e_j}\ (1\le j<k),\qquad
T_0=2\delta_0-\sum_{j=1}^{k-1}T_j.
$$

Then $WT=2I_k$ and $T\mathbf1=2\delta_0$. We also need a vector
$\xi\in\ker_{\mathbb Z} W$ with $\xi_t\equiv c_t\bmod2$ and
$\|\xi\|_\infty=O(qk)$. To see this, let $p_t$ be $c_t\bmod2$ in
$\{0,1\}$. The column lattice of $W$ consists of the integer vectors
whose coordinates all have the same parity. Indeed the all-positive
column and the $k-1$ single-minus columns are a basis of that lattice.
Since $Wc=(n,0,\ldots,0)^T$ and $4\mid n$, both $Wc/2$ and
$W(c-p)/2$ belong to it. Solve $Wy=Wp/2$ on these basis columns.
For a right side $b'$ the single-minus coefficients are
$(b'_0-b'_j)/2$ and the remaining coefficient is their sum subtracted
from $b'_0$. Thus $\xi=p-2y$ works.

Prescribe the **full signed block totals** by the symmetric matrix

$$
B=\frac n2(TZ^T+ZT^T)-\frac n4 TET^T+\xi\xi^T.
$$

Direct multiplication gives $WB=nZ^T$. Also
$B_{st}\equiv c_s c_t\bmod2$, because $E$ is all ones modulo two and
$T\mathbf1$ is even. Every entry of $B$ is
$O(nk^2+q^2k^2)$ from the row $\ell^1$ bound $O(k)$ on $T$.

For the distinguished row of class $s$ prescribe the profile $v^s$
of its full signed block sums by

$$
v^s_t=
\begin{cases}
c_t F_{st},&s\in D,\\
L F_{st}+\xi_t,&s\notin D.
\end{cases}
$$

Here $L$ is the largest even integer at most
$\min_t c_t-\|\xi\|_\infty-2$. For $s\in D$ the vector $Wv^s$ has
entry $n$ at its own index and zeros elsewhere. For $s\notin D$ it
vanishes by Walsh orthogonality. Each $v^s_t$ has parity $c_t$. Keep
the corner entry at the distinguished column of each block equal to
$F_{st}$. For $s\notin D$, the bound $|v^s_t|\le c_t-2$ allows us to
realize the target by changing ordinary positions on that row. It takes
at most $(\max_t c_t-L+\|\xi\|_\infty)/2=n^{o(1)}$ changes per
block. Carry out the same prescription on distinguished columns.
The two sets of changed cells are disjoint. Distinguished rows and
columns in $D$ keep their original signs.

There are $N_s=c_s-1$ ordinary rows in class $s$. Put

$$
z_s=\tfrac12\bigl(B_{s,*}^T-v^s-N_s\xi\bigr).
$$

The parity and $W$ identities just proved put $z_s$ in the integer
kernel of $W$. For a type $t$ of Hamming weight at least two, write

$$
g_t=\delta_t-(1-|t|)\delta_0-\sum_{j\in t}\delta_{e_j}.
$$

These vectors form an integer basis of the kernel: each eliminates
its own nonbasis coordinate, and the remaining $k$ columns of $W$
are independent. Split the coefficient of each $g_t$ in $z_s$ into
$N_s$ integers differing by at most one. The resulting vectors
$z_{s,i}$ sum to $z_s$ and differ coordinatewise from $z_s/N_s$ by
at most $qk$. Give ordinary row $i$ the full profile

$$
u^{s,i}=\xi+2z_{s,i}.
$$

Every such profile lies in the kernel, has the parity of $c$, and has
maximum entry magnitude $O(qk^2+qk+\|\xi\|_\infty)=n^{o(1)}$, since
$N_s\sim n/q$. Its sum over the ordinary rows is $B_{s,*}^T-v^s$.
Use the same profiles on ordinary columns. On the ordinary part of
block $(s,t)$ subtract the one already fixed sign from each row and
column target. The totals requested on each side now agree at

$$
B_{st}-v^s_t-v^t_s+F_{st}.
$$

The respective targets also have the correct parities $c_t-1$ and
$c_s-1$. This is where simultaneous row and column orthogonality
enters the construction.

## Round the ordinary cells

Permute the retained coordinates first in the source $F\otimes H_0$,
and write its four blocks as $\left(\begin{smallmatrix}A&P\\ Q&S
\end{smallmatrix}\right)$ with $A$ of order $n$. Put

$$
U=A+P(\sqrt h I-S)^{-1}Q,\qquad
\epsilon=\frac d{\sqrt h-d},\qquad \rho=(1+\epsilon)^{-1}.
$$

The inverse exists since $\|S\|_{\rm op}\le d$. For any vector $x$,
set $y=(\sqrt h I-S)^{-1}Qx$. The full Hadamard matrix maps
$(x,y)$ to $(Ux,\sqrt h\,y)$. Taking norms gives $U^TU=hI$.
Cauchy–Schwarz on an individual row of $P$ and column of $Q$ gives
$|U_{ij}-A_{ij}|\le\epsilon$. Consequently $\rho U_{ij}\in[-1,1]$.
Round each ordinary-by-ordinary cell independently to a sign of mean
$\rho U_{ij}$, retaining all distinguished signs fixed above. Call the
result $X$. This uses the independent rounding principle of Alexeev,
Jasper and Mixon. [Alexeev, Jasper and Mixon, §2](https://arxiv.org/html/2511.14653v2#S2)

Only $2nq$ cells belong to distinguished rows or columns. On those
cells $|\rho U_{ij}-A_{ij}|\le 2\epsilon$ and at most $n^{o(1)}$
prescribed signs have changed since the crop. The Frobenius norm of
the change from $\rho U$ to $\mathbb E X$ is therefore $n^{o(1)}$.
Also $(1-\rho)\|U\|_{\rm op}=O(d)$. Every random cell disagrees with
the crop with probability $O(d/\sqrt n)$. Let

$$
K=C\bigl(\sqrt{d\sqrt n\log n}+\log n\bigr).
$$

For a sufficiently large absolute $C$, the following estimates hold
simultaneously with probability at least $1-n^{-2}$.

- $\|X-\mathbb E X\|_{\rm op}\le K$. Each independent centered
  single-cell matrix has norm at most two. Its rectangular variance
  parameter, the largest row or column sum of the entry variances, is
  $O(d\sqrt n)$. Apply rectangular matrix Bernstein.
  [Tropp, Theorem 1.6](https://arxiv.org/abs/1004.4389)
- Any two ordinary rows have absolute inner product $O(K+q)$, and
  likewise for ordinary columns. The expectation is $O(q)$ because
  the corresponding rows of $\rho U$ are orthogonal and only the $q$
  distinguished positions have prescribed signs. The independent
  products over the other positions each have variance $O(d/\sqrt n)$,
  by comparison with the product of the original two signs. Scalar
  Bernstein and a union bound give the estimate.
- Each ordinary row or column of each ordinary block has signed sum
  within $K$ of its expectation. Its expectation has absolute value
  $O(d+1+d(d+1)/(\sqrt h-d))$. In the corresponding complete $H_0$
  block this row has sum zero. The crop and removal of the distinguished
  position lose at most $d+1$ summands. Every deleted row is ordinary,
  so the vector of sums of the rows of $Q$ over this column block
  has norm at most $\sqrt d(d+1)$. Multiplication by a row of $P$ and
  the inverse in $U$ yields the claimed bound. The proof for columns
  uses the deleted ordinary columns of $P$.
- The number of random changes from the crop on each row or column is
  $O(d\sqrt n+K)$. This follows from the same scalar inequality for the
  change indicators. There are $O(n^2+nq)$ scalar events in total.

The second and third estimates concern ordinary indices only. We bound
correlations involving distinguished indices after the repair.

## Restore the prescribed sums and check both Gram matrices

Write $R=n^{1/4+o(1)}$ for an upper bound on the discrepancy of
every ordinary block row and column from its prescribed signed sum,
using the preceding estimates and the profile bound. Work independently
in each ordinary block. Its dimensions are both $(1+o(1))h_0$.

First move each row sum monotonically to its target. Choose the
least-edited eligible column at each flip, counting the edits of this
repair. Both signs occur on $(1/2+o(1))h_0$ entries throughout the row
repair, by the starting and target sum bounds. There are $O(h_0R)$
flips in total, so each column receives $O(R)$ edits by averaging over
the eligible columns. Each row receives $O(R)$ by construction.

Next pair a column with excess positive entries with a column having
a deficit. The agreed totals ensure such pairs exist until both vanish.
In the original complete $H_0$ block, any two distinct ordinary columns
have the ordered sign pattern $(+,-)$ in exactly $h_0/4$ rows, since
they and the distinguished all-positive column are pairwise orthogonal.
A common block sign $F_{st}$ may interchange $(+,-)$ with $(-,+)$;
the counts agree. Removing rows costs at most $d+1$ candidates. Random
rounding costs $O(d\sqrt n+K)$ on each column. The first repair phase
and all second-phase moves on a given column cost $O(R)$, because in
the second phase its distance to its target decreases monotonically.
All these losses are $o(h_0)$. At least $h_0/5$ candidate rows thus
remain. Use the one with the fewest repair edits, counting both phases,
and switch its two signs. This preserves the row sum and brings both
columns one positive entry closer. The total cost of the two phases is
$O(h_0R)$ edits, so by averaging over the candidates every row finishes
with $O(R)$ edits. This proves that the prescribed margins are attainable
and bounds both row and column costs.

Across all $q$ blocks meeting a line, each line receives $O(qR)$ edits.
The difference $Y-X$ therefore has operator norm $O(qR)$ by the maximum
absolute row and column sum bound. Together with the rounding estimates
this gives $\|Y-U\|_{\rm op}\le n^{1/4+o(1)}$. The singular values of
$U$ equal $\sqrt h$, with $\sqrt h-\sqrt n=O(d/\sqrt n)$. The same
edits change any two-row or two-column inner product by $O(qR)$.

For an ordinary row and a distinguished row of class $s$, their final
inner product equals $\sum_t F_{st}u_t$ up to at most twice the
$n^{o(1)}$ edits made to that distinguished row. Its absolute value
is $n^{o(1)}$. Two distinct distinguished rows have original crop
correlation at most $d$ and received $n^{o(1)}$ edits. The identical
argument applies to columns. Finally each designated row retained the
signs $F_{st}$, so its inner product against every row is exactly its
coordinate of $Wu$ or $Wv$. This proves all the assertions.

The construction fixes a prescribed set of rows and columns at the start.
Adding another arbitrary row afterwards would require new column types
and new compatible block margins. This proof supplies neither that
extension for an existing output nor control of half the rows at general
orders.
If $r$ rows and $c$ columns still have a nonzero correlation, the
[support-product stopping criterion](gram_support_repair.md) guarantees
an exact finish when $rc\le2n$.

The [multiscale construction](multiscale_anchors.md) gives a symmetric
square with at least \(c n/\log n\) completely orthogonal rows and columns
at every sufficiently large multiple of four. It also gives \(2k\) exact
singular values \(\sqrt n\) when \(k\) rows and columns are designated.
The spectral and peak bounds on all remaining indices in the present
construction cover a different conclusion.
