# A pair test with a fixed positive gap at every sufficiently large order

There is an explicit sampling procedure at every sufficiently large
multiple of four. It returns an odd integer square $Y$ and admits a
choice of integer parameters after its exterior has been drawn. There
are absolute constants $\kappa,c>0$ such that, for **any** rule for
choosing these parameters,

```math
 \Pr(Y\text{ is a Hadamard matrix})\ \ge
               \ 1-e^{-cn}-p_n/\kappa .
```

Here $p_n$ is the probability of a nonzero dot product between two
uniformly chosen distinct rows, two uniformly chosen distinct columns,
or a fair choice between those tests. The proof supplies the input
distribution without assuming a sign completion exists. The unproved
part is an upper estimate for $p_n$ under a suitable rule. In
particular, $p_n=o(1)$ would give Hadamard probability tending to one.

## Drawing the exterior

Fix $\theta=\alpha/2$, where $\alpha$ is the absolute constant in the
random Paley lattice theorem. At every sufficiently large $4\mid n$
choose $n=a+b$ with $b=p+1$ a prime-field Paley order, $a$ a Hadamard
order, and $a/b\to\theta$. For example, use the dyadic grid $Q$ from
the integral construction. Take a prime congruent to $n-1\bmod Q$ in
$(n/(1+\theta),n/(1+\theta)+n^{3/5}]$. The short-interval estimate
applies as $Q=n^{o(1)}$ and $3/5>17/30$. The same grid covers $a$,
which is a fixed positive fraction of $n$. Fix any order-$`a`$ Hadamard
$A$. [Source orders](integral_paley_join.md#source-orders-and-the-choice-of-paley-rows) ·
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1)

Take $B,C$ to be two independent uniformly selected sets of $a$ rows
of the normalized order-$`b`$ Paley matrix $F$. Redraw if either
integer column lattice fails to equal the set of vectors in
$\mathbb Z^a$ of common parity. This equality is decidable by Smith
normal form. The probability that a trial passes tends to one.
After $n$ unsuccessful trials, use the first $a$ rows of one of
Chapman's half-width consecutive-row bases for each array. These
deterministic arrays pass the lattice test, since $a<b/2$. At large
$n$ the chance of reaching this fallback is at most $2^{-n}$.
One may order the selected rows or switch their signs after sampling.
These operations preserve both lattice equality and the real kernels.
[Simultaneous lattice estimate over all primes](random_paley_row_lattice.md)

For each accepted exterior, the integral construction solves
$ZB^{\mathsf T}=-C^{\mathsf T}A^{\mathsf T}$ and
$CZ=-A^{\mathsf T}B$ simultaneously with every entry of $Z$ odd.
The free block in Smith coordinates is an arbitrary integer matrix
of order $b-a$. Its distribution may depend on all the preceding data.
This produces a full square

```math
                  Y=\begin{pmatrix}A&B\\C^{\mathsf T}&Z\end{pmatrix}
```

whose first $a$ rows and first $a$ columns have the prescribed squared
norm $n$ and are orthogonal to all other lines on their axis.
[Exact solution of the integer equations](integral_paley_join.md#solving-the-two-integer-equations-together)

## Real vectors in the two kernels have large support

For some fixed $\eta>0$ depending only on $\theta$, with probability
at least $1-e^{-c n}$ after lattice acceptance, every nonzero real
vector in $\ker B$ or $\ker C$ has at least $\eta b$ nonzero entries.

Indeed, let $S$ be a set of $s$ column labels in $F$. The $b$ row
vectors restricted to $S$ span $\mathbb R^s$, since the original
columns are orthogonal. If the random selection loses column rank on
$S$, all of its rows belong to a hyperplane spanned by $s-1$ of
the $b$ restricted rows. To see this, extend an independent subset
of the selected rows to $s-1$ independent rows from the full array.
The argument allows $s=1$, using the zero subspace.

Choose a real normal to any such hyperplane and extend it by zeros off
$S$, obtaining a nonzero $x$ supported on at most $s$ coordinates.
The rows lying in the hyperplane are precisely the zeros of $Fx$.
There are at most $b/2+s$ such zeros. If the finite part of $x$ is
nonzero, the sum of its finite support and the finite support of $Fx$
is at least $b/2$, by the prime-field Paley uncertainty inequality.
If $x$ is supported at infinity, $Fx$ is a nonzero constant.
[Paley support proof](paley_sampler_inputs.md#real-support-in-a-prime-field-paley-matrix) · [Arbitrary omissions](local_join_criterion.md#a-prime-field-paley-support-bound-for-arbitrary-omissions) ·
[Tao's prime-order uncertainty theorem](https://arxiv.org/abs/math/0308286)

The probability that all $a$ sampled rows land among those zeros is
at most $(1/2+s/b)^a$ by sampling without replacement. A union bound
over supports and spanning rows gives, before the lattice check,

```math
 \Pr\{\exists\,0\ne x\in\ker B:\ |\mathop{\mathrm{supp}}x|\le\eta b\}
 \le\sum_{1\le s\le\eta b}\binom bs\binom b{s-1}(1/2+s/b)^a .
```

Write $H(t)=-t\log t-(1-t)\log(1-t)$. For small enough fixed
$\eta>0$, $2H(\eta)+\theta\log(1/2+\eta)<0$. The sum is then
exponentially small in $b$, since $a/b\to\theta$. The same holds
for $C$. Conditioning on a joint lattice event of probability $1-o(1)$
preserves the exponential bound after decreasing $c$. The deterministic
fallback costs at most another $2^{-n}$, absorbed by decreasing $c$ again.

One may also choose the exteriors jointly and retain only those with
both lattice equality and the real support property. At least one such
choice exists at every sufficiently large target order by the preceding
estimates. Checking all sets of at most $\lfloor\eta b\rfloor$ columns
for exact rational rank certifies the support property, at exponential
cost. After certification one may fix an exterior or reweight the
choices arbitrarily. The pair bound below then holds with no exceptional
probability. Thus a construction tailored to particular exteriors need
only control the pair rate on its own certified choices.

## Counting the pairs

Write $\Delta=YY^{\mathsf T}-nI$. Its first $a$ rows and columns are
zero. Each of the first $a$ columns of $Y$ is annihilated by $\Delta$,
since it has squared norm $n$ and is orthogonal to every other column.
Thus every row, and by symmetry every column, of the remaining $b$-square
defect belongs to $\ker C$. The column defect has the same property
with $\ker B$.

Let $\ell=\lceil\eta b\rceil$. On an exterior with the proved support
bound, a nonzero defect has a column meeting at least $\ell$ nonzero
rows. Each of those rows contains at least $\ell-1$ off-diagonal
nonzero entries. A square matrix has zero row defect exactly when it
has zero column defect. Therefore an imperfect draw is detected on
at least $\ell(\ell-1)/(n(n-1))$ of the pairs on **each** axis.
This fraction exceeds an absolute $\kappa>0$ for all sufficiently
large $n$. A zero defect forces each odd entry to have absolute value
one by the row norms. Accounting for the exceptional exteriors gives
the asserted probability inequality.

This yields an ordinary sign-valued procedure as well. If, for example,
$p_n\le\kappa(1-\delta)$ for fixed $\delta>0$, one trial yields a
verifiable Hadamard matrix with probability at least $\delta/2$ for
all sufficiently large $n$. Make independent trials, return the first
verified matrix, and return any fixed sign square if every trial fails.
With $k$ trials the mixed sign-pair failure probability is at most
$(1-\delta/2)^k$. Choosing $k> \log(n-1)/[-\log(1-\delta/2)]$ gives
the original strict threshold. The argument requires the estimate on
the odd squares constructed here. Estimates for other distributions
of sign matrices do not control $p_n$ for this law.

## What independent integer parameters give

Let the free entries in the Smith coordinates be independent and uniform
on a set of $k$ distinct integers. Conditional on any accepted exterior,
each off-diagonal dot product between two bottom rows is a nonzero
polynomial of degree at most two in those entries. Indeed a rank-one
homogeneous corner change is available as $uv^{\mathsf T}$ with $u\in\ker C$ and
$v\in\ker B$. One omitted Paley row on each side supplies such vectors
with every coordinate nonzero. This change is a real direction in the
Smith free block. Its quadratic contribution to the inner product of
distinct rows $i,j$ is $`u_i u_j\|v\|^2\ne0`$. The same reasoning holds
on columns. The elementary polynomial zero bound on a product grid gives

```math
 \left(1-\frac2k\right)\frac{b(b-1)}{n(n-1)}
       \ \le\ p_n\ \le\ \frac{b(b-1)}{n(n-1)} .
```

Thus increasing the range of independent integer draws makes almost
all pairs within the corner fail. Obtaining the required upper bound
calls for a different choice of the free entries.
