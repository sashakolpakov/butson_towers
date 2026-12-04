# Orthogonal sign rows that detect sparse vectors

Let $A,B$ be normalized Hadamard matrices of orders $a,b$, put $n=a+b$,
and choose $q\le\min(a,b)$. Independently permute the rows of $A$ and
$B$. Join their first $q$ rows in order, multiplying each row on the
$B$ side by its own independent uniform sign. Call the resulting
$q\times n$ matrix $P$. Distinct rows are orthogonal in each panel,
so $PP^{\mathsf T}=nI_q$ for every draw.

There are absolute constants $c,C>0$ such that for sufficiently large
$s\ge2$ and $q\ge C s\log^2(2s)\log(2ab)$, except on an event of
probability at most $\exp[-c\log(2ab)\log(2s)]$,
\[
 \tfrac12 q\|x\|_2^2\le\|Px\|_2^2\le\tfrac32 q\|x\|_2^2
 \qquad\text{for every }x\text{ supported on at most }s\text{ coordinates}.
\]
In particular, when $q$ is a fixed positive fraction of $n$, we may take
$s=\lfloor c_0 q/\log^3 n\rfloor$ for an absolute $c_0>0$. With
probability tending to one, every nonzero vector in $\ker P$ then has
more than $s$ nonzero coordinates.

## Concentration for a random matching

Write $I_l,J_l$ for the labels in the two permutations and $\sigma_l$
for the signs. For any fixed function $0\le f(i,j,\sigma)\le H$, with
$H>0$, let $\mu$ be its mean over uniform independent $(i,j,\sigma)$.
Set $Y=\sum_{l=1}^q f(I_l,J_l,\sigma_l)$. Then, for every $t>0$,
\[
 \Pr(|Y-q\mu|>t)\le 6\exp\!\left[-\frac{c t^2}{H(q\mu+t)}\right].       \tag{1}
\]
To see this, write $\bar f(i,j)=\mathbb E_\sigma f(i,j,\sigma)$ and
$g(i)=\mathbb E_j\bar f(i,j)$. Consider the three successive sums
\[
 Y_1=\sum_l g(I_l),\qquad
 Y_2=\sum_l\bar f(I_l,J_l),\qquad Y_3=Y .
\]
Their means conditional on the preceding choices are $q\mu,Y_1,Y_2$,
respectively. For the first two transitions use Chatterjee's inequality
for a permutation sum of entries in $[0,H]$. With mean $v$, it bounds
the probability of a deviation $u$ by $2\exp[-u^2/(4Hv+2Hu)]$.
For $Y_1$ take an $a$-by-$a$ array whose first $q$ rows equal $g$ and
whose other rows vanish. Given the $I_l$, take a $b$-by-$b$ array with
first $q$ rows $\bar f(I_l,\cdot)$ and all other rows zero for $Y_2$.
The third transition has independent bounded terms conditional on both
permutations, so the ordinary Bernstein bound applies with variance at
most $H Y_2$. On the event that each previous deviation was at most
$t/3$, the next conditional mean is at most $q\mu+2t/3$. Bounding the
first deviation above $t/3$ proves (1).
[Chatterjee, Proposition 1.1](https://arxiv.org/pdf/math/0604352#page=2)

## Transfer of the restricted isometry estimate

Use the unscaled sign matrix $M=A\otimes B\otimes H_2$ of order
$N=2ab$, indexing the normalized columns of the three factors from
zero. Select the $n$ distinct columns $(u,0,0)$ and $(0,v,1)$.
Row $(i,j,e)$ on these columns is $(A_{i,*},(-1)^e B_{j,*})$.
Thus $P$ is the restriction of $M$ to these columns and the matched
row labels above. The population mean of $|(Mx)_j|^2$ is $\|x\|_2^2$
for every vector on the full column set because $M^{\mathsf T}M=NI$.

We use the finite families in the proof of Theorem 3.1 of Haviv and
Regev. Here are the details of the change in sampling law. Fix a
sufficiently small constant $\epsilon>0$, choose $\eta=c_1/s$, let
$T=\lceil\log_2(1/\eta)\rceil$, and put $\gamma=\eta/(2T)$. At each
level $1\le i\le T$, their Claim 3.3 supplies a deterministic family
of at most $N^{C_\epsilon 2^i\log(1/\gamma)}$ nonnegative functions
bounded by $9\,2^{-i}$. For one such function with mean $\mu$, (1) at
deviation $q(\epsilon\mu+\eta/(2T))$ bounds the failure probability by
\[
            6\exp[-c_\epsilon 2^i q\eta/T].
\]
Indeed $(\epsilon\mu+v)^2/(\mu+\epsilon\mu+v)\ge c_\epsilon v$
for $v>0$. A union bound over the functions and levels succeeds with
the stated probability when
$q\ge C_\epsilon \eta^{-1}T\log N\log(1/\gamma)$, which follows
from the sample size in the theorem. This replaces the independent
row concentration in their Lemma 3.4.
[Haviv and Regev, Claim 3.3 and Lemma 3.4](https://arxiv.org/pdf/1507.01768#page=7)

Their Lemmas 3.5 and 3.6 apply to every fixed multiset of sampled row
labels. The independent draws inside Lemma 3.5 approximate a fixed
vector by sampling its **columns** after that multiset is fixed.
Thus the two approximation bounds of Lemma 3.6 hold for our matched
labels as well. Summing the simultaneous bounds from the preceding
paragraph and applying those approximations, as in their proof of
Theorem 3.1, gives for all $x$ the error bound
\[
 \left|q^{-1}\sum_{j\ {\rm sampled}} |(Mx)_j|^2-\|x\|_2^2\right|
       \le C_0\epsilon\|x\|_2^2+C_0\eta\|x\|_1^2
\]
with absolute $C_0$. On $s$ coordinates $\|x\|_1^2\le s\|x\|_2^2$.
Taking $\epsilon,c_1$ sufficiently small and restricting to the selected
columns proves both inequalities.
[Haviv and Regev, Lemmas 3.5–3.6 and Theorems 3.1 and 3.7](https://arxiv.org/pdf/1507.01768#page=8)

## Several panels

Take $D$ normalized Hadamard matrices of orders $l_1,\ldots,l_D$
with $\sum_j l_j=n$, and choose $q\le\min_j l_j$. Independently
permute the row labels in each panel, keep the first $q$, and give
each row in each panel a fresh independent sign. Join the panels
in the sampled order to form $P$. Again $PP^{\mathsf T}=nI_q$.
The same two norm bounds hold with failure probability at most
$C(D+1)\exp[-c\log(2n)\log(2s)]$ provided
\[
             q\ge C(D+1)^2s\log^2(2s)\log(2n).                  \tag{2}
\]

For the scalar concentration estimate, let $Y$ be the sum of a fixed
function with values in $[0,H]$ over the $q$ sampled labels and signs.
Let $Y_0=q\mu$ be its population mean. For $1\le j\le D$ let $Y_j$
be its conditional mean given the first $j$ panel permutations.
To compute a summand of $Y_j$ one averages the function over the
remaining coordinates of that row. Their marginal law is still
uniform product measure since the panels are independent. Given the
first $j-1$ permutations, $Y_j$ is therefore a permutation sum on
panel $j$ with first $q$ rows in $[0,H]$, zero remaining rows and
conditional mean $Y_{j-1}$. Given all permutations, the final step
from $Y_D$ to $Y$ uses independent sign vectors in the $q$ different
rows. Apply the scalar bounds above with a step size $t/(D+1)$.
Before the first step exceeding this size, its conditional mean is
at most $q\mu+t$. A union bound yields
\[
 \Pr(|Y-q\mu|>t)
 \le 2(D+1)\exp\!\left[-\frac{c t^2}{(D+1)^2 H(q\mu+t)}\right].
\]

Apply the approximation
argument directly to the rectangular array with row domain
$\Omega=\prod_j([l_j]\times\{\pm1\})$ and the $n$ joined columns.
Under uniform product measure on $\Omega$ the columns are orthonormal:
within a panel this is the Hadamard column identity, and between panels
the independent signs give mean zero. Each entry has absolute value one.

In Claim 3.2 of Haviv and Regev, a level-$i$ approximant is specified by
a list of $O(2^i\log(1/\gamma))$ columns and one of four phases per
column. There are $4n$ choices per item. Claim 3.3 therefore bounds the
size of the resulting family of nonnegative functions by
$(4n)^{C_\epsilon2^i\log(1/\gamma)}$, irrespective of $|\Omega|$.
For Lemma 3.5 the approximation by independent random columns gives
a small failure probability at each fixed evaluation row. Averaging over
the uniform measure on $\Omega$ and the empirical measure on the fixed
sample controls the fraction of exceptional rows in each. There is no
union bound over $\Omega$. Lemma 3.6 then compares the two averages of
the same functions as before. Taking the union bound at each level now gives (2), including
the factor $2(D+1)$ from the scalar concentration bound. For $q\asymp n/D$ and
$D=O(\log n)$ we can thus take $s\gg n/\log^6 n$ with probability
tending to one.
[Haviv and Regev, construction of the approximation sets and proof of Lemma 3.5](https://arxiv.org/pdf/1507.01768#page=6)

The [column-pair criterion](matched_frame_completion.md) applies this
estimate to full sign squares and gives a nonsingular filling at each
sufficiently large admissible order.
