# Time to the continuous Gram energy rounding threshold

Let $n=4m$, $v=n-1$, $r=2m-1$, and let $P$ consist of the real
$v$-square matrices in $[0,1]$ with all row and column sums $r$.
Write $\mu$ for uniform probability on this $d=(v-1)^2$ dimensional
polytope, and put
$$
 E(x)=\|xx^{\mathsf T}-mI-(m-1)J\|_F^2,\qquad
 u_*=\sqrt n/160,\qquad A=\{x\in P:E(x)\le u_*\}.
$$
Every point of $A$ rounds entrywise to a normalized Hadamard core, and
each such core belongs to $A$. Thus $A$ is empty at any order without
a Hadamard matrix. [Fractional rounding theorem](fractional_energy_gap.md)

Consider the normally reflected diffusion with generator
$\Delta-\nabla V\cdot\nabla$ on the margin affine space and potential
$V=16E/n^2$. Its invariant law is $d\pi=e^{-V}d\mu/\int e^{-V}d\mu$.
At every order, $\mu(A)$ and $\pi(A)$ are at most
$\exp[-\tfrac54 n^2\log n+O(n^2)]$. Whenever a Hadamard matrix exists,
both probabilities have logarithm
$$
                         -\tfrac54 n^2\log n+O(n^2).
$$
Let $\tau$ be the first time the process enters $A$, including time
zero. Starting in equilibrium at orders admitting a Hadamard matrix,
its mean and median satisfy
$$
 \log\mathbb E_\pi\tau=\tfrac54 n^2\log n+O(n^2),\qquad
 \log\operatorname{med}_\pi\tau=\tfrac54 n^2\log n+O(n^2).
$$
The same time estimates hold from the two starting laws specified below.
The drift throughout is the gradient drift of $V$. The stages that reward
decoded pair counts have another potential. [Reflected process](reflected_pair_diffusion.md)

## Volume at a prescribed energy

For absolute $c,C>0$ and all $0<u\le c n^3$,
$$
 \mu\{E\le u\}\le e^{Cn^2}\left(\frac{\sqrt u}{n^{3/2}}\right)^d.
 \tag{1}
$$
If a Hadamard matrix exists at order $n$, then
$$
 \mu\{E\le u\}\ge e^{-Cn^2}\left(\frac{\sqrt u}{n^{3/2}}\right)^d.
 \tag{2}
$$
Both bounds also hold for $\pi$, after adjusting $C$. Indeed
$V=n^{-2}\|H(x)H(x)^{\mathsf T}-nI\|_F^2$ for the bordered square
with interior $2x-J$. Each defect entry has magnitude at most $n$,
so $0\le V\le n^2$.

Use the upper-left $(v-1)$-square as coordinates on the margin affine
space. Its Jacobian is constant, so it preserves volume ratios. The
chart volume of $P$ is at most one. For a lower bound put $Q=I-J/v$ and
$p=r/v$. Embed a $(v-1)$-square $B$ in the upper-left of a $v$-square
$B_0$ with last row and column zero, and set $y=pJ+QB_0Q$. If every
entry of $B$ has magnitude at most $1/16$, every entry of $QB_0Q$ has
magnitude at most $1/4$, by subtracting the row and column means and
adding the grand mean. Thus $y\in P$, since $1/3\le p<1/2$. The
linear part in the chart is $B\mapsto DBD$ with
$D=I_{v-1}-J_{v-1}/v$. Its eigenvalues as an operator on squares are
the pairwise products of the eigenvalues of $D$, which are $1/v$ once
and one otherwise. The chart volume of the image cube is
$8^{-d}v^{-2(v-1)}$.

For $x\in P$ put $b_i=r-\sum_jx_{ij}^2=\sum_j x_{ij}(1-x_{ij})$.
These are the negatives of the diagonal Gram defects, so
$\sum_i b_i^2\le E(x)$. Since $\min(a,1-a)\le2a(1-a)$ on $[0,1]$,
some binary square is within entrywise $\ell^1$ distance
$2\sqrt{vE(x)}$ of $x$. The same upper bound applies in the chart.
A $d$-dimensional $\ell^1$ ball of radius $L$ has volume
$(2L)^d/d!\le(2eL/d)^d$. Cover the sublevel set by these balls about
at most $2^{v^2}$ binary squares, then divide by the lower bound on
the chart volume of $P$. Since $v^{2(v-1)}=e^{O(n\log n)}$ and
$\sqrt v/d=O(n^{-3/2})$, this proves (1).

At least half the chart
cube above has $\|B\|_{\rm op}\le C_0\sqrt n$ for an absolute $C_0$.
Indeed take independent uniform coordinates on $[-1/16,1/16]$. For
fixed real unit $a,b$, the tail of $|a^{\mathsf T}Bb|$ at $t$ is at
most $2e^{-c_0t^2}$ by the bounded independent summand inequality and
$\sum_{ij}a_i^2b_j^2=1$. Take $1/4$-nets of cardinality at most
$9^{v-1}$ on both unit spheres. The maximum on the nets is at least
half the operator norm. A sufficiently large $C_0$ gives the claim.

The corresponding image $P_0\subset P$ has relative measure at least
$\tfrac12 8^{-d}v^{-2(v-1)}$. Choose any $g\in P$ and put $w=E(g)$.
For $y\in P_0$ write $G=g-pJ$ and $U=y-pJ$. They annihilate constants
on both axes. We have $\|G\|_F,\|U\|_F\le n$ and
$\|U\|_{\rm op}\le C_0\sqrt n$. At $x=(1-s)g+sy$ with $0\le s\le1$,
the Gram defect on the constant subspace is zero. On $\mathbf1^\perp$
it is
$$
 (1-s)^2(GG^{\mathsf T}-mQ)-(2s-s^2)mQ
       +s(1-s)(GU^{\mathsf T}+UG^{\mathsf T})+s^2UU^{\mathsf T}.
$$
The first term has Frobenius norm at most $\sqrt w$. The other three
together have norm at most $C_1sn^{3/2}$ by the bounds on $G,U$ and
$\|Q\|_F=\sqrt{v-1}$. Thus for $w<u\le c n^3$, take
$s=(\sqrt u-\sqrt w)/(C_1n^{3/2})$, with $c$ chosen so $s\le1$.
Convexity gives $x\in P$, and the map $y\mapsto x$ scales volume by
$s^d$. We obtain the more general lower bound
$$
 \mu\{E\le u\}\ge e^{-Cn^2}
          \left(\frac{\sqrt u-\sqrt w}{n^{3/2}}\right)^d.       \tag{2a}
$$
A normalized Hadamard core has $w=0$, giving (2). At $u=u_*$ or any
fixed positive multiple of $u_*$,
$d\log(\sqrt u/n^{3/2})=-\tfrac54 n^2\log n+O(n^2)$.

There is also an unconditional range for the matching lower bound.
At every sufficiently large $4\mid n$ there is a binary core with
$w\le B_n=n^2\exp(C_2(1+\log\log n)^2)$ for an absolute $C_2$. Thus
(1) and (2a) give both sides of the volume estimate within $e^{O(n^2)}$
throughout $4B_n\le u\le c n^3$, since $\sqrt u-\sqrt w\ge\sqrt u/2$.
[Construction of the core](approximate_packet_energy.md)

## Visits in continuous time

Write $A'=\{E\le4u_*\}$. Starting at any $x\in A$, the probability
of belonging to $A'$ at a prescribed time $s\le t_0=c_2u_*/n^3$ is
at least $1/2$, for small absolute $c_2>0$. To see this, $Y=x-pJ$
has $\|Y\|_{\rm op}\le\sqrt{m+\sqrt{u_*}}$ by its Gram on
$\mathbf1^\perp$. If $x+Z\in P$ and $\|Z\|_F\le c_3\sqrt{u_*/n}$,
the zero margins of $Z$ give
$$
 \sqrt{E(x+Z)}
 \le\sqrt{u_*}+2\sqrt{m+\sqrt{u_*}}\,\|Z\|_F+\|Z\|_F^2
 \le2\sqrt{u_*}
$$
for small absolute $c_3$. The drift has Frobenius norm $O(n)$ on $P$.
Indeed the gradient in $H$ of $n^{-2}\|HH^{\mathsf T}-nI\|_F^2$
has norm at most $4n^{-2}(\|H\|_{\rm op}^2+n)\|H\|_F=O(n)$, and
passing to core coordinates costs a factor at most two. Convexity
makes the reflection term in the change of $\|X_s-x\|_F^2$
nonpositive. Itô's formula, $2ab\le a^2+b^2$, and Grönwall give
$\mathbb E_x\|X_s-x\|_F^2\le C_2n^2s$ for $0\le s\le1$, using
Brownian coefficient $\sqrt2$ in $d$ dimensions. Markov's inequality
proves the assertion.

In stationarity the expected time spent in $A'$ up to $T+t_0$ is
$(T+t_0)\pi(A')$. By the strong Markov property at the first hit,
each hit by $T$ contributes expected occupation at least $t_0/2$ in
the following $t_0$ units. Thus at every order
$$
 \mathbb P_\pi(\tau\le T)\le 2(1+T/t_0)\pi(A').                 \tag{3}
$$
Bound (1) at $4u_*$ puts the right side below $1/2$ for
$T=\exp[\tfrac54 n^2\log n-C_4n^2]$ and sufficiently large absolute
$C_4$. The lower bounds on the median and the mean follow.

For the reverse inequality the reversible diffusion has spectral gap
at least $\lambda=v^{-2}e^{-n^2}$, by the convex-domain Neumann gap
for diameter at most $v$ and comparison using $\operatorname{osc}V\le n^2$.
[Gap comparison](reflected_pair_diffusion.md#a-finite-time-that-suffices)

Let $P_1$ be its unit-time transition operator and let $Q_A$ multiply
by $1_{A^c}$. If $f=Q_Af$, Cauchy–Schwarz gives
$\operatorname{Var}_\pi f\ge\pi(A)\|f\|_2^2$. Contraction on
mean-zero functions gives
$$
 \langle f,P_1f\rangle\le(1-(1-e^{-\lambda})\pi(A))\|f\|_2^2.
$$
$Q_A P_1 Q_A$ is positive semidefinite because $P_1=P_{1/2}^2$.
Its powers bound the probability of missing $A$ at all integer times
from $0$ to $j$ by $\exp[-(1-e^{-\lambda})\pi(A)j]$ under $\pi$.
This also bounds $\mathbb P_\pi(\tau>j)$. Summing and using (2) at
$u_*$ gives the claimed mean upper bound. Markov's inequality gives
the median upper bound.

## Two specified starting laws

The same time estimates hold for the uniform law on the central
radius-$1/4$ ball and for the law at the end of the independent
Brownian initialization in the reflected process. The clock starts
when the gradient diffusion begins. Each initial law $\nu$ has
density at most $K=e^{n^2}(64v)^d$ relative to $\pi$. In particular
$\log K=n^2\log n+O(n^2)$. [Bounds for the starting densities](reflected_pair_diffusion.md#a-finite-time-that-suffices)

Run the base process for $T_b=e^{2n^2}$. Its probability of hitting
$A$ before $T_b$ is bounded by $K$ times (3), hence is at most
$\exp[-\tfrac14 n^2\log n+O(n^2)]$. By $L^2(\pi)$ contraction its
unconditional law at $T_b$ is within
$\tfrac12\sqrt K e^{-\lambda T_b}=o(1)$ of $\pi$ in total variation.
For any subsequent time interval its hit probability is bounded by
the stationary hit probability plus this error. Taking
$T=\exp[\tfrac54 n^2\log n-C_4 n^2]$ in (3) and increasing $C_4$
if needed puts the chance of any hit through $T_b+T$ below $1/2$
for large $n$. Conversely the integer-time survival bound from $\nu$
is at most $\min(1,K e^{-(1-e^{-\lambda})\pi(A)j})$. Summing it costs
at most $2+(1+\log K)/[(1-e^{-\lambda})\pi(A)]$ in the mean. This
proves both time bounds from these starting laws whenever a Hadamard
core exists.

## Observing the unknown minimum to rounding-scale accuracy

The same reflected process gives a finite-time estimate at every
sufficiently large multiple of four. Let $w=\min_{x\in P}E(x)$ and
$\varepsilon_n=\sqrt n/(160\log n)$. Start from equilibrium or from
either of the two starting laws above. At the integer times through
\[
 T_n=\left\lceil\exp\bigl(2n^2\log n+C n^2(1+\log\log n)^2\bigr)\right\rceil,
\]
keep the state with the smallest observed energy. For a sufficiently
large absolute $C$, this state has energy at most $w+\varepsilon_n$
with probability at least $1-e^{-n^2}$. Neither the stopping time nor
the choice of state requires knowing $w$.

To see this, apply (2a) at a minimizer with $u=w+\varepsilon_n$.
The all-order bound $w\le B_n$ gives
\[
 \sqrt u-\sqrt w\ge\frac{\varepsilon_n}{2\sqrt{B_n+\varepsilon_n}}.
\]
Thus for $A_\varepsilon=\{E\le w+\varepsilon_n\}$, comparison with
the invariant density yields
$\pi(A_\varepsilon)\ge
\exp[-2n^2\log n-O(n^2(1+\log\log n)^2)]$.
The integer-time survival bound above applies with $A_\varepsilon$
in place of $A$. Its exponential rate is at least
$(1-e^{-\lambda})\pi(A_\varepsilon)$ and its prefactor is at most
$K$ with $\log K=O(n^2\log n)$. Increasing $C$ gives the stated failure
probability. A small additive error estimates the minimum even when it
is positive. For a Hadamard order $w=0$, and the retained state rounds
to a Hadamard core.
