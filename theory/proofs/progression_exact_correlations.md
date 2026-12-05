# Exact zero correlations along an arithmetic progression

Let $m$ be odd, $q_0=16\lfloor m/32000\rfloor$, and let four odd
integers $g_1,\ldots,g_4$ satisfy $\sum_i g_i^2=4m$. There are
absolute $c,\epsilon>0$ with the following property. At every
sufficiently large $m$, choose any set $H\subset[1,\lfloor\epsilon m/2\rfloor]$
of $1\le k\le c\sqrt{m/\log m}$ distinct integers. Four symmetric
cyclic sign words with these row sums have total periodic correlation
$$
 R(q_0+16h)=0 \qquad(h\in H).
$$
All remaining nonzero correlations are divisible by 16. The proof
below gives $|R(s)|=O(\sqrt{mk\log m})$ simultaneously at those shifts.
A sharper choice of the same switches gives $\max_{s\ne0}|R(s)|=
O(\sqrt{m\log m})$ and $\sum_{s\ne0}R(s)^2=O(m^2)$ while preserving
every prescribed zero and all four sums.
[Proof of the global bounds](progression_global_correlations.md)
Relabeling the cyclic group by any unit modulo $m$ gives the same
conclusion on the corresponding dilate of this progression. The shifts
can be selected before choosing the words. The result allows more
prescribed shifts here than the fourth-root bound for arbitrary
shift sets. Exact vanishing on an entire cycle would require control of
$(m-1)/2$ correlations.

We use the interval construction, sign and margin conventions, and
integer Fourier estimates from the [symmetric quartet proof](symmetric_cyclic_correlations.md).
The Fourier estimates there treat independent bounded integer vectors.
The new point here is to obtain a variance of order $m$ in *every*
direction on the chosen correlations, by exposing one of two lists of
switch bits before the other.

## A slope with one independent bit in each coordinate

Use an endpoint $.128m<L<.132m$ allowed in the margin proof.
Write $t_0=\lfloor .073m\rfloor$, $N=\lfloor\epsilon m\rfloor$
for a sufficiently small absolute $\epsilon>0$, and use the bits at
$$
 t_i=t_0+8i,\qquad u_j=2t_0+q_0+3+16j,\qquad 0\le i,j<N.
$$
Take $\epsilon<10^{-6}$. The support calculation in
[the proof modulo 32](symmetric_cyclic_correlations.md#prescribing-the-next-bit-on-a-positive-fraction-of-the-shifts)
shows that each physical site sees at most one listed bit. No two
sites in the $t$ list, or in the $u$ list, have a tested separation.
Between the lists the only edges at $q_0+16h$ join $2t_i+2$ to
$u_j-1$ and their reflections, with $j-i=h$. The integer mixed
difference of $R(q_0+16h)/16$ is $+1$ or $-1$ at that pair.
Its sign is determined by the bits outside the lists, since the
columns at the two endpoints see only their own listed bit.

For margin adjustments reserve a third set of bits $V_s$ with
$.074m<s<.07402m$. For fixed $L$, their sites lie in four groups
near $2s,s,L-s,L+s$ and their reflections. Each group's diameter
is less than $.00005m$. Distinct groups are at least $.01m$ apart.
The closest groups to the $t$ or $u$ lists in the preceding display
are still more than $.0008m$ away, whereas each tested displacement
is less than $.00051m$. Thus these extra switches have no tested edges
among themselves or to either list. Discard candidates whose
fourteen observed signs in the margin proof involve any listed bit.
The bounded-incidence count in that proof discards $O(N)$ candidates.
Choose $\epsilon$ sufficiently small that a positive fraction of $m$
candidates remain. Reserve a positive fraction with disjoint observed
neighbourhoods. This also ensures disjoint physical switch supports,
by discarding the bounded number of other candidates whose supports
meet each chosen one.

Expose the bits outside these three lists. The type of a single
margin switch, up to reversing its two states, is determined independently
of all reserved bits. With probability $1-o(1)$ at least $M=\lfloor
\epsilon' m\rfloor$ switches of each of the four types are available,
for some fixed $\epsilon'>0$. Retain $M$ per type and expose the other
margin switches. As in the margin proof, the retained switches have
increments $e_i$ in the scaled margin coordinates after orienting
their states. Each of the $u$ and $t$ switches preserves the margins
modulo four: at each position type the changed sites come in pairs
with the same fixed $y$ value, away from both interval boundaries.
The event that the residues agree with the target therefore has
its original probability $1/8$ and is determined at this exposure.

Now expose the independent fair bits $a_i=V_{t_i}$. For
$\lfloor N/2\rfloor\le j<N$, the increment in the vector of tested correlations divided
by 16 when $V_{u_j}$ goes from zero to one is
$$
         v_{jh}=d_{jh}+\sigma_{jh}a_{j-h},\qquad
         h\in H,\qquad \sigma_{jh}\in\{-1,1\}.
$$
The integers $d_{jh}$ and signs $\sigma_{jh}$ were fixed before
exposing $a$. This follows from the unique cross edge for each $(j,h)$
and the absence of tested edges among $u$ switches. All the increments
are absolutely bounded, since a switch changes at most sixteen
physical columns. Its scaled margin increment $p_j\in\mathbb Z^4$
was also fixed before exposing $a$, by disjointness of physical
supports. We retain all $N$ of the $u$ bits. Only the indices $j\ge\lfloor N/2\rfloor$
are needed in the following bound.

## Uniform decay over the frequency cube

For frequencies $(w,\theta)\in[-\pi,\pi]^{4+k}$ let
$T_j=p_j\cdot w+v_j\cdot\theta$. Write $\|x\|_{2\pi}$
for the distance from $x$ to $2\pi\mathbb Z$. With probability
$1-o(1)$ over $a$, uniformly over every previous exposure, we have
$$
 \sum_{j=\lfloor N/2\rfloor}^{N-1}\|T_j\|_{2\pi}^2
       \ \ge\ c_1 N\min(\|\theta\|_2^2,1)
       \qquad(\|\theta\|_2\ge m^{-2}).                 \tag{1}
$$

For fixed frequencies and $j$, the random part of $T_j$ is the sum
of independent Bernoulli increments $\sigma_{jh}\theta_h$. There
is a fixed positive probability that its distance after any fixed
translation is at least $c_2\min(\|\theta\|_2,1)$. For
$\|\theta\|_2\ge\rho$ with a fixed small $\rho>0$, this follows from
$$
 \mathbb E(1-\cos T_j)\ge1-\prod_h |\cos(\theta_h/2)|
                     \ge1-\exp(-c_3\|\theta\|_2^2).
$$
For $0<\|\theta\|_2<\rho$, subtract two independent copies. The
difference $D$ has variance $\|\theta\|_2^2/2$ and fourth moment at
most $C\|\theta\|_2^4$. Paley–Zygmund applied to $D^2$, then Markov's
bound for $|D|>\pi$, give $c_4\|\theta\|_2\le |D|\le\pi$ with fixed
positive probability. The triangle inequality for circle distance
gives the claim for one of the copies, and hence for its law.

Write $Y_j$ for the indicator of this distance event, with probability
at least $p>0$. Each independent input $a_i$ enters at most $k$
indicators, at the indices $j=i+h$ with $h\in H$. The probability
that fewer than $(p/4)\lceil N/2\rceil$ of the indicators are one is
$\exp(-\Omega(N/k))$. Indeed, for nonnegative factors $f_j$ on the
same inputs, integration one input at a time and Hölder's inequality
with exponent $k$ give $\mathbb E\prod_j f_j\le
\prod_j(\mathbb Ef_j^k)^{1/k}$. At any integration step at most $k$
factors involve that input, and one can pad with constant factors.
Taking $f_j=\exp(-Y_j/k)$ bounds the exponential moment by
$(1-p(1-e^{-1}))^{\lceil N/2\rceil/k}$. Markov's inequality gives the
stated bound. This is the elementary form of the
[read-$k$ tail inequality of Gavinsky, Lovett, Saks and Srinivasan](https://doi.org/10.1002/rsa.20532).

Cover the frequency cube by a grid of mesh at most $m^{-4}$,
applying this estimate at points with $\|\theta\|_2\ge m^{-2}/2$.
There are $\exp(O(k\log m))$ grid points. The failure probability
tends to zero for the stated small $c$. Changing frequencies by one
mesh unit changes a phase by $O(km^{-4})=o(m^{-2})$. This proves (1).

## Centering and hitting zero in the integers

We may now fix an exposure with (1), enough margin switches of every
type, and the required margin residues, in which every conditional
mean correlation and every margin difference from target is
$O(\sqrt{m\log m})$. For the last assertion use the bounded-differences
bound and conditional Jensen from the symmetric quartet proof,
including the exposure of $a$ and the selection of margin switches.
Taking the implied constant large makes failure $o(1)$ over all
shifts at once. The residue event has fixed positive probability,
while each other requirement fails with probability $o(1)$.

Let $z_e$ be the combined margin and lag increment of each remaining
bit in the scaled integer coordinates. These statistics are an affine
linear function of the independent bits, since their physical supports
are mutually disjoint and no two of their supports share a tested
edge. Put $G=\sum_e z_ez_e^{\mathsf T}$. If the lag components of
the type $i$ margin increments average to $\bar b_i$, then
$$
 (w,\theta)^{\mathsf T}G(w,\theta)
  \ \ge\ c_6m\Bigl(\|\theta\|_2^2+
             \sum_{i=1}^4|w_i+\bar b_i\cdot\theta|^2\Bigr).   \tag{2}
$$
The margin contribution follows from Jensen's inequality. For the lag
term first suppose $\|w\|_\infty\le C_0\sqrt{k}\|\theta\|_2$ and
$\theta\ne0$. Scale $(w,\theta)$ until $\|\theta\|_2=m^{-2}$.
All scaled frequencies lie in the cube. Inequality (1), together with
$|T_j|\ge\|T_j\|_{2\pi}$, implies the homogeneous real quadratic
bound needed in (2). For larger $\|w\|_\infty$, take $C_0$ large
compared with the absolute coordinate bound on $\bar b_i$; the
margin contribution itself controls $m\|\theta\|_2^2$.

Let $\mu$ denote the difference between the desired combined vector and
its conditional mean. Bias the bit with increment $z_e$ by
$\delta_e=z_e^{\mathsf T}G^{-1}\mu$ away from $1/2$. The mean then
hits the target exactly. Inequality (2) and the bounded coordinates
give
$$
 z_e^{\mathsf T}G^{-1}z_e=O(k/m),\qquad
 \mu^{\mathsf T}G^{-1}\mu=O(k\log m).
$$
For the second bound, write the pairing with $\mu$ in the coordinates
$w_i+\bar b_i\cdot\theta,\theta$. Each of its coefficients still has
magnitude $O(\sqrt{m\log m})$ because there are only four margins.
Cauchy–Schwarz gives $\max_e|\delta_e|=O(k\sqrt{\log m/m})$.
Decreasing $c$ keeps all bit probabilities in $[1/4,3/4]$.
Also $\sum_e\delta_e^2=\mu^{\mathsf T}G^{-1}\mu=O(k\log m)$.

For clarity, the hypotheses of the growing-dimensional integer Fourier
estimate in the [symmetric quartet proof](symmetric_cyclic_correlations.md#prescribing-exact-shifts-while-keeping-all-the-congruences)
can be checked directly. Let $\Sigma$ be the covariance of the biased
statistics and $Q$ its quadratic form on frequencies. Then
$\Sigma\ge(3/16)G$ and every centered one-bit state $x$ has
$x^{\mathsf T}\Sigma^{-1}x\le\lambda=Ck/m$.
There are $O(m)$ such states, with bounded coordinates. Put
$r=A\sqrt{k\log m/m}$ for a sufficiently large fixed $A$. Outside
$\|\theta\|_2\le r$, (1) bounds the characteristic function by
$\exp(-c_7 A^2 k\log m)$, since the modulus of a biased Bernoulli
factor is at most $\exp(-c_8\|T_j\|_{2\pi}^2)$. If
$\|\theta\|_2\le r$ but $\|w\|_\infty>C_1\sqrt{k}r$, all $M$ margin
switches in a largest margin coordinate have wrapped phase at least
$\|w\|_\infty/2$, yielding the same bound. The centered state phases
within this box have magnitude $O(\sqrt{k}r)$, as small a fixed
constant as needed by decreasing $c$.

These are the covariance, exterior integral, and bounded-phase
estimates used in the Taylor expansion (3) and Gaussian shell bounds
of that proof. Its dimension is now $D=k+4$, and
$D\lambda\log m=O(k^2\log m/m)$ is sufficiently small. Those bounds
make the central integral at least half its Gaussian value, and the
exterior integral smaller than the resulting main term. Bounded
coordinates and $O(m)$ independent terms give the same determinant
lower bound $\exp(-C_2k\log m)$ for the normalized Gaussian integral.
Fourier inversion therefore gives probability at least
$\exp(-C_3k\log m)$ of meeting *all* the exact integer targets,
including the four sums.

In these estimates one may first fix the widths $\epsilon,\epsilon'$
of the switch sets, then take $A$ large enough for the exterior
integral, and finally take $c$ small enough for the frequency grid,
the bias bounds and the central integral.

Finally, changing one remaining bit changes any untested correlation
by $O(1)$. A coupling of the fair and biased bits bounds the change
of its mean by $O(\sum_e|\delta_e|)=O(\sqrt{mk\log m})$. Bounded
differences under the biased product law give a joint failure
probability at most $2m\exp(-c_9 A_1^2 k\log m)$ for the claimed
correlation bound, with a sufficiently large absolute multiplier
$A_1$. This is smaller than the probability of meeting the integer
targets. All nonzero correlations remain divisible by 16 by the
original physical construction.

## A prescribed list anywhere on an odd cycle

There is an absolute $\gamma>0$ with the following consequence. Give
any list $T$ of at most $c\sqrt{m/\log m}$ distinct nonzero shifts
up to sign any nonnegative weights. One can choose a sublist carrying
at least $\gamma$ of the total weight, before constructing the words,
and attain zero on that entire sublist with the prescribed sums.
Thus the shifts in the original list may be anywhere on the cycle.
The theorem on a single progression gives all the shifts on its list.

To see this, divide the displayed progression by 16 in $C_m$. It is
an ordinary interval of $\lfloor\epsilon m/2\rfloor$ residues. A
uniform unit multiple of a fixed shift of additive order $b$ is
uniform among the $(m/b)u$ with $1\le u\le b$ and $(u,b)=1$.
Indeed unit reduction from $m$ to any divisor $b$ is surjective by
prime-power lifting and the Chinese remainder theorem. The proportion
of this orbit in the interval is $\epsilon/2+O(2^{\omega(b)}/\varphi(b))$,
by inclusion-exclusion over primes dividing $b$. Here $\omega(b)$
counts distinct prime factors. The error tends to zero uniformly as
$b$ tends to infinity: in the ratio each prime-power factor is
$2/(p^{a-1}(p-1))$, and $b$ is odd. A large prime factor, a growing
power, or an increasing number of distinct factors each forces the
product to zero.

Above a fixed absolute order $b_0$, each shift therefore lands in a
random unit dilate of the progression with probability at least
$\epsilon/4$. If these shifts carry at least half the weight, averaging
finds a dilate containing at least $\epsilon/8$ of the total weight.
Keep the shifts it contains. Otherwise, keep all the shifts of order at
most $b_0$. There are at most $\sum_{b\le b_0}\varphi(b)$ of these,
independently of $m$, so the earlier arbitrary-shift theorem gives
simultaneous zeros on them for all sufficiently large $m$. In either
case the choice of sublist uses only the input list and its weights.

## Sign squares at every sufficiently large multiple of four

Fix $\delta>0$ and let $n=4m$. For every sufficiently large $n$
there is an arithmetic progression of at least
$c_\delta n/(\log n)^\delta$ positive displacements in $C_m$ with the
following property. Specify any $k$ of them in advance, where
$1\le k\le \sqrt n/(\log n)^{1/2+\delta}$. There is an order-$n$
sign square with rows and columns indexed by four copies of $C_m$.
All pairs in different copies are perpendicular. Within every copy
the same holds at each of the prescribed displacements on both axes.
The other off-diagonal inner products are multiples of sixteen of
magnitude $O_\delta(\sqrt{nk}(\log n)^{1/2+\delta})$.

Write $m=dh$ with $h$ odd and $d$ a power of two. When
$2+\log_2 d\ge C3^{\log^* h}$ the
[short-interval theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex) gives a full
matrix, and any progression of distinct positive shifts below $m/2$
of the required size works. Otherwise $h$ tends to infinity with $n$
and $d\ll_\eta(\log h)^\eta$ for every fixed $\eta>0$.
Take the progression $d(q_0+16j)$ supplied by the odd-length result
at $h$, with $q_0=16\lfloor h/32000\rfloor$. Its length is
$\gg h\gg_\delta n/(\log n)^\delta$. Using, for instance,
$\eta=\delta/2$ shows that the specified $k$ is at most
$c\sqrt{h/\log h}$ once $n$ is sufficiently large.

Choose the four odd sums at length $h$ by applying an order-four
Walsh matrix to a four-square representation of $h$. Take the quartet
supplied by the theorem. Double to length $m$ by replacing each pair
$A,B$ with $A(X^2)+XB(X^2), A(X^2)-XB(X^2)$ at each step. Both words
are still binary. Their summed autocorrelation is twice its previous
value at doubled shifts and zero at odd shifts. At length $m$ only
displacements $ds$ can survive, with correlation $dR_h(s)$. The
[Goethals–Seidel array](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group)
puts these same correlations in the four diagonal blocks of both
Gram matrices. Bounding $d\sqrt{hk\log h}$ by the displayed estimate
proves the claim.

For an arbitrarily located weighted list of the same size at order
$n$, one can again enforce a sublist of at least $\gamma$ of the total
weight. Keep every requested displacement not divisible by $d$,
where doubling already gives zero. Divide the others by $d$, combine
weights for equal shifts up to sign, and apply the odd-cycle sublist
result. This gives one square meeting all the selected perpendicularity
conditions on both axes.

The [integer slope check](../tests/test_progression_exact_correlations.py)
evaluates the physical columns at lengths 800001 and 800003. It checks
the location and absolute value of every mixed coefficient for a
nonconsecutive set of four lags and checks their signed superposition.
