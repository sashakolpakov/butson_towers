# The remaining correlations after prescribing exact zeros

Keep the hypotheses and the set of prescribed displacements in
[the exact progression theorem](progression_exact_correlations.md). The
same four symmetric binary words can be chosen so that
$$
   \max_{s\ne0}|R(s)|\le C\sqrt{m\log m},\qquad
   \sum_{s\ne0} R(s)^2\le C m^2 .
$$
Both bounds hold simultaneously with the prescribed integer zeros, the
four exact row sums, and divisibility by 16 at all nonzero displacements.
The first bound in particular has no factor depending on the number
$k\le c\sqrt{m/\log m}$ of conditions imposed.

Use the two switch lists and the third interval of margin switches from
the exact progression proof. Keep *all* the initially chosen margin
switches as free bits. Their supports and observed neighbourhoods have
already been separated. A positive fraction of $m$ switches of each of
the four unit types are still available with probability tending to one.
The other switches contribute further independent bounded increments.
Thus the Fourier and covariance estimates there continue to hold.
The free set $U$, consisting of the second list and those margin
switches, is now deterministic. Freeze its complement $V$, including
the first switch list, at independent fair bits.

Let $T$ denote the scaled integer statistics in the four margins and $k$
tested lags. At matching residues $T$ is integer valued; at other
residues subtracting any fixed value on the same exposure gives the same
integer increments. Each $T_a$ is affine in $U$. For each untested lag
let $F_s=R(s)/16$. Each $F_s$ is a polynomial of degree at most two
in $U$. Its quadratic terms join two free bits only if an edge of
cyclic difference $s$ joins their physical supports. Each free bit
affects at most sixteen positions, each with at most two neighbours at
this displacement, so the interaction graph has bounded degree.
All linear and quadratic coefficients are bounded absolutely. These
facts hold separately at every frozen exterior.

## Distinct lags have few character products in common

Throughout this argument take one representative of each pair of opposite
nonzero lags, since \(R(s)=R(-s)\). Reflecting the representatives doubles
the sum of squares and preserves the maximum. Under the original fair
law on *all* bits, expand each statistic in binary characters. For two
distinct representatives, one of which belongs to
the selected progression, the sum of the absolute products of their
nonconstant Fourier coefficients is $O(1)$. The same holds between
any nonzero lag and any one of the four margins.

To see this, double the variable indices in the symmetric group ring.
Write $[d]$ for the common index of $d,-d$ modulo $m$, with index zero
giving a constant. Away from the origin each physical row entry is a
constant sign times one of the characters for $\eta_x,\eta_x+X_x$.
The four margin sums use these same two kinds of characters. At a site
$x$ their respective lists of indices have the form
$$
 \{[x-2],[x+2]\}
 \ \mathbin{\triangle}\ \{[2x\pm 2L],[2x\pm(2L+2)]\}
 \ \mathbin{\triangle}\ E_x ,
$$
where $E_x$ is empty or $\{[2x-2],[2x+2]\}$ and
$\triangle$ denotes addition of lists modulo two. This follows from
the formula for $\eta$ in the [margin proof](symmetric_cyclic_correlations.md#symmetric-words-with-prescribed-sums-and-every-correlation-divisible-by-sixteen).
In a lag $s$ take the symmetric difference of the two lists at $x,x+s$.
The labels in a list before folding are of the form $x+d$ or $2x+d$.
First cancel repeated offsets within the same slope, using residues
modulo $m$. Apart from $O(1)$ exceptional $x$ at each fixed lag, all
remaining folded labels are distinct and nonzero. Indeed, equality
up to sign of two labels not canceled already gives a linear
congruence on $x$ with nonzero integer coefficient of magnitude at
most four. The bounded list of choices for $E_x,E_{x+s}$ makes the
count uniform. Include the two positions involving the origin among
these exceptions.

The slope-one offsets of a lag in $\mathbb F_2[z]/(z^m-1)$ give
$z^{-2}(1+z^4)(1+z^s)$. For a margin they give $z^{-2}(1+z^4)$.
Both are nonzero for $s\ne0$ and large odd $m$. A tested lag also has
some slope-two offsets remaining: the fixed labels $2L,2L+2$ cannot
be canceled by their translates or any of the other offsets, since
$.128m<L<.132m$ and $.00049m<s<.00051m$ for large $m$. The margin
has slope-two offsets as well.

Match the surviving labels in a monomial at $x$ with those at $y$,
including a sign for each identification. There are only boundedly
many patterns and decisions for the optional offsets. If the resulting
linear equations on $x,y$ have rank two over the rationals, a
nonzero minor has bounded determinant. It gives $O(1)$ solutions
modulo $m$, also for composite $m$. A matching with rank one must
preserve both absolute slopes. Indeed one side has both slopes one
and two, and the ratio of the matched slopes and their relative sign
must be the same in every equation. The other side can use only slopes
one and two. A matched pair of slope-one labels then fixes
$x=\pm y+d\pmod m$. Consequently the two formal slope-one polynomials
must agree up to translation and reversal. On canceling $1+z^4$ this
requires the pair $\{0,s\}$ to equal a translate of $\{0,\pm t\}$ for
another lag, or a singleton for a margin. Cancellation here is valid:
a polynomial killed by $1+z^4$ has all its coefficients equal since
$\gcd(4,m)=1$, whereas the difference after removing this factor has
at most four nonzero coefficients. Thus rank one requires $t=\pm s$
and cannot occur between a lag and a margin.

Exceptional sites also yield only $O(1)$ matches of nonconstant
monomials. Fix one surviving index of such a monomial. On the other
side one of the bounded list of affine labels must take that value up
to sign; every slope is one or two, invertible modulo $m$. Character
coefficients of the individual summands are bounded, so counting
these matched summands proves the asserted Fourier bound. For the
four fixed margins themselves we will only need their covariance
block to be invertible.

## Choosing an exterior and biasing the free bits

For a statistic $F$ let $b_j(F)$ denote the coefficient of $2U_j-1$ in
its conditional Walsh expansion over $U$. The coefficients are bounded
for both the tested and untested statistics. Conditional on $V$ put
$$
              C(F,T_a)=\sum_{j\in U} b_j(F)b_j(T_a).
$$
Averaging over $V$ pairs just the common full Walsh monomials whose
index set meets $U$ in exactly one index. Thus $|\mathbb EC(F,T_a)|=O(1)$
for the distinct lag or lag-margin pairs above. Changing any frozen
bit changes at most a bounded number of the $b_j(F)$, by a bounded
amount. Its physical support is bounded, and a changed edge depends
on at most two free bits; the single-site margin terms satisfy the
same bound. Consequently each such $C$ has bounded differences,
variance $O(m)$, and magnitude $O(\sqrt{m\log m})$ simultaneously
over all the pairs, with probability tending to one.

Write $P$ for the conditional fair product law before biasing. With
positive probability we can take an exterior meeting the rank,
frequency and residue requirements of the exact progression proof
and the preceding uniform bound, together with
$$
 \sum_{s\ \rm untested}\sum_a C(F_s,T_a)^2=O(km^2),\qquad
 \sum_{s\ \rm untested}(\mathbb E_PF_s)^2=O(m^2),\qquad
 \|\mu\|_2^2=O(km).
$$
Here $\mu$ is the difference between the tested target and its fair
conditional mean. The expected values of the three left-hand sides
satisfy the displayed bounds. The first follows from the variance
and mean estimates for $C$. For the others use conditional Jensen,
the $O(m)$ variance of each original statistic, its $O(1)$ mean
before subtracting target, and the $O(\sqrt m)$ requested sums.
Markov's inequality with sufficiently large constants makes each
failure probability less than $1/40$, leaving some of the residue
event of probability $1/8$. The maximum fair conditional mean error
over all coordinates and untested lags is $O(\sqrt{m\log m})$ on
the same exposure by the previous bounded-differences argument.

Let $z_j=2(b_j(T_a))_a$ be the integer increment of bit $j$ and let
$G=\sum_j z_j z_j^{\mathsf T}$. Its four-margin block and each
diagonal lag entry are bounded below by $c_1m$ in their respective
quadratic forms, by the separate unit switches and the frequency bound.
All other entries are $O(\sqrt{m\log m})$. If $G_0$ is the block
diagonal part just described, then $\|G_0^{-1}\|_\infty=O(m^{-1})$
for the maximum absolute row sum norm, and
$\|G-G_0\|_\infty=O(k\sqrt{m\log m})$. Choose $c$ in the limit on
$k$ small enough. A Neumann series gives $\|G^{-1}\|_\infty=O(m^{-1})$;
by symmetry its Euclidean operator norm is also $O(m^{-1})$.

Put $v=G^{-1}\mu$ and bias bit $j$ by $\delta_j=z_j^{\mathsf T}v$.
The resulting product law $P_*$ has exactly the target as its mean.
We now have
$$
 \|v\|_\infty=O(\sqrt{\log m/m}),\qquad
 \|v\|_2^2=O(k/m),\qquad \sum_j\delta_j^2=\mu^{\mathsf T}v=O(k).
$$
Also $|\delta_j|=O(k\sqrt{\log m/m})\le1/4$ after reducing $c$.
For an untested $F_s$, the change in the mean of its linear part
is $4\sum_a C(F_s,T_a)v_a$. This is $O(k\log m)$ at each lag and
its squared sum over the untested lags is $O(k^2m)$ by Cauchy–Schwarz
and the chosen squared-sum bound on $C$. The quadratic part changes by
at most $C\sum_j\delta_j^2=O(k)$ at each lag, using its bounded
interaction degree and $2|\delta_i\delta_j|\le\delta_i^2+\delta_j^2$.
It follows that the biased means obey both desired global bounds.

## Fluctuations conditional on hitting every exact target

At a fixed untested lag partition the edges of its interaction graph
into a bounded number of matchings by greedy edge coloring. Use one
further class for the linear terms. Write $W$ for the sum in any one
class. It is a sum of disjoint, bounded, one- or two-bit terms.
Write $A$ for the exact target event and $D=k+4$. For sufficiently
small fixed $t_0>0$ we have
$$
 \mathbb E_{P_*}\!\left[e^{t(W-\mathbb E_{P_*}W)}\mid A\right]
        \le C\exp(Cm t^2+C D|t|) \qquad (|t|\le t_0).            \tag{1}
$$

In fact, reweight $P_*$ by $e^{tW}$ to give a law $P_t$. Its independent
blocks consist of the individual matching edges and leftover singletons.
The ordinary centered exponential moment is at most $\exp(Cm t^2)$
by Hoeffding's bound. It remains to bound $P_t(A)/P_*(A)$. Let
$\Sigma$ and $\Sigma_t$ be the covariances of the tested statistics
under the two laws. In each block the probability ratios lie between
$e^{-C|t|}$ and $e^{C|t|}$. Using variance as the minimum expected
squared distance to a constant, and adding the block covariances,
gives $e^{-C|t|}\Sigma\le\Sigma_t\le e^{C|t|}\Sigma$.

Here are the Fourier details for this comparison; the mean under $P_t$
need not hit the target. Let $Z=(2\pi)^{-D/2}(\det\Sigma)^{-1/2}$ and
define $Z_t$ likewise. The integer Fourier proof for $P_*$ gives
$P_*(A)\ge c_2 Z$. For $P_t$ the absolute Fourier integral is at most
$C Z_t$ uniformly for $|t|\le t_0$. In each two-bit block all four
states have probability at least a fixed positive constant. Expanding
the squared modulus in cosines and comparing states that differ in
one bit bounds the block modulus by
$\exp(-c_3\sum_{j\text{ in block}}\|z_j\cdot\omega\|_{2\pi}^2)$.
This gives the same exterior decay as in the exact progression proof.
Every centered state in a two-bit block has squared
$\Sigma_t^{-1}$-norm $O(k/m)$, by covariance comparison and the
triangle inequality applied to its two increments. The integration
box still bounds all centered phases by a sufficiently small constant.
On that box the real part of the Taylor expansion (3) in the
[symmetric quartet proof](symmetric_cyclic_correlations.md#prescribing-exact-shifts-while-keeping-all-the-congruences)
bounds the absolute integrand by
$\exp(-Q_t/2+C b^2 Q_t)$, where $Q_t=\omega^{\mathsf T}\Sigma_t\omega$
and $b$ is the largest centered state phase in absolute value. The
same Gaussian shell bound applies because there are $O(m)$ states
and $D(k/m)\log m$ is sufficiently small. It gives the claimed
absolute integral bound, independently of the phase due to the mean.
Finally $Z_t/Z\le e^{C D|t|}$ by the covariance comparison. This
proves (1).

Using either sign of $t$ in (1) gives
$$
 \Pr_{P_*}(|W-\mathbb E_{P_*}W|>C_4D+x\mid A)
     \le C_5\exp[-c_6\min(x^2/m,x)]\quad(x\ge0).
$$
There are only a bounded number of classes at each lag. A union
bound at $x$ a sufficiently large multiple of $\sqrt{m\log m}$
gives the required uniform bound with conditional probability tending
to one. Integrating the tail gives conditional second moment $O(m+D^2)=
O(m)$ about the biased mean for each class. The squared biased means
already sum to $O(m^2)$, so Markov's inequality gives the asserted
global sum of squares on the same exact quartet. Neither estimate
forces the remaining integer correlations to vanish.

At lengths 2013 and 2027 the [Walsh overlap check](../tests/test_progression_global_correlations.py)
counts the individual physical-row summand pairs before any sign
cancellation. Lag 16 has exactly 32 matched nonconstant summand pairs
with each of the ten distinct lags tested at those lengths. Opposite
lags have the same entire character multiset, as the proof requires.

## How many quartets satisfy the simultaneous bounds?

Fix the admissible endpoint $L$ and keep the uniform law on the
original $r=(m-1)/2$ bits. The probability of attaining the prescribed
sums, the tested exact zeros and both bounds in this note is at least
$\exp(-Ck\log m)$. Indeed, the good exteriors have probability bounded
away from zero. Conditional on any such exterior, the probability
under $P_*$ is at least a constant times $P_*(A)$, which is at least
$\exp(-C_1k\log m)$. Under the fair law $P$ on the remaining bits,
$$
 \mathbb E_P\left[(dP_*/dP)^2\right]
        =\prod_j(1+4\delta_j^2)\le\exp(C_2k).
$$
Cauchy–Schwarz transfers the lower probability to $P$, after changing
the absolute constant in the exponent. The axis and sign of every
physical column can be read from its four entries, so its axis bit
recovers $X$. Multiplication by $z+z^{-1}$ is injective on the
symmetric augmentation subspace, hence $X$ determines $V$. There
are therefore at least $2^r\exp(-Ck\log m)$ distinct **labelled**
quartets meeting all these requirements.

For this uniform law conditioned on those requirements, the chance of
a fully complementary quartet is still at most $\exp(-c_3m)$.
The [linear collection of parity tests](symmetric_cyclic_correlations.md#prescribing-the-next-bit-on-a-positive-fraction-of-the-shifts)
bounds the unconditioned probability of full complementarity by
$\exp(-c_4m)$, and $k\log m=o(m)$. The same calculation counts
quartets that meet the selected equations while leaving individual
correlations open elsewhere.
