# A perpendicular row at bounded distance from a sign word

At every sufficiently large multiple of four \(n\), take the Hadamard
orders \(a+b=n\) with \(d=b-a\asymp n^{21/40}\) from the
[near-half split](partial_row_join.md). Given any real Hadamard matrices
\(A,H\) of those orders, there are \(a\) distinct rows of \(H\), ordered
and signed to give \(B\), and words \(x\in\mathbb Q^a\),
\(z\in\{-1,1\}^a,\ y\in\{-1,1\}^b\) with
\[
                 Ax+By=0,\qquad \|x\|^2=a,\qquad \|x-z\|^2\le C_0.       \tag{1}
\]
The constant is absolute. Thus the additional row \((x,y)\) has squared
norm \(n\) and is perpendicular to every sign row of \([A\ B]\).
Earlier, matching both complete score lists to Gaussian quantiles cost
\(O(1+\log\log n)\) in the last bound. Here we use the \(d\) available
extra rows to match the counts in short intervals of scores.
[Earlier bound and exact square-sum exchange](close_signed_head.md)

We get no bound on \(C_0\) small enough for an exact sign conclusion.
For example, in the normalization below \(Az+By\) has entries divisible
by four, so \(\|x-z\|^2<16/a\) would force \(x=z\). The estimate (1)
does not reach this threshold.

## Two score lists with the same expected profile

Normalize \(A,H\), and sample \(z,y\) independently and uniformly
among odd-weight sign words. Donor equivalences can be undone at the
end by transporting the words and the signed choice of rows. Let
\(P_u(s)\) denote the probability that an individual raw score from
the order-\(u\) donor equals \(s\). It equals twice the Rademacher
binomial mass at \(s\equiv2\bmod4\), and vanishes elsewhere. Put
\(\eta=d/(8b)\). Independently retain each row of \(H\), given its
score \(s\), with probability
\[
                       \pi(s)=\frac{(1+\eta)aP_a(s)}{bP_b(s)} .
\]
Only scores in the support of \(P_b\) are sampled. The ratio
\(P_a(s)/P_b(s)\) is largest at \(s=\pm2\): for \(s\ge2\) the ratio
of successive masses \(P_u(s+4)/P_u(s)\) is
\((u-s)(u-s-2)/((u+s+2)(u+s+4))\) on the positive support and
increases with \(u\). At 2 Stirling's formula gives
\(aP_a(2)/(bP_b(2))=\sqrt{a/b}(1+O(1/b))\). Since \(d\to\infty\)
and \(d=o(b)\), the displayed probabilities are at most one.
They tend uniformly to one on every fixed standardized compact
interval. We call the surviving \(H\)-scores the donor list and the
\(Az\) scores the target list. For every set of scores, the expected
donor count is exactly \(1+\eta\) times the expected target count.

Work in coordinates \(t=s/\sqrt b\). Let \(\rho\) be the density of
\(N(0,a/b)\), \(q(t)=\int_t^\infty\rho\), and put
\[
 \Delta=b^{-1/100},\quad
 \tau=\Delta\left\lfloor\sqrt{(\log b)/100}/\Delta\right\rfloor,\quad
 R=\sqrt{2\log b}.
\]
Partition \([-\tau,\tau]\) into bins of length \(\Delta\); use one
additional bin for each of the two tails. Endpoints may be assigned to
either adjoining bin, consistently. For a bin \(I\) write
\(p_I=\int_I\rho\) and \(p_I^*=\sum_{s/\sqrt b\in I}P_a(s)\).
The two masses are comparable uniformly. The least \(p_I\) is at
least \(b^{-0.015-o(1)}\): on the central bins the density is at least
\(b^{-0.005-o(1)}\); each tail is larger than an endpoint bin.

Here are the count estimates we use. Write \(N(J)\) for the count in
either list, with mean \(c_U a p_J^*\), where \(c_U=1\) for the target
and \(c_U=1+\eta\) for the donor. On a central bin put
\(\rho_I=\sup_I\rho\). On \(I\) the maximum and minimum densities have
ratio \(1+o(1)\), since \(\tau\Delta=o(1)\). For any subinterval
\(J\subset I\),
\[
 \begin{split}
 |p_J^*-\textstyle\int_J\rho|
     &\ll \rho_I/\sqrt b+(\log b)^2 p_I/b,\\
 \operatorname{Var}N(J)&\ll b p_I+b(\log b)^2p_I^2.                      \tag{2}
 \end{split}
\]
For \(0\le t\le R\),
\[
 \begin{split}
 |p_{(t,\infty)}^*-q(t)|
  &\ll q(t)\left((1+t)/\sqrt b+(1+t)^4/b\right)+b^{-24},\\
 \operatorname{Var}N((t,\infty))
  &\ll bq(t)+b(1+t)^4q(t)^2+b^{-12}.                                    \tag{3}
 \end{split}
\]
Changing inclusion of a threshold costs one lattice atom in the first
estimate and satisfies the same bounds. Reflection gives the lower tail.

For completeness, the one- and two-row estimates underlying (2) and
(3) are uniform over the Hadamard source. For raw scores \(s,s'\) in
any fixed multiple of \(\sqrt{b\log b}\), the joint probability for
two distinct rows of a donor of order \(u=a,b\) is
\[
 P_u(s)P_u(s')\{1+O((1+|s/\sqrt b|^4+|s'/\sqrt b|^4)/b)\}.
\]
The local mass \(P_a(s)\) equals
\((4/\sqrt b)\rho(s/\sqrt b)\{1+O((1+|s/\sqrt b|^4)/b)\}\).
For the retained donor, the relative joint error stays the same:
both the joint probability and the product of marginals acquire the
factor \(\pi(s)\pi(s')\). Hence all expectation and covariance sums
use the common profile \(P_a\) up to the fixed marginal factor.
On a central bin the Gaussian Riemann-sum error on any subinterval is
\(O(\rho_I/\sqrt b)\) by monotonicity on either side of zero.
Summing the local joint errors and adding the individual variances
gives (2). For a tail, summing the fourth-power weights against the
Gaussian grid gives \(O((1+t)^4 q(t))\); this follows by integrating
the Gaussian tail moments. The Riemann-sum endpoint error is
\(O((1+t)q(t)/\sqrt b)\). Scores beyond \(10\sqrt{b\log b}\) have
total probability \(O(b^{-50})\) by the signed-sum tail bound and
the factor two for odd weight. These estimates give (3) and the
claimed comparison of \(p_I^*\) with \(p_I\).
[Joint binomial law and Gaussian estimates](scalar_hadamard_scores.md)

With probability tending to one every count \(N(I)\) differs from its
own mean by at most \(\eta a p_I^*/4\). Indeed the failure probability
per bin from (2) or (3) is
\[
       O\left((\eta^2 b p_I)^{-1}
                   +(\log b)^2/(\eta^2 b)\right)
           \le b^{-0.035+o(1)} ,
\]
and there are \(b^{0.01+o(1)}\) bins. Call this common event
\(\mathcal G\). It gives a surplus of at least
\(\eta a p_I^*/2\) donor scores over target scores in every bin.

## Matching the bins at bounded cost

Set \(r=\lceil C\sqrt b\rceil\), with \(C\) a large fixed constant to
be chosen below. First append \(r\) temporary targets. Take a fixed
narrow band centered at \(\sqrt2\) and move its ends to the nearest
bin boundaries. On \(\mathcal G\) it contains \(K\gg b\) target
scores, where the implicit constant can depend on the fixed band.
Choose the temporary targets from this band in sorted order, taking
the ranks \(\lfloor(j-1/2)K/r\rfloor+1,\ 1\le j\le r\). In a
subinterval containing \(l\) original scores the number appended is
\(rl/K+O(1)\), as follows by counting ranks in an interval of
integers. The same statement holds for a prefix that includes just
part of a block of tied scores if a fixed tie order is used.
In any bin the temporary targets therefore use a fraction
\(O(r/K)+O(1/N(I))=o(\eta)\) of the original count. Write \(k_I\) for
the augmented target count. On \(\mathcal G\), each donor bin still
contains at least \(k_I\) scores. Select exactly \(k_I\) by the same
midpoint rank rule within that bin, and match to the augmented targets
in order. The donor bin has \(1+o(1)\) times \(k_I\) entries,
uniformly on \(\mathcal G\).

We prove that this matching has raw summed square error \(O(b)\) with
positive probability bounded away from zero, jointly with the counts
needed below. Write \(F_{0,I}\) for the Gaussian distribution
function conditional on \(I\). For a probability measure on \(I\)
with distribution function \(F\),
\[
         W_2^2(F,F_{0,I})\ \le\
               4p_I\int_I (F(t)-F_{0,I}(t))^2/\rho(t)\,dt .               \tag{4}
\]
One proof interpolates the distribution functions with weight
\(s(v)=1-(1-v)^2\) on \(F\), for \(0\le v\le1\). The interpolated
density is at least \((1-s(v))\rho/p_I\). Differentiating its
quantiles in \(v\), changing variables back to \(t\), and using
\(s'(v)^2/(1-s(v))=4\) gives (4) by Cauchy–Schwarz in \(v\).
This calculation first applies to smooth densities. The clipped
finite measures below can be approximated by smooth densities
supported inside the same interval and a common compact set. Their
distribution functions converge almost everywhere; on that compact
set \(1/\rho\) is bounded, and outside it their distribution
functions agree. This proves the needed version including atoms at
endpoints. [Jourdain, Proposition 1.4](https://doi.org/10.1214/ECP.v17-2115)

Clip the scores at \(\pm R\) for the estimate, preserving their order
and their bin. For either original list, clipping costs
\(O(1/b)\) in expected *mean* squared standardized distance:
integrate the Rademacher bound \(2e^{-t^2/2}\) (with a further factor
two for odd weight) against \(2(t-R)\) above \(R\). The donor
subsample costs at most the full \(H\)-sum when summed over rows.
The appended scores lie inside the clipping interval.

On a bin \(I\) let \(N=N(I)\) be the original count for the relevant
list, and \(J=I\cap(-\infty,t]\). For \(|t|<R\), the conditional
distribution function after selection or augmentation differs from
\(N(J)/N\) by \(O(1/N)\), using the rank count above for both \(J\)
and \(I\). In the right tail we equivalently use the complementary
count \(N((t,\infty))\); in the left tail use the lower count. Put
\(\theta=\int_J\rho/p_I\), or the complementary probability when
using that count. Multiplying (4) by \(k_I/a\) on \(\mathcal G\)
gives, on \(|t|<R\), the bound
\[
 \frac{C_1}{b^2}\int_I
      \frac{(N(J)-\theta N(I))^2+1}{\rho(t)}\,dt ,                       \tag{5}
\]
with the integral restricted to this range. Indeed \(N\asymp b p_I\)
and \(k_I\asymp b p_I\). Thus \(p_Ik_I/(aN^2)\ll b^{-2}\);
we can take unconditional expectations of the nonnegative numerator
to bound the expectation on \(\mathcal G\).

On a central bin (2) bounds that expected squared numerator by
\[
     O\bigl(b p_I+b(\log b)^2p_I^2+b\rho_I^2\bigr).
\]
For the mean, subtract the identical continuous terms of
\(\mathbb E N(J)\) and \(\theta\mathbb E N(I)\) before applying (2);
the first line of (2), squared and multiplied by \(O(b^2)\), gives
the last term and an absorbed \(O((\log b)^4p_I^2)\).
For the variance use \(\theta\le1\) and the second line of (2).
Because \(p_I\asymp\rho_I\Delta\), summing the three integrals
in (5) costs respectively
\[
             O\bigl(\tau\Delta/b\bigr),\qquad
             O\bigl((\log b)^2\Delta^2/b\bigr),\qquad O(1/b).
\]
The \(+1\) in (5), even over all bins through \(R\), contributes
\(O(1/b)\). Indeed \(\int_{-R}^Rdt/\rho(t)\ll e^{R^2 b/(2a)}=O(b)\),
using \(d\log b=o(b)\).

On the right tail take \(\theta=q(t)/q(\tau)\) for \(\tau<t<R\).
By (3), the expected squared numerator of (5) is
\[
        O\bigl(bq(t)+b(1+t)^8q(t)^2+b^{-10}\bigr).
\]
Here the variance term from the entire bin is multiplied by
\(\theta^2\), and the mean discrepancies by \(\theta\) before
squaring. The identity \(\theta q(\tau)=q(t)\) gives the stated
bound also for those terms. The first integral from (5) now costs
\[
          O\left(b^{-1}\int_\tau^R\frac{dt}{1+t}\right)=O(1/b),
\]
since \(R/\tau\) is bounded. The second costs \(O(1/b)\) by Gaussian
decay. Beyond \(R\), the clipped upper-tail count vanishes, so its
weighted contribution to (4) is at most
\(C\int_R^\infty q(t)^2/\rho(t)\,dt=O(1/b)\), using
\(k_I/a\asymp q(\tau)\). The left tail has the same estimates.

By the triangle inequality through the common conditional Gaussian,
the expected sum on \(\mathcal G\) of \(k_I/a\) times the squared
standardized matching distance is \(O(1/b)\). Sorted matching is
optimal for squared distance in each bin, before and after clipping.
Restoring the clipped tails by the preceding cost bound and changing
back to raw scores gives
\[
     \mathbb E\left[{\bf1}_{\mathcal G}
        \sum_{\text{matched pairs }(v,w)}(v-w)^2\right]\ll b.               \tag{6}
\]
Here \(v\) is a selected donor score and \(w\) an augmented target.
For any fixed positive band width and any fixed \(C\), the constant
in (6) is absolute for all sufficiently large \(b\): augmentation
changes the conditional count error by at most an absolute constant,
and its fraction \(r/K\) tends to zero. Thus we may fix \(K_1\) so
that the error sum is at most \(K_1 b\) except on an event of
probability less than \(1/8\) within \(\mathcal G\).

## Restoring the exact norm

Fix a small constant \(\delta>0\). At each positive raw level
\(s\equiv2\bmod4\) in
\([(\sqrt2-\delta)\sqrt b,(\sqrt2+\delta)\sqrt b]\), both original
unthinned lists have at least \(c\sqrt b\) occurrences except with
probability \(O(1/\sqrt b)\) per level. This follows from their means
\(\gg\sqrt b\) and variances \(O(\sqrt b)\), using the one- and
two-row formulas above. The constants can be chosen independent of
\(\delta\) in a fixed neighborhood of \(\sqrt2\). For the donor list,
independent retention with \(\pi(s)\ge1/2\) on this band preserves
at least a fixed fraction except with exponentially small probability
in \(\sqrt b\) per level. A union bound over \(O(1+\delta\sqrt b)\)
levels costs \(O(\delta)+o(1)\). Choose \(\delta\) small enough that
this cost is below \(1/8\). Every selected donor bin uses midpoint
ranks with successive gaps at most two on \(\mathcal G\), so it still
contains at least \(c'\sqrt b\) copies of each of these levels. A
level belongs to only one bin. The target \(Az\) has at least as
many up to an absolute constant.

Use a band of half-width at most \(\delta/10\) for the temporary
targets, allowing for the rounding to bin boundaries. Their raw
squared sum divided by \(rb\) is \(2+O(\delta/10)\); equivalently
the square root of this ratio lies between
\(\sqrt2-\delta/10\) and \(\sqrt2+\delta/10\). The original target
has squared sum exactly \(a^2\). Let \(M\) be the squared sum of
all \(a+r\) selected donor scores. On the event in (6),
Cauchy–Schwarz bounds the difference between \(M\) and the augmented
target squared sum by \(K_2 b^{3/2}\). Indeed the augmented target
has norm \(O(b)\) and the vector of differences has norm
\(O(\sqrt b)\). Choose the fixed \(C\) in \(r=\lceil C\sqrt b\rceil\)
large enough that
\[
            \left|\sqrt{(M-a^2)/(rb)}-\sqrt2\right|<\delta/3 .
\]
The order of choices is valid because the constants \(K_1,K_2\)
are absolute once \(b\) is sufficiently large. The level event,
\(\mathcal G\), and (6) with its stated error bound have positive
joint probability.

Apply the [base-four square-sum exchange](close_signed_head.md#removing-exactly-the-required-square-mass)
to the selected donor list: its target triangular sum
\((M-a^2-4r)/32\) is integral since every square is four modulo
32 and \(4a-a^2\) is divisible by 32. To recall the required
range of levels, put \(T_k=k(k+1)/2\), let
\(T_{k_0}\le(M-a^2-4r)/(32r)<T_{k_0+1}\), and use the alternatives
\((k_0,k_0)\) and \((k_0-u,k_0+u)\) for \(u=1,2,4,\ldots\).
Three groups at each offset realize the base-four digits; the
largest offset needed is \(O(b^{1/4})\). They bridge every remaining
increment up to \(2\sqrt b\). The other \(r-O(\log b)\) removals
are chosen in a consecutive window of radius \(O(1+r/\sqrt b)\)
around \(k_0\), with at least \(c'\sqrt b\) copies at each level.
The low and high subsets bracket the target, as
\((r-O(\log b))k_0\gg(\log b)\sqrt b\), and changing one
successive level costs less than \(2\sqrt b\). All levels used
lie strictly inside the band of half-width \(\delta\), since
\((4k_0+2)/\sqrt b\) is within \(\delta/3+o(1)\) of \(\sqrt2\).
Thus the exchange removes precisely \(r\) donor scores with total
square \(M-a^2\).

Keep the matched partners of the surviving donors. They differ as
a multiset from the original target by at most \(r\) additions and
\(r\) deletions. All changes lie in the band of half-width \(\delta\):
the temporary targets were inside it, and every deleted donor was
matched within its own short bin at distance at most \(\Delta\)
in standardized units from its partner. The exchange levels in
fact lie within half-width \(\delta/2\) for large \(b\).
Consequently the two sorted target multisets agree outside the band,
and their cumulative counts differ by at most \(r\) anywhere. Each
successive raw target level in the band is spaced by four and has
at least \(c\sqrt b\) original copies. A displacement in sorted rank
by at most \(r\) crosses at most \(2+r/(c\sqrt b)=O(1)\) levels.
Rematching the surviving partners to the original target therefore
costs \(O(b)\) more in summed squares, by the triangle inequality
for the two successive matchings.

Order the surviving donor rows according to their partners in \(Az\)
and negate them to form \(B\). We have \(\|By+Az\|^2=O(b)\) and
\(\|By\|^2=a^2\). Taking \(x=-A^{\mathsf T}By/a\) gives (1) since
\(AA^{\mathsf T}=aI\) and \(b/a\to1\).
