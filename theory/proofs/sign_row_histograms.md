# Matching ordinary sign rows at a prescribed Hadamard width

At every sufficiently large width \(4\mid n\) we can sample one
ordinary sign row and match it to \(a=n/2-\Theta(n^{31/32})\)
perpendicular sign rows. All \(a\) orthogonality equations hold
simultaneously with probability \(1-O(n^{-1/8+o(1)})\).
Independently resampling the words up to nine times and retaining a
successful matching reduces the probability of any failed equation
to \(O(n^{-9/8+o(1)})\), below \(1/(n-1)\).
Each trial may choose a different matching. This probability concerns
the added row and the matched rows. The square-matrix stopping rule
also counts every other row pair and every column pair.
[One-row rate](#a-polynomial-rate-for-one-sign-extension) ·
[Full-square stopping rule](gram_pair_threshold.md)

Several new rows can also share one matching. For every fixed even
\(k\ge2\) and every fixed \(0<\lambda<1/k\), choose source orders
\(a+b=n\) with \(a/b\to\lambda\). With probability tending to one,
the matching gives \(a+k\) mutually perpendicular ordinary sign rows.
The \(k\) added rows agree on their first \(a\) coordinates. This
imposes the upper bound \(a/b\le1/k\).
[Two rows](#two-ordinary-sign-rows-with-one-choice-of-the-join) ·
[Arbitrary even \(k\)](#a-common-matching-for-any-fixed-even-number-of-new-rows)

## The matching test

Let $A$ and $H$ be any normalized real Hadamard matrices of orders
$a$ and $b$, both divisible by four. Suppose $b\to\infty$ and
$a/b\to\lambda$ for a fixed $0<\lambda<1/2$. Draw independent sign
vectors $x,y$ of the respective lengths, each uniformly subject to
having an odd number of minus signs. With probability tending to one,
one can select, order and sign $a$ distinct rows of $H$ to form $B$
with $By=-Ax$. Thus $(x,y)$ is an **ordinary sign row** perpendicular
to the $a$ mutually orthogonal sign rows of $[A\;B]$. This gives one
additional row at width $a+b$, with no assumption about a Hadamard
matrix of that order. [The two-source join](partial_row_join.md)

For a sampled word $z$ and a source matrix $H_m$ of order $m$, write
$N_m(r)=\#\{i: |(H_m z)_i|=r\}$. Its possible levels are positive
integers $r\equiv2\pmod4$. Indeed, all source rows have even weight
and $z$ has odd weight. The required matching exists exactly when
$N_a(r)\le N_b(r)$ at every level. Given this condition, take unused
rows from each level and choose their signs to match $-Ax$.

## Counts at individual levels

Let $p_m(r)=2^{-m}\binom m{(m+r)/2}$ and put
$q=4p_m(r)$, $\mu=mq$. The single-row probability at absolute level
$r$ is $q$. The two factors of two come from taking absolute values
and conditioning on odd weight. For each fixed positive integer $l$
and fixed $C$, uniformly for $r\le C\sqrt{m\log m}$,
\[
  \mathbb E\bigl(N_m(r)-\mu\bigr)^{2l}
  \ll_{l,C} \mu+\mu^l+
              \frac{(\log m)^2}{m}(\mu^2+\mu^{2l}).             \tag{1}
\]

To prove this, fix $t\le 2l$ distinct rows, and let $v_1,\ldots,v_m$
be their columns of length $t$. Identify each column pattern with its
negative. Except for $O_t(m^{t-1})$ ordered row tuples, each of the
$2^{t-1}$ projective patterns occurs at least $\eta_t m$ times for a
constant $\eta_t>0$. To see this, encode a column pattern
$s=(s_1,\ldots,s_t)$ by $(s_1s_2,\ldots,s_1s_t)$. The nonconstant
binary Fourier coefficients
of its counts are correlations obtained by summing an even product
of distinct rows over the columns. Two-row correlations vanish. For
every larger even subset, fix all rows except one of its members.
The squared correlations summed over the last row equal $m^2$ by
orthogonality of the full matrix, since the fixed product is a sign
word. Only $O_t(1)$ choices have absolute correlation larger than
$m/2^t$. Excluding those choices for each subset and applying binary
Fourier inversion proves the assertion.

For a tuple with all patterns this frequent, take a target
$w\in\{r,-r\}^t$. For now let the input signs $\varepsilon_j$ be
independent and unrestricted. Uniformly in the indicated range,
\[
 \Pr\!\left(\sum_j\varepsilon_jv_j=w\right)
 =2^{2t-1}(2\pi m)^{-t/2}e^{-\|w\|^2/(2m)}
     \left(1+O_{t,C}((\log m)^2/m)\right).                     \tag{2}
\]
The columns span over the integers the lattice $L$ of vectors whose
coordinates have the same parity. Indeed, all sign patterns up to sign
are present, so the span contains the all-ones word and each $2e_i$.
The sum lives in $\sum_jv_j+2L$,
and $2L$ has index $2^{2t-1}$. The target is in this coset since
each source row sum is divisible by four and $w_i\equiv2\pmod4$.

For the error term, use Fourier inversion on the $t$-dimensional torus
with exponential tilt $\theta=w/m$. The integrand is
\[
       e^{-(\theta+i\phi)\cdot w}
             \prod_j\cosh((\theta+i\phi)\cdot v_j).
\]
At $\|\phi\|\le K\sqrt{\log m/m}$ its logarithm equals
$-\|w\|^2/(2m)-m\|\phi\|^2/2+O_{t,C,K}((\log m)^2/m)$ by
$\sum_j v_jv_j^T=mI_t$ and $\log\cosh z=z^2/2+O(z^4)$.
The same integral occurs near each of the $2^{2t-1}$ points of the
torus annihilating $2L$, with identical phase by the coset condition.
If $E$ is this finite set, the absolute integrand elsewhere is at most
$e^{-\|w\|^2/(2m)}e^{-c_t m\operatorname{dist}(\phi,E)^2}$.
Indeed the modulus of the characteristic function of a single tilted
sign is at most $\exp(-c\,\operatorname{dist}(\phi\cdot v_j,
\pi\mathbb Z)^2)$ for these uniformly small tilts. Summing the squared
distances over all projective patterns bounds $\operatorname{dist}
(\phi,E)^2$ from below up to a fixed positive factor. This follows
from full real rank near each common zero and compactness away from
the zeros. Taking $K$ sufficiently large leaves relative error
$O(m^{-1})$ outside the neighborhoods. Gaussian integration gives (2).

For each exceptional tuple the same joint probability is at most
$O_{t,C}(m^{-t/2}e^{-\|w\|^2/(2m)})$. There are $t$ linearly
independent projective patterns each occurring $\gg_t m$ times:
discarding all types of frequency below $m/(2^{t+1}t)$ removes less
than $m/2$ from the quadratic form in every unit direction, while the
full form is $mI_t$. Under the same tilt, condition on all signs outside
these $t$ types. Their signed sums are then fixed uniquely by $w$.
After orienting each type, its sum has a binomial law with bias bounded
away from zero and one, so its maximum point mass is $O_t(m^{-1/2})$.
Independence bounds the product. Undoing the tilt costs at most
$e^{-\|w\|^2/(2m)}$ by $\cosh s\le e^{s^2/2}$.

At each target the first row condition already forces odd weight of
the original word. Double the masses and sum over the $2^t$ targets.
Formula (2), including its $t=1$ case, gives $q^t(1+O_{t,C}((\log
m)^2/m))$ for the frequent-pattern tuples. The exceptional tuples
contribute at most $O_{t,C}(q^t)$ each. Consequently the $t$th
falling factorial moment of $N_m(r)$ differs from that of a binomial
variable of parameters $m,q$ by $O_{t,C}(\mu^t(\log m)^2/m)$ for
$t\ge2$. The first moments agree exactly. Expand the centered power
in (1) in falling factorials. The error is bounded by a constant times
$(\log m)^2(\mu^2+\mu^{2l})/m$, collecting powers of $\mu$ between
2 and $2l$. In the expansion of the binomial centered moment into
centered single indicators only index patterns with every index used
at least twice survive, giving $O_l(\mu+\mu^l)$. This proves (1).

## The transition near a ratio of one half

Let $L=\log b$ and suppose
$\lambda=a/b=1/2+(\kappa+o(1))\log L/L$ for fixed $\kappa$. The
probability that the two independent words can be matched tends to
one for $\kappa<1/4$ and to zero for $\kappa>1/4$. This is a
threshold for constructing the single additional sign row.

Write $\mu_m(r)=4m p_m(r)$. Uniformly up to any fixed multiple of
$\sqrt{bL}$, (2) gives
$\mu_m(r)=(1+o(1))4\sqrt{2m/\pi}\exp(-r^2/(2m))$.
Let $R$ be the first allowed level with $\mu_b(R)<12$, so
$R^2/b=L+O(1)$. The expected number of $A$ rows at or above $R$ is
$O((b/R)\mu_a(R))=L^{2\kappa-1/2+o(1)}$. The factor $b/R$ follows
by summing the decreasing ratios of successive binomial masses.

Where $\mu_b\ge b^{1/4}$, the local estimate gives
$\mu_a/\mu_b\le\sqrt\lambda(1+o(1))<0.8$. Apply (1) with $l=4$ to
both counts at deviation $0.09\mu_b$ and sum over $O(\sqrt{bL})$
levels. The probability of any failure there is $o(1)$.
In the remaining range $12\le\mu_b\le b^{1/4}$, independence gives
\[
 \Pr(N_a>N_b)
 \le \Pr(N_a>0)\Pr(N_b<\mu_b/2)+\Pr(N_a>\mu_b/2)
 \ll \mu_a(\mu_b^{-4}+L^2/b)+(\mu_a/\mu_b)^4 .
\]
The last term uses the fourth falling factorial moment at a threshold
of at least six. Here $\mu_a\le b^{o(1)}$ and
$\mu_a/\mu_b\le b^{-1/4+o(1)}$ by the local estimates, so the last
two error terms sum to $o(1)$. The first term has size
$O(b^{-3/2}\exp((2-1/(2\lambda))r^2/b))$. Since
$r^2/b\ge L/2+O(1)$ in this range, summing backwards from $R$ costs
at most $O(b/R)$ times its endpoint value. The sum is consequently
$O(L^{2\kappa-1/2+o(1)})$. This proves matching for $\kappa<1/4$.

For $\kappa>1/4$ choose $0<\eta<2\kappa-1/2$. Consider the band
$L+\eta\log L\le r^2/b\le L+\eta\log L+1$. It contains order
$\sqrt{b/L}$ levels, and the expected number of $A$ rows in the
band is $L^{2\kappa-\eta-1/2+o(1)}\to\infty$. Its variance is at
most its mean plus $o(1)$ times the square of its mean. Indeed (2)
applies to two distinct rows at arbitrary target levels in the
band: its proof permits unequal magnitudes, and two orthogonal
rows have both projective patterns equally often. With probability
tending to one there is an $A$ row in the band. Choose the first
such row. Independently, $B$ hits its level with probability at most
$\sup\mu_b(r)=O(L^{-\eta/2})$ on the band. Thus matching fails
with probability tending to one.

## Matching all the levels

Choose $2\lambda<\beta<1$. With probability tending to one,
$\max_i |(Ax)_i|\le R=\sqrt{\beta b\log b}$ by the independent-sign
tail bound and the factor two for odd-weight conditioning. The failure
probability is at most $4a\exp(-R^2/(2a))=o(1)$. For $m=a,b$ let
$\mu_m=4m p_m(r)$. Uniformly for $r\le R$ on the allowed levels,
(2) in dimension one gives
\[
      \frac{\mu_a}{\mu_b}\le\sqrt{a/b}\,(1+o(1)),\qquad
      \mu_b\gg b^{(1-\beta)/2}.
\]
Fix $\delta>0$ so that $\mu_a\le(1-3\delta)\mu_b$ for all these
levels and all sufficiently large $b$. Take $l$ with $l(1-\beta)>1$.
Applying (1) to each count at the common deviation scale $\delta\mu_b$
shows that the probability either count deviates that far is
\[
           O_{\lambda,\beta,l}\bigl(\mu_b^{-l}+(\log b)^2/b\bigr).
\]
This bound also applies when $\mu_a$ tends to zero, since increasing
it to $\mu_b$ in the numerator of (1) only enlarges the bound. There
are $O(\sqrt{b\log b})$ levels. Summing the displayed estimate gives
$o(1)$. On the resulting event $N_a(r)\le N_b(r)$ simultaneously at
all levels, as required. A fourth-moment bound alone gives the same
conclusion for $\lambda<1/4$ by choosing $2\lambda<\beta<1/2$.

## A correlated suffix at every fixed ratio below one

Fix $0<\lambda<1$ and suppose $a/b\to\lambda$. Choose a fixed power
of two $t\ge4$ so large that
\[
       1-1/t>\lambda,\qquad \alpha=1+(t-1)(1-\lambda)>2\lambda.
\]
Suppose the larger source is $H=W_t\otimes D$, where $W_t$ is the
normalized Walsh matrix and $D$ is a normalized Hadamard matrix of
order $m=b/t$. The smaller source $A$ can be any normalized Hadamard
matrix of order $a$. For these sources one can sample an ordinary
sign row and match it to the join with probability tending to one.

Keep the uniform odd-weight word $x$. Independently draw the suffix
$y$ in $m$ fibers of $t$ signs. In each fiber, with probability
$\delta_b=1-a/b$, give all $t$ coordinates the same uniform sign.
Otherwise draw the $t$ signs independently. Make these choices
independently between fibers, then condition $y$ on odd weight.
The product of the signs in a fiber has mean $\delta_b$, so the
conditioning event has probability $(1-\delta_b^m)/2$.

For a Walsh row $w$ let $U_j$ be its inner product with fiber $j$.
The $m$ scores in this Walsh class are the coordinates of $DU$.
Before conditioning, the $U_j$ are independent identically
distributed symmetric variables. For every nonconstant $w$ their
variance is $t(1-\delta_b)$, giving score variance $a$. The
all-ones row instead gives score variance $\alpha_b b$, with
$\alpha_b=1+(t-1)\delta_b\to\alpha$. Thus $(t-1)m$ rows supply a
distribution with the same variance as $Ax$, while the remaining
$m$ rows supply a wider distribution.

Here is the local estimate for these two laws. Write $V=m\operatorname{Var}U_1$
for the score variance and let $\nu_w(r)$ be the expected absolute
level count in one Walsh class under the odd-weight conditioning.
For positive $r\equiv2\pmod4$ with $r=O(\sqrt{b\log b})$,
\[
 \nu_w(r)=\frac{8m}{\sqrt{2\pi V}}\exp\!\left(-\frac{r^2}{2V}\right)
          \bigl(1+O((\log b)^2/b)\bigr).
\]
The count satisfies (1) with $\mu=\nu_w(r)$ and $m=b/t$.
The constants here may depend on $t,\lambda$, the fixed moment order
and the constant in the range of $r$.

To verify these estimates, use the projective column patterns of
$D$ for any fixed $k$ distinct rows, as in the proof of (2).
The independent branch in each fiber gives $U_1$ positive mass at
every value $-t,-t+2,\ldots,t$, uniformly for large $b$.
In particular its lattice is $2\mathbb Z$ and includes zero. When
all projective patterns occur, their weighted sums have lattice $2L$
from (2). All targets in $\{r,-r\}^k$ belong to it. For a target
$z$ use tilt $z/V$. With $\xi=\operatorname{Var}U_1$ the logarithm
of the one-fiber moment generating function is
$\xi s^2/2+O_t(|s|^4)$ near zero, uniformly in $b$. This gives the
same relative $O((\log b)^2/b)$ error in the Gaussian integral.
The masses at $0$ and $2$ stay bounded below after tilting. Hence the
characteristic function away from $\pi\mathbb Z$ obeys the same
quadratic decay bound used in (2). For an exceptional row tuple,
condition on all but the $k$ independent abundant types. The maximum
atom of a sum over any one of those types is $O_t(m^{-1/2})$ after
tilting, by integrating that decay bound. Undoing the tilt contributes
$\exp(-\|z\|^2/(2V)+O((\log b)^2/b))$. These facts give the joint
estimates and factorial moment comparison used to prove (1).
At each signed target odd weight already holds, since every row of
$H$ has even weight. The conditioning multiplier $2/(1-\delta_b^m)$
differs from two exponentially little. Together with the two choices
of sign at a positive level this gives the displayed single-class mean.

Let $N(r)$ count the rows from all Walsh classes together and write
$\nu(r)=\mathbb E N(r)$. Minkowski's inequality for the centered
$2l$-norm, summing over the fixed $t$ classes, gives (1) for $N(r)$
with mean $\nu(r)$. This step allows arbitrary dependence between
the classes. Comparing the nonconstant-class means with the mean
$\mu_a(r)$ for $Ax$ gives, uniformly in the stated range,
\[
 \frac{\sum_{w\ {\rm nonconstant}}\nu_w(r)}{\mu_a(r)}
       = \frac{(1-1/t)b}{a}(1+o(1))>1+\eta
\]
for some fixed $\eta>0$. Choose $2\lambda<\beta<\alpha$ and set
$R=\sqrt{\beta b\log b}$. The wider Walsh class gives
$\nu(r)\ge b^\gamma$ for every allowed $r\le R$ and every sufficiently
large $b$, for any fixed $0<\gamma<(1-\beta/\alpha)/2$. Choose a
fixed $l$ with $l\gamma>1/2$. The bound (1) at a fixed small fraction
of $\nu(r)$ makes the failure probability at each level
$O(b^{-l\gamma}+(\log b)^2/b)$. A union bound covers all
$O(\sqrt{b\log b})$ levels through $R$. The sign tail bound on $Ax$
excludes larger levels with probability $1-o(1)$. On this event
$N_a(r)\le N(r)$ at every level, so the matching gives $By=-Ax$.
The retained rows and their signs are chosen after sampling $x,y$.

These tensor sources are available at every sufficiently large
width $n$ divisible by four. Fix $\lambda$ and put
$s=\lambda/(1+\lambda)$. Apply the prime-in-progression argument for
the two-source join in an interval ending at $sn-2$, of length
$n^{17/30+\epsilon}=o(n)$. Take the same dyadic modulus
$Q=2^{\lceil C\log n/\log\log n\rceil}$, increasing $C$ so that
every multiple of $Q/t$ of size comparable to $n/t$ is a Hadamard
order. The interval gives a prime $p\equiv n-1\pmod Q$. Then
$a=p+1$ is a Paley order, $b=n-a$ is divisible by $Q$, and $b/t$
is a Hadamard order. These choices give $a/n\to s$ and $a/b\to\lambda$.
[Prime estimate and dyadic existence argument](partial_row_join.md)

## A polynomial rate for one sign extension

For every sufficiently large $4\mid n$ we can choose the sources so
that $a/n=1/2-\Theta(n^{-1/32})$. The correlated sampler then supplies
one ordinary row perpendicular to the chosen $a$ rows with probability
$1-O(n^{-1/8+o(1)})$.

Choose a power of two $t\asymp n^{1/32}$ and use the preceding prime
estimate with modulus $t\,2^{\lceil C\log n/\log\log n\rceil}$.
Take an interval of length $n^{2/3}$ ending at $n(t-8)/(2t-8)-2$.
Its length divided by the totient of the modulus is
$n^{2/3-1/32-o(1)}$, which exceeds $n^{17/30+\epsilon}$ for some
fixed $\epsilon>0$. As above this supplies $a=p+1$ and $b=n-a$ with
$H_b=W_t\otimes D$. In particular $t(1-a/b)=8+O(tn^{-1/3})$.
The narrow and wide score variances are $a$ and $(9+o(1))b$.

We record the dependence on $t$ in the local estimate. Uniformly
for $k\le6$ distinct rows of $D$ and $r\le R=\sqrt{3b\log b}$, the
relative error on a frequent-pattern tuple is
$O(e_b)$, where $e_b=t^3(\log b)^2/b$. On the Gaussian arcs the
complex argument $s$ for one fiber satisfies
$|s|=O(\sqrt{\log b/b})$. Symmetry and $|U_j|\le t$ give
$\log\mathbb E e^{sU_j}=(\operatorname{Var}U_j)s^2/2+
O(t^4|s|^4)$ by Taylor expansion since $t|s|=o(1)$.
Summing over $b/t$ fibers gives the stated error.

For the rest of the Fourier integral, the independent-sign branch
of each fiber still has probability bounded below after the real tilt.
Within this branch the $t$ signs remain independent, with biases
bounded away from zero and one. Thus the tilted one-fiber
characteristic function at $\theta$ has absolute value at most
$\exp[-c\min(1,t\,\operatorname{dist}(\theta,\pi\mathbb Z)^2)]$.
For each frequent projective type there are $\gg_k b/t$ such
fibers. Near the common annihilator of their types the combined
bound is $\exp(-c_k b d^2)$ while $d\le c_k/\sqrt t$, where $d$ is
distance to that annihilator. Further away it is at most
$\exp(-c'_k b/t)$ by the same spanning and compactness argument as
in (2). Integration gives the Gaussian tails used above. For
exceptional tuples, each of $k$ independent abundant types has
maximum tilted atom $O_k(b^{-1/2})$ by integrating the one-dimensional
bound. Their fraction $O_k(t/b)$ is absorbed in $e_b$. Consequently
each class obeys (1) with $l=3$ and $e_b$ as the relative error term,
with constants independent of $t$. The parity conditioning still
changes the multiplier two by exponentially little.

Let $\nu_j$ be the class means and $\nu=\sum_j\nu_j$. The narrow
classes together have mean at least $(1+6/t)\mu_a$ for large $b$
since $e_b=o(1/t)$. The wide class gives
$\nu\ge b^{1/3-o(1)}/t$ throughout $r\le R$. In particular $\nu\ge t$.
Taking sixth roots in (1), summing by Minkowski, and using
$\sum_j\nu_j^q\le t^{1-q}\nu^q$ for $0<q\le1$, gives
\[
 \Pr\bigl(|N-\nu|>\nu/t\bigr)
       \ll t^6\bigl((t/\nu)^3+e_b\bigr).
\]
Indeed the four terms in the sum of the norms are bounded by the
sums of $\nu_j^{1/6}$, $\nu_j^{1/2}$,
$e_b^{1/6}\nu_j^{1/3}$ and $e_b^{1/6}\nu_j$. The count $N_a$ obeys
the same bound at deviation $\nu/t$ by (1) for its single class.
The two deviations fit within the surplus. Summing over
$O(\sqrt{b\log b})$ levels gives failure probability
$O(b^{-1/8+o(1)})$, and the probability of any $A$ score above $R$
is $O(b^{-1/2})$ by the independent-sign tail bound. This proves the
stated single-row extension rate.

## Two ordinary sign rows with one choice of the join

Fix $0<\lambda<1/2$. At every sufficiently large width $n$ divisible
by four, we can choose Hadamard orders $a+b=n$ with $a/b\to\lambda$
and sample **two mutually orthogonal sign rows**. With probability
tending to one, one choice of the retained rows, their order and their
signs makes both new rows perpendicular to all $a$ rows of $[A\;B]$.
Both new rows have the same prefix $x$ of length $a$.

Put $c=b/2$ and $k=(b-a)/4$. Use the source
$H=W_2\otimes D$ with $D=W_t\otimes E$ of order $c$.
Here $t\ge4$ is a fixed power of two to be chosen below. The
prime-in-progression construction above supplies these orders and a
Hadamard matrix $E$ by using the fixed Walsh factor $2t$ in place
of $t$. We take $A$ and $E$ normalized. In the negative Walsh
class of $W_2$, only the difference between the two coordinates of
each column pair contributes to the row score.

First suppose $\zeta\in\{0,1,-1\}^c$ has at most $k$ nonzero
entries. At every nonzero entry put the pair $(\zeta_j,-\zeta_j)$
in both suffixes $y,y'$. Fill another $k-|\operatorname{supp}\zeta|$
pairs by $(1,1)$ in both. On each remaining pair use $(1,1)$ in
$y$ and $(-1,-1)$ in $y'$. Then the score vector on the negative
Walsh class is $2D\zeta$ for both suffixes. They agree on $2k$
coordinates and disagree on $2(c-k)$, so $y\cdot y'=4k-b=-a$.
The rows $(x,y)$ and $(x,y')$ are therefore orthogonal for every
sign prefix $x$. It suffices to match the absolute scores of $Ax$ to
those of $2D\zeta$, choosing each retained row and its sign once.

Sample $x$ uniformly with odd weight, independently of $\zeta$.
In each $t$-coordinate fiber of $\zeta$, let the marginal law give
mass $3/4$ to zero and $1/8$ to each sign. With probability
$\delta_b=1-2a/b$ use one common draw for the whole fiber; otherwise
use independent draws. Different fibers are independent.
The expected support size is $c/4=b/8$, whereas
$k-b/8=(1-2a/b)b/8$ is bounded below by a positive multiple of
$b$. The support size is a sum of $c/t$ independent variables in
$[0,t]$, so it exceeds $k$ with exponentially small probability.
Condition on the support size being odd. The expectation of the
parity sign in a single fiber is
$h_b=\delta_b+(1-\delta_b)2^{-t}$, giving conditioning probability
$(1-h_b^{c/t})/2$. This tends to $1/2$ and leaves the support bound
valid with probability tending to one.

For a Walsh row $w$ of $W_t$ the independent fiber variables before
this conditioning are $U_j=2\sum_i w_i\zeta_{ij}$. The score vector
in that class is $EU$. The nonconstant classes have score variance
$4c(1-\delta_b)/4=a$. The all-ones class has score variance
$\alpha_b b$, where
\[
        \alpha_b=\tfrac12[1+(t-1)\delta_b].
\]
Choose $t$ so that $1-1/t>2\lambda$ and
$\alpha=\tfrac12[1+(t-1)(1-2\lambda)]>2\lambda$.
There are then $(1-1/t)c>a$ rows in the nonconstant classes for
all sufficiently large $b$.

The local probability and moment estimates in the correlated-suffix
proof apply here. In the independent branch the ternary signs give
each $U_j$ positive mass at $0$ and $\pm2$. Its law is symmetric
with lattice $2\mathbb Z$ and bounded support. Thus its tilted
characteristic function has the required quadratic decay away from
$\pi\mathbb Z$, and the same Taylor expansion and projective column
count use the rows of $E$. For any row of $D$, its score in
$2D\zeta$ is $2|\operatorname{supp}\zeta|\pmod4$.
A signed target $r\equiv2\pmod4$ therefore forces the conditioning
event; its multiplier differs from two exponentially little.
In particular each class of $c/t$ rows with score variance $V$ has
expected absolute level count
\[
 \frac{8c/t}{\sqrt{2\pi V}}\,e^{-r^2/(2V)}
          \bigl(1+O((\log b)^2/b)\bigr)
\]
and satisfies the centered moment bound (1). All constants here may
depend on the chosen fixed ratio and moment order.

The nonconstant classes together give mean
$(1+o(1))(1-1/t)c\,\mu_a(r)/a$, providing a fixed surplus over the
required mean. Choose $2\lambda<\beta<\alpha$. Through
$r\le\sqrt{\beta b\log b}$ the all-ones class gives total mean at
least $b^\gamma$ for any fixed $0<\gamma<(1-\beta/\alpha)/2$ and
large $b$. Minkowski's inequality and (1) with $l\gamma>1/2$ now
give simultaneous domination at every such level, exactly as for
one suffix. The ordinary sign tail bound excludes higher levels of
$Ax$ with probability tending to one. Selecting the matching in the
negative Walsh class proves the assertion.

The equal-prefix requirement explains the endpoint of this range.
For any two successful rows $(x,y),(x,y')$, the vector
$z=(y+y')/2$ has $(b-a)/2$ nonzero sign entries, since
$y\cdot y'=-a$. On the retained rows $Bz=-Ax$. Orthogonality of the
two full sources gives
\[
                a^2=\|Ax\|^2\le\|Hz\|^2=b(b-a)/2 .
\]
Equivalently $a/b\le1/2$. The construction attains every fixed
ratio strictly below this necessary bound.

## A common matching for any fixed even number of new rows

Fix an even \(k\ge4\) and \(0<\lambda<1/k\). At every sufficiently
large \(n\) divisible by four we can choose \(a+b=n\), \(a/b\to\lambda\),
and sample \(k\) ordinary sign rows with a common first part \(x\).
With probability tending to one, a single choice of \(B\) gives
\(a+k\) mutually perpendicular sign rows. Conversely, \(a/b\le 1/k\)
is necessary for \(k\) such rows with a common first part.

For necessity, write the new rows as \((x,y_i)\). Their pairwise
perpendicularity gives \(y_i\cdot y_j=-a\) for \(i\ne j\), and
\(B\sum_i y_i=-k Ax\). The operator norm of \(B\) is \(\sqrt b\).
Consequently \(k^2a^2\le b(kb-k(k-1)a)\), or
\((a+b)(ka-b)\le0\).

For the construction take the larger matrix \(W_4\otimes H_c\),
where \(c=b/4\) and \(H_c=W_t\otimes D\) has a fixed Walsh factor
chosen below. The same prime progression supplies these sources for
all sufficiently large widths. Give all \(k\) suffixes the same
four-entry sum \(U_j\in\{0,\pm2,\pm4\}\) in each of the \(c\) groups
of four coordinates. The constant row of \(W_4\) then gives the
same \(c\) scores \(H_c U\) for every suffix. A matching of \(Ax\)
to those scores works for all \(k\) rows.

### Making the suffixes perpendicular after the join

Write \(n=4m\) and let \(S\) count the nonzero \(U_j\). At these
locations give all marks the same four signs of sum \(U_j\). At the
other locations every four-entry word will have sum zero. We need
the Hamming distance between every two suffixes to be \(2m\), which
gives inner product \(-a\).

It suffices to have \((1-1/k)m+O_k(1)\) zero locations. Take one
location for each balanced sign column of length \(k\), using all
\(L=\binom{k}{k/2}\) columns. Replace each sign by that sign times
\((+,+,-,-)\). Each pair of marks differs in a fraction \(k/[2(k-1)]\)
of the columns. Thus a bundle of \(L\) locations contributes the same
half Hamming distance \(P=Lk/(k-1)\) to every pair. This integer is
even since it equals twice the number of separating columns.

Two smaller bundles remove any restriction on \(m\bmod P\). Use
three balanced four-entry words \((+,+,-,-),(+,-,+,-),(+,-,-,+)\);
every two differ in two places. In one bundle index the locations
by the marks and give each mark the first word at its own location
and the second word elsewhere. The common half-distance is two.
In another bundle index the locations by unordered pairs of marks.
At each pair give its two members the first and second words and
give every other mark the third. Two marks differ at their own
pair and the \(2(k-2)\) pairs that contain just one of them.
The common half-distance is \(2k-3\). Since this is odd, bounded
nonnegative combinations of the two smaller bundles represent every
residue modulo \(P\). For all sufficiently large \(m\) the large
bundle fills the rest exactly. The number of locations used is
\((L/P)m+O_k(1)\), as claimed. At any unused zero location give
all marks the same balanced word.

### Sampling common scores with enough zero locations

Let \(\lambda_b=a/b\) and \(r_*=[1-(k-1)\lambda]/k\). The required
number of zero locations is available with linear slack if \(S/c\)
stays below \(r_*\) with a fixed margin, since \(m/c=1+\lambda_b\).
We have
\[
       r_*-\lambda^2=(1+\lambda)(1-k\lambda)/k>0 .
\]
Choose a small fixed \(\epsilon>0\) and a large fixed dyadic \(t\).
Choose \(g\) Walsh labels with \(g/t>4\lambda\) close to \(4\lambda\),
and one more, distinct label. This is possible since \(4\lambda<1\).
Generate independent groups of \(t\) values of \(U\) as follows.

- With probability \(\epsilon\), use independent values, each zero
  with probability \(1/2\) and each of \(2,-2\) with probability
  \(1/4\). Their variance is two.
- For each of the \(g\) labels \(w\), with probability
  \(p_w=(4\lambda_b-2\epsilon)/(16t)\) use the vector \(4w\)
  times a single uniform sign. For the extra label use probability
  \((12\lambda_b-2\epsilon)/(16t)\) in the same rule.
- With the remaining probability use the zero vector.

The probabilities in the second rule are unconditional. The mean of
\(S/c\) is \(\epsilon/2+\sum_w p_w\). By taking \(g/t\) sufficiently
close to \(4\lambda\), \(t\) large and \(\epsilon\) small, its limit
is as close as desired to \(\lambda^2\). All probabilities can be
chosen nonnegative with their sum in the first two rules below one,
and the mean activity below \(r_*\) by a fixed margin. Concentration
for independent bounded groups gives the required bound on \(S\) with
probability tending to one.

Draw \(x\) uniformly with odd weight, independently. Condition the
suffix draw on \(\sum_j U_j\equiv2\bmod4\). This event has probability
\((1-(1-\epsilon)^{c/t})/2\), since only the independent rule
randomizes the parity of the sum divided by two. Concentration of
\(S\) survives the conditioning. In any Walsh class \(w\) the score
variance before conditioning is \(c(2\epsilon+16t p_w)\), with
\(p_w=0\) at unassigned labels. This is \(a\) in each of the \(g\)
classes and \(3a\) in the extra class. The calculation uses Walsh
orthogonality inside each group and independence between groups.

For each class the per-group Walsh sum is a symmetric bounded random
integer with positive masses at zero and at two. The local estimates
and centered moment bound of the correlated-suffix proof apply to the
subsequent transform by \(D\). Every score is congruent to \(\sum_j
U_j\pmod4\), giving the same asymptotic conditioning factor of two.
The classes of variance \(a\) contain \(gc/t>a\) rows with a fixed
fraction to spare. Their expected counts exceed those for \(Ax\) by
this factor, up to relative \(o(1)\). Choose \(2<\beta<3\). The
extra class has an expected count at least \(b^\gamma\) at every
allowed level below \(\sqrt{\beta a\log b}\) for any fixed
\(0<\gamma<(1-\beta/3)/2\). The tail bound for \(Ax\) rules out
larger levels with probability tending to one. The moment bound
and union argument for one suffix now give simultaneous domination
at all levels with probability tending to one. This argument uses
no independence between Walsh classes. Constructing the suffix signs
at zero locations preserves every matched score and makes all \(k\)
new rows perpendicular.

For an odd number of marks one can discard a row from the next even
construction. By increasing \(k\) sufficiently slowly with the width,
one can match a number of new rows tending to infinity: for each even
\(k\) take, for instance, \(\lambda=1/(2k)\) and switch to that
construction only after its error probability is at most \(1/k\) at
every subsequent admissible width. The proportion of rows in the
resulting prefix tends to zero if the switching thresholds also ensure
\(k=o(n)\) and \(a/b=\lambda+o(1)\). The common first part rules out
a full square via this construction when \(a>1\).

## What a full set of marks would require

Allow the \(k\) proposed rows to have different first parts. Write their
transposes as the columns of \([X^{\mathsf T}\ Y^{\mathsf T}]^{\mathsf T}\),
so \(X\) is \(a\)-by-\(k\) and \(Y\) is \(b\)-by-\(k\). For a common
choice of the retained and signed rows \(B\), the two conditions are
\[
        AX=-BY,\qquad X^{\mathsf T}X+Y^{\mathsf T}Y=nI_k .
\]
The first is equivalent to domination of the row-pattern counts of
\(AX\) by those of \(HY\), treating a vector and its negative as one
pattern. Each choice of a retained row uses one sign for all its
coordinates. Separate matches in the \(k\) scalar histograms need
not agree on that sign or on the row assignment.

In fact, independent copies of the one-row suffix sampler almost surely
lose the joint match already at three marks for every fixed ratio in
its range. Condition on the three heads, independently of their
suffixes. At any specified row of \(H\), each suffix score has maximum
point probability \(O(b^{-1/2})\), uniformly in the score. For the
fixed Walsh factor this follows by integrating the one-dimensional
characteristic-function bound at tilt zero and dividing by the
odd-weight probability. Independence of the three suffixes makes the
chance of matching the first row of \(AX\) at that particular row,
up to a common sign, at most \(2\,O(b^{-1/2})^3\). Summing over the
\(b\) available rows gives \(O(b^{-1/2})\). This is why the
multirow construction couples the suffixes before it chooses \(B\).

Let \(D_0\) consist of the \(b-a\) omitted rows of \(H\). Every common
solution satisfies
\[
   (D_0Y)^{\mathsf T}(D_0Y)=n\bigl(bI_k-X^{\mathsf T}X\bigr).
\]
Indeed \(Y^{\mathsf T}H^{\mathsf T}HY=bY^{\mathsf T}Y\), and the
retained rows contribute \(X^{\mathsf T}A^{\mathsf T}AX=aX^{\mathsf T}X\).
Thus \(bI_k-X^{\mathsf T}X\) must be positive semidefinite of rank at
most \(b-a\). At \(k=b\) this forces \(XX^{\mathsf T}=bI_a\):
at least \(a\) eigenvalues of \(X^{\mathsf T}X\) must equal \(b\),
and \(X\) has at most \(a\) nonzero singular values. The resulting
problem is to match the joint patterns with these heads and with
\(Y^{\mathsf T}Y=nI_b-X^{\mathsf T}X\). A uniform probability bound
for this joint event would reach the full-square target.
