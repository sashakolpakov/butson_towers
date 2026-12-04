# Orthogonal rows from two nearby Hadamard orders

Every sufficiently large multiple of four \(n\) is the sum of two real
Hadamard orders \(a<b\) with \(b-a=O(n^{21/40})\). Joining an order-\(a\)
Hadamard matrix \(A\) to a matrix \(B\) of any \(a\) rows of an order-\(b\)
Hadamard matrix gives
\(a=n/2-O(n^{21/40})\) mutually orthogonal sign rows of length \(n\).
Their Gram matrix is \(aI+bI=nI\). For any fixed \(\epsilon>0\) and
\(A>0\), all but \(O_{\epsilon,A}(X/(\log X)^A)\) multiples of four in
\([X,2X]\) admit the sharper split \(b-a=O_\epsilon(n^{1/15+\epsilon})\).
Both bounds concern partial row frames. Completing a prescribed frame
to a square sign matrix requires the additional conditions below.
Graham and Shparlinski obtained the earlier error exponent
\(113/132+o(1)\) by adapting de Launey and Gordon's construction.
[Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

Fix a large \(X\). The packet construction supplies a power of two
\(Q=Q(X)\ge8\) such that every positive multiple of \(Q\) through \(2X\)
is a real Hadamard order and \(Q=(\log X)^{o(1)}\). Indeed the same
exponent can be chosen for all odd parts through \(2X\), and Walsh
doubling supplies all larger exponents. For \(4\mid n\) in \([X,2X]\),
a prime \(p<n/2-1\) in the class \(n-1\bmod Q\) gives a Paley order
\(a=p+1\), since \(p\equiv3\bmod4\). Its complement \(b=n-a\) belongs
to the grid. It remains to locate such a prime near \(n/2\).
[Uniform dyadic order bound](friable_packet_orders.md#the-uniform-bound)

**Every prescribed order.** Put \(x=3n/4\), \(h=x^{21/40}\), and
\(y=n/2-h-2\), so \(x/2\le y<x\) for large \(n\). Alweiss and Luo's
Theorem 2.3 supplies a weight \(Y\) bounded above by the prime
indicator. With \(z_0=x\exp(-3(\log x)^{1/3})\), its sum on
\((y-z_0,y]\) is \(\gg z_0/\log x\). Their progression estimate,
with interval-length parameter \(z=h\), applies to moduli through
\(h x^{-21/40+\eta}=x^\eta\) for an absolute \(\eta>0\). This includes
\(Q\). The absolute errors are summed over moduli, so the term at our
single modulus, uniformly in reduced classes \(c\), satisfies
\[
 \sum_{\substack{y-h<j\le y\\j\equiv c\pmod Q}}Y(j)
 =\frac{h}{z_0\varphi(Q)}\sum_{y-z_0<j\le y}Y(j)
   +O\!\left(\frac{h}{(\log x)^3}\right)
 \gg \frac{h}{\varphi(Q)\log x}.
\]
The last inequality uses \(Q=(\log x)^{o(1)}\). The class \(n-1\bmod Q\)
is odd, hence reduced. The positive lower bound counts at least that
many primes because \(Y\) is a minorant. With any one of them we have
\(h+1\le n/2-a<2h+1\), giving the claimed split.
[Alweiss and Luo, Theorem 2.3, p. 8](https://arxiv.org/pdf/1707.05437#page=8)

**Almost every prescribed order.** It suffices to take
\(0<\epsilon<1/3\). Fix \(H=\lceil X^{1/15+\epsilon}\rceil\) for the
whole interval \([X,2X]\) and put \(x=2X\). Koukoulopoulos's Theorem
1.3 with parameter \(\epsilon/2\) applies since
\(Q^2\le H/x^{1/15+\epsilon/2}\). Given any \(A>0\), it bounds the
number of exceptional integer pairs \((q,j)\), \(1\le q\le Q\) and
\(1\le j\le x\), by \(O_{\epsilon,A}(Qx/(\log x)^{A+2})\). For every
other pair and every reduced class \(c\bmod q\),
\[
 \sum_{\substack{j<p\le j+H\\p\equiv c\pmod q}}\log p
 \gg_\epsilon H/\varphi(q).
\]
For each admissible \(n\) take \(q=Q\), \(j=n/2-2H-2\), and
\(c=n-1\bmod Q\). These are distinct positive starting integers as \(n\)
varies. Thus at most \(O_{\epsilon,A}(X/(\log X)^A)\) orders encounter
an exceptional pair. For all the others the sum gives a prime, and
\(H+1\le n/2-a<2H+1\). The excluded widths are those for which the prime theorem may fail
to supply this split. Completion of the resulting frame remains open.
[Koukoulopoulos, Theorem 1.3, p. 3](https://arxiv.org/pdf/1405.6592#page=3)

A coarser grid suffices for some of the other constructions below.
The symmetric Golay bound makes every multiple of
\(2^{\lceil C\log n/\log\log n\rceil}\) through \(n\) a Hadamard order
for large enough \(C\). With this modulus and any fixed small
\(\epsilon>0\), a length \(n^{17/30+\epsilon}\) near \(n/2\) has
von Mangoldt weight asymptotic to its length divided by the totient
in the required class. Higher prime powers contribute
\(O(\sqrt n\log^2 n)\) even before the class restriction. This gives
the previous every-order split \(b-a=O_\epsilon(n^{17/30+\epsilon})\).
[Symmetric Golay construction](symmetric_hadamard_orders.md) ·
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1)

## What is required to complete the join

The closer split also puts a lower bound on the changes needed for one
more row. Put \(d=b-a\), use \([A_i,-B_i]\) for the native rows,
and let \([x,y]\) be perpendicular to all of them. Orient this word
so that its head \(x\) differs from a chosen native row \(A_i\) in
\(f\) positions. Then \(y\) differs from \(B_i\) on a set \(M\) of
size \(m=d/2+f\), by the equation at \(i\).
For each retained label \(r\ne i\), the restricted sum of \(B_iB_r\)
on \(M\) equals the sum of \(A_iA_r\) over the head flips. Parseval
on the smaller matrix gives \(af-f^2\) as the sum of the squares of
these off-pivot scores. On the larger matrix the sum over **all** labels
is \(bm\), and the pivot contributes \(m^2\). Thus the \(d\) omitted
labels contribute exactly
\[
                  bm-m^2-af+f^2=nd/4.
\]
Each omitted score has magnitude at most \(m\), giving
\(f\ge(\sqrt n-d)/2\). This applies to every signed native reference.
On the sharper almost-all split, take \(0<\epsilon<1/2-1/15\).
There \(d=o(\sqrt n)\), so even the first additional row would need
at least \((1-o(1))\sqrt n/2\) changes to its smaller part. The
estimate allows larger changes and arbitrary choices of suffix.

Return to the join \([A,B]\), and let \(D\) be the remaining \(d\) rows of the larger
source. Writing the lower block row of a proposed completion as \([X\;Z]\),
with \(Z\) square of order \(b\), the column Gram equations give
\[
 Z^T Z=aI+D^TD,\qquad X=-ZB^TA/a .
\]
Indeed the first identity uses \(B^TB+D^TD=bI\). It implies that \(Z\)
is invertible, and the second follows from \(X^TZ=-A^TB\) and \(BD^T=0\).
Conversely, these formulas imply \(X^TX=bI\) and \(X^TZ=-A^TB\).
Thus a sign matrix \(Z\) satisfying the first equation completes the
join precisely when \(ZB^TA\) has all entries in \(\{-a,a\}\).

There is a finite test when we also prescribe \(X=C^T\), where \(C\)
contains \(a\) rows of a second order-\(b\) Hadamard matrix and \(E\)
contains its remaining \(d\) rows. Every real orthogonal completion then has
\[
 Z=(-C^T A^T B+E^T W D)/b,\qquad WW^T=nI_d .
\]
In fact the two cross-block equations fix \(CZ=-A^TB\) and
\(ZB^T=-C^TA^T\). Expressing \(Z\) in the orthogonal bases \([C;E]\)
and \([B;D]\) leaves precisely the term \(W=EZD^T/b\) undetermined.
Substitution in the first Gram equation above gives \(W^TW=nI_d\),
equivalently \(WW^T=nI_d\). The prescribed blocks admit a full Hadamard
completion if and only if one such \(W\) gives a sign matrix \(Z\).

Choose \(d\) independent columns \(I\) of \(E\) and \(d\) independent
columns \(J\) of \(D\). Each choice of \(d^2\) signs for \(Z[I,J]\)
determines \(W\) by inverting \(E[:,I]^T\) on the left and \(D[:,J]\)
on the right. Thus there are at most \(2^{d^2}\) rational candidates to
check. This costs 65,536 choices when \(b=a+4\). The near-half bound
alone supplies neither this constant difference nor compatible sources.

For an exact check at \(a=4,b=8\), take \(A\) and both larger matrices
from the Sylvester array \(H[i,j]=(-1)^{i\cdot j}\) on binary labels
in numerical order starting at zero. Give the rows of \([B;D]\)
the signed one-based indices \((5,-8,6,-1,3,-7,4,-2)\) and those of
\([C;E]\) the indices \((-2,3,-5,4,-7,6,-1,-8)\). One solution is
\[
 W=\begin{pmatrix}-1&-3&-1&1\\-1&-1&3&-1\\1&-1&-1&-3\\3&-1&1&1\end{pmatrix}.
\]
Direct integer multiplication gives sign entries throughout \(Z\) and
row Gram \(12I\) for the resulting matrix. Enumeration gives eight
completions for these fixed blocks and zero when both larger arrays
retain their original row order and signs. Order 12 is classical.
A construction
that makes the sign condition hold at every sufficiently large admissible
order remains open.

## Three sign blocks at every sufficiently large order

Fix $\epsilon>0$. For each sufficiently large $n=4m$ with $m$ odd,
choose two Hadamard orders $a<b$ that sum to $n$, with
\[
 8\mid a,\quad b\equiv4\pmod8,\qquad
 b-a=O_\epsilon(n^{17/30+\epsilon}).
\]
To obtain these, use the same dyadic modulus and prime-in-progression
estimate as above, taking the prime in $(n/2,n/2+h]$ in the class
$n-1\bmod Q$. This time the larger summand $b$ is the Paley order
and the smaller summand $a=n-b$ is divisible by $Q$. The dyadic
sufficient theorem applies to $a$ just below $n/2$ as well, since
its odd part is bounded by $n$.

For any normalized Hadamard array $A$ of order $a$, take $B$ and $C$
from arbitrary row subsets of normalized arrays of order $b$, and
let $D$ and $E$ be their respective complementary rows. There exists
a rational matrix
\[
                 H=\begin{pmatrix}A&B\\C^T&Z\end{pmatrix},
       \qquad HH^T=H^TH=nI,
\]
in which every entry has odd numerator and odd denominator in lowest
terms. The three prescribed blocks consist entirely of signs. Their
combined size is $n^2-b^2=3n^2/4-O_\epsilon(n^{1+17/30+\epsilon})$.
Only the corner $Z$ requires an integrality proof.

Here is the missing parity argument. Write $d=b-a=4t$. Both $t$ and
$m=n/4$ are odd. Fix an odd prime and take a power $h$ of it with
$h\ge t$ (one may use $h=1$ if $t=1$). The
[quaternion construction](odd_denominator_frames.md) in dimension
$4t$, using a quaternion of norm $m$ in place of one of norm $t$,
gives a $d$-by-$d$ matrix $W$ with odd entries modulo two,
$WW^T=nI_d$, and $hW$ integral. All congruences below take place
over the rationals with odd denominator.

Reduce each entry of $W$ modulo four to a sign. Two rows have even
Hamming distance because their dot product is zero and $4\mid d$.
The row sums therefore agree modulo four, as do the column sums.
Negating a column if necessary makes every row sum divisible by four.
Negating a row if necessary then makes every column sum divisible by
four while keeping the row sums divisible by four. Put $v=W\mathbf1/4$.
Since $v^Tv=nd/16=mt$ is odd, $\mathbf1^Tv$ is odd. Thus the sum
of all entries of $W$ equals four modulo eight. The entries of $W-J$
are even, and its row and column sums vanish modulo four. Expanding
arbitrary sign vectors as $e=\mathbf1-2x$, $f=\mathbf1-2y$ gives
\[
                         e^T(W-J)f\equiv4\pmod 8.
\]

For columns $c$ of $C$ and $v'$ of $B$, write $s_c,s_{v'}$ for their
sums. Every row and column of $(J-A)/2$ has weight zero or $a/2$,
a multiple of four. Expanding the two sign vectors modulo four
therefore gives
$c^TA^Tv'\equiv s_c s_{v'}\pmod8$.
Let $e,f$ be the corresponding columns of $E,D$. Full columns of the
normalized arrays have sums zero or $b$, so $s_c\equiv-s_e\pmod4$
and $s_{v'}\equiv-s_f\pmod4$. These sums are even, hence their
products agree modulo eight. Consequently all entries of
$E^TWD-C^TA^TB$ are four modulo eight. The corner formula above
divides that matrix by $b\equiv4\pmod8$. Every entry of $Z$ is odd
modulo two and its denominator divides $hb/4$. This proves the claim.
[Integer replays at orders 20, 28 and 36](../tests/test_odd_denominator_frames.py)

The fraction of prescribed sign entries also tends to $3/4$ from
below as a uniform lower bound over **all** multiples of four. Write
$n=2^s(4m)$ with $m$ odd. If the symmetric dyadic construction
already covers $n$, use its ordinary sign matrix. Otherwise
$s=O(\log m/\log\log m)$ for unbounded $m$, by its sufficient theorem;
bounded $m$ gives only finitely many uncovered cases. Tensor the
matrix just constructed at $4m$ with the Sylvester matrix of order
$2^s$. Order tensor indices by the original blocks first. This
preserves the three sign blocks and their combined fraction.
Absorbing the factor $2^s=n^{o(1)}$ by using a smaller initial
$\epsilon$ also preserves the stated error exponent.

## An absolute-value test before solving for the corner

Set $K=C^TA^TB/b$. For any real choice of $W$ in the corner formula,
\[
 \|Z+K\|_F^2=nd,\qquad \|K\|_F^2=a^2,\qquad
 \langle Z+K,K\rangle_F=0 .
\]
These identities use only the row Grams and $CE^T=BD^T=0$.
If $Z$ consists of signs, then
\[
                \sum_{ij}|K_{ij}|\ \ge\ -\langle Z,K\rangle_F=a^2 .
\]
This necessary condition depends only on the three sign blocks.
An independent [local integrality test](local_join_criterion.md)
characterizes when the corner equations have a solution over the
local integers at each odd prime dividing $b$ and prime to $a$.

The absolute-value test explains why independent sign choices in the
two joins are unlikely to complete. Fix the three starting arrays.
Independently negate each row and column of $A$ with probability one
half, keeping $B,C$ fixed. As $a,b$ grow with $a/b\to1$, the
probability that any sign corner exists is $O(1/a)$.

To see this, write $F=b^{-2}\sum_{ij}|K_{ij}|$ for the switched array.
For each entry, $bK_{ij}$ has the distribution of $y^TAx$, with
$x,y$ independent vectors of $a$ random signs. Conditional on $x$,
the coefficients of the random sum $y^TAx/a$ have squared sum one.
The largest tends to zero in probability, since
$\Pr(\max_j|(Ax)_j|>a^{3/4})\le2a\exp(-\sqrt a/2)$.
The product of their cosines in the conditional characteristic
function therefore tends to $\exp(-s^2/2)$ at each fixed argument $s$.
The second moment is one, which gives uniform integrability of the
absolute value. It follows that
$\mathbb E F=(a/b)(\sqrt{2/\pi}+o(1))$.

With either sign vector held fixed, $F$ as a function of the other
vector is convex and Lipschitz in Euclidean norm with constant
$L=\sqrt a/b$. Indeed changing that vector by $z$ changes $K$ by a
matrix of Frobenius norm $\sqrt a\,\|z\|_2$, by the three row Grams.
The sum of absolute values changes by at most $b$ times that norm.
For any convex $L$-Lipschitz function $f$ on a sign cube,
$\operatorname{Var} f\le2L^2$. The variance inequality on the cube
bounds the variance by one fourth of the sum of the expected squared
single-coordinate differences. By symmetry this is half the sum of
squared positive differences in expectation. A subgradient $g$ at
the current vertex bounds each positive difference by $2|g_i|$, and
$\|g\|_2\le L$. Applying this first conditionally, then to the
conditional mean (also convex and $L$-Lipschitz), gives
$\operatorname{Var}F\le4a/b^2$. Chebyshev's inequality now gives the
assertion, because a sign completion requires $F\ge(a/b)^2$.

The bound still holds if each vector of switches is required to have
even weight, an event of probability one fourth. In that subfamily
$(J-A)/2$ has even row and column sums and total divisible by four.
Indeed switching an even number of rows preserves all column-weight
parities, and flipping a line of even weight changes the total weight
by a multiple of four. These conditions suffice in the parity
expansion above. Thus the rational completion continues to exist
even in the family in which random switches rarely give an ordinary
completion.

In fact these random choices rarely add even a fixed positive
fraction of sign entries in the corner. For any $\delta>0$, every
sign entry of $Z$ at a position where $||K_{ij}|-1|>\delta$ accounts
for at least $\delta^2$ of the squared distance $\|Z+K\|_F^2=nd$.
Thus their fraction is at most $nd/(b^2\delta^2)$, uniformly in $W$.
At every position $K_{ij}$ converges in law to a standard normal
variable by the characteristic-function argument and $a/b\to1$.
The expected fraction of the other positions tends to
$\Pr(||G|-1|\le\delta)$ for $G$ standard normal. This tends to zero
with $\delta$. Taking the limits in that order shows that the
expected maximum sign fraction over all choices of $W$ tends to
zero. Conditioning on even weights multiplies a nonnegative
expectation by at most four and gives the same conclusion.

There is also a sufficient condition for passing this real test.
Suppose $a>4$, split $C=[S\mid T]$ with $S$ square, and let $e$ be
the number of entries where $S$ differs from $A^T$. If
$2e\le ad/\sqrt3$, some even number of row sign changes in $B$
gives $\sum|K_{ij}|\ge a^2$. Indeed, for any such change, denote
the resulting block by $B'$. The inner product of $B'$ with
$S^TA^TB'/b$ equals $\operatorname{tr}(AS)=a^2-2e$. The sum of
absolute values in these first $a$ rows is at least this large.
For a column $v$ of $T$, an entry of $v^TA^TB'$ is a sum of random
signs with coefficient vector of norm $a$. Under uniform even
switches its second moment is $a^2$ and its fourth moment is at
most $3a^4$, since fewer than $a$ coordinates are independent.
Hölder's inequality gives absolute first moment at least $a/\sqrt3$.
After division by $b$, the $d$ remaining rows contribute at least
$ad/\sqrt3$ in expectation. Even switches of $B$ keep the full
column sums zero modulo four, as needed for the odd rational
completion. This gives a concrete agreement threshold for choosing
the two source arrays together. It only ensures passage of the
absolute-value test.

## Testing one sign row in the smaller dimension

For each column $c$ of the prescribed block $C$, the lower row starts
with $c^T$. Write $z$ for the transpose of its missing part. Define
the affine congruence in $d=b-a$ integer coordinates
\[
 \Gamma(c)=\{u\in\mathbb Z^d:
       D^T u\equiv B^TAc+b\mathbf1\pmod {2b}\}.
\]
It may be empty. The possible sign completions of this row correspond
bijectively to the vectors in $\Gamma(c)$ of squared norm $nd$.
For such a vector the missing signs are
\[
             z=(D^Tu-B^TAc)/b .
\]
Indeed the congruence makes $z$ odd integral. Orthogonality of the
two source row sets gives $Bz=-Ac$, $Dz=u$, and
$b\|z\|^2=a^2+\|u\|^2$. Thus every point of the coset has squared
norm at least $nd=b^2-a^2$. Equality forces all $b$ entries of $z$
to be signs. Any larger squared norm in the coset is at least
$nd+8b$, since the square of an odd integer equals one modulo eight.
Conversely each possible sign row yields precisely $u=Dz$.

These row lists also give a sufficient test for the whole matrix.
For a column $e_i$ of the complementary block $E$ choose a candidate
$u_i\in\Gamma(c_i)$ on the required sphere. Two selected lower rows
at distinct positions $i,j$ are orthogonal exactly when
$u_i^Tu_j=n e_i^Te_j$. This follows by taking the inner product
of their displayed formulas for $z$, using
$c_i^Tc_j+e_i^Te_j=0$. A simultaneous choice satisfying all these
pair tests supplies an ordinary matrix of the prescribed order.

There are at most $2^d$ candidates per list. Take $d$ independent
columns of $D$ and assign the corresponding signs of $z$; they
determine $u$ uniquely over the rationals. If every list has at
most two candidates, feasibility after listing reduces to 2-SAT:
each incompatible pair forbids one pair of Boolean values. An empty
list rules out the prescribed join at once.

At $a=8,b=12$, the unmodified Sylvester/Paley blocks in the
[local test](local_join_criterion.md) have eleven empty row lists
and one list of size two. The correlated order-20 control has
twelve lists of size two and two compatible full corners. Direct
enumeration of the 4,096 possible sign words per row agrees with
enumeration of the even integer vectors on the four-dimensional
sphere of squared radius 80. These examples show why matching only
the real row norms does not settle integer completion.

## Sampling a candidate for the next row

Fix the join $[A\;B]$ above, with $a<b$, $d=b-a$ and $n=a+b$.
Given a sign suffix $y$ of length $b$, a row $(x,y)$ perpendicular to
the given rows must have $x=-A^TBy/a$. Put
$Q=\|Dy\|^2$, where $D$ consists of the $d$ omitted rows. Then
\[
        \|x\|^2=(b^2-Q)/a.
\]
A sign prefix requires $Q=dn$. If $A^TBy\equiv a\mathbf1\pmod{2a}$,
the entries of $x$ are odd integers. In that case $Q>dn-8a$ suffices,
since the squared norm of an odd integer vector of length $a$ is either $a$
or at least $a+8$.

Uniform independent signs in $y$ rarely reach even a neighborhood of the
required norm. For $0<\eta\le a/b$,
\[
  \Pr\{Q\ge bd(1+\eta)\}\le [(1+\eta)e^{-\eta}]^{d/2}.
\]
Indeed, for a standard Gaussian $g\in\mathbb R^d$ and $0<\lambda<1$,
average $\exp(\sqrt{\lambda/b}\,g^TDy)$ first over $g$, then in the
opposite order. The inequality $\cosh t\le e^{t^2/2}$ and $DD^T=bI_d$
give $\mathbb E e^{\lambda Q/(2b)}\le(1-\lambda)^{-d/2}$.
Apply Markov's inequality with $\lambda=\eta/(1+\eta)$.
The threshold is $dn$ at $\eta=a/b$.

Instead, take any one omitted row $h$ and sample the signs independently
with $\mathbb E y_j=\mu h_j$, where $\mu=\sqrt{d/b}$. Since $Bh=0$
and $BB^T=bI_a$, the resulting real prefix has mean zero and covariance
$I_a$. The scalar $Q$ determining its squared norm satisfies
\[
      \mathbb E Q=dn,\qquad \operatorname{Var}(Q)=6da^3/b.
\]
To see this, let $P=D^TD$ and $\xi=y-\mu h$. Then $Ph=bh$,
$P_{jj}=d$ and $\sum_{j\ne k}P_{jk}^2=bda$. Expanding the quadratic
form and using $y_j^2=1$ gives
\[
  Q-\mathbb E Q=2\mu a\,h^T\xi+\sum_{j\ne k}P_{jk}\xi_j\xi_k.
\]
Independence and centering make these terms uncorrelated. With
$\mathbb E\xi_j^2=a/b$, their variances are $4da^3/b$ and $2da^3/b$.
The mean follows from $\mathbb E Q=(1-\mu^2)bd+\mu^2 b^2$.

When $a/b\to1$ and $d\to\infty$, Chebyshev's inequality gives
probability at least $3/4$ of reaching $|Q-dn|\le2\sqrt{6da^3/b}$.
Uniform signs reach this same band with probability at most
$\exp(-((1-\log 2)/2+o(1))d)$ by the preceding bound. The band has
relative width $O(d^{-1/2})$. Hitting the exact integer value and
satisfying the congruence on $A^TBy$ still require separate arguments.

## Hitting the exact norm by choosing which rows to omit

Suppose $a<b$ are Hadamard orders divisible by four, $n=a+b$, and
$d=b-a$ satisfies $\sqrt b=o(d)$ and $d=o(b)$. Fix any Hadamard
matrices of these two orders and normalize the larger one. Draw $y$
uniformly from the sign vectors of length $b$ with an odd number of
minus signs. With probability $1-O(d/b+b^{-1/2})$ one can select
exactly $d$ rows $D$ of the larger matrix such that
\[
                         \|Dy\|^2=dn.
\]
Taking its remaining rows for $B$ now gives an orthogonal row $(x,y)$
of squared norm $n$, where $x=-A^TBy/a$ is rational and has squared
norm $a$. The selection uses integer counts and comparisons. Once $B$
has been chosen, an ordinary sign row still requires the congruence on
$A^TBy$ from the preceding section.

The hypotheses on the gap are available at every sufficiently large
admissible width. In the prime-in-progression argument above, take the
interval between $n/2-h$ and $n/2-h/2$ for the prime giving the smaller
order, with $h=n^{17/30+\epsilon}$ and $0<\epsilon<13/30$. The length
$h/2$ divided by the totient of the dyadic modulus still exceeds
$(n/2)^{17/30+\epsilon/2}$, since that modulus is $n^{o(1)}$.
Thus $d\asymp h$.
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1)

For a row $v$ of the normalized larger matrix, $v^Ty\equiv2\pmod4$
because $v$ has even weight. Let $N_r$ count the rows with $v^Ty=r$,
using positive values $r=4k+2$. Every such $r\le2\sqrt b$ has
$\mathbb E N_r\ge 2\gamma\sqrt b$ for an absolute $\gamma>0$, and
$\operatorname{Var}(N_r)=O(\sqrt b)$ uniformly in this range. Here
are the joint probabilities needed for the variance. Write $p_s(t)$
for the mass at $t$ of a sum of $s$ independent uniform signs. For
distinct rows the unconditioned inner products have the form $U+V,U-V$,
where $U,V$ sum independent signs on the two sets of $b/2$ coordinates
where the rows agree and disagree. At $r\equiv2\pmod4$, the first
inner product alone forces odd weight of $y$. Conditioning thus gives
single-row mass $2p_b(r)$ and joint mass $2p_{b/2}(r)p_{b/2}(0)$ that
both rows have value $r$. Stirling's formula applied to the binomial
coefficient gives, on the allowed parity and for $|t|=O(\sqrt s)$,
\[
 p_s(t)=\sqrt{2/(\pi s)}\,e^{-t^2/(2s)}(1+O(s^{-1})).
\]
The joint mass is $(2p_b(r))^2(1+O(1/b))$. Summing the individual
variances and the pair covariances proves the bound on $N_r$.

Write $T_k=k(k+1)/2$, so that $r^2=4+32T_k$. The required sum of
$d$ triangular numbers is $d\theta$ with $\theta=(n-4)/32$. This
target is an integer because $d\equiv n\pmod8$ and one of $d,n-4$ is
divisible by eight while the other is divisible by four.
Choose $k_0$ with $T_{k_0}\le\theta<T_{k_0+1}$. This gives
$k_0\sim\sqrt{2b}/4$. Put
\[
 m_0=\lfloor\gamma\sqrt b\rfloor,\quad m_1=\lfloor m_0/2\rfloor,
 \quad R=\lceil\sqrt b\rceil,\quad
 J=\left\lceil R/\lfloor m_0/4\rfloor\right\rceil,
 \quad H=3J+4+\lceil 2d/m_1\rceil.
\]
The window $|k-k_0|\le H$ has $H=O(1+d/\sqrt b)=o(\sqrt b)$, with
$J$ bounded. All its positive levels have $4k+2\le2\sqrt b$ for large
$b$. By Chebyshev's inequality and a union bound, each has at least
$m_0$ available rows except on an event of probability
$O((1+H)/\sqrt b)=O(d/b+b^{-1/2})$.

Inside this window reserve $R$ disjoint groups of four rows. A group
at level $k$ uses one row at each of $k-1,k+1$ and two at $k$. Selecting
the two outer rows adds exactly one more than selecting the two central
rows, since $T_{k-1}+T_{k+1}=2T_k+1$. Use the $J$ centers
$k=k_0+3j$, $1\le j\le J$, with at most $\lfloor m_0/4\rfloor$
groups per center. At least $m_1$ unused rows remain at every level.
Let $G$ be the sum when all groups supply their central rows. The
groups can supply every integer from $G$ to $G+R$, using $2R$ rows
in each case. Since their centers are within bounded distance of $k_0$,
$|G-2R\theta|=O(R\sqrt b)=O(b)$.

Keep $m_1$ unused rows at each level and sort them by $k$. We need
another $s=d-2R$ rows, with $s\sim d$. There are at least $s$ below
$k_0$ and at least $s$ above $k_0+1$. Their values lie respectively
below $\theta-k_0$ and above $\theta+k_0$, allowing equality at an
endpoint. Thus the least and greatest possible $s$-row sums lie on
opposite sides of the interval $[d\theta-G-R,d\theta-G]$ for large
$b$, because $b=o(s k_0)$. Move from the least subset to the greatest
by advancing one selected row at a time to the next position in the
sorted list, moving the rightmost selected row first. Each increment
is at most $k_0+H+1<R$. Some subset sum therefore lies in that
interval. Choosing the appropriate pair from each reserved group gives
exactly $d$ rows with the required sum.

## Prescribing signs in the rational part

Keep the hypotheses of the exact-norm construction. Choose a nonempty
set $I$ of $k$ columns of $A$. Group the rows by their patterns on $I$,
identifying each pattern with its negative. Suppose there are
$G\le c\sqrt b$ nonempty groups, each of size at least $C\log b$,
for a sufficiently small absolute $c>0$ and a sufficiently large $C$.
Prescribe arbitrary signs on $I$. With probability
$1-O(d/b+(\log b)/\sqrt b)$ over $y$, we can choose the omitted rows,
order and sign the retained rows $B$, and obtain
\[
       A x+B y=0,\qquad \|x\|^2=a,
       \qquad x_i=\text{the prescribed sign for each }i\in I.
\]
Thus the extra row has $b+k$ prescribed or sampled sign entries. Its
other $a-k$ coordinates are rational.

Here are the properties of the sampled suffix used in the proof. Write
$r=v^Ty$ for the inner product with a row of the larger matrix. With
probability $1-O(b^{-2})$, all $|r|\le 4\sqrt{b\log b}$, by the
independent-sign tail bound, a union bound, and the factor two for
conditioning on parity. With probability $1-O(b^{-1/2})$ at least
$\nu b$ rows have $\sqrt b/2\le r\le 3\sqrt b/4$ for an absolute
$\nu>0$. Indeed, the interval contains $\asymp\sqrt b$ positive
levels $r\equiv2\pmod4$. By the variance estimate above the expected
number of levels with $N_r<\lfloor\gamma\sqrt b\rfloor$ is $O(1)$.
Markov's inequality bounds the probability that half the levels are
deficient by $O(b^{-1/2})$. Omitting $d=o(b)$ rows still leaves at
least $\nu b/2$ rows from this interval for large $b$.

We next allocate a short list of small positive magnitudes to each
group. In units of $r/2$, start with two copies of 1 and one each of
$2^j+1$ for $1\le j\le J$, stopping at the first
$w_0=2^J+1\ge\sqrt b/16$. Append $\lceil 100\sqrt{\log b}\rceil$
distinct odd integers immediately below $w_0$. For large $b$ these
lie above $w_0/2+1$ and below $w_0$, so they repeat none of the
earlier values. In the order just given, every entry after the first
is at most one plus the sum already present. Induction shows that
the subset sums fill the entire integer interval from zero to the
sum of the list. This sum exceeds $2\sqrt{b\log b}$, the largest
allowed $|r|/2$. Adding any further magnitudes preserves the interval
property. The list uses $O(\log b)$ positions. Every required level
$r$ is below $\sqrt b/3$ for large $b$, outside the omission window
near $\sqrt n$. The same variance bound and a union bound give at
least $\lfloor\gamma\sqrt b\rfloor$ rows at each required level with
probability $1-O((\log b)/\sqrt b)$. The bound
$2G\le\lfloor\gamma\sqrt b\rfloor$ leaves enough copies for every
group, including the two 1s.

Give each group $V$ of size $g$ one such list and at least
$\lfloor\nu g/4\rfloor$ of the retained rows from
$[\sqrt b/2,3\sqrt b/4]$. There are enough rows since the lists use
disjoint levels and $\sum_V g=a$. The size hypothesis ensures the
list and these rows fit together. Fill the remaining positions by any
unused retained rows. If their total absolute magnitude in $V$ is
$L_V$, row sign changes realize every sum $s$ with
\[
             |s|\le L_V,\qquad s\equiv 2g\pmod4.
\]
In fact the subset-sum interval for the integer weights $|r|/2$ gives
all such sums, and every original magnitude is two modulo four. This
allocation gives $L_V\ge c_1 g\sqrt b$ in every group, for an absolute
$c_1>0$.

To find the desired group sums, orient the rows of $A$ so that their
patterns within each group agree. The row signs can be undone later
on both $A$ and $B$. Extend the prescribed signs on $I$ to a sign
vector $x_0$ at random on the other positions. Choose its weight
parity so that every $(Ax_0)_j$ is two modulo four. This is possible
because the rows of $A$ have a common weight parity and $k<a$.
The selected columns are independent and constant on the $G$ oriented
groups, so $k\le G$. For a group $V$, the contribution of the $k$
prescribed coordinates to $\sum_{j\in V}(Ax_0)_j$ is at most $kg$ in
absolute value. The coefficients on all coordinates have squared sum
$\|\sum_{j\in V} A_{j*}\|^2=ag$. The independent-sign tail bound,
with a factor two for the parity condition, therefore gives a choice
of $x_0$ with
\[
   \left|\sum_{j\in V}(Ax_0)_j\right|
       \le kg+3\sqrt{ag\log b}\le c_1 g\sqrt b
       \qquad\text{for every group }V.
\]
For the first inequality one takes a union bound over all groups. The
second holds after decreasing $c$ and increasing $C$. Since the target
$-\sum_{j\in V}(Ax_0)_j$ has residue $2g$ modulo four, the allocated
rows realize it. Multiplication by any selected column of $A$ now gives
the same sum against $By$ as against $-Ax_0$, group by group. It follows
that $-A^TBy/a$ agrees with $x_0$ on $I$. Row order and signs preserve
the exact norm from the omission step. The event used to select $y$ is
independent of the target pattern. The same $y$ and omitted rows support
every prescription on $I$ by changing the signs of retained rows.

Every $A$ admits $k=\tfrac12\log_2 a-O(1)$ selected columns meeting
these hypotheses. Choose $k$ distinct columns uniformly, with
$G_0=2^{k-1}\le c_2\sqrt a$ for a sufficiently small fixed $c_2>0$.
Two distinct rows agree up to sign on the selected columns with
probability $2\binom{a/2}{k}/\binom ak\le 1/G_0$. If $g_V$ counts
each of the $G_0$ possible patterns up to sign, including empty ones,
then $\mathbb E\sum_V(g_V-a/G_0)^2\le a$. Some selection therefore
has $g_V\ge a/G_0-\sqrt a$ for every pattern. This exceeds $C\log b$
for large $b$. The argument uses only the two source matrices.

For each fixed $0<\alpha<13/30$ we can prescribe
$k\asymp n^\alpha$ columns at every sufficiently large $4\mid n$.
Choose $17/30+\alpha<\eta<1$, let $h=n^\eta$, and take a power of
two $k\asymp n^\alpha$. Use the progression at the beginning of this
note with modulus $Q=k\,2^{\lceil C\log n/\log\log n\rceil}$ and
seek a prime $p\equiv n-1\bmod Q$ in
$(n/2+h/2,n/2+h]$. The interval length divided by $\phi(Q)$ exceeds
$n^{17/30+\epsilon}$ for some fixed $\epsilon>0$. Prime powers of
higher exponent contribute $O(\sqrt n\log^2 n)$, smaller than this
main term. Thus $b=p+1$ is a Paley order, $a=n-b$ is a multiple of
$Q$, and $d\asymp n^\eta$. With the same sufficiently large $C$ as
above, the dyadic part of $a/k$ supplies an ordinary Hadamard matrix
$V$ of that order. Take $A=H_k\otimes V$ with $H_k$ Sylvester.
[Prime-progression estimate, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1)

Choose the $k$ columns with the same normalized column in $V$.
Their projective row patterns give $k$ groups of equal size $a/k$.
Here $k=o(\sqrt b)$ and $a/k\gg\log b$, so the sign prescription
applies. This result controls the selected entries and the entire norm
of the rational row. A [different sampler](sign_row_histograms.md)
matches all entries of an ordinary row by allowing the choice of the
retained rows to depend on both sampled sign words.
