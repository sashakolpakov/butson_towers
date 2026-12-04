# Cancellation between two blocks at orders divisible by eight

At every sufficiently large order \(n=8u\), there is a real sign matrix
with \(O(\sqrt n)\) nonorthogonal partners per row and per column, all
singular values \((1+o(1))\sqrt n\), and the correct Gram eigenvalue at
frequency zero. The two blocks can contribute at the same displacement.
We can also satisfy \(2k+2\) moment equations, where
\(k=\lfloor(\log_2 u)/8-\log_2\log_2 u\rfloor\). Within the class defined below these
equations force a failure to have at least \(2(k+2)\) partners per label.

There is a limit on how much one block can cancel. When its length is
at most a constant times the weight of the other block, exactness
requires the other pair of words to have only a bounded number of
nonzero aperiodic correlations. The bound applies even if the two
pairs are chosen together.

At every sufficiently large multiple of **four**, a separate real choice
of the words cancels an interval of \(\gg\sqrt n\) consecutive
displacements. At each even displacement in that interval two nonzero
terms cancel exactly. Compared with reversing the sign of the last
reserve interval, this choice saves at least \(2L/5\) failed partners
at each label, with \(L\asymp\sqrt n\). Both choices still fail.

## The ordinary matrix and its exact pair count

For a complex matrix \(V\) let \(\rho(V)=
\bigl(\begin{smallmatrix}\Re V&-\Im V\\\Im V&\Re V\end{smallmatrix}\bigr)\).
For four words \(f_j\) on \(C_u\) with entries in \(\{1,-1,i,-i\}\), take
the four blocks \(\rho((1+i)\operatorname{circ}f_j)\). Each is a full
real sign matrix of order \(2u\). These blocks and their transposes
commute. The signed involution \(\operatorname{diag}(P,-P)\), where
\(P\) reverses the cyclic index, conjugates every block to its
transpose. The Goethals–Seidel array therefore has order \(8u\) and
both Grams have four identical diagonal blocks, with zero elsewhere.
[Array formula and proof](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group)

Use the circulant convention with entry \(f(y-x)\), and let \(C_t\)
be the coefficient at \(z^t\) in \(\sum f_j^*f_j\) modulo \(z^u-1\),
where \(f^*(z)=\bar f(z^{-1})\) conjugates coefficients and reverses
exponents. The common block is \(2\rho(\operatorname{circ} C)\), since
\(\rho(V)^T=\rho(V^\dagger)\) and \(|1+i|^2=2\). We have \(C_0=4u\).
For \(0<t<u/2\), \(t\) and its inverse contribute two partners for
each nonzero component of \(C_t\), real or imaginary. At even \(u\),
\(C_{u/2}\) is real and contributes one partner if nonzero. These
counts hold for each row and each column.

Let \(b\) be the largest power of two at most \(\sqrt u\). Take the
largest even \(L\) with \(bL\le u-b\) and put \(W=u-bL\). Then
\(b\le W<3b\), \(L\asymp\sqrt u\), and \(M=\max(L,W)-1<u/2\) for
large \(u\). Take the binary polynomial matrix \(T\) of length \(b\)
from a Golay pair, with \(T^*T=bI_2\) and one nonzero sign per row
in each coefficient. [Formula for \(T\)](sparse_pairs_flat_spectrum.md#construction-at-a-prescribed-order)

Choose Gaussian-unit words \(A,D\) of length \(L\), and \(H,K\) of
length \(W\). The two entries of \(T(z^L)(A(z),D(z))^T=(F,G)^T\)
are full Gaussian-unit words of length \(bL\). Concatenate
\((F,F,G,G)^T\) and \((H,-H,K,-K)^T\). Their coordinate planes are
perpendicular. Write \(\Phi_{A,D}=A^*A+D^*D\) and put
\[
 \Psi=b\Phi_{A,D}+\Phi_{H,K}
      =2u+\sum_{t=1}^M(c_tz^t+\bar c_tz^{-t}),\qquad
 c_t=b a_t+h_t,                                           \tag{1}
\]
where \(a_t=[z^t]\Phi_{A,D}\), \(h_t=[z^t]\Phi_{H,K}\). The choice
of \(T(z^L)\) puts both contributions at \(t\). The four-word norm
is \(2\Psi\), so the ordinary Gram eigenvalues are \(4\Psi(z)\) at
\(z^u=1\). No positive coefficients collide under cyclic folding,
and the half-period vanishes. The pair probability on either axis is
\[
       (n-1)p(X)=2\sum_{t=1}^M
        \bigl(\mathbf1_{\Re c_t\ne0}+\mathbf1_{\Im c_t\ne0}\bigr)
        \le 4M .                                          \tag{2}
\]

## Canceling an interval of displacements at every large multiple of four

The next choice exhibits simultaneous cancellation in (1). It uses
real signs throughout, so the ordinary four-circulant array itself
gives order \(n=4u\). Its partner count is twice the number of
nonzero positive \(c_t\) when \(M<u/2\).

Here take \(b\) as the largest power of two at most \(\sqrt u/16\),
and \(L=2m+1\) as the largest odd integer at most \(u/(b+1)\).
Then \(W=u-bL\) satisfies \(L\le W<L+2(b+1)\). Let \(A=D\) be the
word on \([-m,m]\) with entries \(1\) for \(j\le0\) and
\((-1)^j\) for \(j>0\). At \(m<t<L\), all contributing pairs cross
from the first interval to the second. The products are consecutive
alternating signs, so \(a_t=2(-1)^m\) for even \(t\), and zero for odd
\(t\). Write \(p_j=(1,(-1)^j)\) and \(\epsilon=-(-1)^m\).
Fill the reserve vectors \((H_j,K_j)\) as follows:

- At \(0\le j<b\) use \(p_j\).
- At \(\lceil W/2\rceil\le j<W\) use \(\epsilon p_j\).
- At the intervening positions use \((-1)^j p_{j+\delta}\), with
  \(\delta=W\bmod2\).

Consider \(\lceil W/2\rceil\le t\le\min(L-1,W-b)\). Every target
\(j+t\) is in the last interval. The sources include the whole initial
block of \(b\) vectors and no vector from the last interval. The
initial \(b\) contribute \(2\epsilon b\) for even \(t\) and zero
for odd \(t\). A middle vector has zero dot product unless
\(t\equiv W\bmod2\). When the parities agree, there are \(W-t-b\)
middle vectors, an even number, and their contributions alternate in
sign. Thus \(h_t=-ba_t\) throughout the interval, with both terms
nonzero at every even \(t\).

The interval has length at least \(L/2-2b-2\), which exceeds \(L/3\)
for all sufficiently large \(u\). Moreover \(L\asymp\sqrt u\) and
\(M=O(\sqrt u)<u/2\), so these are distinct displacements in the
ordinary square on both axes. This filling still fails at \(t=2\).
At that lag there is just one negative product in each coarse word,
so \(a_2=2(L-4)\), whereas \(|h_2|\le2(W-2)\). The former, after
multiplication by \(b\), exceeds the latter.

The saving in failed partners persists after counting *all* lags.
Compare the displayed words with those obtained by reversing the
sign of the last reserve interval. Every even \(t\) in the displayed
range now fails. There are at least \(L/4-b-2\) such positive lags.
For even \(t\le m\) one has \(a_t=2(L-2t)\): the \(t\) products
crossing the change from constant to alternating signs sum to zero,
and the others are positive. Thus every reserve fails at these lags
unless \(b(L-2t)\le W\). This leaves at most \(W/b+1\) low even
lags where the comparison could go the other way. Above \(m\), the
two ends excluded from the displayed range have at most \(3b+4\)
lags in total, since \(L\le W<L+2(b+1)\).

At odd \(t\), \(a_t=0\) by reflection, and for even \(W\) every
reserve dot product vanishes. For odd \(W\), the only possible
contributions link the middle to the initial or final interval.
Only the latter change sign. The initial-to-middle sum is zero for
\(b\le t\le\lceil W/2\rceil-b\), where it includes all \(b\)
alternating terms, and for \(t\ge\lceil W/2\rceil\), where it is
empty. At most \(2b+2\) odd lags can therefore change their zero
status. The net saving is at least \(L/4-6b-W/b-9\) positive lags,
which exceeds \(L/5\) for sufficiently large \(u\), since
\(L/b\ge256-o(1)\) and \(W/b=O(1)\). Each saves two partners per
label. The reversed choice has at most \(2M<12L/5\) partners, so
the displayed choice lowers the pair failure probability by at least
one sixth. Conversely the low even lags give \(\Omega(L)\) failed
partners for *every* reserve paired with this coarse word.
The choices below for the spectral and moment equations are separate.

## How much one pair can cancel

Let \(a\) count positive lags with \(a_t\ne0\), and \(s\) those with
\(c_t\ne0\). For an absolute constant \(c>0\),
\[
 c\log\bigl(1+2\max(0,a-s)\bigr)
       \le (W/b)(4+2\sqrt{2s}).                            \tag{3}
\]
Indeed \((\Phi_{H,K}-2W)/b\) has normalized circle \(L^1\) norm at
most \(4W/b\) by positivity and the mean \(2W\). Remove its coefficients
at the \(s\) exceptional lags and their negatives. The removed part
has \(L^2\) norm at most \(2W\sqrt{2s}/b\) by Parseval. Each remaining
nonzero coefficient equals \(-a_t\) or its conjugate and is a
Gaussian integer of magnitude at least one. There are at least
\(2(a-s)\) such coefficients if \(a>s\). The Littlewood inequality
bounds the \(L^1\) norm of the remaining polynomial below by the
left side of (3). [McGehee, Pigno and Smith](https://doi.org/10.2307/2007000)

In particular \(s=0\) requires \(a\le\exp(O(W/b))\). For bounded
\(W/b\) and \(a\to\infty\), (3) gives \(s\gg(\log a)^2\) by
distinguishing \(s<a/2\) and \(s\ge a/2\). This applies to every
reserve, including one chosen after the first pair is known.
At an exact output (1) also gives \(\Phi_{A,D}(z)\le2L+2W/b\) on
the whole unit circle. This pointwise bound follows from
\(\Phi_{H,K}\ge0\) because exactness forces every \(c_t\) to vanish.

### An obstruction for every binary filling at odd length

Suppose all four words in (1) are real, \(b\) is even, \(W>1\)
is odd and \(M<u/2\). At order \(n=4u\), every row and every
column has at least \(W-1\) failed partners, including when both
pairs of words are chosen jointly. In particular the choice
\(W\asymp\sqrt u\) at odd \(u\) forces \(p\gg n^{-1/2}\)
for every law on these fillings.

Each \(a_t\) is even because it sums an even number of signs.
The cyclic autocorrelation of a binary word of length \(W\) is
\(W-2d\), where \(d\) is its Hamming distance to the shifted word.
This distance is even since the two words have the same number of
minus signs. Adding the two cyclic correlations of the reserve gives
\[
       c_t+c_{W-t}\equiv h_t+h_{W-t}\equiv 2W
                   \equiv 2\pmod4 \qquad (1\le t<W).
\]
The positive lags split into \((W-1)/2\) distinct pairs
\(\{t,W-t\}\), each with a surviving coefficient. Its forward and
backward shifts give two different failed partners in each Gram
because \(M<u/2\). This proves the bound.

In either alphabet there is also a size test on exact cancellation.
If the main pair has any nonzero coefficient, let \(s\) be its
highest positive lag. Average (1) at the \(s\) roots of
\(z^s=\bar a_s/|a_s|\). Under exact cancellation the reserve norm
has average \(2W-2b|a_s|\). It is nonnegative, so \(|a_s|\le W/b\).
A nonzero binary coefficient has magnitude at least two. A
Gaussian coefficient is a sum of an even number of units and
belongs to \((1+i)\mathbb Z[i]\), so its magnitude is at least
\(\sqrt2\). Below the respective bounds \(W/b<2\) and
\(W/b<\sqrt2\), exactness therefore requires each pair of words
to be complementary on its own.

## Prescribing the value and derivative at frequency zero

Choose an even binary Golay length \(B\le L\) with \(B/L\to1\);
twice a length \(2^\alpha10^\beta\) near \(L/2\) suffices. Begin
\(A,D\) with a Golay pair of length \(B\). Append real zero-sum
words of length \(r=L-B\). For \(r>0\) use \((1-z)R(z^2)\), where
\(R\) is a Rudin–Shapiro prefix of length \(r/2\) with supremum norm
\(O(\sqrt r)\). Use empty words at \(r=0\). The original vector
has norm \(\sqrt{2B}\) at every angle, giving
\[
 \Phi_{A,D}(1)=2B,\qquad
 \sup_{|z|=1}|\Phi_{A,D}(z)-2L|=O(\sqrt{Lr}+r)=o(L).
\]
[Density of the lengths](sparse_pairs_flat_spectrum.md#controlling-every-singular-value)
and [Balister's bound for prefixes](https://arxiv.org/abs/1909.08777)

The sums \(S=H(1)\) and \(U=K(1)\) must satisfy
\[
        |S|^2+|U|^2=N:=2(u-bB)=2(W+br).
\]
Thus \(N>0\), \(N=o(u)\), and \(\sqrt N=o(W)\). Reserve a prefix
of \(H\) of length \(P_0=o(W)\), divisible by four, with zero sum
and zero first moment. The next section specifies it. One may take
\(P_0=0\) for just the value and first derivative.

For odd \(W\), \(N\equiv2\bmod4\), so a four-square representation
of \(N\) has exactly two odd coordinates. Assign one to each
Gaussian sum. Realize these sums by palindromes of the respective
odd lengths \(W-P_0,W\). Indeed, for a target \(S\) of odd coordinate
sum and length \(2l+1\), take a central unit \(\eta\) along its odd
coordinate. Exactly one of the two signs gives \((S-\eta)/2\) with
coordinate sum of parity \(l\). Fill the half-word to that sum and
reflect it. Its first moment is its midpoint times its sum.

For even \(W=2w\), group a four-square representation of \(N/4\)
into Gaussian integers \(v,t\), giving \(S=2v,\ U=2t\). Choose \(v\ne0\)
by interchanging the pairs if necessary. With
\(\tau(x)=\Re x+\Im x\bmod2\),
\(\tau(v)+\tau(t)\equiv N/4\equiv w\bmod2\) since \(4\mid b\).
For the length \(2w'=W-P_0\) suffix of \(H\) prescribe sum \(2v\)
and doubled centered first moment \(2t\), using weights
\(2j-2w'+1\) for \(0\le j<2w'\). For \(K\) interchange \(v,t\)
and use length \(2w\).

In a mirror pair the positive weight is one of \(1,3,\dots,2w'-1\).
Opposite taps contribute zero sum and any unit times that weight
to the *half* moment. For each odd component of \(t\), use one of
the weights \(1,3\) along its coordinate, using separate weights.
The remainder is even in both coordinates. Differences of disjoint
successive odd weights give \(2,-2,2i,-2i\) as needed. These
\(O(1+|t|)\) central mirror pairs set the half moment. Fill the
other pairs with equal taps. On the half-word these must sum to
\(v\), and their number has parity \(\tau(v)\) because the number
used for \(t\) has parity \(\tau(t)\). There is room because
\(|v|+|t|=o(W)\). Fill any skipped central positions first and
subtract their sum from \(v\).

In either parity a half-word of length \(l\asymp W\) and prescribed
Gaussian sum \(x=o(W)\) of the right parity can have supremum norm
\(O(\sqrt W+|x|)\). Split the positions into consecutive real and
imaginary parts of near-equal lengths and parities matching the two
components of \(x\). Start each part with a Rudin–Shapiro prefix
and flip \(O(\sqrt W+|x|)\) signs to attain its integer sum. Reflection,
translation, the central pairs and the prefix now give
\(\|H\|_\infty+\|K\|_\infty=O(\sqrt W+\sqrt N+P_0)=o(\sqrt u)\).
Thus \(\Psi(1)=2u\) exactly, and \(\Psi(z)=2u+o(u)\) uniformly on
the circle. This proves the claimed singular-value bound.

The first angular derivative of \(\Psi\) at \(z=1\) also vanishes.
The coarse words are real. For the reserve the derivative is
proportional to the imaginary part of
\(\bar S\sum jH_j+\bar U\sum jK_j\). Changing the origin of either
word adds only a real number. In odd length both terms are real by
reflection. In even length the centered terms sum to
\(\bar S t+\bar U v=2(\bar v t+\bar t v)\), also real.

## Setting the higher moments

Fix a prime \(4u<p<8u\) and write \(\mathcal D=z\,d/dz\).
Set \((\mathcal D^j\Psi)(1)=0\bmod p\) for \(2\le j\le2k+1\),
reducing real and imaginary parts separately. For order \(j\)
install in the prefix of \(H\) copies of the sign polynomial
\[
 B_{j,d}(z)=(1+\cdots+z^{d-1})
                        \prod_{\ell=0}^{j-1}(1-z^{d2^\ell})
\]
multiplied by a unit \(\eta\). Each occupies \(2^jd\) consecutive
taps and has first nonzero moment of order \(j\), with value
\(c_jd^{j+1}\) before the phase, where
\(c_j=(-1)^j j!2^{j(j-1)/2}\). This follows by expanding the factors
at one. Translation preserves that moment. All copies have zero sum
and zero first moment.

Flipping one copy changes no lower moment of \(\Psi\). The product
rule in \(H^*H\) gives the change at order \(j\) as
\[
       -2c_jd^{j+1}\bigl(\bar S\eta+(-1)^j S\bar\eta\bigr).
\]
This is real for even \(j\) and purely imaginary for odd \(j\), as
is the moment to be set. Choose \(\eta\) from \(1,i\) to make its
real or imaginary coefficient nonzero modulo \(p\). This is possible
since \(0<|S|\le\sqrt N<p,\ j<p\), and \(p\) is odd.

Set \(q=2^{j+1}\). For every \(0\le e\le\lfloor\log_q p\rfloor\),
install \(q-1\) copies at \(d=2^e\). The number flipped selects a
base-\(q\) digit at place \(e\). The digits cover every integer from
zero to \(p-1\), and the common multiplier is invertible, so they set
any residue. Impose the moments in increasing order. For each \(j\)
the copies occupy \(O(2^{2j+2}p^{1/(j+1)})\) positions by a geometric
sum. The logarithm of this bound is convex as a function of \(j\);
the maximum is at \(2\) or \(2k+1\). The first endpoint costs
\(O(u^{1/3})\). At the other endpoint \(p^{1/(2k+2)}=O(1)\) and
\(2^{4k}=O(\sqrt u/(\log u)^4)\). Summing over \(O(\log u)\)
orders gives a total length \(P_0=o(\sqrt u)\), divisible by four.
This verifies the prefix length and leaves the spectral bound uniform
over its orientations.

The value at one and the even moments give
\(\sum_{t=1}^M t^{2j}\Re c_t=0\bmod p\) for \(0\le j\le k\).
The first derivative and the odd moments give
\(\sum_{t=1}^M t^{2j+1}\Im c_t=0\bmod p\) for the same indices.
The nodes \(t^2\) are distinct nonzero residues since \(2M<p\).
For either component supported at most \(k+1\) times, take the first
as many equations as support points. The Vandermonde matrix is
invertible, including the extra factor \(t\) in each column for the
imaginary part. Since \(|c_t|\le2u<p\), vanishing modulo \(p\) is
integer vanishing. By (2), every failure passing these equations has
at least \(2(k+2)\) partners per label on both axes. Any law on this
class therefore satisfies
\[
       \Pr(XX^T=nI)\ \ge\ 1-\frac{(n-1)p_n}{2(k+2)} .
\]
The constructed upper bound on expected degree is \(O(\sqrt n)\).
Whether one can bring it strictly below \(2(k+2)\) across all large
orders in this range remains open.
