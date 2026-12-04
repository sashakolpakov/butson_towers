# How often a row or column pair fails at orders divisible by eight

Let \(p(X)\) be the probability of a nonzero ordinary inner product
when the axis is chosen fairly and two distinct labels on that axis
are chosen uniformly. At every sufficiently large multiple of eight
\(n\), there is a nonsingular real sign matrix of order \(n\) with
\[
                           p(X)=O(n^{-3/4}).
\]
More generally, fix a power of two \(q\). At every sufficiently large
multiple of \(2q\) the bound is \(O_q(n^{-1+1/q})\). It holds on
each axis separately. Thus for every fixed \(\epsilon>0\), one fixed
divisibility condition suffices to get \(O_\epsilon(n^{-1+\epsilon})\).
The [all-multiples-of-four bound](sparse_gram_blocks.md) is
\(O(n^{-2/3})\). The strict [existence threshold](gram_pair_threshold.md)
is \(1/(n-1)\).

## The sign matrix and its two Gram matrices

Write \(n=2qm\). Partition \(m\) time positions into \(q\) nonempty
pieces. Piece \(\ell\) comprises \(L_\ell\) consecutive copies of
a block of length \(b_\ell\), with a binary Golay pair at that length.
Let \(P,Q\) be the sign polynomials of a pair of length \(b\), so
\(PP^*+QQ^*=2b\), where \(z^*=z^{-1}\). For a matrix the star
also transposes. Define
\[
 G_b(z)=\begin{pmatrix}P(z)&Q(z)\\
             -z^{b-1}Q(z^{-1})&z^{b-1}P(z^{-1})\end{pmatrix}.
\]
Each coefficient is a full two-by-two sign matrix, and direct
multiplication gives \(G_bG_b^*=G_b^*G_b=2bI_2\). Dyadic \(b\)
suffices for the fixed-\(q\) theorem. Starting from \((1,1)\),
the pair \((P+z^bQ,P-z^bQ)\) doubles its length and preserves
the required identity at the new length.

Let \(w_\ell\) be the \(q\) Walsh columns, and put
\(U_\ell=w_\ell\otimes I_2\). Then \(U_\ell^{\mathsf T}U_h
=q\delta_{\ell h}I_2\). Let \(S_\ell(x)\) have \(L_\ell\) sign
coefficients, one per copy. With \(a_\ell\) the start of piece \(\ell\), put
\[
 M(z)=\sum_\ell z^{a_\ell} S_\ell(z^{b_\ell})
                    U_\ell G_{b_\ell}(z)U_\ell^{\mathsf T}.
\]
At each time \(0,\ldots,m-1\) exactly one piece and one copy contributes.
Every coefficient is a full \(2q\)-by-\(2q\) sign matrix. Replace \(z\)
by the cyclic shift of order \(m\) to obtain the real sign square \(X\).
With the shift convention used in the evaluator, the block at row
time \(s\) and column time \(t\) is the coefficient at \(t-s\bmod m\).

The two Laurent Gram matrices agree and equal
\[
       MM^*=M^*M=2q\sum_\ell b_\ell
       S_\ell(z^{b_\ell}) S_\ell(z^{-b_\ell})
                       (w_\ell w_\ell^{\mathsf T}\otimes I_2).
\]
Terms from different pieces vanish by Walsh orthogonality. After
reducing modulo \(z^m-1\), both Grams have at most
\(1+2\sum_\ell(L_\ell-1)\) possible time differences with a nonzero
block, including zero. For any such difference only labels with the
same index in the two-dimensional factor contribute. Each row and
each column has at most
\[
             q\left(1+2\sum_\ell(L_\ell-1)\right)-1             \tag{1}
\]
failed partners after excluding its own label.

The repetition signs can always give full rank when the block lengths
are dyadic. Replace \(L=2\) at length \(b\) by \(L=1\) at length
\(2b\). For \(L=1\) use \(S=1\). For \(L\ge3\) take
\(S(x)=1+\cdots+x^{L-2}-x^{L-1}\). This has no unit-circle zero.
Indeed \((1-x)S(x)=1-2x^{L-1}+x^L\), and \(|2-x|=1\) on that circle
forces \(x=1\), where \(S(1)=L-2\ne0\). At every \(m\)-th root
of unity the displayed Gram is positive on each perpendicular space
\(\operatorname{im}U_\ell\). These spaces span the entire block space.
Fourier diagonalization proves that \(X\) is nonsingular.

## Choosing the lengths

For \(m\ge q\), write \(H=\lfloor\log_2m\rfloor\) and take dyadic
places \(b_j=2^{\lfloor jH/q\rfloor}\), \(0\le j<q\). Divide the
remainder successively by each place in descending order. The
smallest place is one, so the digits represent \(m\) exactly.
Below the highest place each digit is less than the ratio to the
next place, at most \(2^{\lceil H/q\rceil}\). The highest digit is
at most \(m/b_{q-1}<4m^{1/q}\). Discard zero digits. If fewer than
\(q\) pieces remain, split a piece \(bL>1\) into two. Split the
copies when \(L>1\), or halve the dyadic length when \(L=1\). Since
\(m\ge q\), this reaches \(q\) positive pieces without increasing
the largest digit. Bound (1), divided by \(n-1\), now proves the
estimate. Taking \(q=4\) covers every sufficiently large multiple
of eight. The whole square is specified before the pair is chosen.

There is also a bound when the power of two dividing \(n\) grows.
Suppose \(m\) is a sum of at most \(q\le m\) positive Golay lengths
of the form \(2^a10^b\). The sum can be split into exactly \(q\)
such lengths. A term with \(a>0\) splits into equal halves.
A term \(10^b>1\) splits into \(2\cdot10^{b-1}+8\cdot10^{b-1}\).
Use these lengths with one copy each. Bound (1) now gives
\[
                            p(X)\le\frac{q-1}{n-1}.              \tag{2}
\]
All pieces are nonempty, and the Fourier argument gives full rank.
The multi-base representation theorem gives at most
\(C\log m/\log\log m\) such terms at every large \(m\), with an
absolute \(C\). Hence, for a sufficiently large absolute \(C'\), if
the largest power of two dividing \(n\) is at least
\(C'\log n/\log\log n\), one can choose a dyadic \(q\) of that
scale with \(2q\mid n\). Then (2) gives
\(p(X)=O(\log n/(n\log\log n))\).
[Krenn, Suppakitpaisarn and Wagner](https://arxiv.org/abs/1808.06330)
and [Mark, §3, for the Golay specialization](https://aixiv.online/pdf/2611.00465)

## The obstruction at zero time difference

The coefficient at time difference zero comes only from equal time
indices because the entire sequence has length \(m\).
For distinct Walsh labels and the same two-dimensional index it is
\(2q\sum_\ell \pm b_\ell L_\ell\). If \(m\) is odd, the sum is odd
for every choice of repetition signs and block lengths. Thus every
row and column has at least \(q-1\) failed partners at this single
time difference. In (2) the count is exactly \(q-1\) when \(m\) is
odd. For \(n\equiv8\bmod16\) the four Walsh columns already force
three failed partners per row. Crossing the strict threshold on
that entire residue class requires changing the construction.
In fact each forced correlation has magnitude at least \(2q\), so
\(\|XX^{\mathsf T}-nI\|_F^2\ge4q^2(q-1)n\) for odd \(m\).
For \(q=4\) this puts the matrices above the
[one-entry repair threshold](signed_gram_threshold.md#the-gap-above-a-one-entry-error)
despite their improved pair count.
A [Goethals–Seidel array at the same order](goethals_seidel_pair_probability.md)
keeps half of the Walsh coefficients and reduces the three forced
partners to one. For the separated radix lengths the reduction also
holds at every nonzero displacement, on both axes.

The fixed-\(q\) exponent also limits what changing the lengths and
repetition signs can accomplish. Suppose the library contains at
most \(O((\log M)^d)\) lengths through \(2M\) for some fixed \(d\).
This covers dyadic lengths and lengths \(2^a10^b26^c\). At most
\(O_q((Y(\log M)^d)^q)\) totals \(m\in[M,2M]\) can have all \(q\)
repetition counts at most \(Y\). Set
\(Y=M^{1/q}/(\log M)^{d+1}\). Outside a set of \(o(M)\) totals,
some piece has repetition count \(L>Y\).

For odd \(m\), its multiples of the block length \(b\) run on a
cycle of odd length \(h=m/\gcd(m,b)\), with \(L\le h\). At shift
\(sb\) for \(1\le s<L\), the cyclic repetition autocorrelation is a
sum of \(L-s+\max(0,L-h+s)\) signs. Before the wrap this count
alternates in parity. After it the count is \(2L-h\), always odd.
At least \((L-2)/2\) distinct nonzero shifts therefore have nonzero
autocorrelation for this piece. Its Gram term survives at each
such shift because the Walsh projectors are linearly independent.
Each row of the resulting nonzero Walsh block has a nonzero entry,
since its rows are permutations of the same Walsh transform. Thus,
for almost every odd \(m\), every such construction at \(n=2qm\)
has at least \(n^{1/q-o(1)}\) failed partners per label. This
lower bound concerns only these \(q\) disjoint pieces.

## Computing the exact probability

From the repository root, for dyadic \(q\) with \(2q\mid n\) and
\(m=n/(2q)\ge q\), the following evaluates the exact rational
probability without storing the square. Use \(q=4\) for the bound
on multiples of eight.

~~~python
from theory.code.golay_pair_probability import GolaySignMatrix

matrix = GolaySignMatrix.from_parameters(n // (2 * q), q)
probability = matrix.pair_failure_probability()
~~~

The [evaluator](../code/golay_pair_probability.py) first looks for a
one-copy decomposition using the mixed-length greedy representation
or binary expansion. Otherwise it uses the dyadic places above.
At each possibly nonzero cyclic time difference it takes a Walsh
transform of the \(q\) weighted repetition autocorrelations and
counts its nonzero entries. This includes cancellations when distinct
differences coincide modulo \(m\). All labels have the same count
on either axis, since changing a Walsh label just permutes this
transform. Removing the label itself gives the exact number of
failed partners. At fixed \(q\) the count after choosing the
lengths takes \(O_q(m^{1/q})\) arithmetic operations.
