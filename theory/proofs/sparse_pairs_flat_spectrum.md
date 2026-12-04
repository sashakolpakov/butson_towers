# Sparse Gram matrices with all singular values near the Hadamard scale

At every sufficiently large order \(n=4h\) one can choose a real sign
matrix \(X\) with both of the following properties. Each row and each
column has \(O(\sqrt n)\) nonorthogonal partners. Uniformly over all
singular values,
\[
                     s_j(X)=(1+o(1))\sqrt n .
\]
Thus the same matrix has random-pair failure probability
\(p_n=O(n^{-1/2})\) and condition number \(1+o(1)\). The earlier
[block construction](sparse_gram_blocks.md) gives a stronger bound on
the pair probability alone. Here the singular-value estimate rules out
the large spectral error of the [alternating blocks](alternating_bulk_pair_probability.md).

There is also an exact test for whether this construction reaches
\(p_n<1/(n-1)\). It exposes an obstruction even among the multiples
of eight. The probability calculations below concern a binary tail
chosen at random. The matrix in the spectral estimate uses a chosen tail.

## Construction at a prescribed order

Let \(b\) be the largest power of two at most \(\sqrt h\), and write
\(h=bL+W\), with \(0\le W<b\). Take a binary Golay pair \(P,Q\) of
length \(b\). For real polynomials write \(V^*(z)=V(z^{-1})\),
and \(\widetilde V=z^{b-1}V^*\) for reversal of a length-\(b\) word.
Set \(U=(P+Q)/2,\ V=(P-Q)/2\), and form
\[
 T(z)=\begin{pmatrix}U&V\\-\widetilde V&\widetilde U\end{pmatrix}.
\]
With transpose included in the matrix star, \(T^*T=bI_2\) since
\(U^*U+V^*V=b\) and the off-diagonal terms cancel. Each row of each
coefficient matrix contains a single sign. For any two sign words \(A,D\)
of length \(L\), the entries \(F,G\) of \(T(z)(A(z^b),D(z^b))^T\)
are therefore full sign words of length \(bL\). Choose two more sign
words \(H,K\) of length \(W\), using zero polynomials if \(W=0\).
Concatenate the four-word columns
\[
                  (F,F,G,G)^T,\qquad (H,-H,K,-K)^T .
\]
Their two coordinate planes are perpendicular, including at displacements
that cross the join. The sum of the four squared Fourier magnitudes is
\[
 S(z)=2b\bigl(|A(z^b)|^2+|D(z^b)|^2\bigr)
                         +2\bigl(|H(z)|^2+|K(z)|^2\bigr),\quad |z|=1. \tag{1}
\]
Use the four words in the cyclic Goethals–Seidel array of order \(4h\).
Both Gram matrices have four equal circulant diagonal blocks and zero
off-diagonal blocks. The eigenvalues of each block are \(S(z)\) at
\(z^h=1\). Each nonzero cyclic displacement with nonzero correlation
gives one failed partner per label on either axis.
[Array and Gram identity](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group)

Before folding modulo \(h\), the only possible positive displacements
in (1) are \(bt\), \(1\le t<L\), and \(s\), \(1\le s<W\).
The degree on either axis is at most
\(2(L-1)+2\max(W-1,0)=O(\sqrt h)\) for every choice of the four words.

## Controlling every singular value

There is a Golay length \(B\le L\) with \(L-B=o(L)\) uniformly as
\(L\) tends to infinity. Indeed all \(2^a10^c\) for nonnegative \(a,c\)
are Golay lengths. The irrational rotation by \(\log_2 10\) has, for
any \(\epsilon>0\), a finite initial segment with all circular gaps
less than \(\epsilon\). Choose \(c\) in that segment so that the
fractional part of \(\log_2 L-c\log_2 10\) lies in \([0,\epsilon)\).
Its integer part \(a\) is nonnegative for all sufficiently large \(L\).
Then \(2^{-\epsilon}L<B\le L\). [Turyn's construction](https://doi.org/10.1016/0097-3165(74)90056-9)

Begin \(A,D\) with a Golay pair of length \(B\) and append sign
polynomials of length \(r=L-B\) having supremum norm \(O(\sqrt r)\)
on the unit circle. Such a polynomial at any positive length \(r\)
is a Rudin–Shapiro prefix. Choose \(H,K\) by the same rule at length
\(W\). The two-component vector of the Golay pair has norm exactly
\(\sqrt{2B}\) at every angle. Expanding its squared norm after the
tails are appended gives \(2L+O(\sqrt{Lr}+r)\), uniformly in the
angle. The last term of (1) is \(O(W)\). As \(n=4(bL+W)\),
\[
            \sup_{|z|=1}|S(z)/n-1|
              =O\!\left(\sqrt{r/L}+W/h\right)=o(1).
\]
Taking square roots at the \(h\)-th roots of unity proves the
singular-value assertion. [Balister's bound for prefixes](https://arxiv.org/abs/1909.08777)

## The exact remaining equations

For two words of length \(m\), write \(C_t\) for their summed
aperiodic autocorrelation at \(t\), and let \(N_m\) count the positive
lags \(1\le t<m\) where \(C_t\ne0\). If \(0<W<b\), every possible
positive displacement above gives two distinct cyclic displacements,
and all of these are disjoint. Two long displacements cannot sum to
\(h\) because \(b\nmid h\). A long and a short one have sum at most
\(b(L-1)+W-1<h\), and two short ones have sum less than \(h\).
Consequently each output satisfies the identity
\[
                (n-1)p(X)=2N_L(A,D)+2N_W(H,K).                 \tag{2}
\]
In particular an exact output requires and suffices that both pairs be
aperiodically complementary. If \(W=0\), evaluation at \(z^h=1\) in
(1) instead requires periodic complementarity of \(A,D\) at length \(L\).

For a binary pair of odd length \(m>1\), \(C_t+C_{m-t}\equiv2m\bmod4\)
because in each cyclic word a shift has an even number of sign changes.
At least one lag in each inverse pair survives, so \(N_m\ge(m-1)/2\).
There is a second obstruction for even lengths. Evaluating an exact
pair at \(1\) gives \(x^2+y^2=2m\) for two signed sums \(x,y\)
of the same parity. Hence \(m=((x+y)/2)^2+((x-y)/2)^2\).
A sum of two squares cannot have odd part \(3\bmod4\). For even
sums with two odd summands squared the odd part is \(1\bmod4\),
by reduction modulo eight. With two even entries remove their common
factor of two, and with entries of opposite parity reduce modulo four.

In particular fix \(v\ge0\) and take \(2^v\Vert h\) with
\(h/2^v\equiv3\bmod4\). For all sufficiently large \(h\) in this
range \(2^{v+2}\mid b\), so \(W\) is positive and has the same
2-adic valuation and odd part modulo four as \(h\). Equation (2)
rules out success for every choice of words. This includes
\(n\equiv24\bmod32\). The restriction concerns this construction.

The pair bound itself is sharp in order of magnitude here, even when
one restricts the order to any fixed 2-adic valuation. On each interval
\([b^2,4b^2)\) the chosen radix is \(b\). Consecutive subintervals of
length \(b\) alternate between even and odd values of \(L\). Once
\(2^{v+1}\mid b\), every such subinterval contains the same number
of \(h\) with \(2^v\Vert h\), and all have \(W>0\). On those with odd
\(L\), (2) gives \((n-1)p(X)\ge L-1\asymp\sqrt n\) for every output.
The number \(3b\) of subintervals in a full interval is even. Truncating
at any upper limit \(x\) changes the difference between the two counts
by \(O(\sqrt x)\). Thus within each fixed valuation layer a set of
relative density one half has \(p(X)\asymp n^{-1/2}\), regardless of
how the words are sampled, including the choices with flat spectrum.

## A restriction that persists when displacements overlap

There is a stronger explanation for the excluded orders. It applies
to *any* four cyclic sign words, with arbitrary positions for their
signs. Denote their sums by \(s_1,\ldots,s_4\). These all have the
parity of \(h\), so the following two integers are sums of two squares:
\[
 E_+=\left(\frac{s_1+s_2}{2}\right)^2+
     \left(\frac{s_3+s_4}{2}\right)^2,\qquad
 E_-=\left(\frac{s_1-s_2}{2}\right)^2+
     \left(\frac{s_3-s_4}{2}\right)^2 .
\]
An exact Goethals–Seidel array requires \(\sum s_i^2=4h\) at
frequency zero, hence \(E_++E_-=2h\). Write \(h=2^v u\) with
\(u\equiv3\bmod4\). Then \(E_+,E_-\) are both positive and their
2-adic valuations, in either order, must be
\[
                       (v,v)\quad\hbox{or}\quad(v+1,v+2).       \tag{4}
\]
Indeed \(2h\) itself has odd part \(3\bmod4\), so neither norm can
be zero. Each norm has odd part \(1\bmod4\). If their valuations
are both \(a\), the sum has valuation \(a+1\), giving \(a=v\).
If their valuations differ, the lower one is \(v+1\). The higher
one must be exactly one larger, since a difference of two or more
would give the sum odd part \(1\bmod4\).

For (1), \(E_+=F(1)^2+G(1)^2=b(A(1)^2+D(1)^2)\). Consequently
\(2^{v+3}\mid b\) rules out a Hadamard output on this entire range,
even if one changes the lengths to allow overlapping displacements or
reorders the four words in ways that preserve their sums. The same test
applies after any pairing or sign changes of the four words. It locates
an obstruction in the four sums before any other correlation is tested.

## What random signs do to the pair count

Take \(W>0\) and choose \(H,K\) as independent uniform sign words.
At a positive lag \(t<W\) the edges \(i\longleftrightarrow i+t\)
form disjoint paths. On a forest the edge products of independent
fair vertex signs are independent fair signs, as one can recover all
vertex signs from the edge products and one initial sign per tree.
Thus \(C_t\) is the sum of \(2(W-t)\) independent signs. By linearity
of expectation the contribution of the tail alone to
\((n-1)p_n\) is exactly
\[
 2\mathbb E N_W
 =2\sum_{s=1}^{W-1}\left(1-\binom{2s}{s}4^{-s}\right)
 =2W\left(1-2\binom{2W}{W}4^{-W}\right).                     \tag{3}
\]
The last identity follows by telescoping
\(2(s+1)c_{s+1}-2sc_s=c_s\) for \(c_s=\binom{2s}{s}4^{-s}\).
The right side is \(2W-4\sqrt{W/\pi}+O(W^{-1/2})\). It is a
lower bound on expected degree regardless of the coarse pair.

One can also sample uniformly conditional on a necessary symmetry of
an even-length Golay pair. Put \(d_i=H_iK_i\). If \(C_{W-j}=0\),
the product of its \(2j\) sign terms is \((-1)^j\). That product is
\(\prod_{i<j}d_i\prod_{i\ge W-j}d_i\). Dividing consecutive identities,
starting with the empty product, gives \(d_i=-d_{W-1-i}\) for
\(0\le i<W/2\). To impose these conditions sample \(H\) uniformly,
choose the first half of \(d\) independently, reflect it with a sign
change, and set \(K_i=d_iH_i\).

At lag \(t\) only edges with equal endpoint \(d\)'s contribute, and
each contributes \(2H_iH_{i+t}\). Reflection swaps paths of the
lag-\(t\) forest or reverses a path. A fixed edge is inactive.
Identifying reflected edges and deleting the fixed edge leaves a union
of paths, with \(M=\lfloor(W-t)/2\rfloor\) edges. Choose one \(d\)
per reflected vertex pair. Each edge activation tests the product of
two of these independent signs against a fixed sign, so the forest
argument makes the activations independent. If \(J\) is the number
activated, then \(J\) has law \({\rm Binomial}(M,1/2)\).
Conditioned on \(d\), the \(2J\) active edges in the original forest
still have independent \(H\)-products. Thus
\[
             \Pr(C_t=0)=a_M:=2^{-M}\sum_{j=0}^M\binom Mj c_j.
\]
For \(M\ge1\), Stirling's formula gives
\(a_M=\sqrt{2/(\pi M)}+O(M^{-3/2})\). To see the error, restrict
\(J\) to \([M/4,3M/4]\), whose complement has exponentially small
probability. Taylor expand \(J^{-1/2}\) around its mean \(M/2\)
and use \({\rm Var}(J)=M/4\).
Summing over positive lags, including \(a_0=1\), yields
\[
   \mathbb E\,\#\{1\le t<W:C_t=0\}=4\sqrt{W/\pi}+O(1).
\]
The reversal condition doubles the leading number of canceled lags.
The expected number of failed lags is still \(W-O(\sqrt W)\).
The gap between this law and the [strict pair threshold](gram_pair_threshold.md)
persists even if the long block is exactly complementary.
