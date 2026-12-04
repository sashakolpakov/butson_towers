# How many cyclic correlations must survive a failure?

Let \(n=4h\), and put \(u=h\) for odd \(h\) and \(u=h/2\) for even \(h\).
For all sufficiently large \(u\), choose a power of two \(b\) and an integer
\(r\) with
\[
       C\sqrt u\le b\le u/16,\qquad 1\le r\le c b/\sqrt u .
\]
Here \(C\) is a sufficiently large absolute constant and \(c>0\) a
sufficiently small one. We construct a distribution on four-sequence
Goethals–Seidel sign matrices of order \(n\). Every matrix in its support
has the prescribed four-square margin and at most \(O(b+u/b)\)
nonorthogonal partners per row and per column. In a subclass with
positive probability, every matrix is either Hadamard or has at least
\(2(r+1)\) such partners at every row and column.

The subclass is defined by \(r\) congruences modulo a prime \(8u<p<16u\).
More precisely, every vector of residues has probability
\((1+o(1))p^{-r}\), uniformly in the vector and the stated parameters.
The probability here is for the congruences themselves. Orthogonality
requires every nonzero cyclic displacement to have correlation zero.

## Folded moments and the partner count

Write \(v_x\in\{\pm1\}^4\) for the four signs at position \(x\) of a
length-\(u\) word, and define
\[
       T(t)=\sum_{0\le x<u-t}v_x\cdot v_{x+t},\qquad 1\le t<u .
\]
For odd \(h\), the summed periodic correlation at \(t\) is
\(S(t)=T(t)+T(h-t)\). For even \(h=2u\), append
\(Jv_0,\ldots,Jv_{u-1}\), where \(J(a,b,c,d)=(-b,a,-d,c)\).
Then \(S(u)=0\) and \(S(t)=S(h-t)=2T(t)\) for \(1\le t<u\).
The two within-half contributions agree and the two crossing terms
cancel by \(J^T=-J\). In both cases take one representative
\(1\le t<h/2\) from each pair of inverse displacements. The
Goethals–Seidel Gram identity gives exactly two nonorthogonal partners
per label for each representative with \(S(t)\ne0\), on both axes.
[Gram calculation](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group)

Choose \(p\) by Bertrand's postulate and write \(\lambda(t)=t(h-t)\) in
\(\mathbb F_p\). The nodes at the representatives are nonzero and distinct,
since \(\lambda(t)-\lambda(s)=(t-s)(h-t-s)\). Put
\[
       Z_j=\sum_{1\le t<h/2}\lambda(t)^jS(t),\qquad
                        j=6,\ldots,r+5.
\]
In terms of the base word, this is \(\kappa\sum_{x<y}\lambda(y-x)^j
v_x\cdot v_y\), with \(\kappa=1\) for odd \(h\) and \(\kappa=2\) for
even \(h\). If all \(Z_j=0\) and only \(k\le r\) representatives have
nonzero correlations, the first \(k\) equations form a Vandermonde
system on those nodes, with an additional nonzero factor
\(\lambda(t)^6\) in each column. They force every one of those
correlations to vanish modulo \(p\). Each has absolute value at most
\(4h\le8u<p\), so it vanishes as an integer. This proves the stated
alternative once we show that the zero vector of residues occurs.

## Two stretches of independent signs

Use the alternating construction with this value of \(b\). Its first
\(bL\) positions contain an even number \(L\) of alternating copies of
the four-word Golay block \((P,P,Q,Q)\) of length \(b\). Take \(L\) as
large as possible subject to \(u-bL\ge2b+2\). Next put two identical
copies of a four-word block \(C_0\) of length \(b\), followed by the
remaining columns \((H,-H,K,-K)\). The remaining length lies in
\([2,2b+2)\). The four-square margin argument prescribes an even sum
of magnitude at most \(\sqrt u+1\) for each word in \(C_0\).
The completed base sum vector has squared norm \(4u\), and the full
sum vector has squared norm \(4h\). The alternating Golay blocks
contribute only multiples of \(b\) to their own correlation support.
Their cross term with the two copies of \(C_0\) telescopes to two
translates of a polynomial supported on \([1-b,b-1]\), and their
cross term with the final columns is zero. These facts give the
claimed \(O(b+u/b)\) partner bound for every allowed filling.
[Margins, telescoping identity and support count](alternating_bulk_pair_probability.md)

In one word of \(C_0\), take two successive disjoint stretches of
\(2B\) signs each, with \(B=\lfloor b/8\rfloor\). Each adjacent pair
in a stretch is \((\xi,-\xi)\) for an independent uniform sign \(\xi\).
Write \(X_i\) and \(Y_l\) for the orientations in the first and second
stretches, and \(x_i,y_l\) for their left endpoints, so each list of
endpoints advances by two. Both stretches have sum zero. The remaining
\(b-4B\) positions in that word have enough capacity and the correct
parity for the prescribed sum. Fix their signs, the other three
words and the final columns. Each random sign is used again in the
second copy of \(C_0\).

## An interval estimate for independent signs

Write \(e_p(t)=\exp(2\pi i t/p)\). If \(A\in\mathbb F_p[z]\) has
degree \(2\le d<p\), the polynomial form of Weil's estimate gives
\[
       \left|\sum_{z\in\mathbb F_p} e_p(2A(z)+az)\right|
                             \le (d-1)\sqrt p
                  \qquad(a\in\mathbb F_p).
\]
The linear twist preserves the degree. [Cochrane and Pinner, equation (1.3)](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf)

On an interval of \(B\) consecutive residues take a translate of
\(w=(1_I*1_{-I})/M\), where \(I\) is an interval of length
\(M=\lfloor B/2\rfloor\) and convolution is an unnormalized sum.
Its support fits in the interval, \(0\le w\le1\), and \(\sum w=M\).
With \(\widehat w(a)=p^{-1}\sum_z w(z)e_p(-az)\), the unshifted
weight has nonnegative Fourier coefficients and their sum is
\(w(0)=1\). Translation leaves \(\sum_a|\widehat w(a)|=1\).
Fourier expansion thus bounds \(|\sum_z w(z)e_p(2A(z))|\) by
\((d-1)\sqrt p\). For \(B\ge C_1d\sqrt p\) it follows that
\[
  \sum_{z\text{ in the interval}}\sin^2(2\pi A(z)/p)
      \ge \tfrac12\bigl(M-(d-1)\sqrt p\bigr)\gg B.
\]
Consequently, for independent uniform signs \(\xi_z\),
\[
  \left|\mathbb E\,e_p\left(\sum_z\xi_z A(z)\right)\right|
     =\prod_z|\cos(2\pi A(z)/p)|\le e^{-c_1B}.                 \tag{1}
\]
Here \(|\cos t|\le\exp(-\sin^2(t)/2)\). An affine change of variable
with nonzero slope allows the same estimate along either list of
pair endpoints. By our choices of \(C,c\), (1) applies to all degrees
between 2 and \(2(r+5)\) below.

## Fourier coefficients of the folded moments

Take a nonzero linear combination of the \(Z_j\), with highest
index \(j\) and coefficients \(\alpha_l\). Set
\[
      F(t)=\kappa\sum_{l=6}^{j}\alpha_l[t(h-t)]^l .
\]
Consider a position in the first stretch and a later position in the
second, at distance \(t\) inside \(C_0\). In the doubled reserve the
four distances between their copies are \(t,t,b+t,b-t\). Their
combined coefficient is
\[
      G(t)=2F(t)+F(b+t)+F(b-t).
\]
The degree of \(G\) is \(2j\), with leading coefficient
\(4\kappa(-1)^j\alpha_j\). Thus the coefficient multiplying
\(X_iY_l\) is \(D(y_l-x_i)\), where
\[
      D(t)=2G(t)-G(t+1)-G(t-1),\qquad d=\deg D=2j-2 .
\]
The leading coefficient is nonzero since \(2j<p\). All other terms
of this Fourier phase depend on \(X\) alone, on \(Y\) alone, or are
constant. Denote them by \(A(X),B_0(Y)\) and a constant, respectively.

Let \(\phi(\alpha)=\mathbb E e_p(\sum_l\alpha_lZ_l)\).
Apply Cauchy–Schwarz in \(X\) to the inner expectation over \(Y\).
Use an independent copy \(Y'\) to expand the square. The phase
\(A(X)\) disappears, and the factor from
\(B_0(Y)-B_0(Y')\) has modulus one. Hence
\[
  |\phi(\alpha)|^2\le
   \mathbb E_{Y,Y'}\left|\mathbb E_X e_p\left(\sum_i X_i R(x_i)\right)\right|,
  \qquad R(x)=\sum_l(Y_l-Y'_l)D(y_l-x).                        \tag{2}
\]
For \(\deg R\ge2\), (1) makes the inner absolute value at most
\(e^{-c_1B}\). If \(\deg R\le1\), the coefficients of
\(x^d,x^{d-1},\ldots,x^2\) vanish. Successively expanding the
translates of \(D\) shows that
\[
       \sum_l(Y_l-Y'_l)y_l^k=0,\qquad 0\le k\le d-2 .           \tag{3}
\]
Indeed at step \(k\) the coefficient of the new moment is the
leading coefficient of \(D\) times \((-1)^{d-k}\binom dk\), and
all other terms use earlier moments. The coefficient is a unit as
\(d<p\).

There are \(K=d-1=2j-3\) equations in (3). Character orthogonality
expresses their joint probability as
\[
   p^{-K}\sum_{\deg U<K}
            \left|\mathbb E_Y e_p\left(\sum_lY_l U(y_l)\right)\right|^2 .
\]
The sum is over all coefficient vectors, including the zero
polynomial. At most \(p^2\) have degree at most one. For every
other polynomial use (1). The probability of (3) is therefore
at most \(p^{2-K}+e^{-2c_1B}\). Equation (2) gives the uniform bound
\[
                 |\phi(\alpha)|\le p^{-j+5/2}+O(e^{-c_2B})
\]
for an absolute \(c_2>0\). There are at most \(p^{j-5}\) tests of
highest index \(j\). Summing their contributions gives
\[
           \sum_{\alpha\ne0}|\phi(\alpha)|
                         \ll r p^{-5/2}+p^r e^{-c_2B}=o(1).
\]
The last term tends to zero uniformly because
\(B\gg(r+5)\sqrt p\). Fourier inversion now gives the stated
relative error for every residue vector, including zero.

## Size of the gap

Taking \(b\asymp u/\log u\) and \(r\asymp\sqrt u/\log u\), with a
sufficiently small constant for \(r\), gives a diverging lower bound
on the number of partners at a failure while the proportion of
nonorthogonal partners is \(O(1/\log u)\). Taking \(b\) to be a small
fixed fraction of \(u\), up to dyadic rounding, permits
\(r\asymp\sqrt u\). For the first choice the proportion tends to
zero, while the second choice gives the larger gap.

The stopping rule applies to any law on the full class of cyclic
four-sequence arrays with the stated margins and zero weighted sums.
If \(D_*\) is the number of failed partners of a row, then
\(\Pr(H)\ge1-\mathbb E[D_*]/(2(r+1))\). The congruences depend only
on the order, the chosen prime and \(r\). Every exact cyclic
four-sequence solution passes them. With \(r\asymp\sqrt n\), a law
on this class with pair-failure probability \(o(n^{-1/2})\) would
therefore give success probability tending to one.

The alternating construction proves feasibility. It also has a
[forced nonzero correlation at displacement five times the Golay
length](alternating_bulk_pair_probability.md#a-surviving-displacement-and-full-rank),
independent of the signs in the two stretches. Conditioning its
outputs on zero weighted sums consequently gives success probability
zero. Establishing the small expected count for another law on the
full class remains open.

## Independent random linear checks

A different choice of equations gives a larger gap. Keep the same prime,
reserve length and exact margins. Let \(N=\lfloor(h-1)/2\rfloor\) and
write \(s=(S(t))_{1\le t<h/2}\in\mathbb F_p^N\). Because
\(|S(t)|<p\), its support is exactly the set of representatives with
nonzero integer correlation. Choose a matrix \(A\) with independent
uniform entries in \(\mathbb F_p\), having \(m\asymp b/\log u\) rows
and \(N\) columns. With probability tending to one, \(As=0\) admits
exponentially many projectively distinct attainable nonzero vectors,
while every nonzero vector in its kernel has weight greater than
\(\lfloor m/3\rfloor\). Here the probability is over the choice of checks.

To count attainable vectors, place \(B_1=\lfloor b/32\rfloor\) independently
oriented adjacent pairs at \(x_i=2i\), \(0\le i<B_1\), in one word of
\(C_0\). Place one more adjacent pair with orientation \(\eta=\pm1\)
at \(y=\lfloor b/3\rfloor\). Their total sum is zero, so fix the
remaining signs to realize the prescribed margins. Write \(s(X,\eta)\)
for the folded correlation vector, where \(X_i=\pm1\) are the first
orientations. In \(s(X,+)-s(X,-)\) the dependence on \(X\) is linear.
The distances near \(y-x_i\) lie in
\([y-2B_1,y+1]\), disjoint from the other mixed distances near
\(b-(y-x_i)\) and \(b+(y-x_i)\). All three ranges lie below
\(h/2\) since \(b\le u/16\), so cyclic folding cannot identify them.
In the first range, subtracting a fixed vector leaves the coefficients of
\[
     4\kappa(2-z-z^{-1})\sum_{i=0}^{B_1-1} X_i z^{y-x_i}.
\]
The factor four comes from flipping the marked pair and the two
within-copy interactions. Multiplication by the displayed Laurent
polynomial is injective over \(\mathbb F_p\). Since the \(y-x_i\) are
distinct, the difference vector determines \(X\). If \(M\) is the
number of distinct attainable vectors modulo \(p\), then
\(M^2\ge2^{B_1}\), as every difference comes from an ordered pair.
At least \(L=(M-1)/(p-1)\) distinct nonzero lines are therefore
represented.

Take \(m=\lfloor B_1\log2/(8\log p)\rfloor\). A represented line lies
in \(\ker A\) with probability \(p^{-m}\). Two distinct lines have
independent indicators since their generators are linearly independent
and the rows of \(A\) are independent. Thus the count of represented
lines in the kernel has mean \(\mu\ge Lp^{-m}\) and variance at most
\(\mu\). The bounds on \(M,m\) give \(\mu\ge\exp(c_3b)\) for an
absolute \(c_3>0\) and all large \(u\). Chebyshev's inequality puts
at least \(\mu/2\) such lines in the kernel with probability tending
to one.

Independently of the counting argument, the number of nonzero ambient
vectors of weight at most \(k=\lfloor m/3\rfloor\) is at most
\(\sum_{i=1}^k\binom Ni(p-1)^i\le 2p^{2k}\), since \(N<p\).
A union bound gives probability at most \(2p^{2k-m}=o(1)\) that any
of them lies in the kernel. The two conclusions consequently hold for
the same checks. Every failed matrix passing them has at least
\(2(k+1)\) nonorthogonal partners at each label. The attainable
vectors counted above still give at most \(O(b+u/b)=O(b)\) partners,
so the proven upper bound is within a factor \(O(\log n)\) of this
failure threshold. Every represented nonzero line counted above comes
from a failed matrix. Testing its correlations supplies no repair.

### On a prescribed set of displacements

There is a constant-factor comparison if the allowed displacements are
also prescribed. Let \(\mathcal D\) be the possible representatives
from the alternating construction: take the multiples of \(b\) below
\(bL\), the terminal interval and the second cross interval from (1)
of the [support calculation](alternating_bulk_pair_probability.md),
and fold these under inversion in the cycle as appropriate. Then
\(|\mathcal D|\le C_4 b\) for \(b\ge C\sqrt u\). Require all
correlations outside \(\mathcal D\) to vanish. For a nonzero integer
vector \(s\) on \(\mathcal D\), divide by the largest power of three
that divides all its entries, and reduce modulo three. Denote the
result by \(v(s)\), and set \(v(0)=0\). This normalization ensures
that every nonzero integer defect has nonzero image and that
\(\operatorname{supp} v(s)\subseteq\operatorname{supp}s\).

Choose \(m=\lfloor B_1\log 2/(8\log3)\rfloor\) independent random
linear equations over \(\mathbb F_3\) on \(v(s)\). With probability
tending to one, every failed array satisfying the support restriction
and the equations has at least \(c_4 b\) failed partners per label,
while exponentially many distinct attainable defects pass. To see the
second assertion, the same adjacent-pair difference polynomial is
injective over \(\mathbb F_3\), since \(4\kappa\ne0\) there. The
[interior displacements](alternating_bulk_pair_probability.md#a-surviving-displacement-and-full-rank)
\(5b\) and \(6b\) have correlation magnitudes \(4\kappa b(L-5)\)
and \(4\kappa b(L-6)\). These displacements are representatives as
\(u\ge16b\). At least one magnitude is prime to three, so every
constructed vector is already primitive at three. Its ordinary ternary
reduction is therefore precisely the vector used in the checks.
There are at least \(2^{B_1/2}\) distinct images and at least
\((2^{B_1/2}-1)/2\) represented lines. The same pairwise-independence
calculation proves the assertion about attainable defects.

For the first assertion, the number of nonzero ternary vectors of
weight at most \(k=\lfloor\delta b\rfloor\) is bounded by
\(\sum_{i=1}^k\binom{|\mathcal D|}{i}2^i\le
 (k+1)(2eC_4 b/k)^k\) for small fixed \(\delta>0\).
Choosing \(\delta\) sufficiently small makes this \(o(3^m)\).
The union bound then excludes every such vector from the kernel with
probability tending to one. Each surviving nonzero ternary coordinate
gives two failed partners in the ordinary sign square.

Thus at \(b\asymp\sqrt n\) the failure threshold and the available
upper bound in this restricted class are both of order \(n^{-1/2}\)
as pair probabilities. This scale agreement does not decide their
strict inequality: all arrays constructed above still fail. The
restriction on displacements and the normalized checks are essential
to this comparison. The unrestricted pair criterion is unchanged.
