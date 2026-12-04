# Four-phase pairs with few nonzero correlations at every length

For every positive integer \(M\) there are two words \(A,D\) of length
\(M\) over \(\{1,-1,i,-i\}\) such that \(\Phi_{A,D}=A^*A+D^*D\)
has nonzero coefficients at only \(O(\sqrt M)\) positive lags.
For all sufficiently large \(M\) they can be chosen with \(\Phi_{A,D}(1)=2M\)
and no common root of unity. The star conjugates coefficients
and replaces \(z\) by \(z^{-1}\). It also transposes vectors and matrices.
The estimate includes all odd lengths, where the
[binary lower bound](even_pair_repetition.md) is \((M-1)/2\).

Consequently, at every sufficiently large multiple of eight there is
a nonsingular real sign square of order \(n\) with \(p_r,p_c=O(n^{-3/4})\).
All distinct labels with the same cyclic time index are orthogonal on
both axes, and all Gram eigenvalues at frequency zero equal \(n\). The other failures are counted by a single specified sum
of correlation polynomials.

## A quarter turn at the end of the block

For large \(M\) choose the largest dyadic \(b\le\sqrt M\). Let
\(g=(P,Q)^{\mathsf T}\) be a binary Golay pair of length \(b\).
Thus \(g^*g=2b\). With \(\widetilde P=z^{b-1}P(z^{-1})\), the binary
vector \(h=(-\widetilde Q,\widetilde P)^{\mathsf T}\) has \(g^*h=0\).
[Golay doubling and the mate](even_pair_repetition.md#a-tail-that-cancels-the-repeated-block)

Use \(R=\mathbb Z[i][z]/(z^b-i)\), where wrapping a coefficient past
the last tap multiplies it by \(i\). In \(R^2\) the vector
\[
                       K=(h-zh)/(1+i)
\]
is integral. At interior positions the numerator is a difference of two
real signs. At position zero it is a real sign minus \(i\) times a
real sign. Hence each component of \(K\) reduces modulo \(1+i\) to the
indicator of position zero. Also \(g^*K=0\) in \(R\), since \(g^*h=0\)
and \(R\) is free over \(\mathbb Z[i]\).

Let \(L\) be the largest multiple of four with \(W=M-bL\ge28b\).
Then \(28b\le W<32b\) and \(L>0\) for sufficiently large \(M\).
In the length-\(W\) tail reserve the first \(26b\) positions in thirteen
groups of length \(2b\). In each group the second block of length \(b\) is
\(i\) times the first. Its polynomial is a monomial times
\((1+i z^b)V\), which vanishes in \(R^2\). These groups will set the
two word sums and give freedom to avoid roots of unity.

For residue \(j\bmod b\), let \(d_j\) count the remaining positions
of \(F\) with that residue. Each \(d_j\ge2\). These positions are
consecutive, so the residues where \(d_j\) is odd form one cyclic
interval \(I\), allowing the empty interval and the whole cycle. In ordinary residue order it is
a prefix or a suffix. If
its start is \(a\) and its length is \(r\), take
\[
       T=\sum_{t=0}^{r-1}z^{a+t}K
         = z^a\frac{1-z^r}{1+i}h\qquad\text{in }R^2 .
\]
In both components \(T\bmod(1+i)\) is the indicator of \(I\).
Each coordinate of \(T\) satisfies \(|\Re T_j|+|\Im T_j|\le2\)
because, up to a unit, it is the difference of two fourth roots
divided by \(1+i\). This also holds when \(r=b\).

A Gaussian integer \(x+iy\) is a sum of \(d\) fourth roots whenever
\(|x|+|y|\le d\) and \(x+y\equiv d\bmod2\). Use \(|x|+|y|\) unit
steps for its coordinates and fill the remaining positions in opposite
pairs. Reduction modulo \(1+i\) records exactly this parity. Realize
each component of \(T_j\) by \(d_j\) units, undoing the wrap factor
\(i^t\) when assigning a unit to position \(j+tb\). This gives a tail
of fourth roots with \(F=T\) in \(R^2\).

## Support of the full correlation

Set \(S_L(w)=\sum_{j=0}^{L-1}(-iw)^j\), and form
\[
                    (A,D)^{\mathsf T}=g S_L(z^b)+z^{bL}F .
\]
The two summands occupy disjoint consecutive positions and every entry
is a fourth root. The first norm is \(2bS_L(z^b)^*S_L(z^b)\), supported
at multiples of \(b\). The tail norm uses only lags of absolute value
less than \(W\). Since \(g^*F=0\) in \(R\), in the Laurent polynomial
ring write \(g^*F=(z^b-i)J\). Unless \(J=0\), its support is contained
in \([1-b,W-1-b]\) by comparison of the extreme coefficients. As
\(4\mid L\), the forward cross term simplifies to
\[
                z^{bL}S_L(z^b)^* g^*F=(z^{b(L+1)}-z^b)J .
\]
It and its adjoint thus occupy at most four intervals of length
\(O(W+b)\). The total number of nonzero positive lags is
\(O(L+W+b)=O(\sqrt M)\).

## The sums and the roots of unity

The core has sum zero because \(4\mid L\). Write \(S_0,S_1\) for
the physical sums of the unreserved tail entries. Each has Gaussian
integer \(\ell^1\) norm at most \(6b\). We need their parities modulo
\(2\mathbb Z[i]\), which distinguishes the two possible unit classes.

The sum of the chosen representatives of the coefficients of either
component of \(K\) is \((1-i)h_{b-1}/(1+i)\equiv i\bmod2\), with
\(h_{b-1}\) the final sign of that component. For a shift by \(j<b\),
any coefficient that wraps was at a nonzero position of \(K\), hence
divisible by \(1+i\). The wrap changes that coefficient by a multiple
of two. Taking the interval of shifts without wrapping its indices
past \(b-1\) gives sum \(ri\bmod 2\) in both components of \(T\).
Undoing a wrap an odd number of times when placing a unit in the
physical tail changes its residue modulo two by \(1+i\), irrespective
of the unit. An even number of wraps leaves it unchanged modulo two.
The unreserved tail starts at a multiple of \(2b\). When \(M\) is
even, \(r\) is even and the number of positions with an odd number
of wraps is even, since complete blocks and the last partial block
all have even length. Thus both physical sums belong to \(2\mathbb Z[i]\).
For odd \(M\) each physical sum has one odd coordinate and one even
coordinate.

Choose Gaussian integers \(a,d\) with \(|a|^2+|d|^2=2M\),
congruent coordinatewise to \(S_0,S_1\bmod2\). For even \(M\),
double the four coordinates of a four-square representation of \(M/2\).
For odd \(M\), exactly two coordinates in any four-square representation
of \(2M\) are odd. Permute them into the required positions.
Both targets have \(\ell^1\) norm at most \(2\sqrt M<4b\).

Use twelve reserved groups for the prescribed sums. Their aggregate
contribution to either component is \((1+i)\) times a sum of \(12b\)
units. For a required correction \(\delta\) the quotient
\(\delta/(1+i)\) has even coordinate sum since \(\delta\in2\mathbb Z[i]\),
and its \(\ell^1\) norm is at most \(10b\). It is realizable by
\(12b\) units. This makes the sums equal \(a,d\).

In the first reserved group take the first block in each component
to be \((1-z)E(z^2)\) with \(b/2\) independent uniform fourth roots
as coefficients of \(E\), using independent draws in the two components.
The whole group has zero sum and remains zero in the quotient.
At \(\zeta^b=i\), the core has value \(L g(\zeta)\) and the tail is
perpendicular to it. At \(\zeta=1\) the prescribed sums cannot both
vanish. At any other root of unity the free contribution is a
nonzero scalar times \(E(\zeta^2)\).

Write \(e=[\mathbb Q(i,\zeta^2):\mathbb Q(i)]\). Conditioning on
the remaining coefficients, at most one choice of the first
\(\min(e,b/2)\) fourth roots gives any specified value. This follows
from linear independence of the first powers over \(\mathbb Q(i)\).
The common-zero probability at this root is at most
\(16^{-\min(e,b/2)}\). Count conjugacy classes over \(\mathbb Q(i)\),
since the coefficients lie in this field. Each class of \(\theta=\zeta^2\)
has at most two classes of square roots. There are four possibilities
for \(\theta\) of degree one. At degree two its order is one of
\(3,6,8,12\), giving six classes. In general if \(\theta\) has order
\(j\) then \(\varphi(j)\le2e\) and \(j\le2\varphi(j)^2\le8e^2\).
The elementary totient inequality follows by multiplication over prime
powers. Each order gives at most two classes of \(\theta\), by the
cyclotomic degree formula. Up to \(e=b/2\) the union bound is at most
\[
         8/16+12/16^2+32\sum_{e\ge3} e^2 16^{-e}<0.64 .
\]
At a zero, the order \(k\) of \(\zeta\) itself satisfies
\(\varphi(k)\le 2(M-1)\). Thus larger degrees add at most
\(16M^2 16^{-b/2}=o(1)\). Some choice avoids every common root of unity.
At bounded lengths below the construction threshold, any two words
satisfy the support estimate after enlarging the absolute constant.

## A real matrix with orthogonal time fibers

Write \(n=8m\). Let \(c\) be the largest dyadic integer at most
\(\sqrt m\) and put \(U=\lfloor m/c\rfloor-1\), \(V=m-cU\).
Both lengths are comparable to \(\sqrt m\). Use the pairs constructed
above at both lengths, calling their norm polynomials \(\Phi_1,\Phi_2\).
Apply the two-row dyadic Golay filter \(T_c(z^U)\) to the first pair
as a column vector, giving words \(F,G\). Each filter tap has a
single sign in each row. At position \(jU+t\) it selects and signs one
entry of the input at position \(t\), so the output words have length
\(cU\) and still have fourth-root entries. The filter identity is
\(T_c^*T_c=cI_2\). [Filter and exact matrix identity](even_pair_repetition.md#a-walsh-channel-with-a-binary-pair-as-its-repetition-pattern)

Use \((F,F,G,G)\) on the first \(cU\) taps of four words and
\((H,-H,K,-K)\) on the last \(V\), with \(H,K\) the second pair.
The two coordinate planes are perpendicular. Hence their total norm
is exactly \(2(c\Phi_1+\Phi_2)\). Its positive nonzero lags belong
to a union of size \(O(\sqrt U+\sqrt V)=O(m^{1/4})\) and all these
lags are smaller than \(m/2\) for sufficiently large \(m\).

For each fourth-root word \(f\) take the real block
\(\rho((1+i)\operatorname{circ}(f))\), where \(\rho(a+ib)\)
replaces each entry by the real block with rows \((a,-b),(b,a)\),
up to a common reordering of the real and imaginary coordinates.
All its entries are signs. The four blocks in the
[real Goethals–Seidel array](quaternary_pair_probability.md#the-ordinary-matrix-and-its-exact-pair-count)
give a sign matrix of order \(8m\). Its two Grams have equal diagonal
blocks from the realification of the scalar circulant with polynomial
\(4(c\Phi_1+\Phi_2)\), and zero off-block entries. The coefficient
at zero is real and equals \(8m\). Thus at any fixed time the eight
labels are mutually orthogonal. The value at frequency zero also
equals \(8m\), by the prescribed word sums. Every nonzero positive lag
contributes at most four partners per label, accounting for the two
directions and real coordinates. This proves \(p_r,p_c=O(n^{-3/4})\).
At every \(m\)-th root of unity the two norms are positive, giving
nonsingularity.

Exactness here amounts to \(c[z^t]\Phi_1=-[z^t]\Phi_2\) at all
positive lags. In fact some large correlations of this particular
construction cannot be repaired by varying its short tails. For
\(L/3\le j\le L/2\) in the length-\(U\) pair construction, the lag
\(bj\) is separated from every tail or cross interval for large
\(U\), since \(W=O(\sqrt U)\) and \(bL\sim U\). Its coefficient
comes solely from the repeated core, with magnitude
\(2b(L-j)\gg U\). After multiplication by \(c\), it dominates
every coefficient of \(\Phi_2\), bounded by \(2V=O(\sqrt m)\).
There are \(\gg L\asymp m^{1/4}\) such positive lags. In this
construction the pair probabilities are therefore \(\Theta(n^{-3/4})\).

## Distance from an orthogonal matrix

There is also an obstruction to repairing this square by changing a
small fraction of its entries. Write \(\|X\|_*\) for the sum of its
singular values. Uniformly over the permitted tails,
\[
                \frac{\|X\|_*}{n^{3/2}}=O(n^{-1/8}\log n).
\]
Consequently any Hadamard matrix of the same order, if one exists,
differs from \(X\) in \((1/2+O(n^{-1/8}\log n))n^2\) entries.

Each frequency contributes eight singular values
\(2\sqrt{c\Phi_1(\zeta)+\Phi_2(\zeta)}\).
Let the average be over \(\zeta^m=1\), and use \(b,L,W\) from the
length-\(U\) construction. Discrete Parseval gives mean square
\(2W\) for the Euclidean norm of its two-component tail,
and mean \(2V\) for \(\Phi_2\). By the triangle inequality the mean
singular value is at most
\[
  2\sqrt{2bc}\,\mathbb E|S_L(\zeta^b)|
                  +2\sqrt{2cW}+2\sqrt{2V}.
\]
The points \(\zeta^b\) form a uniform grid of size
\(D=m/\gcd(m,b)\gg L\). At angular distance \(u\in[0,\pi]\)
from \(i\), the geometric sum has modulus at most
\(\min(L,\pi/u)\), with the bound \(L\) at zero. At most a
constant number of grid points lie in each distance interval of
width \(2\pi/D\). Summing the bound outwards from the pole gives
\(O(1+\log L+L/D)\) for the grid mean. Since \(bc,cW=O(m^{3/4})\)
and \(V=O(m^{1/2})\), division by \(\sqrt n\) proves the estimate.
For any sign Hadamard matrix \(H\), the matrix \(H/\sqrt n\) is
orthogonal, so \(|\langle X,H\rangle|\le\sqrt n\|X\|_*\).
The number of entries that differ is
\((n^2-\langle X,H\rangle)/2\), as claimed.
