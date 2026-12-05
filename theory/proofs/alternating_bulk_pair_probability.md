# Sparse correlations and exact sequence sums at every large multiple of four

For every sufficiently large multiple of four \(n\), there are four
sign sequences of length \(h=n/4\) with sums \(\sigma_i^{\rm full}\)
such that
\[
 \sum_{i=1}^4(\sigma_i^{\rm full})^2=4h,\qquad
 \sum_{i=1}^4\sum_{j\in C_h} f_i(j)f_i(j+h/2)=0
                                      \quad\text{when \(h\) is even}.
\]
In the resulting Goethals–Seidel sign matrix, every row and every
column has \(O(\sqrt n)\) partners with nonzero inner product. The
failure probability for a uniform pair on either axis is therefore
\(O(n^{-1/2})\). The construction places two identical blocks next
to a string of alternating Golay blocks. Their cross-correlations
cancel except near the two ends of the string.

## Prescribing four sequence sums

We first build four words of length \(u\). We will take \(u=h\) for
odd \(h\) and \(u=h/2\) for even \(h\). Choose a four-square
representation \(u=\sum_i t_i^2\). For even \(u\), put
\(\sigma_i=2t_i\). For odd \(u\), let \(\sigma=H_4t\), where \(H_4\)
is the order-four Walsh matrix. Then every \(\sigma_i\) is congruent
to \(u\) modulo two, and \(\|\sigma\|^2=4u\). In the odd case the
parity follows by reducing the Walsh entries modulo two and using
\(\sum_i t_i\equiv\sum_i t_i^2\pmod2\).

Permute the four coordinates and choose their signs so that
\(\sigma_1\equiv-\sigma_2\pmod4\) and
\(\sigma_3\equiv-\sigma_4\pmod4\). At odd \(u\) the signs alone
suffice. At even \(u\) the number of odd \(t_i\) is even, so they
can be paired by parity. Choose integers \(x,y\) with
\[
       x\equiv\sigma_1\pmod4,\qquad y\equiv\sigma_3\pmod4,
       \qquad |x|,|y|\le2.
\]
Then \(\tau=(x,-x,y,-y)\) agrees with \(\sigma\) modulo four.

Choose a power of two \(b\) with \(2\sqrt u\le b<4\sqrt u\).
Let \(L\) be the largest even integer with \(bL\le u-2b-2\), and
write \(W=u-bL\) and \(Z=W-2b\). For all sufficiently large \(u\)
these choices give \(L>0\), \(2b+2\le W<4b+2\), \(Z\ge2\), and
\(Z\equiv u\pmod2\).

Take a binary Golay pair \(P,Q\) of length \(b\). Thus
\(P^*P+Q^*Q=2b\), with \(z^*=z^{-1}\). Such a pair exists at
every dyadic length by repeated doubling. Use its four-component
column polynomial \(g(z)=(P,P,Q,Q)^{\mathsf T}\). Place \(L\) copies
of this block in succession, alternating \(g,-g,g,-g,\ldots\).
They contribute zero to the sequence sums. [Golay doubling](golay_pair_probability.md#the-sign-matrix-and-its-two-gram-matrices)

In the next \(2b\) places repeat a four-word block \(C_0\) of length
\(b\) twice, with the same sign. Prescribe its four sums to be
\((\sigma-\tau)/2\). Each is even, and each has absolute value at
most \(\sqrt u+1\le b\), as \(\|\sigma\|=2\sqrt u\). The entries
in each word can therefore be chosen to give its prescribed sum.
In the last \(Z\) places put columns \((H,-H,K,-K)\), where the
words \(H,K\) have sums \(x,y\). Their parity agrees with \(Z\),
and the capacity \(Z\ge 2\) suffices. The four complete words now
have sum vector \(\sigma\).

## Where an aperiodic correlation can survive

Let \(v_j\) be the four-sign column at position \(j\), and put
\[
     T(t)=\sum_{j=0}^{u-1-t}v_j\cdot v_{j+t}\qquad(0\le t<u).
\]
If \(V(z)=\sum_jv_jz^j\), then \(T(t)\) is the coefficient of
\(z^t\) in \(V^*V\), with the star also transposing a vector.
Write \(D_L(w)=\sum_{j=0}^{L-1}(-w)^j\). The first \(bL\)
columns have polynomial \(B=g(z)D_L(z^b)\). Since \(g^*g=4b\),
their autocorrelation can be nonzero only at the \(L-1\) positive
multiples of \(b\) below \(bL\). The last \(W\) columns among
themselves contribute only at lags \(1,\ldots,W-1\).

Every final column \((H,-H,K,-K)\) is perpendicular to every column
of \(B\). For the two identical copies the forward cross term is
\[
 \begin{aligned}
      B^*z^{bL}(1+z^b)C_0(z)
        &=g^*C_0\,z^{bL}(1+z^b)D_L(z^{-b})\\
        &=g^*C_0\,(z^{bL+b}-z^b).
 \end{aligned}
\]
The last equality uses the evenness of \(L\). The exponents of
\(g^*C_0\) lie between \(1-b\) and \(b-1\), so only the two
intervals \([1,2b-1]\) and \([bL+1,bL+2b-1]\) occur. The reverse
cross term supplies their negative lags. The first interval already
lies inside \([1,W-1]\). Hence
\[
              \#\{t>0:T(t)\ne0\}\le L+W+2b-3=O(\sqrt u).       \tag{1}
\]
The bound holds for every choice of the words in the last \(W\)
positions satisfying the stated sums and repetition rule.

## Cyclic displacements and the two Gram matrices

For odd \(h=u\), use the four words as they stand. Their summed
periodic correlation at \(1\le t<u\) is \(T(t)+T(u-t)\), so its
positive displacement count is at most twice (1). Their sum
vector has squared norm \(4h\).

For even \(h=2u\), set
\(\mathcal J(a,b,c,d)=(-b,a,-d,c)\) and append
\(\mathcal Jv_0,\ldots,\mathcal Jv_{u-1}\) to the original word
of columns. The full sum vector is \((I+\mathcal J)\sigma\), whose
squared norm is \(2\|\sigma\|^2=8u=4h\). At displacement \(u\)
the summed correlation is zero since \(v\cdot\mathcal Jv=0\).
For \(1\le t<u\), the contributions within the two halves both
equal \(T(t)\). For each \(0\le j<t\), the two crossing terms are
\[
          v_{u-t+j}\cdot\mathcal Jv_j+
          \mathcal Jv_{u-t+j}\cdot v_j=0 .
\]
Thus the summed periodic correlations at \(t\) and \(2u-t\) both
equal \(2T(t)\), again giving at most twice (1) nonzero displacements.

In the four-sequence Goethals–Seidel array the number of failed
partners of any row or column equals this displacement count.
Dividing by \(n-1\) proves the probability bound. Randomizing the
sign placements inside the prescribed margins gives the same upper
bound for every draw. The four-partner existence criterion would
require an expected count strictly below four.
[Goethals–Seidel identity](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group) · [Four-partner criterion](gram_pair_threshold.md#a-sampler-with-at-least-four-partners-on-every-failure)

## A surviving displacement and full rank

There is an obstruction to reducing the bound by changing the duplicated
block. It applies also if one chooses a larger dyadic \(b\) with
\(2\sqrt u\le b\le u/16\) and uses the same definitions of \(L,W,Z\).
For all sufficiently large \(u\), one has \(L\ge12\) and \(W<5b\).
For \(5\le j\le L-5\) neither boundary interval nor the last \(W\)
positions contributes at \(t=jb\). Consequently,
\[
                   T(jb)=4b(-1)^j(L-j)\ne0 .
\]
At odd \(u=h\), the complementary positive displacement \(u-jb\)
is strictly between \(W-1\) and \(bL\) and is not a multiple of \(b\).
Thus \(T(u-jb)=0\). At even \(h=2u\) the cyclic correlation is
\(2T(jb)\). This proves that the exhibited matrices all fail, even
after any tests consisting solely of restrictions on the filler.
For \(b\asymp\sqrt u\), these displacements alone give
\(\Omega(\sqrt u)\) partners per label on each axis. The larger class
defined by the margins and correlation equations allows other words.

These correlations also bound the cost of a repair in the sign square.
The displacement \(5b\) gives a permutation \(\pi\) of the row labels
within their Goethals–Seidel blocks. Every row has inner product of
magnitude \(a=4b(L-5)\) with row \(\pi(i)\) in the odd case, or
\(a=8b(L-5)\) in the doubled case. If a Hadamard matrix differs in
\(e_i\) entries of row \(i\), then \(2(e_i+e_{\pi(i)})\ge a\).
Sum over the rows to obtain a Hamming distance of at least \(na/4\).
For \(b=o(u)\), \(a/n=(L-5)b/u=1-O(b/u)\). Reaching an ordinary
Hadamard square from this construction would require changing at
least \((1/4-o(1))n^2\) entries. This bound also holds after choosing
the most favorable row and column sign changes and permutations,
since those operations take a Hadamard matrix to another one.

The singular values sharpen the distance bound to one half of all
entries asymptotically. At every \(h\)-th root \(\zeta\), the Gram
eigenvalue is \(a_0\|V(\zeta)\|_2^2\), repeated four times, where
\(a_0=1\) for \(h=u\) and \(a_0=2\) for \(h=2u\). This follows by
Fourier transformation of the two cyclic correlation formulas above.
Here \(V\) denotes the full length-\(u\) vector polynomial before
the half-extension. Its last \(W\) coefficients contribute at most
\(2\sqrt W\) to the average of its norm over those roots, by Parseval
and Cauchy–Schwarz. The first part has norm
\(2\sqrt b\,|D_L(\zeta^b)|\). The points \(\zeta^b\) range uniformly
over the roots of order dividing \(q=h/\gcd(h,b)\ge L\). On this grid the
mean of \(|D_L|\) is \(O(1+\log L)\). Indeed its value is bounded
by \(\min(L,2/|1+z|)\). After the two points nearest \(-1\), summing
this bound costs at most \(O(q^{-1}\sum_{j=1}^q\min(L,q/j))\) in
the mean, which is \(O(1+\log L)\).

Any Hadamard matrix \(H\) has operator norm \(\sqrt n\). The
absolute Frobenius inner product with our matrix \(X\) is at most
\(\sqrt n\) times the sum of the singular values of \(X\). Using
the estimate just obtained, \(W=O(b)\) and \(n=4a_0u\), we find
\[
  \frac{|\langle X,H\rangle_F|}{n^2}
        \ll \sqrt{b/u}\,(1+\log(u/b)).
\]
Hamming distance equals \((n^2-\langle X,H\rangle_F)/2\).
Consequently, for \(b=o(u)\), every Hadamard square of this order,
if one exists, differs from the constructed square on
\((1/2+o(1))n^2\) entries. In particular, at \(b\asymp\sqrt u\)
the discrepancy from one half as a fraction of all entries is
\(O(n^{-1/4}\log n)\).

Full rank is possible with the same order of upper bound. Here choose
\(b\in[K\sqrt u,2K\sqrt u)\) dyadic for a sufficiently large fixed
absolute \(K\). In each component of \(C_0\) use \(\lfloor b/4\rfloor\)
independent pairs of adjacent signs \((\xi,-\xi)\), and fill the
remaining positions to the prescribed sum. The four components are
independent. At a fixed unit-circle point \(\zeta\ne1\), the contribution
of each pair to that component of \(C_0(\zeta)\) is a fair sign times
a nonzero complex number. This sum has every point mass \(O(b^{-1/2})\):
choose a real projection under which all coefficients are nonzero,
absorb their projected signs into the independent fair signs, and
observe that subsets giving the same projected sum form an antichain.
The central binomial bound follows from Sperner's theorem.

When \(1+\zeta^b\ne0\), simultaneous vanishing of the four completed
components at \(\zeta\) therefore has probability \(O(b^{-2})\).
At \(\zeta=1\) their prescribed squared norm is \(4u\).
When \(\zeta^b=-1\), the paired block vanishes and the first part
has squared norm \(4bL^2>0\); the last part is perpendicular to it.
For odd \(h\) the Gram eigenvalues sample the squared norm of the four
base polynomials on the \(u\)-th roots. For even \(h\) they sample
twice that norm on the \(2u\)-th roots by the half-extension identity.
A union bound over at most \(2u\) points gives singularity probability
\(O(u/b^2)<1/2\) on choosing \(K\) sufficiently large. This rank
argument applies before the extra moment constraints.

## Covering the equations with three cyclic labelings

At every sufficiently large odd index \(m\), two cyclic labelings of
the nonsingular square above have at most an absolute constant number
of displacements where both fail. Three labelings cover every pair of
distinct rows and every pair of distinct columns. The labeling
preserves the four sequence sums. The choice of square can depend on
the pair.

Take \(u=h=m\). Let \(D\) be the nonzero residues where the summed
periodic correlation survives. The end interval folds into the short
distances since \(bL=m-W\). Thus, for some \(K\le C\sqrt m\),
\[
 D\subseteq\{\pm j,\ \pm bj:1\le j\le K\}\pmod m.
\]
Here \(b\) is a power of two and hence a unit modulo \(m\). Replacing
each word \(f(x)\) by \(f(ax)\) for a uniform unit \(a\) sends the
correlation at \(t\) to the old correlation at \(at\). Put \(g=(t,m)\)
and \(q=m/g\). The residue \(at\) is uniform on the \(\varphi(q)\)
residues with gcd \(g\), since reduction of units modulo \(m\) onto
units modulo \(q\) is surjective by the Chinese remainder theorem.
Write \(D_g\) for the part of \(D\) in this orbit and
\(p_g=|D_g|/\varphi(q)\). Then
\[
 |D_g|\le4\#\{1\le j\le K/g:(j,q)=1\}.
\]

Fix the original square and choose the labeling of the second. The
expected number of common exceptional displacements is
\(\sum_{g\mid m,\,g<m}|D_g|p_g\). For \(g\le m^{1/4}\),
inclusion-exclusion gives
\[
 p_g\le 4K/m+4\,2^{\omega(q)}/\varphi(q)\ll m^{-1/2}.
\]
Indeed \(q\ge m^{3/4}\), \(q/\varphi(q)\le2^{\omega(q)}\), and
\(2^{\omega(q)}\ll_\epsilon q^\epsilon\) for every \(\epsilon>0\).
As \(|D|\le4K\), this part contributes \(O(1)\). For larger \(g\)
there are at most \(4K\tau(m)/m^{1/4}\) points of \(D\) in all
these orbits. Here the direct bound
\[
 p_g\le(4K/m)\,q/\varphi(q)\ll_\epsilon m^{-1/2+\epsilon}
\]
gives a total contribution \(O_\epsilon(m^{-1/4+2\epsilon})\).
The divisor estimate \(\tau(m)\ll_\epsilon m^\epsilon\), which
also bounds \(2^{\omega(m)}\), follows by bounding
\(a+1\le2^a\le p^{\epsilon a}\) for all sufficiently large primes
\(p\) and absorbing the finite product of
\(\sup_{a\ge0}(a+1)/p^{\epsilon a}\) for the smaller primes.

Some second labeling therefore leaves at most a constant number
of common displacements. On these residues a third independent
labeling has expected failure count \(O_\epsilon(m^{-1/2+\epsilon})<1\),
so a third labeling clears them all. In a Goethals–Seidel square
the two Gram matrices have four identical diagonal circulant
blocks and zero off-block entries. This proves the simultaneous
row and column statement. The orbit calculation also applies to
the [signed coordinate construction](sparse_one_hot_correlations.md),
whose exceptional residues lie in the same two progressions.

For an arithmetic check of this last application, take \(m=2^{26}-1\).
Its two-progression support bound has \(b=32768\), \(W=131071\),
\(L=2044\) and contains 266220 nonzero residues. Of these, 1056
are still in the bound after multiplication by 30891986. None of
the 1056 remains in the bound after multiplication of the original
residue by 13987711. These counts use the support bound itself and
do not require expanding the sign matrices.

The three-square statement extends to every sufficiently large order
\(4m\). Write \(m=2^a v\) with \(v\) odd. For large \(v\), tensor
each square at index \(v\) with the same Sylvester matrix of order
\(2^a\). Unequal Sylvester labels give zero on either axis, and
equal labels give the old test. For each of the finitely many
remaining odd parts \(v\), some fixed dyadic multiple is an ordinary
Hadamard order by the [packet construction](../../manuscripts/hadamard_orders_in_short_intervals.tex).
Tensor doubling covers all sufficiently large orders with that odd
part. At odd index every labeling has exactly \(|D|\) failed
displacements, since multiplication by a unit permutes the residues.
To reach a Hadamard matrix from a word with \(D\ne\varnothing\)
one must therefore change the signs or their arrangement beyond
these cyclic relabelings.
