# An arithmetic test on both panels of a missing Hadamard corner

Let \(4\mid n\). Prescribe every sign outside the lower-right rectangle in
\[
                      \begin{pmatrix}A&B\\ F&Z\end{pmatrix},
\]
where \(Z\) has \(r\) rows and \(c\) columns and \(0<r,c<n\).
Assume the \(n-r\) full specified rows are mutually orthogonal and the
\(n-c\) full specified columns are mutually orthogonal. One use is to take
these rows and columns from a sign square in which every failed row pair
meets a chosen row set and every failed column pair meets a chosen column
set. Entries in the intersection can then be discarded.

The [prime-by-prime exterior test](exterior_denominator_test.md) already
proves the full-rank case below and gives an
[exact corner-recovery algorithm](../code/exterior_denominator_test.py).
Here we extend the finite prime test to a panel of corank one, where the
corner can have two real completions. We also give a test using the
locations of additional known signs and examples of growing deficiency.

Fix a row \(b_0\) of \(B\). Let \(M_B\) have as rows
\[
                      b_0,\qquad (b-b_0)/2\quad(b\ne b_0).
\]
Define \(M_F\) in the same way using the transposes of the columns of \(F\).
Both matrices are integral. Their row lattices are independent of the chosen
reference, since every original row is its reference plus twice a difference.
For a prime \(\ell\) put \(K_B(\ell)=\ker_{\mathbb F_\ell}M_B\) and
\(K_F(\ell)=\ker_{\mathbb F_\ell}M_F\).

**Completion test.** At every odd prime \(\ell\), require at least one of
\(K_B(\ell),K_F(\ell)\) to contain no nonzero vector \(v\) with
\(v\cdot v=0\bmod\ell\). At two require at least one of the two binary
kernels to contain no nonzero word of weight divisible by four.
The side supplying the test may change from prime to prime.
Under these conditions every rational orthogonal completion of the exterior
has sign entries. A rational completion always exists, so the exterior
extends to an ordinary \(H(n)\).

When one panel has full column rank in the displayed orientation, its
equations determine the unique completion. One need check only the prime
divisors of the index of its row lattice in the full integer lattice.
If both have full rank, only primes dividing both indices need checking.
The test can still succeed when they have a common prime divisor, or when
the corner admits two different real completions.

## What a denominator leaves in both finite-field kernels

Start from a rational matrix with both Grams \(nI\). Such a matrix is given
by repeated four-dimensional quaternion blocks for any four-square
representation of \(n\). Rational orthogonal changes on the right can
match the first \(n-r\) rows to \((A,B)\), one reflection at a time.
The first \(n-c\) columns now have the desired Gram and the desired top
fragments \(A\). Subtracting the Gram of \(A\) gives equality of the two
Grams of their lower fragments. Rational reflections acting only on the
last \(r\) coordinates match these fragments to \(F\). This gives at
least one rational \(Z\).
[Rational completion of an orthogonal exterior](gram_leverage_pair_probability.md#preserving-complete-sign-rows-and-columns-in-a-rational-square)

Take any such \(Z\), let \(J\) be the \(r\)-by-\(c\) all-ones matrix
and put \(T=(Z-J)/2\). Consider one row \(z\) of \(Z\), with prescribed
fragment \(f\). The retained full rows have the same parity of their
negative weights, since the Hamming distance of two orthogonal sign
rows is \(n/2\), which is even. Choose a sign row \(y\) of length \(c\)
so that \((f,y)\) has that parity. Its dot products with the retained
rows are divisible by four; replacing \(y\) by \(z\) gives zero.
Thus \(b\cdot(z-y)\in4\mathbb Z\) for every row \(b\) of \(B\).
Writing \(t=(z-\mathbf1)/2\) and \(\eta=(y-\mathbf1)/2\in\mathbb Z^c\)
gives \(b\cdot(t-\eta)\in2\mathbb Z\). Subtract the equation for
\(b_0\), then divide by two. Together with the reference equation,
this proves \(M_Bt^{\mathsf T}\) integral. Applying the same argument
to the columns gives
\[
                M_BT^{\mathsf T}\text{ integral},\qquad
                M_FT\text{ integral}.                         \tag{1}
\]
[One-panel parity argument](pair_cover_sign_completion.md#proof-and-recovery)

Take the least positive integer \(s\) with \(sT\) integral. If
\(\ell\mid s\), the matrix \(W=sT\bmod\ell\) is nonzero. Its rows
belong to \(K_B(\ell)\) and its columns to \(K_F(\ell)\), by (1).
The Gram equations for the actual corner read
\[
       ZZ^{\mathsf T}=nI_r-FF^{\mathsf T},\qquad
       Z^{\mathsf T}Z=nI_c-B^{\mathsf T}B.                     \tag{2}
\]
For odd \(\ell\), the integral matrix \(sZ=sJ+2sT\) reduces to \(2W\).
Both Grams of \(sZ\) reduce to zero by (2). Thus the row space of
\(W\) is totally isotropic in \(K_B(\ell)\), and its column space is
totally isotropic in \(K_F(\ell)\). In particular each contains a
nonzero isotropic vector, as required to obstruct the test.

For \(\ell=2\), set \(D=(s/2)Z=(s/2)J+sT\), an integer matrix.
If \(4\mid s\), then \(D\equiv W\bmod2\) and both Grams of \(D\)
are divisible by four by (2). Since an integer square is one modulo
four exactly when its argument is odd, every row and column of \(W\)
has weight divisible by four. Distinct rows of \(W\) have even binary
inner product; so do distinct columns.

If \(s/2\) is odd, then \(D\equiv J+W\bmod2\). The squared norm
of each row of \(D\) is \((s/2)^2c\equiv c\bmod4\). Hence the
complementary binary row in \(W\) again has weight divisible by four.
The column calculation uses \(r\) in place of \(c\). Every entry of
\(DD^{\mathsf T}\) equals \(c\bmod2\), since the right-hand side in
(2) has this reduction. Complementing both rows makes their binary
inner product zero: both original row sums and the row length are
\(c\bmod2\). The same holds on the column side. In either case
**the row space and column space of \(W\) are doubly even binary
codes**. Indeed, the weight of a sum of binary words is the sum of
their weights minus twice the number of common ones. This proves
the required condition at two, including at a corner which was
already integral but had some even entries.

The tests eliminate every prime divisor of \(s\), so \(T\) is integral
and all entries of \(Z\) are odd integers. By (2) its rows have squared
norm \(c\), forcing each of their \(c\) entries to be a sign.

## Finite tests, including one undetermined direction

For a full column rank panel matrix, the product of the nonzero Smith
invariants, equivalently the gcd of its maximal minors, is its row-lattice
index. Outside the prime divisors of that index the kernel vanishes.
Alternatively the real equation \(BZ^{\mathsf T}=-AF^{\mathsf T}\)
determines \(Z\) uniquely when \(B\) has full column rank. The
transposed equation works when the transpose of \(F\) has full column
rank.

Suppose instead that \(M_B\) has rational corank one. Let \(v\) be a
primitive integral generator of its kernel, and let \(\Delta_B\) be the
gcd of its maximal nonzero-rank minors (one in rank zero).
At each odd prime not dividing \(\Delta_B(v\cdot v)\), \(M_B\) retains
its rank and \(v\) stays nonzero. Its kernel is the line generated by
\(v\bmod\ell\), of nonzero norm, so this prime is eliminated. This
leaves the prime two and the prime divisors of \(\Delta_B(v\cdot v)\)
to inspect on one side or the other. One can of course interchange
the panels. With one undetermined orthogonal direction the two
real completions are rational: reflect a rational completion on
the remaining rational line to obtain the other.
[The two corner choices](individual_corner_completion.md#the-two-possible-completions)

There is a size restriction for the test using only the original exterior.
If \(\ker_{\mathbb Q}F^{\mathsf T}\) has dimension at least two, reflect
the last \(r\) coordinates of one rational completion perpendicular to
any rational line in this kernel. Each reflection fixes \(F\) and gives
another rational completion. Distinct lines give distinct matrices since
the completed matrix is invertible. There are infinitely many such lines
and only finitely many sign corners. Therefore a criterion certifying
**every** rational completion cannot pass in this situation. In particular
\(r+c\le n+1\) is necessary for the exterior-only test: otherwise
\(\operatorname{rank}F\le n-c\le r-2\). A sign completion might still
exist among these infinitely many choices.

The same tests use more information if a pattern of corner entries is
already known to be signs in a given rational completion. Make the other
locations edges of a bipartite graph on the missing rows and columns.
For each candidate prime the support of \(W\) lies on these edges.
At a row vertex, remove an edge if its coordinate is zero in *every*
admissible vector of \(K_B(\ell)\) supported among the current neighbors.
Here admissible means isotropic for odd \(\ell\), or of weight divisible
by four for \(\ell=2\), and includes the zero vector. Apply the column
version with \(K_F(\ell)\) as well and repeat. These removals preserve the
support of any possible \(W\), so elimination of every edge rules out that
prime. For example, at two a vertex of degree at most three can always be
cleared. At a prime \(3\bmod4\) a vertex of degree at most two can always
be cleared, because \(-1\) is not a square. This conclusion assumes the
extra specified signs occur together in a rational completion; the
two-reflection construction alone guarantees compatibility only for the
original exterior.

## Growing corners where both original panels stall

Let \(c\equiv2\bmod4\), \(6\le c\le t+1\), and consider the Walsh matrix
of order \(n=2^t\). On both axes erase the corner indexed by
\[
         D=\{0,e_1,\ldots,e_{c-2},e_1+\cdots+e_{c-2}\}.
\]
Every pattern of the first \(c-2\) label bits still occurs outside \(D\):
assign a one to an unused bit. On the erased columns the retained rows
therefore give **all** sign patterns whose first entry is positive and
whose last \(c-1\) entries have an even number of negatives. Pick an
all-positive reference. The half-differences generate exactly
\(\{0\}\oplus D_{c-1}\), where \(D_j=\{x\in\mathbb Z^j:\sum x_i
\text{ even}\}\). Indeed every unsigned pair of tail coordinates occurs,
and these weight-two vectors generate \(D_{c-1}\): their differences
give coordinate differences and their integer span contains every doubled
coordinate. Adding the reference row gives precisely \(D_c\), because
\(c\) is even. The column panel gives the same lattice.

Both indices are two. In each binary kernel the sole nonzero vector is
\(\mathbf1_c\) of weight \(c\equiv2\bmod4\). It cannot be a row of
a nonzero denominator matrix \(W\), so the corner is uniquely recovered.
In contrast, the original, undivided panel rows generate
\(\mathbb Z\mathbf1_c+2(\{0\}\oplus D_{c-1})\). This contains no
\(2e_j\), including at the first coordinate since \(c-1\) is odd.
Thus the earlier individual-coordinate panel test cannot recover a
first coordinate on either side. These examples prove recovery at
unbounded deficiency from prescribed exteriors of existing matrices.

An independent odd-prime control uses the symmetric Paley II matrix
of order 28. A fixed \(14\)-by-\(14\) omitted principal corner gives
index three on both panels. Each ternary kernel is a single line of norm
\(2\bmod3\) on either generator. The two-panel test certifies the missing
signs. As with the Walsh controls, the example checks a completion
criterion; it supplies no new order. The outstanding existence step is
to construct compatible exteriors that pass the tests at every sufficiently
large prescribed order.
[Exact panel and corner replays](../tests/test_two_panel_denominators.py)
