# A saturated sign rectangle for the cubic corner

Let \(g\to\infty\), with \(\sqrt g=o(d)\), \(d=o(g)\), and
\(\ell=g-d\). Start with any \(g\)-by-\(\ell\) sign matrix \(B_0\)
whose columns are orthogonal. One can keep a specified row \(b_0\)
and change entries elsewhere to obtain a sign matrix \(B\) with
\[
 \operatorname{span}_{\mathbb Z}\{(b-b_0)/2:\ b\text{ a row of }B\}
   =\mathbb Z^\ell,\qquad
 \|B-B_0\|_{\rm op}
   \ll\sqrt{g\alpha\log g}+\alpha\sqrt g+\log g ,
 \quad \alpha=C\log g/d.                                           \tag{1}
\]
Here \(C\) is a sufficiently large absolute constant. The lattice equality
says that the integer linear combinations of the half-differences give
every integer vector, including each coordinate vector.

At the cubic widths, \(n=Tg+\ell\), the resulting \(\ell\)-square matrix
\(nI-TB^{\mathsf T}B\) is positive definite, has diagonal \(\ell\),
and has all its eigenvalues within relative \(O(1/\log n)\) of \(\ell\).
The exact exterior identities at the end of this note would make this
matrix the Gram of the sign corner. The quaternion construction below meets
both identities with a rational native block. Constructing a sign native
block that meets them with the saturated rectangle remains open. The
[cell-aligned border construction](cubic_fixed_margins.md) achieves
clean fibres and spectral control using different rectangles.

## Saturation over every prime

Flip each entry outside the specified row independently with probability
\(\alpha\), which is below \(1/2\) for large \(g\). Multiplying columns
by the anchor signs makes the anchor all plus and acts by an integral
isometry on its row-difference lattice. Up to an overall minus sign,
the half-differences are now the \(g-1\) binary words recording the
minus entries. All coordinates in these words are independent. Each
coordinate has probability either \(\alpha\) or \(1-\alpha\) of being one,
according to its donor sign.

Fix a prime \(p\) and put \(q=1-\alpha\). Given the previously exposed
words, let \(j\) be the codimension of their span in \(\mathbb F_p^\ell\).
The probability that the next word lies in this span is at most \(q^j\).
Indeed, after all coordinates outside \(j\) pivot positions have been
specified, membership prescribes the other \(j\) values, each having
probability at most \(q\). The pivot positions come from independent
equations defining the span. This proof also applies at \(p=2\).

Starting from codimension \(k\), count the unsuccessful draws before
the span becomes full. Each delay at codimension \(j\) is stochastically
bounded by a geometric number \(X_j\) of failures with tail
\(\Pr(X_j\ge a)=q^{ja}\). One may extend the row draws independently
past their allotted number when bounding this stopping time.
Conditional iteration bounds its exponential moment by the product
of the moments of these geometric variables, regardless of the earlier
rows. For \(\theta=-\tfrac12\log q\) this gives
\[
 \prod_{j=1}^{k}\frac{1-q^j}{1-q^{j-1/2}}\le\frac{2}{\alpha}.
\]
The factor at \(j=1\) is \(1+\sqrt q\le2\). At \(j\ge2\), bounding the
denominator below by \(1-q^{j-1}\) leaves a telescoping product. Thus
the probability of failing to attain full rank in \(k+w\) draws is at
most
\[
                  (2/\alpha)\exp(-\alpha w/2).                   \tag{2}
\]

Use \(N_1=\ell+\lfloor(d-1)/2\rfloor\) words in a first group and leave
the remaining \(N_2=g-1-N_1\) independent words in a second group.
Choose \(C\), for instance \(C=256\), large enough for the estimates
below. By (2) at \(p=2\), with probability \(1-o(1)\) the first group
has full rank modulo two. Select an integer \(\ell\)-square minor of
that group with nonzero determinant \(D\), by any fixed rule. Hadamard's
determinant inequality gives \(1\le |D|\le\ell^{\ell/2}\).

We next show that, with probability \(1-o(1)\), the first group's
deficiency is at most \(j_0=\lfloor d/8\rfloor\) *simultaneously* at
every prime. For \(p\le P_0=\exp(8\ell\log\ell/d)\), if the final
deficiency exceeds \(j_0\), then at least \(f=\lfloor(d-1)/2\rfloor\)
failures occurred while the deficiency exceeded \(j_0\).
For each choice of indices the probability of that event is at most
\(q^{j_0 f}\) by consecutive conditioning. A union over the choices
costs at most \(g^f\). For large \(g\) this gives
\[
               g^f q^{j_0 f}\le\exp(-c d\log g)
\]
for an absolute \(c>0\). A further union over at most \(P_0\) primes
costs \(o(d\log g)\) in the exponent since \(d^2/\ell\to\infty\).
For \(p>P_0\), rank deficiency \(j\) of the first group implies
\(p^j\mid D\), as is seen from the integer Smith form of the selected
minor. Consequently \(j\le\log|D|/\log p<d/16\). This last estimate
is deterministic given any such minor.

Condition on a first group with both stated properties. Only primes
dividing \(D\) can still cause failure. There are
\(O(\ell\log\ell)\) of them, and each remaining deficiency is at most
\(j_0\). Apply (2) to the second group, with \(w\ge N_2-j_0\ge d/3\)
for large \(g\). The conditional probability of failure at any one
of these primes is at most
\((2/\alpha)g^{-C/6}\). The union bound now tends to zero. Full rank
at every prime proves the lattice equality in (1): a proper full-rank
sublattice has an index divisible by some prime, at which its reduction
fails to span. The separation into two groups allows the finite set of
prime divisors of \(D\) to depend on the data.

## Operator control and the size of the target corner Gram

For the sign change matrix \(\Delta=B-B_0\), the mean equals
\(-2\alpha B_0\) with the anchor row set to zero. Its norm is at most
\(2\alpha\sqrt g\). The independent centered entries have absolute value
at most two and both rectangular matrix variance parameters are bounded
by \(4g\alpha\). Rectangular matrix Bernstein bounds their operator norm
by \(O(\sqrt{g\alpha\log g}+\log g)\) with probability \(1-O(g^{-3})\).
This event intersects the saturation event proved above.
[Tropp, Theorem 1.6](https://arxiv.org/abs/1004.4389)

For the application take the least dyadic \(v\ge(\log n)^8\), and
the cubic parameters \(T\asymp n^{1/3}/\sqrt v\),
\(g\asymp n^{2/3}\sqrt v\), \(d\asymp g/v\), and \(\ell\sim g\).
A Hadamard matrix of order \(g\) is available from the two Paley
factors and the Walsh factor. Restrict it to any \(\ell\) columns to
obtain the required donor. These parameters satisfy the hypotheses of (1).
That bound gives \(\|\Delta\|/\sqrt g=O(\sqrt{v/g}\log g)=o(1)\);
the \(\alpha\) and \((\log g)/\sqrt g\) terms fit in the same estimate.
Hence
\[
 \frac{T\|B^{\mathsf T}B-gI\|}{\ell}
   \le\frac{T(2\sqrt g\,\|\Delta\|+\|\Delta\|^2)}{\ell}
   \ll T\sqrt{v/g}\log g
   \ll (\log g)v^{-1/4}=O(1/\log n).                            \tag{3}
\]
Since \(n-Tg=\ell\), (3) proves the spectral claim for \(nI-TB^{\mathsf T}B\).
Its diagonal is exactly \(\ell\) because every sign column has squared
norm \(g\). [Cubic width estimates and donor](cubic_full_spectrum.md)

There is a specific obstruction to using the unedited Hadamard rectangle
at two. For \(8\mid g\), dephase all \(g\) columns of the full donor by
the reference row. Each other row's set of minus positions has size
\(g/2\). Two distinct such sets have intersection \(g/4\). Both numbers
are even, so their binary indicator vectors span a self-orthogonal
space of dimension at most \(g/2\) in \(\mathbb F_2^g\). Projection to
the \(\ell\) chosen coordinates cannot raise that dimension. Hence for
\(\ell>g/2\) these original half-differences always fail to span modulo
two. Keeping the reference fixed, a successful binary edit matrix must
have rank at least \(\ell-g/2\) by subadditivity of rank.

## When one saturated wing completes the physical sign square

Assume the upper-left native square is the actual \(Tg\)-square **sign**
matrix of the cubic construction. Its fibre constant space and the
orthogonal contrasts reduce it on both axes; the two Grams on the
contrasts are \(nI\), and the normalized constant block is \(L\).
Let \(B,E\) be \(g\)-by-\(\ell\) sign rectangles. Append the rows of
\(B\) repeated \(T\) times on the right, and the columns of
\(E^{\mathsf T}\) repeated \(T\) times below. Suppose
\[
              LL^{\mathsf T}+TBB^{\mathsf T}=nI_g,\qquad
              L^{\mathsf T}L+TEE^{\mathsf T}=nI_g .             \tag{4}
\]
If the row half-differences of \(B\) span \(\mathbb Z^\ell\), this
physical exterior has a unique real orthogonal completion of squared
scale \(n\), and its missing \(\ell\)-square corner consists of signs.
The transposed statement holds when \(E\) supplies the saturation.

Indeed, (4) makes all the prescribed full rows mutually orthogonal,
and separately all the prescribed full columns. The
[exterior denominator theorem](exterior_denominator_test.md) then
supplies a rational orthogonal completion. Its one-panel condition holds:
repeating rows does not change their half-differences, and adjoining
the reference word to an already full lattice leaves index one. This also
gives full rational column rank of \(B\), so the cross-Gram equations
determine the corner uniquely. For the integrality step, a row of the
unknown corner differs from a suitable parity-compatible sign word by
twice a vector in the dual of the reference-and-half-difference lattice.
That dual is \(\mathbb Z^\ell\). The unknown row is thus odd integral
and has squared norm \(n-Tg=\ell\), forcing each of its entries to
have magnitude one.

The construction in (1) establishes the lattice condition with the
spectral estimate (3). Equation (4) is an additional pair of exact
matrix identities for a common native sign square; positive definiteness
of the proposed corner Gram verifies only a necessary condition for them.

## A saturated quaternion-linear sign rectangle

Suppose in addition that \(4\mid g,\ell\) and a Hadamard matrix of
order \(g/4\) is available. We can obtain both conclusions of (1)
with a sign rectangle made entirely of quaternion multiplication
blocks. The four physical rows of a specified quaternion row may
all be kept fixed. At cubic widths the required donor of order
\(g/4=m(K/4)\) is the tensor of the order-\(m\) Paley product and
the Walsh matrix of order \(K/4\). Thus the same rectangle satisfies
the positive-definiteness and relative error estimate (3).

Use the Lipschitz order \(\mathcal O=\mathbb Z[1,i,j,ij]\), with
\(i^2=j^2=-1\) and \(ji=-ij\), and the ordered basis \(1,i,j,ij\).
Write \(R(q)\) for the matrix with successive rows the coefficient
vectors of \(q,iq,jq,ijq\). In row coordinates this sends \(x\) to
\(xq\), so a rectangular array of these blocks commutes with left
multiplication by quaternions. For \(q_*=1+i+j+ij\), \(R(q_*)\)
has sign entries and both Grams equal \(4I_4\). Set \(G=g/4\),
\(h=\ell/4\), \(D=G-h=d/4\). Restrict the order-\(G\) Hadamard
matrix to \(h\) columns, and replace each sign \(a\) by \(R(aq_*)\).
The resulting donor \(B_0\) has \(B_0^{\mathsf T}B_0=gI_\ell\).
In every block outside the frozen quaternion row, flip each of the
four coefficients independently with probability
\(\alpha=C\log g/d\). Take \(C\) sufficiently large throughout.

Compare each of the four physical rows of a new quaternion row with
its *corresponding* physical row in the frozen block row. Their divided
differences have blocks \(R((q_{uj}-q_{0j})/2)\). In each quaternion
coordinate of this difference, the two possible values differ by
\(\pm1\) and the maximum atom is \(q_0=1-\alpha\). The coefficients are
independent across blocks and the four basis positions. If \(b_0\) is
any one frozen physical row, each pairwise half-difference just used
lies in the ordinary half-difference lattice anchored at \(b_0\), by
subtraction. We prove that these smaller generators already span
\(\mathbb Z^\ell\).

**The prime two.** The algebra \(\mathcal O/2\mathcal O\) is the group
algebra of \(C_2^2\) over \(\mathbb F_2\). Its augmentation sums the four
coefficients. Its kernel \(\mathfrak m=(i+1,j+1)\) satisfies
\(\mathfrak m^3=0\), since the generators commute and square to zero.
The four physical rows of one generator are its four basis multiples
on the left, so their ordinary span over \(\mathbb F_2\) is also
a left submodule. It suffices that the augmented words span
\(\mathbb F_2^h\): then the generated submodule \(W\) has
\((\mathcal O/2\mathcal O)^h=W+\mathfrak m(\mathcal O/2\mathcal O)^h\);
iteration and \(\mathfrak m^3=0\) give equality with \(W\).
The augmentation bits of each word are independent across its \(h\)
coordinates and have maximum atom at most \(q_0\), by conditioning
on three of the four coefficients. Thus the scalar estimate (2) applies
with \(h\) columns, one augmented word per quaternion row.

**Odd primes.** For every odd \(p\), the algebra
\(\mathcal O/p\mathcal O\) is \(M_2(\mathbb F_p)\). For an explicit
model choose \(a,b\) with \(a^2+b^2=-1\), possible because two translates
of the square-value set of size \((p+1)/2\), allowing a sign change,
must intersect. Send \(i\) to
\(\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\)
and \(j\) to \(\left(\begin{smallmatrix}a&b\\b&-a\end{smallmatrix}\right)\).
These matrices have the required squares and anticommute.
The images of \(j,ij\) are independent in the traceless symmetric plane
because \(a^2+b^2=-1\), and the identity and the image of \(i\)
supply its two complementary directions.

Regard each quaternion word as a \(2\)-by-\(2h\) scalar array.
Left multiplication by all \(2\)-square matrices generates precisely
the arrays both of whose rows lie in the span of the two original
rows. Hence the physical realification modulo \(p\) has rank twice
the rank of the matrix of all scalar rows so far. Full rank is
equivalent to the stacked scalar rows spanning \(\mathbb F_p^{2h}\).

Consider the quotient of \(\mathbb F_p^{2h}\) by the previous span,
of dimension \(j\). For each block coordinate its pair of scalar
coordinate places has image of dimension at most two. Take a subset
\(\mathcal I\) of the block coordinates whose combined image \(V\)
has dimension \(k\) with \(|k-j/2|\le1\), by adding coordinates until
the dimension crosses \(j/2\), choosing the nearer of the two dimensions.
Condition initially only on the previous words. The probability that
the new first scalar row vanishes in the further quotient by \(V\) is
at most \(q_0^{j-k}\). Indeed only coordinates outside \(\mathcal I\)
matter, and the linear map from their independent coefficients to this
quotient is surjective: the first row of a general \(2\)-square matrix
can be any scalar pair. Specifying all but pivot coefficients therefore
gives the bound, even though the two scalar rows are dependent.

Expose the coefficients outside \(\mathcal I\). If the first scalar row
survives modulo \(V\), then at most one projective combination of the two
scalar rows could vanish in the original quotient. When such a combination
exists, its two coefficients are now fixed. For any nonzero pair of
coefficients \((u,w)\), the row \((u,w)M\) ranges over both scalar
coordinates as \(M\) ranges over \(M_2(\mathbb F_p)\). Thus the linear
map from the remaining independent coefficients to the image in \(V\)
of this combination has rank \(k\). Its probability of hitting the
one needed value is at most \(q_0^k\). We conclude that, for \(j\ge2\),
\[
 \Pr(\text{rank gain less than two}\mid\text{previous words})
   \le q_0^{j-k}+q_0^k\le2q_0^{j/2-1}.                       \tag{5}
\]
For any \(j\ge1\), the first scalar row alone fails to increase rank
with probability at most \(q_0^j\), by the scalar pivot argument on
the entire quotient. Neither bound depends on the odd prime.

**All primes in one realization.** Expose
\(N_1=h+\lfloor(D-1)/2\rfloor\) quaternion rows, leaving
\(N_2=G-1-N_1\) independent rows. At two, (2) shows that the first
group alone spans modulo two with probability \(1-o(1)\); increase
\(C\) if needed since its surplus is now asymptotic to \(d/8\).
Choose one nonzero ordinary \(\ell\)-square minor \(\Delta_0\) in
the physical half-differences from that group. Its entries have
magnitude at most one, so \(|\Delta_0|\le\ell^{\ell/2}\).

For an odd prime fix \(j_1=\lfloor d/32\rfloor\). If the first
group ends with scalar deficiency greater than \(j_1\), at least
\(f=\lfloor(D-1)/2\rfloor\) draws have failed to gain two while
the deficiency exceeded \(j_1\). Otherwise the double gains alone
would account for at least \(2h\) dimensions. By (5), the probability
is at most
\[
          g^f(2q_0^{j_1/2-1})^f\le\exp(-c d\log g)
\]
for all sufficiently large \(C\). This holds at once for every odd
\(p\le\exp(32\ell\log\ell/d)\) with probability \(1-o(1)\), by
the same union bound as before. At any larger prime, a scalar
deficiency \(j\) gives ordinary deficiency \(2j\), hence
\(p^{2j}\mid\Delta_0\). The determinant bound gives \(j<d/128\),
so such primes need no first-group probability estimate.

Condition on these first-group properties. Only \(O(\ell\log\ell)\)
prime divisors of \(\Delta_0\) can still fail. To close scalar
deficiency \(j\le j_1\) it now suffices to use just the first scalar
row from each of the remaining quaternion words, treating the entire
previous span as initial data. Its conditional single-row probability
bound gives (2), with \(N_2-j_1\ge d/12\) for large \(g\). After
union over the divisors the failure probability tends to zero.
Thus the physical pairwise half-differences generate
\(\mathbb Z^\ell\).

Finally each random coefficient changes its block by a scalar multiple
of one fixed \(4\)-square signed permutation matrix. Its centered norm
is at most two. In each block row there are \(4h\) independent scalars
and in each block column at most \(4G\), each of variance at most
\(4\alpha\). The two variance sums therefore have norms at most
\(4g\alpha\). The mean change is \(-2\alpha B_0\) outside the frozen
four rows. The same rectangular Bernstein estimate proves (1) on an
event of probability \(1-O(g^{-3})\), compatible with saturation.
This proves the quaternion-linear version and (3).

## A rational completion with both Gram identities

The quaternion-linear sign wing just constructed has an exact rational
completion on fibre constants at every sufficiently large multiple of four \(n\).
The two physical wings consist entirely of signs and their row
half-differences generate \(\mathbb Z^\ell\). The construction also
extends to an exact rational matrix on all \(n\) physical coordinates.
The leading block in this extension can have fractional entries.

In fact let \(B\) be any rectangular array of right quaternion
multiplication blocks of size \(g\)-by-\(\ell\), with rational entries
and \(T\|B\|^2<n\). Define \(A_g=BB^{\mathsf T}\) and
\(A_\ell=B^{\mathsf T}B\). The rational algebra generated by
\(A=\operatorname{diag}(A_g,A_\ell)\) is a product of totally real
number fields. Indeed \(A\) is real symmetric, its minimal polynomial
is square-free, and every root of each rational irreducible factor is
an actual eigenvalue. Consequently \(a=n-TX\), where \(X\) denotes
the generator, is strictly positive under every real embedding of
every factor. In the Hamilton algebra \((-1,-1)\) over each such
factor, the reduced norm is the sum of the four coordinate squares.
The Hasse–Schilling norm theorem supplies an element of norm \(a\).
Combining the coordinates by the polynomial Chinese remainder
theorem gives \(q_0,q_1,q_2,q_3\in\mathbb Q[X]\) with
\(\sum_{j=0}^3 q_j(A)^2=nI-TA\).
[Voight, Main Theorem 14.7.4](https://jvoight.github.io/quat-book.pdf#page=246)

Let \(U_{u,j}\) act on each quaternion site of dimension \(u=g,\ell\)
by left multiplication by the \(j\)-th element of \(1,i,j,ij\), in the
same row-coordinate convention as the wing. They intertwine \(B\)
and its transpose, and commute with every \(q_j(A_u)\).
The three imaginary units act by anticommuting skew-symmetric matrices.
Thus
\[
 R_u=\sum_{j=0}^3 U_{u,j}q_j(A_u),\qquad
 R_uR_u^{\mathsf T}=R_u^{\mathsf T}R_u=nI_u-TA_u .
\]
Also \(R_gB=BR_\ell\) and \(R_g^{\mathsf T}B=BR_\ell^{\mathsf T}\),
since \(A_gB=BA_\ell\). It follows by multiplication that
\[
 \begin{pmatrix}R_g&\sqrt T B\\
          \sqrt T B^{\mathsf T}&-R_\ell^{\mathsf T}\end{pmatrix}
 \tag{6}
\]
has both Grams equal to \(nI\). Here \(\sqrt T\) comes from using
unit fibre constants. The actual sign banks on each physical axis are
copies of \(B\). Condition (3) gives \(T\|B\|^2<n\) at the cubic widths.

To recover physical coordinates, let \(Y_0\) be the original native
sign square and \(L_0\) its action on unit constants. Keeping its
entire contrast operator and replacing \(L_0\) by \(R_g\) gives the
unique leading matrix
\[
                Y'=Y_0+(R_g-L_0)\otimes J_T/T .
 \tag{7}
\]
It is rational. Appending the repeated sign banks and
\(F=-R_\ell^{\mathsf T}\) gives an ordinary rational \(n\)-square
with both Grams \(nI\), by (6) on constants and the native identity on
contrasts. Every row and column of \(R_g\) and \(L_0\) has squared norm
\(n-T\ell\). For \(R_g\) this is the diagonal Gram just proved; for
\(L_0\) take a physical diagonal of the native contrast decomposition.
By (7), on **each** native physical row or column the squared distance
to the original signs, including its unchanged wing, is at most
\[
             4(n-T\ell)/T=4(d+\ell/T).
\]
Every added line has \(Tg=n-\ell\) literal wing signs. Its remaining
\(\ell\) entries have squared norm \(n-Tg=\ell\), and squared distance
at most \(2\ell\) to their coordinatewise nearest signs.

In any original tile containing both signs, (7) adds the same scalar
to \(+1\) and \(-1\). Both stay signs only if this scalar is zero.
In an all-equal tile the new coefficient on constants must be \(+T\)
or \(-T\). Thus all mixed tile coefficients would have to be preserved
exactly to obtain a sign native block with this contrast action. This
condition also applies after any choice of quaternion norm representative.
The saturation theorem above assumes physical sign exterior data.
Here the four-square construction supplies rational exterior entries.
[Exact replay with both physical Grams and a fractional corner](../tests/test_cubic_rational_completion.py)

## Denominators of the two constant blocks

For the integral sign wing, the polynomials can be chosen in
\(\mathbb Z[1/6][X]\). Its spectral generator \(A\) is integral, so its
monic minimal polynomial gives an integral power basis for \(\mathbb Z[A]\).
For every odd
prime \(p\) choose \(s,t\in\mathbb Z_p\) satisfying \(s^2+t^2=-1\).
Such a pair exists over the residue field by the square-set argument
above; at least one coordinate is nonzero and lifts by Hensel.
In the order \(\mathbb Z_p[A]\) the four elements
\[
       (a+1)/2,\quad s(a-1)/2,\quad t(a-1)/2,\quad 0
\]
have sum of squares \(a\). This local solution works even where
distinct rational spectral factors meet modulo \(p\).

Choose one global norm representative in each number field as above.
Its norm is nonzero. Multiplication by the norm-one quaternion group
is transitive on the representatives over every completion. At every
place over 3 the Hamilton algebra is split: its norm form is already
isotropic over \(\mathbb Q_3\) by the preceding equation for \(s,t\).
Thus the norm-one group there is \(\mathrm{SL}_2\), which is
noncompact. Strong approximation in each field, omitting the infinite
places and the places over 2 and 3, lets us meet the integral coefficient
conditions at all other primes at once.
[Voight, Main Theorem 28.5.3](https://jvoight.github.io/quat-book.pdf#page=493)

More explicitly, integral coordinates in the power basis of
\(\mathbb Z_p[A]\) form an open condition in the product of the local
spectral fields. At the finitely many primes dividing the index of
this power order in the product of the rings of integers, take small
product neighbourhoods of the displayed local solution inside that
open set. Include also any primes dividing the norm or a denominator
of the initial global representatives or their inverses. At the other
odd primes away from 3 the initial representatives are units in the
integral quaternion order, which integral norm-one elements preserve.
These conditions give a nonempty open subset of the restricted adelic
product to which strong approximation applies. Expressing the resulting
four global elements in the power basis gives the asserted polynomials.
In particular \(R_g\) and \(F\) have entries in \(\mathbb Z[1/6]\).
The physical formula (7) can also introduce primes dividing \(T\).
