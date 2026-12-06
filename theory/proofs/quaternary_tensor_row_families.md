# Choosing further quaternary rows by changing whole groups of columns

At a prescribed width \(N=2m\), with \(m\) odd, the two-panel construction
gives \(a\) orthogonal rows by using every row of a conference matrix of
order \(a\). Can the same frame admit *several* further rows, with choices
for one row independent of the others?

**Theorem.** There are absolute constants \(c,\delta>0\) with the
following property. For every sufficiently large odd \(m\) there is a
split \(a+b=N\), with \(b-a\asymp N^{1-\delta}\), and a fixed quaternary
frame of \(a\) rows of width \(N\). There are at least \(c\log N\)
further row positions, each with at least
\(\exp(cN^{1-3\delta}\log N)\) distinct candidate words. Any choice of
one word at each position extends the frame by mutually orthogonal rows.
For each fixed \(L>0\), the initial frame can also be chosen so that every
pair differs in its real/imaginary status in \(N/4+O_L(N/(\log N)^L)\)
columns. Every choice then admits an extension of its imaginary supports
to a full admissible support.

This gives families for a growing number of the missing rows. The split
was chosen to leave room for different candidates. The previous, closer
split still gives more rows if only the total number of rows matters.
[Quaternary frames at a prescribed odd index](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index)

## Choosing the orders

Fix a sufficiently small absolute \(\eta>0\) as specified below and
put \(\delta=\eta/2\). Take \(u\) to be the least power of two at
least \(N^\eta\). There is a prime \(s\in(Y/2,Y]\),
\(Y=N^{\eta/2}\), with \(\gcd(s^2+1,N-1)=1\). Start with primes
\(s\equiv3\bmod8\) and, for primes \(\ell\mid N-1\) up to
\(z=(\log N)^5\), remove the roots of \(s^2\equiv-1\bmod\ell\).
There are no roots at three and at most two at every other odd prime.
Use the dimension-two sieve in the [small multiplier proof](odd_index_residue_coverage.md#a-small-multiplier-for-every-odd-residue)
with the same bounds on local densities and their product. Its level
\(z^{7.8}\) and the total number of residue classes used are both
polylogarithmic in \(Y\). Siegel–Walfisz with arbitrarily
large logarithmic saving therefore controls its summed remainders.
The sieve leaves \(\gg Y/(\log Y\,(\log z)^2)\) primes. The remaining
prime factors of \(N-1\) exclude \(O(\log N\,(Y/z+1))\) integers,
which is smaller than this lower bound. Put \(v=s^2+1\). Then
\(v\asymp N^\eta,\ \gcd(u,v)=2\), and \(C_v+iI_v\) is a
quaternary Hadamard matrix, using the Paley symmetric conference
matrix over \(\mathbb F_{s^2}\).

Let \(Q=(\log N)^{o(1)}\) be a power of two, at least eight, for which
every multiple of \(Q\) up to \(2N\) is a real Hadamard order. An
additional dyadic factor \(t\) of polylogarithmic size can be prescribed
here. Set \(t=1\) for the basic construction. We need a prime
\(p\equiv N-1\bmod M,\ M=uvtQ=N^{2\eta+o(1)}\), between
\(N/2-2H\) and \(x=N/2-H\), where \(H=N^{1-\eta/2}\).
The class is reduced. Use Thorner and Zaman's Theorem 1.1 with
\(\epsilon=1/50\). For large \(N\), \(H\ge x^{1-\eta}\) and
\(M\le x^{3\eta}\). Their sufficient condition (1.8) holds if
\(\eta+9\eta/2<1-32/37-\epsilon\), including the exceptional-zero
case. In the denominator of their exponential error bound, the
\(\log M\) term is \((2\eta+o(1))\log x\) and the other terms
are \(o(\log x)\). Decreasing the fixed \(\eta\) further makes the
relative error less than \(1/2\), so the prime count has positive
logarithmic weight. Put \(a=p+1,\ b=N-a,\ d=b-a\).
Then \(p\equiv1\bmod4,\ d\asymp H\), and \(h=b/(uvt)\) is a
multiple of \(Q\). [Uniform dyadic order bound](friable_packet_orders.md#exact-orders-for-every-odd-part)
· [Thorner and Zaman, Theorem 1.1 and (1.8)](https://arxiv.org/pdf/2108.10878#page=2)

Let \(C\) be the symmetric Paley conference matrix of order \(a\) and
put \(A=C+iI,\ X=C+I\). Begin with an order-\(b\) matrix \(B\) whose
first two tensor factors are the Walsh matrix \(W_u\) and \(C_v+iI_v\).
For \(t=1\) the last factor is any real Hadamard matrix of order \(h\).
A **whole \(u\)-fiber** consists of the columns obtained by varying
just the Walsh column coordinate. Define whole \(v\)-fibers in the
same way. If two donor row labels differ in both their first and
second coordinates, their restricted inner product vanishes on every
whole fiber of either kind.

## Matching the marker columns

Write \(R=\lfloor(\log_2u)/4\rfloor,\ G=2^{R-1}\).
Choose \(R\) distinct column indices of \(X\), which we also use as
the pivot row indices of \(C\). We need the \(R\)-sign patterns of
the rows of \(X\) on these columns to occur at most \(a/G+2\sqrt a\)
times each, counting patterns up to overall sign.

Such columns exist. Draw the column indices independently and uniformly.
Distinct rows of \(X\) have inner product \(2C_{ij}=\pm2\). Their
probability of agreement up to sign is therefore
\(2^{-R}[(1+2/a)^R+(1-2/a)^R]=G^{-1}(1+O(R^2/a^2))\).
If \(n_f\) counts patterns of type \(f\), counting ordered collisions
gives \(\mathbb E\sum_f(n_f-a/G)^2\le a+O(R^2/G)\). Markov's
inequality and the \(O(R^2/a)\) chance of drawing a repeated column
give the required choice for large \(N\).

In one whole \(u\)-fiber of \(B\), choose marker columns \(J_i\), one
for each pivot \(i\), with Walsh labels \(0,e_1,\ldots,e_{R-1}\).
Here the \(e_j\) are distinct coordinate vectors. The entries of each
donor row on these columns are Walsh signs times a common fourth root.
Every type occurs at exactly \(u/G\) Walsh labels and \(b/G\) full
row labels. First give each pivot its prescribed type, using distinct
Walsh labels and distinct second labels. This is possible since
\(u/G>R\) and \(v>R\). For the other rows, exclude the chosen \(R\)
labels in each of these two factors. At most \(R(b/u+b/v)\) rows
are lost in any one type, and
\[
             d/G>R(b/u+b/v)+2\sqrt a
\]
for large \(N\). Thus every row of \(X\) can be paired with a distinct
donor row of its type. Multiply each donor row by a suitable fourth
root. Writing \(B_r\) for the paired and phased row, we now have
\[
                    B_r(J_i)=X_{ri}\qquad\text{for every }r,i .
\]
The fixed rows are \([A_r,B_r]\). Each pivot differs in both fiber
labels from every other retained row. No such restriction is needed
between two nonpivots.

## Each row may choose its own fibers

Set \(\ell=d/2+1=m-p\), which is even. Choose \(0\le V<u/2\)
so that \(\ell-Vv\) is divisible by \(u\), and put
\(U=(\ell-Vv)/u\). Then \(U\asymp d/u\) since \(uv=o(d)\).
Reserve a whole \(u\)-by-\(v\) slice for \(V\) disjoint \(v\)-fibers,
away from the slice containing the marker columns. Include these
\(V\) fibers and the marker \(u\)-fiber in every choice. From the
other available complete \(u\)-fibers choose any \(U-1\). This forms
a set \(S\) of size \(\ell\). There are \(F\asymp N/u\) available
fibers and hence \(\binom F{U-1}\) choices. Here \(U\asymp N^{1-3\delta}\)
and \(F/U\asymp N^\delta\), giving the claimed exponential bound.

At pivot \(i\) the candidate head is \(X_i\). Form its tail from \(B_i\)
by multiplying by \(-1\) off \(S\), by \(+1\) on \(S\), and by the imaginary
unit \(\mathrm i\) at its own marker instead of \(+1\). Test a fixed row against this
candidate, conjugating the candidate. On the head its score is
\((a-1+\mathrm i)\delta_{ri}+(1+\mathrm i)C_{ri}\), by \(C^2=(a-1)I\).
On the tail the pivot's own score is
\(-b+2\ell-1-\mathrm i=-(a-1+\mathrm i)\).
For \(r\ne i\) the total donor inner product and its restriction to \(S\)
both vanish. Only the marker remains, giving
\(-(1+\mathrm i)B_r(J_i)\overline{B_i(J_i)}=-(1+\mathrm i)C_{ri}\).
This proves orthogonality to every fixed row.

Finally take two distinct pivots \(i,j\) with independently chosen
sets \(S_i,S_j\). Before the marker changes, the product of their
two sign masks is negative exactly on \(S_i\triangle S_j\).
This is a union of whole \(u\)-fibers, so the tail inner product
is zero at this stage. Both markers lie in both sets. They contribute
\((\mathrm i-1)C_{ij}+(-\mathrm i-1)C_{ij}=-2C_{ij}\), canceling
the head inner product \(X_iX_j^{\mathsf T}=2C_{ij}\).
Different choices of \(S_i\) give different words even up to an
overall phase, since the head stays fixed.

## Keeping the original rows separated in their phases

Use \(t=q^2\) where \(q\) is the least power of two at least
\((\log N)^{L+1}\). Use the same \(K_{\lambda j}\) and trace
functions as in the [separated quaternary panel](quaternary_sources_at_odd_indices.md#a-quaternary-prefix-with-separated-imaginary-supports).
In the tail, write \(V=C_v+\mathrm iI\), and take
\[
 B_{(\alpha,\beta,r,\lambda),(\xi,\eta,w,j)}
   =W_{\alpha\xi}V_{\beta\eta}H_{rw}K_{\lambda j}
        \mathrm i^{\operatorname{Tr}(yP_{\alpha,\beta,r}(x))},
 \qquad j=(x,y)\in\mathbb F_q^2 .
\]
Assign distinct zero-constant polynomials of degree at most
\(\lceil\log_q(uvh)\rceil\) to the \(uvh\) triples. Rows with different
triples are perpendicular by summing over a differing factor among
\(\xi,\eta,w\). For equal triples use orthogonality of \(K\).
The twist is constant on the two kinds of fibers, so all the matching
and cancellation arguments still apply. In a marker fiber it is also
a common scalar. For distinct triples, at each fixed \(\xi,\eta,w\)
the relative imaginary mask over \(j\) has bias at most
\(\lceil\log_q(uvh)\rceil/q\) by the polynomial root bound in the
linked proof. Equal triples with distinct \(\lambda\) have zero bias.
Multiplying donor rows by fourth roots can only reverse these biases.
Thus each original pair differs on \(b/2+O_L(b/(\log N)^L)\) tail
positions and on two head positions, as claimed. The extra row at
each pivot has just two relative imaginary positions against its
own native row. It is the mutual orthogonality of the enlarged
frame that the choices preserve.

The masks of the new rows are independent of the fiber choices, which
only flip signs. To ensure that the masks extend to an admissible square
support, use the [binary extension test](quaternary_sign_lifts.md#extending-the-imaginary-supports).
At odd frame height the number of dephased nonfirst rows is even, so
the test holds automatically. At even height it suffices that the total
mask before dephasing is nonconstant. Column phases preserve that sum,
and row phases can at most complement it. For the native frame and for
the enlarged frame the sum is one throughout the head. Hold out one
nonpivot and try three eligible donors of its type, possible by the
slack in the matching inequality. Any two of these donors have a
nonconstant relative mask by the preceding estimate. At each of the
two heights at most one choice can make the total mask constant. One
choice therefore works at both heights and for all selections. The binary
extension prescribes the locations of imaginary entries. Completing the
signs so that all integer inner products vanish remains open.

The [integer Gram check](../tests/test_quaternary_tensor_rows.py) uses
three pivot positions and two choices at each, at width 178.

## Testing a later row against all the choices

Suppose \(s\) further quaternary words are given, perpendicular to the
fixed rows and to each other. We can decide whether they can coexist
with a selection from *every* pivot pool. For fixed \(s\) the test
uses only polynomially many operations in \(N\).

For a pivot \(i\), start with the word having the specified head,
marker, and mandatory fibers. Use multiplier \(-1\) on every optional
fiber. Let \(g_i\in\mathbb Z[\mathrm i]^s\) be its products against the
given words, conjugating the given words. For each optional fiber \(f\),
form the vector \(w_{if}\) of the restricted products of \(B_i\) with
their tails on \(f\). Selecting that fiber adds exactly \(2w_{if}\).
Thus the pivot can be installed precisely when some \(U-1\) of the
\(F\) vectors have sum \(-g_i/2\). A nonintegral target fails at once.
Keep the set of attainable pairs (number used, sum), starting from
\((0,0)\), and process each fiber by skipping it or adding its vector.
Each real and imaginary component stays in \([-b,b]\), since the
fibers are disjoint. There are at most \(U(2b+1)^{2s}\) states if
counts above \(U-1\) are dropped. Predecessors recover the actual
mask. All pivots can be tested separately, since their mutual
orthogonality holds for *every* combination of masks.

The same recurrence gives an exact probability if masks are drawn
uniformly. Count the paths to the target state at each pivot, writing
the count as \(n_i\). Then the probability that the given further
words survive every comparison is
\(\prod_i n_i/\binom F{U-1}^{\,R}\). The independent indices improve
this probability only insofar as they supply compatible masks. The
decision version directly recovers such masks whenever every \(n_i>0\).

For a single new word to work with every choice at pivot \(i\), the
restricted scores \(w_{if}\) must all be equal and one reference mask
must pass. Indeed, any two optional fibers can be exchanged while
keeping the others fixed. For a word compatible with just some masks,
the subset-sum test retains that possibility. Neither test generates
the later word itself. The [exact selector](../code/quaternary_fiber_selection.py)
takes the baseline word, the optional fibers, the number to flip, and the
words to test against. It returns a row or certifies that no mask in
that pool works. [Comparison with direct enumeration](../tests/test_quaternary_fiber_selection.py)

## Which heads could carry the frame past the larger panel?

There is an exact rank condition on *any* proposed next rows. Suppose
their \(r\)-by-\(a\) head is \(E\), and stack it below the original
head \(A\) to form \(D\). A complex tail \(Y\) of width \(b\), even
with unrestricted entries, would have to satisfy
\[
              YY^*=NI_{a+r}-DD^*,\qquad D^*D=aI+E^*E .
\]
The right side of the first equation must have rank at most \(b\).
Consequently \(E^*E\le bI\), and once \(r>d=b-a\), it must have
eigenvalue \(b\) with multiplicity at least \(r-d\). At height
\(N-4\) this multiplicity is at least \(a-4\). These are necessary
conditions even when all tail coordinates may be redesigned.

This explains why we cannot just give more pivots the same kind of
head. If \(E\) consists of distinct rows of \(X=C+I\), then
\[
          E^*E\ \le X^*X=aI+2C\ \le (a+2\sqrt{a-1})I .
\]
Here \(d\asymp N^{1-\delta}>2\sqrt{a-1}\) for all sufficiently
large \(N\). These heads can therefore give at most \(b\) rows in
total, however many options the tail tensor provides. Further progress
past \(b\) needs a different choice of heads. For example, taking
the heads of the future rows from \(a\) columns of an order-\(b\)
quaternary Hadamard matrix meets the spectral condition at every
height: omitting \(b-r\) rows from that donor subtracts a positive
matrix of rank at most \(b-r\) from \(bI_a\). The [test with three
prescribed panels](quaternary_sources_at_odd_indices.md#testing-a-prescribed-third-panel)
describes the remaining difficulty with constructing compatible tails.

### The constructed rows already fit a full set of new heads

There is a specific choice of that larger donor which retains *every*
row just constructed. Let \(B\) now denote the \(a\)-by-\(b\)
matrix of retained, phased tail rows. Complete it to the order-\(b\)
tail donor by stacking the \(d=b-a\) unused rows \(D_0\) below it.
Set \(E=B^*,\ F=D_0^*\), so that \([E,F]\) is a quaternary Hadamard
matrix of order \(b\). At marker \(J_i\), the row of \(E\) is exactly
\(X_i\), because \(B_r(J_i)=X_{ri}=X_{ir}\) is real. Thus the new
heads already occupy the marker rows of the lower-left panel \(E\).
The other rows of \(E\) can be used to pursue a square after the
single-marker heads reach their rank limit.

There is a precise measure of what the \(R\) successful rows fix in
the remaining panel. Write \(e_j,f_j\) for row \(j\) of \(E,F\).
A quaternary tail \(y_j\) for that row must first satisfy
\(y_jB^*=-e_jA^*\). Put \(z_j=y_jD_0^*/\sqrt N\). Expansion
in the orthogonal donor basis gives
\[
 y_j=(-e_jA^*B+\sqrt N\, z_jD_0)/b,\qquad
 \langle[e_j,y_j],[e_k,y_k]\rangle
       ={N\over b}(e_je_k^*+z_jz_k^*).
\]
Hence the chosen rows have the required Gram matrix precisely when
their \(z_j\)'s have the same Gram as their \(f_j\)'s. Equivalently,
there is one unitary transformation \(U\) of \(\mathbb C^d\) with
\(f_jU=z_j\) at every chosen row. An isometry between the spans of
two lists with the same Gram extends to a unitary on the whole space.

On the \(R\) marker rows the Gram of the \(f_j\)'s is
\(bI_R-X_PX_P^*=dI_R-2C_{P,P}\), where \(P\) is the set of head
pivots. It is positive definite because \(d>2(R-1)\). *Every*
selection of the constructed rows therefore fixes the action of \(U\)
on \(R\) independent directions. For one more specified donor head,
its possible tail now belongs to an affine space of complex dimension
at most \(d-R\): its products with the \(R\) independent vectors
\(z_{J_i}\) are fixed. Projection onto a suitable set of coordinates
is injective there. Thus at most \(4^{d-R}\) assignments to tail
coordinates need testing for that head.

This supplies an exact experiment for any specified list of donor
heads. Enumerate each row's eligible tails, then count the conflicting
pairs between lists. For uniform draws the conflict probability for a
pair is the count divided by the product of the list sizes. An empty
list immediately excludes that particular choice of heads and anchors.
For nonempty lists, testing all of these probabilities costs at most
\(\operatorname{poly}(N)\,4^{2(d-R)}=\exp(o(N))\) arithmetic operations
at this split, even if the local lemma inequality fails. A passing
test at height \(N-3\) would certify a full matrix. This use of the
[row selection criterion](sections_of_sign_tensors.md#when-a-row-dependent-section-works)
leaves open which choices of panels and heads pass.
[Exact enumeration and conflict counts](../code/quaternary_tail_candidates.py)
· [A deterministic test for two candidates per row](sections_of_sign_tensors.md#when-two-choices-per-row-are-enough)

For a full lower-right panel the same calculation leaves only the
map from the orthogonal complement of the \(R\) source directions
to the complement of the \(R\) image directions undetermined.
All possible panels belong to an affine space of dimension at most
\((d-R)^2\), by allowing an arbitrary complex linear map between
these complements before testing unitarity. Restriction to that many
suitable entries is injective. Each fixed choice of marker rows
therefore admits a decision test with at most \(4^{(d-R)^2}\)
assignments. The linear data are obtainable over the Gaussian rationals
by using \(y_jD_0^*\) in place of \(z_j\) and testing the final Gram
directly. An extension of the isometry always exists over \(\mathbb C\).
Finding one whose remaining entries in the resulting panel are all
fourth roots of unity is the outstanding step.

### Prescribing the corresponding columns as well

There is a second choice of donor that makes the matrix symmetric.
Take \(E=B^{\mathsf T},\ F=D_0^{\mathsf T}\), with ordinary transposes.
The matrix \([E,F]\) is still quaternary Hadamard, and the marker
heads are unchanged because their entries are real. The preceding
Gram calculation still applies. The \(R\)-by-\(R\) marker square in
the new tails has diagonal \(\mathrm i\) and off-diagonal entries
\(C_{ij}\): both marker positions belong to every mask. It is
therefore symmetric for every selection.

In fact we can impose \(Y=Y^{\mathsf T}\) on the full lower-right
panel of a complex Gram completion. Its fixed term
\(-B^{\mathsf T}A^*B/b\) is symmetric, and its other term has the form
\(\sqrt N\,D_0^{\mathsf T}UD_0/b\). Symmetry of the marker square
gives \(z_i f_j^{\mathsf T}=f_i z_j^{\mathsf T}\) for all marker
rows (here \(i,j\) index the markers). Together with equality of
the two Hermitian Grams this implies a *symmetric* unitary \(U\)
can be used. Indeed, on the span of the \(\bar f_i,z_i\) interchange
\(\bar f_i\) with \(z_i\) antilinearly. The Gram equalities check
the inner products within each list and the bilinear equalities
check those between lists. The swap is thus well defined, preserves
norms and squares to the identity. Extend it to the orthogonal
complement by conjugating coefficients in any orthonormal basis.
On row vectors this operator has the form \(x\mapsto\bar xU\).
The involution condition \(\bar U U=I\) and unitarity give
\(U^{\mathsf T}=U\), and \(f_iU=z_i\) at the markers.

We obtain a symmetric square with Gram \(NI\) in which \(a+R\)
entire rows and their corresponding columns have fourth-root entries.
The only entries still requiring an alphabet test lie in the
remaining principal square. For any fixed selection of the \(R\)
rows, deciding the existence of a symmetric fourth-root completion
with these three panels requires at most
\(4^{(d-2R)(d-2R+1)/2}\) assignments for sufficiently large \(N\).

Indeed \(f_i U=z_i\) and \(\bar z_i U=\bar f_i\), and the \(2R\)
rows \(f_i,\bar z_i\) are independent here. The two diagonal blocks
of their Gram matrix both equal \(dI_R-2C_{P,P}\). The off-diagonal
block \(K_{ij}=f_i z_j^{\mathsf T}\) satisfies
\[
 \sqrt N\,K=(N-2\mathrm i)C_{P,P}
                   +(2(a-1)+\mathrm i d)I_R .
\]
To check this, evaluate \(bY+B^{\mathsf T}A^*B\) on the markers,
using \(Y_{J,J}=C_{P,P}+\mathrm iI_R\) and
\(X(C-\mathrm iI)X=(a-2\mathrm i)C+(2(a-1)-\mathrm i a)I\).
It follows that \(\|K\|=O(R\sqrt N)\), whereas each diagonal block
has least eigenvalue at least \(d-2(R-1)\). Since \(R\sqrt N=o(d)\),
the stacked Gram is positive definite.

Differences of the unknown \(U\)'s are symmetric and vanish on the
left on the span of those \(2R\) rows. In a basis extending them,
congruence leaves a free symmetric block of size \(d-2R\). Project
the resulting affine space of lower-right panels to independent
coordinate entries and check the Gram and alphabet for each assignment.
With \(W=\sqrt N\,U\) and \(w_i=\sqrt N\,z_i\), the linear equations
\(f_iW=w_i,\ \bar w_iW=N\bar f_i\) use Gaussian rationals. A
successful completion would give \(H(4m)\) by doubling.
