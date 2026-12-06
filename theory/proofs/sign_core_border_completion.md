# Completing a sign square with seven rows and columns missing

Let \(4\mid n\), \(n>532\), and let \(A\) be a sign square of order
\(n-7\). There is a real Hadamard matrix of order \(n\) containing
this particular square if and only if
\[
                   \operatorname{rank}(nI-AA^{\mathsf T})\le7 .
\]
The rank is over the rationals. Equivalently, at least \(n-14\)
singular values of the given square must be exactly \(\sqrt n\).
This tests the whole border before any of its entries have been
specified. Producing such a corner at each large multiple of four
would give the desired existence theorem. The uniform rational
construction still leaves a growing number of rows and columns
outside its sign corner. [Rational construction](sign_core_orthogonal_completion.md)

More generally, suppose \(A\) has \(h=n-r\) rows and \(n-t\) columns,
with \(1\le r,t\le7\), and put \(K=nI_h-AA^{\mathsf T}\). For
\(n>76r\), completion preserving \(A\) is equivalent to
\(\operatorname{rank}K\le t\). For \(t=6\), \(n>12r\) suffices.
For \(t\le5\), \(n>rt\) suffices. The test also applies to the transpose.

Indeed the missing sign panel \(X\) must satisfy \(XX^{\mathsf T}=K\).
Once it does, Verheiden's theorem supplies the remaining \(r\le7\)
rows of the orthogonal prefix \([A\ X]\). The rank condition gives
positivity for free when \(n>rt\), since \(K\preceq nI\) and
\(\operatorname{tr} K=t(n-r)>(t-1)n\). Thus \(K\) has exactly \(t\)
positive eigenvalues, each at least \(n-rt\). The remaining task is
to realize this Gram with signs.
[Verheiden, Chapter IV, Theorem 4.5](https://thesis.caltech.edu/2899/01/Verheiden_ep_1978.pdf#page=25)

For \(t=1\) a positive rank-one Gram with unit diagonal is a sign
outer product. For \(t=2\), distinct Gram lines are perpendicular
since their inner products are even and have magnitude at most two.
Two orthogonal sign lines of length two suffice. For \(t=3\), multiply
each Gram vector by the product of its row of \(A\). Between different
rows the switched inner products are now \(-1\bmod4\): their original
values were \(-(n-3)+2d_{ij}\), where \(d_{ij}\) is the Hamming
distance. Distinct vectors therefore have inner product \(-1\), so
they form a subset of the regular tetrahedron of three-coordinate
sign vectors of even weight. Undo the switches to recover the panel.
For \(t=4\), the four-column proof embeds the two weight-parity classes
in a pair of sign frames. Its Gram argument applies also to rectangular
corners. [Four-column factorization](four_column_spectral_completion.md#the-strict-bound-and-the-four-column-completion)

## Five columns

For \(t=5\), positive semidefiniteness and rank at most five suffice
at any width. Realize \(K\) as the Gram of real vectors \(y_i\) of
squared length five. Switch each row of \(A\) and its Gram vector by
the sign product of the original row. Between different rows the
inner products are now \(1\bmod4\), by the same distance calculation.
The only possible values are \(-3,1,5\).

If \(u\cdot v=-3\), then \(a=(u+v)/2\) is a unit vector. Its inner
product with every switched vector is an odd integer of magnitude
at most \(\sqrt5\), hence a sign. Append these signs as one column.
The projections onto \(a^\perp\) give the new Gram deficit,
positive semidefinite of rank at most four. The four-column result
fills it. If \(-3\) never occurs, merge vectors with inner product five,
which coincide. The distinct vectors have Gram \(4I+J\), so there are
at most five. Give each a different five-coordinate word with a
single minus sign. These words have exactly that Gram. Restore
duplicates and undo the initial switches in either construction.

For six and seven columns the congruences give an integral root
lattice of rank at most eight. The eigenvalue bounds above restrict
which components can occur. [Six- and seven-column proofs](six_column_sign_factor.md)

One more column can be handled when \(t=8\) and \(|K_{ij}|=6\) for
some two rows. Assume \(n>76r\), \(K\succeq0\), and
\(\operatorname{rank}K\le8\). The two corresponding vectors \(u,v\)
have squared norm eight. Choose the sign so that \(a=(u\pm v)/2\)
has norm one. The source rows have opposite weight parities since
\(K_{ij}=2\bmod4\). For every Gram vector \(y\), its pairings with
\(u\) and \(v\) thus have different residues modulo four, one zero
and the other two. This includes the diagonal pairings. Hence
\(a\cdot y\) is an odd integer of magnitude at most \(\sqrt8<3\),
giving a sign column. Project away from \(a\) and apply the
seven-column result. This completes the full square if \(r\le7\), or
if \(r=8\) and the original columns have both sign products, by the
eight-row criterion below.

## Checking the rank over finite fields

For a positive semidefinite \(K\) with seven columns missing, rank at
most seven over \(\mathbb F_7\) is equivalent to rank at most seven over
the rationals whenever \(n>14r\). The result holds even if seven divides
\(n\). Thus for the square corner in the opening theorem it is enough
to show \(\|A\|_{\rm op}\le\sqrt n\) and to compute one finite-field
rank. The same conclusion holds using \(\mathbb F_5\) alone when
\(n>5r\). The two tests come from separate bounds on how many rows
the root lattice can contain. [Proof modulo seven](seven_column_modular_rank.md) ·
[Proof modulo five](seven_column_rank_modulo_five.md)

An elementary proof uses two primes. Suppose \(r=t=7\), \(n>532\),
and \(K\succeq0\). Then \(A\)
completes if and only if \(K\) has rank at most seven over **both**
\(\mathbb F_{19}\) and \(\mathbb F_{23}\). These two primes work for
every order in the theorem. After switching by the row sign products,
every entry of \(K\), including the diagonal, is \(-1\bmod4\).
Subtract the first row of any \(8\)-by-\(8\) minor from its other
seven rows. Its determinant is divisible by \(4^7\). On the other
hand every principal minor of size eight is a Gram determinant of
eight vectors of length \(\sqrt7\), so lies between zero and \(7^8\).
The two rank tests give additional divisibility by \(19\cdot23\),
and \(4^7\cdot19\cdot23>7^8\). All principal minors of size eight
therefore vanish. Eight independent Gram vectors would give a positive
such minor. Necessity follows by reducing an actual sign factor
modulo each prime. The same determinant bound works with any single
prime \(p\ge353\), since \(353\cdot4^7>7^8\).

The semidefinite test can be replaced by an entry bound. Suppose all
off-diagonal entries of \(K\) have absolute value at most \(L\),
where \(L\ge7\). Take any collection of distinct odd primes with product
\[
                       P>8^4 L^8/4^7=L^8/4 .
\]
Under this entry bound, completion is equivalent to rank at most
seven at each of these primes. Use all eight-row, eight-column minors.
Their absolute determinants are at most \((\sqrt8 L)^8\) by Hadamard's
inequality. Divisibility by \(4^7P\) now forces each to vanish, and
the trace argument gives positivity. For instance, when \(L=7\)
the four primes \(31,37,41,43\) suffice.

One can also use just 19 and 23 if every principal submatrix of \(K\)
on at most nine rows has least eigenvalue at least \(-3\). This allows
some negative spectral error to be measured locally before recovering
the exact signs. [Proof and stability bound](near_contractive_sign_corners.md)

The short-interval theorem supplies a bounded-correlation candidate
at every prescribed order. Take a donor of order \(n+d>n\) within
its proved gap and crop to \(n-7\) rows and columns. If \(B\) is the
removed panel on the retained rows, then \(K=BB^{\mathsf T}-dI\), so
\(L=d+7\) suffices. On \(\ker B^{\mathsf T}\), however, the defect is
\(-dI\) on a space of dimension at least \(n-d-14\). At every prime
not dividing \(d\), the same lower bound holds for the rank of \(K\).
A construction using this certificate must arrange the small
correlations and the finite-field ranks on the same corner.
[Donor spacing theorem](friable_packet_orders.md)

### The cost of keeping a smaller donor intact

There is a quantitative obstruction in the other direction. Start with
an \(h\)-by-\(h\) Hadamard matrix sitting inside a larger sign square.
After deleting some rows and columns let the resulting corner \(A\)
retain \(h-a>0\) donor rows, \(h-b\) donor columns, and \(m>0\)
columns outside the donor. Whatever signs are used in these added
columns, if \(b<h-a\) then
\[
                       \|A\|_{\rm op}^2
                         \ \ge\ \frac{m(2h-a)}{m+b}.
\]
On the retained donor rows let \(D\) contain the \(b\) removed donor
columns, let \(X\) contain the \(m\) added columns, and let \(Q\)
project onto the column span of \(D\). The row Gram on these rows
is \(hI-DD^{\mathsf T}+XX^{\mathsf T}\). Put \(T=\|A\|_{\rm op}^2\).
On the nonempty perpendicular complement of that span the bound by
\(TI\) gives \(\|(I-Q)X\|_{\rm op}^2\le T-h\). Its squared
Frobenius norm is therefore at most \(m(T-h)\). The remaining part
has \(\|QX\|_F^2\le bT\), since \(X\) is a submatrix of \(A\) and
\(Q\) has rank at most \(b\). Adding gives
\((h-a)m=\|X\|_F^2\le m(T-h)+bT\), as claimed.

In particular, enlarge a donor from \(h\) to \(n=h+g\), with
\(g\to\infty\) and \(g=o(n)\), and then delete seven rows and seven
columns. Here \(a,b\le7\) and \(m\ge g-7\), so the squared norm of
every such corner is at least \((2-o(1))n\). The completion criterion
requires at most \(n\). A construction that uses these larger and
larger gaps must change entries inside the donor.

## A rational factor suffices for seven columns

At any admissible order, if \(r,t\le7\) and \(K=YY^{\mathsf T}\)
for a rational \(h\)-by-\(t\) matrix \(Y\), then \(A\) completes.
In particular a rational matrix with Gram \(nI\) whose
\((n-r)\)-by-\((n-t)\) corner consists of signs can be replaced
by a Hadamard matrix preserving that corner.

The rows \(y_i\) of \(Y\) have squared norm \(t\). Let \(D_h\)
consist of the integer vectors of even coordinate sum and put
\(\Lambda=Y^{\mathsf T} D_h/2\). It contains each \(y_i\) and
\((y_i-y_j)/2\). For \(a,b\in D_h\), write \(s=A^{\mathsf T}a/2\)
and \(s'=A^{\mathsf T}b/2\), both integral. Then
\[
 \langle Y^{\mathsf T}a/2,Y^{\mathsf T}b/2\rangle
        =(n/4)a^{\mathsf T}b-s^{\mathsf T}s'.
\]
For \(u=Y^{\mathsf T}a/2\), both \(u\cdot u\) and \(u\cdot y_i\)
are congruent to the sum of the entries of \(s\) modulo two. Here
\(a^{\mathsf T}a\) and \(n/2\) are even, and the entries of \(A\)
are odd.

A rational reflection sends \(y_1\) to the all-ones vector of length
\(t\) (use the identity if they coincide). Let \(U\) be the inverse
image of \(\mathbb Z^t\). Then \(y_1\) is characteristic in \(U\):
\(u\cdot y_1\equiv u\cdot u\pmod2\) for every \(u\in U\). If
\(\Lambda\) has deficient rank, choose an even \(a\) clearing the
denominators of all pairings between generators of \(\Lambda\) and
\(U\), and add \(aU\) to \(\Lambda\). It stays integral, and \(y_1\)
stays characteristic. Now
\[
                      M=\Lambda+(U\cap\Lambda^*)
\]
is integral and unimodular. Indeed
\(M^*=\Lambda^*\cap(U+\Lambda)=(\Lambda^*\cap U)+\Lambda\).
The characteristic congruence holds for \(y_1\) on both summands
and hence on \(M\). Every \(y_i\) has the same class modulo \(2M\).
In ranks at most seven a positive integral unimodular lattice is
isometric to \(\mathbb Z^t\). In that basis every \(y_i\) has odd
integer coordinates of squared norm \(t\), so every entry is a sign.
[Projected-lattice proof for an orthogonal prefix](theta_lattice_completion.md#a-unimodular-lattice-containing-the-projected-columns)

The same proof works for \(t=8\) if the products of the entries in
the rows of \(A\) take both signs. For two such rows of opposite
parities, \(\|(y_i-y_j)/2\|^2\) is \(n/2\) minus their odd Hamming
distance. Thus \(M\) is odd, and a positive odd unimodular lattice
of rank eight is isometric to \(\mathbb Z^8\). If \(r=8\) as well,
it suffices in addition that the retained columns of \(A\) have
both sign products. Their products persist in the orthogonal prefix
and give the eight-missing-row completion.
[Rank-eight classification and prefix criterion](eight_row_completion.md#the-residual-columns)

## Finding the actual border

The exact solver works below the thresholds in the first theorem as
well. A candidate column of a sign factor of \(K\) lies in its range,
so its signs on independent pivots determine every entry. Try the
pivot sign assignments, fixing the first sign to one, and subtract
the outer product of each verified candidate in turn. This branches
on at most seven signs at a time. The solver uses the same
factorization on the Gram deficit of the resulting orthogonal prefix
to recover the missing rows, then checks the complete matrix by
integer multiplication. [Solver](../code/sign_core_border_completion.py) ·
[Verification cases](../tests/test_sign_core_border_completion.py)
