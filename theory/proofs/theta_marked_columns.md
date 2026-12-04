# Sign rows and sign columns in the same full-degree theta coefficient

For every sufficiently large multiple of four \(n\), one can prescribe
\[
 t=(1/2-o(1))n\quad\hbox{whole sign rows},\qquad
 k\gg n/(\log n)^2\quad\hbox{whole sign columns}
\]
in the same matrix \(X\). The signs can be chosen depending only on
\(n\). For **every sufficiently large prime \(p\) at this fixed order**
there is a realization \(X=M/p\) in which \(M\) is an odd integer
matrix and
\[
       XX^{\mathsf T}=X^{\mathsf T}X=nI,\qquad
       \operatorname{rank}_{\mathbb F_p}M=1.
\]
The open part of the matrix is the rectangle outside the prescribed
rows and columns. The proof gives no lower bound for an ordinary
Hadamard completion of this rectangle.

## Columns with prescribed integer span

First suppose \(n=4m\) with \(m\) odd. Use the
[two-order decomposition](partial_row_join.md) \(n=a+b\), where
\(a\sim b\sim n/2\), \(a<b\), \(a=P+1\) is prime-field Paley,
and \(b\) is a Hadamard order divisible by eight. In particular
\(a\equiv4\bmod8\). Let \(A\) be the normalized order-\(a\) Paley
matrix. For \(k=\lfloor a/(\log a)^2\rfloor\) we can choose \(k\)
columns, including the all-plus column, so that their \(a\) row
restrictions generate the lattice
\[
       \Pi=\{(z_1,\ldots,z_k)\in\mathbb Z^k:
                          z_1\equiv\cdots\equiv z_k\bmod2\}.
\]

Here is the odd-prime calculation. For \(\ell\nmid 2a\), \(A\)
is invertible modulo \(\ell\). For odd \(\ell\mid a\), the Paley
array prior to sign normalization is \(H=I+C\) with \(C\) skew
and \(HH^{\mathsf T}=aI\). Modulo \(\ell\), its row space is
isotropic, while \(H+H^{\mathsf T}=2I\) implies
\(2\operatorname{rank}H\ge a\). Thus its rank is \(a/2\) and
the row space is self-dual. Signed permutations preserve this
property. The dependencies among the columns indexed by \(T\) form
a totally isotropic subspace supported on \(T\), of dimension at
most \(|T|/2\). Consequently \(\operatorname{rank} A_{*,T}\ge|T|/2\).
If \(j\) chosen columns are independent at each of the \(w\) odd
primes dividing \(a\), then at any such prime at most \(2j\)
columns belong to their span. These sets all contain the chosen
columns, so their union has at most \((1+w)j\) elements. Starting
with the all-plus column, this gives \(k\) columns independent at
every odd prime, as \(w\le\log_2 a\). With \(w=0\) any choice
works. [Paley's construction](https://doi.org/10.1002/sapm1933121311)

At two let \(D\) be the binary core of \(A\), recording the minus
signs after dropping the all-plus row and column. Each row and
column has weight \(a/2\), and two distinct columns have \(a/4\)
common ones. Thus \(D^{\mathsf T}D=I+J\) over \(\mathbb F_2\),
which has kernel spanned by the all-ones vector in dimension \(a-1\).
In particular every proper subset of the columns of \(D\) is
independent. Use coordinates \(z_1,(z_1-z_2)/2,\ldots,(z_1-z_k)/2\)
on \(\Pi\). The all-plus row and the differences from that row
span all of \(\Pi/2\Pi\) by this independence. The row lattice has
full rank and its index in \(\Pi\) now has no prime divisor.

Choose a set \(D_0\) of \(O(k\log k)\) of the \(a\) rows whose
restrictions already generate \(\Pi\). To do so start with \(k\)
independent rows. Their absolute determinant is at most \(k^{k/2}\)
by the Hadamard determinant inequality. As long as they generate
a proper sublattice of \(\Pi\), add a row outside it. Each addition
decreases the index by at least a factor of two. Write \(D_0\)
also for the resulting \(|D_0|\)-by-\(k\) sign array.

## Matching two embeddings of the prescribed columns

Join \(A\) to \(a\) rows of a real order-\(b\) Hadamard matrix.
One can choose these \(a\) rows to make the join's column products
nonconstant by exchanging one chosen row for an omitted one.
The [prescribed-row theorem](partial_odd_frames.md) now gives a
square rational completion with entries odd at two and denominators
powers of a prime \(q\nmid 2n\). Work in column coordinates. The
marked-lattice construction there produces a unimodular lattice
containing the \(n\) characteristic frame columns and the first
\(a\) coordinate units. Keep \(t=a-|D_0|\) of these units and
split them off. The remaining odd unimodular lattice \(K\) has
rank \(b'=b+|D_0|\) and still contains the coordinate units for
the deleted rows.

Let \(u_1,\ldots,u_k\in K\) be the residual parts of the chosen
columns. Each is characteristic in \(K\), and their Gram matrix
is
\[
                        G=bI_k+D_0^{\mathsf T}D_0.
\]
Indeed their restrictions to the first \(a\) coordinates originally
had Gram \(aI_k\). For a second realization, take \(k\) columns
of any real Hadamard matrix of order \(b\), and append the deleted
patterns \(D_0\) in the corresponding coordinates. These are
characteristic sign vectors \(u'_1,\ldots,u'_k\) in \(I_{b'}\)
with the same Gram.

The rational isometry \(u_i\mapsto u'_i\) identifies the *saturated*
integral spans. To see why, pair \(x\in K\) with each \(u_i\).
The resulting integer vector is in \(\Pi\), since all \(u_i\) are
characteristic. Pairing with the deleted coordinate units gives the
rows of \(D_0\), so the image is all of \(\Pi\). This is also true
for \(I_{b'}\) using the same deleted coordinates. By unimodularity
the coefficients \(\lambda\in\mathbb Q^k\) for which
\(\sum\lambda_i u_i\) is integral are therefore precisely
\(\Pi^\vee\) on both sides. Denote the common marked lattice by \(F\).

One more condition enters the marked-neighbor theorem at two.
The complements \(B=F^\perp\cap K\) and \(B'=F^\perp\cap I_{b'}\)
are even, since \(u_1\) is characteristic and belongs to \(F\).
For either embedding, let \(z=x+y\) be a vector of the unimodular
ambient lattice in its orthogonal decomposition, with
\(x\in F^\vee\) and \(y\in B^\vee\) (or \(B'^\vee\)). Then
\[
          \frac{y^2}{2}\equiv\frac{x\cdot u_1-x^2}{2}\pmod{\mathbb Z}.
\]
This follows from \(z^2\equiv z\cdot u_1\bmod2\). Every class
in \(F^\vee/F\) occurs in this gluing, by primitivity and
unimodularity. The formula identifies the quadratic refinements
on the two complements under their gluing maps, which is the
required equality of parity types.

The discriminant group of \(F\) has at most \(k\) generators.
For \(2k\le b'-2\), Chenevier's Corollary 7.12 gives a single
inertial spinor genus for the complement. His Theorem 7.10 then
gives a \(p\)-neighbor of \(I_{b'}\) and an isometry from \(K\)
onto it carrying every \(u_i\) to \(u'_i\), for all sufficiently
large \(p\nmid 2n\det F\). Extend this isometry by the identity
on the retained \(t\) units. All frame columns remain characteristic;
the specified \(k\) now have signs in every coordinate.
Multiplication by \(p\) gives an odd integer matrix of rank one
modulo \(p\), because the full frame spans this neighbor at \(p\)
and its image after multiplication by \(p\) is a line modulo \(p\).
The \(O(k\log k)\) deleted rows cost \(O(n/\log n)\) rows with
our choice of \(k\). [Chenevier, Theorem 7.10 and Corollary 7.12](https://arxiv.org/pdf/2104.06846#page=34)

## General multiples of four

Write \(n=d n_0\), where \(d\) is a power of two and \(n_0=4m\)
with \(m\) odd. If the [dyadic existence bound](symmetric_hadamard_orders.md)
already supplies an ordinary order-\(n\) matrix, split off any
\(\lfloor n/2\rfloor\) coordinate units and mark \(\lfloor
n/(\log n)^2\rfloor\) residual columns. Taking the same marked
standard lattice on both sides gives a neighbor in its own marked
isometry class by the same theorem. Here the saturation has rank
at most the number of marked columns, and contains a characteristic
column. The resulting full frame again has the asserted rank modulo \(p\).

Otherwise \(n_0\to\infty\) as \(n\to\infty\), since each bounded odd
part has a finite dyadic threshold. At \(n_0\), fix the sign rows and
columns just constructed and their residual Gram \(G\). Choose an
auxiliary prime \(q\) above their realization threshold and outside
the divisors of \(2n\det G\). Tensor the resulting frame by a
Sylvester matrix of order \(d\). This keeps all \(d\) copies of the
marked rows and columns. The new residual columns are fixed sign
vectors with Gram \(G\otimes dI_d\), up to ordering.

To return to a single denominator line at order \(n\), apply the
prescribed-row lattice construction in column coordinates to this
rational frame at \(q\). Split off the retained coordinate units.
The residual lattice \(K\) and the standard lattice have identical
localizations away from \(q\). Both contain the *same* marked
residual sign columns. At \(q\) their Gram determinant is a unit, so
their span is an orthogonal direct summand in both lattices and is
already saturated there. Thus their global saturations agree. A
marked column again supplies the common characteristic vector. The
number of columns is \(d k_0=o(n)\), so the rank hypothesis for the
marked-neighbor theorem holds. Its application at the full order
gives rank one modulo every sufficiently large \(p\).
Finally \(d k_0\gg n/(\log n_0)^2\ge n/(\log n)^2\), and \(d t_0/n\to1/2\).

After dephasing one retained row, each realization has the same
nonzero Fourier weight in the [level-eight theta series](theta_weil_kernel.md).
The prescribed signs can be imposed by residue tests: the relevant
entries of \(M\) are divisible by \(p\), and their residues modulo four
are those of \(p\) times the requested signs. The norm of each whole
row or column then forces every entry of its quotient to have absolute
value one. This proves nonvanishing of the marked rank-one contribution
at index \(np^2I_n\). Positivity of the rank-zero contribution would
give an ordinary matrix at the prescribed order. [The two rank contributions](theta_neighbor_coefficient.md)
