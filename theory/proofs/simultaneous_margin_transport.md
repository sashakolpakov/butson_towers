# Cleaning growing sets of rows and columns in the same square

There is an absolute \(c>0\) with the following property. For every
sufficiently large odd \(m\), a variant of the order-\(n=4m\) quaternion
[parity construction](quaternion_parity_pair_bound.md) admits a
sequence of two-by-two switches on its normalized binary core. The
sequence fixes the entries of at least \(\lfloor c\log n\rfloor\) new
rows and as many new columns, and makes all these labels orthogonal to
their peers on their respective axes at the endpoint. The four original
clean rows and four clean columns stay fixed and clean throughout. On
each axis the fraction of nonorthogonal pairs at every step is
\[
                       O(n^{-12/25}).
\]
The choices of the new labels on the two axes are coordinated. The
repair permits unrestricted real sign matrices after leaving the
quaternion seed.

An endpoint with this number of clean labels and this pair bound exists
at every sufficiently large multiple of four. The switch path below is
for the odd parameter. The assertion concerns repair starting from a
prescribed type of square with its original entries fixed on the
selected labels. Unrestricted sign squares already admit other tradeoffs
between their number of clean labels and their pair probabilities.
[Unrestricted construction](orthogonal_rows_and_sparse_pairs.md)

## Choosing labels in the original Hadamard block

Use the notation of the parity construction. The native real Hadamard
block has order \(4M\), the added width is \(4s\), and
\(s=m-M\asymp m^{13/25}\). Normalize the real square using the first
row and column in its original clean quartet on each axis. In native
rows and columns, the sign changes used in this normalization are
determined by the native block alone. Remove those first labels and
convert signs to binary entries by \(x\mapsto(1+x)/2\).
The resulting binary core has row and column sums \(2m-1\) and the
required off-diagonal intersection is \(m-1\).

The free columns, outside the original clean quartet, split into four
classes according to their signs on the quartet. Each free quaternion
group supplies one coordinate to each class. On free columns each
indicator is a linear combination of the four original clean rows.
There are four analogous classes on the free rows. These facts follow
from the [four-sign product identity](fixed_margin_anchor_transport.md#a-fifth-clean-row-in-the-quaternion-construction).
We shall preserve the total of each free row on each of the four column
classes and the total of each free column on each of the four row
classes.

Fix \(t=\lfloor(\log n)/20\rfloor\), with the natural logarithm.
After choosing \(t\) additional target rows, a free column has a
signature
\[
                          (e_g,z),\qquad z\in\{0,1\}^t ,
\]
where \(e_g\) records which of the four original classes contains
the column, and \(z\) records its entries on the target rows.
Use the following \(t+4\) signatures as a basis:
\[
                  (e_g,0)\ (1\le g\le4),\qquad
                  (e_1,e_j)\ (1\le j\le t).
\]
These columns form an integer matrix of determinant \(\pm1\). Its
inverse takes a vector of sup norm \(d\) to one of sup norm at most
\((t+1)d\): the last \(t\) coordinates are read directly, and their
sum is subtracted from the first coordinate in the first class.
We shall use the same signatures on the row side, formed by choosing
\(t\) target columns.

Both sets of targets can be chosen so that every basis signature
occurs on at least \(c_1 n/3^t\) native labels on its axis, for some
\(c_1>0\). We can also take all \(2t\) targets in distinct quaternion
groups of a single frequently occurring type. To see this, fix a value
of \(A_{0r}\) attained on \(\gg m\) native indices \(r\ne0\).
There are at most four such values. In each of these groups allow
one fixed real basis coordinate as a candidate. For a mask of
\(l\) native columns, Parseval in the native Hadamard block gives
\(\sum_i|\sum_{x\in\mathrm{mask}}X_{ix}|^2=4Ml\).
At most \(36M/l\) native rows split this mask in proportions outside
\([1/3,2/3]\). Start with the four original classes of native columns,
each of size \(M-1\). At each stage retain the all-zero pattern in
each class and the single-one patterns in the first class. Split
all currently retained masks using a new target row, retaining the
appropriate children. There are at most \(t+4\) masks of size
\(\gg n/3^t\) at any step. Only \(O(t3^t)=o(n)\) choices are
excluded. Repeat on the transposed native block using fresh groups.
Removing the chosen target labels from the other axis costs at most
\(t\) positions per mask.

Call a native row atypical if its one-density on any of the native
basis column masks falls outside \([0.48,0.52]\), and use the
transposed definition for columns. By the same Parseval estimate,
only \(O(t3^t)\) native labels on either axis are atypical. This is
\(o(n/3^t)\) for our choice of \(t\).

## Limiting the original failures at the targets

Let \(h\) be the smallest power of two exceeding \(2t+2\). In the
choice of the nearby prime use the class \(2m-1\bmod 8h\), so
\(4h\mid s\). This choice precedes the construction of the native
block. Since \(8h=O(\log n)\) and \(2m-1\) is odd, the same
short-interval prime theorem applies with \(s\asymp m^{13/25}\).
[Li, Theorem 3](https://arxiv.org/pdf/2308.04458v8#page=35)
Divide the \(s\) tail coordinates into \(h\) equal classes of size
\(l=s/h\). Tensor an order-\(h\) Walsh frame with a frame of
at least \(l/3\) orthogonal sign words of length \(l\), normalized
to include the constant word. This gives at least \(s/3\) wing words.
In particular all Walsh words on the class labels are present.

Pair each of the \(2t\) selected groups with another unused native
group of its \(A_{0r}\) type. The pairs are disjoint. Pair the
remaining groups within type, which is possible because each
original type has even size by \(A_{0r}=A_{0,-r}\). Give each
selected group a distinct nonconstant Walsh word \(u_j\), used just
once. Give its partner the negative of a further common nonconstant
Walsh word \(v\). Keep the constant word at the distinguished index.
Give every remaining pair opposite copies of one other word,
cycling through the rest of the frame. Independently reverse both
signs in each such pair with probability one half. The maximum
multiplicity up to sign is still \(O(M/s)\), since \(t=o(M/s)\).
Each target is perpendicular to every other native real label on its
axis because its word occurs just once.

To complete the quaternion corner, keep the notation \(w\) of the
[parity construction](quaternion_parity_pair_bound.md). On tail
class \(d\), the row and column sums needed for the distinguished
quartet to stay clean are now
\[
     R_d=R_0+c_d u_*,\qquad R_0=-w\bar A_{00}w,\qquad
     u_*=-w\bar A_{0r}w,\qquad
     c_d=\sum_{j=1}^{2t}(u_j(d)-v(d)).
\]
Here \(r\) is any group of the common chosen type. This is the same
contraction as for a paired wing, with the contributions of ordinary
pairs still canceling. The integer \(c_d\) is even, with
\(|c_d|\le4t\). The quaternion \(R_0\) is a signed coordinate unit.
If \(A_{0r}\) has coefficients \((a,a,b,b)/2\), direct multiplication
gives \(u_*=(-b,-b,-a,-a)/2\), an even-parity half-unit. In each
diagonal \(l\)-square class block choose a circulant
of sum \(R_d\). Start its defining list with the odd and even
half-units summing to \(R_0\), putting the odd one on the diagonal.
Add \(|c_d|\) suitably signed copies of \(u_*\), then fill the
remaining even number of positions by \(w,-w\) pairs. There is room
since \(l\gg t\). In the other class blocks use circulants alternating
\(w,-w\). They have zero row and column sums.

This keeps the original clean quartet and the identity parity matrix.
The estimate \(O(ns)\) on the number of failed real pairs on each
axis follows by the word multiplicity bound and the count of pairs
involving the tail. There is a smaller magnitude bound at each
target. In a target-to-added quaternion Gram entry the native part,
apart from \(O(t)\) terms, is a sum of independent signed differences
times unit factors, each of norm at most two. The tail part has norm
at most \(\max_d |R_d|=O(t)\). The target's word is constant on the
tail classes and every off-class sum of the corresponding row or
column in the corner is zero. Use row sums for the row Gram and
column sums for the column Gram. Scalar Hoeffding estimates followed
by a union bound on all targets, added labels and quaternion
coordinates therefore give a uniform magnitude bound
\[
                         D_*=C\sqrt{n\log n}
\]
with probability tending to one, for a sufficiently large absolute
\(C\). This bounds each binary intersection error involving a target
since its normalized real Gram entry is four times the error.

The same signs ensure that all added rows have density in
\([0.48,0.52]\) on every native basis column mask and conversely
for added columns on native basis row masks. A native mask lies
within one original quartet class and includes at most one coordinate
of each native quaternion group. It is fixed before the orientations
are chosen. The special Walsh words and their partners contribute
at most \(4t\) to the sign sum on the mask. Each remaining native
pair contributes a fixed coefficient of size at most two times its
independent orientation.
The predetermined native column signs from normalization only change
these coefficients. The added row sign has no effect on the absolute
value. The column calculation has the same property. A union bound
gives \(O(\sqrt{m\log n})=o(n/3^t)\) for all the sums. Fix
successful orientations. The initial number of failed pairs on
either axis is \(O(ns)\).

## Correcting both sets of intersections

In what follows exclude the old quartet and all new target labels
on each axis from the entries that may be edited. Let \(A_0\) be
the matrix of basis column signatures above and \(B_0\) that of
basis row signatures. Let \(A,B\) have the signatures of all
individual free columns and rows as columns, including repetitions.
Seek an integral edit array \(Z\), in free-row by free-column
order, with
\[
                         Z A^{\mathsf T}=E,\qquad BZ=F .
\]
In a row \(b\) the first four entries of \(E_b\) are zero, imposing
the original class totals. The other entries are the negatives of
its current binary intersection errors with the target rows. Define
\(F\) in the same manner for columns. At most \(O(s+t)=O(s)\)
rows of \(E\) and \(O(s)\) columns of \(F\) are nonzero, all among
the added labels. All these labels have
the density bounds just proved.

The consistency identity is
\[
                             B E=F A^{\mathsf T}.
\]
Indeed the two Gram defects \(D=GG^{\mathsf T}-mI-(m-1)J\) and
\(P=G^{\mathsf T}G-mI-(m-1)J\) satisfy \(DG=GP\) because \(G\)
is regular. Its entries at a target row and column give the identity
for their two target signature coordinates, after transposing. The
omitted rows and columns contribute zero because the targets on
each axis pass against one another and against the old quartet.
For an original class indicator its pairing with a target defect
column vanishes: the indicator on free labels lies in the span of
the old clean vectors and the constant, all orthogonal to that
defect. Here \(D\mathbf1=P\mathbf1=0\); pairing with an old clean
column or row follows also from \(DG=GP\). This proves the other
coordinates of the consistency identity.

Choose \(H=\lfloor s/(t+4)\rfloor\) donor native rows in each basis
row class and the same number of donor native columns in each basis
column class. Exclude atypical and frozen labels on each axis.
Each pool still has \(\gg n/3^t\) labels, since we have excluded
\(O(t3^t+t)=o(n/3^t)\). On each pool, any required failing or
nonatypical candidate label on the opposite axis still has density
in \([0.45,0.55]\). Sample without replacement within the pools.
Hypergeometric concentration and a union bound over all candidate
labels and basis types show that all their densities on the sampled
sets lie in \([0.4,0.6]\) with probability tending to one. Fix such
donors.

Construct the filling in three parts. For each failing free row \(b\),
change its totals on the donor columns of the respective types by
\(A_0^{-1}E_b^{\mathsf T}\). Every change is at most
\((t+1)D_*=o(H)\). Within each type take a uniform subset of the
required size from the entries of the appropriate bit, independently
in different failing rows. There are at least \(0.4H\) eligible
entries in each type. For each failing free column perform the
transposed operation on donor rows using \(B_0^{-1}F_{\cdot x}\).
The two sets of edited cells are disjoint, and the donor corner
has not been touched.

For a particular donor column the probability of an edit in each
failing row is \(O(tD_*/H)\), with independence across those rows.
There are \(O(s)\) failing rows. A Chernoff bound and a union bound
give \(O(stD_*/H+\log n)=O(t^2D_*+\log n)\) edits in every donor
column with probability tending to one. The same conclusion holds
for every donor row. Fix choices with these bounds.

Only donor row and column residuals remain. Every coordinate of
such a residual has magnitude \(O(t^2D_*+\log n)\) by the edit
count just obtained, since every signature entry is zero or one.
The original donor residuals were zero. We use the residuals in
the displayed *linear* equations, which include the original
class totals. Compatibility still holds after subtraction of any
partial edit, by associativity. Each residual row therefore requires
unique integer changes on the donor column types, using \(A_0^{-1}\),
and each residual column requires the corresponding changes on
the donor row types, using \(B_0^{-1}\). For a donor block the total
change computed from its rows agrees exactly with that computed from
its columns: collect the residuals by donor type and multiply the
compatibility identity on the left by \(B_0^{-1}\) and on the right
by \(A_0^{-\mathsf T}\).

Each of these margin changes is \(O(t^3D_*+t\log n)=o(H)\), since
\(t^4\sqrt{n\log n}=o(s)\). In each untouched donor block the final
prescribed row and column fractions accordingly lie in \([0.35,0.65]\).
If the row and column fractions are \(u_i,v_j\) and their common
average is \(a\), the array \(u_i+v_j-a\) realizes these margins
fractionally and lies in \([0.05,0.95]\). The
bipartite integral flow theorem produces a zero-one filling.
The two systems of equations now hold exactly, so every target
is clean.

The three parts prescribe an endpoint. For a path with the required
margins at every step, split the changed entries by the four original
row and column classes. In each of these sixteen rectangles every
row and column retains its original sum, by the first four coordinates
of the two systems. Alternating cycles implement the changes by
legal two-by-two switches within each rectangle, using only touched
labels. Each switch preserves the old quartets because the two rows
agree on the old protected columns and the columns agree on the old
protected rows. The new target labels are fixed throughout.
[Alternating-cycle implementation](fixed_margin_anchor_transport.md#repairing-the-exceptional-rows-and-filling-two-rectangles)

The number of touched labels on either axis is \(O(s+(t+4)H)=O(s)\).
There are \(O(s^2)\) mutable cells on these labels. The cycle
implementation uses at most \(O(s^2)\) switches, since a cycle
of length \(2k\) takes \(k-1\) switches. Every new failed pair
touches an edited label, so each intermediate state has \(O(ns)\)
failed pairs on either axis. The retained principal block also gives a
lower bound. At least \(k=4M-O(s)\) native rows are untouched,
and are perpendicular on the first \(4M\) columns. The Gram of
their unit-normalized tails has trace \(k\), rank at most \(4s\)
and entries of absolute value at most one. It leaves at least
\(k(k/(4s)-1)/2\) nonorthogonal pairs. The same statement holds on
columns. This gives \(p_r,p_c\gg 1/s\) on the entire path. Thus the
larger collection of repaired labels still cannot reach
\(1/(n-1)\) while this many native labels stay untouched.

For the endpoint assertion at all large orders write \(n=d(4u)\)
with \(u\) odd and \(d\) a power of two. Tensor a repaired endpoint
at \(4u\) with the order-\(d\) Sylvester matrix. The number of clean
labels on each axis is multiplied by \(d\), and each pair fraction
is multiplied by \((4u-1)/(4du-1)\). This retains the stated
upper bound and gives \(\gg\log n\) clean labels on each axis
when \(u\) is large. For each of the finitely many smaller odd
parts, the [eventual dyadic existence theorem](symmetric_hadamard_orders.md)
gives a full matrix for all sufficiently large \(d\).
