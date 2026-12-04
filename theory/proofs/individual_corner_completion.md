# Completing a sign corner with one undetermined orthogonal direction

Let \(4\mid n\). Prescribe \(n-h\) complete sign rows and \(n-w\) complete
sign columns of an \(n\)-square. The two families agree at their
intersections, and each family is mutually orthogonal. In block form the
prescription is
\[
                  X=\begin{pmatrix}A&B\\ F&Z\end{pmatrix},
                 \qquad Z\in\mathbb R^{h\times w}.
\]
The following test concerns these precise signs. Call a missing row
*individually feasible* if its known fragment in \(F\) can be extended
by \(w\) signs to a row perpendicular to every prescribed row. Define
column feasibility by transposition. These tests impose no agreement
between independently chosen words.

Put \(k=\dim\ker B\), which also equals \(\dim\ker F^{\mathsf T}\).
If \(k=1\) and every missing row and column is individually feasible,
**there is a full Hadamard completion preserving the prescription**.
In fact, if every column is feasible, all the individually feasible
rows occur together as sign rows in one real orthogonal completion.
In particular one may leave one row untested. The statements also hold
with the axes exchanged.

## The two possible completions

Use the normalized column map \(X/\sqrt n\). Its action is fixed on the
span of the prescribed column coordinate vectors and the transposes of
the complete prescribed rows divided by \(\sqrt n\). It sends these to
the prescribed normalized columns and the corresponding row coordinate
vectors. The two lists have identical Grams since all their crossings
agree. This defines an isometry of their spans. The perpendicular space
on the domain is the embedded \(\ker B\) on the missing columns. On the
range it is the embedded \(\ker F^{\mathsf T}\) on the missing rows.
The two spaces have equal dimension and every isometry between them
gives an orthogonal completion. [Isometry from prescribed lines](pair_cover_sign_completion.md#proof-and-recovery)

At \(k=0\) the real completion is unique. Feasibility of every missing
row alone then certifies that completion as signed. At \(k=1\) choose
unit vectors \(u\in\ker F^{\mathsf T}\) and \(v\in\ker B\).
Write \(T\) for the missing corner of the prescribed isometry, extended
by zero on the perpendicular space and multiplied by \(\sqrt n\). Then
\(Tv=0,\ u^{\mathsf T}T=0\), and there are just two real orthogonal
corners
\[
                       Z_\pm=T\pm\sqrt n\,uv^{\mathsf T}.
\]
They can be obtained from the boundary by exact linear algebra with
square roots. The native equations for missing row \(i\) fix its
projection onto \((\ker B)^\perp\) as \(T_{i,*}\). The row must have
squared norm \(w\) in the corner. On this affine line the two possible
points are precisely the rows of \(Z_+\) and \(Z_-\), since both have
that norm and the displacement is perpendicular to \(T_{i,*}\). They
coincide when \(u_i=0\). The argument for a column is identical.
Checking individual feasibility therefore requires only two candidate
lines.

## Why the choices agree

Assume all missing columns are individually feasible. Label each active
column \(j\), meaning \(v_j\ne0\), by a branch on which it is a sign
column. The two branches coincide on inactive columns and are signed
there. If the active columns all have one label, that branch is already
a full completion. Otherwise both column labels occur.

Label each individually feasible active row \(i\), meaning \(u_i\ne0\),
by a branch on which it is signed. Feasible inactive rows are signed
in both branches. If all chosen row labels are the same, that branch
contains every feasible row. If there are no active feasible rows the
conclusion holds for either branch. It remains to consider both row
labels and both column labels.

Whenever a row and column have opposite labels, both candidate entries
at their crossing are signs. Their difference is nonzero, so its
absolute value is two. Hence \(\sqrt n\,|u_i v_j|=1\) on both
opposite-label rectangles. This implies that \(|u_i|\) is constant
within each of the two active row classes and \(|v_j|\) within each
active column class. By the product formula, \(\sqrt n\,|u_i v_j|\)
has a single value \(t>0\) on the \(+,+\) rectangle and \(1/t\) on
the \(-,-\) rectangle.

If \(t\ge1\), inspect a row labeled \(+\) in the minus branch. At a
column labeled \(+\) the entry differs from a sign by at least two and
thus has absolute value at least one. At every other column it is
already a sign. Its squared norm equals \(w\), forcing every entry to
have absolute value one. All rows labeled \(+\) are therefore signed
on the minus branch too. For \(t\le1\) the same proof on the \(-,-\)
rectangle puts every row labeled \(-\) on the plus branch as well.
This proves that all feasible rows fit together. The proof includes
singleton label classes. If all but one row are feasible, norm \(h\)
in each missing column forces the remaining entries to be signs too.

## A one-axis arithmetic test

Assume there is at least one prescribed row and all missing rows are
individually feasible. Choose a branch label \(s_i\in\{1,-1\}\) for
each missing row. In the signed square assembled from these rows, the
row Gram equals \(nI\) except for a correction in the missing-by-missing
row block. That correction is exactly
\[
      n\big[(s\mathbin{\odot}u)(s\mathbin{\odot}u)^{\mathsf T}
                      -uu^{\mathsf T}\big].
\]
Indeed the signed corner is \(T+\sqrt n(s\mathbin{\odot}u)v^{\mathsf T}\),
and \(Tv=0\). Compare its row Gram with that of \(Z_+\). Hence rows
\(i,\ell\) with opposite labels have inner product \(-2n u_i u_\ell\).
Normalize a prescribed row to all ones. Each missing row then has
exactly \(n/2\) negative entries, so the Hamming distance between two
of them is even and their inner product is divisible by four.

Make a graph on the support of \(u\), connecting distinct \(i,\ell\)
when \(nu_i u_\ell/2\) is nonintegral. Each edge forces equal labels.
If the graph is connected, the individual row tests alone certify a
Hadamard completion. The test is rational since \(uu^{\mathsf T}\)
is the orthogonal projector onto a rational line. More generally,
the same computation shows precisely which pairs of chosen rows
conflict. All rows within one label class, all inactive rows, and all
originally prescribed rows are mutually perpendicular.

## When the ambiguity bound applies

Let \(U,V\) have orthonormal columns spanning the two kernels, and
extend the prescribed isometry by zero as above. In general the real
corners are \(T+\sqrt n U O V^{\mathsf T}\) for \(O\in O(k)\).
The two terms are orthogonal in Frobenius inner product. Every corner
has squared Frobenius norm \(hw\), because every free row fragment
has squared norm \(w\). Consequently
\[
                         \|T\|_F^2=hw-nk .
\]
Thus \(hw<2n\) suffices for \(k\le1\), even for a rectangular corner.
With \(h=0\) or \(w=0\) the prescribed orthogonal family on that axis
already fills the square. For larger corners one can compute \(k\)
directly.

**Equality gives an unconditional completion at \(k=1\).**
If \(hw=n\) and \(k=1\), then \(T=0\). The free row and column norms
give \(|u_i|=\sqrt{w/n}=1/\sqrt h\) and
\(|v_j|=\sqrt{h/n}=1/\sqrt w\). Both corners
\(\pm\sqrt n\,uv^{\mathsf T}\) consist entirely of signs. No
individual sign-word hypothesis is needed.

**At \(k=2\) and \(hw=2n\), one feasible row and one feasible column
suffice.** Here too \(T=0\). Normalize the rows of \(U\) and \(V\) to
unit length, obtaining planar unit vectors \(a_i\) and \(b_j\). Before
normalization their lengths are \(\sqrt{w/n}\) and \(\sqrt{h/n}\).
All possible corner entries are therefore
\[
                       \sqrt2\,a_i^{\mathsf T}O b_j .
\]
An individually feasible row is a sign vector in \(\ker B\) of squared
norm \(w\). It has the form \(\sqrt w\,V q\), with \(\|q\|=1\), in
column notation. Hence \(|q^{\mathsf T}b_j|=1/\sqrt2\) for every
\(j\). In the plane these unit vectors lie on the two perpendicular
lines at angles \(\pm\pi/4\) to \(q\). One feasible column gives two
perpendicular lines containing all the \(a_i\) as well. An orthogonal
map can take the two right lines to the two bisectors of the left
lines. The displayed corner then has every entry equal to a sign.

## The ambiguity in the grouped density-one frames

The grouped construction supplies many compatible signed rows and columns
with exact normalized margins. It also leaves a large kernel. Before the
two extra lines are matched, let \(G=M+d\) be the number of physical
groups and \(M\) the number of tail coordinates on either axis. There
are \(u_r\) retained row groups and \(u_c\) retained column groups, with
\(u_r,u_c\le M\). Test \(B\) on the subspace of missing-column vectors
constant on each omitted physical group and arbitrary on the tail. This
subspace has dimension \(G-u_c+M\). The physical block maps group
constants to group constants. All rows of a retained group have the same
tail word. The image thus has at most \(u_r\) independent coordinates,
giving
\[
                     k\ \ge\ d+(M-u_r)+(M-u_c).
\]
Prescribing one more row adds one equation. Prescribing one more column
removes one unknown. Together these operations lower \(k\) by at most
two. Discarding surplus retained labels can only enlarge the kernel.
On the standard density-one parameters \(d\asymp N/(\log N)^{2a_*+2}\)
for orders in \([N,2N]\) with \(a_*\) fixed. The retained frames therefore
have \(k\ge d-2\to\infty\). Applying the small-ambiguity results to those
frames would require further compatible lines or a different construction.
[Group and tail equations](scalar_group_two_axis_extension.md#the-two-matching-conditions) ·
[Density-one parameter range](scalar_group_density_one.md#choosing-both-paley-inputs) ·
[What the margin construction supplies](partial_frame_margins.md#nearest-rounding-at-almost-every-admissible-order)
