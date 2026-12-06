# Choosing the missing columns across four donor squares

Write \(N=2t+2\), with \(t\ge2\) even, and put \(w=t+2\). The new
real Hadamard order would be \(2N\). At the four-bank step the unused
rows of the four old donor squares form a fourth-root panel \(A\) of
size \(N\)-by-\(t\) with \(A^*A=NI_t\). Fix four full donor squares of
width \(w\), and initially fix the correspondence between the rows of
\(A\) and the selected rows of those donors, including their phases.
Each new donor may independently permute its columns and multiply
them by fourth roots. The aim is to construct \(w\) new columns that
complete \(A\) and leave four complete local donors for the next step.
[Derivation of the left panel](quaternary_donor_banks_on_one_panel.md#an-exact-four-column-increase-from-completed-local-banks)

**There are at most \(4w^2\) candidate column lines.** This bound
includes every relative column permutation. Finding \(w-3\) mutually
perpendicular candidates already supplies a full square. With the
donor multiplicities respected, finding \(w-1\) also supplies all four
donors for a further transfer. The arithmetic to list the candidates
is polynomial in the width. Deciding which candidates go together can
take exponential time. A separate, polynomial test on the same list
can certify independently sampled families that reach the terminal
three columns.

## Listing the candidates

A column restricted to a bank must coincide, up to phase, with the
restriction of a column of that bank's donor. Record these projective
directions and their multiplicities. There is a pair of groups \(D\)
with \(t\) rows for which \(F=A_D^*\) is square and invertible.
Denote the other two groups by \(1,2\). Their heights sum to \(w\).
They are both nonempty, since a group has at most \(t\) members.
[Existence of the pivot](gluing_quaternary_panels.md#leaving-two-of-the-four-groups-blank)

On group 1 choose one projective column \(u\), normalized at its first
entry. On group 2 choose one normalized column \(v\) and a phase
\(\alpha\in\{1,i,-1,-i\}\). Orthogonality to the fixed columns gives
the missing entries uniquely:
\[
            z_D=-F^{-1}(A_1^*u+\alpha A_2^*v).
\]
Keep this column exactly when every forced entry is a fourth root and
the restriction to each omitted group has one of its donor directions.
Every possible column line occurs once, since its restrictions to
groups 1 and 2 determine the three choices. If the two groups have
\(h_1,h_2\) directions, the number of trials is \(4h_1h_2\le4w^2\).
The inverse can be evaluated once. Sums and entry tests then use
Gaussian integers with one common denominator.

## How many columns finish the step?

A selection respects the donor multiplicities if it uses each direction
in a group at most as often as that direction occurs in the donor.
This is exactly what is required to realize the chosen columns
simultaneously by local column permutations and phases. Match the
occurrences within each direction separately. Different directions
use disjoint donor labels.

For \(w-3\) perpendicular choices, the \(t\) given columns and the
new columns form an \((N-3)\)-row quaternary frame after transposition.
The three-row theorem completes it. This assertion about the square
even allows repeated donor labels, since its proof only uses the
columns themselves. [Three-row completion](quaternary_adjacent_column_completion.md#an-elementary-completion-for-the-last-three-rows)

For a multiplicity-respecting selection of \(w-1\) columns, first
perform the partial permutations in all the local donors. Fill the
last global column. Within each group the full right rows have Gram
\(wI\), because the global square has Gram \(NI\) and the left rows
in that group have Gram \(tI\). The same local Gram is obtained from
the donor. Subtract the outer products of the \(w-1\) matched columns.
The remaining outer products are equal. In a nonempty group this
means that the last restriction differs from the unused donor column by
just one fourth root. Apply that phase to the entire donor column.
An empty group imposes no restriction. This proves the reusable step.
At two or three missing columns the candidate square always exists,
and an exact suffix test may also provide the four local completions.
[Recovering donor suffixes](../code/quaternary_donor_column_completion.py)

There is an exact packing algorithm for the reusable step. Let \(K\)
be the number of candidates. Starting with all of them, a conflicting
pair forces at least one of its two members to be dropped. If instead
a direction of capacity \(b\) occurs too often, branch on dropping
one member of any chosen \(b+1\) occurrences. Stop when the remaining
columns satisfy both tests or too few remain. In a nonempty local
bank of height \(r\), a direction has capacity at most
\(\lfloor w/r\rfloor\). Indeed the restricted donor columns form
a frame with operator \(wI_r\), and a single column has squared norm
\(r\). At \(w\ge14\) the four-bank counts give \(r\ge w/2-2>w/3\).
Thus every branch has at most three children. For \(K\ge w-1\) the
reusable search costs \(3^{K-w+1}\operatorname{poly}(w)\), with a constant
factor for the final unsuccessful level. Allowing three terminal columns
gives the analogous depth \(K-w+3\). This bound can be small when few
candidates pass the entry tests.

## Independent sampling at the prescribed order

Choose one new bank as an anchor for the labels. Give each of its
\(w\) physical column positions the pool of candidate lines with its
required local direction. Select up to three positions to leave for
terminal completion. Optionally fix a single candidate in a retained
position, then keep only perpendicular lines at the other positions.
Every line in every pool is already perpendicular to all \(t\) fixed
columns.

With uniform independent sampling from the nonempty retained pools
\(C_j\), compute
\[
 p_{jk}=\frac{\#\{(y,z)\in C_j\times C_k:y^*z\ne0\}}
                  {|C_j|\,|C_k|}.
\]
If \(\sum_{k\ne j}p_{jk}\le1/4\) for every \(j\), redraw both
choices of a conflicting pair until the columns are perpendicular.
The algorithm terminates almost surely and uses at most \(k/2\) pair
redraws on average for \(k\) retained positions. Only pairs incident to
one of the two changed positions need to be retested. Transpose the
result, fill the zero to three remaining columns, and transpose back.
The implementation tries every anchor bank, every permitted omission
and, if needed, each single-column pin. The certificate records the
actual domains and the exact rational conflict sums.
[Resampling proof](sections_of_sign_tensors.md#when-a-row-dependent-section-works) · [Pegden, Theorem 1.4](https://www.math.cmu.edu/~wes/pdfs/algimp.pdf#page=3)

The sampled columns can repeat local labels in the other banks. A full
right bank of height at least \(w/2\) whose column directions all
occur in its donor still has a full local completion. An additional
bipartite-graph check applies below half height. These tests concern
reuse at the next width. The current square follows as soon as the
sampled columns are perpendicular. [Local completion with repeated directions](quaternary_donor_column_types.md)

## How many extra conflicts do two donor labels leave?

Consider filling a table with one candidate at some cells \((i,j)\),
where \(i\) and \(j\) are physical column labels of two different
donors. The candidate must have the indicated projective restriction
in each of those banks. Take \(q\) distinct labels in each bank.
The labels within a bank may represent repeated projective types.
Suppose each type represented in either bank has multiplicity at
most two and each bank has height greater than \(w/3\). These
hypotheses hold for the four-bank sizes above when \(w\ge14\).
Put \(q=w\) or \(q=w-1\).

If a permutation picks \(q\) available and mutually perpendicular
cells, then all selected columns belong to a full square. For
\(q=w-1\) use one-column completion. Any other candidate that is
*outside* this completed basis has nonzero inner product with at
least four of its right columns. Indeed if there were only three,
omit those columns, padding the omission to three if necessary.
The remaining prefix has precisely the three omitted projective
lines eligible, by [uniqueness at deficiency three](quaternary_terminal_row_pools.md#why-the-three-missing-lines-are-unique).
Every candidate is perpendicular to the left columns. At most one
of the four right columns is missing from the permutation, and at
most two selected cells share a position or label with the proposed
cell. Thus every outside candidate conflicts with a selected cell
even *after* ignoring conflicts involving a repeated label.

Write \(K\) for the number of filled cells. A single projective
line has at most two possible labels in each bank and so occupies
at most four cells. At least \(K-4w\) cells therefore have such an
extra conflict with **each** successful permutation. This yields a
numerical obstruction to using the [sparse permutation test](quaternary_rows_with_shared_group_choices.md#choosing-distinct-labels-with-additional-exclusions)
at the last step. Mark the holes and all conflicting pairs with
different row and column labels. Denote the set of marked pairs by
\(\mathcal F\). If (1) in that test held with parameter \(\theta\),
the output would be a successful permutation, with each cell
selected with probability at most \(e^{2\theta}/q\). Counting
incidences of outside cells with selected conflicting cells then gives
\[
        K-4w \le \frac{2e^{2\theta}}q\,|\mathcal F|.
\]
The row loads in (1) give separately
\[
 K\ge(1-\eta)q^2,\qquad
 2|\mathcal F|\le\theta e^{-4\theta}q^2(q-1),
 \qquad \eta=\theta e^{-2\theta}\le 1/(2e).
\]
Together these would require \(q^2-4(q+1)\le\eta(2q^2-q)\),
which is impossible for \(q\ge8\). Hence broad two-label tables
cannot reach either terminal height by that test. The conclusion
allows an exact square to exist and allows the table itself to
contain a successful permutation. Pinning rows or restricting to
different, smaller domains changes the test.

There is a direct obstruction even for a third label with large
collision probability. Suppose \(w-1\) pairwise perpendicular
cells use distinct labels on both axes. Fix the one row label they
omit. Any cell in this row conflicting with at most two selected
columns is among the completed basis lines, by the same uniqueness
argument. In the completed right block at most two basis lines have
the fixed row's donor type, since the local frame operator is \(wI\)
and the squared column norm is the bank height \(r>w/3\). Each
line can represent at most two column labels on the other axis.
**At most four filled cells in this omitted row can conflict with
at most two selected columns.**

For example, suppose every cell of a \(w\)-by-\(w\) table carries
a symbol, each occurring at most once per row and column, and conflicts occur only
when row, column or symbol is repeated. Any partial transversal
of size \(w-1\) selects perpendicular columns. In its omitted row
every cell conflicts with at most one selected column of the same
column label and one of the same symbol. The bound of four rules
this out for \(w>4\). For all sufficiently large \(w\), every such
Latin array has a partial transversal of this size, regardless of its
number of symbols. Thus no such four-bank table can exist in that
range. [Montgomery, Theorem 1.3](https://arxiv.org/pdf/2310.19779#page=3)

## A linear bound on the remaining scalar equations

The following reduction is useful when selecting candidates by integer
linear equations. For each candidate \(y\), let \(x_y\) be its
multiplicity. Impose the prescribed number of occurrences of each
projective direction in each of the four banks. The global Gram equation
is
\[
             \sum_y x_y yy^*=NI-AA^* .
\]
A nonnegative integral solution gives a reusable square. Indeed the
trace gives \(\sum x_y=w\), and the right side is \(N\) times the
rank-\(w\) projection onto the perpendicular complement. The \(w\)
columns counted with those multiplicities therefore form an orthogonal
basis of the complement. In particular none repeats.

Once the four sets of counts hold, **at most \(2w-2\) additional
real scalar equations** suffice for the global Gram identity. To see
this, choose an isometry \(V\) from \(\mathbb C^w\) onto \(\ker A^*\).
For group \(g\) write \(V_g\) for its rows and \(r_g\) for its
height. Since \(V V^*= I-AA^*/N\), we have
\(V_g V_g^*=(w/N)I_{r_g}\). The projections
\(P_g=(N/w)V_g^*V_g\) have ranks \(r_g\) and sum to
\(\lambda I_w\), with \(\lambda=N/w<2\). The Gram discrepancy
is \(V D V^*\) for a Hermitian \(D\). Each diagonal group block
is zero by the counts, or equivalently \(P_g D P_g=0\).

These group conditions have exactly \(\sum_g r_g^2\) independent
real equations. In the adjoint map one adds Hermitian
\(X_g=P_g X_g P_g\). For \(g\ne h\), their Frobenius inner product
is also the inner product of \(X_gP_h\) and \(P_gX_h\). Cauchy–Schwarz
and \(\sum_{h\ne g}\|X_gP_h\|_F^2=(\lambda-1)\|X_g\|_F^2\) give
\[
     \Big\|\sum_g X_g\Big\|_F^2
           \ge (2-\lambda)\sum_g\|X_g\|_F^2.
\]
The adjoint is injective. The remaining dimension is
\(w^2-\sum_g r_g^2\), at most \(2w-2\): four integer counts summing
to \(2w-2\) have their smallest sum of squares at \((w/2,w/2,w/2-1,w/2-1)\).
One may select a determining list
of real or imaginary entries by rational elimination on the Gaussian
integer outer products. The bound does not imply that the integer
equations admit a solution.

There is also a direct integer calculation on the candidate list. Augment
each matrix \(yy^*\) by its four indicators of donor type, and augment
the target projection by the required type counts. Write the resulting
columns as \(v_i\) and the target as \(b\). Their real Gram entries are
\[
 L_{ij}=|y_i^*y_j|^2+\#\{g:\text{the two types agree in bank }g\}.
\]
Write \(h_i=\langle v_i,b\rangle\). The two equations
\(Lx=h\) and \(h^{\mathsf T}x=\|b\|^2\) are together equivalent
to the full target equation: substituting them in the squared norm
of the residual gives zero. All numbers here are integers. If there
are \(f\) free variables after rational elimination, trying zero or
one at those \(f\) positions lists every possible projective column
set in \(2^f\operatorname{poly}(K,N)\) time. A nonintegral forced
coordinate or an inconsistent system excludes this donor orbit. At
width ten the twelve candidates give just one free variable; at width
fourteen the eight candidates have no free variable. This equality
test also avoids mistaking a fractional tight frame for a square.

## When nonnegative column weights give an actual transfer

Impose the Gram and four donor-count equations above and require the
weights \(\alpha_y\) to be nonnegative. Every feasible weight is at
most one. Apply the Gram equation to the unit vector \(y/\sqrt N\);
its own contribution already uses \(\alpha_y N\) of the available
\(N\). A weight equal to one is therefore perpendicular to every
other positive-weight line. The weights sum to \(w\).

**A feasible solution with at most \(w+2\) positive weights is itself
integral.** There is also a rounding criterion for larger supports.
Let \(\tau\) be the total weight outside the \(w\) largest entries.
If \(\tau<1\), those \(w\) columns make a square with all four
prescribed donors.

At every sufficiently large width this integrality statement extends
to \(w+3\) positive weights, for arbitrary bank types. With at most
\(w+4\) positive weights the given prefix and unit columns still extend
to a full square. The terminal step can require different donors.
More generally, with \(w+d\) positive weights for fixed \(d\ge2\),
at most \(2d-2\) dimensions remain after adjoining the unit-weight columns.
[Proof from the normalized Gram and the four-row completion graph](few_extra_donor_columns.md)

For the rounding criterion, switch the largest \(w\) weights to one
and the rest to zero. The total positive change and total negative
change each have magnitude \(\tau\), so the sum on any subset changes
by at most \(\tau\). The donor counts already are integers. For any
pair \(i,j\) of distinct physical rows, each fourth-root product
\(z=y_i\overline{y_j}\) has both \(\Re z+\Im z\) and
\(\Re z-\Im z\) in \(\{1,-1\}\). Orthogonality requires exactly
\(N/2\) positive signs in each test over all columns, including the
fixed left columns. Thus both tests prescribe integer subset counts
on the candidates. After rounding every count still equals its target.
The same argument accepts approximate weights in \([0,1]\) with sum
\(w\): if their largest absolute error on any of these subset counts
or donor counts is \(\epsilon\), it suffices that \(\epsilon+\tau<1\).

To prove the assertion about sparse solutions, only the orthogonal
quaternary left columns are needed. It holds for *any* nonempty
orthogonal prefix at physical width \(N\equiv2\bmod4\). Remove all
zero weights and move the unit-weight columns into the prefix. Write
\(X\) for the resulting prefix, \(U=(\operatorname{ran}X)^\perp\)
for its complement, and \(s=\dim U\). If fractional weights remain,
there are \(s+d\) distinct projective lines \(y\) with
\(0<\alpha_y<1\), for \(1\le d\le2\). Define
\[
   S=\sum_y(1-\alpha_y)yy^*
    = XX^*+\sum_y yy^*-NI .
\]
Its range is \(U\), its diagonal is \(d\), and the second expression
shows that its entries are Gaussian integers. There are \(N+d\) flat
columns in that expression. Since \(N\) is even, reducing modulo two
gives bits \(c_i\) such that
\[
    S_{ij}\equiv d+(1+i)(c_i+c_j)\pmod{2\mathbb Z[i]} .
\]
Indeed the residue of each fourth root of exponent \(e\) is
\(1+(1+i)(e\bmod2)\), unchanged under conjugation. For \(d=1\)
every entry of \(S\) is nonzero of modulus at most one and is hence
a unit. Equality in Cauchy–Schwarz makes its rank one. A line
cannot contain the required two distinct projective directions.

For \(d=2\), realize \(S/2\) as the Gram of unit vectors indexed by
the physical rows. Within a color \(c_i\) two such vectors are
perpendicular or parallel with fourth-root ratio. Across colors
their squared absolute inner product is \(1/2\). If both colors
occur, either color has at most two distinct directions by Bessel's
inequality. If a color has two, they are perpendicular and every
vector of the other color lies in their span by equality in Bessel's
inequality. Thus \(s\le2\).

In fact a strictly fractional resolution on distinct lines of
rank at most two cannot occur here. In rank two, choose independent
flat words spanning the space, and dephase the first to ones. If
the second word takes at least three different values, a flat
combination \(a+by_j\) forces \(\Re(\overline a b y_j)\) to be
constant on three points of the circle. Hence \(ab=0\), so the
two original lines are the only possibilities and a tight
resolution on them has both weights one. If the second word takes
two values, the space is the span of the two class indicators.
Constant diagonal \(2/N\) of its projection forces both class
sizes to equal \(N/2\). Orthogonality of a fixed flat column to a
class indicator would require a sum of that odd number of Gaussian
units to vanish. This is impossible modulo \(1+i\).
[Rank-two flat resolutions](quaternary_small_components.md#what-fractional-tightness-alone-gives)

If there is only one color, distinct physical directions in the Gram
of \(S/2\) are perpendicular. After rephasing coordinates by fourth
roots, \(U\) is exactly the span of the indicators of its \(s\)
direction classes. The diagonal of \(N\Pi_U\) is \(s\), so the
classes have common size \(N/s\), even by perpendicularity to a
fixed flat column. The case \(s=1\) is impossible by distinctness.
Between different classes \(S+N\Pi_U=\sum_y yy^*\) vanishes. This
sum has \(s+2\) unit summands on each cross-class entry, forcing
\(s\) even. Then \(4\mid s(N/s)=N\), a contradiction.

The support test can sometimes be decided before finding a vertex.
If the augmented Gram and type columns \(v_y\) above span a real
space of dimension at most \(w+2\), every feasible vertex has at
most \(w+2\) positive coordinates. Otherwise a linear dependence
among the positive columns permits a small move of either sign
preserving feasibility. Thus in this case the nonnegative linear
program decides the reusable transfer.

There is a bound even when the excess \(d\) is larger. In bank \(g\),
subtract the prescribed multiplicity of each type from its number
of positive representatives in the catalogue. Each difference is
an integer equal to the sum of \(1-\alpha_y\) over that type.
The differences sum to \(d\). At most \(d\) types in each bank
therefore meet any fractional column. The two retained pivot banks
determine each full column linearly. The fractional span has
dimension at most \(2d\), since the fractional columns restrict to
spans of dimension at most \(d\) in each pivot bank. At most
\(4d^2\) distinct fractional candidates can occur, by the same
projective enumeration used to build the catalogue. These bounds
apply to a supplied feasible solution; no sparsity or positivity
assumption is known for a general sequence of widths.

There is an exact way to search the remaining donors that can also use
lines of weight zero. Keep the unit-weight columns and subtract them
from all four banks' type counts. In every bank at most \(d\) types have
a nonzero count left. Indeed each such type contains a fractional line,
and the excess of its positive support over its required count is a
positive integer. The excess over all types in the bank is \(d\).
Consequently both pivot banks together leave at most \(4d^2\) candidate
lines, even after admitting all the zero-weight alternatives. A specified
remaining type in one pivot bank has at most \(4d\) choices. Choose an
unfilled type with the fewest choices, try each candidate in turn, and
remove its conflicts and the exhausted types. At depth \(s-1\) the last
column follows from the equal local Grams. Since \(s\le2d\), this decides
whether any reusable transfer keeps the unit weights in
\((4d)^{2d}\operatorname{poly}(N,K)\) operations for \(d>0\).
The integral case is direct. A negative answer concerns just those fixed
columns. [Exact completion from fractional weights](../code/quaternary_donor_column_pools.py)

In fact the surplus gives a lower bound on how many new lines may be
needed. No more than \(d\) of the strictly fractional lines can be
mutually perpendicular. Normalize these \(s+d\) vectors to unit length
and scale each by the square root of its weight. Their Gram \(P\) is
a rank-\(s\) projection by the resolution identity. On an orthogonal
subset \(J\), the principal block of \(I-P\) is diagonal with entries
\(1-\alpha_j>0\). Its rank is \(|J|\), whereas \(I-P\) has rank \(d\).
Consequently a full square keeping the unit columns uses at least
\(\max(0,s-d)\) directions outside the positive support. Reaching the
last three requires at least \(\max(0,s-d-3)\) such directions.
When this bound is positive, changing the sampling probabilities on
the original support cannot suffice.

The distinction occurs in a literal donor system. At physical width six,
a feasible vertex assigns weight \(1/2\) to eight of the sixteen lines.
Its positive support contains no four perpendicular lines satisfying
the donor counts, as can be checked on all seventy four-element subsets.
The search above finds a reusable square by admitting lines of weight
zero. [Replay of the fractional point and the completed square](../tests/test_quaternary_donor_column_pools.py)

If one bank has distinct projective column directions, \(s\le d\).
Its remaining counts are all one, so its at most \(d\) remaining types
account for every one of the \(s\) columns. Such a bank always exists
at \(w\equiv2\bmod4,\ w>2\). The four heights sum to \(2w-2\), so some
bank has at least \(w/2\) rows. Above half height two donor columns
cannot agree up to phase. At exactly half, agreement forces them to
have the opposite relative phase on the other half by orthogonality.
After dephasing, a third donor column would then sum to zero on each
of two odd halves, which is impossible.

It follows that at these widths, or whenever one bank has distinct
directions, a feasible resolution with \(d\le3\) is already integral.
After fixing the unit columns, at most three dimensions remain.
At physical width \(N\equiv2\bmod4\) the three-dimensional suffix
contains only the three lines of its unique completion. The
one- and two-dimensional cases follow from the argument above.
For \(d\le5\) a full square is guaranteed. At four missing columns any
eligible line suffices, and at five missing columns the positive
resolution supplies at least five distinct lines, whereas two suffice.
The square obtained from these terminal criteria can require new local
donors. [Uniqueness and terminal criteria](quaternary_terminal_row_pools.md) ·
[Small components of a feasible weight solution](quaternary_small_components.md#rounding-all-the-components-of-a-prescribed-complement)

The exact solver extracts a vertex in the box \(0\le\alpha\le1\),
then tests its largest \(w\) coordinates. The physical orders ten
and fourteen give reusable vertices, including after the independent
column permutations in the tests. An incompatible choice of proposed
rows at ten has infeasible weight equations.
[Solver](../code/quaternary_donor_column_pools.py) · [Replays](../tests/test_quaternary_donor_column_pools.py)

## What information has to be supplied?

With one literal right column already prescribed, each bank has at
most \(w\) choices of which donor column supplied it. For fixed row
labels that choice determines every row phase in the bank. More anchors
can identify the row labels as well. In an existing transfer,
\(\min(w,\lceil2\log_2 w\rceil+2)\) suitably chosen columns distinguish
all donor rows by their restricted directions in each bank.
The anchor search lists all allowed row correspondences and phases, and
then tests the column catalogue while keeping the anchors.
[Recovering rows from anchors](quaternary_donor_anchors.md)

Strong induction on odd indices can supply the *orders* of the proposed
local squares: write the smaller even width \(w=2^a b\) with \(b\)
odd, and double a square of width \(2b\) by Walsh factors. When \(b=1\)
an ordinary Walsh square suffices. The induction would still need a
compatible four-bank state at the preceding width and suitable row
assignments and flat columns for the new state. Some tight panels have
no eligible column at all. Eligibility and the conflict bound therefore
need a proof for a chosen sequence of states.

The exact replays include independent permutations that defeat the
fixed-column phase test at widths ten and fourteen. The catalogue finds
a full locally reusable square in both cases. At width ten, pinning one
column produces two more positions with two independent choices apiece.
All four combinations reach the terminal three columns. These checks
establish the claimed operations for supplied inputs.
[Catalogue, sampling and packing](../code/quaternary_donor_column_pools.py) · [Exact tests](../tests/test_quaternary_donor_column_pools.py) · [Polynomial fixed-column phase search](quaternary_panel_column_phases.md)
