# Completing a fourth-root square from two panels

Let \(N=t+w\), and suppose all \(N\) rows of a left panel \(A\) of width
\(t\) have been chosen. Each entry is a fourth root of unity and
\(A^*A=NI_t\). How many right-hand rows must we find? At the four-bank
step from order \(N-4\), two of the four groups can be left blank.
The other \(N/2+1\) rows determine their entries. The final entries
must pass an arithmetic test. A simpler formula applies when only
one group is omitted.
[Four-bank construction](quaternary_donor_banks_on_one_panel.md#an-exact-four-column-increase-from-completed-local-banks)

## Recovering an entire group

Let \(D\) be a nonempty set of \(d\) row indices such that
\(A_D A_D^*=tI_d\), and write \(G\) for the remaining indices.
Suppose the fourth-root right rows \(B_G\), each of length \(w\), give
an orthogonal frame \([A_G\mid B_G]\) of row norm \(\sqrt N\).
There is exactly one complex matrix \(Z\) which gives a square with
Gram \(NI\) while keeping all these entries and the given left panel.
In row order \(G,D\) its missing right block is
\[
             Z=-A_D A_G^* B_G/t .
\]
In particular, there is a fourth-root completion keeping the left
panel exactly when **every entry** of \(-A_D A_G^*B_G\) is congruent
to \(t\) modulo \((1+i)t\) in \(\mathbb Z[i]\).

To prove the formula, set \(X=A_GA_D^*\). Since
\(A_G^*A_G=NI-A_D^*A_D\), we have \(X^*X=twI_d\) and
\(A_GA_G^*X=wX\). Orthogonality on \(G\) gives
\(B_G B_G^*=NI-A_G A_G^*\), hence \(B_GB_G^* X=tX\).
Now \(Z=-X^*B_G/t\) gives \(B_G Z^*=-X\) and \(ZZ^*=wI_d\).
These are the cross and diagonal blocks of the required row Gram.
Conversely, column orthogonality gives \(A_G^*B_G+A_D^*Z=0\).
Multiplying on the left by \(A_D\) proves uniqueness. The congruence
says precisely that \(Z\) is Gaussian integral with each entry
nonzero modulo \(1+i\). Each squared magnitude is then at least one,
and each row has squared norm \(w\), forcing every entry to be a
Gaussian unit. All four units give the stated residue.

At the four-bank step write \(t=2s\), so \(N=2t+2\) and \(w=t+2\).
The old four local donor squares give \(A\) from their unused rows.
Omit the largest group. It contains at least \(\lceil N/4\rceil\)
indices and its left rows are perpendicular. It therefore suffices
to construct the other three groups of right rows, at most
\(\lfloor3N/4\rfloor\) in total, with the displayed congruence.
The computed fourth group is automatically an orthogonal bank. To
repeat the step one must also exhibit local square donors containing
the four right-hand banks. Supplying these three groups and satisfying
the congruence at every odd index remains open.

There is also a sufficient condition on the omitted left rows alone
under which the fourth-root test passes for *every* compatible choice
on the right. It uses their ranks over residue fields at the Gaussian
primes dividing \(t\). [Arithmetic criterion](quaternary_panel_divisibility.md)

## Leaving two of the four groups blank

More generally, \(A_D\) need only have independent rows.
Set \(R=A_D A_D^*\) and \(X=A_GA_D^*\). Direct multiplication gives
\(X^*X=NR-R^2\) and \(B_G B_G^* X=XR\). It follows that
\[
                 Z=-R^{-1}X^*B_G,\qquad
                 B_GZ^*=-X,\qquad ZZ^*=NI_d-R .
\]
The diagonal of the last matrix is \(w\). The pivot formula is often
smaller. Choose \(d\) column indices \(J\) with
\(F=(A_{D,J})^*\) invertible. Column orthogonality on \(J\) gives
\[
             (\det F)Z=-\operatorname{adj}(F)(A_{G,J})^*B_G .
\]
Every entry on the right must be congruent to \(\det F\) modulo
\((1+i)\det F\). This condition is again sufficient by the row norms.
For any given tight left panel one can omit \(t\) independent rows
by taking its pivots. The four-bank case allows them to be chosen as
two whole groups.

Indeed, let \(r_i\) be the four old local counts at width \(t=2s\).
Their sum is \(2t-2\), and any two used subspaces intersect only at
zero since their projections sum to at most \((2-2/t)I\). Some pair
has \(r_i+r_j=t\): otherwise every pair has size at most \(t-1\),
so each pair and its opposite both sum to \(t-1\), forcing all four
counts to equal the noninteger \((t-1)/2\). The two used subspaces
of a pair summing to \(t\) span the whole space. Their orthogonal
complements are precisely the spans of the unused donor rows on the
two groups and have zero intersection as well. Together these unused
rows give the invertible \(t\)-row block \(A_D\). It suffices to
supply two banks totaling \(w=t+2\) right-hand rows on the other
groups and satisfy the pivot congruence. In each recovered group the
right rows are automatically perpendicular, by the within-group
entries of \(NI_d-R\). To obtain another induction step one still
needs local completions of the recovered banks.

For this choice of \(D\) the local obstruction at the Gaussian prime
\(1+i\) can be computed from a single binary relation. When it
fails, the even entries of the forced block occupy a rectangle of
row and column indices. At the other Gaussian primes one must still
check integrality. [Proof of the parity test and its rectangle](quaternary_panel_parity.md)

## Matching phases before computing the missing entries

Often the right-hand rows are supplied only up to a phase on that
panel. Give row \(j\) phase \(i^{x_j}\). Put \(a_{jk}=A_jA_k^*\)
and \(b_{jk}=B_jB_k^*\) for two proposed rows in \(G\).
If both scores vanish, the rows fit for every choice. If precisely
one vanishes, or if \(-a_{jk}/b_{jk}\) is not a fourth root when
both are nonzero, they cannot fit. Otherwise the pair prescribes
\(x_j-x_k\) modulo four. These requirements are consistent exactly
when the directed differences sum to zero around every cycle.
Propagating phases on a spanning forest checks this and leaves one
free phase per connected component.

For reference phases satisfying the differences, let \(L_C\) be the
contribution from component \(C\) to the numerator of \(Z\). When the
omitted left rows are perpendicular we have \(L_C=-A_D A_C^*B_C\)
and denominator \(\delta=t\). In the general pivot formula,
\(L_C=-\operatorname{adj}(F)(A_{C,J})^*B_C\) and \(\delta=\det F\).
Here \(B_C\) includes its reference phases. The remaining test is
\[
             \sum_C \alpha_C L_C\equiv \delta\mathbf 1_{d\times w}
                   \pmod{(1+i)\delta},\qquad \alpha_C\in\{1,i,-1,-i\}.
\]
Here \(\mathbf 1_{d\times w}\) is the all-ones matrix. One component
phase may be fixed because multiplication by any fourth root
preserves the congruence. A successful assignment makes each missing
entry a Gaussian integer congruent to one modulo \(1+i\). Its squared
norm is then a positive integer. Each row has squared norm \(w\) and
has \(w\) entries, so every entry is a fourth root.

There is an additive obstruction even before choosing the phases.
Set \(D=\delta\mathbf 1_{d\times w}-\sum_C L_C\). If any entry of
\(D\) is indivisible by \(1+i\), the congruence fails. Otherwise work
in the finite module \((\mathbb Z[i]/(\delta))^{d\times w}\). For a
free component, the four possible coefficients
\((\alpha_C-1)/(1+i)\) are \(0,i,-1+i,-1\). Thus \(D/(1+i)\) must
belong to the additive subgroup generated by \(-L_C\) and \(iL_C\)
for the free components. More precisely, it must be a subset sum of
this list, with each generator available once. This last test is
necessary and sufficient.

The implementation tests the original congruence by splitting the
\(c-1\) free components into two halves. To represent a Gaussian
integer \(z\), write \(z\overline\delta=A+iB\) and \(h=|\delta|^2\).
Use the key \((A+B,A-B)\bmod 2h\). Indeed the real and imaginary
parts of \(z/((1+i)\delta)\) are \((A+B)/(2h)\) and
\((B-A)/(2h)\). Two entries have the same key exactly when they
are congruent, and the key of \(\delta\) is \((h,h)\). Entrywise
keys add, so one table of partial sums per half suffices. A pair
whose keys add to the target yields the phases, while exhaustion
certifies infeasibility. Equal keys share one witness. Each table
uses at most \(4^{\lceil(c-1)/2\rceil}\) keys, independent of the
number of missing rows. The size of each key depends on \(d,w,\delta\).
A connected graph still requires only the one fixed assignment.
[Phase selector](../code/quaternary_panel_phases.py) · [Comparison with direct enumeration](../tests/test_quaternary_panel_phases.py) · [Exact group recovery](../code/quaternary_panel_gluing.py) · [End-to-end tests](../tests/test_quaternary_panel_gluing.py)

### Only shared prime factors can obstruct a balanced join

Suppose \(D\) consists of \(t\) rows and \(F=A_D^*\) is invertible, as
when two balanced groups are omitted. Then \(G\) has \(w\) rows. Fix a
coherent choice of their right phases. Write \(\mathcal O=\mathbb Z[i]\),
\(\pi=1+i\), \(L=-A_G^*B_G\), and let \(J\) be the \(t\)-by-\(w\)
all-ones matrix. The forced right block satisfies \(FZ=L\). The test
for this particular join is the vanishing of a homomorphism of finite
\(\mathcal O\)-modules,
\[
  \Phi:\ \mathcal O^w/B_G^*\mathcal O^w
       \longrightarrow \mathcal O^t/\pi F\mathcal O^t,\qquad
  [x]\longmapsto [(L-FJ)x].
\]
The target is finite because \(F\) is invertible. For the source,
\(NI_t-A_G^*A_G=A_D^*A_D\) is positive definite, so every singular
value of \(A_G\) is strictly below \(\sqrt N\). Thus
\(B_GB_G^*=NI_w-A_GA_G^*\) is positive definite and \(B_G\) is
invertible as well.

To check that \(\Phi\) is well defined, use the same two Gram
identities to compute
\[
    (L-FJ)B_G^*=F(-A_DA_G^*-JB_G^*).
\]
Each entry in the parentheses is the negative of a sum of \(t+w=N\)
fourth roots. That sum is divisible by \(\pi\) because \(N\) is even.
The map vanishes exactly when each column of \(L-FJ\) belongs to
\(\pi F\mathcal O^t\). By invertibility this says \(Z-J\) has entries
in \(\pi\mathcal O\). All entries of \(Z\) then have norm at least
one, and their norms sum to \(w\) in each row. This gives a full
fourth-root square. Conversely every fourth root is one modulo \(\pi\),
so a square retaining the given entries forces \(\Phi=0\).

Smith form makes the individual tests smaller. Let \(f_1,\ldots,f_t\)
be the invariant factors of **\(\pi F\)** and \(b_1,\ldots,b_w\)
those of \(B_G^*\). In the corresponding target and source quotient
bases, an entry \(x_{ij}\) of the map is a residue modulo \(f_i\)
with \(b_jx_{ij}=0\bmod f_i\). Put \(g_{ij}=\gcd(f_i,b_j)\).
Then \(x_{ij}\) is divisible by \(f_i/g_{ij}\), and only the
residue of \(x_{ij}/(f_i/g_{ij})\) modulo \(g_{ij}\) must be tested.
Coprime pairs require no test. At a Gaussian prime present in just
one invariant factor on each side, a single scalar remains, modulo
the smaller of the two prime powers. All these residues must vanish.

The quotient bases can be reused when changing component phases.
Multiplying \(B_G\) on the left by a diagonal matrix of fourth roots
multiplies \(B_G^*\) on the right by an invertible matrix over
\(\mathcal O\), preserving its column lattice. Relative to the
reference phases the representative \(L-FJ\) changes by
\(-\sum_C(\alpha_C-1)A_C^*B_C\). Turning one component at a time
therefore adds its change in the same homomorphism group. This gives
the phase test above with only the common cyclic factors retained.

## When the computed columns can be repaired

Dropping at most three nonflat columns keeps an orthogonal fourth-root
prefix of columns at \(N\equiv2\pmod4\), \(N\ge6\). Completing that
prefix preserves the entire left panel. In particular, if all the
forced entries are Gaussian integers and the parity rectangle above
occupies at most three columns, a square exists. In each column
outside the rectangle all entries have norm at least one; its total
squared norm \(N\) forces every entry to be a unit. The same argument
on rows proves existence if at most three rows meet the rectangle,
though completing rows may change entries of the left panel.

There is a polynomial test that can repair any number of right-hand
columns at once. It allows a unitary change on each of a collection
of disjoint pairs. Suppose more than \(N/2\) rows are already flat,
as they are when two groups of total size \(t\) have been omitted
at \(N=2t+2\). Two columns cannot be proportional on all those rows:
the absolute contribution to their inner product would exceed
\(N/2\), more than the remaining contributions can cancel by
Cauchy–Schwarz. Thus at least two different coordinate ratios occur
there.

If two ratios are adjacent fourth roots, a unitary that keeps their
two row vectors flat can only permute and rephase the columns.
Indeed the two terms in their mutual inner product are one real
unit and one imaginary unit. The sum determines that unordered
pair. Matching the terms and phasing the first row then fixes both
independent rows. If all ratios on the flat rows are opposite, a
column phase makes them \(1,-1\). The two row directions are now
\((1,1),(1,-1)\). After rephasing and permuting output columns, a
unitary keeping these directions flat fixes the first and phases the
second. The only nonmonomial choice, up to these equivalences, is
the quarter turn
\[
                \tfrac12\begin{pmatrix}1+i&1-i\\1-i&1+i\end{pmatrix}.
\]
Its inverse takes a pair of units either to another pair of units,
or to a zero and a Gaussian integer of norm two.

Consequently a nonflat column having any entry outside the units,
zero and \(\pm1\pm i\) cannot be repaired this way. For each
remaining column record its vector of defects \(|z_j|^2-1\) over
all rows. Two nonflat columns must have opposite vectors. They can
be paired exactly when all rows on which both entries are units
have their two entries on the same fixed relative axis, real or
imaginary. This condition makes the displayed turn work on every
row after the input column phase. For each nonzero defect vector and
its opposite, a perfect bipartite matching therefore decides all
repairs in that class. Flat columns stay fixed. The procedure changes
entries on the known right rows but preserves the full row Gram
and every entry on the left. The order-six parity obstruction has
two such columns and is repaired by one turn.
With column repairs enabled the code tests every relative component
phase assignment until a square is found, including assignments
that fail the fixed-column congruence.
[Exact matcher](../code/quaternary_column_pair_repair.py) · [One- and two-pair repairs](../tests/test_quaternary_column_pair_repair.py)

## Repairing up to three assignments without breaking the next step

Suppose instead that all \(N\) matched pairs of rows are supplied,
at \(N\ge6\) congruent to two modulo four. If consistency fails,
one can omit either endpoint of an impossible edge or a vertex of
an inconsistent cycle. Every feasible deletion hits that witness.
Branching to depth three therefore decides in polynomial time if
at least \(N-3\) of the given rows can be matched by phases. The
three-row completion theorem constructs a square from any successful
branch. This test explicitly allows all four phases to be coupled
within a connected component. [Three-row theorem](quaternary_terminal_row_pools.md#why-the-three-missing-lines-are-unique)

If the original left and right panels both have column Gram \(NI\),
and all omitted pairs come from one local bank on each side, the
repair keeps the four-bank induction available. On either side
the missing pieces in a completed square have exactly the same
column Gram as the originally omitted pieces, by subtracting the
contribution of the retained rows. The original pieces are mutually
orthogonal on that side, so the new pieces are an orthogonal basis
of the same subspace with the same row norms. In either local donor
we may replace the omitted pieces by this basis. All the other rows
of the donor stay perpendicular to it. In the old donor, only
previously unused rows were altered. In the new donor, the completed
square now uses a subset of the updated rows. Thus the old input
remains valid and the new output can feed the next step.
[Executable transfer](../code/quaternary_four_bank_transfer.py) · [Consecutive transfers and repairs](../tests/test_quaternary_four_bank_transfer.py)

On whichever local side has width \(2\bmod4\) and width at least six,
its updated basis occupies the same projective lines as before. Delete
the affected lines from the local completed donor. With at most three
rows missing the flat completion is unique up to row order and phases
(for fewer than three, delete additional rows and then restore them).
Thus genuine changes of donor lines are confined to the other side.
