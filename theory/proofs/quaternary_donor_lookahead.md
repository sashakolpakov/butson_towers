# Choosing the unused donor rows to fit the next transfer

A completed transfer specifies the selected rows of four local donor
squares in physical column order. It can leave more than one choice
for their unused rows. Given one or several proposed columns for the
next step, we decide exactly which of these choices can make the next
left panel perpendicular to the proposals. The allowed changes are
column permutations and fourth-root column phases within each donor
that preserve its selected rows entry by entry. [Four-bank transfer](../code/quaternary_four_bank_transfer.py)

Let $H_g$ be the four quaternary donor squares of width $w$, with
nonempty selected row sets $S_g$ and unused sets $U_g$. Stack the
rows indexed by $U_g$ in bank order, then increasing row-index order,
to obtain the next left panel $A$. Supply a fourth-root matrix $Y$
in this same row order. Its columns can be individual proposed
anchors or the entire proposed right panel. Our target is $A^*Y=0$.

## Which column changes preserve the current square?

Within a bank, two columns have the same direction on $S_g$ if their
restrictions differ by a single fourth-root factor. In a column
permutation that preserves the selected rows after rephasing, each
column must receive a column of its own direction. Since $S_g$ is
nonempty the compensating phase is unique. Assume that every
direction occurs at most twice in that bank. Each two-column class
$\{j,k\}$ then has one Boolean choice. It can be exchanged by
putting $\omega H_g[:,k]$ at $j$ and $\overline\omega H_g[:,j]$
at $k$, where $\omega=H_g[r,j]\overline{H_g[r,k]}$ for any
$r\in S_g$. The classes are disjoint within a bank.

This multiplicity condition holds automatically for a valid
four-bank panel of selected height $2w-2$ when $w\ge14$. Indeed
each selected set has size $s_g\ge w/2-2$ by the four-bank dimension
count. If $m$ columns agree projectively on those rows, phase them to
agree literally and sum the columns. Its squared norm is $wm$
by column orthogonality, and the selected rows alone contribute
$s_gm^2$. Hence $m\le w/s_g<3$. At smaller widths the code checks
the multiplicities directly. [Dimension count](quaternary_donor_banks_on_one_panel.md#what-a-column-of-the-new-complement-must-do)

## Testing all the future anchors together

For coordinate $j$ and bank $g$ compute the vector
\[
              b_{g,j}=\sum_{r\in U_g}\overline{H_g[r,j]}\,Y_{g,r,:}.
\]
Here $Y_{g,r,:}$ is the row assigned to unused slot $(g,r)$. The
baseline row of $A^*Y$ at $j$ is $\sum_g b_{g,j}$. Swapping the
pair $(j,k)$ in bank $g$ replaces $b_{g,j}$ by
$\overline\omega b_{g,k}$ and $b_{g,k}$ by $\omega b_{g,j}$.
Each coordinate meets at most one pair per bank. Its exact local
condition therefore has at most four Boolean variables and at most
sixteen masks to test, regardless of the number of anchors. Retain
the masks for which the vector of Gaussian integer scores is zero.
A common assignment satisfying all $w$ tables exists exactly when
the allowed column changes can give $A^*Y=0$.

The solver first uses the unary and binary projections of each table.
A missing value forces its opposite. A missing pair forbids a
simultaneous choice, giving a two-literal clause. Strongly connected
components of the implication graph decide all these clauses at once.
When each allowed table equals the set determined by its unary and
binary projections, this step decides the entire question in polynomial
time. In particular a table with at most two allowed masks has this
property. Coordinates on which the masks agree are fixed. On the
other coordinates knowing one bit determines all the rest through
the binary projections.

For a general table a solution of the clauses can still violate
the full relation. Pick one violated table and branch over its
remaining allowed masks, fixing its incident variables and applying
the same test again. Each branch settles that table permanently.
The branches exhaust its possible values, so a negative answer is
exact for this class of donor changes. The general search can use
exponentially many nodes. The local tables and every returned donor
use exact arithmetic. With $k$ proposed columns, computing the
initial scores takes $O(w^2k)$ arithmetic operations after validating
the four squares. [Solver](../code/quaternary_donor_lookahead.py)

Swapping and rephasing columns preserves each full donor Gram as well
as every literal selected row. In the four-bank transfer the new unused
stack therefore still has column Gram $(2w+2)I_w$, by subtracting the
unchanged selected Gram from the sum $4wI_w$. If all $w+2$ proposed
columns also have Gram $(2w+2)I_{w+2}$, a successful assignment gives
the square $[A\mid Y]$. With fewer anchors the conclusion concerns
those columns alone.

In the verified transfer from donor width four to width six, the
width-six donors have six interchangeable column pairs. Exchanging
four of them preserves the literal order-ten square but spoils the
cross Gram with the proposed order-fourteen right panel. The solver
recovers all four exchanges from the target entries, leaving the
order-ten square intact and reproducing the literal order-fourteen
square. The tests also compare one- and several-anchor decisions
against all $2^6$ assignments. [Two-transfer replay and exhaustive controls](../tests/test_quaternary_donor_lookahead.py)
