# When a few extra donor columns force an orthogonal basis

Use the [four-bank transfer](quaternary_donor_column_pools.md). Its physical
order is \(N=2w-2\), where \(w\) is even, and \(m=N/2=w-1\) is odd.
The old panel gives \(w-2\) fixed perpendicular columns. On the four
banks its rows belong to complete local donors. Candidate columns are
perpendicular to the old panel and restrict, up to fourth-root phases,
to prescribed column types of four new donors of order \(w\).
Suppose nonnegative weights on distinct candidate lines satisfy the
global Gram equation and all four sets of donor multiplicities.

**Theorem.** If at most \(w+3\) weights are positive, then at every
sufficiently large \(w\) the weights themselves are zero or one.
The \(w\) selected columns give a square and preserve the four local
donors for the next step.

With at most \(w+4\) positive weights, every sufficiently large width
still gives a full square containing the prefix and the unit-weight
columns. In the additional case the terminal completion may need
different local donors.

More generally, let \(w+d\) be the number of positive weights. Fix
\(d\ge2\). Remove the unit-weight columns, and let \(s\) be the
remaining dimension. At every sufficiently large width, depending
only on \(d\), a nonintegral solution has \(s\le2d-2\).
There is a further restriction on large \(s\) at each fixed \(d\).
Writing \(a=2d-s\), every nonintegral resolution at sufficiently
large width satisfies \(3(3d-a)\le16a(a-1)\).
In particular \(s\le2d-3\) as soon as \(d\ge5\).
These assertions are conditional on a feasible resolution of the
specified support size. The argument gives no numerical starting
width and does not supply the donors or the weights at a new order.

## The Gram of a fixed list of coordinate patterns

Every weight is at most one. A column of weight one is perpendicular
to all other positive columns. Adjoin these columns to the old panel,
and denote the resulting prefix by \(X\). Write \(Y\) for the
\(s+d\) remaining columns; their positive weights \(\alpha_j<1\)
sum to \(s\). Put \(U=\ker X^*\). The Gram equation is
\[
       Y\operatorname{diag}(\alpha_j)Y^*=N\Pi_U,\qquad \dim U=s.
\]
In each bank \(g\), let \(q\) be the remaining prescribed count of a
touched type. The number of its representatives among the columns of
\(Y\), minus \(q\), equals the sum of \(1-\alpha_j\) on those
representatives. It is a positive integer. These excesses sum to \(d\)
in each bank, so at most \(d\) types occur there. The two pivot banks
together determine the entire candidate linearly. This gives
\(s\le2d\). If one bank has distinct donor types, \(s\le d\) because
its remaining counts are all one.
[Bank counts and the pivot](quaternary_donor_column_pools.md#when-nonnegative-column-weights-give-an-actual-transfer)

Choose \(s\) independent physical rows of \(Y\) and call the resulting
matrix \(H=(h_1,\ldots,h_{s+d})\). Those rows span the row space, so
there is an \(N\)-by-\(s\) matrix \(B\) of full column rank with
\(Y=BH\). Write
\[
    T=\sum_j\alpha_jh_jh_j^* .
\]
The Gram identity gives \(BTB^*=N\Pi_U\), and therefore
\(B^*B/N=T^{-1}\). Each column of \(Y\) has squared norm \(N\),
so \(h_j^*T^{-1}h_j=1\) for every \(j\).

These equations determine the entire normalized Gram \(Y^*Y/N\)
from \(H\). Indeed \(T\) uniquely maximizes \(\log\det M\) on the
positive definite part of
\[
   \left\{\sum_j a_jh_jh_j^*:a_j\ge0,\ \sum_j a_j=s\right\}.
\]
At \(T\) the derivative in the direction \(M-T\) is
\(\operatorname{tr}(T^{-1}(M-T))=\sum_j a_j-s=0\). Strict
concavity gives uniqueness of the matrix \(T\), even if several
sets of weights represent it. Now \(Y^*Y/N=H^*T^{-1}H\).
For fixed \(d\), the dimensions of \(H\) are bounded and its
entries are fourth roots. Thus only finitely many normalized Grams
can occur, over all widths and all choices of the four donors.

## Which positive columns can have a nonzero inner product?

For this argument assume \(s>d\). No bank can have height exceeding
\(w/2\): two columns of a complete donor cannot agree up to phase on
more than half its rows, and such a bank would have distinct types.
The four heights \(r_g\) sum to \(2w-2\), so each is between
\(w/2-2\) and \(w/2\), and at least two equal \(w/2\).
For \(w>12\) a type occurs at most twice in any donor restriction,
since each column has squared norm \(r_g\) and the restricted donor
has frame operator \(wI\). Thus \(q\) is one or two. If \(q=2\),
call the type doubled. For a representative \(u\) of a doubled
type and a representative \(v\) of a distinct type, the same
frame operator gives
\[
                 |u^*v|^2\le r_g(w-2r_g).
\]
This follows by testing the operator on \(u/\sqrt{r_g}\) and
subtracting the two copies of \(u\).

Consider a pair of distinct columns of \(Y\). Suppose they never use
two *distinct types of remaining count one* in the same bank. In each
bank the contribution to their inner product is then either \(r_g\)
times a fourth root (the same type), or \(O(\sqrt N)\) by the last
bound. Dividing by \(N\) gives a sum of at most four fourth roots
divided by four, with error \(O(N^{-1/2})\), since
\(r_g/N=1/4+O(1/N)\). For fixed \(d\), at all sufficiently large
widths the normalized inner product equals this quarter sum exactly:
the possible normalized Gram entries and the possible quarter sums
are two finite sets. Any unequal pair of values stays a positive
distance apart.

On the other hand every normalized inner product of eligible flat
words belongs to \(m^{-1}\mathbb Z[i]\). Dephase a fixed prefix column
to ones. Each eligible word then has even imaginary weight, and their
coordinatewise quotient has even counts of both real and imaginary
terms. The unnormalized inner product lies in \(2\mathbb Z[i]\).
Since \(m\) is odd, \(m^{-1}\mathbb Z[i]\cap
\tfrac14\mathbb Z[i]=\mathbb Z[i]\). For distinct lines a normalized
inner product has modulus strictly less than one, so it must be zero.

If \(s\ge2d-1\) and \(s>d\), each bank must use exactly \(d\) types,
of which at most one has remaining count one. Hence every pair is
perpendicular. There cannot be \(s+d\) perpendicular lines in
dimension \(s\). Together with \(s\le d\) in the other case, this
proves the general bound for every fixed \(d\ge2\).

## Counting the conflicts when many dimensions remain

Every positive fractional line has at least three neighbors among the
other fractional lines, where neighbors have nonzero inner product.
Indeed the tight Gram identity at one fractional line expresses it
as a linear combination of its neighbors. One neighbor is impossible
for distinct projective lines. With two neighbors the three lines
lie in a plane. Dephase the first to ones. A nontrivial flat linear
combination of two flat columns requires their coordinate ratios to take
only two values, by the straight-line argument for the unit circle.
The three words are then constant on two classes after dephasing.
Rephase each neighbor separately to have values \(1,z_j\) on classes of
relative sizes \(p,q\), where \(z_j\ne1\). Applying the Gram identity
to the first word and subtracting the two class values gives
\[
           \sum_j\alpha_j(1-z_j)(p+q\overline z_j)=0 .
\]
The real part is \((p-q)\sum_j\alpha_j(1-\Re z_j)\), forcing \(p=q\).
Both class indicators belong to the dephased span. The dephased fixed
prefix has a flat column perpendicular to this span, which would have
to sum to zero on \(N/2\) odd sites. Thus two neighbors are impossible.

Assume \(s>d\) and put \(a=2d-s\). In a bank with \(\ell\) touched
types, \(2\ell-s\) types have remaining count one. Each of these
has at least two positive representatives. After allocating the
minimum one excess representative to every type, at most \(d-\ell\)
extra representatives remain. To count pairs using distinct singleton
types, partition the representatives of each singleton type into
bins of size at most two. This needs at most
\((2\ell-s)+(d-\ell)\le a\) bins across that bank. Every pair using
distinct singleton types is counted among the pairs of different
bins. There are at most \(4\binom a2\) such pairs per bank. At fixed
\(d\) the large-width Gram result above makes every conflicting pair
one of these pairs in at least one bank. Thus the total number of
edges is at most \(16\binom a2\), whereas the \(s+d=3d-a\) vertices
each have degree at least three. This proves the asserted inequality.
For \(s\le d\) it already follows from \(a\ge d\ge2\).
[The same local argument as a catalogue test](quaternary_sparse_catalogue.md)

## Seven lines in the last four dimensions

The [support-excess result through two](quaternary_donor_column_pools.md#when-nonnegative-column-weights-give-an-actual-transfer)
holds at all widths. For \(d=3\) the bound just proved leaves
\(s\le4\). At \(s\le3\) the last three lines are the unique
perpendicular completion when \(s=3\); a positive strictly fractional
resolution in rank one or two is also impossible in the presence of
a fixed flat prefix.
[Terminal three lines](quaternary_terminal_row_pools.md#why-the-three-missing-lines-are-unique)
· [Rank two](quaternary_donor_column_pools.md#when-nonnegative-column-weights-give-an-actual-transfer)

Suppose \(s=4\). There are seven positive lines. In each bank the
remaining four counts must be \((2,2)\) or \((2,1,1)\). In the second
case all three types have excess one, so each singleton type has just
two representatives among the seven lines. Only a pair joining these
two singleton types may conflict on account of this bank, by the
previous section. Hence at most \(4\cdot(2\cdot2)=16\) unordered pairs
can fail to be perpendicular.

At deficiency four the graph joining *perpendicular* eligible lines
is a disjoint union of four-cliques. If no clique contained three
of our seven lines, at most three pairs among them would be
perpendicular, leaving at least \(\binom72-3=18\) conflicts. We
have therefore found three perpendicular positive columns.
[Four-clique theorem](quaternary_terminal_row_pools.md)

The three choices respect every remaining count. To see this, the
touched types in each bank are linearly independent at large \(w\).
This is immediate for two distinct directions. For three, suppose
they span a plane. Dephase one to ones. A nontrivial combination
\(a+by_j\) of two distinct directions can have constant modulus on
every site only when \(y_j\) takes two values: otherwise the condition
on \(\Re(\overline a b y_j)\) puts three points of the circle on a
line. The three directions are then represented by \((1,u)\), for
three distinct \(u\in\mu_4\), on two classes of sizes \(l,r_g-l\).
At least one of the two other directions has an adjacent phase ratio
to the doubled direction. Their inner product has modulus
\(\sqrt{l^2+(r_g-l)^2}\ge r_g/\sqrt2\), contradicting the doubled-type
bound for large \(w\).

Write \(D_g\) for the matrix of distinct type representatives and
\(c_t\) for how often the chosen three use type \(t\). The residual
Gram on this bank is \(D_g\operatorname{diag}(q_t-c_t)D_g^*\).
It is positive semidefinite because subtracting three perpendicular
columns from \(N\Pi_U\) leaves a scaled projection. Independence of
the columns of \(D_g\) forces every \(q_t-c_t\ge0\).
One column now remains. Its restriction agrees up to phase with the
last unused type in each bank by the rank-one Gram identity. Thus
there is a four-column orthogonal basis using just the touched types.
[Recovering the last donor column](quaternary_donor_column_pools.md#how-many-columns-finish-the-step)

In fact that basis contradicts the presence of seven distinct
eligible lines. Take the two pivot banks of height \(r=w/2\)
and restrict the four basis columns to them. The pair determines
columns in \(U\) injectively. In either bank its type matrix
has full column rank modulo every Gaussian prime over \(m=w-1\).
Indeed a doubled type is exactly perpendicular to all the other
types by the doubled-type bound, and has norm squared \(r\), coprime
to \(m\). At most two other types remain. Two distinct projective
fourth-root words stay independent modulo every odd Gaussian prime:
a nonzero two-coordinate minor is a unit times the difference of
distinct fourth roots, divisible only by \(1+i\).

In the type coordinates on the two banks, a basis column has just
two nonzero entries, both fourth roots. Any nonzero square minor of
this incidence matrix is a unit times a power of \(1+i\). Expand
successively along a row or column with at most one nonzero entry.
Any remaining square with nonzero determinant has exactly two
nonzeros in every row and column, since its columns have at most
two. Its bipartite support splits into cycles. On a cycle the
determinant is a sum or difference of two fourth roots, giving the
assertion. Since the four physical basis columns \(Z\) are independent
on the pivot pair, some four-coordinate minor in the type coordinates
is nonzero. The full-rank type maps therefore give \(Z\) rank four at
every Gaussian prime over \(m\).

Any eligible column \(y\) now satisfies \(y=Zb\) with
\(b=Z^*y/N\in m^{-1}\mathbb Z[i]^4\). At each prime dividing \(m\),
solve for \(b\) on a minor of \(Z\) invertible at that prime. Hence
\(b\in\mathbb Z[i]^4\), and \(\|b\|^2=1\) leaves only the four basis
lines. This contradicts the seven positive lines and proves the
theorem.

## Four extra columns suffice for a full square

It remains to consider \(d=4\). At large widths \(s\le6\). If \(s=6\),
the ten positive lines use remaining counts \((2,2,2)\) or
\((2,2,1,1)\) in each bank. Indeed at most four types occur, with
count at most two. In the latter case the total excess four splits
as one on each type. Each singleton type therefore has exactly two
representatives among the ten. As in the previous section, the
four banks together account for at most sixteen conflicting pairs.
At least \(\binom{10}{2}-16=29\) pairs are perpendicular, so some
line has at least two perpendicular neighbors. Adjoining that line
leaves five dimensions and two distinct eligible lines, which
guarantee a square.

If \(s=5\), the positive columns already give more than one eligible
line. At \(s=4\), adjoining one gives a three-dimensional terminal
completion. Ranks one to three are covered above. In each case the
unit-weight columns stay in the prefix throughout. The final rows
or columns supplied by the [terminal completion theorem](quaternary_prefix_completion.md#how-many-exact-choices-suffice-at-five-or-six-missing-rows)
give no corresponding guarantee for the four prescribed donors.
