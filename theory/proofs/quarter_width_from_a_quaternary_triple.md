# How many rows can extend a prescribed quaternary triple?

Fix $\epsilon>0$. At every sufficiently large even width $N$, any three
orthogonal rows over $\{1,i,-1,-i\}$ admit at least
\[
                   k\ \ge\ 2N/7-O_\epsilon(N^{11/20+\epsilon})
\]
**additional row positions**. At each position there are sixteen distinct
row lines. Choosing any one of the sixteen at every position gives $k$
mutually orthogonal rows perpendicular to the three prescribed rows in
their original coordinates. Pairing equal native columns first gives
the bound $N/4-O_\epsilon(N^{11/20+\epsilon})$. Using four equal
columns at a time gives a coefficient of $5/18$. Adding extra copies
of a frequent atomic profile to the exceptional groups gives $2/7$.
A line identifies rows that differ by an
overall phase. This gives a rectangular frame at each width, including
$N=2\bmod4$. Completing the remaining rows is open.

## How to group the exceptional columns

Divide each column by its first entry. A column of the resulting triple
has the form $(1,i^a,i^b)$, of type $4a+b$. The counts of the sixteen
types in an orthogonal triple decompose into copies of 64 fixed profiles.
Sixteen profiles have width four, 32 have width six and sixteen have
width eight. Each is the first three rows of a known square in its column
gauge. We call one copy an atom. The earlier proof gives both the
decomposition and the literal square donors. [Atomic decomposition](quaternary_matching_row_extensions.md#every-prescribed-triple-extends)

Select one atom from each atomic profile of odd multiplicity.
Every remaining column count is even. To each selected six- or
eight-column atom its square supplies respectively three or five further
orthogonal rows. A four-column atom alone supplies only one. We join it
to other atoms as follows.

| Atoms in a packet | Width $h$ | Further orthogonal rows certified |
| --- | ---: | ---: |
| $6$ | 6 | 3 |
| $8$ or $4+4$ | 8 | 5 |
| $4+6$ | 10 | 7 |
| $4+8$ or $4+4+4$ | 12 | 6 |

For $4+4$, denote the two triples by $A,B$ and their fourth rows by
$v,w$. The rows of $[A,-B]$, together with $(v,w)$ and $(v,-w)$,
complete $[A,B]$. At widths ten and twelve the remaining claims are
finite integer certificates. Encode a profile by its sixteen counts.
For $4+6$ the $16\cdot32$ pairs give 352 distinct profiles. For
$4+8$ and three unordered four-column atoms the union gives 912 profiles.
Permuting the three rows, normalizing the new first row, independently
phasing the second and third rows, and optionally conjugating the whole
triple splits these sets into five and 24 orbits. All these operations
transport extra rows: normalization divides every extra entry by the same
column phase. The certificate lists seven words per ten-column representative
and six per twelve-column representative, with columns sorted by type.
For each transported profile the replay checks both the three prescribed
rows and the new rows by taking their full Gaussian integer Gram.
It also checks that the two transported sets equal the two independently
enumerated sets of sums of atoms. [Literal certificates and transformations](../code/quaternary_triple_bulk.py) · [Exhaustive checks](../tests/test_quaternary_triple_bulk.py)

Pair the selected four-column atoms. If their number is odd, first join
one to a selected six- or eight-column atom, or join three four-column
atoms if these are all that were selected. The only exception is a
single selected four-column atom. At width greater than four there are
then two further identical copies of some atom in the decomposition.
Borrow both. If they have width four use the three together. Otherwise
join one to the original atom and use its twin separately. This
preserves the parity of every leftover column count. The list uses at
most 66 atom copies and at most 528 prescribed sites.

## Placing 120 rows on 240 sites

Take one packet of width $h$ and write $V$ for its further rows in the
table. They all sum to zero because they are perpendicular to its first
row. In a block of 240 sites take 120 rows of $H_{240/h}\otimes V$,
where $H_b$ is a fourth-root Hadamard square. There are at least 120
rows available since $V$ has height at least $h/2$. The required square
orders are $40,30,24,20$. Paley supplies $30,24,20$ and doubling order
20 gives 40. Put the first $h$ coordinates on the actual packet and
each subsequent $h$ coordinates on sites of one native type. Every row
of the block is perpendicular to the prescribed triple: on the packet
it is a multiple of a row of $V$, and on each homogeneous group it has
zero sum.

On an ordinary 240-site block double every column of an order-120
square, available as $H_6\otimes H_{20}$. Give each pair opposite
phases and place it on two sites of the same type. For any order-$t$
Hadamard square $T$ these block frames $S_j$ give $120t$ rows with
entries $T_{\ell j}(S_j)_{vb}$. Distinct roles $v$ are perpendicular
within each block. For equal roles, orthogonality is that of $T$.
The Gram on these sites is $240tI$.

We also reserve $q$ disjoint panels, each of even width $a$ and each
using just one native column type. Place their sites after the actual
atom packets and before any homogeneous groups. If $N-528\ge(q+15)a$,
the remaining type counts $f_c$ satisfy $\sum_c\lfloor f_c/a\rfloor\ge q$,
since there are only sixteen remainders, all smaller than $a$. One
ordinary block suffices to complete the rest of the placement. While an
$h$-site group still needs placing, there are at least its $h$ sites
and 240 ordinary sites left. If every bin had fewer than $h\le12$ sites,
their total would be less than 192. Each placement uses an even number of
sites, so the ordinary equal-type pairs fill precisely what remains.
For $t\ge67$ there is at least one ordinary block.

## Choosing the panel sizes and the independent phases

Choose $q$ among $17,41,61,73$ so that $q\not\equiv N\pmod3$ and
$q\not\equiv N\pmod5$. The pair $17,41$ has residue two
modulo three and distinct residues modulo five. The pair $61,73$ has
residue one modulo three and distinct residues modulo five. Write $s=q-1$.
There is a real square $E$ of order $s$ in every case: use Walsh at 16,
double the order-20 Paley square for 40, and use Paley at 60 and 72.

For a prime $p$ put $a=p+1$ and $u=\lfloor(a-1)/(2s)\rfloor$.
Each panel uses one Paley square of order $a$. Reserve a row $w$ and
divide the panel columns by $w$, so every other row sums to zero.
For each of the $q$ distinguished panels make $u$ groups of $s$ roles.
On the distinguished panel give the roles distinct rows. On each of
the other $s$ panels give them one common row, multiplied in role $r$
by the corresponding entry of row $r$ of $E$. Distinct groups use
disjoint donor labels on each panel. This needs $su+su\le a-1$ rows
per panel. Distinct groups are perpendicular on every panel. In one
group the roles are perpendicular on its distinguished panel, and
their products on its other panels sum to zero by orthogonality of $E$.
Consequently each of the $qsu$ positions can independently rotate its
distinguished panel by one chosen fourth root and its remaining panels
by another. The triple is perpendicular on each panel separately.
The bulk stays fixed, so the sixteen choices per position are projectively
distinct. Keeping the same positions in the bulk and panel systems gives
$k=\min(120t,qsu)$ additional rows whenever $N=240t+qa$ and the
placement conditions hold. Finally restore the original column phases.

The uniform dyadic order bound supplies a power of two
$Q=(\log N)^{o(1)}$ such that every positive multiple of $Q$ through
$N$ is a real Hadamard order. Set $x=N/(2q)-1$ and choose a prime $p$
in the reduced residue class
\[
                 p\equiv q^{-1}N-1\pmod{240Q},\qquad
                 x-x^\theta<p\le x ,
\]
where $11/20<\theta<1$. The class is odd and the choice of $q$ keeps
it nonzero modulo three and five. The short-interval lower bound of
Baker, Harman and Pintz applies uniformly to this polylogarithmic
modulus. In particular $t=(N-qa)/240$ is a multiple of $Q$ and
$qa=N/2-O(N^\theta)$. As $q>15$, the placement inequality holds
for all sufficiently large $N$. We have $120t\ge N/4$ and
$qsu\ge qa/2-O(q^2)$. This proves the bound for any fixed
$\theta>11/20$, with the range $\theta\ge1$ following at once from
any smaller exponent. [Uniform real Hadamard orders](friable_packet_orders.md#the-preceding-triple-logarithm-bound) · [Baker–Harman–Pintz, Theorem 3](https://www.cambridge.org/core/books/abs/sieve-methods-exponential-sums-and-their-applications-in-number-theory/exceptional-set-for-goldbachs-problem-in-short-intervals/22CEA6139A0E76D92412C4F18A5396A8) · [Progression estimate in this form, equation (1.3)](https://tigerweb.towson.edu/akumchev/a12.pdf#page=1)

The public function \(\texttt{extend_quaternary_triple}\) compares the
attainable heights of all the block recipes in this note. Its prime-panel
result exposes both rotations through \(\texttt{row_with_panel_phases}\).
[Constructor](../code/quaternary_matching_extension.py) · [Replays](../tests/test_quaternary_triple_bulk.py)

## Can the same panel rows extend the construction a second time?

At the parameters of the theorem $120t\ge N/4\ge qsu$, so all $s$
roles in all the panel groups are retained. Suppose we keep their
independent phase choices and ask for further rows using a single
original Paley row, up to phase, on each panel. Their restrictions on
the bulk may be arbitrary. There can be at most
\[
                        \frac{N}{a}(a-2su)
\]
mutually orthogonal further rows of this kind, a bounded number since
$1\le a-2su\le2s$ and $N/a\sim2q$.

Indeed, fix a new row and one old group. Rotating an old row on the
entire panel union while keeping its bulk fixed forces the new row's
inner product with it to vanish on that union separately. Normalize
the inner products on each panel by its width. On the distinguished
panel the list $x$ of these scores on the $s$ roles has at most one
nonzero entry, a fourth root. On the other panels let $z$ list the
scores on their $s$ common Paley labels before the signs from $E$.
Each component is zero or a fourth root. Thus $x+Ez=0$. Since
$E^{\mathsf T}E=sI$, we get $\|x\|^2=s\|z\|^2$, forcing $x=z=0$.
In every group the new row therefore avoids every occupied local label.

The unused labels over all panels span a subspace of dimension
$q(a-2su)$. Extend it by zero on the bulk. Every normalized new row
projects onto this subspace with squared norm $qa/N$. Bessel's
inequality gives the bound above. A further linear gain while retaining
these phase choices would require rows whose restrictions on some panels
leave the original Paley row lines.

## Using four equal columns at a time

For a homogeneous group of four sites there are three perpendicular
zero-sum sign rows, the three nonconstant rows of the order-four Walsh
matrix. To use them, we need each type count left for ordinary groups
to be divisible by four. Two obstacles arise. The native triple can
have exceptional columns of very low multiplicity, and an odd number
of even-width prime panels must still fit when $N=2\bmod4$.

In the 64-atom decomposition, select the multiplicity of each atom
modulo four, using zero to three copies. Pair an odd four-column atom
with an odd six-column atom if both counts are odd. If just one of
the two counts is odd, remove one atom of that width and join it to
an available eight-column atom. When no eight-column atom was selected,
borrow four identical copies of a profile that occurs at least four
times in the full decomposition. Such a profile exists for $N>1536$.
Use one copy with the odd atom. Use the three remaining copies as
three single eight-column atoms if they have width eight, or as one
packet of three identical atoms otherwise. Pair the remaining
four-column atoms among themselves and do the same for the six-column
atoms. Each remaining eight-column atom stands alone. This places at
most 196 atomic copies on at most 1568 sites and leaves all counts
divisible by four.

| Native packet | Width $h$ | Further rows |
| --- | ---: | ---: |
| $8$ or $4+4$ | 8 | 5 |
| $4+6$ | 10 | 7 |
| $6+6$ | 12 | 9 |
| $4+8$ or three identical four-column atoms | 12 | 8 |
| $6+8$ | 14 | 9 |
| Three identical six-column atoms | 18 | 12 |

For two six-column atoms use the same doubling as for $4+4$, pairing
the three donor rows outside the native triple on each side and using
both signs on the second side. For the other strengthened entries
there are seven twelve-site representatives, five fourteen-site
representatives and one eighteen-site representative. The latter
uses the six-site donor repeated three times. Literal witnesses give
the stated numbers of further rows. The finite replay generates every
permitted combination from the original 64 profiles, transports the
representative words and checks their exact Gram against the native
triple. [Witnesses](../code/quaternary_triple_quadruples.py) · [Exact replay](../tests/test_quaternary_triple_quadruples.py)

Use blocks of width $L=10080$ and height $5L/8=6300$. In a block
marked with an $h$-site packet let $V$ be its further rows. Every
entry in the table has at least $5h/8$ further rows, so
$H_{L/h}\otimes V$ supplies the required height. The five square
orders $1260,1008,840,720,560$ come from real Paley orders
$1260,252,840,720,140$, doubling twice where needed. The ordinary
blocks use $H_{2520}$ times the three zero-sum Walsh rows on four
sites, and $2520=2\cdot1260$. With an outer square of order $t$ this
constructs $6300t$ positions on $Lt$ sites as in the 240-site proof.

For the protected panels take $q$ from $\{41,61,73,89,97,137\}$.
These six integers are coprime to $210$. For every $r$ modulo $105$
some $q$ satisfies $\gcd(r-q,105)=1$; the replay checks all 105
residues. The required real squares of orders $q-1$ follow by
doubling Paley orders $20,60,72,44,24,68$, respectively, zero or
more times.

Let all $q$ panels have even width $a=p+1$, where $N=Lt+qa$.
Place the actual native packets first. When $a=2\bmod4$, their total
width is $N=2\bmod4$ modulo four, so an odd number of packets have
$h=2\bmod4$. Pick one such block and place one of its pending
homogeneous $h$-site groups in the same native bin as the single
unpaired $a$-site panel. Their total is divisible by four. When
$a=0\bmod4$ place the single panel alone. In either case put each
remaining pair of panels on $2a$ sites in one native bin. The condition
\[
                        N-1568\ \ge\ (q+30)a+18
\]
suffices. It gives at least $a+18$ sites in the largest of the sixteen
bins for the first placement. After that placement the remaining total
is at least $(q+29)a$, which guarantees $(q-1)/2$ whole pairs by
summing the integer parts of the sixteen counts divided by $2a$.

An even number of packets of width $2\bmod4$ still need one homogeneous
group apiece. Take two such packets at a time and place one $h$-group
from each in a single native bin. For each of these blocks $L/h$ is
even, so all its remaining homogeneous $h$-groups come in pairs. For
the blocks with $4\mid h$ use single $h$-groups. Every placement
removes a multiple of four, at most 36 sites, from a single bin. If
one ordinary block remains, its $L$ sites ensure the largest bin has
room at every step. At large $t$ there are at most 196 marked blocks.
The final homogeneous quadruples therefore fill the ordinary blocks.

It remains to balance the heights. Choose the reduced prime progression
$p\equiv q^{-1}N-1\bmod LQ$, with $Q$ as in the earlier proof. The
only odd prime factors of $LQ$ are three, five and seven. Choose $p$
within $O_\epsilon(N^{11/20+\epsilon})$ below $5N/(9q)-1$ by the
same short-interval estimate. This choice gives a real outer square at
$t=(N-qa)/L$, and $qa=5N/9-O_\epsilon(N^{11/20+\epsilon})$. Since
$q\ge41$, $(q+30)5/(9q)<1$, so the placement inequality holds.
The bulk height $5(N-qa)/8$ is at least $5N/18$. The panel height
is $qa/2-O(q^2)$, with the two independent rotations in each slot
proved above. Taking their minimum gives the coefficient $5/18$.

The constructor stores the native gauge and column placement and
generates the requested rows individually. At width 46,482 the
checked input gives 12,600 positions with $t=2$, $q=41$ and
$a=642$. The unphased additional rows alone have 585,673,200 entries.
The replay reads rows from separate outer roles and panel groups
without constructing that full array. [Indexed construction](../code/quaternary_triple_quadruples.py) · [Public entry point](../code/quaternary_matching_extension.py) · [Finite control](../tests/test_quaternary_triple_quadruples.py)

## A frequent atom supplies the remaining columns

The preceding table loses rows on the eight-site packets. We can
enlarge every selected packet by borrowing copies of a single atomic
profile $P$. As before, select the multiplicities modulo four, so
there are at most 192 selected atoms. Among the unselected copies,
some profile eventually has at least 396 copies: there are only 64
profiles, of width at most eight. For each selected atom $A$, use
$(A,P)$ unless $A,P$ both have width four, in which case use
$(A,P,P)$. This consumes at most 384 copies of $P$.

Choose the total borrowed count to be a multiple of four. If $P$
has width four, distribute the leftover copies among sets of three
and four. Every integer at least six is a sum of threes and fours.
For $P$ of width six or eight, use sets of two and three, which
represent every integer at least two. A multiple of four at most
12 above the number used therefore always suffices. The original
columns in the resulting packets occupy at most $8(192+396)=4704$
sites, and every remaining native count is divisible by four.

| Packet | Width $h$ | Further rows |
| --- | ---: | ---: |
| $4+6$ | 10 | 7 |
| $4+8$ or $4+P+P$ with $P$ of width four | 12 | 8 |
| $6+6$ | 12 | 9 |
| $6+8$ | 14 | 10 |
| $8+8$ or four identical four-column atoms | 16 | 13 |
| Three identical six-column atoms | 18 | 12 |
| Three identical eight-column atoms | 24 | 16 |

Two eight-column atoms double just as two six-column atoms did.
For four identical four-column atoms, take the order-four Walsh
square tensored with the native four-column square. Its first three
rows are the prescribed triplet repeated four times. The mixed
twelve-site cases occupy fifteen orbits, and the fourteen-site
cases occupy five. Each of the two longer repeated profiles has one
orbit. The implementation supplies literal witnesses and the replay
checks all permitted atomic tuples and their native Grams.

For example the 24-site witness can be found with real signs. In
the eight-site donor's original column order, multiply its columns
by $(1,i,1,i,i,1,1,i)$. Writing each of the three resulting rows as
$(u+iv)/(1+i)$ gives six mutually perpendicular sign rows $u,v$.
Repeat each site three times. The three conjugate quaternary rows
are perpendicular to the prescribed rows and to one another. The
certificate gives another thirteen sign rows perpendicular to all six
repeated sign rows and to one another. Undoing the column phases
gives the sixteen additional rows in the table.
[All literal representatives](../code/quaternary_triple_quadruples.py) · [Independent Gram checks](../tests/test_quaternary_triple_quadruples.py)

Every packet now supplies at least $2h/3$ rows. Use width $L=20160$
and height $2L/3=13440$ in each marked or ordinary block. The marked
outer orders $2016,1680,1440,1260,1120,840$ come by Walsh doubling
of real Paley orders $252,840,720,1260,140,840$, respectively.
On ordinary quadruples use order $5040=4\cdot1260$ with the three
zero-sum Walsh rows as before. The placement proof is unchanged
after replacing the upper bound on an atomic group size by 24 and
the upper bound on the actual marked sites by 4704. In particular
$N-4704\ge(q+30)a+24$ suffices with one ordinary block available.
The number of marked blocks has an absolute upper bound.

This time take $p$ at distance $O_\epsilon(N^{11/20+\epsilon})$
below $4N/(7q)-1$ in the same reduced progression modulo $LQ$.
The odd prime factors of $L$ are still three, five and seven. Since
$4(q+30)<7q$ for $q\ge41$, all the required sites fit for large
$N$. The bulk height $2(N-qa)/3$ is at least $2N/7$, and the
protected height is $qa/2-O(q^2)=2N/7-O_\epsilon(N^{11/20+\epsilon})$.
Both rotations at all the retained positions remain independent.
This proves the stated theorem. The indexed construction at width
93,702 gives 26,240 positions, exceeding $5N/18$ in this finite
case as well. [Public-entry replay](../tests/test_quaternary_triple_quadruples.py)

The same protected design uses at least two protected coordinates
per position because $qsu\le qa/2$. Independently orthogonal bulk
restrictions use at least one other coordinate per position. This
division of the columns bounds the height of the added batch by
$N/3$, even if a future construction fills the bulk completely.
