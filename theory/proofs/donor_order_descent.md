# Prescribing blocks in a Hadamard crop and testing exact descent

Let \(H\) be a real Hadamard matrix of order \(N\). Delete \(d\) rows and
\(d\) columns and write \(A\) for the surviving square of order \(n=N-d\).
Two surviving rows are orthogonal in \(A\) precisely when they are
orthogonal on the deleted columns. The analogous statement holds for
columns. This observation lets us protect entire groups of donor rows
and columns while prescribing the signs where the groups cross.

## How large a corner can one prescribe?

Fix \(\epsilon>0\). For all sufficiently large \(N\), every sign matrix of
order \(k\le(1/3-\epsilon)\log_2 N\) occurs as an ordered submatrix of
every \(H\). The row and column labels can be chosen so that each of the
\(2^k\) raw sign patterns on either selected axis has multiplicity
\[
       N2^{-k}+O(k2^{k/2}\sqrt N+k)
\]
among the unused labels on the other axis. Only permutations are needed.

Choose alternately one row and one column. The \(a\) chosen rows partition
the columns into cells by raw pattern. The \(b\) chosen columns partition
the rows in the same way. For any column cell \(C\),
\[
       \sum_i\left(\sum_{j\in C}H_{ij}\right)^2=N|C|.
\]
Consequently at most \(N/(\delta^2|C|)\) rows split \(C\) with imbalance
larger than \(\delta |C|\). Set \(\delta=8\,2^{3k/2}/\sqrt N\);
then \(k\delta=o(1)\). If every previous split had relative imbalance at
most \(\delta\), every column cell has size at least \(N2^{-a-1}\), and
similarly on the row axis. At most \(2^{2a+1}/\delta^2\) rows fail some
column-cell split. The required signs on the \(b\) previously chosen
columns specify a single row cell, of size at least \(N2^{-b-1}\).
It contains a suitable unused row, since the last bound exceeds the
number of bad rows plus \(k\). The transpose gives the column step.
At the end every full cell lies between \(N2^{-k}(1-\delta)^k\) and
\(N2^{-k}(1+\delta)^k\). Removing the used labels gives the bound.
One can implement the choices by scanning the relevant cell at each step.

## Prescribed blocks on almost every surviving row and column

Suppose \(d\) is a Hadamard order and \(d=o(\log N)\). Choose the deleted
corner to equal any given Hadamard matrix of order \(d\), using the
preceding result. Assume \(d\mid t\) and
\[
              d\le t\le(1/2-\epsilon)\log_2 N .
\]
There is an integer \(L\), independent of the requested signs, with
\[
              0\le n-Lt\le 2^t N^{1/2+o(1)} .
\]
For any list of \(L\) sign matrices of order \(t\) one can order \(Lt\)
distinct surviving rows and \(Lt\) distinct surviving columns so that
the consecutive diagonal blocks of side \(t\) are exactly those matrices.
Each row block splits into groups of \(d\) rows mutually orthogonal
over **all** \(n\) surviving columns. Each column block likewise splits
into groups of \(d\) columns mutually orthogonal over all surviving rows.
The grouping and permutation do not alter any donor entry.

In particular the [nearby-order theorem](prescribed_hadamard_corner.md#choosing-the-two-orders)
provides such a donor at every sufficiently large multiple of four
\(n\), with \(d=(\log n)^{o(1)}\). Choosing \(t=d2^a\) in the top dyadic
half of the allowed range gives \(t=\Theta(\log n)\). Each prescribed
diagonal block can itself be Hadamard, by the tensor construction.
For that choice the unused fraction is \(O(N^{-\epsilon+o(1)})\).

Here are the two ingredients of the packing proof.

**Embedding with specified label sets.** Give each of \(t\) prospective
rows and \(t\) prospective columns its own set of at least \(M\) available
labels in \(H\). These sets may overlap on the same axis. Put
\(\alpha=1/\log(2N)\), \(U=(2/(1-\alpha))^t\) and take
\[
                M=\left\lceil4U\alpha^{-1}\sqrt{tN}\right\rceil .
\]
Any prescribed crossing of size \(t\) can be embedded using distinct
labels from these sets. When choosing a row, require its split on each
remaining column candidate set to have relative imbalance at most
\(\alpha\). The preceding second moment bounds the number of bad rows
by \(tNU/(\alpha^2M)\), since each set still has at least \(M/U\) labels.
There are at least \(M/U\) candidate rows and at most \(t\) earlier
labels to exclude. The displayed choice of \(M\) leaves a legal choice.
Filter each future column set to the requested sign, retaining at least
a \((1-\alpha)/2\) fraction. Alternate axes and apply the same argument.
Earlier labels may remain in candidate sets until the distinctness
check. Here \(U=O(2^t)\).

**Scheduling the label sets.** The projective sign types on a deleted
axis form the group \(G=\{\pm1\}^d/\{\pm\mathbf1\}\) under coordinatewise
multiplication. Put \(K=|G|=2^{d-1}\) and let \(S\subseteq G\) be the
\(d\) row types of a Hadamard matrix of order \(d\). Every translate
\(gS\) consists of mutually orthogonal types. Using once each of the
\(K\) translated groups consumes exactly \(d\) labels from each type.
Use the same schedule independently on both axes. Let \(u\) be the
smallest surviving type multiplicity over both axes. The corner bound
gives \(u=n/K+O(d2^{d/2}\sqrt N+d)\). Run
\(\lfloor(u-M)/d\rfloor\) complete rounds, which is positive for large
\(N\). Concatenate their groups and drop fewer than \(t/d\) trailing
groups so the list is divisible into packets of \(t/d\) groups.
Every requested type on either axis has at least \(M\) labels left before
each packet. The specified-label embedding constructs the requested
block, after which its labels are removed. The number of unused labels on
either axis is at most
\[
      n-Ku+K(M+d)+t\le 2^t N^{1/2+o(1)}.
\]
Distinct types in each translated group have inner product zero on
the deleted axis, giving the asserted orthogonality in the full crop.

## Completing the frame partition on every label

For \(4\mid d\), all \(n\) rows can be partitioned into sets of \(d\) or
\(d-1\) mutually orthogonal rows. The same holds for the columns. At
most \(N^{1/2+o(1)}\) labels on each axis need lie in groups of size
\(d-1\). Both partitions can retain all the prescribed packets above.

Connect two projective types when they are orthogonal. The product of
their coordinates is well-defined projectively and is constant along
each edge since \(d/2\) is even. Each of the two classes is connected.
In binary coordinates the words of weight \(d/2\) generate the even-weight
subspace, since two such words differing at just two specified sites
sum to the word on those sites. Passing to the projective quotient
preserves connectivity. Every edge \(uv\) lies in a clique of size
\(d\), since coordinate permutations and sign changes carry any
orthogonal pair of sign vectors to the first two rows of a normalized
Hadamard matrix of order \(d\). Let \(X\) be the other \(d-2\) types
in this clique. Replacing \(X\cup\{u\}\) by \(X\cup\{v\}\) transfers one
unit of multiplicity along the edge within groups of size \(d-1\).

Fix one product class on one axis. Write \(q=2^{d-2}\) for its size and
let its available type counts differ from their mean by at most \(E\).
Choose a spanning tree and put \(B=\lceil10q(E+d+q)\rceil\). For each
tree edge, include \(B\) copies of both of its displayed groups and all
their translates under the \(q\) positive-product projective types, with
the identity counted once. Translation acts regularly, so each type is
used exactly \(T=2(d-1)(q-1)B\) times. Now suppose the minimum count
exceeds \(T+3d^2+3d\). Add full translation orbits of a \(d\)-clique
(consuming \(d\) copies per type per orbit) until the total multiplicity
left is \(M'\in[d^2,d^2+dq)\). Counts in this step can be treated as
formal signed differences. Write \(M'=da+(d-1)b\) with \(0\le b<d\)
by reducing modulo \(d\); then \(a\ge0\). Add any \(a\) groups of size
\(d\) and \(b\) of size \(d-1\) in the class. The total now agrees. The
discrepancy at any type has magnitude at most \(E+4(d+q)\), since
\(a+b\le(d^2+dq)/(d-1)\) and \(M'/q\le d^2/q+d\) with \(q\ge d\).
Route these discrepancies along the spanning tree. The necessary flow
on each edge is a sum on one side of its cut and has magnitude at most
\(q(E+4(d+q))\le B\). The reserved groups implement these transfers
using separately assigned copies for each edge. The final multiset
matches the desired counts exactly, so distinct actual labels can be
assigned independently at every type. At most \(qT+d^2\) labels in
this class belong to groups of size \(d-1\).

For the whole crop use \(E=O(d2^{d/2}\sqrt N+d)\) from the corner bound.
Then \(qT+d^2\le N^{1/2+o(1)}\), whereas each type occurs
\(N^{1-o(1)}\) times. For prescribed packets increase the common
holdback \(M\) by \(T+3d^2+3d+1\), computing \(B,T\) from
\(E=C(d2^{d/2}\sqrt N+d+t)\) with a sufficiently large absolute \(C\).
Each complete scheduling round subtracts the same number at each type.
Dropping the trailing groups changes any count by at most \(t\). Thus
the same adjustment works on the unused labels. The extra holdback
costs at most \(K(T+3d^2+3d+1)\le N^{1/2+o(1)}\) labels in total.

## An exact descent test by switching groups of rows

Partition the rows of a square sign matrix \(A\) into groups \(I_g\).
Multiply every entry in column \(j\) of group \(g\) by a common
sign \((-1)^{x_{gj}}\). These changes preserve all inner products of rows
within each group. Thus a group that contains a pair with nonzero inner
product can be rejected at once. For the remaining groups put
\[
           w_g(j,k)=\sum_{i\in I_g} A_{ij}A_{ik}.
\]
The sign choices give a Hadamard matrix exactly when, for every \(j<k\),
\[
           \sum_g w_g(j,k)(-1)^{x_{gj}+x_{gk}}=0.                 \tag{1}
\]
One may fix chosen bits in advance. If all bits within a prescribed block
must be zero, the corresponding entries retain their original signs.

If at most three weights in each equation (1) are nonzero, consistency
and a complete signed output can be determined by linear algebra over
\(\mathbb F_2\). For each pair enumerate its local signs up to a joint
reversal. With one nonzero weight the local equation fails. With two,
the absolute values must agree, and the relative sign is determined.
With three, one absolute value must equal the sum of the other two,
and again all relative signs are determined. A pair with no nonzero
weight needs no constraint. Each prescribed relative product between
groups \(g,h\) gives one linear equation on
\(x_{gj}+x_{gk}+x_{hj}+x_{hk}\). Inconsistent equations certify failure
for these group changes. Otherwise any solution of the linear system
yields a sign square with column Gram \(nI\), hence with row Gram \(nI\).
The same test applies to larger supports whenever the possible local
sign assignments form an explicitly determined affine binary space,
including pairs with unique relative signs for any number of weights.
For the narrow-gap donor the sparsity condition fails on some pairs.
A group of \(b\) orthogonal rows has column Gram of squared Frobenius
norm \(n^2b\). Its diagonal contributes \(nb^2\), and each squared entry
is at most \(b^2\), so it contributes at least \(n(n-b)/b\) nonzero
ordered pairs. Each group has size at most \(d\) by orthogonality on the
deleted columns. Summing over at least \(n/d\) groups and dividing by
\(n(n-1)\) bounds the average number of contributions from below by
\(n(n-d)/(d^2(n-1))\). The three-term hypothesis therefore cannot hold
when \(d=o(\sqrt n)\). Dense equations may instead be split into
prescribed cancelling pairs or triples before the linear test. The
frame partition does not guarantee compatible choices of such splits.

A small exact control uses the Walsh donor \(H_{ij}=(-1)^{\operatorname{popcount}(i\mathbin{\&}j)}\)
of order 16 with labels starting at zero. Retain the columns
\((0,1,3,5,9,10,12,15)\) and the three row groups
\((6,13,14)\), \((9,12,15)\), \((4,7)\). The crop has off-diagonal column
inner products of absolute values 0, 2 and 6. Reverse columns 5, 9 and
10 in just the second and third groups. The column Gram becomes
\(8I_8\). Tensoring the donor with any Hadamard matrix, retaining the
indicated patterns on each outer coordinate and making the same
reversals in the corresponding outer columns gives the tensor of this
verified endpoint.

At gap four one can form complete row and column groups in every donor.
On any four deleted columns, normalize each row restriction by its
first entry, leaving three signs. All three first-order and all three
second-order Walsh coefficients of the resulting multiplicity function
vanish by column orthogonality. Thus the count depends only on the
product of the three signs. Each of the two classes consists of four
projectively orthogonal types. At least one class is occupied. Select
one row of each of its four types for the deleted Hadamard corner.
This subtracts one from all four counts in that class. The remaining rows
can be partitioned completely into orthogonal groups of four. The four
deleted rows give the same argument on columns, since their crossing
with the deleted columns is Hadamard. This is the classical four-row
pattern identity applied to both sides of a crop.
[Four-row pattern form](https://doi.org/10.1016/0097-3165(79)90018-9)

There is a direct necessary check on any even-sized-group switch. If
every group has even size, changing its sign in one column preserves
the product of all signs in that column. When \(4\mid n\), any two
columns of a Hadamard matrix have Hamming distance \(n/2\), an even
integer. Thus every surviving column must initially have the same
sign product for a descent using only even-sized groups. One can
split some groups to allow odd group sizes and then test (1) anew.
A proof of exact descent at every large order still requires control
of the simultaneous equations between groups.

## Repairing a prescribed graph of column pairs

Let \(4\mid n\), and let \(A\) be any \(n\)-square crop of a Hadamard
matrix of order \(n+d\). Fix a simple graph \(G\) on its column labels,
of maximum degree \(\Delta\ge1\). There are absolute constants \(c,C>0\)
such that, if \(\Delta^2\log(2n)+\Delta d\le cn\), one can replace at most
\[
                         C(\Delta^2\log(2n)+\Delta d)
\]
whole rows and obtain a sign square \(Y\) with
\[
 (Y^{\mathsf T}Y)_{ij}=0\quad(ij\in G),\qquad
 |(Y^{\mathsf T}Y)_{ij}|\le C(d+\Delta\log(2n))\quad(i\ne j).
\]
Every off-diagonal column inner product is divisible by four. The other
rows retain every donor entry, so their mutual inner products also remain
unchanged.

In particular the short-interval donor supplies this conclusion at every
sufficiently large admissible order with \(d=(\log n)^{o(1)}\). Every
prescribed graph with \(\Delta=o(\sqrt{n/\log n})\) then costs \(o(n)\)
rows. The graph can be chosen after inspecting the crop. Transposition
gives the corresponding result for prescribed row pairs.
[Choosing the donor](prescribed_hadamard_corner.md#choosing-the-two-orders)

### A block which changes only a matching

Greedily edge-color \(G\) into \(k\le2\Delta-1\) matchings. Within a single
matching prescribe a value in \(\{-l,0,l\}\) on each edge. Contract the
edges with nonzero requests, retaining the others, and discard loops
and redundant copies of edges. The resulting simple graph has maximum
degree at most \(2\Delta\). Suppose \(l\) supports at least \(2\Delta+1\)
mutually orthogonal sign words of length \(l\). Use those words as colors
in a proper vertex coloring of the contracted graph. Give each original
column its class's word. At each contracted pair change the sign of one
word if the requested value is \(-l\). The resulting \(l\) rows contribute
the requested values and zero on every other edge of \(G\).

Choose a power of two \(q\asymp\Delta\), with an absolute lower cutoff,
so that every multiple of four \(l\in[q,2q]\) supports at least \(l/3\)
mutually orthogonal sign words and \(q\ge24\Delta\). Such a choice follows
from the unconditional partial Hadamard bound of Graham and Shparlinski.
Write \(J=\log_2(q/4)\), taking \(q\ge8\). For \(0\le j<J\), use two
blocks of lengths \(q\) and \(q_j=q+4\cdot2^j\). Opposite requests at an
edge contribute either sign of \(4\cdot2^j\); two zero requests give zero.
Thus one set of these \(J\) pairs of blocks supplies, independently on
every edge of a matching, any multiple of four of absolute value less than
\(q\). Its total length is \(P=2qJ+q-4=O(q\log q)\).
[Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

### Choosing the rows to replace

Put \(x=d+\Delta\log(2n)\) and \(L=\lceil Kx/q\rceil\), where \(K\) is
a sufficiently large absolute constant. Reserve
\[
                              r=4+k(Lq+P)
\]
rows, a multiple of four. Since \(q=O(\Delta)\) and \(\Delta<n\), we have
\(r\le C_0(K+1)\Delta x\) with absolute \(C_0\). Choose \(K\) large
enough that
\[
                 Lq\ \ge\ d+4+\sqrt{10r\log(2n)} .
\]
This is possible because \(\Delta\log(2n)\le x\). With this \(K\) fixed,
the hypothesis with sufficiently small \(c\) gives \(r\le n\).

Take a uniform \(r\)-subset of the rows. Every pair has inner product
of absolute value at most \(d\) on the crop, since the \(d\) deleted
positions cancel its surviving inner product in the donor. The contribution
on the frozen \(n-r\) rows has mean of absolute value at most \(d\).
Its deviation is the negative of the deviation on the \(r\) sampled rows.
Hoeffding's bound for sampling without replacement and a union bound over
all pairs therefore give a choice with every frozen score of absolute
value at most \(d+\sqrt{10r\log(2n)}\).

For column \(i\), let \(p_i\) be the parity of its number of minus signs
on the frozen rows. In the first four reserved rows write the column
\((1,1,1,(-1)^{p_i})^{\mathsf T}\). The frozen score on \(i,j\) is
\(2(p_i+p_j)\bmod4\), as \(4\mid n-r\); these four new rows have the
same residue. Their combined score is consequently divisible by four.
On every edge let \(t_{ij}\) be the negative of that score, so
\(|t_{ij}|\le Lq\).

For each matching allocate \(L\) blocks of length \(q\). In these
blocks request the sign of \(t_{ij}\) on
\(\lfloor |t_{ij}|/q\rfloor\) occasions and zero on the others, in
units of \(q\). The remaining request is a multiple of four of absolute
value less than \(q\). Use its signed binary expansion in the \(J\)
pairs of blocks. This spends exactly \(r\) rows and cancels every
specified edge. Even an untested pair has a block contribution of
zero or \(\pm l\), so divisibility by four holds for all pairs.

### Keeping the other inner products small

For each block choose its proper coloring by going through the vertices
in fixed order and sampling uniformly from the colors still legal there.
Use all the words in a selected family of at least \(l/3\) orthogonal
words. Independently give each contracted class a fair common sign.
Use independent random choices in distinct blocks. This leaves every
requested inner product unchanged.

Fix an untested pair. Its vertices belong to distinct classes in every
block. The later vertex has at least \(l/3-2\Delta\ge q/4\) legal colors
when sampled. The chance of matching the earlier color is at most
\(4/q\). Different colors give zero. The independent class signs center
the contribution even for equal colors. Its absolute value is at most
\(2q\), and its variance is \(O(q)\). Each block uses at least \(q\)
rows, so their total variance is \(O(r)\). Bernstein's inequality and a
union bound give a choice for which all untested block totals have
absolute value \(O(\sqrt{r\log(2n)}+q\log(2n))\). Adding the frozen
score and the first four signs gives \(O(d+\Delta\log(2n))\) as claimed.

Full Hadamard descent requires orthogonality on the complete graph,
whose degree \(n-1\) exceeds the range of the row bound. Successive
repairs would have to preserve the equations imposed in earlier rounds.

## Making prescribed columns perpendicular to every other column

In the same crop, designate any \(h\ge1\) columns before the repair.
If \(h^2\log(2n)+hd\le cn\) for a sufficiently small absolute \(c\),
one can make **each designated column perpendicular to every other
column** by replacing at most \(C(h^2\log(2n)+hd)\) rows. This covers
all pairs between designated columns as well. In particular, at every
sufficiently large \(n=4m\), one may prescribe
\(h=o(\sqrt{n/\log n})\) columns in the short-interval crop and keep
all entries of \(n-o(n)\) rows. The tested graph has degree \(n-1\)
at every designated vertex.

Write \(D\) for the designated labels. Split the edges inside \(D\)
into at most \(2h\) matchings. For each \(i\in D\) use one more set
of edges, the star joining \(i\) to all labels outside \(D\). For
each of these at most \(3h\) sets, a block of \(l\) rows can prescribe
the contributions \(0,+l,-l\) independently on its edges, with zero
on every tested edge from a different set. Use \(h+1\) mutually
orthogonal sign words of length \(l\).

For a matching, identify each pair requesting a nonzero contribution
and give its two columns the same word with the requested relative
sign. Use distinct words for the classes in \(D\). All columns outside
\(D\) take a spare word. For a star, give all designated columns
distinct words. Each outside column takes the centre's word with the
requested sign, or the spare word for a zero request. Two leaves of
one star can agree since the inner product between them is unrestricted.
In both cases these assignments give all the asserted contributions.

Use the same four parity rows and the same coarse and fine blocks
as above, with \(q\asymp h\) large enough for \(h+1\) words. There
are \(O(h)\) sets and \(O(h\log(2h))\) fine rows per set. Reserving
\(r=4+k(Lq+P)\) rows with \(k\le3h\) and
\(L=\lceil K(d+h\log(2n))/q\rceil\) gives the stated bound. For
large enough \(K\), every requested correction fits within
\(Lq\) by the same sampling estimate. The construction cancels all
tested products simultaneously. Two undesignated columns have inner
product of absolute value at most \(d+2r\), since their product can
change by at most two per replaced row.

There is an absolute limit to finishing by keeping the same rows
fixed. If \(f\) unmodified crop rows occur together in a Hadamard
matrix of order \(n\), their restrictions to the \(d\) deleted
columns of the donor must be mutually perpendicular. Hence \(f\le d\)
when \(d>0\). Any repair of all columns must eventually touch at
least \(n-d\) rows.

The spectrum shows both effects in a single matrix. Restrict the
donor to the \(n\) surviving columns. Let \(V\) contain its \(d\)
deleted rows and its \(r\) rows chosen for replacement, and let \(B\)
contain the \(r\) replacement rows. Then
\[
               Y^TY=(n+d)I_n-V^TV+B^TB .
\]
Each designated coordinate is an eigenvector of eigenvalue \(n\).
The eigenvalue \(n+d\) still has multiplicity at least
\(n-d-2r\), by the rank bound on the two correction terms.

### Choosing the next column after inspecting the square

Only the bound \(h\) on the number of choices must be known at the
start. After each repair the next column may be chosen arbitrarily,
even as a function of the current entries. Every previously chosen
column keeps all its entries and stays perpendicular to every other
column throughout the next repair. The same \(r\) rows suffice for
all \(h\) stages.

Choose the frozen rows with the score bound for **all** pairs, as in
the sampling proof, and fix the four parity rows. Write \(t_{ij}\)
for the negative of the combined score of distinct labels \(i,j\)
on those fixed rows. It is a multiple of four with \(|t_{ij}|\le Lq\).
The assignments in the remaining rows use ranks \(1,\ldots,h\).
An actual column receives its rank when chosen. For each block of
length \(l\) fix mutually perpendicular sign words
\(u_1,\ldots,u_h,u_*\) of that length. Pair the ranks in matchings
according to the sum of their two indices modulo \(h\), dropping
empty matchings. Allocate the coarse and fine blocks for these
matchings and the \(h\) stars before any labels are chosen.

For a current list of ranked columns use the following assignments.

* In a matching block, give ranked column \(j\) its own word \(u_j\)
  and each unranked column \(u_*\). For a matched pair of occupied
  ranks \(i<j\), encode the score required for their actual column
  labels in the allotted blocks as before. On a nonzero digit only
  the later rank changes word, taking \(+u_i\) or \(-u_i\).
* In the star blocks for rank \(i\), every ranked column uses its own
  word. Unranked columns use the spare word until rank \(i\) is
  occupied. They then take \(+u_i,-u_i\), or \(u_*\), independently
  according to their required scores against that particular label.

At each stage a ranked pair receives its whole correction from its
matching. A ranked and unranked pair receives its whole correction
from the ranked end's star. All other blocks contribute zero to
these inner products. Thus the claimed orthogonalities hold, including
for a choice made using the current entries.

When a new rank is assigned, each earlier ranked column has exactly
the same word in every block as before. Its earlier partners are
unchanged and a new partner in a matching can only have later rank.
The newly ranked column transfers its corrections against older ranks
from their stars to the matching blocks. To realize the transition
on sign squares, replace that entire column first, then update the
unranked columns one at a time. Each updated word is perpendicular
to every older ranked column, and so is each word still awaiting its
update. This proves preservation at every single-column move.

The proof also applies to a rectangular array with any number of
columns, once the frozen and parity rows give the stated uniform
score bound.

### The first column costs about \(\log_2 n\) rows in the worst case

For one designated column \(i\), there is an exact test for a chosen
reserve of \(r\) rows. For every other surviving column \(j\), look
at the \(d+r\) deleted or reserved original rows. The two columns
must agree at least \(d/2\) times there and disagree at least \(d/2\)
times. Indeed, this is precisely the condition for their frozen
inner product to have magnitude at most \(r\), by orthogonality of
the original columns. That bound suffices. Set the new entries of
column \(i\) to one and choose the \(r\) signs of each other column
to cancel its frozen score. The required score has the parity of
\(n-r\), hence of \(r\).

If \(d=o(\log n)\), then for any fixed \(\epsilon>0\) and large
enough \(n\), a uniformly sampled reserve of
\(r=\lceil(1+\epsilon)\log_2 n\rceil\) rows passes this test with
probability tending to one. On the \(n\) surviving donor rows the
population of either sign of the product \(ij\) is at most \(N/2\).
Thus each specified \(r\)-letter word in an ordered sample without
replacement has probability at most
\((N/(2(n-r+1)))^r=(1+o(1))2^{-r}\).
A union bound on the sampled rows alone bounds the failure probability by
\[
 (2+o(1))\,n\,2^{-r}
             \sum_{u=0}^{d/2-1}\binom{r}{u}.
\]
The sum is \(2^{o(r)}\) since \(d=o(r)\). For fixed \(d>0\) the
same estimate gives a successful reserve of size at most
\(\log_2 n+(d/2-1)\log_2\log_2 n+O_d(1)\). In particular the general
short-interval construction admits these first-column repairs at
every sufficiently large multiple of four.

The leading coefficient cannot be reduced for arbitrary donors.
Take a Walsh donor \(H_{x,y}=(-1)^{x\cdot y}\) with \(N=2^s\)
and \(d>0\). On the \(k=d+r\) deleted or replaced original rows, two
columns agree up to sign when their label difference is perpendicular
to all \(k-1\) differences from the first row label. Thus the class
of any designated column contains at least \(N/2^{k-1}\) donor columns.
If another column in its class survived, their inner product on those
\(k\) original rows would have magnitude \(k\). The frozen rows would
then contribute an inner product of magnitude \(k\), which \(r<k\)
replacement signs cannot cancel. At most the designated column and
the \(d\) deleted columns can lie in the class. Consequently
\[
                     r\ \ge\ 1+\log_2\!\frac{N}{d+1}-d .
\]
At \(d=4\) this lower bound and the preceding upper bound both have
leading coefficient one on \(\log_2 n\).

The [finite test](../tests/test_cropped_core.py) also exercises the
many-column procedure. It deletes twelve rows and twelve columns from
the Walsh matrix of order 1024, designates columns 2, 17 and 61 of
the crop (numbered from zero), and compares all their inner products
with the required three rows of \(1012I\). It checks all signs and
all entries of the 552 frozen rows.
