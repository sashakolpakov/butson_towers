# A mixed pair estimate with exact design margins

For every sufficiently large multiple of four \(n\), there is an ordinary
sign square with one row perpendicular to every other row and one column
perpendicular to every other column, in which
\[
                            p_r,p_c=O(n^{-2/3}).
\]
The probabilities refer to uniform distinct row pairs and column pairs
of this same square. Normalize the distinguished row and column to ones,
delete them, and encode positive signs as ones. The resulting binary
matrix has row and column sums \(n/2-1\). In the square below, the sum
of the numbers of failed pairs has order \(n^{4/3}\). The stopping rule
for a full Hadamard matrix requires an expected sum below \(n\).
[Mixed pair stopping rule](gram_pair_threshold.md)

## Choosing the three widths

Use a symmetric normalized Hadamard matrix \(H\) at a width
\(b\asymp n^{2/3}\) with \(b\equiv n\bmod8\). When \(8\mid n\)
take a Walsh order. When \(n\equiv4\bmod8\), take \(b=3^{2j+1}+1\).
Successive choices have bounded ratio. The symmetric form of the Paley
construction at this prime power is given in the
[group construction](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products).
Normalize by a common change of row and column signs after making the
top left entry positive. Write \(h_0,\ldots,h_{b-1}\) for the rows
of \(H\) and use \(0\) for its first column. Thus \(h_0\) is all ones
and every word \(h_j\) starts with a positive sign.

Take a dyadic \(m\) between \(5b\) and \(10b\). Put
\[
               s=2m+b,\qquad r=(n-s)/2,\qquad T=r+m .
\]
Then \(4\mid r,T\) and \(r\sim n/2\). At width \(r\) take an ordinary
sign square \(A\) with \(O(r(\log r)^{10})\) failed pairs on each axis.
The [general construction](crt_pair_probability.md) suffices.

Let \(U\) be an \(r\)-by-\(b\) matrix using \(h_1,\ldots,h_{b-1}\)
as equally often as possible. Let \(l_i\) be the counts, with \(l_0=0\).
For an \(r\)-by-\(m\) matrix \(V\), take \(r/2\) rows from the Walsh
matrix at \(m\), again as equally often as possible. Pair each chosen row
with its negative. Thus \(V^{\mathsf T}{\bf1}=0\). The \(r\)-by-\(s\)
rectangle
\[
                              Z=(V,-V,U)
\]
has balanced rows and an all-positive column at the first coordinate of
the \(b\)-block.

## Completing the column sums of \(U\)

We need an \(m\)-by-\(b\) sign matrix \(F\) such that
\[
 U^{\mathsf T}{\bf1}+F^{\mathsf T}{\bf1}=T e_0 .
 \tag{1}
\]
Every row of \(F\) will start with a positive sign and have signed sum
divisible by four. All but \(O(\sqrt b)\) of its rows will be rows of \(H\).

Take \(L=\lfloor T/b\rfloor-1\) and start \(F\) with \(L-l_i\) copies
of each \(h_i\). These counts are nonnegative. Indeed
\[
  T/b-r/(b-1)=m/b-r/[b(b-1)]\ge 5-o(1).
\]
Across \(U\) and the chosen rows of \(F\) each label now occurs \(L\)
times. The number of remaining rows is \(p=T-Lb\), with \(b\le p<2b\)
and \(4\mid p\). Their column sums must be \(p e_0\).

Let \(d\) be a multiple of four of size \(C\sqrt b+O(1)\), for a large
absolute \(C\). We can choose \(p-d\) nonconstant rows of \(H\), with
repetition, whose noninitial column sums all have magnitude at most
\(d/4\). Here are the details of the discrepancy estimate. Use complete
sets of the \(b-1\) nonconstant rows, then a subset for the remaining
cardinality. A complete set has sum \(-1\) on each noninitial column.
For a subset of a prescribed size \(j\), start with weight \(j/(b-1)\)
on every label. Round the weights to zeros and ones with error
\(O(\sqrt b)\) in each of the \(b\) column sums. For dyadic weights this
follows by rounding the labels with odd numerators up or down at each
denominator \(2^t\). Spencer's signing theorem on these labels, padded
with zero variables to width \(b\), bounds the error at this step by
\(O(2^{-t}\sqrt b)\) in every column. Sum over \(t\). For real weights
take dyadic approximations and use that there are finitely many rounded
outputs. The positive initial column controls the cardinality error, so
changing \(O(\sqrt b)\) memberships gives size exactly \(j\) with the
same order of error. The fractional noninitial column sums have
magnitude at most one. Choosing \(C\) large gives the required bound.
[Spencer, *Six standard deviations suffice*, Theorem 1](https://doi.org/10.1090/S0002-9947-1985-0784009-0)

The rounding can also be carried out with a randomized discrepancy
algorithm. Rounding the initial fractional weight to a dyadic with
denominator at least \(b\) costs at most one in each sum. There are
then \(O(\log b)\) signing steps if the least such denominator is used.
The signing bounds and the two integral margin systems are directly
checkable. [Lovett and Meka, constructive discrepancy algorithm](https://arxiv.org/abs/1203.5747)

Give the last \(d\) rows first entry \(+1\). Prescribe their full
row sums to be the two adjacent multiples of four bracketing \(p/d\),
with multiplicities summing to \(d\) and weighted sum \(p\), possible
since \(4\mid p\). On noninitial columns prescribe sums opposite to
those of the \(p-d\) just-chosen rows. The totals agree because those
rows have sum zero and initial entry \(+1\). The prescribed sums have
the correct parity and have magnitude at most half the respective
width or height for large \(b\). Thus an integral flow fills the
\(d\)-by-\((b-1)\) sign rectangle.

For this last assertion in general, let the rectangle have dimensions
\(H'\)-by-\(W'\). For subsets of \(i\) rows and \(j\) columns the cut
bound on their difference of signed sums is \(iW'+jH'-2ij\).
Complement both subsets when necessary so \(i/H'+j/W'\le1\).
Then \(4ij\le iW'+jH'\), and the absolute margin bounds give every cut.
The integer flow on the positive entries yields signs. This also
finishes (1). [Cut and parity conditions](partial_frame_margins.md#row-and-column-margins-in-the-free-rectangle)

## The sign square

Write \(\sigma=F{\bf1}\). Fill an \(m\)-square sign matrix \(D\)
with row and column sums \(-\sigma/2\). The two lists agree,
their entries are even, and their magnitudes are at most \(b/2\le m/2\).
The same cut argument applies. Set
\[
 E=\begin{pmatrix}
       D&D&F\\
       D&D&F\\
       F^{\mathsf T}&F^{\mathsf T}&H
    \end{pmatrix},\qquad
 X=\begin{pmatrix}
       A&A&Z\\
       A&A&-Z\\
       Z^{\mathsf T}&-Z^{\mathsf T}&E
    \end{pmatrix}.
\]
Let \(a\) be the first coordinate of the \(b\)-block inside \(E\).
Row and column \(a\) of \(E\) are all positive. The sums on its first
two blocks are zero on either axis by the choice of \(D\). On its last
block the vector of sums is
\[
  2F^{\mathsf T}{\bf1}+b e_0
                 =n e_0-2U^{\mathsf T}{\bf1},
\]
using \(2T+b=n\). Thus \(2Z^{\mathsf T}{\bf1}+E{\bf1}=n e_a\),
and the same identity holds for \(E^{\mathsf T}\). Every regular row of
\(X\) is perpendicular to row \(a\) of \(X\), since its two length-\(r\)
products cancel and its row of \(Z\) is balanced. On the last \(s\)
labels the inner products with row \(a\) are exactly \(n e_a\), by the
last displayed sums and the positive column \(a\) of \(Z\). Transposition
proves that column \(a\) is also perpendicular to every other column.

In the first two blocks the row Gram terms are \(2AA^{\mathsf T}\pm
ZZ^{\mathsf T}\), and \(ZZ^{\mathsf T}=2VV^{\mathsf T}+UU^{\mathsf T}\).
A contribution from either rectangular matrix requires equal basis
labels. Counting copies and including regular twins, this gives
\(O(r(\log r)^{10}+r^2/b)\) failed pairs. On the regular-to-exceptional
blocks the only row Gram term is \(\pm ZE^{\mathsf T}\). In each row
of \(E\) the two length-\(m\) pieces agree, so this inner product with
a row of \(Z\) reduces to the inner product of its row of \(U\) with
a row of \(F\) or \(H\). Each basis row matches at most
\(\lceil r/(b-1)\rceil\) rows of \(U\). The \(d\) other rows of \(F\)
cost at most \(O(rd)\) pairs in the two copies. The number of failed
pairs inside \(E\)'s labels is at most \(\binom{s}{2}\). The same
counts hold after transposition, since \(E^{\mathsf T}\) has the same
display with \(D^{\mathsf T}\). The total on either axis is therefore
\[
        O\bigl(r(\log r)^{10}+r^2/b+r\sqrt b+s^2\bigr)=O(n^{4/3}).
\]
Division by \(\binom n2\) proves the probability estimate.

For a lower bound take distinct base rows with the same label in \(U\).
Their \(UU^{\mathsf T}\) entry is \(b\), and the corresponding
\(2VV^{\mathsf T}\) entry belongs to \(\{0,\pm2m\}\). Their sum is
nonzero since \(b<2m\). For that pair, at least one of the two signs
in \(2AA^{\mathsf T}\pm ZZ^{\mathsf T}\) gives a nonzero inner
product, and the same reasoning applies on the column side. There are
\(\Omega(r^2/b)\) such pairs. Hence each square constructed here has
\(\Theta(n^{4/3})\) failed pairs on each axis.

The two regular rows with a common base index differ in precisely the
\(s\) columns of the last block. They belong to \(r\) disjoint pairs.
In a Hadamard matrix each such distance would be \(n/2\), and one
entry change raises at most one of these distances by at most one.
Consequently converting this square to a Hadamard matrix at the same
order, if one exists, would require at least \(r(n/2-s)\sim n^2/4\)
entry changes. The [higher-rank construction](flat_fixed_margin_pairs.md)
keeps the exact design margins and the same pair-count bound while
making every distance \(n/2+o(n)\).
