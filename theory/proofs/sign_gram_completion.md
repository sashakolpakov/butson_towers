# Completing prescribed groups of sign rows and columns

For every sufficiently large \(4\mid n\) there is a rational square
\(Y\) with \(Y^{\mathsf T}Y=nI\) and a sign submatrix of side
\(n-O(n^{6/7+o(1)})\). One can also require at least
\(c n^{3/7}\) entire rows and \(c n^{3/7}\) entire columns to
be signs in the same square. Here \(c>0\) is absolute. The groups
to be completed may be prescribed among the retained groups. Correcting
the pair errors on matchings improves \(c n^{3/7}\) to
\(c' n^{4/7}/\sqrt{\log n}\) using the same core and sign distribution.
[Matching corrections](sign_gram_star_correction.md)

## A sign Gram with a prescribed number of rows

Let \(L\) be a symmetric integer matrix of order \(k\ge2\), with
diagonal \(M\). Suppose that there are bits \(b_i\) such that
\[
                  L_{ij}\equiv M-2(b_i+b_j)\pmod 4 .
\]
These congruences hold for the Gram of any \(M\) sign rows, with
\(b_i\) the parity of the negative count in column \(i\). There are
absolute constants \(C,\eta>0\) such that
\[
        M\ge C k^3,\qquad \|L-MI\|_{\rm op}\le\eta M              \tag{1}
\]
imply that \(L\) is the Gram of an \(M\)-by-\(k\) sign matrix.

**Real weights.** Choose a power of two \(K\) between \(k\) and
\(2k\). Reserve \(H\) rows, with \(H\) a multiple of \(4K\) between
\(C_0 k^3\) and \(C_0 k^3+4K\) for a sufficiently large absolute
\(C_0\). Increase \(C\) so that \(M'=M-H\ge M/2\).
Set \(D=(L-MI)/M'\), with zero diagonal. The matrix with diagonal
one and off-diagonal entries \(\sin(\pi D_{ij}/2)\) is positive
definite for sufficiently small \(\eta\). Indeed the \(a\)-th entrywise
power of \(D\) is a compression of \(D^{\otimes a}\) under
\(e_j\mapsto e_j^{\otimes a}\). Its norm is at most
\(\|D\|_{\rm op}^{a}\), so the off-diagonal operator has norm at most
\(\sinh(\pi\|D\|_{\rm op}/2)<1\).

Take the coordinate signs of a centered normal vector with this
covariance. Two coordinates with correlation \(\cos\theta\) have
opposite signs with probability \(\theta/\pi\), by rotation invariance
in the plane of their two unit directions. Their sign product therefore
has mean \((2/\pi)\arcsin(\cos\theta)\). This gives the prescribed
off-diagonal means \(D_{ij}\). Carathéodory's theorem expresses the
same vector of pair means using at most \(1+\binom{k}{2}\) sign
patterns. Multiplying the convex weights by \(M'\) yields real counts
of total \(M'\) and exact off-diagonal sums \(L_{ij}\).

**Integer counts.** Round each count independently to its adjacent
integers, with its fractional part as the probability of rounding up.
The error in total mass, and that in each pair sum, has mean zero
and variance at most \((1+\binom{k}{2})/4\). Thus some rounding
has sum of absolute pair errors plus \(\binom{k}{2}\) times the
absolute mass error of size \(O(k^3)\), by Cauchy–Schwarz and
linearity of expectation. Remove surplus rows or append rows to make
the mass \(M'\). This changes each pair sum by at most the mass error.
Replace one row by a sign row chosen to give the required column
parities \(b_i\). Every pair sum changes by at most two. As \(4\mid H\),
the residuals \(e_{ij}\) between the target and the present sums
are now multiples of four and \(\sum_{i<j}|e_{ij}|=O(k^3)\).

**Correcting one pair.** For \(z\in\{\pm1\}^k\), let \(z^i\) flip
coordinate \(i\). Take the four rows \(z,z^i,z^j,z^{ij}\).
Replacing one opposite pair \(z,z^{ij}\) by \(z^i,z^j\), or the
reverse, changes only the \(ij\)-sum. Either change of magnitude
four is available. Start a batch of such quartets with \(z\) running
through the \(K\) rows of a Walsh matrix restricted to \(k\) columns.
The \(4K\) rows have zero off-diagonal sums before any replacements.
For pair \(ij\), allocate \(\lceil |e_{ij}|/(4K)\rceil\) batches
and make exactly \(|e_{ij}|/4\) replacements in the required direction.
This costs at most \(\sum_{i<j}|e_{ij}|+4K\binom{k}{2}\) rows.
Our choice of \(C_0\) provides that many. Fill the unused reserve
with complete Walsh batches. This gives exactly \(M\) rows with Gram \(L\).

## Applying the lemma at every large order

Take the core construction and a successful norm choice from
[the rational completion proof](sign_core_orthogonal_completion.md).
Before deleting groups, its sign square \(X\) has \(G\asymp n^{6/7}\)
groups of \(t-1\asymp n^{1/7}\) positions. Put \(M=n-(t-1)G=G-d\),
where \(d=o(G)\). On vectors with sum zero inside each group, \(X\)
is scaled orthogonal with squared scale \(n\). In the orthonormal
basis of group constants its matrix \(B\) satisfies
\(\|B\|=o(\sqrt n)\). Consequently
\[
 nI-X^{\mathsf T}X=L_c\otimes J_{t-1},\qquad
 L_c=(nI_G-B^{\mathsf T}B)/(t-1).
\]
The row formula has \(L_r=(nI_G-BB^{\mathsf T})/(t-1)\).
Both matrices have diagonal \(M\) and integral entries, by the
physical-coordinate formula. For either one,
\[
       \|L_\ast-MI_G\|\le 2\|B\|^2/(t-1)=o(M).
\]
Thus the Gaussian argument, used directly with denominator \(M\),
realizes the desired pair means on **all** group labels at once.
It gives a probability measure on sign vectors. The number of
rows needed for an exact integer realization is a separate constraint.

In fact, drawing \(M\) independent rows from that measure has poor
pair probabilities. For distinct groups \(i,j\) the number of
positive products has a binomial law with mean
\((M+(L_\ast)_{ij})/2\). This mean is an integer by the congruences
below. The success probability for this pair equals the binomial mass
at its mean, which is \(\Theta(M^{-1/2})\) by Stirling's formula,
uniformly since \(\max_{i\ne j}|(L_\ast)_{ij}|=o(M)\).
The integer corrections force many such equalities together.

For the congruences, take one actual column of \(X\) in each group
and let \(b_i\) be its negative-count parity. At distinct groups
its Gram entry is \(- (L_c)_{ij}\), which is congruent modulo four
to \((t-1)G-2(b_i+b_j)\). Since \(4\mid n\), this gives the
required congruence for \(L_c\). Taking rows proves it for \(L_r\).

Retain the groups used in the rational completion proof. Prescribe
any \(k=\lfloor c_0 G^{1/3}\rfloor\) of its column groups, where
\(c_0>0\) is small enough for (1). Their principal submatrix of
\(L_c\) has an \(M\)-row sign factor. Repeat each column of this
factor \(t-1\) times inside its group. Together with the deleted
sign rows of \(X\) on the prescribed columns, this gives exactly
the missing column Gram of the retained core. Its height is
\(M+(t-1)e=n-s\), where \(e\) is the number of deleted groups
and \(s\) is the retained side.

In the rational orthogonal completion the tails of these same
columns have precisely this Gram. A rational orthogonal transformation
of the last \(n-s\) rows sends them to the proposed sign tails.
One can match the vectors successively by reflections in their
differences. Each reflection fixes the vectors already matched.
Independently prescribe \(k\) retained row groups and apply the same
argument to \(L_r\), acting on the last \(n-s\) columns. It fixes the
completed columns and the entire sign core. This produces
\((t-1)k\gg n^{3/7}\) complete sign rows and columns simultaneously.
The remaining entries in the rational border still need to be signs
to obtain a Hadamard matrix.

## How many groups can use this particular extension?

Keeping the deleted sign rows as above leaves exactly \(M=G-d\)
new rows in which to realize \(L_c\) on the selected column groups.
Since \(\|L_c-MI\|=o(M)\), every principal submatrix is positive
definite. Its order cannot exceed \(M\) if it is to be a Gram in
\(\mathbb R^M\). The original deletion takes
\(e=\lceil(d+3)/2\rceil\), which leaves \(G-e>M\) groups for large
\(n\). Thus completion of all retained groups by that particular
assignment of the deleted rows is impossible, even with real entries.
The same rank restriction applies on the row axis.

One can remove this dimension obstruction without changing the
exponent of the core bound. Delete \(e=d\) whole groups instead.
The original estimates give \(d=n^{5/7+o(1)}=o(G)\), and now
\(G-e=M\) while \(n-s=M+(t-1)d\le n^{6/7+o(1)}\).
The earlier deficit rank bound is \(n-s-(2e-d)=n-s-d\), which
still suffices for the rational completion. The moment distribution
and the prescribed-group theorem apply with the same parameters.
To extend all these groups by the displayed sign factors would now
require realizing two Grams at width \(M\) with \(M\) rows.
The proved bound \(Ck^2\log(2k)\le M\) allows much smaller \(k\).
Even completing all the retained rows and columns would leave their
common missing corner to be filled.
