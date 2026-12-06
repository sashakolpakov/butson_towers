# Which reciprocal heads can extend the tensor frame?

Let \(N=2m\) with \(m\) odd. The [quaternary tensor construction](quaternary_tensor_row_families.md)
joins \(A=C+\mathrm iI_a\), from a symmetric Paley conference matrix,
to \(a\) selected and phased rows \(B\) of an order-\(b\) donor.
It gives \(R\) further orthogonal rows. Each of their tails can be
chosen from its own family, and their heads occur on marked rows of
both \(B^{\mathsf T}\) and \(B^*\). We ask whether *other* rows of
these reciprocal panels can serve as heads.

**Theorem.** At every sufficiently large odd \(m\) there is a choice
of the original donor matching for which at least \(b-G\) reciprocal
heads have no eligible tail, where \(G=2^{R-1}=o(b)\). This holds
simultaneously for \(B^{\mathsf T}\) and \(B^*\). For each of those
head indices \(g\), even a tail over \(\mathbb Z[\mathrm i]\) fails
the equations for orthogonality to the \(a\) original rows. Every
one of the \(R\) marked heads still has its entire family of eligible
fourth-root tails. The other \(G-R\) indices remain untested by this
argument.

The matching can be chosen in the basic construction or the version
with separated imaginary supports, for any fixed precision exponent.
In the latter case both the original and enlarged frames retain the
stated support-extension property. Here \(b-a\asymp N^{1-\delta}\)
for the absolute \(\delta>0\) of the original theorem. In particular
the exclusion holds for this growing gap, well above \(\sqrt N\).
It concerns particular matchings and reciprocal heads. The order
itself and other possible heads remain available for construction.

## Reserving native rows whose signs can vary

We use the [orders and marker columns](quaternary_tensor_row_families.md#choosing-the-orders)
already constructed. Write \(p=a-1\), \(d=b-a\), and let \(u\) be
the Walsh factor. The marker coordinates in this factor are
\(0,e_1,\ldots,e_{R-1}\), with identical outer donor coordinates.
They distinguish \(G\) Walsh row types. The full donor has \(b/G\)
labels in each type. No type is needed more than \(a/G+2\sqrt a\)
times. After assigning the pivots, deleting forbidden Walsh and
conference labels loses at most \(R(b/u+b/v)\) rows per type,
where \(v\) is the order of the second factor.

Put \(k=\lfloor d/(4G)\rfloor\). We will give two donor labels
to each of \(k\) native nonpivots and ultimately choose one. The
asymptotic parameters in the construction give
\[
  2\sqrt a+R(b/u+b/v)=o(d/G),\qquad
  t(b/u)(\log u)^2=o(k),\qquad k=o(p).
\]
Indeed \(u,v\asymp N^{2\delta}\), \(G\asymp u^{1/4}\), and the
number \(t\) of phase slices is either one or a fixed power of
\(\log N\) up to constant factors. Thus even if all \(k\) extra
labels are needed in the same type, the donor still has room.

The choice of these \(k\) native rows matters. On the \(p\) field
indices of \(C\), let \(M_{ji}=1\) when \(C_{ji}=-1\), and zero
otherwise. We need disjoint nonpivot sets \(I,J\), each of size
\(k\), such that \(M_{J,I}\) is nonsingular over \(\mathbb F_2\).
Here is a proof. On the field indices, multiplication by a
nonsquare exchanges the negative and positive off-diagonal entries
of \(C\), and translation preserves them. For any binary diagonal
matrix \(D\), choose a permutation \(P\) from the maps
\(x\mapsto hx+v\) with \(h\) a fixed nonsquare. As \(v\) varies,
the mean number of agreements between the diagonals of \(D\) and
\(PDP^{\mathsf T}\) is at least \(p/2\). This follows by writing
the mean proportion as the sum of the squares of the two bit
frequencies. Choose \(v\) attaining that bound. Over \(\mathbb F_2\),
\[
 (M+D)+P(M+D)P^{\mathsf T}=\mathbf1\mathbf1^{\mathsf T}
                           +I_p+D+PDP^{\mathsf T}.
\]
The diagonal summand has rank at least \(p/2\), so the rank of
\(M+D\) is at least \((p/2-1)/2\).

Choose disjoint row and column sets \(S,T\) giving an invertible
minor of largest such size \(s\). The rank-\(s\) matrix
\[
              M_{*,T}(M_{S,T})^{-1}M_{S,*}
\]
agrees with \(M\) on rows \(S\), columns \(T\), and all
off-diagonal entries whose indices both lie outside \(S\cup T\).
A discrepancy at any such entry would enlarge the invertible minor
by one row and a different column, by the Schur complement. Choose
\(D\) to remove the remaining diagonal discrepancies outside
\(S\cup T\). The remaining differences are supported on rows
\(T\) or columns \(S\), so \(\operatorname{rank}(M+D)\le3s\).
Thus \(s\ge(p/2-1)/6\). Deleting all pivot indices costs at most
\(2R\) in rank; the surviving submatrix contains the required
invertible \(k\)-minor on disjoint sets.

## Choosing pairs of donor labels

The \(G\) exceptional column indices have Walsh coordinate in
\(\operatorname{span}(e_1,\ldots,e_{R-1})\) and all outer
coordinates equal to those of the markers. For every other column
\(g\), consider its entry divided by the entry at the first marker
in a uniformly random donor row of a fixed type. This fourth root
has mean zero. For different phase slices, sum over the unrestricted
translate label \(\lambda\) and use orthogonality of the two columns
of \(K\) in the [separated donor formula](quaternary_tensor_row_families.md#keeping-the-original-rows-separated-in-their-phases).
The twist is independent of \(\lambda\). In the same phase slice the
twist cancels. If the conference or last Hadamard column changes,
average over its unrestricted row label. In the remaining case a
free Walsh bit changes the sign because \(g\)'s Walsh coordinate
is outside the stated span. The same reasoning applies with the
phase factor omitted at \(t=1\).

Take the native rows in \(I\) one at a time. For each, draw two
distinct unused donor labels in its type, uniformly among those
permitted for nonpivots. Both will be phased to match its markers.
If two independent draws come from the full type, their relative
entries at \(g\) are opposite with probability at least \(1/4\).
Indeed a mean-zero fourth root has equal probabilities for opposite
values, and the sum of the four squared probabilities is at least
\(1/4\). The ratio to the first marker fixes exactly the relative
entry after row phasing. At every draw the forbidden labels and
earlier reservations remove only \(o(b/G)\) possibilities from the
type, since \(k=o(b/G)\). After these deletions and sampling without
replacement the conditional probability of opposites is at least
\(1/5\) for large \(N\).

For each fixed \(g\) the probability of fewer than \(k/10\)
opposites is \(\exp(-\Omega(k))\): subtract the conditional means
from the indicators and apply the bounded-difference martingale
inequality. A union bound over the \(b\) columns gives a reservation
of pairs with at least \(k/10\) opposites for every nonexceptional
\(g\). Fix these pairs. Assign the remaining rows to unused labels
in their respective types. The capacity estimate also permits three
choices for a further nonpivot outside \(I\cup J\), if required for
support extension. In particular the native rows indexed by \(J\)
are now fixed.

## Counting residues of the required scores

For a proposed reciprocal head \(e\), a Gaussian integer tail \(y\)
would have to satisfy \(yB^*=-e(C-\mathrm iI_a)\). Restrict both
sides to the fixed native indices \(J\) and work modulo \(8\) in
the Gaussian integers. The left side can take at most
\[
        64^{\,t(b/u)(1+r+\binom r2)},\qquad r=\log_2 u,
\]
values. To see this, first retain only the physical columns of one
phase slice. For fixed outer donor row labels, each score, as a
function of the Walsh row label \(\alpha\), is a fixed row phase
times a linear combination of Walsh characters. This phase may
depend on \(\alpha\) and on the slice, and is fixed before the tail
is varied. Modulo eight each character
\(\prod_{j:\,\xi_j=1}(1-2\alpha_j)\) has degree at most two.
There are \(1+r+\binom r2\) coefficients, each with at most 64
Gaussian residues. Count all \(b/u\) outer row labels and add the
contributions of the \(t\) slices. Restricting the output to
the assigned labels in \(J\) preserves this upper bound.

Now select independently and uniformly one label from each reserved
pair in \(I\). Fix a nonexceptional \(g\) and either reciprocal
panel. For at least \(k/10\) indices the two choices give opposite
entries of \(e\). At least \(k/20\) of these indices have their
first value in the same phase class, real or purely imaginary.
Denote this subset by \(I'\) and condition on all the other choices.
Up to a common fourth root and addition of a fixed vector, the
variable part of the target on \(J\) is
\[
        2\sum_{i\in I'}\epsilon_i C_{ji}b_i,\qquad j\in J,
\]
where \(\epsilon_i\) are fixed signs and \(b_i\) are independent
uniform bits. The term \(\mathrm i e_j\) is fixed on \(J\).
Since \(I',J\) are disjoint, \(C_{ji}=1-2M_{ji}\). Once the value
of \(\sum_i\epsilon_i b_i\bmod4\) is specified, a target modulo
eight determines the entire binary vector \(M_{J,I'}b\).
Its columns are independent. Thus at most four bit assignments can
give any one target, which bounds its point probability by
\(4\cdot2^{-|I'|}\). Conjugating the head preserves the same
calculation.

The logarithm of the bound for the left side is \(o(k)\). For each
nonexceptional head the chance of passing its necessary congruence is
therefore \(\exp(-\Omega(k))\). Sum over both panels, all columns,
and the at most three alternatives for the additional nonpivot.
With probability \(1-\exp(-\Omega(k))\) none passes. For the
separated construction we may now take the alternative giving
nonconstant total masks at the required even heights, exactly as
in the [support extension argument](quaternary_tensor_row_families.md#keeping-the-original-rows-separated-in-their-phases).
The designated marker heads retain their eligible tails because
every label used throughout agrees on the markers and respects the
two reserved donor factors. This proves the theorem.
