# Keeping a prescribed star orthogonal during the diffusion

At every sufficiently large multiple of four \(n\), the two-panel diffusion
can keep all \(d\) previously failed matched pairs perpendicular throughout
its path. It can also keep any prescribed star of at most
\(\lfloor 0.9\log n/\log\log n\rfloor\) further native–bottom pairs
perpendicular throughout. A star consists of pairs sharing one native row
or one bottom row. The diffusion may depend on the chosen star.

The native sign rows stay fixed. At absorption the bottom rows are mutually
orthogonal sign rows, and their motion alone has at least
\(2^{\Omega(d/2^k)}\) distinct labelled endpoints for a star of size \(k\).
On either axis, the probability that a uniform distinct pair ever has a
nonzero inner product remains \(O(n^{-c})\) for some \(c>0\).

A second construction keeps an entire native-centered star perpendicular.
One prescribed native row is perpendicular to **every** bottom row at
every time. It also keeps the \(d\) matched scores zero. This version
uses both complete panels and replaces \(O(n^{0.985})\) middle-row paths.
It retains the whole-path pair bounds and the endpoint distances of the
middle rows from the native panel words.

## A common change of signs

Write \(n=a+b\), \(b=a+d\), where \(a\sim n/2\) and \(d\asymp n^{0.98}\).
The native rows are \([A_j,-B_j]\), with \(A\) a Hadamard matrix of order
\(a\) and \(B\) a set of \(a\) rows of a Hadamard matrix of order \(b\).
The bottom rows initially have the form \([A_i,B_i]\) for \(i\) in a set
\(I\) of size \(d\). Their native–bottom Gram matrix vanishes except at the
matched pairs \(j=i\), whose score is \(-d\).
[Source and whole-path pair estimates](copied_bottom_cross_pairs.md)

Flip a common subset \(U\) of head columns and a common subset \(S\) of
suffix columns in the bottom bank. The matched scores all become zero
precisely when \(|S|-|U|=d/2\). For an off-diagonal pair with source
labels \(r,t\), its score changes by
\[
   2\sum_{v\in S}B_{rv}B_{tv}-2\sum_{v\in U}A_{rv}A_{tv}.
\]
Let \(r\) be the center of the prescribed star and let \(T\) be its set
of \(k\) leaf labels, excluding the matched pair already covered by the
size equation. These formulas apply with \(r\) on either side of the bank.

First choose a source row \(h\notin\{r\}\cup T\). On the head and suffix,
respectively, take the sign multipliers
\[
             A_r\circ A_h,\qquad -B_r\circ B_h ,
\]
where \(\circ\) means entrywise multiplication. Write \(U_0,S_0\) for
their negative positions. Their sizes are \(a/2,b/2\). For each \(t\in T\),
the word \(A_r\circ A_t\) has zero sum on \(U_0\). Its total sum is zero,
and its inner product with \(A_r\circ A_h\) equals
\(\langle A_t,A_h\rangle=0\). The same argument gives zero sum for
\(B_r\circ B_t\) on \(S_0\). Thus the two selected panels separately
cancel every prescribed off-diagonal score.

We will also need room to exchange columns. Within each panel, call two
positions of the same type when their \(k\) products for the star agree.
There are at most \(2^k\) types per panel. Choose \(h\) uniformly among
the allowed source rows for the moment. For any type of size \(q\), the
sum of its sign multipliers has second moment at most \(Cq\). Indeed the
full row basis of a Hadamard matrix of order \(w\) gives squared
coefficients summing to \(wq\) for the center row restricted to those
positions. In either panel the allowed set contains \(a-k-1\asymp w\)
rows. Consequently the chance of imbalance exceeding \(q/2\) is at
most \(4C/q\). With probability \(1-o(1)\), every type of size at least
\(n^{1/3}\) has at least a quarter of its positions of each multiplier
sign. This follows by summing the bound over \(2^{k+1}=n^{o(1)}\) types.
Fix such an \(h\).

## Restricting the changes to \(O(d)\) columns

Use a binary selection variable for each position of \(U_0\cup S_0\).
Require the size equation, equality of the two selected product sums for
each \(t\in T\), and \(|U|\ge d\). Express the last condition as
\(|U|-z=d\), with integral \(0\le z\le a\). Selecting all of \(U_0,S_0\)
gives an integer solution for large \(n\). Minimize \(|U|+|S|\).

The relaxed optimum is \(5d/2\). The two size conditions give this lower
bound. Selecting every position of \(U_0\) with fractional weight
\(2d/a\) and every position of \(S_0\) with weight \(3d/b\) attains it,
because each selected panel separately has zero product sums. The
constraint matrix has \(m=k+2\) rows and all coefficients have absolute
value at most one. The bounded-variable integer-program proximity theorem
gives an optimal integer solution within \(\ell_1\)-distance
\(m(2m+1)^m\) of an optimal vertex of the relaxation. The objective
coefficients have absolute value at most one, including the zero
coefficient on \(z\).
[Eisenbrand and Weismantel, Theorem 7](https://arxiv.org/pdf/1707.00481#page=8)

For the stated range of \(k\), \(m(2m+1)^m\le n^{0.9+o(1)}=o(d)\).
We therefore have sets \(U\subseteq U_0\) and \(S\subseteq S_0\) with
\[
    |U|=d+o(d),\qquad |S|=3d/2+o(d).
\]
Taking enough head positions matters. Indeed, if all native–bottom
scores vanished, their restriction to the pivot labels \(I\) would give
\[
   B_{I,S} B_{I,S}^{\mathsf T}
     = (d/2)I_d + A_{I,U} A_{I,U}^{\mathsf T}.
\]
This requires \(|S|\ge d\). Our choice leaves room for that rank condition.

## Independent motion with the prescribed scores fixed

Some type in one panel contains \(p\ge (|U|+|S|)/2^{k+1}\) selected
positions. Its size \(q\) exceeds \(n^{1/3}\) for large \(n\). At least
\(q/4\) positions of this type lay outside the original multiplier's
negative set and hence are unselected. Form disjoint pairs, each with
one selected and one such unselected position. The number of pairs is
at least \(p/4\), up to rounding, and is \(\Omega(d/2^k)\).

For each pair use a separate standard Brownian motion from zero, stopped
on hitting \(\{-1,1\}\). Use its stopped value and its negative as the two
bottom column multipliers. Keep all other multipliers at their prescribed
signs. At either exit exactly one of the pair is flipped. At every time
the two fractional flip weights \((1-\eta)/2\) add to one. The columns
belong to the same panel and have identical products for every leaf,
so each of the \(k+1\) score equations holds along the entire path.
The independent exits give distinct labelled bottom sign matrices.
Each endpoint applies one common column sign choice to the bottom
bank, preserving its internal row Gram there.

Run these processes independently of the earlier middle-row diffusion.
The combined matrix is a continuous bounded martingale and reaches a sign
endpoint almost surely. All changes to the earlier path occur in the
\(d\) bottom rows and in \(O(d)\) physical columns, including the new
partners in the exchanges. A uniform distinct pair on either axis meets
its affected labels with probability \(O(d/n)\). Outside those labels
the old inner product agrees at every time, giving the claimed
whole-path bound. The remaining native–bottom pairs still matter for
Hadamard existence. The proved upper bound remains above the mixed-pair
stopping threshold \(1/(n-1)\).

## A whole star with one prescribed native center

Fix a native label \(r\). Choose \(m_0=\lfloor n^{1/100}\rfloor\)
distinct native labels \(h\) outside \(I\cup\{r\}\). For each such \(h\),
let \(F^h\) be the \(d\) copied bottom rows with the two dense multipliers
\((A_r\circ A_h,-B_r\circ B_h)\) above. Their matched scores vanish.
Their dots with native row \(r\) are
\(\langle A_i,A_h\rangle+\langle B_i,B_h\rangle=0\) for every \(i\in I\).
Each \(F^h\) has row Gram \(nI_d\).

Use a continuous martingale of weights \((p_h)\) in the probability
simplex, starting at its barycenter. Run Brownian motion in its affine
hull until it reaches a face, then continue in the affine hull of that
face until the next boundary hit. There are at most \(m_0-1\) exits
from bounded faces before absorption at a vertex, almost surely.
Each vertex has probability \(1/m_0\), by the martingale identity for
its coordinate. The bottom bank at time \(t\) is \(F(t)=\sum_h p_h(t)F^h\).
Linearity preserves every prescribed dot. On any fixed bottom head row,
the \(m_0\) possibilities are mutually perpendicular, since they differ
by multiplication by distinct rows \(A_h\). The bottom diffusion thus
has affine dimension \(m_0-1\).

The dense changes can affect every physical column. To retain the column
estimate we use some middle slots to cancel the new bottom contribution.
Start from the distributed diffusion with its original bottom bank.
Fix its parameter \(0<\rho<\min(\varepsilon,1/100)\). Each good middle
row group has \(s\asymp n^{1-\rho}\) labels arranged in elementary
cubes of width \(T\le n^{1/1000}\), with \(T\) dyadic and tending
to infinity. The original bottom bank by itself has a nonzero
column dot only on a set of pairs of probability \(O(n^{-c_0})\).
Removing it therefore leaves the old upper and middle banks with the
same type of whole-path estimate.
[Groups and bottom column products](distributed_two_panel_diffusion.md#assigning-groups-on-the-two-axes)

Take a Walsh matrix \(W\) of dyadic order \(v\asymp n^{1/200}\) whose
first row is positive. Let \(M\) be the least multiple of \(T\) at least
\((v-1)d+n^{1/30}\). Since \(M=O(n^{0.985})=o(s)\), remove \(M\)
middle rows as a union of whole cubes in one good group. Outside that
group's two head and two suffix change groups, the leftover columns and
the skew columns, these rows equal the copied words \([A_i,B_i]\) at all
times. The excluded positions have size \(O(s+u+d)\), where \(u/n\)
has a fixed power saving. On a union of whole row cubes in this one
template, the copied column products vanish except on a set of uniform
pairs of probability \(O(n^{-c_1})\). For two head columns this follows
from disjoint Walsh supports on every selected cube. Distinct Walsh
frequencies suffice for two suffix columns. For a mixed pair the suffix
frequency must miss the head support.
Subtracting the removed rows therefore preserves the whole-path column
bound. [Whole-cube calculation](copied_bottom_cross_pairs.md#choosing-which-rows-to-copy)

Give each physical column \(c\) an independent uniform label
\(\tau(c)\in\{1,\ldots,v\}\). For every bottom row \(i\) and every
nonfirst Walsh row \(l\), use one of the vacated middle slots for
the word \(c\mapsto F_i(t,c)W_{l,\tau(c)}\), before the corrections
below. Together with the bottom bank itself, these words contribute
to the dot between columns \(c,c'\) exactly
\[
     v\,{\bf1}_{\tau(c)=\tau(c')}\sum_{i\in I}F_i(t,c)F_i(t,c').
\]
This holds for arbitrary values of the simplex weights. With probability
tending to one each label occurs at most \(2n/v\) times, by the
binomial tail bound. Pairs with equal labels then have probability
\(O(1/v)\).

There remain \(q=M-(v-1)d\) empty slots, where
\(n^{1/30}\le q<n^{1/30}+T\) and \(4\mid q\). Choose \(\gg q\)
mutually perpendicular sign words of length \(q\) and cycle through them
as the columns of a \(q\times n\) sign array. Its column products
vanish except for a proportion \(O(1/q)\) of pairs. Multiply its columns
by independent fair signs. [Partial sign frames](partial_row_join.md)

We still have to make each replacement middle row perpendicular to its
assigned native row. At each vertex \(h\), each nonfirst Walsh row gives
independent fair signs across the columns of its tagged replica, since
the tag labels are independent. The same holds individually for each
row of the \(q\)-row array after its column switches. Hoeffding's
inequality bounds all panel dots with all native panel words by
\(C\sqrt{n\log n}\), simultaneously for the polynomial number of rows,
native words and vertices, with probability tending to one for large
enough \(C\). Fix labels and signs meeting this and the collision bound.

Choose one uniform set \(R\) of \(\lceil n^{2/3}\rceil\) columns for
all repairs. At every vertex, each replacement word agrees and disagrees
with its assigned native word on \(n/2+O(\sqrt{n\log n})\) positions
each. A hypergeometric tail bound and another polynomial union bound
give one \(R\) containing at least \(|R|/3\) positions of each kind
for every required repair. The whole-row dot \(D\) is even. Flip
\(|D|/2\) positions of the majority sign of the entrywise product
inside \(R\), separately for each word and vertex. Its assigned dot
is now zero. Each panel distance to every signed native reference is
at least half the panel width minus \(O(\sqrt{n\log n})\), since only
that many signs were changed in a word. In particular these distances
exceed \(n^{1-\varepsilon}\) at every vertex for sufficiently large \(n\).

Give each repaired middle slot the affine combination of its vertex
words with weights \(p_h(t)\). Its assigned native dot vanishes along
the whole path. Outside \(R\) it still equals its tagged replica or
its fixed auxiliary word. Run the retained original middle-row
motions independently. The resulting square is a bounded continuous
martingale with sign endpoints. A row pair can differ from the old
process only if it meets a bottom row or a replaced middle row,
at cost \(O((d+M)/n)\). For column pairs the additional costs above
are \(O((s+u+d+|R|)/n+1/v+1/q+n^{-c_0}+n^{-c_1})\). Each term
has a fixed power saving. The native bank remains fixed, and the
retained middle rows have their original endpoint distances.

The construction specifies one native center before the diffusion
starts. When \(r\in I\), its bottom row at vertex \(h\) equals the
native row \([A_h,-B_h]\). This bottom row is perpendicular to every
other native row, and the duplicate forces a failed pair at every
endpoint. More generally, the Walsh tags and the shared set of repair
positions work for any prescribed polynomial-size list of \(d\times n\)
bottom sign banks. Linear equations shared by those banks persist on
their simplex diffusion. Finding banks with all the necessary cross
equations is a separate existence problem.
