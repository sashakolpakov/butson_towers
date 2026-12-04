# Fresh arithmetic contacts from a fixed donor mean

Let \(n\) be a sufficiently large multiple of four, let \(\ell=\log(2n)\),
and take the donor, its \(n\)-square crop \(A\), and its panels \(E,F\)
and integer matrix \(W\) from the [prescribed-corner construction](prescribed_hadamard_corner.md).
The deleted Hadamard corner has order \(d=(\log n)^{o(1)}\) and the
donor has order \(N=n+d\). Fix \(1\le t\) with
\[
         K=d+t,\qquad 2^{K-1}\le\sqrt n/\ell^{20}.
\]
From the explicit fractional donor mean with one designated row and column
there is a continuous bounded martingale in the sign cube and the operator
ball of radius \(\sqrt n\) that gains \(t-1\) new sign rows and \(t-1\)
new sign columns with probability \(1-O(\ell^{-5/2})\). Each of these
lines is orthogonal to all other lines on its own axis. Every designated
action is retained in later stages. Dephasing the first row and column
selected at the start preserves the normalized design margins throughout.
One can take \(t=(\tfrac12-o(1))\log_2 n\).

In particular two newly obtained rows give an exact left singular direction
\((e_i\pm e_j)/\sqrt2\) with partner whose coordinates, before dividing
by \(\sqrt n\), are \(0,\sqrt2,-\sqrt2\). The partner is nonzero on
exactly \(n/2\) coordinates. Integer combinations of four designated
rows also have the partner prescribed by their actual sign words.
The [multiple-anchor rounding theorem](multiple_donor_anchors.md)
supplies a single sign square compatible with all the designated actions
at a successful stop. Orthogonality of the remaining lines of that sign
square is open for this construction.

## The fixed mean at a stage

Use the donor's canonical sign coordinates until the final dephasing.
After \(j\) choices let \(I_j,J_j\) be their row and column labels and
let \(V_j,U_j\) have the chosen row words (transposed) and column words
as columns. Write \(P_I,P_J\) for coordinate inclusion matrices.
The [word selection proof](multiple_donor_anchors.md#choosing-the-words-before-rounding-the-square)
gives, also after conditioning on preceding choices,
\[
 FV_j=W^{\mathsf T}E_{:,I_j},\qquad EU_j=WF_{:,J_j},\qquad
 V_j^{\mathsf T}V_j=U_j^{\mathsf T}U_j=n\,\mathrm{Id}_j,\qquad
 (V_j)_{J_j,:}=(U_j)_{I_j,:}^{\mathsf T}.
\]
Put
\[
 R_j=[F^{\mathsf T},\sqrt n P_J,V_j],\qquad
 L_j=[E^{\mathsf T}W/\sqrt n,U_j,\sqrt n P_I].
\]
Their common Gram matrix is \(nI+O_{\rm op}(K\sqrt n)\). Write
\(Q_{R,j},Q_{L,j}\) for their span projections and \(T_j\) for the
partial isometry which maps \(R_j\) column by column to \(L_j\)
and vanishes on the orthogonal complement of \(R_j\). Fix once for
all stages
\[
        \alpha=\ell^6/\sqrt n,\qquad
        S_j=\sqrt n\,T_j+
             (1-\alpha)(I-Q_{L,j})A(I-Q_{R,j}).                 \tag{1}
\]
In particular \(S_1\) is specified once the first pair of words is
fixed, before any further labels or the probabilities of later
branches are chosen.

All chosen lines are sign lines with the indicated actions. The
estimates in the [fractional reference proof](multiple_donor_anchors.md#a-fractional-matrix-with-all-designated-actions)
apply with this common larger shrinkage. More precisely, with
\(h=C K^{3/2}\sqrt n\) bounding the number of donor bits edited in
each chosen word, every cell off the designated rows and columns satisfies
\[
         (S_j)_{ab}=(1-\alpha)A_{ab}+O(K^{5/2}/\sqrt n).
                                                                  \tag{2}
\]
To see the uniformity in \(\alpha\), the error terms before shrinkage
are those from the old span projections, bounded by
\(C K(h+\sqrt n)/n\). Multiplication by \(1-\alpha\in(0,1)\)
only reduces their bound. On the two complementary spans the singular
values of \(S_j\) lie between
\((1-\alpha)\sqrt{N-Cjh}\) and \((1-\alpha)\sqrt N\).
Indeed \(A\) is a \(\sqrt N\)-isometry on \(\ker F\), and the discarded
left projection on its restricted image has norm \(O(\sqrt{jh})\),
as proved there. Thus (2) gives at least \(\alpha/2\) entrywise slack,
and the complementary operator norm has slack at least
\(\alpha\sqrt n/2\). Its singular values are all
\(\sqrt n-(1+o(1))\alpha\sqrt n\), uniformly in \(j\le t\).
Precisely \(d+2j\) directions are saturated on each axis.
For an ordinary row \(a\) the leverage \(\|Q_{L,j}e_a\|^2\) is
\(O(K/n)\), since the corresponding row of \(L_j\) has norm at
most \(\sqrt K\). The same statement applies to ordinary columns.
Consequently no ordinary coordinate direction is already saturated.

## Averaging the next available choices

Fix a history through stage \(j<t\). In the word selection proof a
fresh row has to split each current column type nearly in half and
have bounded total squared correlation with the \(j\) previous row
words. Of the \(n\) labels, the first rule excludes \(O(g^2\ell^4)\),
where \(g=2^{d+j-1}\), the second excludes at most \(n/4\), and at
most \(t\) have already been used. There are at least \(n/2\) good
row labels and independently at least \(n/2\) good column labels.
Choose a uniform label from each of these two sets, using their product
law. For every chosen pair \((i,j')\), pin their crossing to
\(A_{ij'}\), insert the previously prescribed crossings, and perform
the integral score repairs of that proof. Break ties by increasing
coordinate index. These repairs avoid the pinned sites; the proof's
type counts and Hamming bounds hold for every pair, including after
the crossing is fixed. In particular the resulting words \(u,v\) may
depend on both labels. Each differs in at most \(h\) positions from
\(A_{:,j'}\) or \(A_{i,:}^{\mathsf T}\), respectively. Let \(Y\) be
the value of (1) with these additional words and let \(\bar Y\) be
the expectation over these finite choices, for this fixed history.

The following two bounds concern this barycenter:
\[
 \max_{a,b}|(\bar Y-S_j)_{ab}|
       \le C(K^{5/2}/\sqrt n+1/n),\qquad
 \|\bar Y-S_j\|_{\rm op}\le C(h+1)/\sqrt n .                    \tag{3}
\]
Old designated rows and columns of \(Y-S_j\) vanish. For an ordinary
cell the chance of touching the newly chosen row or column is at most
\(4/n\), and the displacement is then at most two. At the other
choices both entries obey (2) with precisely the same \(\alpha\).
This proves the first bound.

For the second, let \(\Pi_L,\Pi_R\) be the increments in the two span
projections on adding the choices. Both are orthogonal projections of
rank two. On the left, project \(e_i,u/\sqrt n\) off the old \(L_j\).
The two projected vectors have Gram bounded below by \(I/2\) for
sufficiently large \(n\). Indeed \(\|Q_{L,j}e_i\|^2=O(K/n)\).
The inner products of \(u/\sqrt n\) with the columns of
\(L_j/\sqrt n\) are \(F_{:,j'}/\sqrt n\) in the donor block, zero
in the previous \(U_j\) block, and \(u_{I_j}/\sqrt n\) in the
coordinate block. Their squared norm is \(O(K/n)\), and
\(L_j/\sqrt n\) is uniformly well conditioned. The unprojected cross
product \(e_i^{\mathsf T}u/\sqrt n\) has magnitude \(1/\sqrt n\).
The right side uses \(e_{j'},v/\sqrt n\) and the transposed proof.

It follows that each span increment is bounded above in the positive
semidefinite order by twice the sum of its two projected vector
outer products. Uniform choice from at least \(n/2\) labels gives
\[
 \|\mathbb E e_i e_i^{\mathsf T}\|\le2/n,\qquad
 \left\|\mathbb E\, A_{:,j'}A_{:,j'}^{\mathsf T}/n\right\|
      \le 2\|A\|^2/n^2=O(1/n).
\]
The squared norm of \((u-A_{:,j'})/\sqrt n\) is at most \(4h/n\)
for *every* label pair. Using
\((x+y)(x+y)^{\mathsf T}\preceq2xx^{\mathsf T}+2yy^{\mathsf T}\)
therefore gives
\[
          \|\mathbb E\Pi_L\|,\ \|\mathbb E\Pi_R\|
                                \le C(h+1)/n .                    \tag{4}
\]
No independence between edited words and labels, or between the two
span increments, enters this estimate.

The new partial isometry extends \(T_j\), because it maps every old
basis column to its old partner. Their difference is a partial
isometry supported between \(\Pi_R\) and \(\Pi_L\). The operator norm of its expectation is at most \(\sqrt{\|\mathbb E\Pi_R\|\,\|\mathbb E\Pi_L\|}\), by testing
against fixed unit vectors and applying scalar Cauchy--Schwarz.
Likewise \(\|\mathbb E[\Pi_L A\Pi_R]\|\) is at most \(\|A\|\)
times this square root. Expanding the two complementary projections
in (1) leaves two further terms bounded by
\(\|A\|\|\mathbb E\Pi_L\|\) and \(\|A\|\|\mathbb E\Pi_R\|\).
Since \(\|A\|\le\sqrt N\), this proves the operator bound in (3).

## A bounded martingale from \(S_j\)

Take \(\lambda=c_0\ell^{7/2}\) for a sufficiently small absolute
\(c_0>0\), and put
\[
                 S^- = S_j+\lambda(S_j-\bar Y).
\]
On the unprescribed cells, (3) and \(K=O(\ell)\) bound this
displacement by \(\alpha/4\). On the unprescribed singular block
its norm is \(O(\ell^5)=o(\alpha\sqrt n)\). The displacement
vanishes on both old singular actions. Thus \(S^-\) remains feasible
with strict slack off the old actions and designated border, as does
\(\bar Y\). During the first chord no additional cube contact or
singular saturation is forced in its interior.

Run scalar Brownian motion on \([S^-,\bar Y]\) from \(S_j\), stopped
at the endpoints. Its probability of hitting \(\bar Y\) is
\(\lambda/(1+\lambda)\). If the chord degenerates, start the next
step at \(\bar Y=S_j\) with probability one. On the reverse exit
stop the construction. On reaching the barycenter, split its finite
law to sample \(Y\) by continuous martingale paths: partition its
label choices into two nonempty groups and run Brownian motion from
their common weighted barycenter along the chord joining the
conditional barycenters. The two exit probabilities are the group
probabilities. Recurse inside the selected group. If two conditional
barycenters coincide, use an independent coin with those probabilities
and keep the matrix fixed during that choice. All paths stay in the
convex feasible set, and at a leaf the matrix is the corresponding
\(S_{j+1}\). This uses finitely many stopped Brownian motions and
finite sums for each history. Labels, tie breaking, group partitions
and conditional means can all be fixed in advance on the finite tree.
The concatenation with fresh noises is therefore an adapted bounded
continuous martingale.

A pin or saturated action acquired during a split is compatible with
the leaf actually reached. A weighted average of sign-cube matrices
can equal a sign at one cell only if all its summands share that entry.
Likewise, if contractions \(X_a\) of norm at most \(\sqrt n\) satisfy
\(\|(\sum p_a X_a)y\|=\sqrt n\) at a unit \(y\), equality in the
squared-norm convexity inequality forces all the \(X_a y\) to equal
the same vector for \(p_a>0\). Transposition gives the left-action
statement. In the interior of a splitting chord all remaining leaf
weights are positive, so every new action there persists on all leaf
descendants of that chord. At a branch endpoint apply the same
argument within the selected group. At the leaf the two new coordinate
lines are saturated; their coordinate directions had leverage
\(O(K/n)\) and strict norm deficit at the preceding \(S_j\).
The subsequent stages keep them. The fixed mean (1), rather than
an average formed by first erasing specified lines of a finished
matrix, starts each new stage. The high forward probability results
from (3), which leaves room for the compensating reverse exit.

At most \(t-1\) stages each have conditional reverse probability at
most \(1/(1+\lambda)\), giving the asserted success probability.
On a successful terminal path there remain \(n-d-2t\) unsaturated
singular values. Uniformly over the chosen words, at the final \(S_t\)
and also at an earlier reverse exit,
\[
 \operatorname{tr}(nI-XX^{\mathsf T})=(2+o(1))\alpha n^2,\qquad
 \|nI-XX^{\mathsf T}\|_F^2=(4+o(1))\alpha^2 n^3 .
\]
Indeed the complementary singular values at \(S_j\) were
\(\sqrt n-(1+o(1))\alpha\sqrt n\); the reverse exit changes these
by \(O(\ell^5)=o(\alpha\sqrt n)\) and leaves the saturated actions
unchanged. These estimates describe a terminal fractional matrix.
They do not give the required pair-failure estimate for a full sign
matrix at order \(n\).
