# Cropping one inner layer and repairing every inner fiber

At every sufficiently large multiple of four \(n\) the
[exact-scale construction](exact_bulk_singular_values.md) admits a
nonsingular \(n\)-square crop with all deletions in one inner layer.
Each fiber has three explicit sign classes. At least \(G(t-3)\)
directions, supported fiber by fiber, have the exact singular value
\(\sqrt n\), where \(G=n^{3/4+o(1)}\) is the number of fibers and
\(t=n^{1/4+o(1)}\) their original width. Another choice fixes every
within-fiber row pair and every within-fiber column pair at the same time
and retains that entire singular action. Full rank is proved for the
first choice. For the second, completing the singleton borders reduces
to a square of order \(2G-d\), where \(d=tG-n\). This yields a necessary
condition on the remaining signs. Independent uniform hole signs leave
at least \(d(t-1)^2/2\) failed pairs on each axis with probability
\(1-\exp[-\Omega(n/t^2)]\), for every choice of the two borders.

## An invertible minor with prescribed inner labels

Put \(Z=\exp(\log n/\sqrt{\log\log n})\). Choose a power of four
\(t\asymp n^{1/4}/Z\) and powers of two \(g\asymp(n/t)^{2/3}\),
\(K\asymp(n/t)^{1/3}Z^{1/6}\). Choose a symmetric Hadamard order
\(h\) just below \(h_*=n/[t(g-K+4)]\). The
[dyadic progression](symmetric_hadamard_orders.md#gaps-and-a-principal-submatrix-at-any-large-order)
gives \(h_*-h\le\exp(O(\log n/\log\log n))=Z^{o(1)}\).
Take \(a=2\lfloor n/(2th)\rfloor-2\) and divide
\[
             w=(n-tah)/4=bh+c,\qquad 0\le c<h .
\]
Then \(th/2\le w<th\), \(u=a-g+K\ge0\) is even, and
\(u=O(hZ^{o(1)})=o(K)\), since \(g\asymp h^2\).
Both \(b=O(t)\) and \(c=O(h)\) are \(o(K)\). Use the original
[three dyadic coefficients](dyadic_two_weight_seed.md) and let
\(P,T\) be the outer ternary matrices called \(P,Q+R\) in the
[exact-scale proof](exact_bulk_singular_values.md). They have disjoint
supports, weights \(ah,w\), and \(PT^{\mathsf T}+TP^{\mathsf T}=0\).
In the remaining positions one may choose either sign for each
constant block \(J_t\). These signs vanish on zero-mean inner vectors.
For \(G=gh\), \(N=tG\), the overshoot satisfies
\[
        d=N-n=th(K-u)-4w\asymp n^{3/4}Z^{-1/6}=o(G),
        \qquad G\asymp n^{3/4} Z.
\]

Delete the coordinate labelled \(0\) in \(d\) outer row fibers and
\(d\) outer column fibers. The full zero-mean fiber space has an
orthogonal action scaled by \(\sqrt n\). On it, each such deletion
removes the unit vector \(v=(e_0-\mathbf1/t)/\sqrt{1-1/t}\), retaining
precisely the zero-mean vectors on the surviving coordinates.
The compression of the original map between these \(G\) distinguished
unit vectors has matrix
\[
   L=\frac{\sqrt t}{\sqrt t+1}P-2T .
\]
Indeed the bent kernel \(B\) has \(B_{00}=1\) and row sum \(\sqrt t\),
while \(J_t-2I\) acts by \(-2\) on \(v\). The two weight identities
make \(LL^{\mathsf T}\) a positive multiple of \(I\).
Take a nonzero \(d\)-minor of \(L\) for the deletion labels. Jacobi's
complementary minor identity on the full zero-mean action gives an
invertible retained zero-mean compression, since its inverse is its
transpose divided by \(n\).

It remains to include the \(G\) retained fiber constants. The hole
positions outside \(P,T\) form a regular bipartite graph of degree
\(h(K-u)-w>0\), hence have a perfect matching. In the determinant of
the full cropped matrix, give every constant hole block an independent
sign. In orthonormal bases separating each retained constant, its
variable occurs only in one entry between two constants, with
coefficient the square root of the product of the two fiber lengths.
The matching monomial therefore has nonzero coefficient, a nonzero
factor times the determinant of the retained zero-mean compression.
The determinant is multilinear in the signs and its uniform sign-cube
average against that matching monomial recovers the coefficient.
Some signing of the holes makes the aligned crop invertible.

## A common localized subspace and an exact smaller test

In the inner labels \(z=(x,y)\) write \(f_z=(-1)^{x\cdot y}\).
Put \(E=\operatorname{span}(\mathbf1,f,e_0)\). Since \(B\mathbf1=\sqrt t
\mathbf1,\ B e_0=f,\ B f=t e_0\), all three native inner matrices
\(B,J_t-2I,J_t\) preserve \(E\) and \(E^\perp\). Vectors in \(E^\perp\)
vanish at \(0\), so none are affected by an aligned deletion. The action
on the direct sum of these \(G\) spaces retains both Gram identities
\(nI\). In each remaining fiber the perpendicular space to these
\(t-3\) directions is spanned by the indicators of the two classes
\(\{z\ne0:f_z=\pm1\}\) and the singleton \(\{0\}\) when retained.

Let \(U,V\) have these disjoint class indicators as columns on the
row and column axes. Let \(D_r=U^{\mathsf T}U,D_c=V^{\mathsf T}V\);
they are positive integral diagonal matrices of order \(3G-d\).
For changes confined between the two residual spaces the complete
list of choices is \(X'=X+UAV^{\mathsf T}\). A mixed class rectangle
forces its \(A\) entry to zero; a constant rectangle of sign \(s\)
allows \(0\) or \(-2s\). Form \(S=U^{\mathsf T}X'V\). Then the whole
square is Hadamard precisely when
\[
                     S D_c^{-1} S^{\mathsf T}= n D_r .
\]
This is the Gram identity in the orthonormal indicator bases, with
denominators given by the class sizes. All other singular directions
are already exact and both cross terms vanish.

## Repairing the within-fiber pairs on both axes

Keep every bent block. Replace the other two inner blocks by
\(ff^{\mathsf T}-2I\) and \(ff^{\mathsf T}\), respectively, keeping
their outer signs. These are sign blocks and the changes act entirely
between the residual spaces. Since \((ff^{\mathsf T}-2I)^2=
4I+(t-4)ff^{\mathsf T}\), the full within-fiber Gram before deletion
is \(nI+dff^{\mathsf T}\) on either axis. On a deleted inner column
at \(0\), the bent and hole blocks give \(\pm f\), and a block of
type \(T\) gives \(\pm\tilde f\), where \(\tilde f=f-2e_0\).
Thus after cropping, the within-fiber row defect at outer row \(i\)
is the restriction of
\[
            m_i(ff^{\mathsf T}-\tilde f\tilde f^{\mathsf T}),
\]
where \(m_i\) counts the deleted outer columns of type \(T\) at
that row. The column formula has margins \(m'_j\). When the
singleton in a fiber was itself deleted the restriction vanishes.
At an intact hole position flipping just the \((0,0)\) sign
subtracts one copy of this defect on each axis. We must prescribe
\(m_i,m'_j\) flips at the retained singleton labels.

Here is a choice that realizes the margins. The
[dyadic extension](dyadic_two_weight_seed.md) has \(\beta=g/K\)
groups on either axis, each of outer size \(M=Kh\). All off-diagonal
group blocks come entirely from \(P\); on a pair of different groups
their signs are a scalar times the same \(M\)-square Hadamard
matrix \(H_M=H_K\otimes H_h\). Indeed each appended term in the
dyadic formula has \(H_K\) on the old tensor positions, and the
terms partition pairs of different new labels. Within a diagonal
group the \(T\)-mask is regular of degree \(w\), and the hole mask
is missing only \(hu+w=o(M)\) neighbors on each side.

Distribute the \(d\) deletions among the \(\beta\) groups in counts
differing by at most one. Choose uniform row and column subsets of
those sizes in each group, using the same counts on both sides.
For each outer row or column its margin is hypergeometric with
mean \((1+o(1))\mu\), where \(\mu=dw/G\gg\log G\) and \(\mu=o(M)\).
A hypergeometric tail bound and the union bound give a choice with
all margins in \([\mu/2,2\mu]\). In a diagonal group the totals
at retained row and column singletons agree. Each equals \(w\)
times the number deleted on its side minus the number of \(T\)
entries between the two deletion sets.

On the retained square of side \(m=M-o(M)\) these margins admit a
simple bipartite graph. In the complete mask, the bipartite flow
criterion for \(s\) chosen rows has right side
\(\sum_j\min(s,m'_j)\). For \(s\ge2\mu\) this equals the total, and
for \(s<2\mu\) it is at least \(m\min(s,\mu/2)\ge2\mu s\) for
large \(n\). Now remove any occupied forbidden edge \((i,j)\)
by switching it with an occupied edge \((i',j')\) for which the
two new edges are empty and allowed. Among row or column labels
that could prevent this switch there are \(o(m)+2\mu\) on either
axis. Together they cover \(o(m\mu)\) occupied edges; at least
\(m\mu/2\) exist. Each switch decreases the number of forbidden
edges. Flipping the \((0,0)\) sign on the resulting hole edges
therefore repairs every within-fiber pair on both axes. These flips
preserve the displayed exact action on \(E^\perp\).

## Which cross-fiber equations remain?

For these particular block substitutions there is a further
constraint at every order. Let \(S\) be the freely signed outer
hole mask, \(V_0=T+S\), and \(A=P+V_0\), a sign matrix on the
outer labels. Before the final singleton flips the full parent is
\[
       P\otimes B-2T\otimes I+V_0\otimes ff^{\mathsf T}.
\]
At two *nonzero* inner row labels the defect before deletion has
outer coefficient
\(tV_0V_0^{\mathsf T}-2(TV_0^{\mathsf T}+V_0T^{\mathsf T})\),
times the product of their \(f\) signs. This follows by expanding
the Gram using \(Bf=t e_0\) and the mixed identity for \(P,T\).
That coefficient is group diagonal. At a deleted column singleton
the two nonzero inner rows see their \(f\) sign times the
corresponding entry of \(A\). The final singleton flips do not
affect those rows.

Write \(S_j\subseteq[M]\) for the deleted outer positions in group
\(j\). In group \(i\), let \(A_i\) be its \(M\) rows of \(A\)
restricted to the \(d\) deleted outer columns. Between different
groups \(i,j\), the remaining nonzero-inner-label Gram coefficients
are precisely \(-A_iA_j^{\mathsf T}\). On columns deleted from
each group \(j\ne i\), \(A_i\) contains \(H_M[:,S_j]\) times the
group sign. Consequently, perpendicularity between all the groups
would imply
\[
          \sum_i\left|\bigcup_{j\ne i}S_j\right|
            \le \sum_i\operatorname{rank}A_i\le d
            =\sum_i |S_i| .
\]
A position belonging to a single \(S_j\) contributes \(\beta-1\)
on the left; a position of multiplicity at least two contributes
\(\beta\). Since \(\beta\ge3\) for large \(n\), this forces all
\(S_j\) to be identical. Transposition gives the same requirement
on the deleted outer rows. In particular this repair alone can
give a full square only if \(\beta\mid d\), equivalently \(\beta\mid n\).
The general weighted class test permits changes in additional
rectangles, including singleton borders of bent blocks between
different groups. Those choices change the cross-group equations.
Existence of a successful choice at all large orders remains open.

There is an exact test for changing *all* singleton borders while
keeping the nonzero-label bulk of this simultaneous repair fixed.
Put \(K_r=tV_0V_0^{\mathsf T}-2(TV_0^{\mathsf T}+V_0T^{\mathsf T})\).
To make all nonsingleton rows orthogonal, the new singleton columns
must have signs \(f_z U_{ij}\) on a nonzero inner row \((i,z)\), where
\(U\) is a \(G\)-by-\((G-d)\) sign rectangle satisfying
\[
                         UU^{\mathsf T}=AA^{\mathsf T}-K_r .
\]
Indeed removing *all* original singleton columns subtracts
\((AA^{\mathsf T})_{ik} f_z f_{z'}\) from nonsingleton row inner
products. The new columns must therefore supply the displayed
coefficient times \(f_z f_{z'}\). On an individual fiber \(i\)
the required Gram of these new rows is \((G-d) f_* f_*^{\mathsf T}\)
with \(f_*=f|_{z\ne0}\), since \((K_r)_{ii}=d\).
Its rank is one, forcing exactly the claimed form of every
singleton column on that fiber. Conversely any such \(U\) makes
all nonsingleton rows mutually orthogonal. The transposed calculation
tests the other border independently for the nonsingleton columns.

Write \(r=G-d\) and let \(B_*\) be the bent block with its zero row
and column removed. The identities for \(B\) give \(B_* f_*=-f_*\)
and \(B_*^2=tI-f_*f_*^{\mathsf T}\). The nonsingleton bulk therefore
has exact singular action on all \(G(t-2)\) directions perpendicular
to \(f_*\) in their respective fibers. Both singleton borders vanish
on those directions. On the remaining \(G+r\) coordinates the full
Gram test asks whether the following matrix has row Gram \(nI\):
\[
 \begin{pmatrix}D&\sqrt{t-1}\,U\\[2pt]
             \sqrt{t-1}\,V^{\mathsf T}&W\end{pmatrix},\qquad
 D=-P-2T+(t-1)V_0 .
\]
Here \(U,V\) are sign rectangles of size \(G\times r\) and \(W\)
is the \(r\)-square sign corner. The factors \(\sqrt{t-1}\) come from
the length of \(f_*\). In particular \(nI-DD^{\mathsf T}=(t-1)UU^{\mathsf T}\),
so at least \(d\) singular values of \(D\) must equal \(\sqrt n\).
Also \((t-1)U^{\mathsf T}U+W^{\mathsf T}W=nI\). Thus the outer matrix
\(AA^{\mathsf T}-K_r=UU^{\mathsf T}\) has eigenvalues in
\([0,n/(t-1)]\) and rank between \((t-1)Gr/n\) and \(r\), since
its trace is \(Gr\).

Independent uniform hole signs almost always violate the necessary
singular-value condition. Indeed \(\|P\|+(t-3)\|T\|=\sqrt{ah}+
(t-3)\sqrt w=o(\sqrt n)\), whereas \(S\) is group diagonal with
blocks of side \(M=Kh=o(n/t^2)\). For unit vectors \(x,y\) supported
in one group, \(x^{\mathsf T}Sy\) is a sum of independent signs
with squared coefficients summing to at most one. Hoeffding's bound
on two \(1/4\)-nets of size at most \(9^M\), followed by a union
bound over the \(\beta\) groups, gives
\[
 \Pr\{\|D\|\ge\sqrt n\}
 \le \Pr\{\|S\|\ge\sqrt n/(2t)\}
 \le 2\beta\,9^{2M}\exp[-n/(32t^2)]
 =\exp[-\Omega(n/t^2)].
\]
The same estimate applies to the pair-probability target even if all
singleton entries may depend on the sampled bulk. Choose one nonzero
row uniformly and independently from each fiber and multiply it by its
\(f_z\) sign. On these rows the error Gram is \(LL^{\mathsf T}-M_r\),
where \(L\) contains the \(r\) arbitrary singleton entries per row and
\(M_r=AA^{\mathsf T}-K_r=(nI-DD^{\mathsf T})/(t-1)\). This error
has zero diagonal and rank at least \(\operatorname{rank}M_r-r\).
Each nonzero unordered pair contributes a matrix of rank two, so
every selection contains at least \((\operatorname{rank}M_r-r)_+/2\)
failed pairs. Each nonsingleton pair from different fibers is sampled
with probability \(1/(t-1)^2\). Hence on \(\|D\|<\sqrt n\) the
whole array has at least \(d(t-1)^2/2\) failed row pairs. The same
lower bound holds for column pairs. This exceeds \(n/2\) by a factor
tending to infinity, since \(dt^2/n\asymp n^{1/4}Z^{-13/6}\).
The remaining existence question permits deliberate correlations among
the hole signs and changes in other residual class rectangles.
