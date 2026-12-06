# Which quaternary tails permit a repeated head?

Let $N=Q+R\equiv2\bmod4$, with $Q<R$. Join $d$ mutually orthogonal fourth-root rows $P_j$ of length $Q$ to distinct rows $F_j$ of a fourth-root Hadamard matrix of order $R$. Can we append rows whose entire first blocks coincide with those of distinct native rows, and thus reach height greater than $N/2$? An ordinary tensor tail with both factors sufficiently large cannot do this. A bare prime Paley conference tail excludes even one repeat near half. At tensor width two the missing inner rows give an exact test for the tails that can work.

[Exact finite checks](../tests/test_quaternary_repeated_head_obstructions.py) cover the mask obstruction, the three trees used below, and all complementary half-size Paley cuts at orders 6 and 14. These statements leave open constructions that change the heads. In particular the existing [conference-head construction](real_tail_conference_extensions.md) changes a diagonal phase in each head. The [repeated real sign heads](flat_rows_with_repeated_heads.md) concern a different width congruence.

## A necessary condition on the imaginary masks

Phase each native row to make its first tail entry one. Let $M_j$ mark the imaginary entries of $F_j$ in that gauge, and write $M$ for the matrix with these binary rows. If a new row has head $P_i$ up to an overall fourth-root phase, then the binary coordinate vector $e_i$ belongs to the column span of $[\mathbf1\mid M]$. Equivalently, the $i$th row of this augmented matrix is outside the span of its other rows.

To see this, rephase the whole row and the columns to make native row $i$ all ones and the new head all ones. The new imaginary mask is supported on the tail, say $y$. Its weight is even. Orthogonality at $N\equiv2\bmod4$ gives odd overlap of the imaginary masks of any two mutually orthogonal rows which are also orthogonal to the all-ones row. Thus $(M_i+M_j)y=1$ for every $j\ne i$, or $My=e_i+(1+M_i y)\mathbf1$. The chosen first-tail-entry normalization removes arbitrary row phases. After it, column rephasing adds one common binary word to every mask row, which preserves the augmented column span. In fact the same test applies if the proposed head can differ from $P_i$ by arbitrary real signs at its individual sites, since its relative imaginary mask still vanishes. [Binary overlap calculation](quaternary_adjacent_column_completion.md#three-simultaneous-readouts-at-odd-half-width)

For a real donor all the $M_j$ vanish after a common column gauge. With $d\ge2$ it cannot supply a tail for a repeated head, even if the proposed tail is allowed all four phases.

## The two row labels of a tensor donor

Suppose the donor has row labels $(a,s)$ with $L$ and $h$ possibilities, $R=Lh$. Assume the imaginary mask of row $(a,s)$ has the form $U_a+V_s$ over $\mathbb F_2$, up to row and column rephasings. An ordinary tensor product has this property. Draw each retained label as an edge of the complete bipartite graph $K_{L,h}$. The sum of the augmented mask rows on any cycle vanishes because each vertex appears twice and the cycle has even length. Thus an anchor whose head is repeated must be a bridge of the retained graph.

Suppose $\min(L,h)\ge4$ and $\max(L,h)\ge9$. The full graph has three edge-disjoint spanning trees. To construct them in $K_{4,9}$, give each tree three right vertices. For its own three vertices use respectively the pair of left neighbors $(1,2),(2,3),(3,4)$. At each such right vertex give each of the other two trees one distinct remaining neighbor. Every tree now connects its four left vertices by a path and attaches each other right vertex as a leaf. To enlarge the graph attach each new vertex as a leaf to three distinct opposite vertices, one in each tree.

Removing $t$ retained bridges from the retained graph leaves at least $t+1$ components, counting isolated vertices. Each spanning tree must cross this partition at least $t$ times. Only the $t$ removed bridges could be retained cross edges. Hence $R-d\ge 2t$. Since $d\le Q$, we obtain

$$
                      d+t\le (R+d)/2\le N/2 .
$$

Consequently this strategy cannot pass half by duplicating distinct native heads, no matter how the new tails are chosen. For $Q>N/3$ three mutually orthogonal full rows cannot share the same projective head: projection onto that head, supported on its $Q$ coordinates, would violate Bessel's inequality $3Q\le N$. Thus additional copies of the same head cannot bypass the conclusion in a near-balanced join.

One can also bound the effect of changing the phases of the heads. Suppose that $t$ proposed new rows correspond to distinct anchors and their relative imaginary head entries are confined to one set of $k$ physical coordinates. Real sign changes elsewhere in the heads are unrestricted. Then

$$
                         R-d\ge 2t-3k .
$$

Indeed the overlap computation places the $t$ anchor coordinate vectors in the sum of the tail mask space and the span of the $k$ corresponding native head mask columns. In doing this calculation use a gauge in which the tail masks are additive across the two labels; the same gauge fixes the native head masks. Modulo the space of edge vectors obtained by labeling bipartite vertices and adding the two endpoint labels on each edge, these $t$ vectors therefore have rank at most $k$. The all-ones edge vector also belongs to that space. If the retained graph has $c$ components, and removing the $t$ designated edges leaves $c'$ components, the rank in this quotient is $t-(c'-c)$. In fact an edge vector supported on the designated edges comes from vertex labels exactly when those labels are constant on each of the $c'$ components, with one redundant constant per original component. Thus $c'\ge c+t-k$. The three spanning trees give at least $3(c'-1)$ crossing edges, at most $t$ of which were retained. This proves the bound. An increase by $b$ rows over half the width requires at least $2b/3$ independent head sites in this model.

## The prime Paley conference donor

Let $R=q+1$ with $q\equiv1\bmod4$ prime, and $F=C+iI$ for the standard real symmetric Paley conference matrix. In its natural indexing by $\{\infty\}\cup\mathbb F_q$,

$$
       \min_{w\ne0}|\operatorname{supp}w\cup\operatorname{supp}(Fw)|
                     =R/2+1 .
$$

The union is the same with $C$ replacing $F$. As $C^2=qI$, one of $(\sqrt q I\pm C)w$ is a nonzero eigenvector supported on that union. Write it as $(a,f)$ at infinity and the finite points. The finite part is nonzero, and the finite block of $C$ is convolution with the quadratic character. At nonzero frequencies its multiplier is the quadratic Gauss sum times the quadratic character, taking the two values $\pm\sqrt q$. The Fourier support of $f$ therefore lies in one quadratic-character class together with at most frequency zero. Tao's prime uncertainty theorem gives $|\operatorname{supp}f|+|\operatorname{supp}\widehat f|\ge q+1$. If $a\ne0$ this gives at least $(q+1)/2$ finite locations in addition to infinity. If $a=0$, the eigen-equation at infinity gives $\sum f=0$, excluding frequency zero and giving at least $(q+3)/2$ finite locations. Conversely either eigenspace has dimension $R/2$ since $C$ has trace zero; vanishing off any specified $R/2+1$ sites leaves a nonzero eigenvector. [Tao, Theorem 1.1](https://arxiv.org/abs/math/0308286)

For a proposed extra tail $g$ with head $P_i$, take $w=\overline{g+F_i}$ as a column. Its support has at most $R-Q$ entries: the real part of $\langle g,F_i\rangle$ is $-Q$, and changing one coordinate from $-F_i$ raises the real sum by at least one. Since $Q<R$, $w$ is nonzero. All retained entries of $Fw$ vanish except at $i$, by orthogonality to the native rows. Thus a necessary condition is

$$
                      Q+d\le 3R/2 .
$$

This excludes any repeated native head when $Q/R$ and $d/R$ both tend to one. Row and column equivalences of the donor preserve the estimate on the two support sizes. The prime-field uncertainty step is essential here.

## Exact inner-row test for a two-row Walsh factor

Consider $F=W_2\otimes H$, with $H$ a fourth-root Hadamard matrix of order $h=R/2$. Let $J$ be the inner labels at which fewer than two native rows are present, including any unused label. If an anchor is repeated then its inner label belongs to $J$, since the two rows on the same label have identical imaginary masks. For a candidate tail $(u,v)$, every complete inner label $s\notin J$ gives two zero native tail equations. Their sum and difference show that each of $u,v$ is perpendicular to $H_s$.

Let $Y=H_J$ and $\mathcal O=\mathbb Z[i]$. Put $D=\{z\in\mathcal O^h:\sum_j z_j=0\bmod(1+i)\}$ and $\Gamma=YD/(1+i)\subseteq\mathcal O^{|J|}$. The allowed individual halves, written as columns after conjugation, are precisely $Y^*c$ for which

$$
    c\in\Gamma^*,\qquad \|c\|=1,\qquad (Y^*c)_1\ne0\bmod(1+i),
$$

where the dual uses the Gaussian Hermitian inner product. Indeed $Y^*$ maps the coefficient space onto the required nullspace and scales squared lengths by $h$. Any flat word in the image pairs integrally with $D/(1+i)$, since its entries are Gaussian units, all congruent to one modulo $1+i$. Conversely $\Gamma$ contains $Ye_j$ and $Y(e_j-e_1)/(1+i)$, so dual membership makes the entries of $Y^*c$ Gaussian and congruent modulo $1+i$. If the first is odd, all squared lengths are positive and sum to $h$, forcing every entry to be a unit. Enumerating these dual unit lines, including their four phases, and testing the remaining singly occupied labels gives every possible tail for the fixed head.

If $\Gamma=\mathcal O^{|J|}$, the only allowed halves are the omitted donor rows up to phase. All anchor scores are then multiples of $h$, so no head of width $h<Q<2h$ can repeat. More generally let $e$ be the positive integer exponent of the finite additive group $\mathcal O^{|J|}/\Gamma$. It exists since this lattice contains $h\mathcal O^{|J|}$. Each $ec$ is integral, so all possible anchor scores lie in $(h/e)\mathcal O$. The test can discard a donor immediately unless $h/\gcd(h,Q)$ divides $e$. [Projected Gaussian lattice and rank tests](quaternary_projected_lattice_deletions.md#the-lattice-from-the-retained-rows)

For $t$ distinct repeated anchors there is a simultaneous index requirement. Their inner labels are distinct because each has only one native Walsh row. Write its second Walsh sign as $\sigma_j\in\{\pm1\}$. On the indexed anchors $j$, the two coefficient vectors $c,c'$ of the candidate for $i$ satisfy $h(c_j+\sigma_j c'_j)=-Q\delta_{ij}$, directly from its native orthogonality equations. Thus the image of $(\Gamma^*/\mathcal O^{|J|})^2$ in $(\mathbb C/\mathcal O)^t$ under this coordinatewise sum contains the group generated over $\mathcal O$ by $(Q/h)e_i$ for all $i$. Writing $D_0=h/\gcd(h,Q)$, this group has size $D_0^{2t}$. Since the index of the dual superlattice equals that of the original sublattice, we obtain the explicit early rejection test

$$
                            [\mathcal O^{|J|}:\Gamma]\ge D_0^t .
$$

There is also a cheap size check. Put $s=|J|$. The lattice contains all columns of $Y$, which has rank $s$. Choose any $s$ independent columns. The Gaussian lattice they generate has additive index equal to the squared magnitude of their determinant, at most $s^s$ by Hadamard's inequality. Thus $D_0^t\le s^s$. In particular if the construction crosses half by repeating distinct heads, then $t>N/2-d\ge (R-d)/2\ge s/2$. For $D_0>1$ this requires $s>\sqrt{D_0}$, independently of the choice of inner donor. The index condition is necessary; the dual unit test still checks the actual phase entries.
