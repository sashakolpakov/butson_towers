# A grouped sign square with an exact rational orthogonal completion

For every fixed \(a>0\) and every sufficiently large multiple of four
\(n\), we construct a sign square of side \(n-M\), where
\(M\asymp n/(\log n)^a\), that occurs as the principal block of a
rational square with Gram \(nI\). Its row and column Gram maps have the
exact target scale on every within-group contrast. Three disjoint pairs
of Walsh characters distribute the remaining terms so that a further
\(r\) singular values reach \(\sqrt n\) exactly. With a fixed character
block size, each of the two full wing Grams is also the exact expectation
of outer products of ordinary sign columns, at every such order. At the
prescribed finite width, every sample in the construction also matches
the Gram exactly on the first character pair and its cross terms with
all remaining directions. At a different fixed character width a
single sign corner joins both wings on this first pair. The other
Gram equations in that square remain open.
Earlier rational completions
give thinner borders for other sign cores.
[Finite wing construction](#the-first-pair-equations-at-the-prescribed-finite-width) ·
[Coupled sign wings and corner](grouped_shear_corner.md) ·
[All wing moments](#the-full-wing-gram-as-an-expectation-of-sign-columns) ·
[Exact construction](#an-exact-sign-core-by-separating-the-character-pairs) ·
[Earlier rational borders](dense_width_sign_core_completion.md)

We first compute the spectrum for a sign core using one character pair.
This gives an explicit approximation before the separation of pairs.
For any fixed \(b>a\), set \(d\asymp n/(\log n)^{a+b}\). One choice of
widths puts this sign core within squared Frobenius distance
\(d n^{1/2+o(1)}\) of a core that has a real completion. A second choice
puts every core entry within \(n^{-1/5+o(1)}\) of its prescribed sign,
again with all tag contrasts fixed. For unrestricted real orthogonal
squares there are stronger entrywise estimates over the entire matrix.
[Earlier grouped distance bound](grouped_axis_tradeoff.md#how-many-entries-inside-the-original-square-must-change) ·
[Mark, Corollary 7.1](https://aixiv.online/pdf/2611.00465#page=10)

## Widths at a prescribed order

Choose dyadic \(t\asymp(\log n)^a\) and \(s=4^j\asymp(\log n)^b\),
and put \(\ell=t-1\). Let \(g=n^{\gamma+o(1)}\) be a power of two,
where \(1/2\le\gamma<1\) is fixed and \(g^2/(nts)\to\infty\).
At \(\gamma=1/2\), taking \(g\asymp\sqrt n(\log n)^{a+b+1}\)
suffices. Choose a Hadamard order \(m\) just below
\[
 m_*=\sqrt{\frac{n(ts+1)}{t^2s^2g}},\qquad
 m=m_*+O(n^{o(1)}).
\]
Indeed all multiples of a common power of two \(Q=n^{o(1)}\) up to
\(n\) are Hadamard orders. Take \(m=Q\lfloor m_*/Q\rfloor\).
[Uniform dyadic progression](symmetric_hadamard_orders.md#gaps-and-a-principal-submatrix-at-any-large-order)

Set \(h=sm^2,\ G=gh,\ d=tG-n,\ M=G-d,\ r=G/s\) and
\[
 u=\lfloor n/(th)\rfloor,\qquad w=(n-tuh)/4,\qquad
 k=g-u,\qquad v=k-w .
\]
Here \(n=\ell G+M=tuh+4w\). At \(m=m_*\) the real, unrounded
value of \(u\) is \(tsg/(ts+1)\), while \(d_*=n/(ts)\) and
\(r_*-d_*=n/(t^2s^2)\). The relative error in \(m\) is
\(O(n^{-(1-\gamma)/2+o(1)})\). Thus \(k\sim g/(ts+1)\),
\(d\sim r\sim n/(ts)\), \(M\sim n/t\), and \(r\ge d>0\). In the
last inequality one can also use \(r-d=n-(t-1/s)G\) and \(m\le m_*\).
The residual \(w\) is a nonnegative integer of size \(O(n/g)=o(k)\).
In particular all three weights \(u,v,w\) are nonnegative.

## Two different spatial directions

Take a full dyadic orthogonal design with disjoint coefficient matrices
\(U,V,W\) of weights \(u,v,w\) at order \(g\). Its self Grams are the
weights times the identity and its mixed Grams cancel on both axes.
[Dyadic design theorem and normalization](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products)

On \((\mathbb F_2^j)^2\) set \(\phi(x,y)=(-1)^{x\cdot y}\), and let
\(H_s\) be its translation matrix. A Walsh character with frequency
\((\alpha,\beta)\) is an eigenvector of eigenvalue
\(\sqrt s\,(-1)^{\alpha\cdot\beta}\), by summing over \(y\) first.
Thus \(H_s\) is symmetric Hadamard. The permutation \(T\) swapping
the two coordinates commutes with \(H_s\). Choose sign characters
\(p,q=Tp\) with different frequencies, for example
\((\alpha,\beta)\) and \((\beta,\alpha)\) with \(\alpha\ne\beta\).
They are perpendicular and their \(H_s\) eigenvalues agree.

For any Hadamard matrix \(A\) of order \(m\), index a matrix \(D\)
by pairs and set \(D_{(i,j),(k,l)}=A_{i,l}A_{k,j}\).
It is symmetric, its diagonal entries are \(+1\), and summing first
over \(k\) and then over \(l\) gives \(D^2=m^2 I\). Put
\[
 H=H_s\otimes D,\qquad K=pq^{\mathsf T}\otimes D,\qquad
 P=T\otimes I_{m^2}.
\]
The involution \(P\) commutes with \(H\). Every entry of \(K\) on
the permutation \(P\) is \(+1\), since \(q=Tp\).

Use the core \(S_\ell\) of a normalized symmetric Walsh matrix of
order \(t\), and let \(J=J_\ell\) be the all-ones matrix. The
following matrix of order \(\ell G=n-M\) consists entirely of signs:
\[
 X=U\otimes H\otimes S_\ell+V\otimes K\otimes J
       +W\otimes(K\otimes J-2P\otimes I_\ell).                  \tag{1}
\]
In the last summand the subtraction reverses a positive entry.
On the tag vectors perpendicular to the constants, \(S_\ell^2=tI\)
and \(J=0\). The two terms there have zero mixed Gram by
\(HP^{\mathsf T}=PH^{\mathsf T}\), symmetry of \(S_\ell\), and the
outer design equations. The same holds on the transposed axis.
Both Grams on these \((\ell-1)G\) directions are \(nI\).

## The exact remaining singular values

On normalized tag constants the operator is
\[
 B=-U\otimes H+\ell(V+W)\otimes K-2W\otimes P.
\]
Off the spatial span of \(p,q\) the \(K\) term vanishes and the two
remaining terms preserve this complement. Their squared scale is
\(\lambda_0=uh+4w\). On the normalized \(p,q\) directions fix an
eigenvalue \(\eta=\pm m\) of \(D\). Multiplying the outer rows by
\(U^{\mathsf T}/\sqrt u\) leaves the singular values unchanged.
Write \(A_0=U^{\mathsf T}(V+W)/\sqrt u\) and
\(E=U^{\mathsf T}W/\sqrt u\). They are skew and satisfy
\(A_0 A_0^{\mathsf T}=kI,\ EE^{\mathsf T}=wI,\)
\(A_0E^{\mathsf T}+EA_0^{\mathsf T}=2wI\).
In the order \(p,q\) the remaining matrix is
\[
 \begin{pmatrix}
 -c I&\ell s\eta A_0-2E\\ -2E&-c I
 \end{pmatrix},\qquad c^2=uh.
\]
The operator \(pq^{\mathsf T}\) sends \(q/\sqrt s\) to
\(s\,p/\sqrt s\). In the Gram, the diagonal blocks have scalars
\(\lambda_0+L^2-4\ell s\eta w,\lambda_0\), where
\(L^2=\ell^2 s h k\). The off-diagonal block is
\(-c\ell s\eta A_0\) of squared scale \(uh L^2\).
The squared singular values are therefore the two roots of
\[
 f_\eta(x)=(x-\lambda_0)(x-\lambda_0-L^2+4\ell s\eta w)-uhL^2.
                                                                    \tag{2}
\]
There is one upper and one lower root per outer coordinate and per
eigenvector of \(D\), giving \(r=gm^2\) upper roots altogether.
The lower roots are at most \(\lambda_0=o(n)\) by interlacing.

Since \(n-\lambda_0=\ell uh\), direct expansion gives
\[
 f_\eta(n)=\ell^2uh\,[\,uh-tskh+4s\eta w\,].                    \tag{3}
\]
The width estimates give
\(|u-tsk|h\le n^{(1+\gamma)/2+o(1)}\) and
\(s m w\le n^{3(1-\gamma)/2+o(1)}\). The latter exponent is at
most the former for \(\gamma\ge1/2\). Divide (3) by the distance
from \(n\) to the lower root to obtain
\[
                    |\mu_+-n|\le n^{(1+\gamma)/2+o(1)}
\]
for each upper root. Replacing every upper singular value by
\(\sqrt n\) changes squared Frobenius norm by at most
\(r n^{\gamma+o(1)}\). All singular values are now at most
\(\sqrt n\) and at most \(G-r\le M\) are below it. A real
orthogonal completion at squared scale \(n\) follows by adjoining one
coordinate for each deficient singular value \(\sigma\), with a
two-by-two block having diagonal \(\sigma,-\sigma\) and off-diagonal
\(\sqrt{n-\sigma^2}\). Add isolated \(\sqrt n\) entries for any extra
border positions, and undo the singular-vector changes of basis.
Taking \(\gamma=1/2\) proves the Frobenius bound.

The exact threshold in (3) also limits the unmodified sign recipe.
A root equal to \(n\) requires \(m\mid 4w\), hence \(m\mid n\).
The eigenspace dimensions of \(D\) are \((m^2\pm m)/2\), by its
positive diagonal and its squared scale. Since \(d/r\to1\), at least
\(d\) exact upper roots would require exactness at both eigenvalues.
This forces \(w=0\) and \(u=tsk\), by (3).

## An entrywise correction

Keep every tag contrast fixed. In \(B\) alone replace \(K\) in the
term \(\ell(V+W)\otimes K\) by
\[
 pq^{\mathsf T}\otimes(zD+\alpha m I_{m^2}),\qquad
 \alpha=\frac{2w}{t s m k},\qquad
 z=\sqrt{\frac{u}{t s k}+\alpha^2}.
\]
At an eigenvalue \(\eta=\pm m\) the former \(K\)-term is multiplied by
\(z_\eta=z\pm\alpha\). Repeating (2) with
\(L^2\) replaced by \(L^2z_\eta^2\) and \(4\ell s\eta w\) by
\(4\ell s\eta w z_\eta\) shows that \(n\) is a root exactly when
\[
          t s h k z_\eta^2-4s\eta w z_\eta-uh=0 .
\]
The displayed \(z_\eta\) are its positive roots. Thus this same
change makes all \(r\) upper singular values exactly \(\sqrt n\).
The diagonal block with scalar \(\lambda_0\) bounds every lower root
as before, so the corrected core has a real completion of order \(n\).

In physical coordinates the difference is
\((V+W)\otimes pq^{\mathsf T}\otimes((z-1)D+\alpha m I)\otimes J\).
The supports of \(V,W\) are disjoint. Hence each core entry changes
by at most \(|z-1|+\alpha m\). The grid for \(m\) gives
\(u/(tsk)=1+O(n^{-(1-\gamma)/2+o(1)})\), and
\(\alpha m=O(n^{1-2\gamma+o(1)})\). Choosing \(\gamma=3/5\) yields
the claimed uniform \(n^{-1/5+o(1)}\) bound. Rounding those entries
recovers (1); the completed matrix before rounding is the one with
exact Gram.

## An exact sign core by separating the character pairs

The failure of (3) can be avoided at **every sufficiently large multiple
of four**. The construction below retains all tag contrasts and gives a
literal sign square of side \(n-M\) that admits a rational completion of
Gram \(nI\), where \(M\asymp n/(\log n)^a\). The change is that three
distinct pairs of Walsh characters carry different terms. No entries
of the sign core are changed when it is completed. The general rational
border problem already has thinner borders for cores of other forms.
[Earlier rational borders](dense_width_sign_core_completion.md)

Use the dyadic choices of \(t,s\) above and write \(B_0=ts\). The
following argument also permits fixed \(s=4^j\) whenever the coordinate
swap has at least three disjoint two-element character orbits, for
instance for any fixed \(j\ge2\). Choose
a dyadic \(g\asymp\sqrt n B_0^4\), and put
\[
 E_0=g/B_0^4,\qquad v_0=(g-E_0)/(B_0+1)
      =E_0(B_0-1)(B_0^2+1),\qquad u_0=B_0v_0.
\]
Let \(b_* = n/(B_0^2 v_0)\). Take \(b=m^2\), with \(m\) a Hadamard
order just below \(\sqrt{b_*}\) from the grid used above. Then
\(0\le b_*-b\le \sqrt{b_*}\,n^{o(1)}\), and \(b=n^{1/2+o(1)}\). Set
\[
 h=sb,\quad G=gh,\quad v=\lfloor n/(B_0^2b)\rfloor=v_0+\delta,
 \quad u=B_0v,\quad w=(n-B_0^2bv)/4.
\]
Here \(\delta\ge0\), \(B_0\delta\le n^{1/4+o(1)}=o(E_0)\), and
\(0\le w<B_0^2b/4=O(nB_0/g)=o(E_0)\). In particular \(n=tuh+4w\).
For \(d=tG-n\) and \(r=G/s\),
\[
 r-d=\frac hs\bigl(v_0-(B_0-1)E_0+B_0^2\delta\bigr)+4w.
\]
The first two terms in parentheses have positive difference
\(E_0 B_0^2(B_0-1)\). Thus \(r-d\to\infty\);
\(d\sim r\), \(G\sim n/t\), and \(M=G-d\asymp n/t\). More precisely,
\(M/G=1-1/s+o(1/s)\), including when \(s\) is fixed.

On \(E_0\) outer positions take the sparse dyadic design with three
weights \(B_0\delta,\delta,w\). Its hypothesis holds since the first
weight is even and all three are \(o(E_0)\). It uses blocks
\(T_i\otimes D_i\) with the weights of the outer \(T_i\) doubling
from one dyadic level to the next, and a fixed auxiliary order
\(R=16^{14}\). Enlarge to \(g\) using the additional levels of weights
\(E_0,2E_0,\ldots,g/2\), with the full auxiliary Hadamard matrix on
each. The binary expansions of \(v_0/E_0=(B_0-1)(B_0^2+1)\) and
\(u_0/E_0=B_0(v_0/E_0)\) occupy alternating strings of
\(\log_2 B_0\) ones. They use every additional level once. Assign the
levels of \(u_0\) to the first coefficient and those of \(v_0\) to the
second. The resulting \(U,V,W\) have weights \(u,v,w\) and vanishing
mixed Grams on both axes.
[Three-weight design and its dyadic enlargement](dyadic_two_weight_seed.md#three-weights-one-even)

Fill the remaining outer entries with \(F\). On each low level
\(T_i\otimes R_i\) use the sign from \(T_i\) and let \(R_i\) be the
zero-one mask of the vacant auxiliary positions. The high levels were
filled completely. Thus the supports of \(U,V,W,F\) partition the outer
square and
\[
 \|F\|\le R\sum_{i\text{ low}}\sqrt{\operatorname{wt}(T_i)}
           =O_R(\sqrt{E_0}).
\]
The same estimate applies on the enlarged outer square since the low
levels acquire only identity tensor factors.

Choose three disjoint pairs \((p_i,q_i)\) of Walsh characters swapped
by \(T\), which exist for all large \(s\). Let
\(K_i=p_iq_i^{\mathsf T}\otimes D\). Every \(K_i\) is positive on \(P\).
Use the sign square
\[
 X=U\otimes H\otimes S_\ell+V\otimes K_1\otimes J
   +W\otimes(K_2\otimes J-2P\otimes I_\ell)
   +F\otimes K_3\otimes J .
\]
Both Grams are \(nI\) on the tag contrasts as in (1). On tag constants,
\(-U\otimes H-2W\otimes P\) has squared scale \(\lambda_0=uh+4w=o(n)\)
and preserves each spatial character pair and their common complement.
On the first pair the calculation of (2) uses
\(A_V=U^{\mathsf T}V/\sqrt u\) in place of \(A_0\). Its mixed Gram with
\(U^{\mathsf T}W/\sqrt u\) vanishes. Now \(L_1^2=\ell^2shv\) and the
characteristic polynomial at \(n\) is
\[
 (n-\lambda_0)(n-\lambda_0-L_1^2)-uh L_1^2
       =\ell^2 u h^2(u-B_0v)=0.
\]
Thus all \(r\) upper squared singular values of the first pair equal
\(n\), and its lower ones are at most \(\lambda_0\). On the second and
third pairs, the added terms have respective norms bounded by
\(\ell s\sqrt{bw}\) and \(\ell s\sqrt b\,O_R(\sqrt{E_0})\).
Both are \(o(\sqrt n)\), since \(w=o(E_0)\), \(E_0=o(v)\), and
\(\ell^2s^2bv=O(n)\). Off these three pairs only the baseline remains.

Consequently \(nI-XX^{\mathsf T}\) is rational positive semidefinite
and has rank at most \(G-r\). The border has \(M=G-d\) coordinates,
and \(M-(G-r)=r-d\ge3\). A rational positive semidefinite Gram form of
rank \(k\) embeds in \(k+3\) rational squares. This gives rational right
wings of the required Gram. At \(4\mid n\) the resulting rational rows
of squared scale \(n\) extend to a rational square of the same scale by
four-square blocks and rational orthogonal extension. The border
still requires a sign realization to give an ordinary Hadamard matrix.
[Rational Gram factorization and square completion](sign_core_orthogonal_completion.md#completing-the-square-over-the-rationals)

## An equation for each sign column of the border

Write \(H_s p_1=\epsilon\sqrt s\,p_1\), where \(\epsilon\in\{1,-1\}\).
On the first character pair the left eigenspace of the compressed row
Gram at \(n\) is the graph
\[
         \left\{(x,J_Lx):x\in\mathbb R^g\right\},\qquad
         J_L=\frac{\epsilon\sqrt s}{u}VU^{\mathsf T},\qquad
         J_L^{\mathsf T}J_L=I_g/t,
\]
repeated on each of the \(b\) spatial coordinates. Indeed the second
block row of the Gram eigenvector equation gives
\(y=c\ell s\eta A_Vx/(n-\lambda_0)\) in the rotated outer coordinates.
Substituting \(c=\sqrt u\,\epsilon\sqrt s\,\eta\),
\(n-\lambda_0=\ell uh\) and \(h=s\eta^2\), and undoing the rotation
gives the displayed graph. It is independent of \(\eta\), so the result
holds in the original spatial coordinates.

An exact right wing is constant down each group of tags, since its
row Gram vanishes on every tag contrast. At each spatial position in
one column of a sign wing, let \(z_i\in\{1,-1\}^s\) list these values
for outer label \(i\). Define the integer lists \(P_i=p_1^{\mathsf T}z_i\)
and \(Q_i=q_1^{\mathsf T}z_i\). This column lies perpendicular to the
exact eigenspace, so
\[
            P=-J_L^{\mathsf T}Q,\qquad t\|P\|_2^2=\|Q\|_2^2.
\]
In particular every such fiber has at most \(g s^2/(4t)\) indices at
which \(P_i\ne0\). Here each nonzero \(P_i\) is an even integer of
magnitude at least two and every \(Q_i\) has magnitude at most \(s\).
With fixed \(s\), the proportion of such indices tends to zero in
every individual sign wing column. These are necessary linear and
arithmetic conditions on a sign realization of the rational deficit.

## The full wing Gram as an expectation of sign columns

Fix \(s=256\). In normalized tag-constant coordinates let \(B_X\) be the
compression of the exact sign core constructed above. Its normalized
right-wing target on the \(G\) group labels is
\[
          C_*=(nI_G-B_X B_X^{\mathsf T})/(\ell M).
\]
Each diagonal entry is one: in physical coordinates the row deficit has
diagonal \(M\), and the orthogonal projector onto each constant tag line
has diagonal \(1/\ell\). We construct a law on true sign columns
\(z\in\{1,-1\}^G\) for which \(\mathbb E[zz^{\mathsf T}]=C_*\).
Transposition will give the corresponding law for the other wing.

### A sign column with the assigned first-pair moments

An index of \(z\) consists of a local block (an outer index and one of
the \(b\) spatial coordinates) and one of its \(s\) character positions.
Use \(p=p_1,q=q_1\). Put \(A=\sqrt s-4=12\). At each spatial coordinate,
choose two outer labels uniformly, one in each dyadic half distinguished
by the largest added level. Assign them independent uniform signs and
let \(a\in\{0,1,-1\}^g\) be the resulting column. Thus
\(\mathbb E[aa^{\mathsf T}]=2I_g/g\). Prescribe the unnormalized
integer Walsh sums of the local signs by
\[
        P=\epsilon A\sqrt s\,Va,\qquad Q=A Ua .                 \tag{4}
\]
They satisfy \(P=-J_L^{\mathsf T}Q\) because
\(V^{\mathsf T}U=-U^{\mathsf T}V\). The largest outer dyadic level
belongs to \(U\). Its positions meet opposite halves, and every position
of \(V\) lies within a half. Hence at most one selected \(V\)-entry
appears in any row. If it appears, its own \(U\)-entry is zero and
\(|P_i\pm Q_i|\le A(\sqrt s+1)\le s\). With no such entry the bound
is \(2A\le s\). Both sums are divisible by four.

In block \(i\), use local signs \(z_i\) with
\(p^{\mathsf T}z_i=P_i\) and \(q^{\mathsf T}z_i=Q_i\). To sample them
uniformly, multiply the entries by \(p\). On the two cells \(p=q\) and
\(p=-q\), each of even size \(s/2\), set their sums to
\((P_i+Q_i)/2\) and \((P_i-Q_i)/2\), respectively. The bounds and
congruences just proved ensure feasibility. Make these cell choices
conditionally independent. Use independent outer vectors at distinct
spatial coordinates.

Use this law with probability \(\pi=sG/(2A^2M)\). With the remaining
probability \(\lambda=1-\pi\), take a base law that samples all the
local cells independently with both sums zero. Since \(M/G\to1-1/s\)
and \(s/(1-1/s)<2A^2\), both mixture probabilities stay bounded away
from zero. The covariance of \(Q/\sqrt s\) in the mixture is
\[
        \pi\frac{2A^2u}{sg}I_g=\frac{uh}{M}I_g=: \Lambda I_g.
\]
This is exactly the \(q,q\) block of \(C_*\), since
\((n-\lambda_0)/(\ell M)=uh/M\). Both the target and the sampled
first-pair covariance annihilate the graph of \(J_L\). The last
identity and this graph determine the entire \(p,q\) block, including
its cross terms. This works on all \(b\) coordinates simultaneously.

Let \(\mathcal L\) be the sum of the local spans of \(p,q\). The mixture
has zero mixed covariance between \(\mathcal L\) and \(\mathcal L^\perp\).
Indeed each conditional mean is in the local span, and its centered
cell noise sums to zero. The covariance on \(\mathcal L^\perp\) is a
scalar \(\beta I\). Conditional on a cell sum, all coordinates are
exchangeable and its covariance on the zero-sum space is scalar.
The two cells have equal mean squared sums because
\(\mathbb E[P_i Q_i]=0\), by disjoint supports of \(U,V\).
The mean squares of \(P_i,Q_i\) are constant across blocks by the
self Grams of \(U,V\). Conditional independence gives zero covariances
between centered noise in different cells. The trace per block now gives
\[
             \beta=\frac{s-\Lambda(1+1/t)}{s-2},
             \qquad \beta,\Lambda\longrightarrow \frac{s}{s-1}.
\]
Here \(\Lambda=uh/M\to s/(s-1)\) since \(u/g\to1\). On the orthogonal
complement, the exact construction gives \(\|B_X|_{\mathcal L^\perp}\|
=o(\sqrt n)\). Thus \(C_*|_{\mathcal L^\perp}=\Lambda I+o(1)\) in
operator norm. The full difference \(\Delta\) between \(C_*\) and the
mixture covariance has zero diagonal, annihilates \(\mathcal L\), and
has operator norm \(o(1)\).

### Correcting the complementary moments

Change only the zero-sum component of mass \(\lambda\). In that
component the desired change is \(D_0=\Delta/\lambda\), again of
norm \(o(1)\). Its diagonal blocks refer to the local \(s\)-element
blocks; each annihilates its local \(p,q\) span and has zero diagonal.

We use the following finite-dimensional fact about one local block.
After multiplication by \(p\), the admissible signs have zero sum in
each of two cells. The affine hull of their outer products consists of
the symmetric matrices of diagonal one that annihilate the two cell
indicators. To see this inside one cell, choose four distinct indices
\(i,j,k,l\). A balanced sign vector can have opposite signs at each of
\(i,j\) and \(k,l\). Apply the two swaps separately and together. The
alternating sum of the four outer products is a nonzero multiple of
\((e_i-e_j)(e_k-e_l)^{\mathsf T}\) plus its transpose. These matrices
span all symmetric zero-diagonal matrices of zero row sums: a symmetric
array orthogonal to them has \(a_{ik}-a_{jk}\) independent of \(k\)
away from \(i,j\), so its off-diagonal entries have the form
\(c_i+c_j\). To isolate a change in one cell average over an overall
sign flip in the other cell. For the cross-cell block, subtract outer
products with one cell sign reversed. The balanced sign vectors span
each zero-sum space by single swaps; their products span every
cross-cell block with zero row and column sums. This proves the fact.

The uniform balanced law gives positive mass to every local word, so
its covariance is in the relative interior of this affine hull's
covariance polytope. There is consequently a fixed positive radius in
which every perturbation along the displayed tangent is attainable.
The radius depends only on \(s\). Realize each new local covariance
\(C_i\) by adding the block \((D_0)_{ii}\) to the uniform balanced
covariance. Symmetrize the law by a common sign to make its mean zero.
The initial local covariance has eigenvalue \(s/(s-2)\) throughout the
complement. Since \(\|(D_0)_{ii}\|=o(1)\) uniformly, the inverses of
\(C_i\) on that complement have uniformly bounded norm. Extend them by
zero on the local span and denote the resulting maps by \(C_i^+\).

Draw independent local sign vectors \(x_i\) from these new local laws.
Conditional on them form a symmetric matrix \(T\) on block labels by
\[
 T_{ii}=0,\qquad T_{ij}=x_i^{\mathsf T}C_i^+(D_0)_{ij}C_j^+x_j
                 \quad(i\ne j).
\]
Write \(D_{\rm off}\) for \(D_0\) with its diagonal blocks set to zero.
Its norm is at most \(2\|D_0\|\). The block-diagonal map with columns
\(C_i^+x_i\) has uniformly bounded norm since \(s\) is fixed and
\(\|x_i\|=\sqrt s\). Hence \(\|T\|=o(1)\) uniformly over the draws.
There exist signs \(y_i\) with conditional Gram \(I+T\): take the
coordinate signs of a centered Gaussian with covariance
\(I+\sin^{\circ}(\pi T/2)\). This covariance is positive definite,
since entrywise powers are compressions of tensor powers and
\(\|\sin^{\circ}(\pi T/2)\|\le\sinh(\pi\|T\|/2)<1\) for large \(n\).
The Gaussian arcsine identity supplies the stated conditional Gram.
[Sign covariance near the identity](sign_gram_star_correction.md#an-initial-integer-approximation)

Return the local signs \(y_i x_i\). The within-block covariances are
unchanged from \(C_i\). At different blocks independence of the original
\(x_i,x_j\) gives the cross covariance
\[
 C_i C_i^+(D_0)_{ij} C_j^+ C_j=(D_0)_{ij}.
\]
The equality uses the support of \(D_0\) on \(\mathcal L^\perp\).
The updated mixture now has covariance exactly \(C_*\). Transposing
the construction exchanges \(U,V,W,F\) with their transposes and
\(p_i,q_i\) within each character pair. The dyadic support and Gram
identities hold on both axes, proving the same assertion for the
left-wing target. Since each law has its prescribed covariance, the
linear span of its support is exactly the range of that covariance.
The two wing laws establish their full sets of pair moments separately.
A signed border requires each law's Gram as an equal-weight sum at
the prescribed width \(M\), as well as an adjoining sign corner.

## The first-pair equations at the prescribed finite width

The first pair and its cross terms with every other direction can be
realized exactly by a literal wing of width \(M\). Keep \(s=256\) and
use amplitude \(A_0=8\) in (4). For all large \(n\), the top three
outer dyadic levels belong to \(U\). Their three binary coordinates
partition the outer labels into eight equal parts. Every nonzero entry
of \(V\) joins labels in the same part. Partition the \(g\) labels into
\(g/8\) batches of eight by taking one label from each part.

Construct an integer anchor matrix with \(gb\) rows indexed by the
outer and spatial labels and \(M\) columns. Allocate \(4h\) columns
to each batch. On its \(8b\) rows use \(s/2\) copies of the Hadamard
matrix \(H_8\otimes D\), and set all other batch rows to zero in these
columns. This uses \(G/2\) columns since \(h=sb\). Fill the remaining
\(M-G/2>0\) columns with zeros. The anchor matrix \(S\) satisfies
\(SS^{\mathsf T}=4hI_{gb}\). At any spatial coordinate, each used
column has eight anchors, one in each of the parts. Formula (4) with
\(A_0=8\) gives
\[
 |P_i\pm Q_i|\le 8(16+7)<s
\]
when a selected entry belongs to \(V\), because that anchor has zero
\(U\)-entry and all other selected \(V\)-entries vanish. Otherwise the
bound is \(64\). Each prescribed pair of Walsh sums is therefore
realized by a string of \(s\) signs as before. The \(q,q\) Gram block
of this finite wing is exactly \(uh I_{gb}\): it is
\(A_0^2(4h)u I_{gb}/s\). The graph equation gives the full desired
first-pair Gram, including pairs of different spatial coordinates.

For each originally identical anchor column, there are \(s/2\)
repetitions. In each local block choose a single feasible filling, then
cycle it through all \(s/2\) shifts within both cells (using the
coordinates after multiplication by \(p\)). The average of these
fillings is its projection on the local \(p,q\) span. Consequently the
cross Gram between \(\mathcal L\) and \(\mathcal L^\perp\) vanishes
exactly in this finite wing. The padded columns can use arbitrary
balanced local fillings throughout.

This finite construction also allows the remaining Gram to have its
exact expected value. Initially choose the first feasible cell filling
uniformly and independently in each block in each set of repeated
columns, and take independent uniform balanced fillings in the padded
columns. Every cyclic shift preserves the conditional uniform marginal.
After averaging over the finite column index the mean squared cell sums
are again the same in both cells and constant between blocks, because
\(SS^{\mathsf T}=4hI\) and the supports of \(U,V\) are disjoint. The
same conditional calculation as above gives \(\beta I\) on
\(\mathcal L^\perp\) in expectation. The padded columns form a fraction
\(1-G/(2M)\) bounded away from zero. Use them in place of the previous
zero-sum mixture component in the complementary-moment correction.
The resulting law at the **prescribed width** satisfies
\[
 \mathbb E[ZZ^{\mathsf T}]=M C_*,\qquad
 ZZ^{\mathsf T}x=M C_*x\quad\text{for every }x\in\mathcal L
 \quad\text{in every outcome}.
\]
The transposed construction gives the corresponding finite wing on the
other axis. A joint construction at a different fixed width realizes
the first-pair Gram on both axes in a single sign square, including
the corner. Realizing the complementary Grams in the same square
remains necessary for a full Hadamard matrix.
[Joint sign corner](grouped_shear_corner.md)
