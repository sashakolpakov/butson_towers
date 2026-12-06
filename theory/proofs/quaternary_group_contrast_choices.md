# Varying an extra row inside its physical groups

The scalar-group construction at real width $n=\ell G+M$ uses $G$ groups, each with $\ell$ physical indices, and a tail of length $M$. Pairing axes gives quaternary width $N=n/2$. In a proposed quaternary row, subtract from every bulk entry the mean of the $\ell$ entries in its group. Call the rank of the resulting $G/2$ by $\ell$ matrix its **contrast rank**. Its maximum possible value is $\ell-1$. A bulk of the form $y_jv_\lambda$ with $y_j,v_\lambda$ all fourth roots cannot vary with $\lambda$ if the row is perpendicular to even one complete native packet in the odd-weight construction. [Contrast equations and the product obstruction](quaternary_group_contrasts.md)

At every sufficiently large $n\equiv4\pmod8$, there is a fixed native frame of at least $n/4-O_A(n/(\log n)^A)$ quaternary rows at width $n/2$ and two independently selectable further rows. Here $A>0$ is any fixed exponent. In each of these two positions there is a family of $2^{R\ell}$ choices with the same tail, where $R\ge n/(\log n)^{C_A}$ for a constant $C_A$. All choices are perpendicular to the native frame. A uniformly random choice has contrast rank $\ell-1$ with probability at least $1-2^{\ell-1-R}$. Every rank from zero through $\ell-1$ is attained. In any translated interval of length $H$, one can take the fixed height at least $(n/2)(1-(\log H)^{-A})$ for all but $O_{A,E}(H/(\log H)^E)$ of the admissible $n$, for every fixed $E>0$ as $H$ tends to infinity. The choices are labeled rows, distinct even up to an overall phase.

The two positions are those of a single quaternion extension. The resulting arrays have exactly two more quaternary rows than the native frame for that transfer. The change here concerns the variation *within* those two rows.

## Switching two constant words

Work first in the real sign expansion, with the scalar-group bulk matrix $X$. Let $B$ be its action on group-constant vectors. Set $A_1=U\otimes H$ and $D=W\otimes I_h$, where $H$ is the symmetric Paley sign matrix of order $h$. On centered physical vectors the bulk acts as $A_1\otimes S-2D\otimes I_\ell$ with $S$ the symmetric sign core. Suppose the group-constant words $y$ and $y+\eta$, with the same donor tail $z$, each extend the same fixed native frame. Then $B\eta=0$ at the retained group labels. If also $A_1\eta=D\eta=0$ there, we may choose either word separately at every physical index.

Indeed, for a selector $b\in\{0,1\}^\ell$ write $b=\bar b\mathbf 1+b^\circ$, where $\bar b$ denotes its arithmetic mean. The constant component of $X(\eta\otimes b)$ at a retained group is $\bar b B\eta=0$. Its remaining component is $(A_1\eta)Sb^\circ-2(D\eta)b^\circ=0$. Thus the row with bulk $y\otimes\mathbf1+\eta\otimes b$ and tail $z$ is eligible. Its entries are signs since each physical index uses one of the original words. Several such switches can be made independently when their group supports are disjoint.

## Which group labels must be free

Use the [four-peak construction and the reserved whole quartets](quaternion_scalar_group_extra_row.md#two-independently-selectable-families-of-complex-rows). It begins with a dyadic coarse design $(U_0,V_0,W_0)$ of order $g_0=g/f$. Write $S_0=U_0+V_0+W_0$, and let $v_f$ be its fine Walsh sign word. At a coarse label common to the four peak rows only $U_0$ is present in those rows. A whole common quaternion quartet provides all four directions of one color. In the sign choice giving a positive first peak, its sum in the four oriented $U_0$ rows is the same vector for every such quartet, up to the global peak sign convention. The proof reserves a set of $L_0\gg g/f$ quartets of one color and uses $e\asymp d/(fh)$ of them with the opposite sign, where $d=G-M$. Both $e$ and $L_0-e$ tend to infinity. The physical flip, the finitely many adjustable words and the donor tail stay fixed.

Pair $R$ of the negative quartets with $R$ positive ones, taking distinct quartets throughout. Exchanging the signs in one pair changes the coarse word by a vector $\xi$ supported on eight coarse labels. The corresponding difference in the group word, including the fixed physical flip in both words, is

$$
                     \eta=(\xi\otimes v_f)\otimes\mathbf1_h .
$$

The [fine-design identities](quaternary_scalar_group_extra_row.md#localizing-the-group-scores) give

$$
\begin{aligned}
 D\eta&=(W_0\xi\otimes v_f)\otimes\mathbf1_h,\\
 A_1\eta&=\bigl[f(S_0-V_0)\xi\otimes e_0-W_0\xi\otimes v_f\bigr]
                       \otimes H\mathbf1_h .
\end{aligned}
$$

Here $W_0$ has precisely $c$ nonzero real entries in each column. For all $R$ switches together the supports are contained in the set with fine label zero, of size $G/f$, together with at most $8Rcfh$ further group labels. Close the actual union of supports under the two signed quaternion actions at cost at most four. The distinguished output quartet is outside that union: every $W_0\xi$ and $V_0\xi$ vanishes there by common support, and $U_0\xi$ vanishes because the two signed whole-quartet contributions cancel. This keeps the distinguished quartet available even though it lies over fine label zero.

If $G/f+Rcfh=o(d)$, avoiding these extra labels still leaves $G/8-o(d)$ ordinary group quartets of each color. This suffices for a full Paley donor, or for any [marked rectangular donor](independent_quaternion_extensions_across_scales.md#a-column-that-can-be-reused) whose color counts are at most $M/8+1$. Every individual whole-quartet exchange keeps the constant-row scores unchanged at the same retained ordinary labels and at the distinguished quartet. In particular $B\eta=0$ at those labels. Fix one assignment for this donor and its entire family of prior variants. The switching lemma now applies to all $R$ differences. All $2^{R\ell}$ choices have the same tail and extend this same native frame.

## Rank and simultaneous choices

The quaternion actions are on the coarse coordinate alone and preserve $\lambda$. Reversing the signs of an entire input quartet at a particular $\lambda$ reverses all four real signs of the corresponding quaternion coordinate. The tail, flip and reserve outside this quartet keep their values. Thus every resulting quaternion row differs from the baseline by coordinatewise real signs. It and its quaternion translates are perpendicular to the native frame, since those native rows are closed under the same actions. Any two variants have a real quaternion inner product. The cross Gram of their two complex expansions is scalar, as is the cross Gram in the four-row real expansion. This permits an independent variant at each of the two complex positions or each of the four real positions.

Fix one complex position. Its unmodified bulk entry at a compressed group $j$ is a fourth root $u_j$ independent of $\lambda$. For switch $r$ its difference vector $\gamma_r$ has value $-2u_j$ at the changed groups and zero elsewhere. Every $\gamma_r$ has nonempty support, and the supports are disjoint after compression since all the sets are whole quaternion orbits. The entire bulk of a variant is therefore

$$
        u\mathbf 1^{\mathsf T}+\sum_{r=1}^R\gamma_r b_r^{\mathsf T}.
$$

The affine span of these choices has complex dimension $R\ell$, as toggling just one bit gives $\gamma_r e_\lambda^{\mathsf T}$. Their centered bulks span a space of dimension $R(\ell-1)$. The contrast rank of an individual row equals the rank of the $R$ selector words after centering. To realize rank $a\le\min(R,\ell-1)$, give $a$ distinct switches different singleton selectors and give the others the zero selector.

For independent fair bits, subtract the last coordinate of each selector from its first $\ell-1$ coordinates. Modulo two, each resulting vector is uniform in $\mathbb F_2^{\ell-1}$, also conditional on its last bit. Full binary column rank has probability $\prod_{j=0}^{\ell-2}(1-2^{j-R})\ge1-2^{\ell-1-R}$. It implies full complex contrast rank. Eligibility holds for every selector, including choices of lower rank.

Two variants at a given complex position differ only within the selected quartets, in at most $8Rfh\ell$ real positions. In the parameter range below this is $o(n)$. At each complex entry their ratio is a real sign, so their inner product has positive real part for large $n$. The many contrast directions in the affine span are differences of eligible rows.

## Parameters for the number of switches

In the [marked transfer](independent_quaternion_extensions_across_scales.md#transfer-at-a-prescribed-order-and-residue), put $L=\log n$, take $\alpha>A+5$, and set $J_0=2\alpha+2$. Choose $\ell\equiv3\bmod8$ prime with $t=\ell+1\asymp L^\alpha$ and $f\asymp L^{J_0+2}$ dyadic. With the original $g\ge\sqrt n L^{4J_0+10}$ one can already take $R=2\ell$, since

$$
    \ell cfh/d\ll f^2 n L^{J_0}/g^2=o(1),\qquad d/(fh)\gg\sqrt n .
$$

For the larger bound fix $7/12<\theta<1$ and take $K$ so large that $K(1-\theta)>J_0+3$ and $K>J_0+3$. Take $g$ dyadic of order $n/L^{K+\alpha}$. At pointwise stages this imposes no congruence on the output width. With a dyadic residue modulus $Q$, stop at $n/Q\le(\log Q)^b$ for a fixed $b>K+\alpha+3$, increasing the terminal counting exponent as in the marked transfer. Before stopping, $n/Q\gg_b L^b$, so $g\ge Q$ and $Q\mid g$. The prime-in-an-interval step at $h_*=n/[t(g-\lfloor g/L^{J_0}\rfloor)]\asymp L^K$ gives $h=p+1\le h_*$ with error $O(h_*^\theta)$. Hence $g-n/(th)\sim g/L^{J_0}$ just as before. The resulting parameters satisfy

$$
 \begin{gathered}
     h\asymp L^K,\qquad c\asymp fth,\qquad
     G\sim M\sim n/t,\qquad d\asymp n/L^{J_0},\\
     g=o(d),\qquad G/f=o(d),\qquad
     cfh\ll L^{2J_0+4+\alpha+2K}.
 \end{gathered}
$$

The four-score proof also requires $(b_0+c)h=o(d)$, where $b_0$ is the design weight of $V$, and small noncommon score fluctuations. The congruence choice of the remaining weights gives $b_0\sim g/L^{J_0}$ as before. Then $b_0h/d=O(1/t)$. Both $tfh\sqrt{g/f}$ and $tf^2$ are $o(d)$ because $g=n/L^{O(1)}$. All dyadic design weights are positive for large $n$. The prime at $h$ and the weights still give $M\equiv n\bmod8$, and $M\equiv n\bmod Q$ in a residue-preserving chain.

Set $R=\lfloor n/L^{3J_0+\alpha+2K+6}\rfloor$. We have $Rcfh=o(d)$, $R=o(e)$, and $R=o(L_0-e)$, since $e\asymp n/L^{2J_0+K+2}$ and $L_0/e\asymp G/d\longrightarrow\infty$. Also $Rfh\ell/n=o(1)$. Increasing $C_A$ absorbs the floor in the theorem. The retained fraction $\ell M/n=1-O(L^{-\alpha})$, the protected donor column and the fixed anchor have exactly the properties needed for the [pointwise and translated fixed-height proof](independent_quaternion_extensions_across_scales.md#initial-frames-and-the-count-of-orders). The new switch choices have the same protected donor column. In that proof the terminal full Paley step on a density-one set keeps its original prime-pair parameters. The modified polylogarithmic $h$ is needed only in the upper transfers. The pointwise chain has such a transfer at every large input, and the translated estimate discards inputs below $H^{3/4}$, ensuring at least one upper transfer on each surviving width. The rank assertion concerns the physical groups at the stage introducing the row. A later transfer preserves the row in its tail.

## Exact controls

At quaternary width 26 the full two-row donor supplies six native rows. Two switches at three physical indices give 64 distinct additional rows with the same tail. One has contrast rank two, the maximum at this width. Distinct alternatives for that same position have positive real inner product. At real width 404 two switches of whole quaternion groups pass all three kernel tests on eight retained real group labels. Each of the 64 selector patterns extends the same six native quaternion rows at quaternion width 101, and every real Gram equals $404I_{28}$. [Exact replays](../tests/test_quaternary_group_contrasts.py)
