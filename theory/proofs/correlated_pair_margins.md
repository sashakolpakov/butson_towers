# Exact margins for the correlated two-panel pair law

At every sufficiently large multiple of four \(n\), the two-panel diffusion can finish at a **normalized sign square with exact design margins**. It keeps its \(a\) native rows and its \(q\) installed columns pointwise, and the endpoint has exactly the prescribed crossed center as its mean. For every fixed \(0<\xi<13/180\), the parameters can be chosen so that each axis has failed-pair probability \(O(n^{-\xi})\). Here a pair is sampled uniformly from distinct physical lines, independently of the square. Its prescribed row frame has size \(a=n/2-\Theta(n^{1-\gamma})\), and its starting spectral rank is \(a+q>n/2+c n^{1-\gamma}\). The statement uses the native frame at the fixed column slice.

We use the split, source words and center of the [two-axis construction](correlated_pairs_after_half.md). Write \(d=b-a\asymp n^{1-\gamma}\), \(m\asymp n^\gamma\) dyadic, \(q=b/m\ge4d\) with \(q=O(d)\), and \(L,K\asymp n^\alpha\), where \(\alpha,\gamma>0\) and \(\alpha+\gamma<13/60\). The factorization is \(H_b=W_m\otimes H_L\otimes H_K\otimes H_z\), \(q=LKz\). With \(J\) the physical tag-zero slice, the native rows are \([A_i,-B_i]\), and the fixed columns have middle and bottom panels \(T,(D_1)_J\) as in that construction. \(D_1\) is the array of omitted donor rows. The canonical center \(X\) is already orthogonal to each installed row and column on its respective axis. Its maximum magnitude on the free rectangle is \(O(\sqrt{(\log n)/m})\).

We specify a permissible arrangement of the omissions. Write \(d=uL+vK\) with \(0\le v<L/4\), using \(\gcd(L,K)=4\) and \(d\gg LK\). Omit \(v\) whole \(K\)-fibres over distinct \(L\)-indices on one \(z\)-slice, and the \(u\) whole \(L\)-fibres over distinct \((K,z)\)-indices on the other slices. Indeed \(v\le L\) and \(u\le q/(4L)\le K(z-1)\). Choose one tag for each fibre. Each of the \(q\) tag classes \(g\) therefore has \(s_g=0\) or \(1\) omissions. For two distinct larger columns whose physical \(L\)-indices and whose physical \(K\)-indices both differ, the dot product on the omitted positions is zero by orthogonality on each fibre.

Orient \(A\) at a column \(c\), and \(B\) at a nonzero-tag marker as in the base construction. In each class its raw rows have trace \(w_g\) on \(J\), and the oriented retained traces are \(\rho_i w_g\). In full classes the \(\rho_i\) are balanced, and one omission changes their sum by at most one. The \(T\)-panel uses \(m-3\) repetitions of each \(w_g\) and \(u_0=3q-d\) residual rows carrying \(q\) orthogonal columns, randomly signed by column on the residual part. These choices suffice for the stated bound on \(X\): repeated and bottom traces are \(\pm w_g\), whose free entries have magnitude \(q|c_g(l)|/(a+s_gq)\). Their larger-panel and head-marker sums have \(|c_g(l)|\le1\); an ordinary head column has \(\max_g|c_g(l)|=O(\sqrt{m\log n})\) under the uniform \(A\)-matching. On the residual panel the independent column signs have coefficient squared norm \(O(1/m)\), by the permutation sum-of-squares estimate in the base proof. All these events can be imposed together with the two matching estimates below.

## Arranging the initial sign square

Select any native row \(r_*\) and any fixed column \(j_*\in J\) as the axes for normalization. Apart from \(J\) initially use the whole unmodified matrix
\[
                \begin{pmatrix} A&-B\\ A&B\\ U&V\end{pmatrix},
\]
allowing simultaneous row permutations and row signs within its middle and bottom parts. Here the bottom \(d\times n\) columns come from disjoint head and suffix lists of mutually orthogonal sign words of length \(d\), each list of size \(\asymp d\), using the all-order partial-frame result. Use a word \(v_*\) uniquely at \(j_*\). In the head panel allot all multiplicities in pairs, and in the suffix panel use one other singleton beside \(j_*\), with the rest in pairs. The allocation can give every repeated word multiplicity \(O(n/d)\) by distributing the pairs evenly. Orient each pair of physical columns so its two contributions to the dot product with \(r_*\) cancel on every bottom row. Thus before overwriting \(J\), every bottom row's dot with \(r_*\) has magnitude at most two, also under its subsequent whole-row sign. [Partial frames](partial_row_join.md)

At the \(m-3\) repeated middle positions of each class assign a uniform ordered sample of \(m-3\) distinct retained labels \(i\) from the \(m-s_g\) available, independently across classes. Use the middle words \(\rho_i[A_i,B_i]\) there, already correct everywhere on \(J\). Assign the \(u_0\) leftover labels to the residual middle positions by a uniform permutation. At position \(r\) with label \(i\) take its whole-row sign to be \(T_{r,j_*} B_i(j_*)\), so its \(j_*\) sign is already correct. Independently permute the \(d\) bottom row labels uniformly. Give a bottom row with original label \(i\) at position \(r\) the whole-row sign \((D_1)_{r,j_*}V_{i,j_*}\), with the same effect. At the residual middle and bottom positions now overwrite all of \(J\) by the fixed words. Write \(Y^0\) for this signed square.

Before the overwrite, the row permutations and orientations preserve the full off-diagonal column Grams. Across the two wings the dot products all vanish. Within the head they are off-diagonal entries of \(U^{\mathsf T}U\); within the suffix they are entries of \(V^{\mathsf T}V-2D_1^{\mathsf T}D_1\). Thus the column failure rate is \(O(1/L+1/K+1/d)\). Row pairs not touching a bottom row or a matched native-middle pair are orthogonal before the overwrite. The overwrite touches \(q\) columns and \(u_0+d=3q\) rows, so these two rates increase by \(O(q/n)\). Word signs chosen using \(j_*\) have no effect on which dot products vanish.

All fixed columns are now mutually orthogonal. For \(l\notin J\) its full score against \(j_*\) is still the original one, since \(j_*\) itself was already correct at every position. This score vanishes on every head column and on every suffix column except possibly those sharing a physical \(L\)- or \(K\)-index with \(j_*\). On those its magnitude is at most \(2d\), since the unique \(v_*\) is orthogonal to all the other bottom columns. Every native apart from \(r_*\) is orthogonal to \(r_*\). A middle row could score nonzero before the overwrite only when it carries the matched label \(r_*\), in which case its score has magnitude \(d\). It remains harmless to include **all** repeated slots in the class of \(r_*\) among the repair rows. The residual and bottom positions already go there. All row scores distinct from the anchor have magnitude at most \(d+2+2q\); all nonzero ones lie among these specified positions.

## Conditional means away from the repair rectangle

Put \(E_0=\{\text{residual middle and all bottom positions, and repeated slots in the class of }r_*\}\). Let \(R_0\) consist of \(c\) and the free suffix columns sharing an \(L\)- or \(K\)-index with \(j_*\). These sets of physical indices are fixed before assigning any middle or bottom labels. Write \(s_0=q+d+|R_0|+m\), so
\[
 s_0=O\big(n^{1-\min(\alpha,\gamma)}\big),\qquad
 |E_0|\le3q+m,\qquad |R_0|\le b/L+b/K+1.
\]

We check the free cell means of \(Y^0\) outside \(E_0\times R_0\). A repeated middle row's absolute mean on the free suffix is at most \(1/(m-1)\), by Walsh cancellation in its full tag class before the possible single omission. At the head marker the same estimate follows from balance of the \(\rho\)'s. At any other head the mean is a signed sum of the native column on one class divided by \(m-s_g\), hence \(O(\sqrt{(\log n)/m})\) from the choice of the matching. A permuted bottom row's mean is zero on the entire free part, by the orthogonality of \(v_*\) to every other bottom word after removing its orientation sign.

For a residual middle position and a free suffix column \(l\notin R_0\), its mean, up to its fixed \(j_*\) sign, is \(1/u_0\) times the expected sum of \(B_i(j_*)B_i(l)\) over the leftover labels. In a full class that sum has mean zero, because \(j_*\) has tag zero and \(l\) has nonzero tag. In each singly omitted class the leftover fraction on retained labels is \(2/(m-1)\), common to all such classes. Summing the expected contributions gives \(-2(D_1^{\mathsf T}D_1)_{j_*l}/(m-1)=0\). On a head \(l\ne c\) the corresponding numerator is
\[
      \sum_{i\ \mathrm{retained}}\frac{3-s_{g(i)}}{m-s_{g(i)}}\,
                      B_i(j_*) A_i(l).
\]
Its weights are fixed before the matching and have magnitude at most \(4/m\). Conditioning independent signs on balance costs only \(O(\sqrt a)\) in tail probability. Hoeffding and a union bound over the physical heads make this numerator \(O(\sqrt{n\log n}/m)\) for all such \(l\), simultaneously with the same estimate \(O(\sqrt{n\log n})\) for the unweighted sum \(\sum_i B_i(j_*)A_i(l)\). The latter bound will also control the contribution from the fixed native rows. After division by \(u_0\asymp q\asymp n/m\), the residual mean is \(O(\sqrt{(\log n)/n})\). We included \(c\) in \(R_0\), so no estimate on its residual mean is needed. In particular the discrepancy from \(X\) outside \(E_0\times R_0\) is \(O(\sqrt{(\log n)/m})\); all prescribed words already agree exactly.

## Repairing all the margins inside a small rectangle

Dephase using \(r_*,j_*\) so both are all ones. These gauges are fixed because the full words are fixed. Each other row or column must have sum zero. Choose \(H=\lceil\sqrt{n s_0}\rceil\). Enlarge \(E_0\) uniformly to \(H\) indices using only additional middle positions, and independently enlarge \(R_0\) uniformly to \(H\) using further columns outside \(J\). This is possible since \(s_0=o(n)\) and \(a\sim n/2\). No anchored or installed word meets \(E\times R\). Outside \(E\) all required row sums are already correct, and outside \(R\) all required column sums are already correct.

Condition on the current \(Y^0\). For \(i\in E\) the prescribed sum \(u_i\) on \(R\) is the negative of its sum outside \(R\); for \(l\in R\) define \(v_l\) on \(E\) the same way. With conditional probability \(1-O(n^{-12})\) the following holds simultaneously:
\[
        \max_{i\in E}|u_i|+\max_{l\in R}|v_l|
                 =O(s_0+\sqrt{H\log n}).
\]
Indeed, for an eligible row the full sum has magnitude \(O(q+d)\); removing the \(q\) fixed columns and the mandatory \(R_0\) changes it by \(O(s_0)\). The mean of the part drawn without replacement on the other columns is therefore \(O(s_0)\), and its centered sum is \(O(\sqrt{H\log n})\) except with the stated uniform tail. For an eligible column the full sum has magnitude at most \(2d\). We also need to remove the native rows when sampling middle indices. On free suffix columns their contribution against \(j_*\) is bounded by \(d\), by donor column orthogonality and the \(d\) omitted rows. On ordinary heads the unweighted matching estimate above bounds it by \(O(\sqrt{n\log n})\). At \(c\), the product is the sum of the oriented \(B_i(j_*)\), bounded by \(d\) since the full marker column is perpendicular to \(j_*\). All these bounds are \(O(s_0)\). Removing the mandatory \(E_0\) also costs only \(O(s_0)\), and all other nonsampled positions on that axis are native rows. A second sampling tail bound and a union bound give the assertion. Sample \(E,R\) conditional on this event separately for each \(Y^0\); its probability lower bound is uniform, so this leaves the law of \(Y^0\) unchanged.

The totals agree, \(w=\sum_{i\in E}u_i=\sum_{l\in R}v_l\), since the required full row and column totals both sum to \(n\) and all lines outside those sets already meet them. Give an entry of the repair rectangle fractional mean \(u_i/H+v_l/H-w/H^2\). Its absolute value is \(O(s_0/H+\sqrt{(\log n)/H})=o(1)\), and its margins are the specified ones. The bit degree for a row or column of this rectangle is integral because the required full sum is zero at even order and the signs outside are fixed. Floating on alternating bipartite cycles hence gives a sign rectangle with exactly these margins and the indicated conditional mean. [Unbiased rounding in a fixed-margin rectangle](weighted_line_rounding.md#reserving-compatible-block-totals)

Only \(H\) rows and \(H\) columns could acquire new failed pairs, at cost \(O(H/n)\) on each axis. Write \(Z\) for the resulting full mean. On the mandatory rectangle its entries have the uniformly small bound just proved; on any other free cell the probability of replacement is \(O(H/n)\) since at least one index must be drawn from a population of size \(\asymp n\). Conditioning the draws on the successful tail bound increases this probability by at most a factor \(1+O(n^{-12})\). The previous mean estimates and the bound on \(X\) imply
\[
 \|Z-X\|_{\max}
     =O\left(\sqrt{(\log n)/m}+s_0/H+\sqrt{(\log n)/H}+H/n\right).
\]
The right side, denoted by \(e_n\) with a sufficiently large constant, tends to zero.

Finally \(Z\) and \(X\) agree on the installed lines and have the same exact row and column sums. With probability \(1-4e_n\) use the preceding law. Otherwise use the fractional square \((X-(1-4e_n)Z)/(4e_n)\). This agrees with the installed words and margins, and differs from \(X\) at free cells by at most \(1/4\). It lies in the cube for all large \(n\). The free rectangle has feasible integer bit margins, so the same unbiased cycle rounding gives a law with that fractional mean, preserving all the installed data. Mixing restores mean \(X\) exactly. Conditioning the terminal law along scalar Brownian motion gives a continuous martingale with these same constraints. Deleting the all-ones row and column in any dephased signed endpoint gives a binary core with both margins \(n/2-1\) when \(+1\) is represented by one.

The resulting probability on either axis is
\[
 O\left(n^{-\min(\alpha,\gamma)/2}
                   +n^{-\gamma/2}\sqrt{\log n}\right).
\]
The choice \(\alpha=\gamma/2\) for the original pair law gives \(O(n^{-\gamma/4})\) with these exact margins. To improve the exponent here take \(\alpha=\gamma<13/120\) arbitrarily close to \(13/120\). This first repair proves \(O(n^{-\xi})\) for every \(\xi<13/240\). The estimate preserves a near-half prescribed frame and its crossed center; the unrestricted pair-failure target is \(1/(n-1)\).

## Retaining the exponent of the original pair law

A more careful choice of the omitted tags allows a smaller repair rectangle. Keep the same disjoint \((L,K,z)\) footprints. Choose the Walsh tag of each omitted fibre independently and uniformly. Fix \(j_*\in J\). For every free suffix column \(l\), the product with \(j_*\) summed on one omitted fibre is a constant, of magnitude at most the fibre size, times a **nontrivial** Walsh character of that tag. Hence these independent contributions are centered and the sum of their squared ranges is at most \(4\max(L,K)d\). Hoeffding and a union bound give a placement with
\[
          \max_{l\text{ in suffix},\,l\notin J}
          |(D_1^{\mathsf T}D_1)_{j_*l}|
                        =O(\sqrt{\max(L,K)d\log n}).
\]
Take \(r_*\) in a class with no omission, which exists since \(d<q\). In the original signing of the residual \(T\)-panel impose \(|T_r w_g^{\mathsf T}|\le4\sqrt{q\log n}\) for all its rows and all \(g\). The independent column signs and a further Hoeffding bound ensure this with probability tending to one, simultaneously with the cube bound.

Write \(\eta=\sqrt{(\log n)/m}\). In fact \(\mathbb E Y^0\) is \(O(\eta)\) in **every** free entry. Only residual middle means on the mandatory columns need checking. The common leftover fraction \(2/(m-1)\) gives the exact residual mean on any free suffix column, up to the sign at \(j_*\), as
\[
              -\frac{2(D_1^{\mathsf T}D_1)_{j_*l}}{(m-1)u_0}.
\]
Its magnitude is \(O(1/m)\) even using the bound \(d\) for the numerator dot. At \(c\), the weighted numerator from the earlier head computation counts \(B_i(j_*)=\rho_i w_{g(i)}(j_*)\). Complete classes are balanced. On each singly omitted class the retained sum has magnitude one and the weight is \(2/(m-1)\). Division by \(u_0\asymp d\) again gives \(O(1/m)\).

We need the expected **signed** deficits, namely the mean row and column sums after the fixed dephasing. For any free column the absolute mean deficit is \(O(\sqrt{\max(L,K)d\log n})\) by the placement bound and the exact zero head scores. A repeated middle row's pre-overwrite dot with \(r_*\) can have magnitude \(d\) only when its sampled label is \(r_*\), of probability at most \(1/(m-1)\); the overwrite leaves it unchanged. For a residual middle position the probability of the matched label is at most \(1/u_0\). Its old trace dot on \(J\) has expected absolute magnitude at most \(3q/u_0=O(1)\): only the three leftover labels in the complete class of \(r_*\) can contribute. Its new trace dot has magnitude \(O(\sqrt{q\log n})\) by the \(T\)-signing. For a bottom row the pre-overwrite full dot has magnitude at most two. Its new trace on \(J\) is orthogonal to that of \(r_*\), since no row was omitted in the latter class. Its old trace contribution has **signed** mean of magnitude at most one, by the row permutation and uniqueness of \(v_*\) at \(j_*\). The dephasing sign of each position is fixed. Thus the absolute mean deficit on every eligible row is \(O(d/m+\sqrt{q\log n})\).

Now use \(H=\lceil C s_0\rceil\) for a sufficiently large fixed \(C\), keeping all mandatory positions. The previous per-draw sampling bound \(O(s_0+\sqrt{H\log n})\) has an absolute constant independent of \(C\). The prospective fractional entry \(u_i/H+v_l/H-w/H^2\) therefore has absolute value at most \(1/2\) on successful draws, by increasing \(C\). All the margin and integrality arguments apply unchanged.

For the **mean** of the prospective entries, first use independently sampled sets \(E,R\) without conditioning on success, defining the affine formula even on inadmissible draws. For fixed \(E,R\), with tildes indicating dephased signs, the required row sums satisfy
\[
 \mathbb E[u_i\mid E,R]
   =\sum_{l\in R}\mathbb E\widetilde Y^0_{il}
                            -\mathbb E\sum_l\widetilde Y^0_{il}
                  \qquad(i\in E).
\]
The first term is \(O(H\eta)\) since all entries in the repair block are free; the second is the small mean deficit just proved. The transposed formula applies to \(v_l\), and summing over \(E\) handles \(w\). Thus, conditional on any independent sets, each prospective repaired entry has absolute mean
\[
 O\left(\eta+
      \frac{d/m+\sqrt{q\log n}+\sqrt{\max(L,K)d\log n}}{H}\right)=O(\eta).
\]
Indeed \(H\ge d\asymp q\), and \(\alpha+2\gamma<1\) gives \(\sqrt{\max(L,K)(\log n)/d}=O(\eta)\). Outside the rectangle each free cell has its initial \(O(\eta)\) mean conditional on those same sets. Upon restoring the conditioning on success separately for each \(Y^0\), the joint law of \(Y^0,E,R\) changes by \(O(n^{-12})\) in total variation. The raw affine formula is bounded by \(O(n)\) even on inadmissible draws, so this changes first moments by \(O(n^{-11})\). Unbiased cycle rounding on the successful draws now gives \(\|Z-X\|_{\max}=O(\eta)\). The previous complementary branch has mass \(O(\eta)\), and the structured branch affects only \(H/n=O(n^{-\min(\alpha,\gamma)})\) of the row or column labels. This proves the two axis bounds
\[
                O\left(n^{-\alpha}+n^{-\gamma/2}\sqrt{\log n}\right)
\]
with exact margins. Taking \(\alpha=\gamma/2\) and \(\gamma<13/90\) arbitrarily close to \(13/90\) proves the announced \(O(n^{-\xi})\) for every \(\xi<13/180\).

## Keeping every native row perpendicular to its assigned middle row

In the [matched version of the two-panel construction](matched_pair_rotation.md), replace the middle suffix \(B\) by \(BQ\). The signed column permutation \(Q\) fixes \(J\) pointwise and acts on \(d\) other positions, using the same skew monomial on every fibre of a given width. Before \(J\) is overwritten, each middle word is perpendicular to the native word with the same source label. We can retain a complete matching of such perpendicularities at **every** signed endpoint, together with both exact design margins, all the installed words, and mean \(X\). This variant gives \(O(n^{-\xi})\) on each axis for every fixed \(0<\xi<13/240\). The bijection is part of the sampled output and may differ between draws.

Use the \(j_*\)-aligned row signs above, with \(Q\) fixing that column. Enlarge \(R_0\) by the \(d\) positions on which \(Q\) acts. Enlarge \(E_0\) by the repeated slots in every class whose \(L\)- or \(K\)-label equals the corresponding label of \(r_*\) or its partner under the conjugate signed permutation on that factor. There are \(O(b/L+b/K)\) such slots. Indeed on a fibre of width \(s=L,K\) the restricted native-middle score is a diagonal term or an entry of \(H_sQ_sH_s^{\mathsf T}/s\), a signed permutation. The anchor \(r_*\) can acquire a score only at these classes. All middle positions with nonzero scores against their own partners after the overwrite are in the residual panel; the overwrite changes their matched scores by at most \(2q\). A good middle row's full score against \(r_*\) has magnitude at most \(3d\), including the old matched score, since each altered suffix position changes it by at most two. This remains \(O(q+d)\) on every eligible row after the overwrite.

Against \(j_*\), a free suffix on the modified support uses two retained donor column products, one with the original label and one with its signed image under \(Q\). Both larger labels are outside \(J\), so each product is bounded by \(d\) by full donor orthogonality. The unique bottom type contributes zero. Outside the enlarged \(R_0\) the previous exact column scores hold. Deterministically \(s_0=q+d+|E_0|+|R_0|=O(n^{1-\min(\alpha,\gamma)})\). The original mean bound outside \(E_0\times R_0\) still holds: on altered suffix positions outside the mandatory rectangle only the repeated middle rows need checking, and a sampled whole-class mean on the signed image of a nonzero-tag column has magnitude at most \(1/(m-1)\). Installed entries agree. Before repairing, the ordinary row failure rate is \(O(d/n+q/n+1/L+1/K)\) by the two possible colliding labels on each factor; the column failure rate changes by at most \(2d/(n-1)\).

Use the original, larger sampling size \(H=\lceil\sqrt{ns_0}\rceil\). Denote the sampled repair rows and columns by \(E,R\) and the native assigned to middle row \(i\) by \(\pi(i)\). Work in the dephased square. The fixed native word \(p_{\pi(i)}\) has its physical column signs multiplied by the common dephasing gauge and its own fixed whole-row sign. A change of the latter sign interchanges the two groups below. Vanishing of every required dot product is invariant under these gauges.

For a middle row with \(\pi(i)\ne r_*\), split \(R\) according to the two signs of \(p_{\pi(i)}\). Require that the sum on each part cancel the already fixed sum on the same part of the **whole** row. This makes both the row sum and the dot with \(p_{\pi(i)}\) zero. A row assigned to \(r_*\), or a bottom row, has the single group \(R\). Conditional on the initial square and its matching, each of the two groups has at least \(H/4\) positions, and every prescribed group sum is \(O(s_0+\sqrt{H\log n})\), simultaneously outside probability \(O(n^{-12})\). For sizes, each nonconstant native is balanced on all \(n\) positions; removing \(J,R_0\) costs \(O(s_0)\), and the remaining draws are uniform. For sums, repeat the previous sampling bound with both the row signs and their coordinatewise products with the assigned native. Their full deficits are \(O(s_0)\); taking the half-sum and half-difference yields the two group targets. The column targets \(v_l\) have the same previous bound. Condition the set draws on these events.

Initially fill each group constantly with its required sum divided by its size, giving row \(y_i^0\) on \(R\). Its entries are \(O(e)\), where \(e=(s_0+\sqrt{H\log n})/H\). To restore the column sums, let \(\Pi_i\) be the orthogonal projection in \(\mathbb R^H\) averaging within the groups of row \(i\), and let \(\Pi\) average the whole vector. Put
\[
     K_0=\frac1H\sum_{i\in E}(\Pi_i-\Pi),\qquad
     v'=v-\sum_{i\in E}y_i^0 .
\]
The totals give \(v'\perp\mathbf1\). Each nonzero \(\Pi_i-\Pi\) is projection onto \(f_i=(I-\Pi)(p_{\pi(i)}|_R)\). The two group sizes give \(\|f_i\|^2\ge3H/4\). Since the native partners in these rows are distinct and their full sign words are orthogonal of squared norm \(n\), \(\|\sum_i f_if_i^{\mathsf T}\|_{\rm op}\le n\) (restrict the columns and then project). Hence
\[
 \|K_0\|_{\rm op}\le 4n/(3H^2),\qquad
 \|K_0\|_{\infty\to\infty}\le 4n/(3H^{3/2})=o(1).
\]
Here \(H\gg n^{2/3}\) since \(s_0\ge d\asymp n^{1-\gamma}\) and \(\gamma<13/60\). Set \(z=(I-K_0)^{-1}v'/H\) and add \((I-\Pi_i)z\) to \(y_i^0\). This preserves the group sums and adds \(v'\) to the column totals. Since \(\|v'\|_\infty=O(He)\) and group averaging has maximum row-sum norm one, all final entries are \(O(e)=o(1)\).

For an individual nonconstant partner, each sign class on the whole row has even size \(n/2\) and target sum zero. Subtracting the fixed entries therefore gives integer bit degrees on both groups of the free rectangle. The column degrees are integral as before. Use one node per row group and one per physical column in the bipartite rounding. Its feasible fractional entries can be rounded along alternating cycles with unchanged conditional mean, preserving all target sums and the matching. No previously exact matching outside \(E\) has been changed. The argument with the larger rectangle gives a structured mean \(Z\) satisfying
\[
 \|Z-X\|_{\max}\le C_2\varepsilon_n,\qquad
 \varepsilon_n=\sqrt{(\log n)/m}+e+H/n .
\]
Indeed every replaced entry has conditional mean \(O(e)\); outside the mandatory rectangle its replacement probability is \(O(H/n)\). The structured pair rates increase by \(O(H/n)\) on each axis.

**Restoring the center despite the varying matching.** Set \(\theta=C_3\varepsilon_n\) with a sufficiently large fixed \(C_3\) and put \(X'=(X-(1-\theta)Z)/\theta\). It has the installed words and margins, and \(\delta=\|X'-X\|_{\max}\) can be made arbitrarily small by increasing \(C_3\). We exhibit \(X'\) as the mean of two equally likely fractional squares, each with one prescribed matching. Fix two bijections \(\pi_+,\pi_-\) from the middle positions onto the native labels with \(\pi_+(i)\ne\pi_-(i)\) for every \(i\); a one-position cyclic shift of the first list suffices.

Seek \(X_\pm=X'\pm T'\), where \(T'\) is supported on the original \(b\)-row, \(w=n-q\)-column free rectangle and has zero row and column sums. On middle row \(i\), require its dots with \(p_{\pi_+(i)}\) and \(p_{\pi_-(i)}\) to be respectively \(-X'_i p_{\pi_+(i)}^{\mathsf T}\) and \(+X'_i p_{\pi_-(i)}^{\mathsf T}\). In either case the absolute target is at most \(n\delta\) since the reference center is perpendicular to every native at every middle position. A constraint duplicating the constant anchor drops out by the exact margin. For each row first solve the specified dots and zero row sum in the span of their restricted vectors. Besides the constant, there are at most two distinct natives. Their Gram matrix on the \(w\) columns has diagonal \(w\) and off-diagonal magnitudes at most \(q\), by full orthogonality. Its inverse has maximum absolute row sum \(O(1/w)\). This gives preliminary entries \(O(\delta)\); on bottom rows take zero.

Correct the remaining column sums by the projection formula just used, dividing by \(b\) in place of \(H\). Now \(\Pi_i\) projects onto the row's space of at most three vectors on the \(w\) free columns. Its maximum absolute row sum is \(O(1)\) by the same Gram inverse. After subtracting the constant projection, the centered normals have Gram lower bound \(w-O(q)\) on each row: centering changes each pair product by at most \(q^2/w\). Across all rows each native occurs at most twice. Thus the average of the centered projections has operator norm \(O(n/(bw))\) and maximum absolute row sum \(O(n/(b\sqrt w))=o(1)\). With column residual \(O(b\delta)\) the formula therefore completes \(T'\) with \(\|T'\|_{\max}=O(\delta)\). Both \(X_+\) and \(X_-\) have cube slack at every free cell for large \(C_3,n\). Each has the two required margins, and each middle row in \(X_\pm\) now meets its own \(\pi_\pm\) constraint. Apply the same unbiased split-row flow separately to each square on the original free rectangle. Their equal mixture has mean \(X'\) even if \(Z\) satisfied no single predetermined matching.

Combining this law with the structured branch restores \(X\) exactly. On either axis the final failure probability is \(O(n^{-\min(\alpha,\gamma)/2}+n^{-\gamma/2}\sqrt{\log n})\). Choosing \(\alpha=\gamma\) arbitrarily close to \(13/120\) from below gives all \(\xi<13/240\). The two linear margins and the installed words hold throughout the Brownian martingale realizing the endpoint law. The matching assertion concerns the signed endpoints.
