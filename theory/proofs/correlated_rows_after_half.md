# Correlated sign rows after the spectral rank passes half

Fix \(0<\gamma<13/120\). At every sufficiently large multiple of four \(n\), there is a normalized square \(X\) in the sign cube with operator norm \(\sqrt n\) and rank at least \(n/2+c n^{1-\gamma}\). It has \(a=n/2-\Theta(n^{1-\gamma})\) mutually orthogonal sign rows and \(q=\Theta(n^{1-\gamma})\) mutually orthogonal sign columns. One may also install any subset of \(t\asymp n^{\alpha-\gamma}\) additional rows, with independent choices of their allowed suffixes. Here \(\alpha\) is any fixed number satisfying
\[
                \gamma<\alpha<13/60-\gamma .
\]
For each resulting center \(X\), there is a law on full sign squares \(Y\) with mean exactly \(X\) that preserves every installed word. On each axis \(k\asymp n^\alpha\) designated lines are perpendicular to every other line, and **all** installed additional rows can be globally perpendicular along with their designated native parents. For a uniform pair of distinct rows, independent of \(Y\),
\[
                    \Pr(\langle Y_i,Y_j\rangle\ne0)=O(n^{-\gamma}).
\]
Constants may depend on the fixed exponents. The statement concerns a specified complete column slice. It gives no comparable estimate for arbitrary column pairs.

## The installed words and the modified columns

Choose \(D=n^{1-\gamma}\), a dyadic \(m\in[n^\gamma/200,n^\gamma/100]\), and factor orders \(L,K\asymp n^\alpha\), with \(K=4\cdot9^j\), \(L=4k\ge K\) dyadic, and \(H_L\) the planted two-axis matrix. Use the split
\[
 n=a+b,\qquad b=mLKz=mq,\qquad 2D\le d=b-a<4D.
\]
In particular \(q\ge4d\), \(q=\Theta(d)\), and \(a\sim b\sim n/2\). For the prime step choose \(h\in\{1,2\}\) different from \(n\bmod3\), and \(n/2-2D<a=h(p+1)\le n/2-D\), with \(p\equiv n/h-1\bmod mLKQ/h\). The uniform dyadic factor \(Q=n^{o(1)}\) ensures that \(z\) is a Hadamard order. The modulus has radical six, its residue is reduced, and the interval length divided by its totient is at least \(n^{1-2\gamma-2\alpha-o(1)}\), exceeding \(n^{17/30}\) by a fixed power. The smooth-modulus short-interval theorem and the choices of Paley orders apply as in the linked proof. [Prime step and both sources](sign_rounding_after_half.md#the-choice-of-widths-at-every-order) · [Chen, Gupta and Li, Corollary 1.4](https://arxiv.org/html/2507.08296v2#S1)

Take \(H_b=W_m\otimes H_q\), where \(H_q=H_L\otimes H_K\otimes H_z\). The slice \(J\) consists of all \(q\) columns with Walsh tag zero. In each class \(g\) the \(m\) raw larger rows share the same trace \(w_g\) on \(J\); the \(w_g\) are the rows of \(H_q\). There are \(a\) native rows \([A_r,-B_r]\), with \(A\) a Hadamard matrix of order \(a\). Normalize at a head column \(c\) so \(A_r(c)=1\). Write \(B_r|_J=\rho_r w_g\) for a retained larger label \(r\in g\). As usual orient \(B_r\) to be \(+1\) at the marker of nonzero tag, except at the exceptional pivots. The \(\rho_r\) in a fully retained class are balanced because the marker's Walsh character is nontrivial.

Use \(t=\lfloor d/[4(b/L+b/K)]\rfloor\) distinct pivot labels on both factor axes and their omitted mates as in the original construction. Each extra word \([x_i,y_i]\) has \(A_r x_i^{\mathsf T}=B_r y_i^{\mathsf T}=-2\) for **every nonpivot** \(r\). The native and installed extra rows are mutually orthogonal, and each mate's trace on \(J\) is unchanged. Use the additional forced fibres giving \(k\) native and up to \(t\) extra row anchors. After mandatory exclusions omit complete tag classes wherever possible. For a remaining budget \(um+v\) with \(0<v<m\), replace the last full class and the remainder by two partial classes of sizes \(\lfloor(m+v)/2\rfloor,\lceil(m+v)/2\rceil\); the optional budget is \(\asymp d\gg m\). Thus every class with omissions has at least \(m/2-2\) even after installing mates. The \(k-t\) designated ordinary native labels are chosen on the larger side before the uniform bijection with the rows of \(A\). [Pivot scores and choices](diffusion_across_half.md#the-words-and-the-fixed-columns) · [Choice of omitted classes](two_axis_after_half.md#the-two-walsh-factors-and-the-common-data) · [Retaining the parents and the extra rows](sign_rounding_after_half.md#keeping-both-rows-at-each-selected-pivot-globally-orthogonal)

The reserve counts in those proofs still apply. On the column side there are \(\gg b/(mLK)\) fibres on the reserved nonzero tag and normalized \(K\)-column. This exceeds both \(C(t+1)(k+t)\) and \(C(k+t)\) by a power, since \(\gamma+4\alpha<1\). The extra forced-fibre allocation costs \(O(t(k+t)L)=o(d)\); the pair corrections cost \(O((t^2+1)LK)=o(d)\). Thus each required column-side type has \(C(k+t)\) copies at free physical columns for any prescribed fixed constant \(C\). On the row side the \(k\) designated columns are in \(J\), and each required type has \(\gg d/L\) copies among permanently omitted bottom rows: for each required \(L\)-label use the \(t-1\) incompatible pivot \(K\)-labels, which supply \(b(t-1)/(LK)\gg d/L\) rows. The sign-type matrices have linear right inverses of maximum absolute row sum at most four, integral on the same-parity lattice after dephasing. All these statements use only the \(L,K\) factors and one reserved nonzero Walsh tag, not the order of the Walsh factor.

Write \(D_1\) for the \(d\) omitted larger donor rows, including the oriented mates. Fix the complete columns
\[
              W=\begin{bmatrix}-B_J\\ T\\ (D_1)_J\end{bmatrix}.
\]
In the \(a\times q\) middle panel \(T\), use \(m-3\) copies of every \(w_g\). There remain \(u=3q-d\) rows. This is a multiple of four, \(u\ge 11q/4\), and a general partial Hadamard frame supplies \(q\) orthogonal sign columns of length \(u\) since \(u/2-o(u)>q\). Give those \(q\) columns independent uniform signs **only on these remaining rows**. Then \(T^{\mathsf T}T=((m-3)q+u)I=aI\), so \(W^{\mathsf T}W=nI\). [Partial frames at every large multiple of four](partial_row_join.md)

## The center lies strictly inside the cube on every free cell

Let \(P\) contain the native and chosen extra rows, \(D_0\) the remaining omitted rows, and \(E=[T;(D_0)_J]\). The standard completion is a \(\sqrt n\)-scaled partial isometry of rank \(|P|+q\), where \(|P|\) counts rows. At a free column \(l\notin J\) its entries in the uninstalled rows are
\[
 EG^{-1}C_l,\qquad G=aI+(D_0)_J^{\mathsf T}(D_0)_J,\qquad
 C_l=-P_J^{\mathsf T}P_l=\sum_g c_g(l)w_g^{\mathsf T}.
\]
Here \(G w_g^{\mathsf T}=(a+s_g q)w_g^{\mathsf T}\), where \(s_g\) is the remaining omission count. Both on the head and on the suffix the installed lines are globally perpendicular at the center. In particular its rank exceeds \(n/2\) by \(q-d/2\) or more. [Completion formula](diffusion_across_half.md#the-canonical-completion)

For a row of \(T\) equal to \(w_g\), or an uninstalled bottom row with either orientation, the magnitude in column \(l\) is \(q|c_g(l)|/(a+s_gq)\). For a larger-panel \(l\) the numerator is bounded by \(q(s_g+2)\), and this ratio is at most \((b+2q)/n<3/5\). For a head \(l\) and \(s_g\ge m/2-2\), the bound is \((m-s_g)q/(a+s_gq)<2/5\) eventually. In a fully retained class the head marker has sum zero. For any other head column \(l\) we have \(c_g(l)=\sum_{r\in g}\rho_r A_r(l)\). Under a uniform matching, \((A_r(l))_r\) is a uniform balanced sign vector. Conditioning independent signs on balance costs at most \(C\sqrt a\) in any tail probability. A union bound therefore gives \(|c_g(l)|=O(\sqrt{m\log n})\) in every full class at every ordinary head column, leaving entries \(o(1)\). No signing independence is asserted for the repeated patterns.

For the independently signed \(u\)-row panel the existing random-sign bound does apply. At the no-extra center the bounds are \(\sum c_g(l)^2\le md\) on the suffix and \(\le9md\) at the head marker. At each other head the expectation is at most \(a^2/(a-1)\), and any transposition of partners changes the sum of squares by at most \(16(m+1)\). Permutation exposure and a union bound give \(\sum c_g(l)^2\le3a\) everywhere on the ordinary head columns with probability tending to one, as \(a/m^2\gg\log n\). Thus \(\|G^{-1}C_l\|^2\le32/m\), using \(d\le q/4\). Hoeffding gives every free entry on the residual panel magnitude less than \(1/2\), and all its row scores against \(w_g\) at most \(4\sqrt{q\log n}\) in absolute value, simultaneously with probability tending to one. An extra word changes \(c_g(l)/(a+s_gq)\) in only its mate class by at most \(3/a\). Hence every allowed choice together costs \(O(t\sqrt{q\log n}/a)=o(1)\) entrywise on that panel. These estimates leave at least \(1/4\) sign slack throughout the free rectangle. The matching will be chosen to satisfy one more high-probability estimate below. The chord from the normalized one-row, one-column center and the nested increments on installing extra rows apply with this slack. [Permutation and signing bounds](diffusion_across_half.md#one-choice-of-middle-rows-for-every-endpoint) · [Continuous path to the centers](diffusion_across_half.md#a-continuous-path-through-the-centers)

## Choosing entire sign rows

Call a fully retained class good unless it contains any designated native or pivot label. This criterion depends only on the larger labels. At most \(O(d/m+k+t)\) classes are excluded: a class with omissions has at least \(m/2-2\), and each of the other exclusions contains a named label. In each good class choose a permutation \(\pi\) exchanging the positive and negative \(\rho\)-labels. Assign a uniform ordered sample of \(m-3\) distinct labels \(v\in g\) to its \(m-3\) repeated middle rows, independently between classes. At such a position install the sign word
\[
                      -\rho_v[A_{\pi(v)},-B_v].
\]
Its trace is \(w_g\), so every fixed column is preserved. These new rows are mutually orthogonal by injectivity on each panel. A given row can meet at most two natives nonorthogonally, at labels \(v,\pi(v)\), neither a designated native. Its dot with each extra word is zero by the two equal scores \( -2\). Thus the row-anchor equations hold exactly as soon as these rows are signed.

All but \(O(d+(k+t)m+q)=O(d)\) nonnative row positions are either signed by this rule or are the installed extra rows. Here \((k+t)m=o(d)\), and the residual panel has \(3q-d=O(d)\) rows. No subsequent filling can produce more than \(2a+O(nd)\) failed row pairs as long as these words stay fixed: pairs of natives, of new middle words, or between an extra and either set are already accounted for.

## Restoring the column scores and the exact center mean

Write \(\Delta\) for the signed changes on the new good rows, relative to \(X\), zero on \(J\). On the larger free columns the mean change is zero: after the orientation is removed each full class averages a nontrivial Walsh character. At a head column \(l\) the new mean is \(m^{-1}\sum_{r\in g}\rho_r A_r(l)\), by the sign-exchanging permutation. The center coefficient is \(q/a\) times that sum. The mean change per entry thus has magnitude at most \(d/a\); it vanishes identically at the head marker. It does not depend on the installed subset or the allowed suffixes.

Let \(E_{\mathrm{good}}\) consist of the \(k\) designated column signs on the good middle rows, written with one column per middle row. The score error is \(V=E_{\mathrm{good}}\Delta\), including all free columns of **both** panels. For fixed anchor \(j\in J\) and column \(l\), every row in class \(g\) has the same anchor value \(w_g(j)\). Its centered contribution to \(V_{jl}\) is determined by the three labels omitted from \(g\); before centering its random part ranges over an interval of length at most six. Hoeffding over the independent classes and a union bound give
\[
         \|V-\mathbb EV\|_{\max}\le C_0\sqrt{q\log n}
\]
outside probability \(n^{-12}\) for a fixed sufficiently large \(C_0\). The mean vanishes on the whole suffix and at \(c\). At any other head \(l\) it is
\[
 (m-3)(1/m-q/a)\sum_{g\,\mathrm{good}} w_g(j)\sum_{r\in g}\rho_r A_r(l).
\]
The prefactor has magnitude at most \(d/a\). For each \(j,l\) the last sum is a fixed weighted sum of the balanced permutation \(A_r(l)\) with coefficients \(0,\pm1\); the good classes, \(w_g\), and \(\rho_r\) precede the matching. The same balance conditioning and a union bound give absolute value \(O(\sqrt{n\log n})\) for every such sum. Fix a matching meeting this and the earlier estimates. Consequently \(\|\mathbb EV\|_{\max}=O((d/n)\sqrt{n\log n})\). All estimates hold for any installed extra words at the chosen slice.

Condition on the successful three-omission bound. Each entry of \(\mathbb E\Delta\) changes by \(O(n^{-12})\) under this conditioning; those of \(\mathbb EV\) change by \(O(n^{-11})\) since individual scores are bounded by \(2n\). Dephase at the first designated native row and column. Independent signs on physical row positions cancel in each column score and their remaining column gauges only change score signs. On the permanently omitted bottom rows reserve \(s=\lceil n^{3/5}\rceil\) positions per needed anchor-column type, possible since \(d/L\asymp n^{1-\gamma-\alpha}\gg s\). The total number \(O(ks)\) is smaller than \(d\) since \(\gamma+\alpha<13/60\). Write \(E_*L_E=I\) for the linear right inverse on these types. Correct each row of type \(e\) at the reserved positions by the row \(-(L_E V)_{e,:}/s\) in dephased signs, using the dephased \(V\). This cancels all anchor-column score errors, is zero on \(J\), and has magnitude
\[
 O\big((\sqrt{q\log n}+(d/n)\sqrt{n\log n})/s\big)=o(1).
\]
Every good-row difference has zero product against each full designated row, because both old and new words have those exact scores. The same holds for each correction row by linearity. This proves feasibility for both axes, including the score at every uninstalled physical column. No designated word has moved.

Freeze the newly signed rows. The remaining free rectangle has sign slack at least \(1/5\) for large \(n\). The original row and column type supplies for integer rounding remain: the reserved column-side types occur at the same free physical columns, and all the working row-side types occur among permanently omitted bottom rows. After freezing entire new rows the integer target on each column merely loses their known contributions. More explicitly the half-anchor-sum parity argument subtracts one constant-parity type for each already fixed negative entry; all targets still belong to the same-parity lattice. Fixed rows outside the designated list need only have the specified scores against the anchors. The [unbiased weighted rounding lemma](weighted_line_rounding.md) now completes the square, keeping its conditional mean at the corrected array and retaining all the words above.

Let \(Z\) be the mean resulting from this structured branch, averaged also over the successful class samples. On its good rows \(Z-X=O(d/n+n^{-12})\) entrywise. On its reserved bottom rows the preceding affine correction has mean \(O(((d/n)\sqrt{n\log n}+n^{-11})/s)=O(d/n)\). Everywhere else the means coincide. Thus \(\|Z-X\|_{\max}\le C_1d/n\), with equality of all imposed linear scores and words. Choose \(\theta=10C_1d/n\) with \(C_1\) sufficiently large, and in a second branch round at
\[
                       X'=\frac{X-(1-\theta)Z}{\theta}.
\]
It agrees with \(X\) on the originally installed words and scores and moves the original free cells by at most \(1/10\). It therefore has enough slack for the original weighted rounding with its original supplies. The mixture of the structured branch with weight \(1-\theta\) and the second with weight \(\theta\) has mean exactly \(X\). The row-failure probability is \(O(d/n)+\theta=O(n^{-\gamma})\), using only the trivial bound one on the second branch. The finite endpoint law gives a continuous bounded martingale by conditioning the terminal sign square on scalar Brownian motion as in the [rounding lemma](weighted_line_rounding.md#a-continuous-martingale-and-full-support). This last stage preserves the linear constraints. The pair estimate depends on the correlated whole-row choices in its terminal law.
