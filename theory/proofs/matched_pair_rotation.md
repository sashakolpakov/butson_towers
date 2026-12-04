# Repairing each assigned pair and locating the remaining errors

At every sufficiently large multiple of four, the two-panel construction can make each of the \(a\) native rows perpendicular to a distinct middle row. This can be done in a signed endpoint with both design margins, the prescribed fractional mean, and failure probability \(O(n^{-\xi})\) on each axis for every fixed \(\xi<13/240\). The matching may vary between draws. There is an obstruction to iterating this repair while keeping the smaller halves of the middle rows. In a full completion almost all of those halves must move a growing distance from **every** signed row of the smaller source.

## One common signed permutation

Use the two-factor choice \(n=a+b,\ d=b-a=o(n),\ H_b=W_m\otimes H_L\otimes H_K\otimes H_z\) of the [correlated signing construction](correlated_pairs_after_half.md#variant-using-two-smaller-factors). Choose \(H_L\) Walsh and \(H_K\) of Williamson type at \(K=4\cdot9^s\). On each of these two factors of width \(j\) there is a skew signed permutation \(S_j\) for which \(H_j S_j H_j^{\mathsf T}/j\) is again a signed permutation. For Walsh take the signed quarter-turn on a two-dimensional tensor factor and identity on the rest. Conjugating it by the normalized order-two Walsh matrix reverses its sign. At width \(K\) write the Williamson array as \(\sum_{\nu=0}^3 L_\nu\otimes A_\nu\), where \(L_\nu\) is left multiplication by the corresponding quaternion basis unit. Right multiplication by \(i\) on the four-coordinate factor is a skew signed permutation commuting with this array. The choice of quaternion conventions only changes row and column gauges. [Turyn's Williamson construction](https://doi.org/10.1016/0097-3165(84)90083-9)

As in the fibre decomposition of \(d\) on the row side, take disjoint whole column fibres of widths \(L,K\) of total size \(d\) in a fixed **nonzero** tag slice. Its size is \(q>4d\), so the same packing works there. On these fibres use \(S_L,S_K\) and on every other suffix position use identity, giving a signed column permutation \(R\). It fixes all the installed positions \(J\). Replace the middle rows \([A_i,B_i]\) of the raw construction by \([A_i,B_i R]\). Every sign vector \(v\) of length \(b\) satisfies \(v Rv^{\mathsf T}=b-d=a\), since the skew blocks contribute zero. Its assigned native row is \([A_i,-B_i]\), so the matched inner product is exactly zero.

The middle rows retain their within-bank Gram \(nI\). For unmatched native and middle labels, consider the change in their dot on a width-\(L\) fibre. It is zero unless the two \(L\)-labels coincide or one is the signed-permutation partner of the other. This follows by writing the old and new contributions as signed entries of \(H_L H_L^{\mathsf T}\) and \(H_L S_L H_L^{\mathsf T}\), with the transpose depending on the order of the two rows. The corresponding assertion holds on every \(K\)-fibre. Each fixed factor label occurs in at most \(b/L\) or \(b/K\) source rows. The resulting row failure fraction is \(O(1/L+1/K+d/n)\) before filling the fixed trace. Only \(d\) physical columns have changed, so column failure can increase by at most \(2d/(n-1)\).

The residual trace overwrite, the normalization and the compensating branch also admit an exact matching. On an edited middle row the two equations are its required total and its dot with its assigned native. They give a separate integer degree on each of that native's two sign classes. The fractional correction followed by bipartite rounding, including the treatment of the changing matching when restoring the mean, is given in the [fixed-margin proof](correlated_pair_margins.md#keeping-every-native-row-perpendicular-to-its-assigned-middle-row). This gives the stated signed-endpoint result.

## New failures on the signed rows which retain the rotation

Suppose \(g\) unedited pairs survive. Undo their row gauges and match their labels. Let \(V\) be the \(g\)-by-\(d\) matrix of retained donor signs on the modified positions, and let \(S\) be the skew signed permutation there, transposed if necessary. The native-to-middle cross Gram on these labels is
\[
                     C=-dI_g+V(I-S)V^{\mathsf T}.
\]
Its diagonal vanishes. Put \(G=V^{\mathsf T}V\), \(G'=S^{\mathsf T}GS\), and \(B_0=V(I-S)V^{\mathsf T}\). The symmetric and skew parts of \(B_0\) are orthogonal in Frobenius norm. Thus
\[
 \|B_0\|_F^2=\operatorname{tr}(G^2+GG')
    =\tfrac12\|G+G'\|_F^2\ge 2g^2d,\qquad
 \|C\|_F^2=\|B_0\|_F^2-gd^2\ge gd(2g-d).
\]
Here \(\operatorname{tr}G=gd\) and \(G+G'\) has dimension \(d\). Each signed quarter-turn on a coordinate pair gives one zero and one entry of magnitude two in \((I-S)v\) for a sign vector \(v\). Hence every off-diagonal entry of \(C\) has magnitude at most \(d\). At least \(g(2g-d)/d\) native-to-middle pairs therefore fail. In the structured branch \(g=a-o(n)\), even after the rows of the repair rectangle are removed. That branch has probability \(1-o(1)\), giving the mixed failure probability a lower bound of order \(1/d\). Since \(d=o(n)\), this is larger than the existence threshold.

There is a simpler bound for arbitrary edits confined to \(w\) physical columns. Start with the original cross Gram \(-dI_g\), keep the natives, and suppose the edits repair all \(g\) matched pairs. The change to the cross Gram has rank at most \(w\). On any subset having no failures between its native and middle labels, the change restricts to \(dI\), so the subset has size at most \(w\). In the undirected graph joining two labels if either of the two cross scores fails, the independence number is at most \(w\). A random ordering selects an independent set by retaining every vertex earlier than all its neighbors. Its expected size is at least \(g^2/(g+2e)\) by Cauchy–Schwarz, where \(e\) is the edge count. Consequently at least \(g(g-w)/(2w)\) cross pairs fail whenever \(w<g\). This argument allows different edits for each middle row.

## Why changing just the larger halves cannot suffice

Even the restriction to a common set of columns can be dropped if the \(a\) middle rows keep their exact, distinct native heads. Let their words be \([A_i,C_i]\) and suppose each is perpendicular to its native partner. Then \(B_i C_i^{\mathsf T}=a\), so \(C_i\) differs from \(B_i\) in \(d/2\) positions. Write
\[
     T=BC^{\mathsf T}-aI,\qquad E=CC^{\mathsf T}-bI,\qquad
     Q_0=I-B^{\mathsf T}B/b .
\]
The \(a\)-by-\(b\) matrix \(B\) has row Gram \(bI\), so \(Q_0\) projects onto a space of dimension \(d\). The positive matrix \(CQ_0C^{\mathsf T}\) has trace \(ab-(a^3+\|T\|_F^2)/b\), since \(T\) has zero diagonal. Its trace is at most \(bd+\sqrt d\,\|E\|_F\): project \(CC^{\mathsf T}=bI+E\) onto its image and apply Cauchy–Schwarz. Rearranging gives
\[
        \|T\|_F^2/b+\sqrt d\,\|E\|_F
                  \ge ab-a^3/b-bd=(1-o(1))ad .
\]
Each off-diagonal entry of \(T\) has magnitude at most \(d\), and each of \(E\) at most \(2d\), by comparison with the unedited donor rows. If the first term supplies at least \(ad/3\), there are \(\Omega(a^2/d)\) native-to-middle failures. Otherwise the second term exceeds \(ad/2\) for large \(n\), and there are \(\Omega(a^2/d)\) failures among the middle rows. This applies to row-dependent or randomized changes anywhere in the suffix and uses no assumption on the bottom rows.

## How far a full solution must move in the smaller panel

Consider **any** ordinary Hadamard matrix of order \(a+b\) containing a square Hadamard corner \(A\) of order \(a<b\). Let \(D\) be the \(b\)-by-\(a\) array under this corner. Column orthogonality gives \(D^{\mathsf T}D=bI_a\). Thus \(P=I_b-DD^{\mathsf T}/b\) is a projection of rank \(d=b-a\) with constant diagonal \(d/b\). Every off-diagonal inner product between rows of \(D\) has magnitude at most \(d\), by Cauchy–Schwarz on the entries of \(P\).

Compare \(d\le g\le a\) rows of \(D\) with distinct signed rows of \(A\), and denote the Hamming distances by \(h_i\). Compress \(bP\) to those \(g\) positions. Its kernel contains a subspace of dimension \(g-d\). On that space the projected actual heads have Frobenius norm \(\sqrt{b(g-d)}\), while the projected reference heads have norm \(\sqrt{a(g-d)}\) by their orthogonality. On the perpendicular space of dimension \(d\), the actual heads have total squared norm \(ag-b(g-d)=d(b-g)\), and the reference heads have total squared norm \(ad\). Use the reverse triangle inequality separately on the two spaces and add squares. This gives
\[
                 4\sum_{i=1}^g h_i
                 \ \ge\ (g-d)(\sqrt b-\sqrt a)^2
                           +d(\sqrt a-\sqrt{b-g})^2 .
\]

This bounds the number of free heads close to **any** signed native row, even when each head chooses its own reference. For \(a-4h>d\), no two heads within \(h\) flips can use the same reference up to sign, since their absolute inner product would be at least \(a-4h>d\). If their count \(g\) is at least \(2d\), then \(\sqrt a-\sqrt{b-g}=(g-d)/(\sqrt a+\sqrt{b-g})\ge g/(4\sqrt a)\). Consequently
\[
       \#\{i:\min_j\operatorname{dist}(D_i,\pm A_j)\le h\}
                   \le \max\{2d,64ah/d\}.
\]
Here the minimum includes both choices of sign. In the regime \(d=o(a)\), taking \(h=d/256\) shows that at least three quarters of the \(b\) heads must differ from every signed native head in more than \(d/256\) positions for all sufficiently large orders. If \(h=o(d)\), the proportion lying within \(h\) goes to zero. The result applies to any full matrix containing that Hadamard corner, independently of the choice of suffix signs or diffusion.
