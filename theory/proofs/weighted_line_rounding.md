# Signing a partially fixed square with prescribed orthogonality on both axes

Suppose some complete sign rows and columns of a fractional square have already been fixed. Designate \(k\) of those rows and \(k\) of those columns as anchors. If enough of the free indices supply a short integral generating family of anchor types, the entire square can be signed. The signing keeps every fixed line pointwise, keeps each anchor perpendicular to every other line on its axis, and has the original fractional matrix as its exact mean. The construction needs only \(O(k)\) types on either axis. It places no lower bound on the size of any other type.

## Targets and available types

Let \(4\mid n\), and suppose the fixed anchors have squared norm \(n\) and are perpendicular to all other lines on their respective axes in the starting square. Dephase at the first anchor row and column. On the remaining free rectangle let \(B=(1-X)/2\) entrywise, and assume \(\sigma\le B_{ij}\le1-\sigma\). Let the columns of \(F\), respectively \(E\), be the \(k\)-vectors of anchor signs at each free column, respectively row. The first coordinate of each is one. The exact requirements on this rectangle are
\[
             BF^{\mathsf T}=H,\qquad EB=K .
\]
For a free row the target is half the vector of full anchor row sums, minus the sum of anchor types at the fixed columns on which the row sign is negative. The full sums are \(n,0,\ldots,0\). Their halves have the same parity, and each type has constant coordinate parity. Thus the targets on individual rows and columns are in \(\Lambda_k=\{y\in\mathbb Z^k:y_i\equiv y_1\bmod2\}\). They may vary within a type. The two sets of equations give \(EH=KF^{\mathsf T}\).

Reserve \(s\) free rows for each of \(m_E\le2k\) selected types, and \(s\) free columns for each of \(m_F\le2k\) selected types. Let \(E_*,F_*\) be the matrices of these types, with one column per type. Suppose they have linear right inverses \(L_E,L_F\) integral on \(\Lambda_k\) and with maximum absolute row-sum at most \(\lambda\ge1\). There is an absolute \(C\) such that
\[
                  s\ge C\lambda k/\sigma
\]
suffices. We prove the assertion with explicit order bounds, writing \(\|\cdot\|_{\max}\) for the entrywise maximum norm. All constants below are absolute.

The numbers of designated rows and columns can differ. Use their maximum
for \(k\) in the size bound. The two type matrices retain their actual
numbers of rows throughout. Each entry then occurs in at most \(k\)
forms on either axis and \(k^2\) joint forms, as in the proof below.

A family consisting of an arbitrary base type \(v\), together with two types differing by \(2e_j\) up to sign for every \(j=2,\ldots,k\), admits such an inverse. Allocate \(y_1\) to \(v\), then use coefficient \((y_j-y_1v_j)/2\) on the oriented difference of the \(j\)-th pair. If the pairs are mutually disjoint, \(\lambda\le2\), even if \(v\) belongs to one pair. Projective translates and independent coordinate gauges preserve the lattice and the inverse bounds after restoring first coordinate \(+1\).

## The ordinary square and the two strips

Call the nonreserved free rows and columns ordinary and denote their type arrays by \(E_o,F_o\). Round the ordinary-by-ordinary block to bits, protecting each row's \(k\) scores against \(F_o\), each column's \(k\) scores against \(E_o\), and all \(k^2\) global forms \(E_o B_{oo}F_o^{\mathsf T}\). Each variable occurs in at most \(2k\) individual forms and \(k^2\) global forms, all with coefficients of magnitude at most one. Use two release thresholds \(b_1=6k\) and \(b_2=3k^2\), respectively. Among \(m\) fractional variables fewer than \(m/3\) individual forms contain more than \(b_1\) such entries, and fewer than \(m/3\) global forms contain more than \(b_2\). Move along a nonzero direction fixing the combined active forms, choosing the two boundary endpoints with probabilities preserving the current point. Once a form is released, its remaining discrepancy is at most its threshold. The same proof rounds real arrays to adjacent integers by applying it to fractional parts.

Write \(D\) for this block's error relative to \(B_{oo}\). In the ordinary-row/reserved-column strip let \(A^0_{if}\) be the original fractional degree of ordinary row \(i\) in reserved column class \(f\). Add the matrix
\[
                 U=-D F_o^{\mathsf T}L_F^{\mathsf T}
\]
to these degree targets. Then \(Y^0=A^0+U\) has the required integer weighted row targets after the ordinary block. We have \(\|U\|_{\max}\le\lambda b_1\) and \(\|E_oU\|_{\max}\le\lambda b_2\), the second by the protected global forms.

Round \(Y^0\) to adjacent integers by the same floating procedure. Protect its row-wise \(F_*\) scores, its column-wise \(E_o\) scores and the \(k^2\) global forms \(E_oY^0F_*^{\mathsf T}\), again with individual threshold \(b_1\) and global threshold \(b_2\). If \(D_1\) is the raw rounding error, the integer degrees we actually use are
\[
            Y=Y^0+D_1-D_1 F_*^{\mathsf T}L_F^{\mathsf T}.
\]
Indeed the negative weighted residual of the raw integer array is in \(\Lambda_k\) on every row, since the targets are in \(\Lambda_k\). The formula corrects it exactly. Moreover \(\|Y-Y^0\|_{\max}\le1+\lambda b_1\) and \(\|E_o(Y-Y^0)\|_{\max}\le b_1+\lambda b_2\). Spread \(Y-A^0\) uniformly over the \(s\) columns of its class for each ordinary row. Each cell changes by at most \((1+2\lambda b_1)/s\), and the change of any weighted column score on the ordinary side is at most \((b_1+2\lambda b_2)/s\). Apply the transposed construction to the other strip. Both fractional strips stay inside the cube.

Round the first strip preserving each integer ordinary-row/column-type total exactly, and protecting its \(k\) weighted forms in each reserved column to discrepancy \(2k\). Each live hard group, being disjoint and having integer total, contains at least two live variables. Thus at most \(m/2\) hard groups remain among \(m\) fractional variables. Fewer than \(m/2\) soft forms can have more than \(2k\) such variables since each belongs to only \(k\) soft forms. A nonzero floating direction preserves both sets. The same unbiased boundary rule proves the assertion. Transpose for the other strip. Each weighted strip error at an individual reserved line, measured against the original fractional matrix, is now at most
\[
                         \beta=2k+(b_1+2\lambda b_2)/s=O(k).
\]

## Reserving compatible block totals

It remains to fill the reserved-row/reserved-column array. For each reserved row let \(h_i\) be its remaining score vector, and for each reserved column let \(k_j\) be its remaining target. These are in \(\Lambda_k\) by subtraction of integer type combinations. Let \(P\) be the \(m_E\)-by-\(k\) array summing \(h_i^{\mathsf T}\) by reserved row class, and \(Q\) the \(k\)-by-\(m_F\) array summing \(k_j\) by reserved column class. We need a matrix \(T\) of block totals with \(T F_*^{\mathsf T}=P,\ E_*T=Q\). We have \(E_*P=QF_*^{\mathsf T}\) because both sides equal \(EH=KF^{\mathsf T}\) after subtracting the same three already filled global block contributions. The ordinary row and column scores in those blocks have been solved exactly.

Let \(T^0\) be the matrix of original fractional block totals. The two aggregate residuals \(P-T^0 F_*^{\mathsf T}\) and \(Q-E_*T^0\) are bounded entrywise by \(s\beta\), by summing the strip score discrepancies. Define
\[
 T^1=T^0+(P-T^0F_*^{\mathsf T})L_F^{\mathsf T},\qquad
 Z=T^1+L_E(Q-E_*T^1).
\]
The second repair preserves the first by aggregate compatibility. More precisely the double-weighted residual satisfies
\[
 E_*(P-T^0F_*^{\mathsf T})
     =-E_{\mathcal R}(B_{\mathcal R,o}^{\rm new}-B_{\mathcal R,o})F_o^{\mathsf T}
     =E_o D F_o^{\mathsf T},
\]
where \(E_{\mathcal R}\) lists all the actual reserved-row types, repeated with their multiplicities. The first equality sums the remaining row-target discrepancies. The second uses exact preservation of every ordinary column score after filling its strip. This matrix already has maximum entry at most \(b_2\) by the original bulk rounding. Expanding \(Z\) consequently gives
\[
                 \|Z-T^0\|_{\max}\le 2\lambda s\beta+\lambda^2 b_2
                                       =O(s\lambda k+\lambda^2k^2).
\]
Round \(Z\) entrywise to adjacent integers with its conditional mean unchanged, and call the raw error \(D_2\). Take the final totals to be
\[
       T=Z+(I-L_EE_*)D_2(I-F_*^{\mathsf T}L_F^{\mathsf T}).
\]
Starting at the raw integer array, the right multiplication in the error first repairs each row by \(L_F\) applied to a residual in \(\Lambda_k\). The subsequent left repair applies \(L_E\) to integer column residuals in \(\Lambda_k\). Thus \(T\) is integral and satisfies both targets. The change from \(Z\) is at most \((1+\lambda m_E)(1+\lambda m_F)=O(\lambda^2k^2)\) per entry.

In each reserved row group choose its integer degree in every reserved column group for every individual row. Begin with the original fractional row degrees. Add \(L_F\) times their individual score residuals, a change at most \(\lambda\beta\) per entry. In row group \(e\) spread the remaining discrepancy in each column type uniformly across its \(s\) members, to make its totals \(T_{ef}\). This does not change any weighted row score since the discrepancy vector has zero \(F_*\) score. The new fractional degrees differ from the original ones by \(O(\lambda k+\lambda^2k^2/s)\) since the last change is bounded by \(\|T-T^0\|_{\max}/s+\lambda\beta\). Round the \(s\) fractional degrees for each \(f\) to adjacent integers preserving their integer total, using the unbiased two-coordinate floating rule. The raw row score error is at most \(m_F\) per coordinate. Repair every row with \(L_F\) applied to its residual in \(\Lambda_k\). These last corrections preserve all column totals, since the raw degree errors already sum to zero down each column and the inverse is linear. The resulting integer degrees still differ from the original ones by \(O(\lambda k+\lambda^2k^2/s)\). Do the same for the reserved column degrees by transposition. In each reserved rectangle the two totals coincide at \(T_{ef}\).

In such a rectangle let \(u_i\) and \(v_j\) denote the required changes in its original row and column degrees and \(w=\sum_i u_i=\sum_jv_j\). Add \(u_i/s+v_j/s-w/s^2\) to each fractional entry. This makes the prescribed integer degrees and moves every bit by \(O(\lambda k/s+\lambda^2k^2/s^2)<\sigma\). The resulting fractional array has a binary rounding with these degrees and its original conditional mean. Indeed every vertex touching a fractional edge in its bipartite graph touches at least two. Float with alternating signs around an even cycle until a new edge is integral, using the unbiased endpoint probabilities.

All repairs before the last rounding are affine in previous arrays and unbiased rounding errors. At zero errors each of the prescribed fractional arrays is its original value. Conditional expectations at each floating step and linearity at the intervening repairs therefore give mean exactly \(B\) for the entire binary matrix. Restoring signs and the dephasing gives the original mean \(X\).

## A continuous martingale and full support

The preceding finite algorithm determines a probability law on fully signed completions. To realize it as a continuous bounded martingale, partition the real line into intervals of its respective masses for a standard normal variable, and let \(Z=f(W_1)\) give the corresponding endpoint for a scalar Brownian motion \(W\). Set \(M_t=\mathbb E[Z\mid W_t]\), \(0\le t<1\), and \(M_1=Z\). The Gaussian heat kernel gives continuous paths before \(1\), and almost surely \(W_1\) is not a partition boundary, so the path extends continuously to \(1\). Every point lies in the sign cube and satisfies the fixed linear scores. The signed endpoint can have operator norm greater than \(\sqrt n\).

The law can give positive mass to every compatible sign square without enumerating them. Propose all free signs by independent fair coins. If the proposed square \(Y\) fails the prescriptions, use the original rounding at \(X\). If it satisfies them, output \(Y\) with probability \(p\), and otherwise use the rounding at \(X'=(X-pY)/(1-p)\). The input \(X'\) satisfies all the linear constraints, and its free entries retain at least half the original slack by taking \(p\) a sufficiently small fixed multiple of \(\sigma\). Use \(s\ge 2C\lambda k/\sigma\) to accommodate the smaller slack. Every conditional branch has mean \(X\). Every compatible sign square has mass at least \(p\,2^{-hw}\), where \(h,w\) are the dimensions of the free rectangle. This full-support assertion distinguishes the ability to reach a completion, if one exists, from a bound on the failed-pair probability.
