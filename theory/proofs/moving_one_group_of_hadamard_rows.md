# A maximal Hadamard frame with a choice of local repairs

Write \(N=2m\), with \(m\) odd. The entries of our rows are fourth roots of unity. We construct a frame whose real expansion at width \(2N\) admits no further sign row. Its complex rows are partitioned into packets of size \(\ell\). Choose **any one packet after the frame is fixed**. One can replace its \(\ell\) rows by \(\ell+1\) perpendicular rows, leaving every entry of every other row untouched. The first \(\ell\) replacements are prescribed once the packet is named. The last has at least \(\exp(c\sqrt N)\) distinct choices up to phase.

* Fix \(0<\epsilon\le1/4\). At every sufficiently large admissible width the initial height can be at least \((1/2-\epsilon)N\), with \(\ell=O(1/\epsilon)\). In any interval of length \(H\), all but \(O_{\epsilon,E}(H/(\log H)^E)\) admissible widths have the stronger initial height \((1-\epsilon)N\), for every fixed \(E>0\). The same bound on packet size holds there.
* One may instead set \(\epsilon=(\log N)^{-A}\) in the every-width assertion or \(\epsilon=(\log H)^{-A}\) in the interval assertion, for any fixed \(A>0\). The constants may then depend on the exponents.

The placement of the donor rows determines whether the frame can grow. Both heights here occur at the **same** width, with the same donor, and only one donor changes its location. The exchange raises the height by one. Further gains require another compatible row.

## Which pairs of groups to occupy

We use the [paired bulk](quaternary_scalar_group_frames.md#transferring-a-rectangular-quaternary-frame) at real width \(n=2N=\ell G+M\). Its \(G=gh\) real groups are paired by a signed quarter-turn on the coarse index. The input consists of \(s\) complex rows of width \(M/2\), where \(s\) is even and positive. Suppose its expansion \(F\) has constant column product. A full donor at this width has that property, since any two columns of its real Hadamard expansion differ in the even number \(M/2\) of positions. The argument also works with the rectangular donors constructed below.

Write \(B\) for the action of the physical bulk on group-constant vectors. The [one-row construction](quaternary_scalar_group_extra_row.md#making-the-exceptional-score-exactly-m4) supplies a group sign word \(y\). One distinguished pair above the spatial point at infinity has score magnitudes \((M-2,2)\) in \(By\). Call a pair ordinary if both magnitudes are two. The construction also supplies alternative words with the same scores on one common ordinary set and on the distinguished pair.

For each coarse pair \(i,Ji\) and nonzero finite spatial sites \(x,-x\), use the four group labels
\[
                       (i,x),(Ji,x),(i,-x),(Ji,-x).
\]
Here \(Ji\) denotes the unsigned partner label. Before orienting rows, their sum in each column of \(B\) is zero modulo four. Indeed their alternating sum is zero modulo four, and changing the two minus signs adds twice the sum of two odd entries. These rectangles are disjoint. There are \(g(h-2)/4\) of them. If the common set has at most \(e\) exceptional real labels before closing under pair and rectangle partners, at most \(e\) rectangles meet those labels. We shall have
\[
                        g(h-2)-4e\ \ge\ M\ \ge\ 2s .                 \tag{1}
\]
Choose \(s/2\) entirely ordinary rectangles. Together they supply exactly \(s\) pairs, and the distinguished pair is still vacant. The physical sum of all \(\ell\) descendants of any real group, on a fixed bulk column, equals the corresponding entry of \(B\). This follows by summing the bulk along the group, or using its invariant subspace of group constants. Thus all occupied bulk columns have constant product. Changes of row orientation affect that product by a common sign. [Rectangle identity and physical sums](group_scores_mod_eight.md#a-relation-between-four-group-scores)

Assign one donor pair to each occupied pair and fix a single physical donor column \(k\). Use signed row bases for the quarter-turn on each group and donor. The four rotations of a pair act transitively on \((\pm1,\pm1)\). Rotate each donor pair so that its column \(k\), multiplied by two, is exactly its oriented ordinary score pair in \(By\). Denote the resulting donor by \(F'\). Its column product is still constant, since each such rotation permutes two rows and changes signs of whole rows. Every group has \(\ell\) descendants with the same appended donor row. There are \(K=2s\ell\) real rows. Their column products are constant separately in the bulk and in the tail.

## Why the two products agree in this particular orientation

We cannot choose another phase just to make the products agree, since this would change the ordinary scores. To see that we already have the correct orientation, choose any one physical donor row \(p\), put \(a=F'_{pk}\), and form
\[
            z_p=a F'_{p,:}-2e_k,\qquad F'z_p^{\mathsf T}=Ma e_p-2F'_{:,k}.
\]
The vector \(z_p\) is a sign word. Test the native rows against the sign word made from \(y\) repeated in each group, followed by \(z_p\). The score is zero except on the \(\ell\) descendants of \(p\), where it is \(Ma\). Multiply columns by this test word, and let \(b_i\) be the negative-entry set of native row \(i\). This operation preserves the column products since \(K\) is even. Every \(|b_i|\) is even and
\[
                  \sum_i |b_i|/2 = Kn/4-\ell Ma/4 \equiv 1\pmod 2,
\]
since \(n,M\equiv4\pmod8\) and \(\ell\) is odd. Distinct rows are perpendicular, so \(|b_i\cap b_j|=(|b_i|+|b_j|-n/2)/2\). For the binary sum \(b\) of their indicators this gives
\[
    b\cdot b_i \equiv \sum_j |b_j|/2+(K-2)|b_i|/2-(K-1)n/4
                     \equiv 0\pmod 2 .
\]
On the tail alone each dephased row has odd negative weight, because each entry of \(F'z_p^{\mathsf T}\) is two modulo four and \(4\mid M\). The bulk weight is odd as well. If the two constant column products differed, \(b\) would be the indicator of one panel, giving \(b\cdot b_i=1\). The products therefore agree.

This certifies maximality even over unrestricted real signs. If one more sign row existed, dephase it to all ones. Each old negative set would have even size \(n/2\), and each pair would meet in the odd size \(n/4\). The sum of all their indicators would then have dot product one with each constituent set, although the constant column product makes this indicator sum constant. [Even-subset obstruction](group_scores_mod_eight.md#physical-sign-rows-and-maximal-native-frames)

## Moving whichever packet is released

Choose the row pair of \(F'\) whose packet is to be released, and denote its two entries in column \(k\) by \(a,b\). If the first row is used for \(p\), its pair of tail scores is \(((M-2)a,-2b)\). If the second is used, the scores are \((-2a,(M-2)b)\). After a quarter-turn brings the large coordinate first in the latter case, the two possible signs of the ratio of small to large coordinate are opposite. A half-turn supplies either overall sign. Thus one choice of \(p\) and one rotation give the negative of the distinguished bulk score pair, including when its large coordinate comes second.

Move this donor pair to the distinguished group pair with that rotation. On all the other pairs the same tail \(z_p\) still gives exactly the negative bulk scores. Distinct occupied groups carrying perpendicular donor rows again produce an orthogonal native frame. The repeated \(y\) followed by \(z_p\) is now perpendicular to all of it. Its signed quarter-turn provides its partner, giving the extra quaternary row. The argument uses the same initial frame for every choice of the released pair. All alternatives for \(y\) with the prescribed common scores work. After the packet is chosen the \(\ell\) prescribed new rows and any one alternative are mutually perpendicular with every retained row. Thus the additional position needs no rejection sampling.

There is an explicit limit to using the same bulk word for two gains. Two perpendicular real sign rows at width \(n\) differ in exactly \(n/2\) entries. Even if their donor tails differ everywhere, they must differ in at least \(n/2-M\) bulk signs. The alternatives obtained by permuting the negative contributions below differ in only \(O(\ell d)=o(n)\) bulk signs. Once one of these rows has been added, another row from the same collection cannot supply a second gain.

## Heights and sizes of the exchange

We give the parameter details since both the size of the packet and the statement about *every* long interval depend on them. First we need rectangular donors of even complex height whose real column product is constant.

At every sufficiently large real width \(v\equiv4\pmod8\) the [two-panel maximal frame](repairing_one_row_of_a_maximal_frame.md#constructing-the-maximal-frame) has even complex height at least \((v/2)(1/2-O_D((\log v)^{-D}))\) for any fixed \(D\). For almost all such \(v\) in a dyadic interval we have even height \((v/2)(1-O_D((\log v)^{-D}))\) with the same constant-product property: take the full Paley donor in the [dyadic grouped theorem](quaternary_scalar_group_frames.md#the-terminal-paley-width). Its parameters have \(G-M\ge2g\) for large widths. Place all its pairs on full rectangles disjoint from zero and infinity. The bulk has constant column product, and one rotation of a donor pair aligns its constant tail product. The complex height remains even. The exceptional count can save any fixed power of the logarithm.

This last conclusion holds uniformly in translated intervals. In the [residue-preserving transfer](scalar_group_uniform_intervals.md#a-smaller-order-in-the-prescribed-residue-class) at a large scale \(y=v/Q\) the parameters satisfy \(G-M\ge2g\), uniformly in dyadic \(Q\). Indeed \((G-M)/g=th(K_0-u_0)/g_0\gg y^{19/68}\) with the notation there. The paired design has the same parameters. If its input has even complex height \(s\le M/2\) and constant physical column product, choose \(s/2\) whole rectangles and align the products by a donor-pair rotation. This preserves the extra property throughout the transfer and multiplies height by \(\ell\), exactly as in the original height bound. Mark the same small terminal widths and dyadic exceptional widths as in the [translated-interval proof](quaternary_scalar_group_frames.md#intervals-arbitrarily-far-from-the-origin), using the constant-product dyadic donors just described. In an interval of length \(H'\), the exception count is \(O_{D,E}(H'/(\log H')^E)\) and the fractional height loss is \(O_D((\log H')^{-D})\).

For the final transfer write \(L=\log H\) in the interval theorem and \(L=\log N\) pointwise. Choose the dyadic \(t=\ell+1\) between \(C/\epsilon\) and \(2C/\epsilon\), with a sufficiently large absolute \(C\). Fix \(j>2A+6\) when the tolerance shrinks and take \(j=8\) for fixed tolerance. On a real width cell \([X,X+X/(4L^j)]\), \(X\ge\sqrt H\) in the interval case, take powers of two
\[
       g\asymp\sqrt X L^{4j+10},\qquad f\asymp L^{j+2},
       \qquad K_0=\lfloor g/L^j\rfloor .
\]
Pointwise take \(X=2N\). Choose the same Paley width \(h\) throughout the cell, just below \(X/[t(g-K_0)]\), as in the [one-row parameter choice](quaternary_scalar_group_extra_row.md#choosing-parameters-at-a-given-width). A prime within \(O(h^{3/4})\) suffices since \(h\) grows as a positive power of \(X\) and \(L=O(\log X)\). Then \(d=tgh-n\asymp X/L^j\), \(G=gh\asymp X/t\), and \(M=n-\ell G=G-d\). Adjust the design weights \(a,b,c\) as in that proof so \(f\mid b\) and \(c\asymp fth\). This uses only the parity of \(th/4-1\) and the inequality \(c=o(g/L^j)\).

Here is the check when \(t\) stays fixed. The exceptional-label bound before closing under rectangles is
\[
                e\le G/f+g+2cfh+(b+c)h.
\]
The first three terms are \(o(d)\), and the exact identity \((b+c)h=(d+4c)/t\) gives \(e\le d/t+o(d)\). Hence (1) holds. The errors \(tfh\sqrt{g/f}+tf^2h\) in setting the distinguished scores are also \(o(d)\), and \(c/f\to\infty\). In each of the two score directions at most \(2(b/f+c)\) coarse labels are noncommon in total. The constant-label capacity in each direction is therefore at least \(G/2-g-bh-cfh\ge M/2+d(1/2-1/t)-o(d)\). This exceeds both required projections \((M\pm4)/2+o(d)\) by a fixed multiple of \(d\), also at fixed \(t\). The integer interpolation and the final sign flip in the [extra-row proof](quaternary_scalar_group_extra_row.md#localizing-the-group-scores) therefore apply. After covering the target there are \(\asymp d/(fh)\) negative contributions that can be permuted among \(\asymp G/(fh)\) constant labels, keeping the same ordinary scores and the peak. This gives at least \(\exp(c_0(d/(fh))\log(G/d))\ge\exp(c_1\sqrt N)\) alternatives for large widths. The unchanged tail fixes the overall phase.

The relative height is the donor's height fraction multiplied by
\[
                    \ell M/n=(1-1/t)(1-\ell d/n).
\]
Since \(t\asymp1/\epsilon\) and \(t^2=o(L^j)\), the loss at this step is at most \(\epsilon/2\) for large widths by our choice of \(C\). The pointwise donor height at \(M\asymp X/t\) gives the first assertion. For the interval assertion discard widths below \(\sqrt H\) and cells clipped to length below \(\sqrt H\). There are \(O(1+L^j\log(2H))\) cells, since the ratio of the extreme remaining widths is \(O(1+\sqrt H)\). These discards fit the claimed exception bound. On each remaining cell the map \(n\mapsto M=n-\ell gh\) is a fixed translation preserving the class \(4\bmod8\). Apply the uniform constant-product donor estimate above with \(D>A+2\) (or \(D=2\) for fixed tolerance) and sum the exceptional counts. The interval lengths and their translates have identical lengths and logarithms comparable to \(\log H\). This proves both height assertions.

At complex width 106, a single maximal frame has 30 rows organized into ten packets of three. The [integer replay](../tests/test_moving_one_group_of_hadamard_rows.py) performs each of the ten exchanges separately on the original frame. It checks the untouched rows, the constant product and every entry of the taller Gram on both the complex and real sides.

## Amplifying a gain while keeping the common rows

A grouped transfer can also magnify a successful exchange. Suppose two input frames of the same width share all but at most \(q\) rows of the shorter frame and the taller one has \(b>0\) more rows. Assume that the shorter frame has positive even complex height and constant column product in real coordinates. In a residue-preserving transfer, first lift the shorter frame on full rectangles as above, aligning its panel products. The new shorter frame is inclusion-maximal. For the taller frame give each shared donor exactly the label and orientation it already has. Give the remaining donors distinct unoccupied labels in this assignment. There is room since even the taller frame has at most \(M/2\le G/2\) rows. Both output Grams are exact. The difference in heights becomes \(\ell b\) and at most \(\ell q\) old rows are absent. The shorter output again has even complex height and constant column product, so the same comparison can be repeated. One chooses the taller lift after fixing the maximal frame, even if several different exchanges are available at the input.

Two consequences concern the number of rows gained in a single replacement of a larger set. Fix \(0<\epsilon\le1/4\).

* At every sufficiently large width there is an inclusion-maximal frame of height at least \((1/2-\epsilon)N\) and another frame at that width taller by \(P\ge c_\epsilon N\). They share all but at most \(C P/\epsilon\) rows of the maximal frame.
* For every fixed \(0<\beta<1\) and \(E>0\), outside \(O_{\epsilon,\beta,E}(H/(\log H)^E)\) admissible widths in every interval of length \(H\), the maximal frame can have height at least \((1-\epsilon)N\) and the taller frame gains \(P\gg_{\epsilon,\beta}N/H^\beta\) rows, with the same bound on the number replaced.

For the first statement take the real residue-preserving transfer with modulus eight and stop at the first real width \(v\le V\), with \(V\) a sufficiently large constant depending on \(\epsilon\). Its lower donor estimate gives \(v\gg V^{63/68}\) when a step was taken. All steps together lose at most \(O((V/8)^{-1/16})\) of the height fraction by the [geometric sum of losses](scalar_group_uniform_intervals.md#iteration-and-the-exceptional-classes). Choose \(V\) so this is at most \(\epsilon/3\) and so the terminal pointwise theorem applies with tolerance \(\epsilon/3\). At this terminal the gain is one and at most \(O(1/\epsilon)\) complex rows change. The product \(P\) of the multipliers satisfies \(Pv/(2N)\ge1-\epsilon/3\), giving the linear gain at the final width.

For the second statement take a dyadic \(Q\asymp H^\beta\) and stop at \(v\le QB\), now with fixed \(B=B(\epsilon)\) large enough that the total relative loss is below \(\epsilon/3\). Mark the residues of the admissible terminal widths below \(\sqrt Q\) and those in \([\sqrt Q,QB]\) where the near-full one-packet theorem with tolerance \(\epsilon/3\) fails. Dyadic summation marks \(O_{\epsilon,E}(Q/(\log Q)^{E+1})\) residues. Widths remain in the same class throughout, and each class occurs \(O(1+H/Q)\) times. At any unmarked width the terminal gain lifts to \(P\ge (1-\epsilon/3)2N/(QB)\). The separate constructions at fixed \(\epsilon\) give either a bounded exchange with a gain of one or a larger exchange with the stated gain. Replicating one terminal choice can couple its descendants. This counting argument proves their simultaneous orthogonality; it does not give a new independent choice for every descendant.

At complex width 490, the same [integer replay](../tests/test_moving_one_group_of_hadamard_rows.py) takes the width-106 exchange through one more transfer. It verifies a maximal frame of 90 rows and a taller frame of 93 with 81 rows in common.

## When pairs of columns can reveal the next row

The [adjacent-column recovery formula](quaternary_adjacent_column_completion.md) would supply a genuinely new row if the prefix Gram left two residual columns with entry \(u(D-1\pm i)\), where \(u\) is a fourth root and \(D\) is the complex deficiency. One can decide in advance whether that search is worth running here. **No grouped frame made of complete packets has such a pair**, regardless of how the native donor rows are placed or phased, in the present regime \(t,h\ge4\), \(8\mid G\), \(M\equiv4\bmod8\). This also applies to placements which already have explicit extensions.

Indeed write \(P\) for the native frame, \(K=NI-P^*P\), and \(D=N-\ell s\). The columns split into bulk and tail.

* An off-diagonal tail entry of \(K\) is a multiple of \(\ell\) in the Gaussian integers, because every donor is repeated \(\ell\) times. It cannot have a component of magnitude one.
* For columns in distinct complex bulk groups, the Gram over all bulk packets is zero off the group diagonal. At most \(\ell(G/2-s)=D-M/2\) unit terms were omitted. Their sum has modulus at most \(D-M/2\).
* For two columns of the same bulk group, restrict an occupied packet to that entire column group. Its square block is a complex linear combination of the real symmetric commuting matrices \(S,J,I\), namely the symmetric Hadamard core, the all-ones matrix and the identity. This follows entrywise from the [bulk formula](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products) and compression of a signed pair. The product of this block's conjugate transpose with itself is real, since mixed coefficients combine into twice a real part. Hence the entries of \(K\) within this column group are real in the chosen group basis.
* Fix a bulk column and a tail column. Each donor contributes a rotated sum down one packet. If both of its physical labels come from the coefficient design's \(U\) blocks in the chosen physical bulk column, the two physical sums are signs, since each relevant core column sums to minus one. Compression then gives a single fourth root. For every other group the modulus is at most \(\ell\), since the contribution is a sum of that many fourth roots. There are at most \((b+c)h\) such groups by the column weights of the other two coefficients. Thus the modulus of this entry of \(K\) is bounded by \(s+(\ell-1)(b+c)h\). Now \(D-s\ge\ell d/2\), where \(d=tG-n=t(b+c)h-4c\ge\ell(b+c)h\). Also \(b+c>0\) since \(n\equiv4\bmod8\). These inequalities place that component bound strictly below \(D-1\).

For a **full donor** the obstruction persists after many exchanges. Index the omitted bulk packets by their group pairs. For distinct physical indices in the same complex column group the original residual entry is \(M/2\) plus the cross Gram on those omitted packets, by the full column Gram of the bulk. At least \(d/2-(b+c)h\) omitted packets have both physical labels in \(U\) at this column group. Each of their blocks is a single fourth root times \(S\). Its contribution has magnitude one since \(S^{\mathsf T}S=tI-J\). Each other omitted packet contributes at most \(\ell\) in magnitude. The margin \(D-|K_{ij}|\) for a same-group pair is consequently at least
\[
       (\ell-1)\bigl(d/2-(b+c)h\bigr)
       \ \ge\ (\ell-1)(1/2-1/\ell)d\ \ge\ \ell d/9 .
\]
Distinct tail columns now have zero cross Gram. Together with the distinct-group and mixed bounds above, this gives a margin of at least \(\gamma=\min\{M/2,\ell d/9\}\) on *every* pair. Removing a native row raises the deficiency by one and increases a residual modulus by at most one. Inserting a new row lowers the margin by at most two. Thus after deleting any number of native rows and inserting \(k\) new orthogonal rows, **no adjacent pair can recover a forced row while \(2k+1<\gamma\)**. This includes repairs whose bulk entries vary inside groups. At the near-full dyadic scales of the full-donor construction, \(\ell d\asymp n/(\log n)^{\alpha+2}\) and \(M\asymp n/(\log n)^\alpha\) for its chosen exponent \(\alpha\). The obstruction there extends well beyond the first exchange.

One can also rule out looking only inside a single column group for a more general short vector. Suppose \(M>4\), \(d\) is large, and a nonzero Gaussian integer vector \(v\) is supported on that group's \(\ell\) columns. Its residual energy contains the nonnegative summand \((M/2)|\sum v_j|^2\) and a squared norm for each omitted packet. If the sum is nonzero the first term exceeds two. If the sum vanishes, each omitted all-\(U\) packet supplies \(\|Sv\|^2=t\|v\|^2\), and at least one exists by the preceding count. Thus \(v^*Kv>2\) in both cases. The [Gaussian lattice criterion](quaternary_adjacent_column_completion.md) seeks vectors of energy two. For a full native frame in this range it must use other groups or the tail.
