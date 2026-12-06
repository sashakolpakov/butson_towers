# Independently choosing blocks of Hadamard rows at successive scales

Consider a fixed frame of orthogonal sign rows of length $n$. A choice for a block specifies all the rows in that block. We ask for several such blocks for which every combination of choices extends the same fixed frame. We count labeled choices up to the sign of each row. These are statements about rectangular frames.

**Theorem.** Fix $A>0$. At every sufficiently large multiple of four $n$ there is a fixed frame of at least $n/2-O_A(n/(\log n)^A)$ real sign rows and at least $c_A\log n/\log\log n$ independently selectable additional blocks. Each block has at least $\exp(c_A n^{1/8})$ choices. The choices in a block can change actual entries of its rows with their signs normalized.

Fix also $E>0$. Uniformly for $x\ge0$, all but $O_{A,E}(H/(\log H)^E)$ multiples of four in $[x,x+H]$ have a fixed frame of at least $n(1-(\log H)^{-A})$ rows and at least $c_{A,E}\log n/\log\log n$ independent additional blocks as $H$ tends to infinity. Here each block has at least $\exp(c_{A,E}H^{1/8})$ choices.

Both statements permit a further collection of at least $c\sqrt n/(\log n)^C$ independent blocks on the same frame, with at least $c n^{1/4}$ choices in every block. The constants may depend on the fixed exponents. Retaining the first row of each of these blocks gives that many independently selectable *single* rows. Different alternatives in one of these single-row families have nonzero inner product.

One can also have at least $c_K n/(\log n)^{C_K}$ independently selectable single rows with at least $(\log n)^K$ choices each, for any fixed $K>0$. This estimate trades the number of choices in one family for the number of independent families.

At orders $n\equiv4\pmod8$, each transfer introduces one quaternion row, equivalent to four real rows. If $P$ is the product of the multipliers in the subsequent transfers, this introduction contributes four separately selectable blocks of $P$ real rows or two of $P$ quaternary rows at width $n/2$. The number of distinct introductions grows with the order. Rows within one block share a single choice. Neither height bound fills the remaining square in general.

## A column that can be reused

Use quaternion entries in $\mathcal S=\{(\pm1\pm i\pm j\pm k)/2\}$, and expand a quaternion $s$ as the sign block $2L_s$, where $L_s$ is its real matrix of left multiplication. Let the real input width be $M\equiv4\pmod8$. Fix one quaternion row, called the anchor, and a quaternion column $J$. There can be a family of possible inputs provided that the anchor and every entry of $J$ are fixed at their labeled positions and that every permitted input is a frame. Color a block in $J$ by the product of the four signs in one of its physical columns. All four columns have the same product because the signed right quaternion units permute the rows and change an even number of signs. Write $c_+,c_-$ for the two counts. Our sufficient hypothesis is

$$
                        c_+,c_-\le M/8+1.                       \tag{1}
$$

In particular every nonempty input with at most $\lfloor M/8\rfloor$ quaternion rows qualifies, at any of its columns. Higher inputs satisfying (1) retain all their rows too.

Use the [four-score construction](quaternion_scalar_group_extra_row.md#four-peak-scores) at output width $n=\ell G+M$, with $d=G-M>0$. Its balanced coarse input column has $g_0/8$ output quartets of each color, and only $O(b/f+c)=o(g_0)$ quartets meet a coefficient other than $U_0$ there. Thus one may prescribe either color for the distinguished bulk quartet. Choose it opposite the column color of the anchor at $J$. Make the first of its four raw flip summands positive and write the other three signs as $\epsilon_2,\epsilon_3,\epsilon_4$. Their product is the selected color. The physical columns of the anchor's block at $J$, normalized to have first component $+1$, give all four triples of its color. Indeed these columns are distinct up to sign by orthogonality. Hence some physical column $K$ in $J$ gives the triple $(-\epsilon_2,-\epsilon_3,-\epsilon_4)$.

Take the anchor's first expanded sign row and reverse just its entry at $K$, obtaining a word $z$. Against a nonanchor quaternion row its four real scores are $-2$ times the old row's column at $K$ times the old anchor sign there. Orthogonality makes the unflipped scores zero. Against the anchor the four scores are $(M-2,2\epsilon_2,2\epsilon_3,2\epsilon_4)$. Thus all demands are the same for every allowed input. The construction realizes this exceptional quartet and at least $G/8-o(d)$ ordinary quartets of each color. This exceeds both demands in (1). Match the ordinary quartets by signed left quaternion units and use the same matching for every input. All old rows are lifted. The [whole-quartet changes](quaternion_scalar_group_extra_row.md#two-independently-selectable-families-of-complex-rows) now give a fresh family of more than

$$
            \exp\!\left(c_0\,\frac{d}{fh}\log\frac{G}{d}\right)       \tag{2}
$$

choices after decreasing $c_0>0$ if necessary. They have fixed tail $z$ in real coordinates and are perpendicular to all lifted rows for every earlier choice. Any two of the fresh quaternion variants differ by real signs at the individual quaternion coordinates.

The matching can put a fixed left unit on a donor row. Multiply its entire lifted row on the left by the inverse. This makes the tail exactly the original quaternion row and changes only its fixed bulk orientation. The marked column in the output is the copy of $J$ in that tail. Its entries are fixed on every variant. The new counts are at most $\ell c_\pm+1$. Since $n-\ell M=M+\ell d\ge M$ and $M\gg\ell$, we have $\ell(M/8+1)+1\le n/8$ at large widths. The new input again satisfies (1). Any descendant of the fixed anchor is a fixed row and can serve as the next anchor.

## What is independent after several transfers

Take real widths $n_0=n,n_1,\ldots,n_s=v$ in descending order. The transfer from $n_{i+1}$ to $n_i$ has multiplier $\ell_i$. Put $P_0=1$ and $P_i=\prod_{j<i}\ell_j$. Starting from a static marked quaternion frame of height $r$ at width $v/4$, we obtain $P_s r$ fixed quaternion rows and $P_i$ rows from the introduction at level $i$, for each $0\le i<s$. For any tuple of choices of one quaternion variant per introduction, the complete array is a quaternion frame.

The stronger assertion about independent real or complex roles uses the form of those rows. Write $u$ for a variant at one introduction, of quaternion length $m_i=n_i/4$. Every one of its final descendants is $(B_r,u)$ with fixed $B_r$, since each later lift appends the old row verbatim. For a reference variant $u_0$ and variants $u,w$, the quaternion cross Gram entry for descendants $r,t$ is

$$
 (B_r,u)(B_t,w)^*=(B_r,u_0)(B_t,u_0)^*+uw^*-m_i.
$$

It is real because $uw^*$ is a sum of real signs. In real coordinates the corresponding $4$ by $4$ cross Gram is therefore scalar. Give each of the four positions its own choice, common to the $P_i$ descendants at that position. Rows at one position are perpendicular because they use the same variant. Rows at different positions are perpendicular because the off-diagonal entries of the scalar cross Gram vanish. Rows belonging to *different* introductions already have quaternion cross Gram zero for every pair of variants: put the two variants in the same tuple and use orthogonality of the resulting quaternion frame. This permits independent choices at all $4s$ real positions, or $2s$ positions in the [complex expansion](quaternion_scalar_group_frames.md#independent-choices-for-pairs-of-complex-rows). Distinct choices at each position remain distinct up to row sign or phase because the original variant occupies a common suffix and has a fixed nonempty tail.

## Transfer at a prescribed order and residue

Here are parameters that also preserve a specified dyadic modulus $Q$. Fix $\alpha>A+4$, put $J_0=2\alpha+2$, $D=4J_0+10$, and write $L=\log n$. Select a prime $\ell\equiv3\pmod8$ with $t=\ell+1\asymp L^\alpha$ by the prime number theorem in this fixed progression. The symmetric Paley sign matrix at order $t$ supplies the physical core and $t/4$ is odd. Choose $f$ dyadic of order $L^{J_0+2}$. Let $g$ be the least dyadic integer meeting both lower bounds $g\ge Q$ and $g\ge\sqrt n L^D$. Thus $Q\mid g$. For $Q=1$ all estimates below hold for large $n$. For $Q$ sufficiently large they hold uniformly while $n/Q>(\log Q)^B$, for a sufficiently large fixed $B=B(\alpha)$.

Put $K_0=\lfloor g/L^{J_0}\rfloor$ and $h_*=n/[t(g-K_0)]$. Fix $7/12<\theta<1$. We need $h_*^{1-\theta}\gg L^{J_0+1}$ and $h_*\gg f$. These follow from

$$
               h_* \gg \min\{(n/Q)/L^\alpha,\sqrt n/L^{D+\alpha}\}.
$$

In fact $n/Q>(\log Q)^B$ implies $n/Q\gg_B(\log n)^B$, since $\log n=\log Q+\log(n/Q)$. Choose $B$ larger than $\alpha+(J_0+3)/(1-\theta)+2$. The prime estimate in the class $3\bmod4$ gives $h=p+1\le h_*$ with $h_*-h=O(h_*^\theta)$. Then $g-n/(th)\sim K_0$, so $G=gh\sim M=n-\ell gh\sim n/t$, $d=tgh-n\asymp n/L^{J_0}$. Both $M\equiv n\bmod Q$ and $M\equiv n\bmod8$ hold. [Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6) · [Paley's construction](https://doi.org/10.1002/sapm1933121311)

Lower $\lfloor n/(th)\rfloor$ by between $f$ and $2f$ to choose the integer $a$ for which $c=(n-tah)/4$ and $b=g-a-c$ satisfy $f\mid b$. This is possible because $th/4-1$ is odd. Since $n\equiv4\bmod8$, $c$ is odd. We get $c\asymp fth$, $b\sim g/L^{J_0}$ and $b/f+c<g/f$. To check that the larger dyadic $g$ is harmless, use $h\asymp n/(tg)$, $g\ge\sqrt n L^D$, and $th\gg L^{J_0+1}$. They give

$$
 G/f,\quad g,\quad (b+c)h,\quad cfh,\quad
 tfh\sqrt{g/f},\quad tf^2 =o(d).
$$

For example $cfh/d\ll f^2 nL^{J_0}/(t g^2)$ and $tfh\sqrt{g/f}/d\ll L^{J_0}\sqrt{f/g}$. These are the errors in the [balanced column, four residues and four adjustable directions](quaternion_scalar_group_extra_row.md#a-balanced-column-in-the-dyadic-design). Hence (1) and (2) apply at every stage under consideration. We will use the two estimates

$$
    \frac{\ell M}{n}=1-O(L^{-\alpha}),\qquad
    \frac{d}{fh}\gg\frac{t g}{L^{J_0}f}\gg\sqrt n.             \tag{3}
$$

For a chain ending at $v$, its fixed height fraction is multiplied by $P_s v/n$. Its loss is at most the sum of the one-stage losses. Consecutive logarithms $x=\log n_i$ decrease by $\alpha\log x+O(1)$, so summing by comparison with $\int_{\log v}^\infty x^{-\alpha}/\log x\,dx$ gives

$$
       P_s v/n\ \ge\ 1-O_\alpha((\log v)^{1-\alpha}).           \tag{4}
$$

## Initial frames and the count of orders

First take $Q=1$ and stop at the first $v\le\sqrt n$ for the initial order $n\equiv4\bmod8$. We have $v\gg\sqrt n/(\log n)^\alpha$ and $s\gg_\alpha\log n/\log\log n$. At every introduction the current width exceeds $\sqrt n$, so (2) and (3) give at least $\exp(c n^{1/4})$ alternatives for each block.

Here is a marked frame at every sufficiently large terminal $v=4m$. Choose a power of two $U=(\log m)^{o(1)}$ such that multiples of $U$ through $2m$ are real Hadamard orders. There is a prime $p<2m-1$ within $O(m^{3/4})$ of $2m$ and congruent to $4m-1$ modulo $4U$. The residue is odd, the modulus is polylogarithmic, and the prime estimate applies just below $2m-1$. Let $a=(p+1)/4$, $b=m-a$. Then $a<m/2<b$, $U\mid b$, and $a=m/2-O(m^{3/4})$. Concatenate the full quaternion Paley matrix at width $a$ with $a$ rows of a real Hadamard matrix of order $b$ multiplied by a fixed member of $\mathcal S$. Both row Grams are scalar, so their sum is $mI_a$. Mark any row and any column. Its quaternion color counts are at most $a<m/2=v/8$, as required. Equations (3) and (4) prove the pointwise result at odd index, with four real blocks per introduction. [Uniform dyadic order theorem](friable_packet_orders.md#exact-orders-for-every-odd-part) · [Primes in progressions and short intervals, introduction, equation (1.2) and the following display](https://arxiv.org/pdf/1707.05437#page=2) · [Quaternion Paley matrix](quaternion_scalar_group_frames.md#a-full-terminal-frame-from-paley)

For a translated interval of length $H$ choose dyadic $Q\asymp H^{1/3}$. Ignore widths $n\le H^{3/4}$ at a cost of $O(H^{3/4})$. Stop when $v\le Q(\log Q)^B$. Mark the residues modulo $Q$ of positive admissible terminal widths below $\sqrt Q$ or failing the [dyadic near-full quaternion theorem with a full Paley donor](quaternion_scalar_group_extra_row.md) between $\sqrt Q$ and $Q(\log Q)^B$. With exponents $A+3,E+B+3$ in that theorem, summing dyadic intervals gives $O_{A,E}(Q/(\log Q)^{E+2})$ marked residues. Each has at most $1+H/Q$ representatives. At a good terminal choose the near-full native frame alone, before its extra row. Mark a column lying in its full Paley tail. Each color count is at most $\ell_0(M_0/8+O(\sqrt{M_0}))$ by the Paley column estimate, where $M_0$ is the real width of that tail and $\ell_0$ its multiplier. Since $v-\ell_0M_0\ge M_0\gg\ell_0\sqrt{M_0}$, this is at most $v/8$. One of its rows is the fixed anchor. The initial fixed height fraction is at least $1-(\log v)^{-A-3}$. All upper transfers preserve the residue, and (4) gives final fixed height fraction at least $1-(\log H)^{-A}$ for large $H$, allowing spare powers in the exponents. Every such chain has $\gg_\alpha\log n/\log\log n$ introductions because $\log v\le(1/3+o(1))\log H$ and $n>H^{3/4}$. At each of them the width exceeds $Q$, yielding at least $\exp(c H^{1/6})$ choices per block by (2) and (3).

Finally write a general admissible order as $n=2^k n'$ with $n'\equiv4\bmod8$. Tensor a frame at $n'$ with Walsh rows at $2^k$. Distinct Walsh labels are perpendicular for every choice of inner rows, so all blocks and fixed height fractions lift. For the pointwise assertion, if $n'\ge\sqrt n$ the odd-index bounds suffice. Otherwise let $D_0=2^{\lfloor k/2\rfloor}$ and $h=n/D_0$. The large dyadic divisor of $h$ exceeds the uniform modulus above, so a real $H_h$ exists. At width $n$ take the rows with entries

$$
                  W_{D_0}(i,j)\,\eta_i(y)\,H_h(r,y)
$$

at columns $(j,y)$, with independent sign words $\eta_i$ normalized at their first entry. Different $i$ are perpendicular by Walsh orthogonality, and within one $i$ the signs cancel from the Gram. Fix half of the $D_0$ labels and give each other label one block of $h$ rows. Here $D_0\gg n^{1/4}$, $h\ge\sqrt n$ and each block has $2^{h-1}$ choices. This completes the pointwise claim, including orders with small odd part.

For the interval assertion discard multiples of the smallest dyadic integer at least $H^{1/8}$ at cost $O(H^{7/8}+1)$. For each remaining valuation apply the odd-index estimate to $n'$ in the interval of length $H'=H/2^k\ge H^{7/8}$. The exceptional counts sum to $O_{A,E}(H/(\log H)^E)$ because $\log H'\asymp\log H$ and $\sum 2^{-k}\le2$. Use a spare power of the logarithm for the fixed height. The odd-index proof discards $n'\le(H')^{3/4}$, so $\log n'\asymp\log n$ on the surviving widths. Also $(H')^{1/6}\ge H^{7/48}>H^{1/8}$. This proves the stated bounds for all admissible orders.

There is a tradeoff between the number of variable rows and the number of choices per block. In the pointwise argument at odd index stop at the first $v\le n^\beta$ for any fixed $0<\beta<1$. The number of introductions is still $\gg_{\alpha,\beta}\log n/\log\log n$, and (3) gives $\exp(c n^{\beta/2})$ choices per block. The oldest introduction supplies $4P_{s-1}$ variable real row positions above the fixed frame. By (4) this is at least a constant times $n/[v(\log n)^\alpha]\ge n^{1-\beta}/(\log n)^\alpha$. At general admissible orders with $n'\ge\sqrt n$, repeat these rows at every Walsh label. The total is still $\gg n^{1-\beta}/(\log n)^\alpha$, and every block has at least $\exp(c n^{\beta/4})$ choices. In the case $n'<\sqrt n$ the explicit Walsh construction gives $n/2$ variable rows. Each choice changes every descendant in its block at some coordinate of the original suffix.

## Using the unmatched ordinary groups

At the outermost transfer for $n\equiv4\bmod8$, each color has at least $G/8-o(d)$ eligible ordinary group quartets, from the same list for every earlier and fresh variant. Its total demand is at most $M/8+1$ by (1). Thus at least $d/8-o(d)$ remain unused in each color. The input to this transfer has $\gg M$ *fixed* quaternion rows in both constructions: this follows from the terminal fixed height and (4) applied to the shorter chain. Some color consequently has $\gg M$ fixed nonanchor rows.

Take $k=\lfloor\sqrt n\rfloor$ and $r=\lfloor d/(64k)\rfloor$. Select $r$ of these donor rows. Give each its original assigned quaternion orbit and $k-1$ distinct unused eligible orbits of the same color, disjoint over the selected rows. Their total extra cost is at most $d/64$. Every candidate orbit matches the prescribed four scores with a fixed rotation which we absorb into its own bulk, leaving precisely the same donor row in the tail. The newly introduced family and every earlier family are compatible with every assignment because none of their ordinary targets change.

For a selected donor word $u$ of quaternion length $M/4$, write the $\ell$ descendants from candidate orbit $g$ as $(B_{g,j},u)$. For different candidate orbits $g,h$, all bulk quaternion cross Grams $B_{g,j}B_{h,l}^*$ vanish by the [bulk group Gram](quaternion_scalar_group_frames.md#transferring-a-rectangular-tail), including after the fixed rotations. The resulting full cross Gram is $uu^*=M/4$ for all $j,l$. For a common candidate orbit, the descendants already form a quaternion frame. Both comparisons give scalar real four-row cross Grams. Each donor therefore permits four independent choices among its $k$ orbits, one for each real role shared across the $\ell$ descendants. The same-role inner product for distinct orbits is $M>0$ in sign coordinates. Different donors have disjoint candidate pools and orthogonal tails, so all their rows are mutually perpendicular for arbitrary choices.

These $4r\gg\sqrt n/(\log n)^{J_0}$ new variable blocks cost $4\ell r=O(\sqrt n(\log n)^{\alpha-J_0})$ rows of the previous *fixed* count. This loss is absorbed in the asserted heights, using one spare logarithmic power for the interval estimate. All choices from previous introductions remain available on this common fixed frame.

For the dyadic lifts with $n'\ge\sqrt n$, use the candidate pools independently at all $2^k$ Walsh labels. The number of blocks is still $\gg\sqrt n/(\log n)^{J_0}$ and each has $\gg n^{1/4}$ choices. In the pointwise case $n'<\sqrt n$, use the Walsh construction above with $D_0$ the largest dyadic integer at most $\sqrt n/U(n)$, where $U(n)=(\log n)^{o(1)}$ is the uniform dyadic Hadamard modulus through $n$. Then $D_0\mid 2^k/U(n)$ and $h=n/D_0$ is a real Hadamard order. There are $\gg\sqrt n/U(n)$ free Walsh labels, enough both for the preceding large families and for these additional blocks. For alternatives at one label vary the signs $\eta_i$ only on a fixed set of $\lfloor h/4\rfloor$ columns away from the first. Every two such words have positive inner product. In the translated assertion every surviving width satisfies $2^k\ll H^{1/8}$ and $n'>(H/2^k)^{3/4}$. Consequently $n'\ge\sqrt n$ there for sufficiently large $H$.

For the last count in the theorem, at odd index give each donor $k=\lceil(\log n)^{K+1}\rceil$ possible group orbits. The same reservation provides $\gg n/(\log n)^{J_0+K+1}$ independent blocks. Changing them from fixed to variable costs $O(n/(\log n)^{J_0+K+1-\alpha})$ rows, which fits the desired fixed height. One may also split the unused ordinary quartets equally between this choice of $k$ and the preceding $\lfloor\sqrt n\rfloor$ choice, with disjoint sets of donors. At general orders with $n'\ge\sqrt n$, the same replication argument applies since $\log n'\ge(\log n)/2$. It covers all surviving orders in the translated result.

For the remaining pointwise orders, $n'<\sqrt n$ implies that the dyadic part exceeds $\sqrt n$. Choose a dyadic $L_0\asymp(\log n)^{K+A+3}$ and put $h=n/L_0$. The order $h$ remains divisible by $U(n)$ and admits a real $H_h$. At columns $(j,y)$ use the entries $H_h(i,j)\eta_i(y)W_{L_0}(r,y)$. Labels $i$ are independently selectable blocks of $L_0$ rows and there are $h$ such labels. Fix half for the common native rows. Varying a sign word only on $\lfloor L_0/4\rfloor$ specified coordinates gives more than $(\log n)^K$ pairwise nonorthogonal choices per free block for large $n$. If the preceding exponentially large families are wanted simultaneously, use the two independent factors of the dyadic part as follows. Set $D_1$ dyadic of order $n^{1/4}$ with $D_1L_0\mid 2^k/U(n)$, taking the preceding dyadic integer if needed. Write $n=L_0D_1h_1$, where $H_{h_1}$ exists. Index rows by $(i,j,r)$ at the three factors of sizes $h_1,D_1,L_0$. At a fixed $i$, the entire $D_1L_0$-row inner frame can vary without affecting any other $i$ since $H_{h_1}(i,\cdot)$ is a separate row factor. Use half of the $i$ unchanged. At a positive fraction of the remaining labels use $D_1$ blocks of $L_0$ rows as just described. At the others group the inner rows in the opposite order, giving $L_0$ blocks of $D_1$ rows each with $2^{\lfloor D_1/4\rfloor}$ choices. These account for the exponential families and the polynomial-size families simultaneously: the latter can also use the $D_1$ blocks of $L_0$ rows, whose $2^{\lfloor L_0/4\rfloor}$ choices exceed $n^{1/4}$. Reserve disjoint pools of labels for each requested count.

The real span of one family's alternatives measures a limitation of this construction. Keep one real role and one physical index. Its $k$ candidate rows $v_g=(b_g,u)$ share a sign tail of length $M$ and have Gram $(n-M)I_k+MJ_k$. Every sign row in their span has tail $u$ or $-u$. The squared norm of the projection of $(0,u)$ into the span is $kM^2/[n+(k-1)M]$, obtained by applying the inverse Gram to the $k$ inner products, all equal to $M$. Bessel's inequality therefore bounds the number of mutually perpendicular sign rows in this span by $\lfloor nk/[n+(k-1)M]\rfloor$. This is strictly less than $k$ when $k>1$. Even allowing combinations across $r$ distinct, mutually perpendicular donor families of the same size leaves a deficit. Let $P$ project onto the sum of their spans and let $T$ project onto the tail coordinates. Each individual span has $\operatorname{tr}(PT)$ contribution $kM/[n+(k-1)M]$, since its tails are multiples of the single direction $u/\sqrt M$. These traces add. Each normalized sign row has squared tail norm $M/n$, so any orthogonal set of such rows in the combined span has size at most $rnk/[n+(k-1)M]<rk$.

The [exact two-scale replay](../tests/test_quaternion_scalar_group_extra_row.py) begins with a width-five quaternion Paley frame and a row alternative fixing its anchor and marked column. At real width 404 there are three eligible group placements for that row, each carrying three descendants. Either earlier variant works at every placement. A later row has two further choices. The result has 12 fixed rows, four three-row blocks with six choices apiece, and four single rows with two choices apiece. All $6^4\,2^4=20{,}736$ labeled choices give orthogonal 28-row frames. The replay checks the registered suffixes and integer Grams, including the real cross Gram $20I_4$ for distinct group placements carrying the same donor.
