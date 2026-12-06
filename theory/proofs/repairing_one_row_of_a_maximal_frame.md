# Releasing one row of a maximal frame

Fix $\alpha>0$. At every sufficiently large $N\equiv2\bmod4$ there is a fourth-root frame of height
\[
                      L=N/2-O_\alpha(N/(\log N)^\alpha)
\]
whose real expansion is inclusion-maximal at width $2N$. Release **any one** of its complex rows. Two independently selectable complex rows can take its place, raising the height to $L+1$. Each of the two families contains at least $\exp(c_\alpha N/(\log N)^{2\alpha})$ choices, distinct up to phase. In real coordinates one may instead release just one sign row and put two orthogonal sign rows in its place. The initial frame and the replacement families are constructed together.

An earlier construction uses two donor panels and switches whole tensor slices to add rows while keeping the original frame. Here we require the original frame to be inclusion-maximal and arrange the switches so that releasing any one row admits two independent replacements. The two constructions can use the same donor matrices. [Earlier two-panel construction and donor recipes](quaternary_fiber_replacements.md#an-explicit-exponent-for-every-odd-index)

The two new rows agree on their entire left panel. Their right panels supply the negative inner product required to cancel that agreement. Switching a whole slice between perpendicular donor rows changes this inner product by the length of that slice. Two relatively prime slice lengths after division by two let us reach the prescribed target exactly.

## Choosing the panel widths

Write $T=(\log N)^\alpha$. Take $u$ to be the least power of three at least $16T$ and $w$ the least power of two at least $16T$. Thus $u,w\asymp T$ and $\gcd(u,w)=1$. Let $U=U(N)$ be a dyadic integer such that every positive multiple of $U$ through $N$ admits a real Hadamard matrix. We can take $U=(\log N)^{o(1)}$ by the [uniform dyadic theorem](friable_packet_orders.md#exact-orders-for-every-odd-part).

Set $K=16uwU$. We choose $L$ in
\[
                  N/2-2N/T\ \le L\le\ N/2-N/T ,
\]
with $L\equiv N\bmod K$, and with a full fourth-root Hadamard matrix of order $L$. If $3\nmid 2N-1$, choose a prime $p\equiv2N-1\bmod 2K$ in the corresponding interval for $2L-1$ and set $L=(p+1)/2$. Here $p\equiv3\bmod8$. The projective Paley matrix of order $p+1$ commutes with the signed quarter-turn induced by $(x,y)\mapsto(-y,x)$, so pairing gives the required fourth-root matrix. If $3\mid2N-1$, then $3\nmid N-1$. Choose a prime $p\equiv N-1\bmod K$ in the interval for $L-1$, and set $L=p+1$. In this case $p\equiv1\bmod4$ and the symmetric Paley conference matrix $C_p$ gives $C_p+iI$ of Gram $(p+1)I$. In each case the chosen class is coprime to its modulus, whose only possible prime factors are two and three. Both intervals have length comparable to $N/T$, and both moduli are bounded by a fixed power of $\log N$. The prime number theorem in these progressions in intervals of length at least $x^{3/4}$ supplies the prime for all sufficiently large $N$. [Paley pairing](quaternion_scalar_group_frames.md#a-full-terminal-frame-from-paley) · [Paley constructions](https://doi.org/10.1002/sapm1933121311) · [Alweiss and Luo, introduction, immediately after (1.2)](https://arxiv.org/pdf/1707.05437#page=2)

Put $R=N-L=4uwc$. Then $4U\mid c$ and there is a real Hadamard matrix of order $c$, for example $H_4\otimes H_{c/4}$. Also $L\equiv2\bmod4$ and
\[
                             2N/T\le R-L\le4N/T .                  \tag{1}
\]

We need fourth-root Hadamard matrices $A,B,C$ of orders $2u,2w,c$, respectively. For $B$ take the real Walsh matrix and for $C$ take the real matrix just constructed. For $A$ use Spence's order-$4\cdot3^s$ construction with $3^s=u$. We record why it can be paired. Choose the initial skew conference matrix of order four to be left multiplication by $-i-j-k$ in the real quaternion basis. Its first row is positive off the diagonal, and it commutes with the right quarter-turn given by multiplication by $i$. Spence builds the two coefficient matrices at the first stage from this conference matrix and $I_4$ tensored with real $3$-squares. Every subsequent stage takes sums of the preceding coefficients tensored with real matrices of order three. The original right quarter-turn tensored with the identity therefore commutes with the real sign Hadamard matrix at every stage. In an oriented pair basis its blocks are multiplication by $a+ib$, $a,b\in\{\pm1\}$. Dividing these complex entries by $1+i$ gives fourth roots and halves the real Gram scale. At $s=0$ use the initial order-four Paley matrix. [Spence, Theorem 6 and its preceding recurrence](https://doi.org/10.1017/S1446788700020255) · [Real and complex pairing](quaternary_sources_at_odd_indices.md#cohns-doubling-map-and-its-inverse)

## Constructing the maximal frame

Use the full tensor product $A\otimes B\otimes C$ on the right. Reserve two distinct row labels $a_0,a_1$ of $A$ and two distinct row labels $b_0,b_1$ of $B$. Choose the $L$ native right rows only among labels whose first index avoids $a_0,a_1$ and whose second avoids $b_0,b_1$. At most $R/u+R/w$ row labels are excluded. This is smaller than $R-L$ by (1). For every available pair of first and second labels, partition the $c$ choices of the third label into pairs. Select $L/2$ complete pairs. Attach these $L$ sign or fourth-root words to the $L$ rows of the left Hadamard matrix of order $L$ in any bijection. The resulting Gram is $NI_L$.

The real expansion replaces $z$ by the real matrix of multiplication by $(1+i)z$. If $z=i^e$, the first physical column of its two-row block has product $(-1)^e$ and the second has the opposite product. The two selected rows of each third-label pair have exactly the same exponents modulo two, because $C$ is real. The entire real right panel therefore has constant column product $+1$. The real left panel is a square Hadamard matrix of order $2L$, and any two columns differ at the even number $L$ of positions. Its column product is constant too. If the two panel products differ, multiply the right portion of one selected complex row by $i$. This reverses the product on every right column and preserves the orthogonality of its right rows. The real frame now has a constant product of its $2L$ rows at length $2N\equiv4\bmod8$. The [even-subset obstruction](group_scores_mod_eight.md#physical-sign-rows-and-maximal-native-frames) proves maximality even for an unrestricted real sign row.

## Two independently selectable rows

Fix any one original row with left portion $f$. Both replacements will have the same left portion $f$. Use physical complex columns $(a,b,j)$ on the right and choose any fixed third row label $j_0$. Start the two right portions at $p$ and $-p$, where
\[
                       p(a,b,j)=A(a_0,a)B(b_0,b)C(j_0,j).
\]
Partition the $c$ column positions $j$ into four equal sets $U_A,V_A,U_B,V_B$. On a selected pair $(b,j)$ with $j\in U_A$, the positive row uses $A(a_1,a)$ in place of $A(a_0,a)$ for *all* $a$. Its negative partner can make that switch only for $j\in V_A$. Analogously the positive row may replace $B(b_0,b)$ by $B(b_1,b)$ for selected pairs $(a,j)$ with $j\in U_B$, and its partner may do so for $j\in V_B$. All entries remain fourth roots. Against any original right row, an $A$ switch contributes zero after summing over $a$, since both allowed labels of $A$ are perpendicular to its label there. A $B$ switch likewise contributes zero after summing over $b$. The baseline is perpendicular to every original right row as well. Thus every candidate is perpendicular on the right to all the original right words, including the one being released.

Choose nonnegative counts $x,y$ with $ux+wy=(R-L)/2$. In fact choose $0\le y<u$ by its residue modulo $u$ and solve for $x$. The target has size comparable to $N/T$ whereas $uw=O(T^2)$, so $x\asymp N/T^2$ and is positive for large $N$. Split $x=x_1+x_2$ as evenly as possible and do the same for $y=y_1+y_2$. The positive row makes $x_1,y_1$ switches of the respective types and the negative row makes $x_2,y_2$. Each $A$ quarter has $(2w)c/4=R/(8u)$ available slices; each $B$ quarter has $R/(8w)$. Both capacities exceed the prescribed counts for large $N$.

Before switching, the right inner product is $-R$. On any switched slice precisely one of the two candidate rows changes. Its former inner product on that slice was $-2u$ or $-2w$ and the new one is zero by complex orthogonality on that axis. Hence the final right inner product is exactly
\[
                              -R+2ux+2wy=-L.
\]
Adding the left contribution $\langle f,f\rangle=L$ gives zero. Both replacements are perpendicular to the other $L-1$ original rows, whose left rows are perpendicular to $f$. Each partner can choose its switch locations independently of the other. Distinct $A$ masks give distinct rows, since $A(a_0,\cdot)$ and $A(a_1,\cdot)$ differ somewhere and the left word fixes the global phase. Even keeping the $B$ choices fixed, the number of words per family is at least $\binom{R/(8u)}{x_i}$. Here $x_i\gg_\alpha N/T^2$ and the ratio of capacity to $x_i$ grows proportionally to $T$. The elementary bound $\binom{t}{s}\ge(t/s)^s$ proves the asserted size.

Finally, either replacement has complex inner product $L$ with the old row, since their right portions are perpendicular. This number is real. In the two-row real expansions the cross Gram with the old row is $2L I_2$. Thus one can retain the second real position of the old row and replace its first position by the first real positions of both replacements. The analogous choice works on releasing only its second position.

The [integer replay](../tests/test_repairing_one_row_of_a_maximal_frame.py) checks both Paley branches, the compressed Spence factor, the maximal original product, and all cross choices from independently varied masks. It verifies both the complex one-to-two exchange and the single-real-row exchange at the same widths.

## Releasing several rows after the frame has been fixed

Fix \(0<\beta<\eta\) with \(2\eta+\beta<13/30\). For all sufficiently large \(N\equiv2\bmod4\), the maximal starting frame can be chosen with
\[
 L=N/2-\Theta(N^{1-\beta}),\qquad k=\Theta(N^{\eta-\beta}).
\]
After seeing the frame, choose any \(t\le k\) different original complex rows. Each can be replaced by two rows, giving height \(L+t\). Each of the \(2t\) positions has at least \(\exp(cN^{1-\eta-\beta}\log N)\) choices, and **every** joint choice works. The next original row to release can depend on all the choices already made. The constants may depend on \(\eta,\beta\).

In particular \(\eta=21/100,\ \beta=1/100\) gives \(k\gg N^{1/5}\), with at least \(\exp(cN^{39/50}\log N)\) choices per position. More generally the exponent in the number of releases can exceed any prescribed \(\gamma<13/60\), by choosing \(\gamma<\eta<13/60\) and then taking \(\beta>0\) sufficiently small. The resulting \(L+k\) remains below \(N/2\).

For the donor sizes, use the polynomial-width version of the two-panel split. In the notation of this note it gives \(N=L+R\), a fourth-root Hadamard matrix of order \(L\), and
\[
 d=R-L\asymp N^{1-\beta},\qquad
 R=(2u)(2w)c,\qquad u=3^s\asymp N^\eta,\quad w=2^j\asymp N^\eta .
\]
The remaining factor \(c\) is a real Hadamard order divisible by four. Indeed, the progression modulus for \(R\) contains \(4uwQ\), where \(Q\) is a dyadic Hadamard divisor divisible by eight. The cited panel split proves existence at each prescribed width under exactly the displayed strict exponent inequality. Its prime-distribution input is the smooth-modulus case of Chen, Gupta and Li's Corollary 1.4, for moduli supported on two and three. [Panel sizes and the progression argument](quaternary_fiber_replacements.md#an-explicit-exponent-for-every-odd-index) · [Chen, Gupta and Li](https://arxiv.org/html/2507.08296v2#S1)

Within \(A\) reserve \(k\) disjoint pairs of row labels. Do the same within \(B\). We may take
\[
              k=\left\lfloor\frac{d}{2(R/u+R/w)}\right\rfloor .
\]
This is \(\Theta(N^{\eta-\beta})\), hence smaller than either \(u\) or \(w\) for large \(N\). Avoid all these labels when selecting the native right words. At most \(k(R/u+R/w)\le d/2\) words are excluded. The others still come in entire groups of \(c\) third labels, so we can select \(L/2\) complete pairs as before. Aligning the two panel products again gives a maximal real expansion. None of these steps chooses which original rows to release.

Assign the next released row to an unused pair in each factor. In that position carry out the single-row construction with those two reserved pairs, using the same four quarters of the \(j\)-columns for every position. For two different positions, on \(U_A\cup V_A\) fix \(b,j\) and sum over \(a\). Each selected word in the first position uses one of its own two \(A\)-labels throughout this slice. The other word uses a label from its disjoint pair. Their slice inner product is zero. On \(U_B\cup V_B\), fix \(a,j\) and sum over \(b\) using the two disjoint \(B\)-pairs instead. Thus all right words from distinct positions are orthogonal to one another for arbitrary choices within those positions. The left words from distinct released rows are orthogonal too. Every original right word avoids all reserved labels, so the argument works with any of the \(L\) original rows as the first release and any of the remaining original rows at every subsequent step.

The single-position count also holds with the enlarged factors. Take \(0\le y<u\) with \(wy\equiv d/2\bmod u\), and set \(x=(d/2-wy)/u\). Since \(uw=o(d)\), we have \(x\asymp N^{1-\beta-\eta}\). The two counts \(x_i\) obtained by splitting \(x\) evenly each satisfy \(x_i\asymp x\). The \(A\)-quarter capacity \(R/(8u)\) exceeds either count by a factor comparable to \(N^\beta\). The \(B\)-quarter has capacity \(R/(8w)\gg u\), enough for either share of \(y\). Choosing the \(A\)-slices arbitrarily now gives the claimed logarithm of the number of candidates in each position.

The same construction works for an arbitrary set of individual real sign rows meeting at most \(k\) of the original complex row pairs. At each touched pair release one or both real positions. Insert the matching real position of each of its two complex replacements for each released sign row. The old-to-new cross Gram \(2L I_2\) preserves the opposite old position when it is retained. If both are released, the two new positions of each one complex replacement use its same chosen complex word. A release of \(s\) real sign rows therefore raises the real height by \(s\).

### What a continuation needs from the left panel

Suppose a frame at this width reaches height \(N-s\), and keep the left panel width \(L\). Its heads lying outside the \(L\) original donor row lines must span at least \(L-s\) dimensions. To see this, normalize the donor rows to an orthonormal basis and let \(m_i\) count the heads on its \(i\)-th line. A fourth-root head on that line has squared norm \(L\). The head contribution in that direction is therefore \(Lm_i\le N\) by Bessel's inequality applied to the full rows. Since \(2L<N<3L\), every \(m_i\le2\). Complete the \(N-s\) perpendicular full rows over the complex numbers to a square matrix of Gram \(NI\). Restricting its column Gram to the first \(L\) columns and removing the donor-line contributions leaves, in the chosen basis,
\[
                    NI-L\,\operatorname{diag}(m_i)\ \ge\ (N-2L)I>0 .
\]
The heads off the donor lines, together with the heads of the \(s\) abstract completion rows, must span that positive definite matrix's full range. The latter contribute at most \(s\) dimensions. In particular, a square fourth-root matrix would require \(L\) linearly independent heads outside the original lines. The trade here keeps every head on those lines. [Related rank bound for the earlier two-panel construction](quaternary_fiber_replacements.md#space-for-the-replacements-and-for-independent-choices)

The [two-position replay](../tests/test_repairing_one_row_of_a_maximal_frame.py) uses real widths 876 and 892. It checks all cross-position inner products of four independently varied families, a second release chosen from two different old rows, and simultaneous releases of one or both real positions of a complex row.
