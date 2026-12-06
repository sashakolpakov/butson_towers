# Which local row choices can assemble to an orthogonal frame?

At width $N=2\bmod 4$, split the columns into even blocks. In each block a row chooses a word from a specified list and multiplies it by any fourth root of unity. We call a list of mutually perpendicular words a bank. The choices in different blocks may depend on each other and on the row. How many assembled rows can be mutually perpendicular?

With just one bank in each block, the blocks of width divisible by four make no contribution to the following bound. A pool of several banks can contribute, but real signs alone do not suffice. We give an exact binary rank test for these claims and an explicit way to escape it. At every sufficiently large width, ten fixed banks on four coordinates suffice to express a known frame of height $N/2-O(N^{21/40})$. Only one four-coordinate restriction of each row uses a nonreal bank.

## A rank calculation using the local lists

First suppose all inner products within each block's complete list belong to $2\mathbb Z[i]$, including products between different banks. Take the inner product linear in its first argument. Divide each local coordinate by the corresponding coordinate of a reference word. Write every resulting entry as $i^{a+2s}$ with $a,s\in\{0,1\}$. The mask $a_u$ records the imaginary entries of word $u$ and $p_u=\sum s\pmod2$. All masks have even weight: a sum of an even number of fourth roots belongs to $2\mathbb Z[i]$ exactly when it contains an even number of imaginary terms. This also shows that even weights after normalization suffice for divisibility of every local inner product.

For a block of width $w$, division by two and reduction modulo $1+i$ gives
\[
  K_{uv}=w/2+p_u+p_v+a_u\cdot a_v\pmod2 .
\]
Indeed, the sum of the real and imaginary parts of $i^{a+2s}$ is $(-1)^s$. In $u\bar v$ the sign bit at a site is $s_u+s_v+(1-a_u)a_v$ modulo two. Summing and using the even weight of $a_v$ gives the formula. Multiplying either word by a fourth root preserves the reduced inner product.

For each block $b$, form $Q_b=(a_u\cdot a_v)_{u,v}$ on the nonreference labels. Set $Q=\bigoplus_b Q_b$, and concatenate the $p_u$ on those same labels into $p$. The rank over $\mathbb F_2$ of the reduced Gram of **all** assembled words equals
\[
     1+\operatorname{rank}Q+\mathbf 1_{p\notin\operatorname{im}Q}.
\]
It bounds every orthogonal selection, since the reduced Gram of such a selection is the identity. To compute the rank, represent each choice by its concatenated block indicators. Their span has a basis consisting of the reference choice and each change of one label minus the reference. On this basis the form has matrix
\[
   \begin{pmatrix}1&p^T\\p&Q\end{pmatrix}.
\]
The off-diagonal blocks of $Q$ vanish because the corresponding changes have disjoint blocks. Its diagonal blocks are alternating because every mask is even. If $p=Qv$, adding the basis combination $v$ to the first vector eliminates its cross terms and preserves its diagonal, since $v^TQv=0$. Otherwise the first vector pairs nontrivially with the radical of $Q$ and adds two to the rank. The rank of each $Q_b$ is at most $w-2$: the dot product on even masks has the all-ones vector in its radical.

For a single orthogonal bank in each block the reduced Gram simply counts equal labels, modulo two, on the blocks $w=2\bmod4$. If each such bank has at most $w$ labels, pad its label set with unused symbols up to $w$. On the space of concatenated indicators all block sums are equal. For $j$ contributing blocks this space has codimension $j-1$; its radical contains the $j-1$ independent sums of an even number of whole-block indicators. Thus every frame has height at most
\[
                   B=2+\sum_{w=2\bmod4}(w-2).
\]
Here $j$ is odd, since $N=2\bmod4$. If block $b$ allows a union of $L_b$ banks, group the assembled rows by their bank choices. Each group still obeys this bound, giving $B\prod_b L_b$ even when the local scores between banks fail divisibility.

## What changing banks achieves at widths four and eight

If all words of a block are real, $Q_b=0$. This includes any number of real Walsh banks multiplied by real sign words, including bent signs. Two banks with all cross scores of absolute value two at width four also have $Q_b=0$: their reduced cross entries are all one, their within-bank entries all zero. That matrix consists of a bank indicator plus its transpose as a row-dependent and column-dependent offset, which vanishes on the single-block differences. At width eight cross scores of absolute value $\sqrt8$ have real and imaginary parts $\pm2$, and their reduced entries are all zero.

Two suitably chosen complex banks can attain $\operatorname{rank}Q_b=w-2$. Here is a construction for every $w=4\bmod8$ admitting a real Hadamard matrix. Normalize its first row and column to ones. Pair the columns, leave one pair unchanged, and in every other pair multiply both entries by $i$ precisely in rows where the signs in the pair differ. Each pair operation is a unitary map on its two columns: it fixes the $(1,1)$ direction and multiplies the $(1,-1)$ direction by $i$. Thus the resulting bank is still Hadamard and every mask is even.

Write $w=2t$. The negative-sign masks of the nonfirst real rows have Gram $I+J$ over $\mathbb F_2$: distinct rows have $w/4$ common negatives, which is odd. Its rank is $w-2$. Hence the masks span all even vectors with their first coordinate zero. The parity map on the $t-1$ selected pairs is onto. For prescribed pair parities, choose entries giving them, use the omitted pair to make the entire vector even, and keep the first coordinate zero throughout (each pair has another coordinate). The imaginary masks therefore span the indicators of the selected pairs. Modulo the all-ones vector they span the entire space of pair-constant masks for that matching. Use two matchings whose union is a cycle through every position. A mask constant on both matchings is constant on the cycle. Their two $(t-1)$-dimensional spaces are consequently disjoint in the quotient and together fill it. On this quotient the dot product is nondegenerate, giving the asserted rank.

Width eight also admits such a pair. Label Walsh columns by $0,\ldots,7$ in binary. Use matchings
\[
 (01,24,36,57),\qquad (02,15,34,67),
\]
omitting the last pair in each. The first three pairwise XOR differences are independent in each list and the union is a cycle. A Walsh row indexed by $x$ has mismatch on pair $(j,k)$ exactly when $x\cdot(j\mathbin{\mathrm{xor}} k)=1$, so the same argument gives rank six. A high reduced rank alone does not produce orthogonal rows. For instance with a single width-two block, one two-bank block, and single banks on the remaining blocks, the bank-choice bound above is four.

## Exact cancellation in four-coordinate blocks

Let $W$ be the order-four Walsh matrix, indexed in binary. Its four rows up to sign are exactly the four real sign lines of even negative parity. Changing one column sign supplies the other four. Use these two real banks and also multiply each of them by $i$ in each of the four possible individual columns, making eight more banks. Together they contain all real four-words and all four-words with one imaginary entry, up to a common fourth root. There are eight projective real lines and eight more for each exceptional coordinate. A bank contains at most four lines, so ten banks are necessary to cover this entire list.

Take the [Paley and real Hadamard join](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index) of width $N=a+b$. The first panel is $C+iI_a$, with $C$ a real symmetric conference matrix; the second uses distinct rows of a real Hadamard matrix of order $b$, a multiple of four. Reserve two columns of the first panel and omit the two rows with their imaginary entry in those columns. Partition the remaining columns of each panel into fours. The two-column restrictions are real and belong to the ordinary order-two bank up to sign. Every four-column restriction belongs to the fixed ten-bank list. In the unphased rows all entries are real apart from the single imaginary site.

The retained $a-2$ rows are perpendicular: the two panel Grams are $aI$ and $bI$. In fact the real-panel row in each slot can be multiplied independently by any fourth root. Choices in a slot are projectively distinct because the first panel is fixed. Local phases do not affect membership in the lists. In the unphased words a pair has integral even Gaussian scores on every block except possibly the two holding their distinct imaginary sites. If the sites lie in different blocks both exceptions occur; the full inner product cancels them. Rephasing whole real panels preserves these assertions. With the donors of the cited join the height is $N/2-O(N^{21/40})$ at every sufficiently large $N=2\bmod4$. This identifies a bounded local list and the two exceptional scores in that known construction; its global height bound is inherited.

At a coarser scale the cancellation can be read from one small Gram. Keep the first panel as blocks of widths $w=a-2$ and two, and normalize each real two-word up to sign to $(1,1)$ or $(1,-1)$. The two classes have size $w/2$ each: the two omitted entries in the full column inner product cancel by symmetry of $C$, leaving equal counts of agreement and disagreement. Distinct core words have inner product minus that of their two-words. Consequently a pair from opposite classes is perpendicular, and pairing across classes partitions the core into $w/2$ orthogonal two-word banks. The core scores between different banks are $0$ or $\pm2$. These assignments realize exactly $2(w/2)=w$ perpendicular words, attaining the bank-choice bound with one variable core bank and one width-two block.

## More choices in each slot at intermediate height

There is also an elementary all-width construction with $\Theta(\sqrt N)$ slots, each admitting $4^{\Omega(\sqrt N)}$ independently selectable projective lines in the same ten-bank format. Choose the largest $q=5^e\le\sqrt N/10$ and set $w=q-1$. The Paley conference matrix over the finite field $\mathbb F_q$ gives the two-block core of the preceding construction with $w$ retained rows. Choose the smallest dyadic $u\ge w$ and the smallest $v=3^{2j+1}+1\ge w$ for $j\ge0$. Then $u<2w$, $v<9w+1$ and $\gcd(u,v)=4$ for sufficiently large $N$, since $v=4\bmod8$. The Walsh and real Paley constructions give full sign matrices at both widths. [Paley's finite-field constructions](https://doi.org/10.1002/sapm1933121311)

Write $N-(w+2)=Au+Bv$ with nonnegative integers $A,B$. Indeed this difference is a multiple of four exceeding $uv/4$ for all large $N$. In units of four choose $0\le A<v/4$ in the required residue class modulo $v/4$ and solve for $B$. Now $A+B=\Theta(N/w)$. In each filler block use $w$ different real donor rows and allow an independent phase for each row and block. Inner products between distinct slots vanish in each filler, and they vanish on the fixed core and tail together. The unchanged core distinguishes every set of phase choices up to projective equivalence. Splitting each filler into four-column blocks uses only the two real banks up to phase. No searches or choices of primes in short intervals are required for this intermediate-height guarantee.

[Exact checks of the local Gram, finite banks, exceptional cells and independent row choices](../tests/test_quaternary_local_banks.py)
