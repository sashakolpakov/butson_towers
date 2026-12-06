# Continuing prescribed fourth-root rows by matching coordinates

Let \(P\) consist of \(r\ge1\) mutually perpendicular fourth-root rows at width \(N=2m\) with \(m\) odd. An eligible row is a word in \(\{1,i,-1,-i\}^N\) perpendicular to all of \(P\). Words differing by one common fourth root give the same line.

**Continuation theorem.** For any fixed \(r\), at every sufficiently large width of this form, every prescribed \(P\) admitting one eligible row admits at least \(c_rN\) additional, mutually perpendicular rows. These positions can be chosen independently: each has at least four alternatives, and every combination works. One can instead choose \(K-1\) positions for any power of two \(K\) tending to infinity with \(K\le c_r N\). Each position then has at least \(4^{cN/K}\) projectively distinct alternatives for an absolute \(c>0\). More generally, given a fixed \(0<a<1\), the construction supplies at least \(N^{1-a-o(1)}\) independently selectable positions uniformly for \(r\le a\log N/\log\log N\), under the same one-row hypothesis.

Every orthogonal fourth-root triple extends to a fourth row at its original width. At every sufficiently large even width \(N\), we can add at least \(2N/7-O_\epsilon(N^{11/20+\epsilon})\) positions for every fixed \(\epsilon>0\). Each new position has sixteen choices up to phase, and every combination is orthogonal. For two prescribed rows, their coordinate ratios decide whether a third row exists. When one exists, the construction at all sufficiently large widths supplies at least \(N/50\) additional positions. All these extensions keep the original entries. The proof for general fixed height adapts the counting and column placement in the [real-sign continuation argument](extendible_prefix_row_law.md). The shorter construction below gives a leading term of \(N/6\); grouping the exceptional columns gives the [two-sevenths bound](quarter_width_from_a_quaternary_triple.md#a-frequent-atom-supplies-the-remaining-columns).

## One word from a set of matchings

For each of any chosen subset of prescribed rows \(p\), select a perfect matching on the \(N\) coordinates. Suppose \(s,t\) are matched. The contributions to \(zp^*\) cancel exactly when
\[
                   z_t=-p_t\overline{p_s}\,z_s .
\]
View each matching as edges labeled by these phase ratios, using the inverse ratio when traversing an edge backwards. A word exists for these cancellation equations exactly when the product around every cycle in their union is one. Indeed a spanning forest propagates a phase from a root to every other site of its component; the other edges then check consistency. One may independently rotate each component of a consistent word. There are \(4^{c-1}\) projective possibilities for \(c\) components. Conversely any eligible word admits a cancellation matching against each row, since in a zero sum of fourth roots the two opposite pairs have equal multiplicities.

For unpaired constraints \(p_j\), compute the sums \(s_{jC}=\sum_{t\in C}z_t\overline{p_{jt}}\) on the components of one base solution. The remaining equations are \(\sum_C\alpha_Cs_{jC}=0\) for phases \(\alpha_C\in\mu_4\). A dynamic program on real and imaginary integer sums selects the phases or proves this particular set of matchings inconsistent with the remaining rows. With \(s\) further constraints a layer has at most \((2N+1)^{2s}\) states. In particular there is no need to guess another independent matching for each later row.

Two such variable positions with base words \(z,w\) and partitions \(\mathcal C,\mathcal D\) are mutually perpendicular for all independent phases exactly when
\[
       \sum_{t\in C\cap D}z_t\overline{w_t}=0
             \qquad(C\in\mathcal C,\ D\in\mathcal D).
\]
These sums are the distinct coefficients in the cross inner product as a function of all the phases; averaging against each corresponding phase character extracts the coefficient. In contrast, all components of a nonempty matching union have even size. Two words from the *same* union have inner product \(\sum_C |C|\alpha_C\overline{\beta_C}\). Its half is a sum of \(m\) Gaussian units, nonzero modulo \(1+i\). A large pool at one position therefore needs a different construction to supply another perpendicular position.

## The exact two-row test

Normalize the first row to ones. The second has counts \(a,b,a,b\) at \(1,i,-1,-i\). Exactly one of \(a,b\) is odd. If either is zero, the two sign classes each have odd size \(m\), and a third row would have to sum to zero separately on each. If both are positive, rotate the second row so that the odd counts occur at \(1,-1\). Set aside four sites of types \(1,i,-1,i\), in that order. This leaves even counts of every symbol. Pair equal symbols on the remaining sites, using the same pairs for both prescribed rows. On the four reserved sites use edges \((12),(34)\) for the first row and \((23),(41)\) for the second. For example the word \(1,-1,i,-i\) cancels against both rows there. This gives \(m-2\) ordinary pairs and one four-site component, hence \(4^{m-2}\) eligible lines. The count of components is maximal: \(m\) components would all be the same two-site edges in both matchings, requiring equal second-row symbols within every pair, despite the two odd counts.

This construction holds in the original column gauge by reversing the normalization. The criterion is that the relative word takes all four phases, equivalently that it is not real up to one common phase. The [matching code](../code/quaternary_matching_rows.py) constructs the position, supplies its phase choices, and handles the remaining constraints of any prescribed prefix.

## Every prescribed triple extends

In fact every orthogonal fourth-root triple, at **any** width, is a concatenation of triples on four, six or eight sites, each completable to a square matrix on its own sites. The decomposition can be found in linear time in \(N\). It follows in particular that every prescribed triple admits a fourth row. The four-row obstruction already known at width ten shows why the same unconditional next-row claim cannot hold for all prefixes of height four. [Width-ten obstruction](quaternary_prefix_completion.md#how-many-exact-choices-suffice-at-five-or-six-missing-rows)

Banica studies the same three-row multiplicities and identifies a blockwise balance condition for prime-power alphabets. At the end of Section 4 he points out the difficulty of parametrizing the fourth-root case. The 64 generators below give an additive description of those multiplicities and let us keep the given triple while constructing more rows. [Banica, *Counting results for thin Butson matrices*, Section 4](https://arxiv.org/pdf/1311.4475#page=13)

Normalize the first row to ones and let \(f_{ab}\) count the columns with subsequent exponents \(a,b\in\{0,1,2,3\}\). The cone of possible real counts is the nonnegative orthant in sixteen variables restricted by the real and imaginary parts of
\[
          \sum_{a,b}i^a f_{ab}=\sum_{a,b}i^b f_{ab}
                       =\sum_{a,b}i^{a-b}f_{ab}=0 .
\]
Its integral points are exactly the possible column counts. The primitive generators on its extreme rays already generate all these integral points by addition.

Here are the finite calculations and why they prove this last assertion. Start with the sixteen coordinate rays and impose each of the six scalar equations in the displayed order, real part first. When imposing an equation \(h=0\), keep rays satisfying it. For rays \(u,v\) with \(h(u)>0>h(v)\), add \(h(u)v-h(v)u\), dividing by the gcd of its entries. These vectors generate the new cone: in any nonnegative combination satisfying \(h=0\), match the positive scalar contributions to the negative ones until both are exhausted. At each stage the cone is a nonnegative orthant intersected with a linear subspace. A ray is extreme exactly when its support is minimal among nonzero vectors in the cone. Indeed a smaller support can be subtracted up to the first vanishing coordinate; and two nonproportional positive vectors on the same support also yield a smaller support by subtraction. Keep one primitive vector per minimal support. The counts after the six equations are respectively \(24,32,70,48,48,64\).

Of the final 64 vectors, 16 have sum four and 32 have sum six; all of these have entries zero or one. The other 16 have sum eight, with six entries equal to one and one entry equal to two. For each of the 120 pairs of distinct sum-eight supports their union contains a support from the first 48. The [independent integer replay](../tests/test_quaternary_triple_extension.py) checks these numbers, the support inclusions and the count vectors themselves. Now take a nonzero integral point \(f\). If its support contains one of the first 48 supports, the corresponding binary generator can be subtracted from \(f\). Otherwise its decomposition in the real cone can use at most one of the last 16 rays, by the pairwise union test. Its positive integral coordinates must then be an integer multiple of that primitive ray. Repetition proves the asserted generation and justifies greedy subtraction in any order.

To check local completability, order the bins by \(4a+b\) and list the physical columns in that order. The following four square matrices are literal donors in exponent notation.

| Bin counts | Successive rows of the donor |
| --- | --- |
| 0000010100000101 | 0000, 1133, 1313, 0220 |
| 0000010100001010 | 0000, 1133, 1302, 0213 |
| 0001010100101100 | 000000, 011233, 313201, 002321, 023120, 032102 |
| 0002011010101100 | 00000000, 00112233, 33120201, 00323121, 02013312, 02132031, 02200220, 02321103 |

Permute the first three rows of each donor, divide each column by the new first entry, rephase either of the next two rows, and allow complex conjugation. The four resulting sets of count vectors have sizes \(4,12,32,16\) and cover the computed rays. All transformations preserve orthogonality and transport a fourth row. Thus each atom in a decomposition supplies the required part of a new row on its own physical sites.

### The minimum number of unpaired sites

Let $S$ be the set of bins of odd multiplicity and $s=|S|$. In a bin we may match any two sites with opposite conjugate phases. The minimum number of sites left unmatched, over all fourth rows, is exactly $s$, with one exception up to the symmetries above. The exceptional parity set is represented by $S=\{3,4,5,8\}$ in bin order $4a+b$. It needs six unmatched sites. At width $N=2\bmod4$ the sharp worst case is twelve; at widths divisible by four it is sixteen.

Here is how to verify the finite part of this calculation. The parities of the 64 atom vectors span a ten-dimensional binary space. All 1,024 parities occur: add one copy of each atom in any binary representation of the desired parity. Row permutations, rephasing and conjugation split the space into 31 orbits. They preserve feasibility and imbalance: changing the reference row permutes the bins and multiplies all entries of a candidate within each old bin by the same unit. On a representative $S$, ask for units $u_j$ satisfying
\[
               \sum_{j\in S} u_j(1,i^{\lfloor j/4\rfloor},i^{j\bmod4})=0.
\]
Split the labels into two halves, list their Gaussian integer sums, and look for opposite sums. With at most eight labels on each side this is a bounded exact calculation. It succeeds on 30 representatives, including the empty set. In these cases a single site per odd bin suffices. Fewer are impossible since each opposite pair consumes two sites of that bin.

The exceptional orbit has 32 parity sets. For the stated representative, write $u=u_8$. The first two equations give $u_4+u_5=(-1-i)u$ and $u_3=iu$. The last equation gives $u_4+i u_5=-2u$, which forces $u_4=-u$ and $u_5=iu$, a contradiction. For each of the twelve labels outside $S$, adding that label twice makes the test succeed. At least one such bin is occupied: if only the four bins of $S$ occurred, the second prescribed row would have positive counts at $i$ and none at $-i$. An occupied outside bin has even multiplicity, so the two sites are available. The minimum can only increase from four by an even number. This proves that it is exactly six. All remaining same-bin pairs may rotate independently, as may the unmatched block. [Replay of all parity orbits and the twelve repairs](../tests/test_quaternary_triple_extension.py)

To select precisely the odd-index widths, count the sites in bins $0,\ldots,7$. They are the entries of the second row equal to $1$ or $i$ after normalization. Their total is $N/2$ by orthogonality. Therefore $N/2$ is odd precisely when $|S\cap\{0,\ldots,7\}|$ is odd. Among these 512 parities the numbers with $s=4,6,8,10,12$ are respectively $32,128,192,128,32$. For a concrete sharp example take the width-fourteen count vector
\[
                 (2,0,1,1,0,1,1,1,1,1,1,1,1,1,1,0).
\]
At width sixteen take one site in every bin. Both triples are orthogonal. Adding two copies of any width-four or width-six atom preserves their bin parities. Since eight and twelve generate all sufficiently large multiples of four, the corresponding worst case occurs at every sufficiently large width in each class. The [triple constructor](../code/quaternary_triple_extension.py) returns a minimum-imbalance row in the original column gauge in linear time in the input width. The same module independently returns a decomposition of the exact counts into the 64 atoms.

## A finite test at every prescribed height

Normalize the first prescribed row to ones. Let \(A\) be the \(r\)-by-\(M\) matrix whose columns are the distinct normalized column types of \(P\), with multiplicities \(f_i\). Then \(M\le4^{r-1}\). Write \(\ell(z)=|\operatorname{Re}z|+|\operatorname{Im}z|\) for a Gaussian integer, and \(\ell(u)=\sum_i\ell(u_i)\) for a vector. The exact test for one eligible row is the existence of Gaussian integers satisfying
\[
             Au=0,\qquad \ell(u_i)\le f_i,\qquad
                       \ell(u_i)\equiv f_i\pmod2 .
\]
Indeed \(u_i\) is the sum of the conjugate entries of the new row on type \(i\). Realize its real and imaginary parts on \(\ell(u_i)\) sites, and fill the rest with opposite pairs. These pairs can each rotate independently, and the unpaired sites can rotate together. The first row of \(A\) ensures \(\sum_i u_i=0\).

If the test has a solution, it has one with
\[
                  \ell(u)\le B_r=4M(2r+1)r^r.
\]
To prove it, minimize \(\ell(u)\) and express \(Au=0\) as a real integer system in the real and imaginary variables. Drop zero variables and orient each remaining column by the sign of its variable. The resulting positive vector \(w\) satisfies a nonnegative dependence. Each column of this integer matrix has Euclidean norm \(\sqrt r\). Choose a nonnegative dependence with inclusion-minimal support. Restricted to this support the kernel is one-dimensional, since otherwise one could perturb the positive dependence until a coordinate vanishes. On \(s+1\) columns of rank \(s\le2r\), signed cofactors of \(s\) independent equations yield a primitive positive integer relation \(c\) with \(\|c\|_1\le(s+1)r^{s/2}\le(2r+1)r^r\), by Hadamard's determinant inequality. Subtract the largest real multiple of \(c\) keeping \(w\) nonnegative. Repeat until nothing remains, losing a coordinate at each step. Every multiplier is less than two: otherwise the original vector dominates \(2c\), and subtracting this with the original variable signs preserves every parity and capacity while decreasing \(\ell(u)\). There are at most \(2M\) steps. This proves the bound.

Consequently extension of a supplied prefix can be decided by grouping its columns once and trying total imbalance budgets up to \(\min(N,B_r)\). A dynamic program on the \(2r\) integer components of the scores \(Au\) can store the minimum cost per attainable score when adding each type. Its cost after grouping is bounded in terms of \(r\) alone; this is useful for short prefixes and can be expensive at high \(r\). The [exact implementation](../code/quaternary_matching_rows.py) returns a minimum-imbalance row and its independently rotatable pairs, or certifies absence. The construction for two rows directly supplies \(B=\ell(u)\le4\).

### When do the multiplicities permit a solution?

At \(N=2m\) with \(m\) odd, removing only the upper bounds \(\ell(u_i)\le f_i\) from the imbalance test gives a particularly simple answer. Dephase the first column as well as the first row, and consider the binary imaginary masks of all the nonfirst rows. An imbalance with the required parities exists if and only if those masks are linearly independent. In particular, if they are independent and each occurring column type has at least \(B_r\) copies, an eligible word exists by the minimum-norm bound. Odd repetition of every coordinate of a given prefix eventually supplies an eligible row exactly in the independent case. Independence is automatic unless \(r\equiv2\pmod4\).

For the proof put \(\pi=1+i\), \(\mathcal O=\mathbb Z[i]\) and \(L=A\mathcal O^M\). The identity \(PP^*=NI\) implies \(N\mathcal O^r\subseteq L\). Also \(Af=Ne_1\) since the first row is all ones and the other rows sum to zero. The parity of \(\ell(u_i)\) is exactly the residue of \(u_i\bmod\pi\). Thus a solution with the prescribed parities exists exactly when \(Ne_1/\pi\in L\). This is equivalent to \(\pi e_1\in L+2\mathcal O^r\). Necessity follows by reduction modulo two since \(N/\pi=m(1-i)\equiv\pi\bmod2\). Conversely one may use \(1-i\) in place of \(\pi\) in this congruence and multiply the representation by \(m\); the remaining error lies in \(N\mathcal O^r\subseteq L\).

Modulo two a normalized type has form \(\mathbf1+\pi a_i\), with \(a_i\) its binary column of imaginary bits. The all-ones type is present by first-column normalization. Consequently \(\pi e_1\) lies in the reduced image precisely when the binary type columns \(a_i\) span \(\mathbf1-e_1\). Indeed their first entries are zero, and subtracting the all-ones type isolates each \(\pi a_i\). The [binary row Gram](quaternary_adjacent_column_completion.md#three-simultaneous-readouts-at-odd-half-width) of the nonfirst masks is \(I+J\). With an even number of masks this is nonsingular. With an odd number its kernel is spanned by the all-ones vector. A dependent mask list therefore has just that one dependency of odd size, which excludes the target with ones on every nonfirst row. An independent list has full row rank and attains it.

There is a further restriction on the height at which masks can be dependent. Write \(b_i,x_i\) for the imaginary and negative-sign masks of the \(t=r-1\) nonfirst rows. For an even-weight mask put \(q(b)=|b|/2\bmod2\). The [sign parity equations](quaternary_sign_lifts.md#signs-on-a-fixed-support) give
\[
            x_i\cdot b_i=q(b_i),\qquad x_i\cdot b_j=x_j\cdot b_i .
\]
In particular \(S_{ij}=x_i\cdot b_j\) is symmetric. If the masks are dependent then \(t\) is odd and \(\sum b_i=0\). Hence \(S\mathbf1=0\). Summing its entries in characteristic two gives \(\operatorname{tr} S=0\). On the other hand the weight formula gives \(q(b+b')=q(b)+q(b')+b\cdot b'\). Together with \(b_i\cdot b_j=1\) for \(i\ne j\) this yields
\[
  0=q\!\left(\sum_i b_i\right)=\operatorname{tr}S+\binom{t}{2}\pmod2.
\]
Thus \(t\equiv1\pmod4\), or \(r\equiv2\pmod4\). At every other height, including four rows, no binary rank test is needed for extension under odd repetition. Height two really can fail, as the real-ratio pairs above show.

The minimum-norm proof above still applies when the upper capacities are removed: subtracting twice a nonnegative circuit preserves parity and cannot introduce a negative capacity. Its bounded solution fits whenever every nonempty type has enough copies. Under odd uniform repetition the column types, their multiplicity parities and their binary rank are preserved, and their capacities grow. This proves the repetition statement at the enlarged widths. For a concrete check, the four width-ten rows with exponents 0000000000, 0211113333, 0132202200 and 0320022210 have no eligible row. Repeat each word three times at width thirty. The signature solver returns 032200200222220220220002002001, whose four Hermitian products vanish. [Original finite obstruction](quaternary_prefix_completion.md#how-many-exact-choices-suffice-at-five-or-six-missing-rows)

### A constructive repetition bound from the number of missing rows

At any height \(r\) with independent masks, put \(d=N-r\). An eligible row exists after repeating the physical columns any odd number of times at least the largest odd integer below or equal to
\[
                       d\sqrt{\min(2d,r+1)} .
\]
The [exact construction](../code/quaternary_repeated_extension.py) returns the smaller repetition it actually uses and a row in the supplied coordinates. In particular, for fixed \(d\) the width multiplier is bounded independently of the original width. This produces a row at the repeated width. Whether the original columns already suffice is a separate capacity question.

Work with the dephased physical prefix \(P\), and put \(T=NI-P^*P\). It is positive semidefinite of rank \(d\) with diagonal \(d\), so its entries have modulus at most \(d\). Solve over the binary field for a sum of at most \(r-1\) imaginary-mask columns equal to \(\mathbf1-e_1\). Put a real coefficient one on each of the selected physical columns and adjust the coefficient on the all-ones column to give
\[
                       Pc\equiv(1-i)e_1\pmod {2\mathbb Z[i]^r}.
\]
Indeed a selected column reduces to \(\mathbf1+(1+i)b_j\). The adjustment on the all-ones column is \(i\) for an odd number selected and \(1+i\) for an even number. Thus the required residues of \(c\) use at most \(r+1\) odd real or imaginary components. Each of them can be signed either way. For every such signing, \(Tc\equiv(1+i)\mathbf1\bmod2\), using \(P^*e_1=\mathbf1\). Consequently \(u=-(1+i)Tc/2\) has Gaussian integer entries of odd taxicab norm and \(Pu=0\).

We choose a signing that bounds these norms simultaneously. Replace the sign variables temporarily by the interval \([-1,1]\), and start at zero. Holding \(Tc=0\), move along a real dependence among the still-free columns until one more variable reaches a boundary. The real rank of this map is at most \(2d\). Hence we can stop with at most \(k=\min(2d,r+1)\) unfixed variables. Independently round each of these to a sign with expectation equal to its current value. The expected value of \(c^*Tc\) is at most \(kd\). The mean contributes zero, and each unfixed variable has variance at most one and diagonal coefficient \(d\). One can deterministically retain this bound by choosing at each step the sign with smaller conditional expectation. Cauchy–Schwarz for the positive semidefinite form \(T\) gives \(|(Tc)_j|^2\le d\,c^*Tc\le kd^2\) at every column. Since \(\ell((1+i)z/2)=\max(|\Re z|,|\Im z|)\), we get the stated bound. At repetition \(s=\max_j\ell(u_j)\), realize \(u_j\) by \(\ell(u_j)\) conjugate phases and fill the remaining even number \(s-\ell(u_j)\) of sites with opposite pairs. Any larger odd repetition works in the same way.

## Independently choosing many appended rows

Fix a feasible \(u\), put \(B=\ell(u)\), and choose a dyadic \(K\ge4\). Write \(N=hK+R\), where \(h\ge0\) is even. Supply \(K\) perpendicular fourth-root rows of length \(R\). Normalize their first row to ones. Build a second frame with \(K-1\) rows by concatenating \(h\) copies of the first \(K-1\) Walsh rows of order \(K\) and the first \(K-1\) residual rows. Its internal Gram is \(NI\). Let \(D\) comprise its distinct column types, with multiplicities \(g_j\). On each type \(j\) sum the conjugate entries of the omitted residual row, obtaining \(v_j\). Then \(Dv=0\), \(\ell(v)\le R\), and \(\ell(v_j)\equiv g_j\bmod2\) because \(h\) is even. Its first row is all ones, so \(\sum_j v_j=0\).

Let \(j_0\) be the all-plus Walsh column type. Suppose
\[
              h\ge B,\qquad f_{i_0}-\ell(u_{i_0})\ge R
                        \quad\text{for some native type }i_0.
\]
Place the donor columns on the native coordinates using the Gaussian integer table
\[
                   T=u e_{j_0}^{\mathsf T}+e_{i_0}v^* .
\]
In cell \(i,j\), use \(\ell(T_{ij})\) sites of native type \(i\) and donor type \(j\), with donor phases whose conjugates sum to \(T_{ij}\). The native pivot has sufficient spare sites for \(\ell(v)\le R\). The donor pivot has \(g_{j_0}-\ell(v_{j_0})\ge h\ge B\). The triangle inequality covers their common cell. Each unused native margin is even since the table row sums are \(u_i\); likewise the column sums are \(\overline{v_j}\). Pair the remaining identical native types, pair the unused identical donor types, and match pairs from the two sides arbitrarily. Give the two donor columns of each pair opposite phases. Their cross contributions cancel, and the contribution from the table is \(ATD^*=0\). Thus all \(K-1\) new rows are perpendicular to \(P\). Column placement and rephasing preserve the donor Gram.

Every Walsh column type has at least \(h-B\) unused sites after the table. Indeed the residual contributes at least \(\ell(v_j)\) sites to that type, and only \(j_0\) may use extra Walsh copies in the table. Collect one leftover pair from each of the \(K\) Walsh types into a block of \(2K\) physical sites. These types are distinct for \(K\ge4\). This gives at least \(\lfloor(h-B)/2\rfloor\) disjoint blocks. Within each block every appended row is separately perpendicular to every prescribed row, pair by pair. Two appended rows are perpendicular there because their inner product is twice the inner product of distinct complete Walsh rows. We may therefore rotate **each appended row independently on each block**. The \(\lfloor(h-B)/2\rfloor\) guaranteed blocks cover at most \(hK<N\) sites. If we find more blocks, use at most \(\lfloor(N-1)/(2K)\rfloor\) of them so that a site remains fixed. In each of the \(K-1\) positions all \(4^{\lfloor(h-B)/2\rfloor}\) choices are therefore distinct even up to overall phase.

For the width estimates take \(h=2\lfloor(N-4K)/(2K)\rfloor\), so \(4K\le R<6K\) and \(h\ge N/K-6\). At every sufficiently large even \(R\) in this range the prime decomposition below supplies \(K\) perpendicular rows. In particular this part of the proof applies unchanged at both even residue classes modulo four. Take any dyadic \(K\le N/[64(M+B+1)]\) tending to infinity. If \(MB=o(N)\), the most frequent native type has spare capacity at least \(N/M-B\ge N/(2M)>6K\). Also \(h-B\gg N/K\). For fixed \(r\) the bound \(B_r\) is fixed. For \(r\le a\log N/\log\log N\), \(M=N^{o(1)}\) and \(B_r\le N^{a+o(1)}\). Taking the largest allowed \(K\) proves the theorem. For any three anchors we have \(M\le16\) and \(B\le80\). Taking the largest dyadic \(K\le(N-1280)/96\) gives \(6K\le N/16-80\), \(h\ge90\), and \(K-1>N/200\) for large \(N\). For two extendible anchors the most frequent type has at least \(N/4\) sites and \(B\le4\). Take the largest dyadic \(K\le(N-16)/24\); the same inequalities hold and \(K-1>N/50\) for sufficiently large \(N\).

### Building the batch from just three rows

For a given triple, the atomic decomposition supplies the initial witness. We can also build the residual \(K\)-row frame directly. At an odd prime \(p\) use the first \(K\) rows of a square of order \(p+1\), provided \(p+1\ge K\). Index coordinates by \(\infty,\mathbb F_p\). Let \(C_{\infty,y}=1\), \(C_{x,\infty}=\chi(-1)\), \(C_{x,y}=\chi(y-x)\), and \(C_{\infty,\infty}=0\), where \(\chi\) is the quadratic character with \(\chi(0)=0\). Its translates have cross-correlation \(-1\) at each nonzero shift, giving \(CC^{\mathsf T}=pI\). For \(p\equiv3\bmod4\), \(C\) is skew-symmetric and \(C+I\) is a real Hadamard matrix. For \(p\equiv1\bmod4\), \(C\) is symmetric and \(C+iI\) is a fourth-root Hadamard matrix.

Use one panel if \(R-1\) is odd prime. Otherwise search for three odd primes with
\[
           p_1+p_2+p_3=R-3,\qquad p_i+1\ge K .
\]
Concatenating their first \(K\) rows gives Gram \(RI_K\). For \(4K\le R<6K\), every sufficiently large even \(R\) has such a decomposition. Indeed \(x=R-3\) is odd and \(x/3\ge4K/3-1\). The theorem of Matomäki, Maynard and Shao gives three prime summands within \(x^{3/5}=o(K)\) of \(x/3\), so each is at least \(K-1\). The finite constructor checks primality by sieving and constructs only the required panel rows. [Matomäki, Maynard and Shao, Theorem 1.1](https://arxiv.org/pdf/1610.02017#page=2)

The public function \(\texttt{extend_quaternary_triple}\) takes three labeled rows in their original column order and phase gauge. It first tries the prime panels described below. If none fits, the Walsh construction tries dyadic \(K\) in decreasing order and checks the available multiplicities. Its batches have \(K-1\) positions with independently selectable phases on the returned blocks. This construction alone guarantees more than \(N/200\) simultaneous positions at all sufficiently large even widths. When neither batch fits, the atomic construction still gives a fourth row. [Constructor](../code/quaternary_matching_extension.py) · [Exact replays](../tests/test_quaternary_matching_rows.py)

For example, impose a different column phase at every position modulo four, as well as a row phase, on a 54-site triple. This example returns three positions with three independently rotatable blocks at each, hence 64 distinct lines per position.

~~~python
from theory.code.quaternary_matching_extension import extend_quaternary_triple

six = [tuple(map(int, s)) for s in ("100000", "010220", "001022")]
prefix = [tuple((e + j + 2*i) % 4 for j, e in enumerate(row * 9))
          for i, row in enumerate(six)]
family = extend_quaternary_triple(prefix)
selected = [family.row(i, [(i + j) % 4 for j in range(len(family.blocks))])
            for i in range(len(family.base_rows))]
~~~

### Handling the prescribed triple in 48-column blocks

Take a square fourth-root Hadamard donor $T$ of order $t$ and choose a possibly different $12$-by-$48$ frame $S_j$ for each column $j$. For outer row $i$ and inner row $v$ put
\[
          Y_{(i,v),(j,b)}=T_{ij}(S_j)_{vb}.
\]
If $v\ne v'$, the two rows are perpendicular within every block. For $v=v'$ their product summed over block $j$ is $48T_{ij}\overline{T_{i'j}}$. Consequently the full $12t$ rows have Gram $48tI$. We may retain any initial $k\le12t$ rows.

To arrange orthogonality to the given triple, first normalize its first row to ones. Take its [decomposition into four-, six- and eight-column atoms](#every-prescribed-triple-extends). Among the distinct atom profiles actually used, choose a basis of their binary parity vectors. The parity vector of the entire triple is a sum of members of that basis. Select one available copy of each member needed. There are at most ten, since the binary rank of the 64 profiles is ten. Allocate their actual sites, at most 80 in total. Every bin now has even remaining multiplicity.

For each selected atom of size $h$ mark a different outer column $j$. Take the square of order $h$ completing its triple, in the gauge where the first row is ones on those sites. Its $h-3$ unused rows form a frame $V$; all of them also have sum zero. Use any twelve rows of $H_{48/h}\otimes V$ for $S_j$. For $h=4,6,8$ the factor orders are $12,8,6$ and the available heights are $12,24,30$, respectively. The real Hadamard matrices of orders twelve and eight and the displayed quaternary donor of order six suffice. Place the first $h$-column packet on the actual atom, in its given column types. Each output row restricts to a scalar multiple of an unused row and annihilates all three native rows there. Place every other $h$-column packet in this block on $h$ sites of a single native type. Its zero row sums give the same cancellation.

A protected slab of even width $a$ is placed on $a$ sites of one remaining native type after the atoms are allocated, **before** any of the homogeneous $h$-packets. Multiply each slab column by the conjugate of its supplied witness in that coordinate. Perpendicularity to the witness now gives zero row sums on the slab. Several slabs may have repeated or nonorthogonal rows individually. We require their horizontal union to have perpendicular rows; this union supplies one independent phase per output row. For $q$ slabs of common width $a$ the exact homogeneous allocation condition at this stage is $\sum_u\lfloor f'_u/a\rfloor\ge q$, where $f'_u$ are the remaining bin counts.

On every unmarked $j$, use an order-twelve Hadamard matrix with each column repeated four times. Put its twenty-four pairs on like-typed native sites with opposite column phases. To see that the preceding marked packets fit after slab placement, suppose $t\ge12$. At least two unmarked outer columns supply 96 ordinary sites. Before placing any pending $h$-packet there are therefore more than 96 unused sites. All sixteen remaining bin counts are even; if they were all less than $h\le8$ their sum would be at most 96. We can place the packet and continue. At the end every bin still has even count, so the ordinary pairs consume precisely the remaining sites. Undo the initial column normalization on the entire new array. Permutations and common column phases preserve the donor Gram and restore the original native entries. [Constructor](../code/quaternary_triple_bulk.py) · [Exact checks for all 64 atoms and independent slab phases](../tests/test_quaternary_triple_bulk.py)

### Reaching one sixth of the width from any prescribed triple

At every sufficiently large even width \(N\), any prescribed orthogonal fourth-root triple admits at least
\[
                       N/6-O(N/\log N)
\]
**additional** positions, each with four independently selectable, projectively distinct rows. The original triple remains in its given coordinates. The [48-column construction](#handling-the-prescribed-triple-in-48-column-blocks) supplies the first portion of each new row on \(48t\) sites, for at most \(12t\) positions and a real Hadamard donor of order \(t\). The remaining sites form a union of prime-order panels that can rotate independently in each new row.

Take \(q=13\) if \(N\equiv2\bmod3\), and \(q=17\) otherwise. Write \(s=q-1\). Fix a real Hadamard matrix \(E\) of order \(s\), using the Paley square of order twelve or the Sylvester square of order sixteen. Let \(a=p+1\) for an odd prime \(p\). Use \(q\) copies of the Paley square of width \(a\) described above, reserving one local row \(w\) in each copy. Put \(u=\lfloor(a-1)/(2s)\rfloor\).

For each choice of a distinguished panel make \(u\) groups of \(s\) row positions. On its distinguished panel a group uses \(s\) different nonreserved rows. On each of the other \(s\) panels its positions all use one common nonreserved row. Rephase these common rows by the entries of \(E\), with row index specifying the position and column index specifying the panel. Distinct groups always receive disjoint local row labels in each panel. This requires \(su\) labels for groups distinguished there and another \(su\) for the remaining groups, hence at most \(a-1\).

Different groups are orthogonal on each panel. Two positions of one group are orthogonal on its distinguished panel. On the other panels their Gram contributions sum to \(a\) times the corresponding cross product in \(E\), which vanishes. Thus the \(qsu\) rows have Gram \(qaI\) on the **union** of the panels. Each position within each panel is also perpendicular to its local reserved row \(w\).

After keeping at most 80 sites for the short atomic groups, there are at most 16 native column types, each with even available multiplicity \(f_i\). Assign each whole panel to sites from one type; several panels may use the same type. The condition \(N-80\ge(q+15)a\) suffices because \(\sum_i\lfloor f_i/a\rfloor\ge q\): at most \(q-1\) complete panels and 16 remainders smaller than \(a\) could not use all the available sites. Within a panel divide the donor columns coordinatewise by its reserved row, then restore the column phases of the first native row. Every appended row is perpendicular to each native row on that panel. The new-row Gram on the union remains \(qaI\).

Write \(N=48t+qa\) and keep the first \(k=\min(12t,qsu)\) positions. The 48-column construction contributes \(48tI_k\) on the remaining sites and cancels all native scores. For \(t\ge12\) it has sufficient ordinary sites to fill its marked groups after this panel allocation. A fourth-root phase chosen independently for each row on the entire panel union preserves the full Gram. Both sets of sites are nonempty, so the four choices at every position are projectively distinct.

Take a dyadic \(Q\ge4\), \(Q=(\log N)^{o(1)}\), such that all its positive multiples through \(N\) are real Hadamard orders. Seek a prime with
\[
     p\equiv q^{-1}N-1\pmod {48Q},\qquad
     \frac{N}{3q}-\frac{2N}{\log N}<p<
     \frac{N}{3q}-\frac{N}{\log N}.
\]
The inverse exists since \(q\) is prime to six. The class is odd and \(q\not\equiv N\bmod3\), so it is reduced. Siegel–Walfisz supplies such a prime for every sufficiently large \(N\). The modulus is below a fixed power of \(\log N\); subtracting the two prime-count estimates gives a main term of order \(N/(\varphi(48Q)\log^2N)\), larger than the errors. Hence \(t=(N-qa)/48\) lies on the real Hadamard grid. Since \(q+15\le3q\), the native capacity condition holds. Finally \(12t=N/6+O(N/\log N)\) and \(qsu=N/6-O(N/\log N)\). [Uniform real Hadamard grid](friable_packet_orders.md#the-preceding-triple-logarithm-bound) · [Siegel–Walfisz estimate](https://kskedlaya.org/ant/chapter-11.html)

The function \(\texttt{extend_quaternary_triple}\) tries eligible panel widths in descending attainable height. Its real donor comes from a Walsh, Paley or exact indexed packet recipe. At smaller widths the preceding Walsh and single-row alternatives remain available. The finite checks compute the Gram on the protected union and its complement separately. [End-to-end constructor](../code/quaternary_matching_extension.py) · [Finite replays](../tests/test_quaternary_matching_rows.py)

## What happens after a uniform choice?

Suppose \(u\) is any feasible initial imbalance of cost \(B\) on \(M\) types. Choose the next row \(y\) uniformly among all eligible fourth-root words. Projective sampling gives identical extension probabilities. If \(M(B+M)=o(N)\) and \(M\log(1+N/M)+B=o(N)\), with probability \(1-2^{-N+o(N)}\) the enlarged prefix has a feasible imbalance of cost at most \(3B+12M\) on at most \(4M\) refined types. In particular, throughout the range \(r\le a\log N/\log\log N\) in the theorem, almost every eligible next row still permits \(N^{1-a-o(1)}\) further independently selectable positions.

Keep the native column normalization. If one old type contains at least \(2B+4M\) copies each of two adjacent phases \(a,b\) of \(y\), reserve \(t=(B+4M)/2\) packets, each with two of each phase. Here \(B\) is even by the parity of the total width. Enough sites remain in that type to realize its old imbalance. In each class realize \(u_i\) on \(\ell(u_i)\) sites. Pair up the remaining sites with equal \(y\) values using opposite new phases. At most four sites per old class remain, in even number; pair these arbitrarily with opposite phases. Give each reserved packet initially opposite phases within each of its two equal pairs. The prospective word \(z\) now has the required native imbalances, and \(D=\sum y_j\overline{z_j}\) has \(\ell(D)\le B+4M\). Both \(y,z\) sum to zero, so both have even imaginary weight. The counts of real and of imaginary entries in their coordinate ratios are even, giving \(D\in2\mathbb Z[i]\).

On one reserved packet assign values \(w,w'\) to the conjugate entries of \(z\) on the \(a\) sites and \(-w,-w'\) on the \(b\) sites. The old imbalance stays zero. For adjacent units \(w,w'\) the four possible nonzero values of \((a-b)(w+w')\) are \(2,-2,2i,-2i\). Thus at most \(\ell(D)/2\le t\) changes cancel \(D\). On the types refined by \(y\) the resulting imbalance has total cost at most \(B+4M+4t=3B+12M\).

To count the exception, in each old class without a frequent adjacent pair, one of the real or imaginary axes contains fewer than \(2(2B+4M)\) entries of \(y\). Its imaginary mask thus differs from a type-constant mask on \(O(M(B+M))=o(N)\) sites. There are at most \(2^M\) such masks before these changes, at most \(2^{o(N)}\) ways to choose the changed sites, and \(2^N\) choices of the sign bits. On the other hand, the prescribed imbalance orbit alone contains \(4^{N-o(N)}\) words. Indeed, writing \(u_i=x+iy'\) and \(f=f_i\), multiplication of a unit by \(1+i\) gives two independent sign coordinates. The exact factor for that type is
\[
       \binom f{(f+x-y')/2}\binom f{(f+x+y')/2}.
\]
The binomial mode bound and the binary entropy bound \(\log2-H((1+s)/2)\le s^2\), for \(|s|\le1\), show that its logarithm is at least \(f\log4-O(\log(f+1)+\ell(u_i))\). Summing proves the denominator bound and the claimed probability. Applying the batch construction to the refined types gives the continuation estimate.

## Polynomially many successive uniform steps

At a fixed extendible initial height, a uniform sequential sampler can take at least \(c_r\sqrt{N/\log N}\) more steps with probability \(1-e^{-c'N}\), at every sufficiently large width \(N=2\bmod4\). At each step sample uniformly among the rows perpendicular to **all** the retained rows and stop only if this set is empty. This is a statement about that sampling law, irrespective of how expensive it is to draw from it. It does not assert that the walk reaches full height.

More precisely, use any feasible initial imbalance of cost \(B=o(N)\) on \(M\) types and set \(L=1+B+M\log(1+N/M)\). For sufficiently small absolute \(c>0\) the bound on the number of steps is
\[
     J=\left\lfloor c\min\left\{
       \frac{\sqrt{N/\log N}}{(1+B)^{1/3}},\,\frac N L
                        \right\}\right\rfloor .
\]
For \(r\le a\log N/\log\log N\) this gives at least \(N^{\min(1/2-a/3,1-a)-o(1)}\) uniform steps. The proof uses the real [paired-array Fourier estimate and sequential likelihood comparison](extendible_prefix_row_law.md#a-polynomial-number-of-uniform-steps). We give the changes to the variables, lattice, and counting measure.

In each initial type put the \(\ell(u_i)\) prescribed conjugate units at uniformly chosen sites and pair the other sites uniformly. Order each pair arbitrarily. A candidate row has independent uniform opposite units on its pairs; it is always eligible for the initial prefix. Temporarily sample the \(j\) later rows \(X\) as an array of independent uniform fourth roots, \(1\le j\le J\). Fix the initial unpaired sites, their phases, and all the pairs. For each pair \(p,q\) put \(d=(X_p-X_q)/(1+i)\) in real coordinates of \(\mathbb Z[i]^j\), of dimension \(2j\), and let \(I_0 d\) mean multiplication by \(i\). Since \((1+i)X_p\) consists of two independent fair signs in each coordinate, the coordinates of \(d\) are independent with probabilities \(1/4,1/2,1/4\) on \(-1,0,1\). Different pairs give independent \(d\)'s. Orthogonality of the candidate word to \(X\) asks for
\[
            \sum_{\rm pairs}(\varepsilon d+\delta I_0d)=b ,
\]
where all orientation signs \(\varepsilon,\delta\) are independent. Indeed \((1+i)\alpha=\varepsilon+i\delta\) for a uniform pair phase \(\alpha\). The Gaussian integer target \(b\) is minus the contribution of the unpaired sites and \(\|b\|_2\le B\sqrt j\).

There are \((N-B)/2\asymp N\) independent pair vectors. The covariance and sine-sum bounds in [the typical-array estimate](extendible_prefix_row_law.md#typical-arrays-for-a-fixed-pairing) apply to the independent \(d\)'s in dimension \(2j\), with failure probability \(e^{-\Omega(N)}\). They still hold when the list of available orientation vectors is enlarged by their quarter turns \(I_0d\). The covariance lower bound and the sine lower bound can only increase; the upper covariance bound at most doubles since \(I_0\) is orthogonal. Each added vector has norm at most \(\sqrt{2j}\). The argument uses no independence between the two lists once these deterministic bounds hold.

On an actual orthogonal history, each row of \(X\) is balanced against the normalized first native row. The word corresponding to all orientation signs positive is likewise balanced. Their Gaussian inner product has both parts even, by the same parity argument as above. Thus \(\sum(d+I_0d)-b\) belongs to \(2\mathbb Z^{2j}\), exactly the condition that every translated major arc give the same centered integrand. Apply the [exponential tilt and Fourier inversion](extendible_prefix_row_law.md#the-target-and-the-fourier-integral) in dimension \(2j\), with the enlarged list. The bounds used there are the covariance and sine estimates, the bound on the lengths of individual vectors, this lattice congruence, and \(\|b\|_2\ll B\sqrt j\). All hold with absolute constant changes. In particular the integration radius remains \(c_0/[(1+B)^{1/3}\sqrt j]\) and \(J\) makes the exterior exponential smaller than the central contribution. For each good pairing the conditional probability over orientations of hitting \(b\) is at least
\[
                      e^{-C(j\log N+B^2j/N)} .
\]
Averaging over pairings and unpaired placements shows that, except on a set of independent \(X\)-arrays of probability \(e^{-\Omega(N)}\), at least half the placements are good. At such an array that is also an orthogonal history, the last probability bound holds up to a factor two for our entire initial candidate-row distribution.

One counting issue is specific to four phases. Random opposite pairs need not give the uniform distribution on all words with a prescribed Gaussian imbalance. Write \(p_i=(f_i-\ell(u_i))/2\) for the number of pairs of type \(i\). The number \(a_i\) of pairs oriented on the real axis is binomial \((p_i,1/2)\), independently by type. Write \(D_i=\log2-H(a_i/p_i)\), using natural entropy and taking the entire summand \(p_iD_i\) to be zero for \(p_i=0\). The binomial coefficient bound gives
\[
       \Pr\{\textstyle\sum_i p_iD_i>s\}
                        \le e^{-s}\prod_i(p_i+1).
\]
Condition on these counts and on the unpaired sites and entries. By permutation symmetry the phases on the other sites of type \(i\) are uniform over the words with counts \(a_i,a_i,p_i-a_i,p_i-a_i\). The multinomial mode bound gives that orbit size at least \(4^{2p_i}e^{-2p_iD_i}/(2p_i+1)^4\). Consequently outside the displayed exceptional event, the contribution to the probability of **any one full word** is at most \(4^{-N}\exp(O(L+s))\), also after averaging the unpaired placements. Take \(s=C_1(L+j\log N+B^2j/N)\) with \(C_1\) sufficiently large. The discarded probability is smaller than half the bound for hitting \(b\). It follows that at any good orthogonal history the fraction of all fourth-root words eligible to continue is at least
\[
             p_j\ \ge\ \exp[-C_2(L+j\log N+B^2j/N)] .
\]
The initial bound \(p_0\ge e^{-C_2L}\) follows from the two-binomial orbit count. This counting step averages the pairings; a bound for one fixed pairing would not give the same uniform-word estimate.

For a first bad history of length \(j\), the ratio of its sequential probability to its independent-array probability is \(\prod_{i<j}p_i^{-1}\). The preceding bounds put this ratio below \(\exp(C_3[jL+j^2\log N+B^2j^2/N])\). The choice of \(J\), with \(c\) sufficiently small, makes this exponent less than half the exponent in the exceptional-array estimate. Summing over \(j\le J\) still gives \(e^{-\Omega(N)}\). Every earlier good orthogonal history can continue. This proves the sequential claim.
