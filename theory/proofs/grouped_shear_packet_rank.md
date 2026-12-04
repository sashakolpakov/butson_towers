# A rank loss in the paired border packets and a third Walsh score

Consider the exact [grouped sign core](grouped_shear_completion.md)
of side \(\ell G=n-M\). Take \(s=1024,\ \ell=t-1,\ r=gb=G/s\),
\(d=G-M>0\), and \(k=s/4=256\). Write \(B\) for the core on the
normalized group constants. The required group Grams on the two axes are
\((nI-BB^{\mathsf T})/\ell\) and \((nI-B^{\mathsf T}B)/\ell\).

On either axis use two collections of packets. Each collection has \(r\)
packets and each packet has \(k\) sign words with the same first-pair
scores. The two collections use different orthogonal bases of the same
\(r\)-dimensional anchor space. The other \(M-2kr\) words have zero
first-pair scores. The following obstruction applies when the **mean
inside each packet** is its projection onto the first pair. This
condition is stronger than exact cancellation of the mixed moments
after summing all the packets.

## Failed pairs forced by the original means

Write \(Z\) for the \(G\)-by-\(M\) group wing and \(L\) for the
corresponding target. The packet indicators span a \(2r\)-dimensional
space in \(\mathbb R^M\). Its image under \(Z\) is contained in the
same \(r\)-dimensional first-pair space for both collections. Thus
\(\operatorname{rank} Z\le M-r=G-r-d\). The core proof gives
\(\operatorname{rank}L=G-r\): only the \(r\) upper singular directions
of the first pair attain \(\sqrt n\) on the group constants. All the
other squared singular values there are \(o(n)\). The least positive
eigenvalue of \(L\) is therefore at least \((1-o(1))n/\ell\).

The intersection of \(\ker Z^{\mathsf T}\) with the range of \(L\)
has dimension at least \(d\). Applying \(ZZ^{\mathsf T}-L\) to an
orthonormal basis of this intersection gives
\[
             \|ZZ^{\mathsf T}-L\|_F^2
                  \ \ge\ (1-o(1))\,d\,n^2/\ell^2 .              \tag{1}
\]
Both Grams have diagonal \(M\); positive semidefiniteness bounds their
entries in absolute value by \(M\). Hence at least
\((1-o(1))d n^2/(8\ell^2 M^2)\) unordered group pairs have an
incorrect Gram entry. Each gives \(\ell^2\) distinct failed physical
pairs, since the wing repeats its sign along every tag group. These
failures occur among the core rows or columns for every choice of the
opposite wing and corner.

With this packet prescription on both axes, the fair row-or-column test
on the full sign square consequently satisfies
\[
              (n-1)p_n\ \ge\ (1-o(1))\,\frac{d n}{4 M^2}.
\]
At fixed \(s\) the right side is asymptotic to
\(t/[4s(1-1/s)^2]\), since \(d\sim G/s,\ M/G\to1-1/s\) and
\(n/G\sim t\). In particular this particular prescription eventually
misses the existence threshold by a factor tending to infinity.
The rank mismatch itself holds at every width with \(d>0\).
[Mixed pair criterion](gram_pair_threshold.md)

## Distinguishing the two collections

Take the spatial label group \((\mathbb F_2^5)^2\). Use first, second,
and third pairs of frequencies \((e_i,0),(0,e_i)\), \(1\le i\le3\).
The additional character \(\chi\) of frequency \((e_4,e_4)\) is fixed
by coordinate swap, lies outside all three pairs, and is independent
of the two first-pair characters \(p,q\).

For precision, in each batch of 32 outer indices take one index in
each of the 32 parts distinguished by the five highest dyadic bits.
The top five levels belong to \(U\) for large \(t\), so \(V\) is
supported within those parts. For a packet let \(a\) be its anchor
column on each inner index. Within a collection the anchors form
squares built from an order-32 Hadamard matrix tensored with the
inner order-\(b\) matrix. Each collection's full anchor matrix has
both Grams \(32bI_r\) before repetition. Each \(a\) has at most one
nonzero (a sign) per part at a given inner index.

On the row-deficit axis the two raw scores are
\[
        P=8\epsilon\sqrt s\,Va,\qquad Q=8Ua .
\]
The transposed construction interchanges the two spatial slots and
uses \(V^{\mathsf T},U^{\mathsf T}\). Below \(Q\) always denotes the
score using the coefficient of weight \(u\). In each local spatial
block prescribe the additional raw \(\chi\)-score to be \(C=Q\) in
collection A and \(C=-Q\) in collection B. In padding words set
all three scores to zero.

At a label where \(V\) contributes, its support meets at most one
anchor and the corresponding \(U\)-entry vanishes. Thus
\(|P|+2|Q|\le8(32+2\cdot31)<s\). At other labels \(P=0\),
\(2|Q|\le512\). The three independent characters divide the block into
eight cells of 128 positions. In a cell with respective character
values \(\alpha,\beta,\gamma\), prescribe sum
\((\alpha P+\beta Q+\gamma C)/8\). This is an even integer: \(P\) is
divisible by 256, \(Q\) is divisible by eight, and \(C=\pm Q\).
The bounds put it between \(-128\) and \(128\). Fill the cells with
signs at these sums. Use each of the 128 simultaneous cyclic shifts
within the cells twice among the 256 repeated words. Their packet
mean now has only the three specified scores. The Walsh inversion on
the eight cells verifies each raw score in every word.

Each collection makes the same contribution to the Gram of its
normalized \(Q\) scores and to their cross Gram with \(P\), since its
anchor Gram is \(32bI_r\). All cross terms of \(C\) with \(P,Q\)
therefore cancel between the collections. The Gram on the \(\chi\)
slot is exactly its native value \(uhI_r\), \(h=sb\): it equals the
\(Q\)-score Gram, whose scalar is \(2k(8^2/s)(32b)u=uh\).
The native Gram has zero cross terms between \(\chi\) and the first
pair. Both sides also have zero cross terms from these three slots to
every other Walsh direction. For the wing this follows from the
packet means and the zero scores on the padding. For the core,
\(\chi\) is swap-invariant and off the three designated pairs.

In anchor coordinates the sums from the two collections now give
independent directions: their sum spans the deficient first-pair
space and their difference spans the \(\chi\) space. The \(Q\)-score
map is invertible on anchor coordinates because \(UU^{\mathsf T}=uI\).
Consequently the map on the \(2r\) packet means has rank exactly
\(2r\) on both wings. Equation (1) no longer follows from packet
redundancy. This construction proves the three-slot Gram equations;
with the same packet bases on the two axes, their joint corner equations
give a further obstruction.

## No sign corner for the same two repaired packet means

Write \(T_A,T_B\) for the normalized anchor bases on \(\mathbb R^r\).
In each outer batch, \(T_A\) uses \(H_{32}/\sqrt{32}\) on the five
high bits and \(D/\sqrt b\) on the inner indices. Collection B can
use the same basis with a diagonal bent sign phase on the high bits.
The following argument only uses orthogonality of \(T_B\). Let \(P_A,P_B\)
embed one coefficient per packet as its normalized constant vector on
the \(k\) repeated positions. In the two border coordinate spaces use
the isometries
\[
 E_\pm=(P_AT_A^{\mathsf T}\ \pm P_BT_B^{\mathsf T})/\sqrt2 .
\]
Their ranges are orthogonal and together span all packet constants;
in particular \(P_A=(E_++E_-)T_A/\sqrt2\).

Use normalized tag coordinates. Write \(R,L\) for the repeated-coordinate
sign wings before their common scale \(\sqrt\ell\) and \(Z\) for the
order-\(M\) corner. A full completion requires
\[
                        B^{\mathsf T}R+LZ=0.                     \tag{2}
\]
The relevant core coordinate maps on the domain and range are as follows.
Suppress identity factors on the inner indices and set \(a=\epsilon\sqrt s\).
In the first pair, in the order \(p,q\), take
\[
 J_{R,0}=\binom{U^{\mathsf T}}{aV^{\mathsf T}}/\sqrt{u+sv},
 \qquad J_{L,0}=\binom{aV}{U}/\sqrt{u+sv}.
\]
On the separate \(\chi\) slots use
\(J_{R,1}=U^{\mathsf T}/\sqrt u,\ J_{L,1}=U/\sqrt u\). All four
maps are isometries. The core intertwines these pairs by
\[
 BJ_{R,j}=J_{L,j}S_j,\qquad
 \begin{split}
 S_0&=2W^{\mathsf T}\otimes I_b-sV^{\mathsf T}\otimes D,\\
 S_1&=2W^{\mathsf T}\otimes I_b-\eta\sqrt s\,U^{\mathsf T}\otimes D,
 \end{split}                                                     \tag{3}
\]
where \(H_s\chi=\eta\sqrt s\,\chi\). For \(S_0\), multiply the
first-pair block displayed in the [tail calculation](grouped_shear_tails.md)
by \(J_{R,0}\); its two diagonal blocks are \(-aU\otimes D\).
The scalar in the first component uses \(u-\ell sv=sv\), and
\(WV^{\mathsf T}=-VW^{\mathsf T}\),
\(WU^{\mathsf T}=-UW^{\mathsf T}\) give the two \(W\) terms.
For \(S_1\), the \(\chi\) block of \(B\) is
\(-\eta\sqrt s\,U\otimes D-2W\otimes I_b\), giving (3) immediately.

The packet scores give \(J_{L,j}^{\mathsf T}R=c_j E_\pm^{\mathsf T}\)
and \(J_{R,j}^{\mathsf T}L=c_j E_\pm^{\mathsf T}\), with the same
positive scalar \(c_j\) on both axes for a given \(j\); use \(+\) at
\(j=0\) and \(-\) at \(j=1\). Indeed the raw scores on the first pair
are a common multiple of the two blocks of the corresponding \(J\).
The added score uses \(U\) or \(U^{\mathsf T}\) and changes sign
on collection B. All padded scores vanish, and the repetition counts
and normalization of the two anchor bases agree. Applying
\(J_{R,j}^{\mathsf T}\) to (2) and dividing by \(c_j\) gives
\(E_\pm^{\mathsf T}Z=-S_j^{\mathsf T}E_\pm^{\mathsf T}\).
In particular the A-to-A corner compression would have to satisfy
\[
 P_A^{\mathsf T}ZP_A
       =-\tfrac12 T_A^{\mathsf T}(S_0^{\mathsf T}+S_1^{\mathsf T})T_A.
                                                                    \tag{4}
\]
An entry on the left is \(1/k\) times the sum of a \(k\)-by-\(k\) sign
block, so its magnitude is at most \(k=s/4\), even without prescribing
any row or column sums in that block.

Choose a lower outer row and column label where the coefficient of
\(V\) is \(\sigma=\pm1\). Such labels exist since \(v>0\). Because the
five highest dyadic levels belong entirely to \(U\), the lower levels
of \(V,W\) have the identity on these five bits. At the chosen labels
their high-bit blocks are respectively \(\sigma I_{32}\) and zero,
by disjointness. The \(32\)-square high-bit block of \(U\) there has
zero diagonal by the same disjointness. Fix any two inner basis labels.
Conjugation by \(D/\sqrt b\) carries \(D\) to \(D\), whose entry at
those labels is a sign. The average of the 32 diagonal entries of (4)
at this choice of lower and inner labels consequently has magnitude
\(s/2\): the \(V\) term gives that magnitude at every diagonal
position, while the conjugated \(U\) block has trace zero. This
exceeds \(k\). No sign corner satisfies (2), independently of the
unspecified individual entries in the packet fillings or in the corner.

Multiplying one high-bit modulation by a Walsh character only permutes
the Walsh basis. More generally, suppose the high-bit basis on one axis
is \(T_l\), and the other uses \(T_r\) with \(Q=T_l^{\mathsf T}T_r\)
a signed permutation. In (4) the two A bases are then the respective
left and right ones. The \(V\) contribution on the chosen high-bit
block is \(\pm(s/2)Q\). Its Frobenius inner product with \(Q\) has
magnitude \(32s/2\), and that of the \(U\) term vanishes because
\(\langle Q,T_l^{\mathsf T}U_{\rm block}T_r\rangle_F
=\operatorname{tr}U_{\rm block}=0\).
The matching signed sum of 32 actual corner entries has magnitude at
most \(32k\). Thus a relative Walsh-character phase preserves this
obstruction under a relabelling of the packet pairs.

When \(w>0\), a single relative diagonal sign phase on the five bits
also fails if it is nonlinear. Keep collection A unmodulated on one
axis and use \(\operatorname{diag}(f)\) on the other, for any sign
function \(f\). Write \(H=H_{32}/\sqrt{32}\) for the normalized Sylvester
basis and \(Q=H\operatorname{diag}(f)H\). This is a Walsh convolution:
its columns are translates of one vector and \(16Q\) is integral,
since every sum of 32 signs is even.

At any occupied lower \(V\) or \(W\) position, the high-bit \(U\) block
is a sign times \(K_{32}=\sum_{i=1}^5 T_i\) from the dyadic construction
on five bits. Its diagonal is zero and it has signs everywhere else:
the five top levels all carry the same full auxiliary Hadamard and
the same lower Walsh factor. Conjugation by \(H\) sends every \(T_i\)
in this sum to \(-T_i\), since the normalized order-two Walsh matrix
negates the skew factor \(J\) under conjugation and fixes \(I\) and
the unnormalized Walsh factor. Thus the transformed block is
\(\pm K_{32}Q\).

Choose an occupied \(W\) position and equal inner labels. In (4) the
\(V\) term vanishes. The \(U\) contribution is integral because
\(\sqrt s/2=16\), while the \(W\) contribution is \(\pm2Q\).
Equation (2) makes every entry of this compression an integer: the
two equations for \(E_\pm^{\mathsf T}Z\) imply that the transpose of
the corner carries packet constants into packet constants. In
particular the column sums of each A-to-A sign block are all equal
to its compressed entry. Hence \(2Q\) is integral. Each column of
\(Q\) has squared norm one, so all columns are signed coordinate
vectors, or all columns have exactly four entries of magnitude \(1/2\).

The first case was excluded above. In the second case the sum of
absolute entries of \(Q\) is 64. At an occupied \(V\) position the
trace pairing with \(Q\) has magnitude \(32(s/2)=64k\). If every
entry of the compressed corner has magnitude at most \(k\), equality
forces the \(U\) contribution to vanish wherever \(Q\) is nonzero:
the \(V\) contribution by itself is already the required signed
extremum there. But at such an entry \((K_{32}Q)_{ij}\) is the sum
of three signed halves, since \(K_{32}\) has zero diagonal. It cannot
vanish. This excludes the single relative phase for every \(w>0\),
which includes every sufficiently large \(n\equiv4\pmod8\) in these
widths by \(n=tusb+4w\).
