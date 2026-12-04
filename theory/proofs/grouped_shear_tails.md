# Exact sign second moments for the border of the grouped core

Use the three-pair construction in the [grouped core proof](grouped_shear_completion.md#an-exact-sign-core-by-separating-the-character-pairs)
with six linearly independent spatial Walsh characters. Write \(B_c\)
for its matrix on the group constants. The sign core has side
\(\ell G=n-M\), with \(G=gsb\). At every sufficiently large multiple
of four the right deficit
\[
                 L=\frac{nI_G-B_c^{\mathsf T}B_c}{\ell}
\]
has an exact probability representation
\[
                 \mathbb E zz^{\mathsf T}=L/M,
                    \qquad z\in\{-1,1\}^{G}.                    \tag{1}
\]
The row deficit has a separate representation of the same kind.
Both statements use ordinary signs and the original integer core.
Each law can also be chosen with finite support and rational atom
weights. The problem of finding exactly \(M\) equally weighted
words with (1) is still open. Even those words on one side would
first give a rectangular sign frame at the target width. At the exact
height one can already match the Gram on the full first Walsh pair,
including its cross products with the other directions. Moreover the
remaining physical Gram error can be confined to a space of dimension
\(O(G/\sqrt{s})\), with exact packet contrasts. A different assignment
of the unused positions makes all columns in each of a partition of
native blocks of size \(n^{1/2+o(1)}\) mutually orthogonal, while
retaining these same constraints. Pairs belonging to different
blocks and pairs meeting the remaining border are still uncontrolled.
[Exact orthogonality inside the blocks](#removing-a-family-of-forced-failed-pairs)

There is an unweighted consequence. Keeping this whole core
entry for entry, an exact rational completion can have \(b\)
entire sign rows below the core. The transposed construction gives
\(b\) entire sign columns to its right.

## The kernel equation and the remaining scales

Keep the width notation \(t=\ell+1,\ s=4^j,\ h=sb,\ u=tsv\) and
\(n=tuh+4w\). The outer disjoint coefficients \(U,V,W\) have
self-weights \(u,v,w\). Their mixed row and column Grams vanish.
They and the coefficients filling the remaining positions preserve
the three swapped Walsh pairs \(p_i,q_i\) in the spatial sums on
group constants. Choose their frequencies to be \((e_i,0),(0,e_i)\),
\(1\le i\le3\), so the six are linearly independent over \(\mathbb F_2\).
The Walsh basis here consists of unit vectors, obtained by dividing
the sign characters by \(\sqrt{s}\). Within the first pair the
translation Hadamard matrix \(H_s\) has common eigenvalue
\(\epsilon\sqrt{s}\), with \(\epsilon\in\{-1,1\}\).

For clarity, at an eigenvalue \(\eta=\pm\sqrt b\) of the symmetric
order-\(b\) Hadamard matrix, \(B_c\) on the first pair is
\[
 \begin{pmatrix}
 -\epsilon\sqrt{s}\eta U & \ell s\eta V-2W\\
 -2W &-\epsilon\sqrt{s}\eta U
 \end{pmatrix}.
\]
In its column Gram the first diagonal block equals
\(\lambda_0I=(uh+4w)I\). The upper-right block is
\(-\epsilon\ell s\sqrt{s}b\,U^{\mathsf T}V\). The \(W\)
terms in it cancel by anti-amicability. The eigenspace at \(n\)
in the column Gram is thus \((R y,y)\), where
\[
 R=-\epsilon\frac{\sqrt{s}}u U^{\mathsf T}V,\qquad
           R^{\mathsf T}R=RR^{\mathsf T}=I/t .
\]
This formula is independent of \(\eta\), so it applies in each original
spatial coordinate \(\beta\in[b]\). For a proposed sign tail, write
\(P,Q\in\mathbb R^g\) for its **unnormalized** \(p_1,q_1\) sums
over the \(s\) labels at this coordinate. Orthogonality to the
eigenspace is equivalent to
\[
                    Q=-R^{\mathsf T}P .                          \tag{2}
\]
On the perpendicular graph in this pair, the other squared singular
value is \(uh/t+4w\), by subtracting \(n\) from the trace of the two
scalar diagonal blocks. Therefore \(L\) is \((1+1/t)uh\) times the
orthogonal projector onto the graph (2). Its matrix in the two
normalized slots is
\[
           uh\begin{pmatrix}I&-R\\-R^{\mathsf T}&I/t\end{pmatrix}.
                                                               \tag{3}
\]
Off the three designated pairs, \(B_c\) has squared scale \(\lambda_0\),
so \(L=uhI\) there. On the second and third pairs the squared
singular values are \(o(n)\), by the bounds for \(W\) and the signed
fill in the core construction. The dimensions may grow with \(n\).

For the row deficit the first diagonal block *in the \(q_1\) slot*
equals \(\lambda_0I\). In the order \(q_1,p_1\) the upper-right
block of the row Gram is
\(-\epsilon\ell s\sqrt{s}b\,UV^{\mathsf T}\). Thus the same formulas
hold with the two slots interchanged and \(U,V\) transposed.
These transposes and the slot interchange matter when constructing
sign tails for the other axis.

Writing \(C=L/M\), every native group label has \(C_{ii}=1\).
Indeed the column Gram defect of the physical core is \(L\otimes
J_\ell\) in the grouped coordinates, and each physical column
already contains \(\ell G=n-M\) signs. We have \(M/G\to1\).
In particular, on the entire orthogonal complement of the first
pair, \(C=I+o_{\mathrm{op}}(1)\), because \(n/(\ell M)\to1\) and
the restriction of \(B_c\) there has norm \(o(\sqrt n)\).

## Which sign words span the allowed directions?

At a fixed \(\beta\) put \(P=4U^{\mathsf T}e_j\) and
\(Q=4\epsilon\sqrt{s}V^{\mathsf T}e_j\). Equation (2) holds by
\(UU^{\mathsf T}=uI\). Set both scores to zero at every other
\(\beta\). At each dyadic label, the halves on which \(p_1q_1\) has
either sign have \(s/2\) positions. After multiplying the desired
word by \(p_1\), the sums on these halves must be \((P+Q)/2\) and
\((P-Q)/2\). They are even integers of magnitude at most \(s/2\)
for all large \(s\), so sign choices realizing them exist.
Vary \(j,\beta\). The \(P\)'s span the full first slot because
\(U\) is invertible. The subspace with both scores zero is itself
spanned by sign words. Use any of the other individual Walsh
characters on every fiber, with arbitrary independent fiber signs.
Thus the feasible sign words span precisely the range of \(L\),
of dimension \(G-gb\). This only proves a linear spanning statement
until their second moments are specified.

## Sampling the first pair

Put \(k_0=128\lfloor(\sqrt{s}-128)/128\rfloor\), so that
\(k_0/\sqrt{s}\to1\). The rightmost dyadic layer of the outer design
belongs to \(U\), since its weight \(g/2\) is larger than \(v_0\)
and the residual design is confined to the low diagonal blocks.
Consequently rows of \(V\) in opposite halves have disjoint supports.
Choose one dyadic row in each half uniformly and attach independent
fair signs to their unit vectors. Their sum \(x\) satisfies
\(\mathbb E xx^{\mathsf T}=(2/g)I_g\). Multiply
\[
               P=k_0U^{\mathsf T}x,\qquad
               Q=\epsilon k_0\sqrt{s}\,V^{\mathsf T}x            \tag{4}
\]
by a common independent fair sign for each \(\beta\), using the same
\(x\) throughout. Then (2) holds on each \(\beta\), and different
\(\beta\)'s have zero cross moment. At every dyadic label,
\(|P|+|Q|\le 2k_0+k_0\sqrt{s}\le s\), by the disjoint \(V\) supports.

Use (4) on an event of probability
\[
                      \theta=\frac{sG}{2k_0^2 M}.
\]
This tends to \(1/2\), so it is an admissible probability.
Set both scores to zero on the complementary event. For the
normalized scores the resulting first diagonal second moment at
each \(\beta\) is
\(\theta\,2k_0^2u/(gs)=uh/M\). Relation (2) gives the other three
blocks automatically, in agreement with (3) divided by \(M\).

## The other Walsh scores

The six chosen characters generate a set \(\mathcal H\) of 64 Walsh
characters, including the constant. Let \(\mathcal P\) be the
orthogonal projector onto these frequencies on each \(s\)-fiber.
Since \(B_c\) and its transpose preserve the three pairs and the
remaining Gram is scalar, \(C\) preserves \(\mathcal P\). On its
orthogonal complement \(C=\kappa I\), with \(\kappa=uh/M\). In the
range of \(\mathcal P\) the part outside the first pair is a
\(62gb\)-dimensional covariance \(C_0\) satisfying
\(\|C_0-I\|_{\rm op}=o(1)\).

On the event of probability \(\theta\), set all these 62 scores to
zero. On the complementary event of probability \(\rho=1-\theta\),
choose their joint law as follows. Indices now run over the 62
characters and all outer and \(\beta\) labels. Take an integer \(k\)
divisible by 128 with \(k\sim3\sqrt{s}\), and put
\[
 d_i=\frac{s(C_0)_{ii}}{\rho k^2},\qquad
 R'_{ii}=1,\qquad R'_{ij}=\frac{s(C_0)_{ij}}{\rho k^2d_i d_j}
                    \quad(i\ne j).
\]
Uniformly \(d_i=2/9+o(1)\). The operator norm of \(R'-I\) tends
to zero by diagonal multiplication, since
\(\|C_0-\operatorname{diag} C_0\|_{\rm op}=o(1)\).
There is a law on sign vectors \(\xi\) with second moment \(R'\).
Indeed take a centered Gaussian vector with unit variances and
off-diagonal covariances \(\sin(\pi R'_{ij}/2)\). Its covariance
is positive definite. To see this, apply the sine series entrywise
to \(A=R'-I\). The operator norm of the result is bounded by
\(\sinh(\pi\|A\|_{\rm op}/2)=o(1)\), because each entrywise power
is a principal compression of the corresponding tensor power. Adding
\(I\) therefore gives a positive definite matrix. For Gaussian
coordinates having correlation \(c\), the chance their signs
differ is \(\arccos(c)/\pi\), by rotational invariance of a planar
standard Gaussian. Taking signs gives \(\xi\) with the required
moment matrix.

Draw independent Bernoulli variables \(h_i\) with means \(d_i\),
independent of \(\xi\), and prescribe raw scores \(a_i=k h_i\xi_i\).
Their unconditional second moments, including the event of probability
\(\theta\) on which they are zero and dividing by \(s\) for the two
Walsh normalizations, equal \(C_0\). The cross moment with the first
pair vanishes because the two sets of scores are used on disjoint
events. This constructs exactly the target score covariance on
\(\mathcal P\).

## Filling the physical signs

The six independent character labels divide each \(s\)-fiber into
64 cells of size \(m=s/64\). For each label \(c\) of a cell, set
its prescribed sum to
\[
                 S_c=\frac1{64}\sum_{\chi\in\mathcal H}
                                     a_\chi\chi(c) .
\]
Here \(a_{p_1}=P\) and \(a_{q_1}=Q\) on the first event. All 64
raw scores are multiples of 128, so \(S_c\) is even, matching
the parity of \(m\) for sufficiently large \(s\). On the first
event, \(|P|+|Q|\le s\). On the second event at most 62 raw scores
of magnitude at most \(k\) occur in a fiber, and \(62k\le s\)
for large \(s\). Thus \(|S_c|\le m\). Fill each cell uniformly
with signs at its prescribed sum, independently between all cells
conditional on the scores. Walsh inversion realizes precisely
the prescribed sums. The conditional mean in each cell is the
constant \(\mu_c=S_c/m\).

On the zero-sum subspace of that cell, the conditional covariance
is
\[
                  \frac{m}{m-1}(1-\mu_c^2)\,I.
\]
Indeed all diagonal conditional variances equal \(1-\mu_c^2\)
and the covariance annihilates the constant vector. Conditional
residuals from different cells have zero cross moment. The vector
of cell means has second moment exactly \(\mathcal P C\mathcal P\)
by the score construction. At every position in a cell its squared
mean therefore has expectation
\(1-\kappa(1-1/m)\), using \(C_{ii}=1\), invariance of
\(\mathcal P\), and the diagonal of the projector onto the cell's
zero-sum subspace. Averaging the conditional covariance gives
\(\kappa I\) on that subspace. This proves (1) on the whole space.
The switched construction with transposed outer coefficients
proves the row-deficit statement.

Since \(C\) is rational, some distribution in (1) has rational
probabilities. The equations for the atom weights on the finite
sign cube have rational coefficients and nonnegative unknowns
summing to one. A nonempty bounded rational polytope contains a
rational vertex. Clearing denominators gives an integral multiset
for a multiple of the target deficit. Equal weights at the original
height \(M\) would give an ordinary sign border on that axis.

## Prescribing entire unweighted rows

Fix any \(x=e_j+e_k\) with its two coordinates in opposite halves.
Use (4) and put all other \(\mathcal H\) scores to zero. Choose a
single permitted filling on the \(gs\) labels and repeat it over
\(\beta\). Call the resulting sign word \(z\). In its orthogonal
projection \(z_1\) onto the first pair the squared norm is
\(2b k_0^2(u+sv)/s\). Its rest lies off all three pairs. Since it
satisfies (2), its squared norm measured by the Moore–Penrose
inverse of the deficit is
\[
 z^{\mathsf T}L^+z
 =\frac{G-\|z_1\|^2/(t+1)}{uh}<1 .
\]
In fact this last inequality is equivalent to
\(2(k_0^2/s)v>g-u\). It holds for all sufficiently large \(n\),
as \((g-u)/v\to1\). Multiply the same filling by each row of an
order-\(b\) Hadamard matrix across the \(\beta\) label. This yields
\(b\) sign words \(z_i\) satisfying
\[
 z_i^{\mathsf T}z_j=G{\bf1}_{i=j},\qquad
 z_i^{\mathsf T}L^+z_j=(z^{\mathsf T}L^+z){\bf1}_{i=j}.
\]
The second equality holds because \(L^+\) on the carrier just
described has the same action on every \(\beta\).

Thus \(L-\sum_i z_i z_i^{\mathsf T}\succeq0\). Indeed the vectors
\((L^+)^{1/2}z_i\) are orthogonal with squared norms below one,
and all \(z_i\) lie in the range of \(L\). The residual is rational,
of rank at most \(G-gb\). The widths in the core proof give
\(gb-d\ge b(B-1)B^2 E\gg b\), where \(B=ts,\ E=g/B^4\).
Hence \(M-b\ge G-gb+3\). The rational Gram factorization theorem
factors the residual into at most \(M-b\) rows. Repeating each group
coordinate \(\ell\) times produces a rational completion of the
physical column Gram with the \(b\) specified sign rows below
the core. Rational reflections complete the square at scale \(n\).
[Rational factorization and reflections](sign_core_orthogonal_completion.md#completing-the-square-over-the-rationals)

The \(b\) sign prefixes of length \(\ell G\) have Gram
\(\ell G I_b\). Their missing \(M\)-coordinate tails therefore have
Gram \(MI_b\). Since \(4\mid M\) and \(b=o(M)\), there are \(b\)
mutually orthogonal sign words of that length, by the partial
Hadamard bound. A rational orthogonal change among the last \(M\)
columns matches the actual tails to these sign words, preserving
the core and the sign prefixes. This gives the claimed \(b\) entire
sign rows in the same rational completion. The transposed proof
gives the assertion for sign columns. [Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

## Exact unweighted moments on the first pair

One can give every tail weight one at its target height \(M\) and
still match the action of \(L\) on the whole first pair. There is
an \(M\)-by-\(G\) sign matrix \(T\) for which
\[
       (T^{\mathsf T}T-L)\mathcal P_1=0,
\]
where \(\mathcal P_1\) projects onto the \(2gb\) directions of that
pair. This includes its cross products with every other direction.
The remaining columns of the Gram in a basis respecting \(\mathcal P_1\)
are not determined by this statement.

Pair the two dyadic halves by a fixed bijection. For each pair \(j,k\)
use \(e_j+e_k\) and \(e_j-e_k\) as rows of a \(g\)-by-\(g\)
matrix \(A\), so \(A^{\mathsf T}A=2I\). In a batch of \(gb\) words,
use one such row \(x^{\mathsf T}\) and one of the \(b\) Hadamard
modulations on \(\beta\) for each word. In (4) use a common
amplitude \(k\le k_0\) divisible by 128, and give all the other
62 Walsh scores the value zero. The bound
\(|P|+|Q|\le k(2+\sqrt{s})\) permits a sign filling in all cells.
Within one batch the raw first-slot score matrix is
\(k(AU)\otimes H_b\), up to the ordering of columns. Its Gram in
unit Walsh coordinates is \(2k^2ub I_{gb}/s\).
The scores in the other slot are related by (2) for every word.

Take the full orbit of the batch under the \(m=s/64\) translations
of the spatial \(s\)-labels on which the six chosen characters
are all positive. These translations act within each of the 64
cells. Their average is the cell-constant projection \(\mathcal P\).
In an orbit the first-pair projection of each translated word is
unchanged, so summing its cross Gram with the complement of
\(\mathcal P\) gives zero. Its other 62 scores already vanish.

Choose batches with amplitudes \(k_i\) such that
\(\sum_i k_i^2=32s\). To obtain them take
\(\lfloor32s/k_0^2\rfloor\) copies of \(k_0\).
The remainder divided by \(128^2\) is a nonnegative integer less than
\((k_0/128)^2\). Write it as a sum of four integer squares and
multiply the absolute values of the four integers by 128. This gives at most four further allowed amplitudes. For large
\(s\) at most 37 amplitudes suffice in total. Consequently the
orbits use at most \(37mgb=37G/64<M\) words. Fill the remaining
rows with words having zero \(p_1,q_1\) scores. The first-slot Gram
from all the orbits is now
\[
                \left(\frac{2mub}{s}\sum_i k_i^2\right)I_{gb}=uh I_{gb}
\]
and (2)
supplies the other blocks of (3). The cross-Gram cancellation
persists after padding. This proves the unweighted assertion,
without assuming the existence of a Hadamard matrix at \(M\).

## An equal-weight border with a smaller remaining group coordinate

For sufficiently large \(s\), set \(\tau=\sqrt{s}/4096\) and
\(k'=64\tau\), both powers of two. There is an \(M\)-by-\(G\)
ordinary sign matrix \(T\) for which
\[
 T^{\mathsf T}T-L=\Pi_A(T^{\mathsf T}T-L)\Pi_A,                    \tag{5}
\]
Here \(\Pi_A\) projects onto the Walsh characters trivial on a fixed
group \(A\) of \(\tau\) translations. The group
acts on the \(s\) spatial labels and fixes the other coordinates.
The same matrix matches the first-pair Gram on its whole subspace,
including cross products. The physical sign rectangle of \(n\) rows
obtained by appending this border therefore has column Gram \(nI\)
on all within-packet contrasts for packets of \(\ell\tau\) labels.
In particular the rank of its Gram error is at most
\(G/\tau-2gb=O(G/\sqrt{s})\). Both native Gram blocks in a full sign
square can have their respective property at once, by independent
application to the two borders. The corner of that square still enters
its cross Grams.

To construct the special batches, choose a group \(A\) of \(\tau\)
translations acting within each of the 64 spatial cells. Set
\(m'=s/(64\tau)\). Require each word in the special batches to be
constant on cosets of \(A\). To achieve this, it suffices that the
prescribed cell sums be divisible by \(2\tau\), since \(s/(64\tau)\)
is even and the sum of the signs on the cosets can then be prescribed.

Partition the dyadic labels into \(k'\) blocks of equal size.
Here the top \(\log_2 k'\) tensor layers all belong to \(U\).
Indeed \(v_0<g/k'\), since \(v_0\sim g/(ts)\), and the top
layers, of weights \(g/2,\dots,g/k'\), are assigned to \(U\) or
\(V\) with disjoint binary digits. The reservoir is confined inside
these blocks. Thus \(V\) has no entries between distinct blocks.
Replace the previous weight-two matrix by
\(H_{k'}\otimes I_{g/k'}\), using the block labels first. Each
mixing row \(x\) now takes one label with sign from each of the
\(k'\) blocks. Their row supports in \(V\) are disjoint.
Accordingly (4), with amplitude \(k\), gives
\(|P|+|Q|\le k(k'+\sqrt{s})\). Use the five amplitudes
\[
        k\in\frac{\sqrt s}{32}\{31,7,3,2,1\}.
\]
They are multiples of \(128\tau\), their squares sum to \(s\),
and the preceding bound is below \(s\). The first-pair-only
fillings can therefore be made constant on every \(A\)-coset.
For each amplitude take all \(gb\) rows of the mixing and
modulation batch and their \(m'\) translations modulo \(A\) inside
the 64-cell kernel. These \(5G/(64\tau)\) rows give first-slot Gram
\((m'k'/s)(\sum k^2)ub I=uhI\) in normalized coordinates.
Averaging those translations gives the cell-constant projection
on the chosen words, precisely as before. These words have zero
scores on **every** character nontrivial on \(A\).

It remains to match all \(s-s/\tau\) nontrivial-on-\(A\)
characters with equal-weight rows. Put \(q=\sqrt{s}\), which
divides \(g\) and \(u=tsv\). At dyadic order \(g/q\) take a
square ternary weighing matrix \(C'\) of weight \(u/q\).
This follows, for instance, by retaining one coefficient of
the two-weight dyadic orthogonal design. On the \(q\) dyadic
labels take the cyclic shift permutation matrices \(P_1,\ldots,P_q\).
The ternary matrices \(A_i=P_i\otimes C'\) have disjoint support
and \(A_i^{\mathsf T}A_i=(u/q)I_g\).
[Dyadic orthogonal designs](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products)

Partition the target characters into lists of at most \(q-1\).
For a list \(\chi_1,\dots,\chi_j\) make \(qgb\) rows. A row
chooses a dyadic matrix row, an order-\(b\) Hadamard modulation
in \(\beta\), and a row of the order-\(q\) Walsh matrix. On the
support of \(A_i\) put its sign times \(\chi_i\), multiplied
by the modulation and the \(i\)-th entry of the Walsh row.
On every leftover position put the constant spatial character,
multiplied by the modulation and an unused entry of the Walsh
row common to all leftover positions. These are sign rows. The
\(q\) Walsh signs cancel all cross products between the different
characters, including the constant character receiving the
residual positions. On \(\chi_i\) the contribution to the
normalized Gram is \(s q(u/q)b I=uhI\), since the scores there
are \(\sqrt{s}\) times the signed mask and the modulation.
This equals \(L\) on that whole sector. The constant character
differs from both members of the first pair. No other sector
receives a score from this list of rows.

In units of \(gb\) rows the special batches and all lists cost at most
\[
 \frac{5s}{64\tau}
       +q\left\lceil\frac{s-s/\tau}{q-1}\right\rceil
 \le s-\frac{59s}{64\tau}+\frac{s}{q-1}+q .
\]
For large \(s\) this is below \(s-1\), since
\(s/\tau=4096\sqrt s\). The available height is
\(M/(gb)=s-d/(gb)\ge s-1\).
Fill any remaining rows with words using only the constant spatial
character. The asserted match and its zero cross products follow.
In physical coordinates the row-space and column-space support
in (5) imply that the Gram error is constant on every pair of the
enlarged packets. Its first-pair subspace inside that remaining
space also has zero error, giving the stated rank bound.

## Removing a family of forced failed pairs

Write \(r=gb\), \(K=s/\tau\), \(e=K/64\), and \(q=\sqrt s\).
A spatial fiber fixes the outer index and the coordinate \(\beta\)
and varies over the \(s\) spatial labels. If the padding in (5)
uses only the constant spatial character, *every* pair in one
fiber whose labels lie in different \(A\)-cosets fails. This
produces at least
\[
                 r\ell^2 s(s-\tau)/2
\]
failed unordered native column pairs, or a probability of order
at least \(\ell s/n\) among all column pairs of a completed square.

Indeed the special batches use \(S=5er\) rows. The padding count is
\[
 P=M-S-qr\left\lceil(s-K)/(q-1)\right\rceil,
 \qquad P-S\ge r\left(K-10K/64-s/(q-1)-q-1\right).
\]
Thus \(P-S\gg Kr\). At two labels in different cosets of the same
fiber the equality of the ordinary Walsh weights makes the list
contribution from the characters nontrivial on \(A\) zero. This is
the orthogonality relation for the sum of these characters. The
list's dummy positions give nonnegative contributions. Each padding
row gives \(+1\), and the special rows contribute at least \(-S\).
On the other hand \(L-uhI\) is supported on six Walsh directions
per fiber and has operator norm \(O(G)\). Each basis coordinate
projects onto those directions with squared norm \(6/s\), so the
target off-diagonal entry is \(O(G/s)=O(r)\). This proves the claim.

At every sufficiently large multiple of four we can **remove all
these failures**. The same equal-height wing can satisfy (5), match
the full first pair including cross terms, and give Gram \(nI\) on
the principal block of all \(\ell s\) physical columns in each
spatial fiber. This changes the dummy and padding words and uses
the freedom in the dyadic grid for the inner Hadamard order.
The construction on the transposed core gives the corresponding
row result. The two principal-block assertions can be used
simultaneously on the two native sides of a sign square.

To see the local target, restrict \(L\) to a single spatial fiber.
In the unit Walsh basis it is diagonal. In forming the compressed
column Gram, the diagonal of any mixed product of the outer
coefficients \(U,V,W,F\) vanishes because their supports are
disjoint. The column counts of these four matrices are \(u,v,w,z\),
where \(z=g-u-v-w\). In the term for \(W\), the inner symmetric
Hadamard matrix has diagonal one. Consequently the eigenvalues of
the local target, divided by \(s\), are \(ub\) at every spatial
character except \(q_1,q_2,q_3\); there they are respectively
\[
 ub-\ell sbv=ub/t,\qquad ub-\ell sbw+4w,\qquad ub-\ell sbz.       \tag{6}
\]
These are the multiplicities for a representation by pure local
spatial characters. Both the \(q_2\) and \(q_3\) multiplicities are
\((1+o(1))ub\), by the spectral bounds on those pairs. On the
quotient of size \(K\), the corresponding local Gram for the
\(A\)-constant component is the sum of these character outer
products restricted to the quotient. Its entries on individual
quotient positions are in the original physical scale.

In choosing the Hadamard order \(m\) that defines \(b=m^2\), take
the grid step to be a multiple of both the original dyadic step
and \(e^2(e-1)(K-64)\). This increases the step by only a
polynomial in \(s\), hence it is still \(n^{o(1)}\) in the
width estimates. Every multiple of this step up to \(n\) remains
a Hadamard order by the original grid theorem. All scale, budget
and support estimates used above therefore still hold.

For each of the five amplitudes, each mixing row and each fiber,
take any feasible sign filling on the \(K\) quotient positions as
constructed above. Its raw scores on the original \(s\) positions
are the prescribed \(P_i,Q_i\); the other 62 scores vanish.
Identify the \(e\) positions of each of the 64 quotient cells with
the finite field of order \(e\), and give the cells distinct field
labels \(c\), possible for all sufficiently large \(s\). Over the
\(b\) Hadamard modulation rows use every permutation tuple
\[
       y\longmapsto a y+d+c f,\qquad
       a\in\mathbb F_e^\times,\quad d,f\in\mathbb F_e,
\]
the same number of times. After permuting, multiply the local
word by its required Hadamard modulation sign. Then take the
original \(e\) translations as in (5). The tuples are transitive
on ordered pairs of unequal positions in one cell. On two
different cells their shifts are jointly uniform because
\((d,f)\mapsto(d+cf,d+c'f)\) is bijective. Thus within one
fiber their empirical second moment equals that of uniform
independent permutations within each cell. The Hadamard modulation
sign cancels in this local product. All raw first-pair scores and
their modulations persist. The translation averaging in (5) still
kills every first-pair cross term outside the 64-cell space.

It follows that the local Gram of these \(S\) rows is the prescribed
one on the first pair. On that pair the off-diagonal entry is zero,
as is also seen from the diagonal of \(U^{\mathsf T}V\). Its
remaining 62 cell-constant scores vanish. On each zero-sum space
within a cell its Gram is scalar by the ordered-pair transitivity,
with zero cross terms between distinct cells. The scalar is the
same in all 64 cells: a column of the matrix of cell means has
entries \((P_i p_1(c)+Q_i q_1(c))/s\), and its squared norm is
independent of \(c\) since the summed \(P_i Q_i\) is zero.
The slice variance is determined by this squared norm. Dividing
the common scalar by \(K\) to obtain the multiplicity of a pure
quotient character gives
\[
                j=\frac{S-ub-ub/t}{K-64}.
\]
This follows also by taking the trace on all quotient coordinates.
It is an integer because \(K-64\) divides \(b\) and \(t\) divides
\(u\). Moreover \(j=(5/64+o(1))r\), whereas \(ub\sim r\).

Subtract these empirically attained multiplicities from (6) for
the characters trivial on \(A\). The remaining multiplicities
are nonnegative integers: zero on the first pair, unmodified on
the other 62 cell-constant frequencies, and \(ub-j\) on all other
quotient characters. Their sum is the number of remaining slots
in this fiber after removing the special rows and the list positions
assigned to characters nontrivial on \(A\). The latter occupied
exactly \(ub\) slots per assigned character, since every outer
mask has column weight \(u/q\).

Assign the residual frequencies separately in each spatial fiber.
At a list-dummy position, one choice of frequency must cover all
\(q\) Walsh coding rows in that batch, with its original dummy code
sign and Hadamard modulation. Each of the \(P\) padding rows permits
an individual choice. To meet the required integer histogram, first
reserve each multiplicity modulo \(q\) for individual assignments.
This uses fewer than \(Kq\) slots and \(P\gg Kq\); complete the
individual allocation in groups of \(q\), and use the remaining
groups as the dummy assignments. Divisibility of the total after
deducting \(P\) follows from the dummy batch size. The resulting
physical rows consist of signs. Each new dummy uses the same spare
Walsh code throughout its group, so its cross products with all
targeted list frequencies still cancel even between different
spatial fibers. None of the reassigned frequencies is on the first
pair. The local Gram now agrees exactly with (6) on every fiber,
and (5) with its first-pair assertion still holds. Correlations
between distinct fibers remain to be controlled.

The same argument can incorporate most of the inner dimension in each
block of orthogonal columns. Factor \(m=Cm_0\), where both factors
are Hadamard orders, \(C=n^{o(1)}\) is a multiple of
\(e^2(e-1)(K-64)\), and \(m_0=n^{1/4+o(1)}\). For instance choose
\(C\) to be the product of this multiple and the original uniform
dyadic grid step, and take \(m_0\) on that same grid below the target
divided by \(C\). The resulting step for \(m\) is still \(n^{o(1)}\).
Take the tensor product for the order-\(m\) Hadamard matrix of the
core. Its symmetric inner matrix then factors as
\(D_b=D_{C^2}\otimes D_{b'}\) up to reindexing, where \(b'=m_0^2\).
Use a Hadamard modulation \(H_{C^2}\otimes H_{b'}\) in the border.

Fix an outer index and the \(C^2\) part of \(\beta\). On all
remaining \(b'\) coordinates, the local target just computed
tensors with \(I_{b'}\), except that the \(+4w\) in (6) now
multiplies \(D_{b'}\). This follows by repeating the outer support
calculation giving (6), using the positive diagonal of \(D_{C^2}\).
Schedule the special spatial permutations only through the
\(C^2\) modulation rows. Each spatial filling then occurs through
a complete \(H_{b'}\) modulation, which gives \(I_{b'}\) in the
local second moments. The original list masks likewise give
\(I_{b'}\). The exact counts on the newly matched directions are
therefore those computed above, each with this additional identity
factor.

Reserve the entire \(q_2\) contribution for the individual padding
rows. Its diagonal multiplicity is \(c+4w\), for
\(c=ub-\ell sbw\sim gb\), well below \(P\). On this segment take
a sign factor with Gram \(cI_{b'}+4wD_{b'}\), multiplied by the
spatial character \(q_2\). The matching construction of the
[grouped shear marking proof](grouped_shear_marking.md#an-exact-sign-factor-for-the-inner-gram)
supplies this factor: apply its argument with one dyadic index and
\(Q=c/m_0\). Here \(m_0\) divides \(c\), \(Q\gg m_0+w\), and
the remaining partial-frame widths are sufficiently large multiples
of four as in that proof.

Each other residual multiplicity is a multiple of \(b'\), since
\(K-64\) divides \(C^2\). Assign its words in orthogonal modulation
groups of \(b'\) at a time. A list dummy now receives a common
frequency for all \(q b'\) rows of its Walsh code and inner
modulation, and all individual padding allocations outside the
reserved segment use a full \(b'\)-row modulation. The allocation
argument still works, since \(P-(c+4w)\gg K q b'\). Make the choices
per outer index and first inner coordinate, as before. Thus (5) and
the first-pair equations coexist with an exact physical Gram on
each principal block of \(\ell s b'=n^{1/2+o(1)}\) native columns.
Distinct such blocks and the non-native borders still enter the
uniform failed-pair probability.
