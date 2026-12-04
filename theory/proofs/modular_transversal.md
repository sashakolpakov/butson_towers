# A decrease below cubic Gram energy on the mod-8 locus

Write \(F(Y)=\|YY^T-nI\|_F^2\) for the squared Gram error of an order-\(n\)
sign matrix. At every sufficiently large \(n=8L+4\) we construct a
fixed-margin starting matrix and a single rectangular sign flip.
The move preserves both margins and the row and column Gram congruences
modulo eight. Its output satisfies

\[
   \max_{i\ne j}\max\{|(YY^T)_{ij}|, |(Y^TY)_{ij}|\}
       \le n^{o(1)},\qquad F(Y)\le n^{2+o(1)} .
\]

Every starting matrix has \(F\ge(4L-4)(n-4)^2\). Thus the ratio of
final to initial energy is at most \(n^{-1+o(1)}\).
The bound holds for every allowed crop of the symmetric source. A
different source below uses a random crop and gives a weaker bound
with probability at least \(1-n^{-2}\). The flip is determined by
the four types of the row and column labels. The estimates concern the
entire Gram matrix. The output still has a squared singular value at
most 4, and some inner products have absolute value eight.

## A symmetric source for the four types

Take a symmetric Hadamard matrix \(P\) of order \(L+g>L\), with
\(g=L^{o(1)}\), from the [symmetric order construction](symmetric_hadamard_orders.md).
Matching sign changes on both axes and, if necessary, a global sign
make the first row and column all ones.

There is a weaker independent source. Take a normalized Hadamard
matrix \(H\) of order \(h>\sqrt L+1\),
with \(h-\sqrt L=L^{o(1)}\), using the nearby-order theorem. On ordered
pairs of indices form the symmetric sign matrix

\[
       P_{(a,b),(c,d)}=H_{a,d}H_{c,b}.
\]

It has diagonal \(+1\), first row and column all ones, and row Gram
\(h^2I\), by factoring each dot product into a row and a column inner
product of \(H\). This option gives \(g=h^2-L\le L^{1/2+o(1)}\) and a
final energy bound \(n^{5/2+o(1)}\). It uses the unrestricted gap
theorem. [Mark, Theorem 6.1](https://aixiv.online/pdf/2611.00465)

In either source keep \(L\) indices chosen uniformly without replacement
among the nonfirst indices, keeping the same indices on both axes.
Write \(D\) for the principal submatrix, setting its diagonal entries
to \(+1\). This last step costs at most one edit per row.

With probability at least \(1-n^{-2}\), every row sum of \(D\) and
every inner product between distinct rows has magnitude at most
\(\delta=C(1+\sqrt{g\log n})\) for a suitable absolute constant.
Indeed, in the full source each row under consideration and each
product of two distinct such rows has sum zero. The deleted sum
consists of the border entry and a uniform sample of \(g-1\) signs.
Its expectation has absolute value at most one. The tail bound for
sampling without replacement is at most \(2\exp(-u^2/(2(g-1)))\) at
distance \(u\) from this mean. Apply it to all rows and row pairs of
the source before restricting to those retained. The forced positive
diagonal changes a pairwise inner product by at most four. The case
\(g=1\) has no random error. For the symmetric gap source there is
also a deterministic proof: deleting any \(g\) coordinates changes
each inner product and each ordinary row sum by at most \(g\).
One can therefore take \(\delta=g+4=L^{o(1)}\) for **every** principal
crop omitting the border. Symmetry gives the same column estimates.
[Hoeffding, §6](https://doi.org/10.1080/01621459.1963.10500830)

## Exact margins with few symmetric edits

For each of the bounded signed row sums used below we need a symmetric
sign matrix with diagonal \(+1\) and that row sum everywhere. If the
target sum is \(z\), this is a regular simple graph of degree
\((L+z)/2-1\) on the positive off-diagonal entries. Assume this degree
is integral and its product with \(L\) is even. From \(D\) we can
produce such a matrix with \(O(\delta)\) edits per line.

First adjust the number of positive edges to the required total. The
number of additions or removals is \(O(L\delta)\). At each edit take
both endpoints among vertices with \(O(\delta)\) past edits. Choosing
a sufficiently large absolute constant in this bound excludes at most
\(L/8\) vertices by the total budget. Every vertex still has
\(L/2+O(\delta)\) incident edges of either sign, up to the accumulated
load, so an eligible pair exists for large \(L\). This rule gives
\(O(\delta)\) load at every vertex. All degrees now differ from target
by \(O(\delta)\) with zero total difference.

For a surplus vertex \(i\) and a deficit vertex \(j\), replace edge
\(ia\) by \(ja\) at a third vertex \(a\). In \(D\) at least
\(L/4-O(\delta)\) vertices have the ordered sign pattern \((+,-)\)
against \(i,j\), by expanding \((1+D_{ia})(1-D_{ja})/4\). In this
phase each vertex serves as an endpoint at most \(O(\delta)\) times,
since its degree approaches the target monotonically. There are
\(O(L\delta)\) transfers in total. Exclude intermediates with more
than a sufficiently large constant times \(\delta\) previous uses,
so at most \(L/8\) are excluded. On this rule the edit load maintained
at both endpoints is \(O(\delta)\), costing only \(O(\delta)\) further
candidates from the original pattern. For large \(L\) an eligible
intermediate remains at every step. This proves the edit bound and
constructs the required matrix. For a bounded control outside this
count estimate, a surplus and a deficit differ in degree by at least
two, which also guarantees some intermediate.

## The move and both Gram estimates

Use the paired core and the transpose conventions of the
[mod-8 construction](modular_pair_walk.md#flipping-one-entry-of-every-ordinary-two-by-two-block).
It has four special rows and columns (including the all-one border)
and \(N=4L\) ordinary labels, each appearing twice. Write \(b\) for
the distinguished type and order the remaining three types cyclically.
Let \(t=0\) for even \(L\), \(t=-1\) for \(L=1\bmod4\), and \(t=1\)
for \(L=3\bmod4\). From the preceding lemma construct close copies
\(A,B\) of \(D\), both with positive diagonal, having signed row sums
\(3t\) and \(-t\), respectively. At odd \(L\) the two required graph
degrees are even by these choices of \(t\).

Form the type matrix \(C\). Its distinguished diagonal block is \(A\),
the other three diagonal blocks are \(-B\), and each block incident
to the distinguished type off the diagonal is \(B\). Put \(B\) on the
three forward edges of the cycle and \(-B\) on their reverses.
Every row and column sum of \(C\) is zero. Each individual block has
constant row and column sums of absolute value at most three.
Replacing \(A,B\) by \(D\) gives \(W\otimes D\), where \(W\) is the
order-four Hadamard matrix with an all-one border, negative
nonborder diagonal, and a directed three-cycle of positive entries.
Each line of \(C\) differs from the corresponding line of \(W\otimes D\)
in \(O(\delta)\) cells. Hence every dot product between distinct rows
or columns of \(C\) is \(O(\delta)\).

As in the linked construction, take \(S_{ij}=(-1)^{c_i\cdot b}C_{ij}\),
where \(c_i\) is the type of label \(i\). The prescribed row sums,
diagonal and transpose signs make the indicated rectangle half full
on both sides, and the starter has the required orientation parity.
The flip is the binary transvection described there. Modulo two the
new binary core still satisfies \(GG^T=I\), hence \(G^TG=I\).
Together with both integer margins this gives both sign-Gram
congruences modulo eight.

The rectangle has \(N+2=n/2\) rows and as many columns, and the flip
changes \(n^2/4\) entries. There is also a fixed-margin path between
its endpoints using \(n/4\) exchanges of matchings on that rectangle.
Its ones and zeros are each a regular bipartite graph of degree \(n/4\).
Decompose each into that many disjoint perfect matchings by repeated
application of Hall's theorem. Remove one original matching of ones
and insert one original matching of zeros in each exchange. Every
exchange is legal in the state reached because earlier exchanges used
disjoint edges. The Gram and energy estimates here concern the
endpoints of this path.

Apart from its own diagonal block, an ordinary pair of rows \(i\)
now meets each pair of columns \(j\) in \(S_{ij}M_{a_i}\), where
\[
 M_0=\begin{pmatrix}-1&-1\\-1&1\end{pmatrix},\qquad
 M_1=\begin{pmatrix}1&-1\\1&1\end{pmatrix},\qquad a_i=c_i\cdot b.
\]
The matrix \(M_1\) is \(M_0\) with its rows exchanged and negated.
Thus, up to a signed row permutation in each pair, the ordinary square
is \(S\otimes M_0\) with changes confined to two cells per line inside
its own block. Its distinct row and column inner products are
\(O(\delta)\). Adding the four special coordinates costs at most four.
For an ordinary and a special index, the special signs are constant
on each combination of type and bit. Their inner product with an
ordinary line is therefore a sum of a bounded number of type-block
row or column sums of \(S\), plus bounded diagonal and border terms.
It is \(O(1)\). For two distinct special rows the initial inner product
is zero by the four equally frequent types and their order-four
border. If exactly one of the two rows is flipped, the changed
ordinary columns include one from every label, on which these special
rows had half their original ordinary inner product, zero. The special
columns add at most four to the change. The column argument is the
same. This proves the claimed peak estimate and hence \(F=O(n^2\delta^2)\).

Before the move at least \(N-4\) squared singular values equal 4,
giving the stated lower bound on \(F\). The [cross-correlations after
the flip](modular_pair_walk.md#flipping-one-entry-of-every-ordinary-two-by-two-block)
explain why further moves are necessary: for each pair of labels whose
types differ by \(b\), two specified correlations sum to eight. The
construction has \(F\ge256L^2\) after the flip, for every permissible
choice of \(C\). Thus the exponent two in the stronger energy
estimate is best possible for this rectangle.

### Which later moves could improve the exponent

Consider any further sequence of rectangle flips that selects whole
ordinary classes \((\text{type},\text{bit})\) on each axis. It can
choose special coordinates arbitrarily. The ordinary square will
still have entries \(S_{ij}\) times signs depending only on the two
classes, apart from the original paired diagonal corrections. Those
corrections occupy at most one cell per ordinary row and column, of
magnitude two, so their operator norm is at most two after any flips.

Take the eight-dimensional column space of vectors constant on each
ordinary class and zero on the four special coordinates. All eight
classes have size \(L\). On that space the ordinary bulk sends class
constants to class constants by an eight-by-eight matrix with entries
of absolute value at most three, since each type-block row sum of
\(S\) is constant and has that bound. Its operator norm is at most
24. Imposing zero output in the four special rows leaves a subspace
of dimension at least four. Every vector in it is stretched by at
most 26, or by at most two at even \(L\), where all block sums vanish.
The min-max principle therefore gives \(F\ge4(n-676)^2\) for
\(n>676\), and \(F\ge4(n-4)^2\) at even \(L\).
Thus any continuation that reaches \(o(n^2)\) energy must at some
point distinguish labels of the same type and bit. This conclusion
uses the particular block sums of the prepared source.

**One further transversal with arbitrary labels.** Even a second
rectangle that distinguishes labels within a type has a quadratic
energy floor if it again selects exactly one coordinate from each
ordinary pair and two of the three core special indices on each axis.
The statement here concerns the prepared source with bounded
type-block sums.

Let \(G'\) be the binary core after the first flip, and let \(u_1,v_1\)
be its first flip's row and column masks. Write \(b\) for their common
two-bit special mask, \(a_i=c_i\cdot b\) for the selected row bit and
zero for the selected column bit. A candidate second column mask \(v_2\)
has special part \(b'\) and one ordinary bit \(z_i\) per label.
Put \(p=\sum_i z_i\pmod2\). Its row mask is forced by mod-8
orthogonality. Indeed the binary mod-two Gram of
\(G'+u_2v_2^T\) equals that of \(G'\) exactly when
\((G'v_2)u_2^T=u_2(G'v_2)^T\), since \(v_2\) has even weight.
As \(G'\) is invertible and both masks are nonzero, this gives
\(u_2=G'v_2\).

For the original starter \(G\), the special part of \(Gv_2\) equals
\(b'\), since \(\sum_i c_i=0\). At label \(i\) its chosen row bit
is \(d_i=z_i+c_i\cdot b'+p\): the parity of the number of matching
orientation bits in the full row is \(p\), and the diagonal toggles
at bit \(z_i\). Now \(G'v_2=Gv_2+(b\cdot b'+p)u_1\). Adding \(u_1\)
would leave zero or two bits at each label. Thus the precise
candidate masks in this class satisfy
\[
    p=b\cdot b',\qquad u_2|_{\rm special}=b',\qquad
    d_i=z_i+c_i\cdot b'+p .
\]
They are legal exactly when every row and column of the restricted
binary rectangle has half its entries equal to one. This is an
integer test in addition to the parity test.

For instance, the uniform choices of \(z_i\) force \(b'=b\). Bit zero
undoes the first flip. Bit one gives the opposite transversal and is
always legal: the original starter is invariant under simultaneously
exchanging the two bits in all natural rows and columns, so the
opposite rectangle was half full along both axes before the first
move. Its intersection with the first rectangle is the two-by-two
special identity block, whose complement has the same margins.
After the opposite move, the two rows of each natural label agree at
all foreign ordinary columns. The inner product in every such pair
is \(n-O(1)\), giving energy \(\Omega(n^3)\).

For the general lower bound put \(k_i=d_i+a_i\). This bit indicates
whether the second move selects the first move's partner row at
label \(i\). Partition the four types into two matched pairs
\(\{c,c+b\}\). Within each union of \(2L\) labels choose a majority
value of \(k_i\), and let \(e\) be the total number of exceptions.
If \(k_i\ne k_j\) at matched labels, then each comparison
\(P_i\cdot Q_j,P_j\cdot Q_i\) compares two rows with the same
second-move selection status. Their inner products survive exactly;
one equals 8 by the first flip's formula. If the two types have
\(s,t\) labels with bit one, the number of such pairs is
\(L(s+t)-2st\ge(L/2)\min(s+t,2L-s-t)\). For \(s+t\le L\) this
follows from \(2st\le(s+t)^2/2\); complementing both bits covers
the other case. Including both orders in the squared Gram energy gives
\[
                         F(Y'')\ge64Le.
\]

A small exceptional set leaves a short direction. Replace \(k_i\) by
the two majority bits and define reference row and column masks
\(R_0,V_0\) by the same formulas for \(d_i,z_i\), keeping \(b',p\)
fixed. These are whole classes, and their reference flip need not
be legal. Each mask differs from the actual corresponding mask
\(R,V\) at \(2e\) ordinary coordinates. The preceding class-constant
argument supplies a unit vector \(x\), zero on the specials and
constant on each ordinary class, with reference image length at
most 26 and \(\|x\|_\infty\le L^{-1/2}\).

The first output has \(\|Y'\|_{\rm op}=O(\sqrt n)\). The symmetric
crop has norm at most the square root of its source order, apart
from at most two in norm from the diagonal edits. The bounded-load
regularization adds \(O(\delta)\) in operator norm by the row and
column absolute-sum bound. The four-by-four block construction,
the order-two Hadamard factor, the diagonal corrections and the
four special rows and columns then give the assertion.

Write \(D_R,D_V\) for diagonal projections onto selected coordinates.
The actual output is \(Y'-2D_RY'D_V\). In its difference from the
reference output, the term \(D_RY'(D_V-D_{V_0})x\) has norm
\(O(\sqrt n\sqrt{e/L})=O(\sqrt e)\).
The other term, \((D_R-D_{R_0})Y'D_{V_0}x\), has norm
\(O(\sqrt{e/L})\): its \(2e\) ordinary rows each see an entry
\(O(L^{-1/2})\), by the bounded type-block sums and single diagonal
correction. Thus for an absolute constant \(C\),
\[
                      \sigma_{\min}(Y'')\le26+C\sqrt e .
\]
For \(e\le\varepsilon n\) and sufficiently small fixed
\(\varepsilon>0\), this gives \(F(Y'')\ge n^2/4\) at large \(n\).
For \(e>\varepsilon n\), the surviving 8-correlations give the
same order of lower bound. Hence no single further transversal of
the specified form can take this prepared state to \(o(n^2)\)
energy. Sequences of label-dependent moves, and rectangles with
other support sizes in the natural pairs, remain outside this bound.

## Consequence at all sufficiently large multiples of four

Write \(n=e n_0\) where \(e\) is a power of two and \(n_0=4m\) with
\(m\) odd. At each order not already supplied by the dyadic Hadamard
construction, \(e=n^{o(1)}\) and \(m\) tends to infinity. Indeed the
dyadic result gives a function \(T(m)=O(\log m/\log\log m)\) such that
a matrix exists whenever \(\log_2(4e)\ge T(m)\). Tensor the mod-8 construction
at \(n_0\) with a normalized Sylvester matrix of order \(e\).
The lifted rectangle uses every fiber over each selected index on both
axes. It preserves the full margins. Each Gram defect is, up to a
permutation, \(e\) times the old defect tensored with the identity of
order \(e\). Thus \(F\) scales by \(e^3\), both peaks by \(e\), and
the new congruences hold modulo \(8e\). The deterministic crop gives
fixed-margin mod-8 endpoints with both peaks
\(n^{o(1)}\) and energy \(n^{2+o(1)}\) at every sufficiently
large multiple of four, using actual Hadamard endpoints on the dyadic
branch. A power-saving energy decrease at the remaining orders still
leaves positive energy. [Mark, Theorems 4.2 and 6.1](https://aixiv.online/pdf/2611.00465)

## Replay

The [bounded executor](../code/modular_transversal.py) verifies both
source Grams, margins, peak correlations, energies and Gram divisors.
From the repository root, run

    python -m theory.code.modular_transversal --length 127 --source-mode symmetric --seed 3

This uses a direct order-128 Sylvester source. At target order 1,020
the full Gram energy fell from 1,317,017,088 to 138,446,592 and the
peak fell from 1,008 to 128. Both Gram divisors at the endpoint were
eight. The square-source option at length 255 (seed 3) used order
16 before squaring. At target order 2,044 the energy fell from
8,590,135,808 to 67,273,984 and the peak from 2,032 to 32. These
checks use known source orders and neither endpoint is Hadamard.
