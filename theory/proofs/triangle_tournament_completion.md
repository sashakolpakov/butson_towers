# Protecting prescribed rows and columns of a skew sign matrix

Let \(v=4m-1\). Represent a tournament by its skew matrix \(S\), with
zero diagonal and \(S_{ij}=1\) if \(i\) points to \(j\). A regular
tournament satisfies \(S\mathbf1=0\). Its bordered sign matrix is
\[
  H=\begin{pmatrix}1&\mathbf1^{\mathsf T}\\-\mathbf1&I+S\end{pmatrix},
  \qquad HH^{\mathsf T}=H^{\mathsf T}H
    =(v+1)I_{v+1}+\begin{pmatrix}0&0\\0&F\end{pmatrix},
  \qquad F=SS^{\mathsf T}-(vI_v-J_v).
\]
Thus a vertex \(i\) with \(Fe_i=0\) gives a row orthogonal to every
other row of \(H\), and a column orthogonal to every other column.
The border already has both properties. A skew Hadamard completion
requires \(F=0\). [Reid and Brown on doubly regular tournaments](https://doi.org/10.1016/0097-3165(72)90098-2)

For every sufficiently large \(v=4m-1\), prescribe two complete
tournament rows with the required common edge, zero row sums and inner
product \(-1\). There is a finite distribution of regular tournaments
extending them in which both marked vertices have \(Fe_i=0\) in
every draw and \(\mathbb E F=0\) entrywise. An additional quadratic
identity holds in every draw on the four sign classes of the marked
rows. We first give a different construction with just one mark.
There the edges lie in blocks of at most eleven vertices and the
orientations of all blocks through the mark can be prescribed. The last
two sections allow more marks. When all sign patterns occur often enough,
one can reveal a new row and resample while keeping the exact conditional
mean Gram through nearly \(\log_2 v\) marked rows.

## A regular tournament assembled from triangles

If \(v\equiv1,3\bmod6\), decompose \(K_v\) into triangles. If
\(v\equiv5\bmod6\), choose eleven vertices and decompose all the
edges outside their complete graph into triangles. In the second
case the degrees of the graph to be decomposed are \(v-11\) and
\(v-1\), both even. It has \(\binom v2-55\) edges, a multiple of
three. In the first case \(K_v\) also has even degrees and its number
of edges is divisible by three. Both graphs have minimum degree at
least \(v-11\). The dense triangle decomposition theorem therefore
applies for all sufficiently large \(v\). Each vertex pair is now
in exactly one block, either a triangle or the block of size eleven.
[Barber, Kühn, Lo and Osthus on triangle decomposition](https://arxiv.org/abs/1410.5750)

Give each triangle a cyclic orientation. On the block of size eleven
use \(S_{xy}=\chi(y-x)\) over \(\mathbb F_{11}\), where \(\chi\) is
the quadratic character with \(\chi(0)=0\). Write \(S_B\) for either
local matrix, of size \(b=|B|\). It has zero row sums and satisfies
\(S_BS_B^{\mathsf T}=bI_b-J_b\). For the triangle this follows by
multiplying its three rows. At eleven, \(\chi(-1)=-1\) gives
skewness, and the distinct-row inner product is
\(\sum_z\chi(z-x)\chi(z-y)=-1\): away from \(y\), the quotient
\((z-x)/(z-y)\) runs once through every field element except 1.

Extend each block by zeros to the full vertex set and independently
multiply it by an equiprobable sign \(\epsilon_B\). Their sum \(S\)
is a regular tournament. For \(i\ne j\), let \(B_{ij}\) be their unique
common block. The part of \((SS^{\mathsf T})_{ij}\) from \(B_{ij}\)
is always \(-1\). Each remaining vertex \(x\) contributes one sign
times the product \(\epsilon_{B_{ix}}\epsilon_{B_{jx}}\). The two
blocks are distinct and their intersection is exactly \(\{x\}\).
Different \(x\) therefore give different unordered pairs of blocks.
These sign products have mean zero and are uncorrelated in pairs, so
\[
       \mathbb E F=0,\qquad
       \mathbb E F_{ij}^{\,2}=v-|B_{ij}|,\qquad
       \mathbb E\|F\|_F^2=\sum_{i\ne j}(v-|B_{ij}|).
\]
The last identity records the fluctuations around the exact mean.
Independent cyclic orientations on the blocks of a Steiner triple
system have also been used to construct random tournaments.
[Bučić, Long, Shapira and Sudakov on this random model](https://web.mat.bham.ac.uk/E.Long/Papers/Tournament%20quasirandomness%20from%20local%20counting.pdf#page=4)

## Prescribing all blocks through one vertex

Choose a vertex \(i\) in the eleven-vertex block when it is present.
Fix either orientation of every block through \(i\) and write
\(a_x=S_{ix}\) for \(x\ne i\). The two sign classes each have
\((v-1)/2=2m-1\) vertices. For any \(j\ne i\), the contribution
to \(F_{ij}\) outside \(B_{ij}\) is the sum, over triangles \(T\)
containing \(j\) but not \(i\), of \((S_Ta|_T)_j\), with \(S_T\)
in its selected orientation. A monochromatic triangle contributes
zero at all three vertices. In a mixed triangle the two vertices with
the same \(a\)-sign receive opposite contributions of size two. The
third vertex receives zero. Reversing this triangle interchanges
the two contributions.

Join the two equal-sign vertices in each mixed triangle by an edge.
These edges form two graphs, one on each sign class. For a vertex
\(j\) in either class, there are \(2m-2\) other vertices in that
class. The already prescribed block \(B_{ij}\) contains
\((|B_{ij}|-3)/2\) of them, an even number (zero or four). Of those
left, each monochromatic triangle through \(j\) accounts for two.
Every other one gives a distinct edge incident with \(j\). Thus each
degree is even. Orient an Euler tour in each nonempty connected
component and orient its mixed triangles according to these edges.
The contributions cancel at every vertex. Any orientations work on
the monochromatic triangles. The resulting \(F\) satisfies \(Fe_i=0\).

We can retain this pointwise guarantee and recover the exact mean
Gram. Take any such Euler solution and uniformly relabel vertices
within each of the two sign classes, fixing \(i\). This preserves the
marked row entry by entry. The relabeling transports the whole block
design; the Euler step itself works on the original fixed design.
For every solution, \(F\mathbf1=0\) and \(FS=SF\), by skewness and
regularity. Hence \(FSe_i=0\) as well. These three identities imply
that \(F\) kills both class indicators. In the relabeled average,
entries between classes are constant, as are off-diagonal entries
within a class. The diagonal is zero. Applying the average to the
two indicators shows that every constant is zero.

## Prescribing two complete rows

The next construction keeps two rows and their transposed columns
pointwise fixed. It chooses the remaining edges between four sets of
vertices and allows the triangle design to be discarded. Label the
marks \(i,j\) so that \(S_{ij}=1\). At a remaining vertex \(x\) put
\(s_x=S_{ix}\), \(t_x=S_{jx}\). Call the four cells \(A,B,C,D\)
in sign order \(++,+-,-+,--\). The two zero row sums and the inner
product \(-1\) give
\[
                |A|=|B|=|D|=m-1,\qquad |C|=m .
\]
Conversely nothing else about these prescribed rows will be used.

For \(x\) outside the marks, let \(d_G(x)=\sum_{y\in G}S_{xy}\)
for each of the four cells \(G\), including the zero diagonal.
Regularity at \(x\) and the two required inner products say that
the sums of \(S_{xy}\), \(s_yS_{xy}\) and \(t_yS_{xy}\) over the
unmarked \(y\) must be respectively \(s_x+t_x,\ t_x-1,\ -s_x-1\).
Prescribe the following four sums, where \(z_x\) is an integer:
\[
 \bigl(d_A(x),d_B(x),d_C(x),d_D(x)\bigr)
 =\left(z_x+\frac{t_x-1}{2},\,
        -z_x+\frac{s_x+t_x}{2},\,
        -z_x,\,
        z_x+\frac{s_x+1}{2}\right).
\]
Their three signed sums have precisely the required values. In fact
every integral solution is of this form, since \(z_x=-d_C(x)\).

Choose \(\sum_{x\in G}z_x=0\) in each cell, taking \(z_x\) odd on
the even-sized cells and even on the odd-sized cells. Then
\(d_G(x)\equiv |G|-[x\in G]\pmod2\), as required by its number of
summands. The totals inside each cell vanish. For different cells
the totals in the two directions are negatives. To see this set
\(z_x=0\) when computing totals. The nonzero sums per vertex are
\(+1\) from \(A\) to \(B,D\) and from \(B\) to \(D\), and \(-1\)
in the reverse directions. These three cells have equal size.

We record why these signed degree prescriptions can be attained.
Between disjoint cells of sizes \(a,b\), prescribe signed row and
column sums \(p_x,q_y\) of one sign matrix, negating the reverse
tournament sums for \(q_y\). Suppose their totals agree, their
parities match the lengths, and all absolute values are at most
\(\min(a,b)/2\). The integral bipartite flow criterion, applied after
turning a sign into a zero or one, requires for all row and column
subsets \(I,J\)
\[
  \sum_{x\in I}p_x-\sum_{y\in J}q_y
         \le |I|(b-|J|)+(a-|I|)|J|.
\]
Equal totals bound the left side by
\(\tfrac12\min(a,b)\min(|I|+|J|,a+b-|I|-|J|)\). For the other
side put \(u=|I|/a,\ w=|J|/b\); then
\(u+w-2uw\ge\tfrac12\min(u+w,2-u-w)\). This proves each cut
inequality. Integrality of the edge capacities gives a sign matrix.
Inside one cell of size \(a\), the signed scores sum to zero and
have parity \(a-1\). If their absolute values are at most \(a/2\),
the corresponding outdegrees \((a-1+d_G(x))/2\) are realized by
a tournament. Indeed, on a subset of size \(j\le a/2\) their sum is
at least \(\binom j2\); for \(j>a/2\) the upper bound on the sum
over its complement gives the same inequality. These inequalities
are sufficient by integral flow: assign each undirected edge a
unit to send to one endpoint, with the required outdegree as the
capacity at that vertex. The subset inequalities are exactly the
conditions for assigning every edge. The blocks can therefore be
filled independently whenever \(\max_x|z_x|+1\le(m-1)/2\).

To obtain the mean Gram after fixing both rows, more than these
three linear constraints on the cell sums is needed. Set \(w_i=w_j=0\)
and \(w_x=s_xt_x\) elsewhere. Its squared length is \(v-2\) and its
entries sum to \(-1\). The displayed cell sums give
\((Sw)_x=4z_x\) outside the marks, \((Sw)_i=1\), and \((Sw)_j=-1\).
Consequently
\[
                    w^{\mathsf T}Fw
                       =16\biggl(\sum_x z_x^2-m(m-1)\biggr).
\]
We can make this zero in every outcome. On every even-sized cell
start with as many \(+1\) as \(-1\); set \(z=0\) on the odd-sized
cells. The initial sum of squares is \(b=3(m-1)\) for \(m\) odd
and \(b=m\) for \(m\) even. In the first case \(m(m-1)-b=(m-1)(m-3)\);
in the second it equals \(m(m-2)\). Both differences are nonnegative
multiples of eight for large \(m\).

Divide \(M=(m(m-1)-b)/8\) into 64 nonnegative integers differing by
at most one. By the four-square theorem each is a sum of four squares
\(h^2\). For each of the resulting 256 terms put \(+2h,-2h\) at a
fresh pair of vertices in a single odd-sized cell. This adds \(8h^2\)
to the sum of squares while preserving every parity and cell sum.
There is room for the 512 vertices for large \(m\). Also
\(|2h|\le2\sqrt{M/64+1}<m/5\) for large \(m\). The degree
construction therefore realizes all these choices and gives
\(Fe_i=Fe_j=0\) and \(w^{\mathsf T}Fw=0\) exactly.

Finally relabel uniformly and independently within each of the four
cells. For each resulting tournament \(F\) kills \(\mathbf1,e_i,e_j\)
and also \(Se_i,Se_j\). On the four-dimensional space of vectors
constant on unmarked cells and zero on the marks, the averaged \(F\)
therefore kills the three functions \(1,s,t\): their extensions to
the marks differ from known null vectors only at \(i,j\). The average
preserves that space by permutation symmetry and is symmetric on it.
The remaining function \(w=st\) is linearly independent of the other
three. Since \(w^{\mathsf T}Fw=0\) in every draw, the restriction of
the average is zero on the entire space. Its entries are constant on
each pair of different cells and off the diagonal within each cell.
Its diagonal is zero, so killing all four cell indicators forces
every entry to vanish. This proves the exact conditional mean. The
proof supplies three fully orthogonal rows and columns including the
border in each draw. Exact orthogonality of all the unmarked rows
simultaneously remains open.

## Protecting a growing set of prescribed vertices

Let \(t\ge1\) complete tournament rows be prescribed at distinct
vertices, agreeing on their common edges. Assume they have zero sums
and mutual inner products \(-1\). Each unmarked vertex has a sign
type \(\sigma\in\{-1,1\}^t\) in those rows. Write \(f_\sigma\) for
its multiplicity. In this section take the minimum only over the occurring
types. Suppose these types include the all-positive pattern and every
pattern with a single minus sign. If
\[
              f_{\min}=\min_\sigma f_\sigma\ge64(t+1)^2\sqrt v ,
\]
there is a regular tournament extending the prescription with
\(Fe_i=0\) at **every** marked vertex. The signs stay in their
prescribed positions. At every sufficiently large \(v=4m-1\) one can
choose at least \(\tfrac12\log_2 v-O(\log\log v)\) such vertices
successively with all types present, and then complete all remaining
edges. The next section constructs a law with a prescribed mean Gram.

**Individual margins.** Put \(k=t+1,\ N=v-t\), let \(d\le 2^t\) count the occurring types, and let
\(A\) be the skew tournament on the marks. Include the border as
one more mark in \(H-I\). Its marked corner and the distinct columns
of the marked-to-unmarked block are
\[
 Q=\begin{pmatrix}0&\mathbf1^{\mathsf T}\\-\mathbf1&A\end{pmatrix},
 \qquad u_\sigma=(1,\sigma)^{\mathsf T}.
\]
Let \(W\) have columns \(u_\sigma\), and \(D=\operatorname{diag}(f_\sigma)\).
The hypotheses give \(WDW^{\mathsf T}=vI_k+Q^2\), the Gram still
required after the marked corner is removed. For an unmarked vertex
\(x\) of type \(\sigma\), let \(d_x\in\mathbb Z^d\) list its signed
sums on the unmarked cells. Orthogonality against every marked row,
including the border, is exactly \(W d_x=Q u_\sigma\).

Use binary columns \(V_\sigma=(1,(1-\sigma)/2)^{\mathsf T}\). Thus
\(V=LW\) with \(L(z_0,z_1,\ldots,z_t)=(z_0,(z_0-z_1)/2,\ldots,
(z_0-z_t)/2)\). Put \(T_\sigma=LQ u_\sigma\); its entries are
integers of absolute value at most \(t\). The matrix \(V\) has an
integer right inverse \(R\) supported on the zero bit pattern and
the \(t\) unit patterns. For \(y=(y_0,\ldots,y_t)\), place \(y_i\)
at the \(i\)th unit pattern and \(y_0-\sum_{i=1}^t y_i\) at the
zero pattern. Each row of \(R\) has absolute sum at most \(k\).

Let \(p_\sigma\) be the zero-one vector with entries
\((p_\sigma)_\tau\equiv f_\tau-[\sigma=\tau]\bmod2\). These are
the required parities for \(d_x\). We check \(Vp_\sigma\equiv
T_\sigma\bmod2\). For the first coordinate \(N-1\equiv t\bmod2\).
For a binary coordinate \(i\) set \(a_i=\sum_h A_{ih}\); the unmarked
part of the \(i\)th row contains \(M_i=(N+a_i)/2\) minus signs.
Twice the difference between \((T_\sigma)_i\) and
\(M_i-(1-\sigma_i)/2\) is
\[
   \sum_{h\ne i}(1-A_{ih})\sigma_h+2-N-a_i
     \equiv 2t+1-v-2a_i\equiv3-v\equiv0\pmod4 .
\]
Here there are \((t-1-a_i)/2\) incoming marked edges and
\(a_i\equiv t-1\bmod2\). Thus one choice before imposing size
bounds is
\[
   d_\sigma^0=p_\sigma+R(T_\sigma-Vp_\sigma),\qquad
   Vd_\sigma^0=T_\sigma,\qquad
   \|d_\sigma^0\|_\infty\le1+k(t+d).
\]

**Skew totals between cells.** Let \(T\) have columns \(T_\sigma\)
and put \(B=DT^{\mathsf T}\). Then \(VB\) is skew, since it equals
\(L(WDW^{\mathsf T})Q^{\mathsf T}L^{\mathsf T}\) and \(vI+Q^2\)
commutes with \(Q\). Choose a skew integer matrix \(A_0\) with entries
of absolute value at most one and with off-diagonal parities
\((A_0)_{\sigma\tau}\equiv f_\sigma f_\tau\bmod2\).
Each row has the parities of \(f_\sigma p_\sigma\), including its
zero diagonal since \(f_\sigma(f_\sigma-1)\) is even. Hence
\(E=(B-A_0V^{\mathsf T})/2\) is integral and \(VE\) is skew. Put
\[
 Z=ER^{\mathsf T}-RE^{\mathsf T}-R(VE)R^{\mathsf T},
         \qquad A_*=A_0+2Z .
\]
Both are skew. Multiplying on the right by \(V^{\mathsf T}\) gives
\(ZV^{\mathsf T}=E\), so \(A_*V^{\mathsf T}=B\).
In row \(\sigma\), each entry of \(E\) is at most
\((t f_\sigma+d)/2\) in absolute value. Summing over all types
bounds every entry of \(VE\) by \((tN+d^2)/2\). We have
\(d\le v/f_{\min}\) and \(d^2\le v\), hence the row bound on \(R\)
gives \(\max_{\sigma,\tau}|(A_*)_{\sigma\tau}|\le4k^3 v\).

**Splitting the totals among vertices.** Write \(a_\sigma\) for the
\(\sigma\)th row of \(A_*\), viewed as a column vector. Then
\((a_\sigma-f_\sigma d_\sigma^0)/2\) is an integer vector in \(\ker V\).
For each type \(\tau\) outside the \(k\) pivot types let
\(g_\tau=e_\tau-RV_\tau\). These vectors form an integral basis of
the kernel: their nonpivot coordinates form an identity matrix and
a null vector supported only on the pivots is zero. Every entry
has magnitude at most \(k\). Divide each coefficient of the kernel
vector among the \(f_\sigma\) vertices in integers differing by at
most one. For each vertex start with \(d_\sigma^0\), then add twice
its shares of the \(g_\tau\). The resulting \(d_x\) sum to
\(a_\sigma\), with all parities and equations preserved. Each entry
differs from its cell average by at most \(2kd\), so
\[
       \|d_x\|_\infty\le4k^3 v/f_{\min}+2kd\le f_{\min}/2.
\]
The last bound uses \(d\le v/f_{\min}\) and the stated hypothesis on
\(f_{\min}\). The bipartite and tournament flows in the preceding
section realize all these margins, proving the extension.

**Choosing the marks.** Start with a single cell of size \(v\) and
make the first marked row balanced. At a later step select an
unmarked \(x\) of type \(\sigma\). Give its row the cell sums
\(d_\sigma^0\), assigning the prescribed numbers of each sign to
the other vertices in each cell. Skewness determines the opposite
entries. Parity makes the counts integral; \(Vd_\sigma^0=T_\sigma\)
gives the required row sum and all prescribed inner products. As long
as the bound is positive, the least new cell size satisfies
\[
                   f_{t+1}\ge(f_t-1-3(t+1)2^t)/2 .
\]
Induction gives \(f_t\ge v/2^t-4(t+1)2^t\), also valid at the
first step. For all large \(v\) this stays above \(64(t+1)^2\sqrt v\)
through \(t=\lfloor\tfrac12\log_2 v-3\log_2\log_2 v\rfloor\).
Fill the remaining edges by the flow construction. Every star already
chosen stays fixed when the next one is prescribed.

## The conditional mean Gram with prescribed stars

Keep the same \(t\) marked stars. For all sufficiently large \(v\),
either of the following hypotheses gives a finite law of tournaments
with every marked star fixed in its original positions, \(Fe_i=0\)
for every mark in every draw, and \(\mathbb E F=0\) entrywise.

* If every one of the \(2^t\) types occurs, it suffices that
  \(f_{\min}\ge512(t+1)\).
* For an arbitrary set of \(d\) occurring types, it suffices that
  \(f_{\min}\ge256v^{3/4}\) and that \(V\) have an integer right inverse
  \(R\) with every row of absolute sum at most \(k=t+1\), and every column
  of absolute sum at most two. The zero and single-bit patterns suffice.
  Another choice uses the zero pattern and disjoint pairs of patterns
  whose differences give the \(t\) coordinate vectors, all avoiding
  the zero pattern. Put a unit weight on the zero pattern for the first
  coordinate, and opposite weights on each pair for its coordinate.
  For these disjoint pairs the weaker bound \(f_{\min}\ge64\sqrt v\) suffices.

The first assertion permits successive conditioning through
\(\lfloor\log_2 v-\log_2\log_2 v-12\rfloor\) marks. After drawing a
square, select **any** unmarked vertex and keep its complete star.
At the next step the law can be replaced while preserving all the
stars kept so far. The law constructed at that step has the same
mean Gram. The laws at different steps need not be the conditionals
of a single original distribution.

**Integer directions.** Choose a matrix \(G\) with integer columns
generating \(\ker V\cap\mathbb Z^d\). Write \(q\) for its number of
columns, \(\rho=\max_i\sum_j|G_{ij}|\) and \(s=\|G\|_2^2\), with
the Euclidean operator norm. In the sparse case \(G=I-RV\) has at
most \(d\) columns. It maps into the kernel and acts identically on it,
including its integer points. Its largest absolute row and column sums
are at most \(1+kd\) and \(1+2k\), respectively, so
\(s\le(1+kd)(1+2k)\).

On the full cube use the [bounded-incidence square faces](rich_prefix_extension.md#a-basis-of-square-faces-with-at-most-eight-faces-at-each-vertex).
Here \(q=d-k,\ \rho\le8,\ s\le32\). For the integral assertion in this
use of the face construction, split a null vector into its two layers.
In either layer its total sum is zero, and its old bit sums are integers.
The new vertical squares, one per old bit, have first-layer bit sums
equal to the signed coordinate vectors. Subtract integer multiples
of them to kill all the first-layer sums, which kills the other
layer's bit sums too. The two remaining integral restrictions belong
to the corresponding old kernels. Induction from the one-point cube
proves integral generation.

**Rounding the skew totals.** Let \(P=WDW^{\mathsf T}=vI+Q^2\). Under
either hypothesis \(v\ge 2k^2\), so \(P\) is positive definite and
\(\|P^{-1}\|_2\le2/v\), since \(\|Q\|_2\le k\). The real skew matrix
\[
 A^\circ=-DW^{\mathsf T}P^{-1}QWD
\]
satisfies \(A^\circ W^{\mathsf T}=-DW^{\mathsf T}Q\). The integer
matrix \(A_*\) constructed above has the same action. In the sparse
case its construction only uses \(VR=I\); its earlier size bound
is unnecessary here. The skew difference can be written
\(A_*-A^\circ=GUG^{\mathsf T}\) for a real skew \(U\): choose a
linear right inverse of \(G\) on its image and apply it to both sides
of this difference. Independently round each strictly upper entry of
\(U\) to one of its two surrounding even integers, with its original
mean. Fill the lower entries by skewness, obtaining \(\widehat U\).
The error \(\Delta=U-\widehat U\) has entries of absolute value at
most two and variance at most one; \(\mathbb E\Delta^{\mathsf T}\Delta
\preceq qI\) by independence and centering. Set
\[
 A'=A_*-G\widehat U G^{\mathsf T}=A^\circ+B',\qquad
 B'=G\Delta G^{\mathsf T}.
\]
This preserves skewness, all parities and all linear equations.
In particular \(\mathbb E B'=0\), \(|B'_{ij}|\le2\rho^2\), and
\[
 \mathbb E(B'^{\mathsf T}D^{-1}B')\preceq s^2 q I/f_{\min}.
\]
These bounds also hold when \(q=0\), taking \(G\) empty.

**Rounding the individual margins.** Conditional on \(A'\), let
\(a_\sigma\) be its \(\sigma\)th row as a column and express
\((a_\sigma-f_\sigma d_\sigma^0)/2=G c_\sigma\) with integer
coefficients. At each coefficient distribute its integer value among
the \(f_\sigma\) vertices in shares differing by at most one, choosing
the subset receiving the higher share uniformly. Use independent
subsets for different coefficients. Adding twice each vertex's
shares, multiplied by \(G\), to \(d_\sigma^0\) gives a vector \(b_x\)
with the required parities and equations. Its conditional mean is
\(a_\sigma/f_\sigma\), its conditional covariance is at most
\(GG^{\mathsf T}\), and the difference from that mean is bounded
coordinatewise by \(2\rho\). The vectors in each cell sum to its
prescribed aggregate exactly. Consequently
\[
 \Gamma=\mathbb E\sum_x b_x b_x^{\mathsf T}
       =(A^\circ)^{\mathsf T}D^{-1}A^\circ+R_0,\qquad
 0\preceq R_0\preceq(s^2q/f_{\min}+vs)I,\qquad R_0W^{\mathsf T}=0 .
\]
The mixed terms vanish first by centering within each cell, then by
\(\mathbb EB'=0\).

**Supplying the remaining second moment.** The target is
\(K=vD-DW^{\mathsf T}WD\). Let \(Z\) have the \(d\) unmarked cell
indicators as columns, with zeros at the marks and border. The required Gram
of \((H-I)Z\) is \(vZ^{\mathsf T}Z=vD\). The marked coordinates contribute
\(DW^{\mathsf T}WD\); the unmarked ones contribute
\(\sum_x d_xd_x^{\mathsf T}\). Commuting \(P^{-1}\) with \(Q\) gives
\[
 K-(A^\circ)^{\mathsf T}D^{-1}A^\circ
     =v(D-DW^{\mathsf T}P^{-1}WD).
\]
This matrix kills \(W^{\mathsf T}\). On \(\ker W\) it is at least
\(vf_{\min} I\), since its quadratic form at \(y\), divided by \(v\), is
\(\min_z (y-W^{\mathsf T}z)^{\mathsf T}D(y-W^{\mathsf T}z)\), and
\(y\) is orthogonal to every \(W^{\mathsf T}z\).

Pair \(2h=\sum_\sigma 2\lfloor f_\sigma/2\rfloor\) vertices inside
their respective cells, leaving at most one out per cell. We have
\(v/2\le2h\le v\). Then
\[
 M=(K-\Gamma)/(2h),\qquad M-GG^{\mathsf T}\succeq0,\qquad
 MW^{\mathsf T}=0,\qquad M_{\tau\tau}\le2f_\tau.
\]
For positivity it suffices that \(f_{\min}>2s+s^2q/(vf_{\min})\).
On the cube \(s\le32,\ q\le d\le v/f_{\min}\). In the sparse case
\(k\le d\le v/f_{\min}\), whence \(s\le6d^3\) and \(f_{\min}\ge
256v^{3/4}\) gives the inequality. The diagonal bound follows from
\(K\preceq vD\).

Put \(C=(M-GG^{\mathsf T})^{1/2}\). To obtain a centered vector in
the kernel with covariance \(CC^{\mathsf T}\) and uniformly small
coordinates, take the first \(d\) columns of a Walsh matrix of width
\(b=2^{\lceil\log_2 d\rceil}\). Switch its columns by a single fixed
choice of signs and take a uniform row \(\xi\) with an independent
overall sign. For any such choice \(\mathbb E\xi\xi^{\mathsf T}=I\).
One can arrange that \(y=C\xi\) always satisfies
\[
                 |y_\tau|\le\sqrt{8 f_\tau\log(4bd)} .
\]
Indeed, under independent random column switches each of the \(bd\)
linear forms has a sign-sum tail bounded by
\(2\exp(-u^2/(4f_\tau))\), since its squared coefficient norm is
at most \(2f_\tau\). The union bound gives the stated fixed choice.
On the full cube \(b=d=2^t\); the same argument with threshold
\(\sqrt{8kf_\tau}\) works, since \(2d^2e^{-2k}<1\).

Write \(y=2Gz\). Independently round each \(z_j\) to an integer
with its original mean, variance exactly \(1/4\), and error at most
two. Mix rounding to its two nearest surrounding integers with
rounding to the two integers one step farther out. Their variances
bracket \(1/4\), also when \(z_j\) is itself an integer.
The resulting \(g\in2G\mathbb Z^q\) has mean zero, covariance \(M\)
and coordinatewise rounding error at most \(4\rho\). For each pair
add \(g,-g\) to its two baseline vectors \(b_x\), independently of
the baseline. Thus neither the cell totals nor any marginal parity
or linear equation changes. The new \(d_x\) satisfy
\(\mathbb E\sum_x d_xd_x^{\mathsf T}=\Gamma+2hM=K\). The mixed
terms vanish conditionally on the baseline.

**Capacity and averaging.** From \(\|Q\|_2\le k\) and
\(\|u_\sigma\|_2=\sqrt{k}\),
\[
 |d_{x,\tau}|\le {2k^2 f_\tau\over v}
      + {2\rho^2\over f_{\min}}+6\rho+\sqrt{8 f_\tau\log(4bd)} .
\]
On the cube use \(\sqrt{8kf_\tau}\) as the last term. There
\(f_{\min}\ge512k\), \(v\ge d f_{\min}\) and \(k\le d\), so the
sum is at most \(f_\tau/2\). In the sparse case \(k\le d\le
v^{1/4}/256\) and \(\rho\le1+kd\), so each term is \(o(f_\tau)\)
uniformly. These coordinatewise bounds suffice for all the flows.
For a block of dimensions \(a,b\) the row sums have magnitude
at most \(b/2\) and the column sums at most \(a/2\).
In the earlier cut proof the left side is then bounded by
\((ab/2)\min(u+w,2-u-w)\), giving exactly the same cut inequality.
Internal tournaments have the same bound as before.

Fill each block with any realization and relabel uniformly inside
each cell. This fixes every marked row and column pointwise.
All entries of the defect on those axes vanish. The target second
moment says that the average defect summed over each ordered pair
of cells is zero. Its entries are constant across a cross-cell
block and constant off the diagonal inside a cell. The diagonal
is identically zero. The resulting mean defect therefore vanishes
entry by entry.

**Sparse stars with disjoint difference pairs.** Suppose the zero type is
present and, away from it, there are \(t\) disjoint pairs of types
differing in just their prescribed coordinate. In this case a smaller
integer generating matrix norm gives the same mean Gram whenever
\(f_{\min}\ge64\sqrt v\). Let \(e_0\) be the basis vector for the zero
type. Write \(\Delta\) for the \(d\)-by-\(t\) matrix of signed pair
differences in the right inverse \(R=(e_0,\Delta)\), so
\(\Delta^{\mathsf T}\Delta=2I\) and \(\Delta^{\mathsf T}e_0=0\).
Write \(W'\) for \(W\) without its first row. The lower part of \(V\)
is \((\mathbf1\mathbf1^{\mathsf T}-W')/2\). Hence
\[
 I-RV=I+\tfrac12\Delta W'
       -(e_0+\tfrac12\Delta\mathbf1)\mathbf1^{\mathsf T}.
\]
For any ordering of the \(d\) types, form the unimodular integer matrix
\(U\) with columns \(e_j-e_{j+1}\) for \(1\le j<d\) and \(e_d\)
last. Every row and column has absolute sum at most two, giving
\(\|U\|_2\le2\). Also \(\mathbf1^{\mathsf T}U=e_d^{\mathsf T}\).
The integer generator \(G=(I-RV)U\) therefore has
\[
 \|G\|_2\le 2+\sqrt{2v/f_{\min}}+\sqrt{1+t/2},
 \qquad \rho\le 2(d+1).
\]
Here \(f_{\min}WW^{\mathsf T}\preceq P\preceq vI\), and each row of
\(R\) has absolute sum at most one. With \(u=v/f_{\min}\ge d\ge k\)
this gives \(s=\|G\|_2^2\le25u\), \(q=d\le u\), and \(\rho\le4u\).
Since \(u/f_{\min}\le1/4096\), the covariance bound
\(2s+s^2q/(vf_{\min})<f_{\min}\) holds for all large \(v\).
In the capacity inequality, the first term is at most
\(2f_\tau/4096\), the second and third together are at most
\((32/4096^2+24/4096)f_\tau\), and the square-root term is
\(o(f_\tau)\) uniformly. Thus the same paired law and flows apply.
This improvement uses the disjoint differences only for estimating
the generator norm.

**Successive revelations on the cube.** Write \(L=\log_2 v\) and
let \(f_t\) denote the least cell size after \(t\) marked stars.
Revealing another row splits a cell of size \(f\) into two parts,
each of size at least
\[
 \tfrac12\bigl[(1-2k^2/v)f-\sqrt{8kf}-49-128/f_t\bigr].
\]
Here the selected vertex itself is omitted. A balanced first row
starts the recurrence with \(f_1=(v-1)/2\). When \(k\le L\) and
\(f_t\ge512L\), taking square roots gives
\[
 \sqrt{f_{t+1}}\ \ge\
     (1-2L^2/v)\sqrt{f_t/2}-5\sqrt L
\]
for large \(v\): use \(\sqrt{1-u}\ge1-u\) for \(0\le u\le1\)
and replace \(f\) by \(f_t\) in the increasing lower bound.
Over at most \(L\) steps the product of the multiplicative losses
is \(1-O(L^3/v)\), and the additive loss is at most
\(5\sqrt L/(1-1/\sqrt2)<18\sqrt L\). Consequently
\(\sqrt{f_t}\ge(1-o(1))\sqrt{v/2^t}-18\sqrt L\) as long
as the recurrence has been applicable. Up to the stated cutoff
the leading term is at least \((64-o(1))\sqrt L\), which keeps
\(f_t>512L\) and closes the induction. This yields a succession
of prescribed stars and exact conditional mean Grams. It leaves
the correlations between the remaining individual vertices free.

## Independent block reversals rarely give a full Hadamard matrix

Fix any of the triangle decompositions above, including the one with
an eleven-vertex block. Orient each block independently by a fair sign.
The probability that the entire bordered matrix is Hadamard satisfies
\[
              \Pr(F=0)\ \le\ 2^{-v^2/192+O(v)} .
\]
The constant in the error term is independent of the design. The same
bound holds if one first chooses the design at random. Earlier in
the note, the edges left after prescribing stars could be filled
dependently. The estimate here concerns the independent reversals.

Reveal the orientation of the eleven-vertex block first if there is
one. Next reveal complete tournament rows, exposing the signs of
all their incident triangles. Suppose \(t\) distinct rows \(r_i\)
have been revealed and have the pairwise inner products required of a
solution. They each sum to zero and have squared norm \(v-1\), so the
matrix \(X\) of these rows satisfies \(XX^{\mathsf T}=vI_t-J_t\).

For each vertex \(j\), every unexposed incident triangle gives a
disjoint pair \(x,y\) of its other vertices. Its reversal contributes
a sign times the column \(X(e_x-e_y)\) to the list of correlations of
row \(j\) with the revealed rows. Let \(M_j\) collect those columns,
up to their fixed signs. The disjoint endpoint pairs give
\(\|M_j\|_2^2\le2v\). On a previously revealed vertex \(M_j\) is empty.
Before exposing any blocks, the squared differences at every unordered
pair of endpoints in a fixed row have total
\[
    \sum_{x<y}(r_{ix}-r_{iy})^2
                =v\|r_i\|_2^2-\bigl(\textstyle\sum_x r_{ix}\bigr)^2
                =v(v-1).
\]
In a triangle the three endpoint pairs each occur once, at the third
vertex. Exposing a triangle removes at most eight from this sum per
row: three numbers in \([-1,1]\) have sum of squared pair differences
at most eight. At most \(t(v-1)/2\) triangles have been exposed. The
hole removes at most 121 per row, by the same difference identity
on eleven vertices. Thus
\[
          \sum_j\|M_j\|_F^2
                 \ge t\bigl[(v-1)(v-4t)-121\bigr].
\]
Choose an unexposed vertex maximizing \(\|M_j\|_F\), breaking ties by
a fixed rule. The choice uses only the revealed rows and the design.
The rank of its coefficient matrix is at least
\[
 \frac{t}{2}\left(1-\frac1v\right)
                  \left(1-\frac{4t}{v}\right)-\frac{121t}{2v^2},
\]
by the Frobenius and operator norm bounds. Conditional on everything
already revealed, its new triangle signs are independent fair signs.
The exact cross equations specify \(M_j\epsilon\). If \(M_j\) has
rank \(a\), fixing all but \(a\) linearly independent columns leaves at
most one assignment to their signs; hence the probability of satisfying
these equations is at most \(2^{-a}\). Expose that star and continue on
each surviving branch. Summing the displayed rank bound from \(t=1\)
through \(\lfloor v/4\rfloor\) gives \(v^2/192-O(v)\). A Hadamard
draw must survive each test, proving the probability bound.

There is a quantitative requirement on any change to this sampling law.
For a fixed design let \(\mu\) be uniform on the block signs, let
\(\nu\) be any other law on the same signs, and let
\(p=\nu(F=0)\). Grouping the two events \(F=0\) and \(F\ne0\) in the
log-sum inequality gives, in bits,
\[
 D_{\rm KL}(\nu\|\mu)\ \ge\
       p\bigl(v^2/192-O(v)\bigr)-h_2(p),
\]
where \(h_2(p)=-p\log_2p-(1-p)\log_2(1-p)\). For a fixed design this
relative entropy is the number of independent sign bits minus the
Shannon entropy of \(\nu\). A success probability bounded below by a
positive constant therefore requires a loss of order \(v^2\) bits. If a
fixed design admits even one successful choice, uniform sampling gives
that choice probability at least \(2^{-v(v-1)/6-O(1)}\); thus the
quadratic scale of the exponent cannot be improved for such designs.

## A determinant and energy test for the whole remaining square

In this section \(S\) denotes the **full** skew matrix of even order
\(n=4m\), with zero diagonal and signs off the diagonal. Put \(v=n-1\) and
\(E=\|SS^{\mathsf T}-vI\|_F^2\). The bordered sign square is \(I+S\);
its Gram defect has exactly this energy. The following test also applies
when the initial signs of \(S\) are arbitrary.

For each exact prime power \(p^a\mathbin{\Vert}v\), write
\[
 g_p=\log_p\left|\ker\bigl(S:(\mathbb Z/p^a)^n
                       \longrightarrow(\mathbb Z/p^a)^n\bigr)\right|,
 \qquad
 h=\prod_{p^a\mathbin{\Vert}v}p^{\max(0,\,an/2-g_p)/2}.
\]
The integer \(h\) is odd. The square is Hadamard exactly when \(h=1\).
At every failure
\[
          E\ \ge\ \frac{8v^2(h-1)}{h^2}.
\]
Consequently, if \(h\) stays bounded along a sequence of growing orders,
\(E=o(v^2)\) forces an exact square at every sufficiently large order
of that sequence. Uniformly as \(h\) tends to infinity the stronger
bound \(E\ge(16-o(1))v^2/h\) holds. These conditions concern the
individual square produced at a prescribed order. The prescribed stars
on their own supply neither estimate. The [earlier determinant
gap](theta_determinant_gap.md) uses the divisibility of both Gram defects
by eight for a different source of ordinary sign squares.

**The prime-power condition.** The reduction of \(S\) modulo two is
\(J-I\), which is invertible because \(n\) is even. Its positive
determinant, the square of its odd Pfaffian, is at most \(v^{n/2}\) by
Hadamard's determinant inequality, with equality exactly at \(E=0\).
For the positive Smith factors \(d_i\) of \(S\),
\[
 g_p=\sum_i\min(a,\operatorname{ord}_p d_i)
        \ \le\ \operatorname{ord}_p(\det S).
\]
Each \(g_p\) is even. To see this directly over \(\mathbb Z/p^a\),
choose a nonzero alternating-form entry of least \(p\)-adic valuation,
move it to positions \(1,2\), and multiply one basis vector by a unit
to make the entry \(p^b\). Every other pairing with the first two
basis vectors is a multiple of \(p^b\); subtract multiples of those
two vectors from the others to kill all such pairings. This splits
off an alternating two-dimensional block whose kernel has size
\(p^{2b}\). Repeat on its even-dimensional complement. If the
remaining form is zero it too has kernel of even logarithmic size.
This also proves that \(h\) is an integer dividing \(M=v^{n/4}\).

The local inequalities imply \(M/h\mid\operatorname{Pf}S\).
If \(h=1\), the determinant upper bound and nonzero Pfaffian force
equality. Conversely \(E=0\) implies \(vS^{-1}=-S\), so every
Smith factor divides \(v\), and
\(g_p=\operatorname{ord}_p(\det S)=an/2\).
When \(v\) is squarefree the test is simply
\(\operatorname{rank}_{\mathbb F_p} S\le n/2\) for every \(p\mid v\).
For any \(v\), the score \(\min_{p^a\mathbin{\Vert}v}
\min(1,p^{g_p-an/2})\) is one on successes and at most \(p_0^{-2}\)
on failures, where \(p_0\) is the smallest prime dividing \(v\). Its
expectation above \(p_0^{-2}\) therefore suffices for positive success
probability.

**Energy at a failure.** Write \(P=|\operatorname{Pf} S|/M\). On failure
\(P\) is an odd multiple of \(1/h\) strictly below one, hence
\(P\le1-2/h\). List one copy \(x_j\) of each squared rotation frequency
of the real skew matrix \(S\), divided by \(v\), counting repeated
two-dimensional rotation blocks separately. Then
\[
 \sum_{j=1}^{n/2}(x_j-1)=0,\qquad
 q=\sum_{j=1}^{n/2}(x_j-1)^2=\frac{E}{2v^2},\qquad
 \prod_{j=1}^{n/2}x_j=P^2 .
\]
For \(q<1\), put \(z_j=x_j-1\). The convergent logarithm series
and \(\sum_j|z_j|^\ell\le q^{\ell/2}\) for \(\ell\ge2\) give
\[
 \log\prod_j x_j
       \ge-\sum_{\ell\ge2}q^{\ell/2}/\ell
       =\log(1-\sqrt q)+\sqrt q.
\]
Thus \(\prod_jx_j\ge(1-\sqrt q)e^{\sqrt q}\ge1-q\).
The last bound also holds when \(q\ge1\). Combining it with
\(P^2\le(1-2/h)^2\) proves the finite energy inequality.
For the asymptotic bound one can restrict to \(q=O(1/h)\), since larger
values with \(hq\) unbounded already suffice. In that range
\(1-P^2\le q/2+O(q^{3/2})\), while
\(1-P^2\ge 4/h-4/h^2\). It follows that \(E\ge(16-o(1))v^2/h\).

For sharpness, start with any skew conference matrix \(S_0\) and
reverse one arc \(ij\), changing its two opposite entries. The
rank-two determinant lemma and \(S_0^{-1}=-S_0/v\) give
\(\det S/\det S_0=(1-2/v)^2\): on the two changed coordinates the
determinant correction is \((1-2/v)I_2\). Hence \(P=1-2/v\), in
lowest terms, so \(v\mid h\). At \(p^a\mathbin{\Vert}v\),
intersecting \(\ker S_0\) with the kernel of the rank-two change
loses a factor of at most \(p^{2a}\), since the latter map takes
values in two coordinates. Therefore \(h\mid v\) and \(h=v\).
The only nonzero Gram defects are the correlations of \(i,j\) with
the other \(n-2\) indices, all of magnitude two. Thus
\(E=16(n-2)=16(v-1)\). Dyadic skew conference matrices give arbitrarily
large examples. A prescribed regular tournament core need not survive
this reversal; sharpness here concerns the full class of skew squares.

**A fixed principal submatrix for the prescribed stars.** Let \(I\)
be the \(k\) globally orthogonal marked indices from the
[dyadic corner construction](skew_orthogonal_stars.md#choosing-the-marked-entries-and-the-width).
Choose \(J\) to be the \(k\) unmarked positions of one copy of the
\(I_k+Q\) donor. The matrix on rows \(J\), columns \(I\) of \(S\)
has determinant of absolute value \(k^{k/2}\), a unit modulo \(v\).
The vectors \(S e_i\), \(i\in I\), satisfy \(S^2 e_i=-v e_i\).
Over \(\mathbb Z/v\), they therefore belong to the radical of the
alternating bilinear form. Together with \(e_j\), \(j\notin J\), they
form a basis by the unit minor. In this basis the form is just
\[
                   S[J^c,J^c]\ \oplus\ 0_k .
\]
In particular \(g_p(S)=ak+g_p(S[J^c,J^c])\). One can compute \(h\)
using this same principal submatrix at every prime, with the
threshold \(a(n/2-k)\) replacing \(an/2\). This reduction requires
no invertibility of \(Q\) at the primes dividing \(v\).
