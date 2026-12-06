# Exact Hadamard Gram directions from pairs of rows and columns

For every \(n=4m\), one invertible \(n\)-by-\(n\) sign matrix \(H\)
can be chosen with the following property. Prescribe a pairing of
the rows and, independently, a pairing of the columns. In every
pair, the two lines are perpendicular and their sum is perpendicular
to every other line on that axis. Equivalently the row Gram
\(HH^{\mathsf T}\) and column Gram \(H^{\mathsf T}H\) act as \(nI\)
on the respective pair indicators. At every sufficiently large
order the construction gives at least \(2n/3-n^{1/2+o(1)}\)
singular values exactly equal to \(\sqrt n\).
[Two-sided construction](#a-complete-matching-of-exact-column-pair-directions) ·
[Multiplicity estimate](#at-least-two-thirds-of-the-singular-values-up-to-a-square-root-error)

There is a separate result when the square must be symmetric. We
construct a symmetric trace-zero sign square \(Z\)
and a partition of all its coordinates with indicator matrix \(E\)
such that
\[
                            Z^2 E=nE.                              \tag{1}
\]
In particular the class sums \(ZE\) have exactly the Gram
\(nE^{\mathsf T}E\). Every site occurs in a class. The choices of
signs on differences within the classes can still give a nonzero
Gram defect there.

The construction accepts any collection of integral symmetric matrices
\(K_j\) with zero diagonal and \(K_j^2=mI_{r_j}\). For each choose
\(b_j\ge\max(1,\max_{u,v}|(K_j)_{uv}|)\). A matrix \(K_j\)
supplies \(r_j\) classes of \(2b_j\) sites each. If the number
\[
                        k=2m-\sum_j r_j b_j
\]
of unused *pairs* is even and at least \(C\sqrt m\), an absolute
\(C\) suffices to include every remaining site in (1), for every
sufficiently large \(m\). The construction below gives eight further
classes and one final class. When no initial matrices are prescribed
we can subdivide the eight-class construction into packets, obtaining
\(\Theta(\sqrt n)\) classes all of sizes \(\Theta(\sqrt n)\).
Larger initial matrices can give many more classes.

At every sufficiently large order the partition can contain
\(n/2-O_\epsilon(n^{1/2+\epsilon})\) classes of **two sites each**,
for every fixed \(\epsilon>0\). Thus all but \(n^{1/2+o(1)}\) sites
occur in pairs. The other classes still cover every remaining site
and satisfy (1) in the same square. For a two-site
class \(\{u,v\}\), equation (1) fixes \(e_u+e_v\). It leaves
\(e_u-e_v\) to be treated. The proof for nearly all sites combines
a dyadic orthogonal design with the symmetric Hadamard orders from
the short-interval theorem.

## From integer row sums to physical signs

Use two physical sites per pair. Given a symmetric ternary array \(A\)
on the \(2m\) pairs, replace a nonzero entry by \(A_{ij}J_2\), where
\(J_2\) is all ones. Replace zero by either sign of
\(\left(\begin{smallmatrix}1&-1\\-1&1\end{smallmatrix}\right)\),
copying the transpose to the opposite block. The resulting sign
matrix \(Z\) sends \(x\otimes{\bf1}_2\) to
\(2(Ax)\otimes{\bf1}_2\). Thus \(A^2x=mx\) gives (1) on the
corresponding physical vector.

For a symmetric integral matrix \(K\) of size \(r\), form \(r\)
groups of \(b\) pairs, where \(b\ge\max|K_{uv}|\). In the \(b\)-by-\(b\)
block \(u,v\), use \(|K_{uv}|\) disjoint permutation matrices, each
with the sign of \(K_{uv}\). The permutations \(j=t-i\bmod b\)
for \(0\le t<|K_{uv}|\) work on the diagonal as well because
each is symmetric. Set the ternary entries between different
packets to zero. On vectors constant on each of those \(r\) groups,
the action of \(A\) is exactly \(K\). Hence \(K^2=mI_r\) protects
every group indicator, while \(K^2{\bf1}=m{\bf1}\) protects the
indicator of the whole packet.

## The residual packet with fourteen groups

There is a symmetric integral \(14\)-square \(K_*\) with
\(K_*^2{\bf1}=m{\bf1}\) and \(\max|K_{*,ij}|=O(\sqrt m)\).
Put \(r=14\), \(a=\lfloor\sqrt m\rfloor-1\), and \(c=m-a^2\).
Then \(1\le c\le4\sqrt m\). Write \(7c-1=\sum_{j=1}^4 x_j^2\)
by Lagrange's four-square theorem. Let
\[
 v=(1,-1,0,0,x_1,-x_1,x_2,-x_2,x_3,-x_3,x_4,-x_4,0,0)^{\mathsf T}.
\]
Thus \({\bf1}^{\mathsf T}v=0\), \(v^{\mathsf T}v=rc\), and
\(\|v\|_\infty=O(m^{1/4})\). The symmetric rational matrix
\[
       L=-aI+(2aJ+v{\bf1}^{\mathsf T}+{\bf1}v^{\mathsf T})/r
\]
acts by \(L{\bf1}=a{\bf1}+v\) and \(Lv=c{\bf1}-av\). In particular
\(L^2{\bf1}=m{\bf1}\). We preserve both of these actions when
passing to the integers.

Let \(M=[{\bf1},v]\) and round the upper triangle of \(L\) to nearest
integers, reflecting it to obtain \(K_0\). Then \(W=(L-K_0)M\) is
integral, as \(LM\) is integral. Let \(e_0,e_1\) denote two
coordinate vectors at which \(v\) takes the values zero and one,
respectively. The matrix \(Q=[e_0,e_1-e_0]\) satisfies
\(M^{\mathsf T}Q=I_2\). Set
\[
             K_*=K_0+WQ^{\mathsf T}+QW^{\mathsf T}
                         -Q(M^{\mathsf T}W)Q^{\mathsf T}.
\]
Since \(M^{\mathsf T}W\) is symmetric, \(K_*\) is symmetric and
\(K_*M=LM\). To bound its entries, the two columns of \(W\) have
maximum magnitudes \(O(1)\) and \(O(m^{1/4})\), respectively.
Those of \(M^{\mathsf T}W\) are \(O(\sqrt m)\), since \(r=14\)
is fixed. These bounds and \(\max|L_{ij}|=O(\sqrt m)\) prove the
claim.

## Filling the remaining pairs and balancing the trace

Choose the smallest integer \(h\ge\max(\lceil\sqrt m\rceil,\max|K_{*,ij}|)\)
satisfying \(14h\equiv k\pmod8\). It exists because \(k\) is even
and \(\gcd(7,4)=1\). It exceeds the lower bound by at most three.
Use \(14h\) pairs for \(K_*\) and count them as a single physical
class of \(28h\) sites. Write \(k-14h=8b\). The assumed absolute
constant \(C\) ensures \(b\ge\lceil\sqrt m\rceil\).

Choose an integral quaternion \(q\) of norm \(m\) by four squares.
Its left multiplication matrix \(L(q)\) satisfies
\(L(q)L(q)^{\mathsf T}=L(q)^{\mathsf T}L(q)=mI_4\). The symmetric
matrix
\[
                    \begin{pmatrix}0&L(q)\\L(q)^{\mathsf T}&0\end{pmatrix}
\]
therefore protects all eight groups of \(b\) pairs. Its maximum
entry is at most \(\sqrt m\). If smaller classes are desired, split
\(b\) into a sum of integers between \(\lceil\sqrt m\rceil\) and
\(2\lceil\sqrt m\rceil\), using one eight-group packet per summand.
This is possible for every \(b\ge\lceil\sqrt m\rceil\).

The initial packets and all eight-group packets have zero diagonal
in their quotient. Only the fourteen-group packet can force the sign
of a diagonal pair block. It has \(14h=O(\sqrt m)\) pairs. On every
other diagonal pair the checkerboard sign is free, contributing
either \(+2\) or \(-2\) to the trace. Since \(2m\) is even, we can
choose precisely half the pairs of each sign for all large \(m\).
This proves (1) and the trace claim.

Earlier constructions put class indicators in a protected span at
widths satisfying a congruence, or tested whether prescribed row
sums meet the necessary class Gram. Here the partition and its
integer row sums are chosen together at every sufficiently large
multiple of four. This does not prescribe an earlier construction's
literal sign border. [Protected indicators at selected widths](anchor_pattern_obstruction.md) ·
[Class Gram test for prescribed margins](linear_design_anchors.md#what-a-diffusion-preserving-these-block-sums-can-reach) ·
[Exact tests of the quotient, trace and physical action](../tests/test_exact_packet_subspace.py)

## Symmetric weighing matrices on complementary dyadic supports

For every power of two \(R\) and \(0\le a\le R\), there are symmetric
ternary matrices \(W,C\) of order \(R\) with disjoint supports covering
the square, such that \(W^2=aI\) and \(C^2=(R-a)I\).
Here is a same-order construction. Its starting matrices are the
classical dyadic weighing-matrix generators. Robinson also constructed
a full ordinary orthogonal design with four variables of weight one and
two of each weight \(2,4,\ldots,R/4\) for every \(R=2^u,\ u\ge2\).
Our right multipliers give symmetry for the two specified weights; the
claim does not need an orthogonal design symmetric in all its variables.
[Geramita, Pullman and Wallis](https://doi.org/10.1017/S0004972700040703) ·
[Robinson, Lemma 3.2, p. 303](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/604A800E7E57C5C72A52BB7916AD3263/S0004972700023327a.pdf/using_product_designs_to_construct_orthogonal_designs.pdf#page=7)

First suppose the two weights are odd and \(u\ge2\). Write
\(F=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\) and
\(J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\).
Index sites by binary vectors \(x=(x_1,\ldots,x_u)\), high bit first.
For \(1\le i<u\) put
\[
        G_i=I_{2^{i-1}}\otimes J\otimes F^{\otimes(u-i)} .
\]
These skew matrices have disjoint supports, indexed by the first bit
where the two sites differ. Their weights are \(2^{u-i}\).
Two distinct matrices anticommute because \(FJ=-JF\) at the later
pivot. Thus \(I+\sum_{i\in A}G_i\) is a weighing matrix of weight
\(1+\sum_{i\in A}2^{u-i}\).

Use this binary expression for the heavier odd weight and let \(A\)
be its pivot set. Then \(1\in A\) and the other weight uses the
complement \(B=\{1,\ldots,u-1\}\setminus A\). Write \(q_i={\bf1}_{i\in A}\)
and \(q_u=0\). All the next vector operations are over \(\mathbb F_2\).
Set \(v_1=1,\ v_i=q_{i-1}+q_i\) for \(2\le i\le u\).
Then \(\sum_{j>i}v_j=q_i\) and \(v\cdot v=0\).
For \(v,\ell\) denote by \(P(v,\ell)\) the signed permutation with
entry \((-1)^{\ell\cdot x}\) at \((x,x+v)\).
It is symmetric when \(\ell\cdot v=0\). Use
\[
 P_A=P(v,v), \qquad v'=v+e_u,\qquad P_B=P(v',v'+e_1).
\]
Both are symmetric: \(v'\) has odd weight and \(v'_1=1\).

For \(i\) in either pivot set, its corresponding signed permutation
anticommutes with \(G_i\). To see this write its translation and phase
as \(b,\ell\). On the support of \(G_i\), we have \(x_j=y_j\) for
\(j<i\) and \(x_i+y_i=1\). Translating both indices and multiplying by
the two coordinate phases changes the exponent of the sign by
\[
 \ell_i+b_i+\sum_{j>i}b_j+\sum_{j>i}(\ell_j+b_j)(x_j+y_j).
\]
For \(A\) the phase equals \(b\). For \(B\) it agrees with \(b\) at
and below the pivot, since no pivot of \(B\) is the top bit.
In both cases the displayed change is one: the suffix parity is
\(q_i=1\) on \(A\) and \(q_i+1=1\) on \(B\).
It follows by transposing that \(G_iP_A\) or \(G_iP_B\), as assigned,
is symmetric. The desired matrices for the two weights are
\[
                  (I+\sum_{i\in A}G_i)P_A,\qquad
                  (I+\sum_{i\in B}G_i)P_B .
\]
All nonterminal first-difference levels are still disjoint and shared
between the two matrices: \(v,v'\) differ only in the last bit. The two
remaining translations, \(v\) and \(v'\), are the supports of the
identity terms. This proves complementarity. Only the top pivot in
the heavier matrix can meet the diagonal, where its sign at site
\(x\) is \((-1)^{x_2+\cdots+x_u}\). Thus the heavier diagonal has
equally many signs of each kind; the lighter diagonal vanishes.

If both nonzero weights are even, divide them and \(R\) by their
common power of two \(s=2^{\nu_2(a)}\), construct the reduced pair,
and tensor both matrices with the full symmetric Walsh matrix of
order \(s\). At reduced order two use the identity and the bit flip,
both of weight one. For an endpoint weight zero use the zero matrix
and a full Walsh square. These choices have trace zero for both
matrices at \(R\ge4\), with a zero diagonal available for the lighter
matrix, also when the two weights tie. At \(R=1\) the endpoint case
already suffices.

Take \(R\) to be the least power of two at least \(m\). The weight-\(m\)
matrix \(W\) supplies \(R\ge m\) exact classes of **two physical sites**
at every \(m\ge4\): put \(W\) on the first \(R\) pair indices in \(A\)
and set its crossings with the remaining \(k=2m-R\) pairs to zero.
With zero remaining block, those pairs have free checkerboard
diagonals and can balance their trace. If \(k\ge C\sqrt m\), the
earlier residual construction can cover all remaining sites as well.
Indeed the forced part of the initial diagonal has trace zero, so the
other free diagonal sites suffice just as before. For smaller \(k\)
this direct-sum argument certifies the first \(R\) pair indicators.

### When both sites of an exact pair can be kept clean

Write the physical square as
\[
 Z=A\otimes\begin{pmatrix}1&1\\1&1\end{pmatrix}
    +B\otimes\begin{pmatrix}1&-1\\-1&1\end{pmatrix},
 \qquad
 A=\begin{pmatrix}W&0\\0&A_0\end{pmatrix},\quad
 B=\begin{pmatrix}C&V\\V^{\mathsf T}&D_0\end{pmatrix},
\]
where \(B\) fills exactly the zeros of \(A\) by signs and is symmetric.
The normalized sum and difference in each physical pair have actions
\(2A\) and \(2B\), respectively. The sum is already exact for every
first-block pair. Both individual sites of pair \(i\le R\) are clean
if and only if \(B^2e_i=me_i\). Since \(C^2=(R-m)I\), this amounts
precisely to
\[
     VV^{\mathsf T}e_i=k e_i,\qquad
     V^{\mathsf T}C e_i+D_0 V^{\mathsf T}e_i=0 .                 \tag{2}
\]
The first equation says that row \(i\) of the \(R\)-by-\(k\) sign
matrix \(V\) is perpendicular to every other row.

Any one of the \(R\) pairs can be prescribed in (2). In this
construction \(C_{ii}=0\), and \(k\) is positive and even.
Let \(t=(1,-1,1,-1,\ldots)^{\mathsf T}\) have length \(k\).
Set row \(i\) of \(V\) to ones and each other row \(j\) to
\(\epsilon_j t^{\mathsf T}\). There are exactly \(R-m\) nonzeros
in column \(i\) of \(C\). Choose the signs on their rows to make
\(V^{\mathsf T}C e_i=c t\), with \(c=(R-m)\bmod 2\). This is just
balancing a sum of \(R-m\) signs. The first equation of (2) now holds.

If \(c=0\), then \(4\mid k\). Take \(A_0=0\); fill \(D_0\) by
two-by-two checkerboards, with half of its diagonal blocks of each
sign and symmetric choices on the other blocks. This gives
\(D_0{\bf1}=0\) and trace zero. If \(c=1\), let \(A_0\) be the
permutation matrix that swaps the two sites in each consecutive pair
of tail indices. Take the diagonal blocks of \(D_0\) to be
\(\operatorname{diag}(-1,1)\) and all off-diagonal blocks to be
checkerboards. Now \(D_0{\bf1}=-t\) and its trace still vanishes.
This proves the second equation of (2), preserves complementarity,
and makes the physical trace \(2\operatorname{tr}(A+B)=0\).
The residual indicators from the previous construction need not be
preserved under these choices of \(A_0,D_0\).

When \(m\) is odd this one protected difference is best possible for
this particular pair of complementary weighing matrices. Indeed
\(k=2m-R\equiv2\bmod4\). If two rows of \(V\) met the first equation
of (2), those rows and any third row would be pairwise orthogonal.
Switching the columns to make the first row constant would give two
balanced orthogonal sign words. Their sets of positive sites would
have intersection \(k/4\), which is not an integer. This obstruction
uses the specified \(C^2=(R-m)I\); other fillings of the zeros of
\(W\) are not covered by it.

## A full partition with at least \(n/4\) classes of size two

For every sufficiently large \(n=4m\), one symmetric trace-zero sign
matrix has a partition covering every coordinate for which (1) holds
and at least \(m\) classes have exactly two sites. The remaining classes
may all be taken of size \(O(\sqrt n)\) by subdividing the eight-group
packets. The only case left by the dyadic argument is when
\(2m-R\) is too small to hold the residual packet. We use a second
weighing-matrix order there.

For every dyadic \(q=2^u\ge4\), there is a fixed symmetric Hadamard
matrix \(H_*\) of order \(q\) which commutes with a symmetric weighing
matrix \(S_s\) of each weight \(0\le s\le q\). Put \(H=F^{\otimes u}\)
and \(P_*=J\otimes I_{q/4}\otimes J\). This symmetric signed
permutation commutes with \(H\), since the two \(J\) factors each
anticommute with \(F\). For \(s<q\) write
\[
             s=b_0+\sum_{i=1}^{u-1} b_i 2^{u-i},\qquad
             U_s=b_0 I+\sum_{i=1}^{u-1} b_i G_i ,
\]
with binary digits \(b_i\) and the same \(G_i\) as above. Each
\(G_iP_*\) is symmetric. At the top pivot its first and last factors
are \(J^2\) and \(FJ\), both symmetric. At an interior pivot the
first and pivot factors are both skew, and the last factor \(FJ\) is
symmetric. All remaining factors are symmetric. Also
\(G_iH=HG_i^{\mathsf T}\) by the single anticommuting factor at
the pivot. It follows that \(S_s=U_sP_*\) and \(H_*=HP_*\) are
symmetric and commute: their product is
\(U_sH^{\mathsf T}=HU_s^{\mathsf T}\) in either order.
\(S_s^2=sI\) by the dyadic norm identity; take \(S_q=H_*\).

Next, an explicit pair of order twelve supplies weights eight and one.
Let \(z=(1,1,1+i)^{\mathsf T}\) and \(G=2I_3-zz^\dagger\).
It is Hermitian and \(G^2=4I_3\) since \(z^\dagger z=4\).
Its realification
\[
 L=\begin{pmatrix}\Re G&-\Im G\\ \Im G&\Re G\end{pmatrix}
\]
is symmetric, ternary and of square \(4I_6\). It commutes with the
real matrix \(J_6\) of multiplication by \(i\), a skew signed
permutation. The support of \(J_6\) lies in the zeros of \(L\) since
the diagonal of \(G\) is real. Therefore
\[
                   A_8=F\otimes L,\qquad A_1=J\otimes J_6
\]
are symmetric matrices on disjoint supports, with squares \(8I_{12}\)
and \(I_{12}\). They anticommute because \(FJ=-JF\) and \(LJ_6=J_6L\).
Both have trace zero.

For each \(0\le s\le q\), the ternary symmetric matrix
\[
                   A_8\otimes H_* + A_1\otimes S_s
\]
has order \(12q\), square \((8q+s)I\), and trace zero. Its cross
terms cancel because the first factors anticommute and the second
factors commute. Its entries have magnitude at most one by the
disjoint supports of \(A_8,A_1\).

Take the greatest power of two \(M\le m\), and write \(m=M+s\).
For \(0\le s\le M/8\), use the last matrix with \(q=M/8\). Its order
is \(R'=3M/2\ge m\), and it leaves \(2m-R'\ge M/2\) pairs. For
\(s>M/8\), use the symmetric dyadic weighing matrix of order \(R'=2M\)
and weight \(m\); it leaves \(2s>M/4\) pairs. In both cases there
are at least \(m\) protected pair indicators and an even residual
of size at least \(m/8\). It therefore fits the fourteen- and
eight-group packets for all sufficiently large \(m\). The initial
weighing matrix has trace zero, so its forced diagonal signs are
balanced. The eight-group packets provide linearly many free
diagonal pairs, enough to balance the \(O(\sqrt m)\) forced by
the fourteen-group packet. This proves the full-partition assertion.

One cannot generally combine this full coverage with the preceding
individual-site construction while keeping the direct sum
\(A=W\oplus A_0\) with \(R'\equiv0\bmod4\). Indeed if even one
site of an initial pair is clean, the tail equation from (2) still
holds for the complementary signs \(C\), whether or not \(C^2\) is
scalar. Reducing it modulo two, every row of \(D_0\) then has weight
congruent to \(R'-m\). For odd \(m\), every row sum of its ternary
complement \(A_0\) is therefore odd. If the tail is covered by
protected indicators, summing them gives \(A_0^2{\bf1}=m{\bf1}\)
and \(\|A_0{\bf1}\|^2=mk\), \(k=2m-R'\). The left side is \(k\bmod8\)
as a sum of \(k\) odd squares. Since \(k\equiv2\bmod4\), this
requires \(m\equiv1\bmod4\). The conclusion concerns the isolated
initial block and this particular partition requirement.

## Exact pair directions on all but a square-root scale of sites

We need a symmetric weighing matrix of weight \(m\) whose order is
just below \(2m\). The first part of the argument gives a range of
weights at a prescribed order.

Let \(a\ge2\) be any symmetric Hadamard order and \(r\) a power of
two. Write \(P\) for the least power of two at least \(2a\) and assume
\(P\le r/2\). At order \(ar\) there is a symmetric trace-zero
weighing matrix of **every integer weight** \(w\) in the interval
\[
               0\le w\le a(r-P-2)+P-1.                            \tag{3a}
\]
To see this, use Robinson's orthogonal design of order \(r\).
Its coefficients are ternary matrices on disjoint supports. Four
coefficients have weight one, and two have each weight
\(2,4,\ldots,r/4\). Every coefficient of weight \(b\) has both
Grams \(bI\). Multiply them all on the right by the transpose of a
weight-one coefficient, making that coefficient \(I\).
The defining polynomial Gram identity shows that all the others are
skew-symmetric and any two of those anticommute. [Robinson, *Using
product designs to construct orthogonal designs*, Lemma 3.2, p. 303](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/604A800E7E57C5C72A52BB7916AD3263/S0004972700023327a.pdf#page=7)

Let \(T\) be the product of the three skew weight-one coefficients.
Then \(T\) is a symmetric signed permutation, \(T^2=I\), and \(T\)
anticommutes with every other skew coefficient. Discard those three
factors and multiply all remaining coefficients, including \(I\),
on the right by \(T\). The resulting matrices are symmetric,
pairwise anticommute, and retain their disjoint supports and Gram
weights. Their traces vanish since conjugation by another invertible
member sends each to its negative.

From this list set aside weights \(1,2,4,\ldots,P/2\), using one
coefficient of each weight. Their subset sums give every \(v\)
from zero through \(P-1\). The remaining weights total \(r-P-2\)
and give every even \(u\) from zero through that total. Indeed, after
division by two there is still a full sequence \(1,2,4,\ldots,r/8\).
Its subset sums are consecutive from zero. Each duplicate is at most
one more than the range already covered, so adding its translates
leaves no gaps.

Take a symmetric Hadamard matrix \(H_a\) of order \(a\). For a chosen
pair \(u,v\) replace each selected coefficient \(A\) in the first
list by \(A\otimes I_a\), and each selected coefficient in the
remaining list by \(A\otimes H_a\). Add the resulting matrices.
The sum is ternary and symmetric. The tensor factors \(I_a,H_a\)
commute, so the mixed terms in its square cancel, leaving
\((au+v)I_{ar}\). Its trace is zero. The intervals
\([2aj,2aj+P-1]\) cover (3a) because \(P\ge2a\).

Now fix \(m\), take the least dyadic \(r\ge16\sqrt m\), and let
\(C_0\) be a sufficiently large absolute constant for the residual
construction above. The short-interval theorem supplies a dyadic
step \(Q=m^{o(1)}\) such that every positive multiple of \(Q\)
through \(2m\) is a symmetric Hadamard order. Indeed its symmetric
corollary gives a common upper bound for the required dyadic exponent
at all odd parts through \(2m\), and symmetric Walsh doubling supplies
the larger exponents. [Symmetric-order corollary and uniform bound](../../manuscripts/hadamard_orders_in_short_intervals.tex)

Let \(a\) be the greatest multiple of \(Q\) at most
\((2m-C_0\sqrt m)/r\). For sufficiently large \(m\), \(a\) is positive
and of order \(\sqrt m\). With \(R=ar\) and \(k=2m-R\), this gives
\[
         C_0\sqrt m\le k<C_0\sqrt m+rQ=m^{1/2+o(1)}.
\]
Also \(a\le\sqrt m/8\), \(P<4a\le r/2\), and
\(a(P+2)\le m/16+O(\sqrt m)\). Thus (3a) includes \(w=m\),
since \(R=2m-o(m)\). Take the corresponding trace-zero symmetric
\(W\) and use it directly on \(R\) pair coordinates of \(A\).
Each of their physical pair sums is now an eigenvector of \(Z^2\)
at eigenvalue \(4m=n\). The residual \(k\) is even and meets the
lower bound needed for the fourteen- and eight-group construction.
It supplies a partition of the remaining \(2k\) physical sites.
The nonzero diagonal entries of \(W\) have sum zero. Its zero
diagonal entries occur in even number and can be assigned balanced
checkerboard signs. The residual has its own free diagonal signs.
This proves the claimed pair count and trace for one full square.

There is a reason this construction reserves at least \(\sqrt m\)
pairs. It uses \(A=W\oplus A_0\) on the pair-sum coordinates.
If the remaining \(k>0\) pairs are covered by exact classes there,
then \(A_0^2{\bf1}=m{\bf1}\), by adding their equations.
Every entry of \(A_0\) has magnitude at most one, so
\(\sqrt m\le\|A_0\|_{\rm op}\le k\). A smaller nonempty residual
would require the two sets of coordinates to interact.

## Two matchings and an exact finishing test

Suppose we have reached (1) for **every** pair of one perfect
matching. A second test on the same matrix would finish the proof.
Write the first pairs as \((u_i,v_i)\), \(1\le i\le p=n/2\). For the
second matching use \(\{v_i,u_{i+1}\}\), with indices modulo \(p\).
Let \(E_1,E_2\) be the corresponding matrices of pair indicators.
For any real sign square \(H\), even one without symmetry, the
following two conditions together are equivalent to \(H^{\mathsf T}H=nI\):
\[
 H^{\mathsf T}H E_1=nE_1,\qquad
 (HE_2)^{\mathsf T}(HE_2)=2nI_p.                                 \tag{3}
\]
The first equality specifies the action of the full Gram. The
second asks only for the lengths and mutual inner products of the
second set of column sums. The two matchings form one alternating
cycle through every site.

To prove sufficiency, set \(G=H^{\mathsf T}H-nI\). Its diagonal
is zero. With \(D_i=e_{u_i}-e_{v_i}\), the first equation forces
\(G=D A D^{\mathsf T}\), where \(A_{ij}=G_{u_i,u_j}\).
In particular \(A\) is symmetric with zero diagonal. The \(i\)th
column of \(D^{\mathsf T}E_2\) is \(b_i=e_{i+1}-e_i\).
Thus \(M=E_2^{\mathsf T}G E_2\) has entries \(b_i^{\mathsf T}A b_j\).
For any \(a<b\) there is an exact reconstruction formula
\[
  \sum_{i,j=a}^{b-1}M_{ij}
    =(e_b-e_a)^{\mathsf T}A(e_b-e_a)=-2A_{ab}.
\]
The second equality in (3) gives \(M=0\) and hence \(G=0\).
Even the first \(p-1\) columns of \(E_2\) suffice in this test.
Necessity follows directly from the Hadamard equation.

The second equation of (3) **alone** is attainable at every order
\(n=4m\) for any preassigned second matching. Take a dyadic weighing
matrix of weight \(p=2m\) at the smallest dyadic order \(r\ge p\).
Retain \(p\) columns and add \(n-r\) zero rows to obtain a ternary
matrix \(F\) with \(F^{\mathsf T}F=pI\). Let \(U\) have a sign at
every zero of \(F\) and zero elsewhere. For the two sites in pair
\(i\) use columns \(F_i+U_i\), \(F_i-U_i\). Both are sign columns
and their sum is \(2F_i\), giving \(2nI_p\) as claimed. The
unrestricted choice of \(U\) illustrates what the compressed equation
leaves open. This argument by itself does not provide the first
equation or symmetry. Reaching both equations on one square at every
large admissible order remains open. [Exact reconstruction test](../tests/test_exact_packet_subspace.py)

## A complete matching of exact column-pair directions

For every \(m\ge16\), let \(n=4m\) and prescribe any perfect matching
of the \(n\) column positions. There is a real sign square \(H\) for
which the indicator matrix \(E\) of this matching satisfies
\[
                          H^{\mathsf T}H E=nE.                    \tag{4}
\]
This supplies the first condition in (3) for an entire matching.
The construction allows different row and column assignments, so
it gives no assertion that \(H\) is symmetric.

Put \(p=2m\). Number the matched column pairs from 1 to \(p\).
We will take their columns to be \(F_j+U_j,F_j-U_j\), where the two
\(n\)-by-\(p\) ternary matrices have complementary supports. The
following two equalities suffice for (4):
\[
                      F^{\mathsf T}F=pI,\qquad F^{\mathsf T}U=0.
                                                                  \tag{5}
\]
Indeed \(HE=2F\), and the two columns in pair \(i\) each have
inner product \(2p\delta_{ij}\) with \(2F_j\). Full Hadamard
orthogonality would require \(U^{\mathsf T}U=pI\) as well.

Take \(r\) to be the largest integer at most \(m\) of the form
\(2^b\) or \(3\cdot2^b\) with \(b\ge3\). Starting at 16, the
successive ratios are \(3/2,4/3,3/2,4/3,\ldots\). Thus
\(2m/3\le r\le m\). Write \(q=\lfloor m/2\rfloor\) and
\(\ell=m-2q\), and choose a skew-symmetric weighing matrix \(Y\) of
order \(r\) and weight \(q\). At the triple-dyadic orders the
Geramita–Wallis theorem gives every skew weight less than \(r\).
At a dyadic order \(r=2^b\) use the skew generators \(G_i\)
above for \(1\le i<b\), together with the last generator
\(G_b=I_{r/2}\otimes J\) of weight one. They have disjoint supports
and pairwise anticommute. Their weights \(1,2,\ldots,r/2\) give
the binary digits of \(q<r\).
[Geramita and Wallis, *Orthogonal designs II*, Theorem 3(c), p. 302](https://documents.uow.edu.au/~jennie/WEBPDF/043_1975.pdf#page=4)

Write \(v(w)=(-1)^w\) for \(w\in\{0,1\}\) and let
\(P_{wu}=(-1)^{wu}\). The square
\[
                      W=\ell I_{2r}+Y\otimes P
\]
is ternary because \(Y\) has zero diagonal. Since \(Y\otimes P\)
is skew and \(P^2=2I\), we have \(W^{\mathsf T}W=mI_{2r}\).
The first \(2r\) column pairs of \(H\) will be indexed by
\((j,u)\in[r]\times\{0,1\}\). The other \(k=2m-2r\) pairs use
distinct labels \(b\) from a subset \(S\subseteq[r]\), possible
because \(0\le k\le r\).

On the row side use \(2r\) pairs labelled \((i,w)\) and \(k\)
pairs labelled \(h\in S\). Within each row pair write
\(\sigma\in\{1,-1\}\) for the site. Define the half-sums \(F\) by
\[
\begin{array}{c|cc}
 & (j,u) & b\in S\\ \hline
 (i,w,\sigma) & W_{iw,ju} & \sigma Y_{ib}v(w)\\
 (h,\sigma)   & 0          & \ell\,\delta_{hb}
\end{array}
\]
The first \(2r\) columns have Gram \(2mI\). The factor \(\sigma\)
makes them orthogonal to the other columns. The latter columns
have Gram \((4q+2\ell)I=2mI\), using
\(Y_{:,S}^{\mathsf T}Y_{:,S}=qI_k\).

It remains to fill the half-differences. For
\(s_{h,ju}=-Y_{hj}v(u)\), take
\[
\begin{array}{c|cc}
 & (j,u) & b\in S\\ \hline
 (i,w,\sigma) & \sigma(1-|W_{iw,ju}|) & \sigma(1-|Y_{ib}|)\\
 (h,\sigma) & s_{h,ju}+\sigma(1-|s_{h,ju}|)&
                  \sigma(1-\ell\,\delta_{hb})
\end{array}
\]
for \(U\). Its entries are signs exactly on the zeros of \(F\).
Dotting any first-group column of \(F\) with any column of \(U\)
gives zero by summing over \(\sigma\) on the regular pairs.
For \(b,b'\in S\), the product \(F_b^{\mathsf T}U_{b'}\)
vanishes since \(\sum_w v(w)=0\) on the regular rows and the
two signs in each tail pair cancel.

For the remaining product \(F_b^{\mathsf T}U_{(j,u)}\), the
regular-row contribution is
\[
                  2\sum_{i,w}Y_{ib}v(w)(1-|W_{iw,ju}|).
\]
If \(Y_{ij}\ne0\), the factor \(1-|W_{iw,ju}|\) vanishes throughout
the fibre. If \(Y_{ij}=0\), summing \(v\) over the whole fibre
gives zero, except that for \(i=j\) the site \(w=u\) is missing
when \(\ell=1\). Thus the displayed sum is
\(-2\ell Y_{jb}v(u)\). The tail contributes
\(2\ell s_{b,ju}=-2\ell Y_{bj}v(u)\). Skew symmetry makes the
two contributions cancel, finishing (5). A column permutation gives
any prescribed matching.

There is an explicit limitation on extending these very half-sums.
In a full Hadamard matrix any two rows disagree in the even number
\(2m\) of positions, so the products of their entries must agree.
The entry product in physical row \(i\) is
\((-1)^{p-|\operatorname{supp}F_{i,:}|}\), independently of the
choice of complementary signs in \(U\). When \(k>0\), the tail
row weights of \(F\) equal \(\ell\), while the regular row weights
are \(m+\sum_{b\in S}|Y_{ib}|\). Therefore full completion with
this \(F\) requires \(Y{\bf1}_S=0\bmod 2\). For odd \(q\) the
matrix \(Y\) is invertible modulo two by \(Y^{\mathsf T}Y=qI\);
nonempty \(S\) fails the condition. This rules out full completion
with these fixed half-sums at the corresponding orders, and (4)
still holds there. The two equations of (3) on a single sign square
remain the existence problem.
[Exact full-matching checks](../tests/test_exact_packet_subspace.py)

### The same matching property on the row side

The original tables also give \(HH^{\mathsf T}E_{\rm row}=nE_{\rm row}\)
for the full row matching. Write \(\tau\in\{1,-1\}\) for the site in
a column pair. The regular row half-sum \(M_{iw}\) equals \(W_{iw,ju}\)
on old columns and zero on new ones. The tail half-sum \(M_h\) equals
\(\tau s_{h,ju}\) on old columns and \(\ell\delta_{hb}\) on new ones.
These vectors have Gram \(2mI\): the regular Gram is \(2WW^{\mathsf T}\),
the tail Gram is \(4(YY^{\mathsf T})_{S,S}+2\ell I\), and regular
and tail sums are orthogonal by cancellation in \(\tau\).

Every row half-difference alternates in \(\tau\) on the old columns
and is therefore perpendicular to \(M_{iw}\). The regular
half-difference at \((i,w)\) has entries \(\tau(1-|W_{iw,ju}|)\)
on old columns and \(Y_{ib}v(w)+\tau(1-|Y_{ib}|)\) on new ones.
Its dot product with \(M_h\) is
\[
  2\sum_{j,u}(1-|W_{iw,ju}|)(-Y_{hj}v(u))+2\ell Y_{ih}v(w)
       =2\ell v(w)(Y_{hi}+Y_{ih})=0.
\]
Complete fibres sum to zero and only the missing diagonal site
contributes. Finally the tail half-difference at \(h'\) has old
entries \(\tau(1-|Y_{h'j}|)\), independent of \(u\), and new entries
\(\tau(1-\ell\delta_{h'b})\). Its dot product with \(M_h\) vanishes
by summing over \(u\) on old columns and over \(\tau\) on new ones.
Applying the criterion (5) to the transpose proves the assertion.

We may prescribe the row and column matchings independently by
permutations. Both matchings in the finishing test (3) act on the
*same* axis. The present construction has an exact action on each
axis and can still have a Gram defect on the pair differences.

### Both matchings on an invertible square

For odd \(m\) the tables already give full rank. A vector
perpendicular to the columns of \(F\) has opposite entries on
each regular pair, since the old columns use the invertible \(W\).
Write its entries there as \(\sigma(x_i+v(w)y_i)\) and its tail
entries as \(c_h+\sigma z_h\). Orthogonality to new column \(b\)
gives \(4\sum_iY_{ib}y_i+2c_b=0\), since \(\ell=1\). Thus
\((x,y,z)\), of dimensions \(r,r,k\), are coordinates on
\((\operatorname{col}F)^\perp\).

For each \(j\), add and subtract its old \(U\) columns
\((j,0),(j,1)\). Their difference has a nonzero \(y\) coordinate
at \(j\) alone, from the missing site \(w=u\) there. The old sums
and all new columns have \(y=0\). For the old sum at \(j\), the
\(x_j\) coordinate is one; at \(i\ne j\) its \(x_i\) is zero or
two. Its \(z_h\) coordinates are also zero or two. For the new
columns the \(x\) coordinates are integers and the matrix of \(z\)
coordinates is \(J_k-I_k\). The remaining square of \(r+k\) columns
in \((x,z)\) is therefore block upper triangular modulo two, with
diagonal blocks \(I_r,J_k-I_k\). The latter is invertible over
\(\mathbb F_2\) because \(k\) is even and \(J_k^2=0\) there; for
\(k=0\) the block is empty. The old differences, old sums and new
columns are independent. Hence \(U\) spans the complement of \(F\)
and the physical columns \(F_j+U_j,F_j-U_j\) form a basis.

For even \(m\), write \(m=2^t m_0\) with \(m_0\) odd. Tensor an
invertible witness at \(4m_0\) with the Sylvester matrix of order
\(2^t\). On either axis, pair the original sites at the same
Sylvester label. Both Gram matrices are the corresponding old
Gram tensored with \(2^tI\), preserving both matching properties
and invertibility. The small odd parameters \(m_0=1,3,5,7,9,11,13,15\)
have ordinary Hadamard matrices. Paley's first construction uses
the prime powers \(3,11,19,27,43,59\) for the corresponding orders
\(4,12,20,28,44,60\); his second uses \(17,25\) for \(36,52\).
This gives an invertible real sign square with both prescribed
matching actions at every \(n=4m\).
[Paley, *On orthogonal matrices*](https://doi.org/10.1002/sapm1933121311)

## At least two thirds of the singular values up to a square-root error

For every sufficiently large \(n=4m\), one can choose the same
invertible sign square with both exact matchings so that **at least**
\[
                        2n/3-n^{1/2+o(1)}
\]
of its singular values equal \(\sqrt n\) exactly. Each matching may
be prescribed on its own axis by permuting rows and columns.

First use the two-sided construction with any permissible skew donor
\(Y\) of size \(r\) and weight \(q=\lfloor m/2\rfloor\), where
\(2m/3\le r\le m\) and \(k=2m-2r\). The entire \(p=2m\)
dimensional space of column-pair indicators lies in the eigenspace
of \(H^{\mathsf T}H\) at \(n\). So does \(H^{\mathsf T}e\) for each
tail row-pair indicator \(e\), since \(HH^{\mathsf T}e=ne\).
These last \(k\) vectors are independent modulo the first space.
Indeed their differences between the two sites of each old column
pair \((j,u)\) are \(-4Y_{hj}v(u)\), with \(h\in S\). These rows have
Gram \(32q I_k\), whereas every original indicator has zero differences.
Thus at least \(p+k=4m-2r\) singular values are exact.

It remains to put \(r\) near \(2m/3\). The weight interval (3a)
also supplies **skew-symmetric** weighing matrices. Normalize the
weight-one coefficient of Robinson's design to \(I\) as before,
discard this \(I\) and two other unit coefficients, and keep the
remaining coefficients in their original skew form. They still
anticommute, have disjoint supports and have precisely the weights
used in the proof of (3a). Tensoring them with either \(I_a\) or
\(H_a\) now gives a skew matrix with both Grams \(wI\) for every
weight in (3a).

Take the least dyadic \(s\ge16\sqrt m\). On the symmetric Hadamard
grid of step \(Q=m^{o(1)}\), take the smallest multiple \(a\) of
\(Q\) at least \(2m/(3s)\), and put \(r=sa\). For large \(m\),
\[
  2m/3\le r<2m/3+sQ<m,\qquad a\le \sqrt m/16.
\]
With \(P\) the least power of two above or equal to \(2a\), we have
\(P\le s/2\) and \(a(P+2)\le m/64+O(\sqrt m)\). Thus (3a), used
with dyadic design order \(s\), includes \(q=\lfloor m/2\rfloor\).
The resulting \(p+k\) bound is \(2n/3-n^{1/2+o(1)}\). For odd
\(m\) the full-rank argument above applies unchanged to this choice
of \(r\).

For even \(m=2^t m_0\) with \(m_0\) odd, use an actual Hadamard
matrix whenever \(t+2\) meets the symmetric-order bound for \(m_0\).
Otherwise that bound gives \(2^t=m_0^{o(1)}\) as \(m_0\to\infty\).
Tensor the odd construction by a Sylvester matrix of order \(2^t\).
The tensor preserves invertibility and both matching identities.
It multiplies the number of exact singular values by \(2^t\),
and the error in the count is at most
\(2^t m_0^{1/2+o(1)}=m^{1/2+o(1)}\). Bounded odd parts leave only
finitely many orders below their sufficient exponent. This proves
the assertion for all sufficiently large multiples of four.
[Symmetric-order bound](../../manuscripts/hadamard_orders_in_short_intervals.tex) ·
[Exact finite checks](../tests/test_exact_packet_subspace.py)

## Completing a primitive frame by separate column tests

Let \(n=4m\), \(p=2m\), and fix any ternary \(n\)-by-\(p\) matrix
\(F\) with \(F^{\mathsf T}F=pI\). Suppose its columns generate a
primitive sublattice of \(\mathbb Z^n\): every integral point in their
real span is an integral combination of the columns. Equivalently the
greatest common divisor of its maximal minors is one. For every column
\(F_j\), seek a vector \(u_j\) that is zero on its support, is a sign
at all its zeros and solves \(F^{\mathsf T}u_j=0\).

If these tests return linearly independent vectors, the columns
\(F_j+u_j,F_j-u_j\) form a Hadamard matrix of order \(n\). **For
odd \(m\), independence is automatic**, so the \(p\) tests may be
solved separately with any choice of solution at each column.

To prove the assertion, let \(K=\ker(F^{\mathsf T})\cap\mathbb Z^n\).
Its squared covolume in its span is \(p^p\). Indeed, by primitivity
extend the columns of \(F\) to a unimodular integer basis \(A=[F,B]\)
of \(\mathbb Z^n\). The last \(p\) columns \(L\) of \(A^{-\mathsf T}\)
are a basis of \(K\): for integral \(x\), the vector \(A^{\mathsf T}x\)
is integral and its first \(p\) coordinates vanish exactly on \(K\).
The bottom-right block of \((A^{\mathsf T}A)^{-1}\) is
\(L^{\mathsf T}L\). The complementary minor formula, or the determinant
of the Schur complement of \(F^{\mathsf T}F\), gives
\[
 \det(L^{\mathsf T}L)
  =\frac{\det(F^{\mathsf T}F)}{\det(A^{\mathsf T}A)}=p^p.
\]
Write \(U=[u_1,\ldots,u_p]=LT\) with \(T\) integral. When its columns
are independent, \(\det(U^{\mathsf T}U)=p^p(\det T)^2\ge p^p\).
Every \(F_j\) has exactly \(p\) nonzeros, leaving exactly \(p\) signs
in \(u_j\). The Gram determinant inequality gives the opposite bound
\(\det(U^{\mathsf T}U)\le\prod_j\|u_j\|^2=p^p\). Equality forces
\(U^{\mathsf T}U=pI\), and (5) now gives the full sign Gram.

For odd \(m\) reduce modulo two. Primitivity gives \(F\) full column
rank. Its columns are orthogonal to one another and to themselves
over \(\mathbb F_2\), since \(p\) is even. Their span of dimension
\(n/2\) is therefore its own orthogonal complement. The all-ones
vector belongs to it because all column weights are even. Write
\(Fw\equiv\mathbf1\pmod2\), choosing \(w\) binary. Every entry of the integral
vector \(Fw\) is odd, so its square is one modulo eight.
Consequently
\[
          p\,|\operatorname{supp}w|=\|Fw\|^2\equiv n=2p\pmod8.
\]
As \(p=2m\) with \(m\) odd, this gives
\(|\operatorname{supp}w|\equiv2\pmod4\). Every permitted choice has
\(U\equiv F+\mathbf1\mathbf1^{\mathsf T}
 =F(I+w\mathbf1^{\mathsf T})\pmod2\). The factor in parentheses is
invertible since \(\mathbf1^{\mathsf T}w=0\) in \(\mathbb F_2\).
Thus \(U\) has full rank already modulo two.

The full-matching construction preceding this criterion does not yield
a primitive \(F\) when an odd prime \(q\) divides \(m\). Its first
\(2r\) columns repeat the rows of \(W\) on the regular sites and vanish
on all tail sites. Modulo \(q\), \(W^{\mathsf T}W=0\) puts its column
space inside its orthogonal complement in the nondegenerate standard
space of dimension \(2r\). Its rank is at most \(r\). Even with all
\(k\) additional columns the rank of \(F\) is at most \(r+k<2r+k=p\).
Hence \(q\) divides every maximal minor. The separate-column criterion
requires another choice of the half-sums at these orders.
[Primitive order-twelve frame and exact sign recovery](../tests/test_exact_packet_subspace.py)
