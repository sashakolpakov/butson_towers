# Full rank with \(O((\log n)^5/\log\log n)\) failed partners on average

For every sufficiently large multiple of four \(n\) there is a **nonsingular
symmetric sign matrix** of order \(n\) whose row and column failure
probabilities satisfy
\[
 p_r=p_c\asymp \frac{(\log n)^5}{n\log\log n}.
\]
A failure means that two uniformly chosen distinct rows or columns have
nonzero inner product. The construction retains \(4L\) mutually
orthogonal rows, where \(L\asymp n\log\log n/(\log n)^5\).
The [earlier choice of copy signs](crt_tagged_pair_bound.md) has the
same failure rate and rank \(o(n)\). Here the sign matrix on the full
copies has a prescribed kernel. The blocks meeting the smaller spatial
groups supply exactly its missing directions.

## Groups and multiplicities

Put \(N=n/4\). Use the pairwise coprime odd group sizes \(p_s=|W_s|\)
from the [singleton construction](crt_tagged_pair_bound.md), for
\(1\le s\le k\). Write \(L=\prod_s p_s\), \(Q=\sum_s p_s\), and
\(R=N/L\). The estimates needed below are
\[
 R\asymp Q\asymp\frac{(\log N)^5}{\log\log N},\qquad
 k=O\!\left(\frac{\log N}{\log\log N}\right),\qquad
 \sum_s 1/p_s=O(1).
\]
Let \(G=K\times\prod_s W_s\), where \(K\) is the Klein four-group.
The [compatible spatial matrices](crt_pair_probability.md) give a
symmetric Hadamard matrix \(H\) on \(G\) and one on every subgroup of
coordinates retaining \(K\). If one deletes coordinates with combined
size \(d\), summation along them multiplies the smaller kernel by
\(\sqrt d\). All projections below keep \(K\).

Take \(q\) to be the smallest power of two at least \(k+1\). Use
\(t=q-1\) types, called singleton types, each omitting one \(W_s\).
Each coordinate occurs once or twice on their list of omissions,
since \(k\le t<2k\) for \(k\ge2\). For a singleton type \(i\), let
\(s(i)\) denote its omitted coordinate, \(d_i=p_{s(i)}\), \(G_i\)
its spatial group, and \(H_i\) its spatial Hadamard matrix.

Give each type \(i\) a multiplicity \(a_i\) divisible by four in
the interval
\[
 12(d_i+t+2)\le a_i<12(d_i+t+2)+4d_i .
\]
For each \(s\), choose their residues so that
\((L/p_s)\sum_{i:s(i)=s} a_i\equiv N\pmod{p_s}\). One can assign
residue zero to an extra occurrence, then solve for the last
occurrence. Each interval contains a representative of the desired
residue divisible by four. The Chinese remainder theorem now makes
\(A=(N-\sum_i a_i L/d_i)/L\) integral. Since each coordinate occurs
at most twice,
\[
 \sum_i a_i/d_i=O(k),\qquad
 \sum_i a_i=O(Q+k^2)=O(Q),\qquad
 \sum_i a_i^2/d_i=O(Q+k^2)=O(Q).
 \tag{1}
\]
In particular \(A=R-O(k)\). Split the full group into a type \(D\) of
multiplicity \(a_D=qb\), with \(b=\lfloor A/q\rfloor\), and an
exceptional type \(E\) of multiplicity \(e=A-a_D<q\). Omit \(E\) if
\(e=0\). For all sufficiently large \(N\), \(q>2\), \(b>2\), and
the \(D\) columns have proportion \(a_D/R=1-O(k/R)\).

## Entries of the square

A row or column label consists of a type, a copy index and a spatial
position. In each singleton copy space \(\mathbb R^{a_i}\), choose the
following mutually orthogonal sign vectors:
\[
 \mathbf1,\qquad v_{i,z}\ (z\in W_{s(i)}),\qquad
 u_{ij}\ (j\ne i\text{ a singleton type}).
\]
This requires \(d_i+t\) rows of length \(a_i\).
Graham and Shparlinski's unconditional partial-Hadamard bound supplies
at least \(a_i/3\) rows for all sufficiently large \(a_i\). The
multiplicities tend to infinity uniformly. Column sign changes make
one chosen vector constant. [Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

Partition the \(a_D\) full copies into \(q\) equal classes of size \(b\).
Assign the \(q-1\) nonconstant Walsh characters on the class labels
bijectively to the singleton types. Write \(w_i\) for the corresponding
sign vector of length \(a_D\), constant within each class.

Between two singleton types \(i\ne j\), use the rectangular matrix
\(K_{ij}\) formed by projecting both spatial groups onto their common
coordinates and evaluating the Hadamard matrix there. The physical
block is \((u_{ij}u_{ji}^{\mathsf T})\otimes K_{ij}\).
Within type \(i\), use \((J-2I_{a_i})\otimes H_i\), where \(J\)
always denotes the all-ones matrix of the required size. The block
from \(D\) to \(i\), at labels \((a,x)\) and \((c,y)\), is
\[
          w_i(a)\,v_{i,x_{s(i)}}(c)\,H_i(x|_{G_i},y).
 \tag{2}
\]
Use its transpose in the other direction.

Within \(D\), take \(C\otimes H\). Index each class by \(\mathbb Z/b\),
let \(P\) be cyclic shift by one, and let \(T\) be reflection \(h\mapsto-h\).
The diagonal class blocks of \(C\) are \(J_b-2T\), and its off-diagonal
class blocks are \(J_b-2PT\). Both permutations \(T,PT\) are symmetric.
Between \(E\) and any other type use all copy signs \(+1\) and the
Hadamard kernel on their common coordinates. Within \(E\), use
\(B_e\otimes H\) with \(B_1=[-1]\) or \(B_e=2I_e-J_e\) for \(e\ge2\).
This specifies a symmetric sign square.

## Surviving row pairs

Call two labels compatible here if they agree on \(K\) and all odd
coordinates both labels possess. Through \(E\) columns, only compatible
pairs contribute. Indeed each block there has a constant copy
coefficient at a fixed pair of copies. Summing out coordinates occurring
in just one spatial kernel reduces the remaining sum to an inner product
in the Hadamard matrix on the common coordinates.

For two distinct row types, a singleton summation type different from
both supplies two orthogonal copy words, including \(\mathbf1\) for
\(E\). If the summation type equals one of the row types, its
\(J-2I\) can leave a nonzero copy contraction. In that case the
other copy factor is independent of the spatial column, and the
coordinate-sum identity again requires compatibility. In particular,
for a \(D,i\) pair summed through \(i\), the two spatial kernels
already live on the same \(G_i\). Through \(D\) columns different
singleton types use orthogonal \(w_i\)'s. A singleton and \(E\) use
\(w_i\) and \(\mathbf1\). For \(D,i\) rows the copy contraction is
zero because \(Cw_i=0\), as proved below. Finally \(D,E\) through
\(D\) uses two full spatial kernels. Thus any contributing pair of
distinct row types is compatible.

For \(D,D\) rows, the singleton column copies in (2) test equality
of the omitted coordinate and their spatial kernel tests all others.
The full column types test the full spatial label. Hence distinct
spatial positions give orthogonal \(D\) rows, even in different
copies. For \(i,i\) rows, summation through \(D\) may weight the
column coordinate \(y_{s(i)}\) by two \(v\)-entries. The kernel
\(H_i\) omits that coordinate, so this weight factors out of its
orthogonality test. Through singleton columns \(j\) an \(i,i\) pair
can differ in at most the one retained coordinate \(s(j)\).
For \(E,E\) rows the same one-coordinate allowance holds through
singleton columns, and the full column types test all coordinates.

For independent uniform labels put \(\pi_i=a_i/(Rd_i)\),
\(\pi_D=a_D/R\), \(\pi_E=e/R\), and \(d_D=d_E=1\). Conditional on
types \(\alpha,\gamma\), compatibility has probability at most
\(d_\alpha d_\gamma/(4L)\). The additional allowance for two type
\(i\) rows has conditional probability at most \(d_i(1+Q)/(4L)\),
and that for type \(E\) has probability at most \((1+Q)/(4L)\).
Thus the overall failure probability is at most
\[
 \frac1{4L}\left[
  \left(\sum_\alpha\pi_\alpha d_\alpha\right)^2+
  \frac{1+Q}{R^2}\left(\sum_i\frac{a_i^2}{d_i}+e^2\right)
 \right]=O(1/L).
\]
The first sum is \((A+\sum_i a_i)/R=O(1)\) by (1). The last bound
also uses \(e^2=O(k^2)=O(Q)\). Conditioning on distinct labels
costs at most \(n/(n-1)\).

Each row of \(C\) has exactly \(q\) negatives. Two \(D\) rows with
the same position therefore have inner product at least
\(4L(a_D-4q)\) on the \(D\) columns. The other columns have total
width \(n-4La_D=o(n)\), so distinct copies at that position always
fail for large \(n\). Their unconditional probability is
\(\pi_D^2(1-1/a_D)/(4L)\asymp1/L\). This gives the matching lower
bound on both axes.

## Decomposing the copy spaces

It remains to prove nonsingularity. Use the usual Euclidean inner
product and normalize each copy word when taking its coordinate.
In the \(D\) copy space, a vector decomposes into a class-uniform
part (the same \(b\)-vector on each of the \(q\) classes) and a
class-contrast part. On the class-contrast part the internal operator
is \(-2(I-P)T\). Its kernel consists of vectors constant within
each class, with class values summing to zero. These are precisely
the span of the \(w_i\). On the class-uniform part the internal
operator is
\[
           qJ_b-2[I+(q-1)P]T .
\]
It has eigenvalue \(c_D=q(b-2)>0\) on the constant vector, and is
invertible on its orthogonal complement because all eigenvalues of
\(P\) have modulus one and \(q>2\). Symmetry of \(C\) now shows it
is invertible on the complement of its stated kernel. The directions
perpendicular to all \(w_i\) and to \(\mathbf1_D\) couple only to
\(C\otimes H\), which is invertible there.

Within a singleton bank, \(J-2I\) has eigenvalue \(a_i-2>0\) on
\(\mathbf1_i\) and equals \(-2I\) on the orthogonal complement.
Any direction perpendicular to all the specified words couples
only to its diagonal spatial block \(-2H_i\). The nonconstant
specified words couple in two ways.

First group the \(p_{s(i)}\) lines generated by the \(v_{i,z}\)
over all spatial positions. By (2), the line for \(z\), tensored with
a spatial vector \(f\) on \(G_i\), maps into the normalized \(w_i\)
line on \(D\) as the function
\[
       x\longmapsto
       \sqrt{a_Da_i}\,\mathbf1_{\{x_{s(i)}=z\}}\,
                      (H_i f)(x|_{G_i}).
\]
These slices partition \(G\). Together they give an isomorphism
onto the whole spatial space of the \(w_i\) line. No other sector
couples to these lines. The resulting symmetric matrix has the form
\(\left(\begin{smallmatrix}0&M\\M^{\mathsf T}&B\end{smallmatrix}\right)\)
with \(M\) square and invertible. Its kernel is zero.

Second, the \(u_{ij}\) line couples only to its own diagonal and to
the \(u_{ji}\) line. The two diagonal blocks are \(-2H_i,-2H_j\),
and the off-diagonal block is \(\sqrt{a_i a_j}\,K_{ij}\). To check
its Schur complement, write \(G_T\) for the common spatial group,
\(H_T\) for its Hadamard matrix, and \(U_i,U_j\) for pullback of
functions from \(G_T\). With \(m_i=|G_i|/|G_T|\), one has
\[
 U_i^{\mathsf T}U_i=m_i I,\qquad H_iU_i=\sqrt{m_i}\,U_iH_T,\qquad
 K_{ij}=U_iH_TU_j^{\mathsf T}.
\]
The first identity counts preimages and the second is the coordinate
sum for the kernel. They give
\[
 H_i^{-1}K_{ij}H_j^{-1}K_{ij}^{\mathsf T}
       =\sqrt{m_i m_j}\,\frac{U_iU_i^{\mathsf T}}{m_i}.
\]
The last factor is an orthogonal projection. The Schur complement
is invertible because \(a_i a_j\sqrt{m_i m_j}>4\). This includes
two distinct types omitting the same coordinate, for which
\(m_i=m_j=1\).

## The constant copy directions

If \(e\ge2\), the copy directions in \(E\) perpendicular to its
constant are acted on by \(2H\) and couple to nothing else. The
remaining directions are the constant copy lines of \(D\), every
singleton, and \(E\) when present. With \(E\) absent their blocks
are the invertible diagonal blocks \(c_DH\) and \((a_i-2)H_i\).

When \(e>0\), the \(E\) line couples to the \(D\) line by
\(\sqrt{e a_D}H\) and to the \(i\) line by
\(\sqrt{e a_i}\,U_iH_i\), now writing \(U_i\) for pullback from
\(G_i\) to \(G\). The diagonal at \(E\) is \(c_E H\), where
\(c_E=2-e\) for \(e\ge2\) and \(c_E=-1\) for \(e=1\).
Schur elimination of the \(D\) and singleton lines yields an
operator \(S\) on the full spatial group with
\[
 H^{-1}S
  =\left(c_E-\frac{e a_D}{c_D}\right)I
    -\sum_i\frac{e a_i\sqrt{d_i}}{a_i-2}\,
                         \frac{U_iU_i^{\mathsf T}}{d_i}.
\]
Here \(H U_i=\sqrt{d_i}U_i H_i\), and each final factor is an
orthogonal projection. Since \(c_E\le0\) and \(e a_D/c_D>0\), the
right side is negative definite, including at \(e=2\). This last
block is invertible, completing the rank proof.
