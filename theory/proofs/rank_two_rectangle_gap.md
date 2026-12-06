# A square-root gap for rank-two Gram errors

Let \(Y\) be an \(n\)-square sign matrix. Count the unordered row pairs
with nonzero inner product, and call their number \(e_r\). Define
\(e_c\) in the same way for columns. Suppose
\(\operatorname{rank}(YY^{\mathsf T}-nI)\le2\). For every fixed
\(\gamma<3\sqrt2\), at all sufficiently large multiples of four,
\[
       e_r+e_c<n+\gamma\sqrt n
       \quad\Longrightarrow\quad
       \text{one can recover a Hadamard matrix of order }n.
\]
If the Gram error is zero, the input is already Hadamard. Otherwise
four explicit rectangles suffice. The counting hypothesis concerns the
original sign matrix, before any entry is changed.

## A finite test on four rectangles

An active label has a nonorthogonal partner on its own axis. Write
\(r,c\) for the active row and column counts. A nonzero rank-two
Gram error splits the active rows into the two parts of a complete
bipartite graph, and likewise for the columns. Write \(r_i,c_j\)
for their sizes, with \(i,j\in\{1,2\}\). If \(rc<3n\), the following
strict inequality guarantees recovery by flipping one rectangle.
\[
 rc-2n<
 2\sum_{i,j}\min(r_i,c_j).                                      \tag{1}
\]
Without a rank hypothesis, the condition \(rc<3n\) itself implies
that the defect rank is zero or two. Indeed, that rank is at most
\(rc/n\), and a nonzero symmetric traceless matrix has rank at least
two. [Support bound](gram_support_repair.md#the-support-bound)

To prove (1), take the disjointly supported left unit vectors
\(a_1,a_2\) and right unit vectors \(b_1,b_2\) for the two exceptional
singular planes. In these bases the action of \(Y\) has coefficient
matrix \(M=\left(\begin{smallmatrix}s&t\\t&s\end{smallmatrix}\right)\),
where \(s^2+t^2=n\) and \(st\ne0\). The \(r_i\)-by-\(c_j\) physical
rectangle \(A_{ij}\) satisfies
\[
       A_{ij}b_j=M_{ij}a_i,\qquad
       A_{ij}^{\mathsf T}a_i=M_{ij}b_j.
\]
Indeed, restrict \(Yb_j\) to the support of \(a_i\), and transpose
for the second identity. If \(A_{ij}=M_{ij}a_i b_j^{\mathsf T}\),
flipping it changes one coefficient's sign. Both rows of the new
\(M\) have norm \(\sqrt n\) and are perpendicular, while the other
singular directions keep their singular value \(\sqrt n\).
[Exceptional bases and the four flips](gram_support_repair.md#rank-two-the-determinant-and-the-exact-test-for-a-rectangle-flip)

The vectors on the active rows perpendicular to every clean column
form a space of dimension at most \(rc/n\). To see this, pad them
with zeros on the clean rows. Their projector is bounded above by
the projector perpendicular to the clean columns, whose diagonal is
identically \(c/n\). Sum these diagonal bounds over the \(r\) active
coordinates. The space contains \(a_1,a_2\), so \(rc<3n\) forces it
to equal their span. The transpose gives the same conclusion for
\(b_1,b_2\). [Exterior kernels](gram_rank_pair_probability.md#testing-every-repair-on-the-active-rectangle)

Fix one rectangle. Write \(R=r_i,C=c_j,m=|M_{ij}|\) and
\(h=RC-m^2\). By sign changes take both singular vectors \(a,b\)
positive on the rectangle, and choose its overall sign so that
\(Ab=ma\). Keep track of the same row and column sign changes when
testing the exterior. Put \(\alpha=\max a_p\). Cauchy–Schwarz on
the row attaining the maximum gives \(m^2\alpha^2\le C\). Therefore
\[
 h=\sum_{p=1}^R(C-m^2a_p^2)
   \ge C\sum_p\bigl(1-(a_p/\alpha)^2\bigr)
   \ge C\sum_p(1-a_p/\alpha).                                  \tag{2}
\]
Write \(v\) for the signs of any clean column on these \(R\) sites.
Since \(v^{\mathsf T}a=0\), the integer \(\sum_p v_p\) has absolute
value at most \(h/C\), and has the parity of \(R\). If \(R\) is
even and \(h<2C\), this integer vanishes. Thus the indicator of the
row part, extended by zero, belongs to the exterior kernel. Its
support misses the other part, so it is proportional to \(a\).
For odd \(R>1\), the odd-part argument in the next section uses
only \(R>1\). It gives \(h/C\ge 3-c/n\ge2\) if \(a\) is
nonconstant. A singleton is constant as well. Thus \(h<2C\) forces
\(a\) constant for every \(R\). Transposition gives the analogous
conclusion for \(b\) when \(h<2R\).

With both vectors constant, every row has the same signed sum and
every column has the same signed sum. If \(k>0\) entries are negative,
each row and each column has one, so \(k\ge\max(R,C)\). Since
\(m=(RC-2k)/\sqrt{RC}>0\), we then have
\[
              h=4k(1-k/(RC))>2k\ge2\max(R,C).
\]
This contradicts the two strict size bounds on \(h\). Consequently
the rectangle is all positive in this gauge and its flip repairs
the matrix. The four values \(r_ic_j-M_{ij}^2\) sum to \(rc-2n\),
so (1) ensures that one rectangle passes the test. Its location
can be found by trying the four flips and checking the integer Gram.

The same kernel argument also describes the scope of this repair.
When \(rc<3n\), any alteration preserving the three exterior blocks
and producing a Hadamard matrix has its column and row spaces in the
two exceptional planes. Its restriction to a changed rectangle is
thus a nonzero multiple of \(a_ib_j^{\mathsf T}\). Every changed sign
there differs by two, forcing both vectors flat and the old signs
aligned. Hence if any repair on this active rectangle exists, at
least one of the four individual flips succeeds.

## A stronger estimate for large parts

For \(\min(R,C)\ge4\) the same rectangle can be repaired whenever
\[
       h<\min\bigl((3-c/n)C,(3-r/n)R\bigr).                    \tag{3}
\]
The distinction between the part size \(C\) and the total active
size \(c\) matters here. Put \(w_p=1-a_p/\alpha\), \(L=\sum w_p\),
\(Q=\sum w_p^2\), and \(T=2L-Q\). We prove that a nonconstant \(a\)
has \(T\ge3-c/n\). By (2) this suffices on the row side. Assume
\(T<3\), so \(L\le T<3\).

If \(R\) is odd, there is a clean column, since \(c=n\) and
\(rc<3n\) would force \(r=2\). A clean column \(v\) on this part has
\(\sum v_p=v^{\mathsf T}w\), an odd integer of magnitude at most
\(L<3\). Orient each clean column so that this sum is one. Thus
\(L\ge1\). The negative entries carry total weight \((L-1)/2\).
If \(w_p>(L-1)/2\), every such column has \(v_p=1\). They all
annihilate \(\mathbf1-e_p\), a nonzero vector with a zero coordinate
on this part, contradicting the exterior kernel description. Thus
\(Q\le L(L-1)/2\).

Extend \(w\) by zero to the full row set. The normalized clean
columns are orthonormal, and each has inner product of magnitude
\(1/\sqrt n\) with \(w\). Bessel's inequality gives \(Q\ge1-c/n\).
Consequently \(L\ge2-c/n\), since \(L(L-1)\ge2(1-c/n)\).
The quadratic \((5L-L^2)/2\) is concave on \([2-c/n,3]\).
Its two endpoint values are at least \(3-c/n\). It follows that
\(T\ge(5L-L^2)/2\ge3-c/n\).

If \(R\) is even and \(a\) is nonconstant, some exterior column has
nonzero signed sum. Otherwise the indicator of this part would belong
to its one-dimensional kernel. Thus \(2\le L<3\), and the possible
column sums are \(0,\pm2\). Number the weights so that
\(1>w_1\ge w_2\ge\cdots\ge0\). We claim
\[
              w_2>(L-2)/2,\qquad w_1+w_2>L/2 .
\]
Indeed \(T<3\) requires \(Q>2L-3\). If \(w_2\le(L-2)/2\), then
\(Q\le w_1^2+(L-2)(L-w_1)/2\). This convex quadratic on
\([0,1]\) has both endpoint values at most \(2L-3\) for
\(2\le L\le3\). For the second claim, if \(w_1\le L/4\) then
\(Q\le L^2/4\le2L-3\). Otherwise \(w_2\le L/2-w_1\) would give
\(Q\le w_1^2+(L/2-w_1)(L-w_1)\). Its maximum on \([L/4,1]\)
occurs at an endpoint. The bounds there are \(L^2/4\) and
\(1+(L-2)(L-1)/2\), again both at most \(2L-3\).

For a clean column of sum two the negative entries have total
weight \((L-2)/2\), so its first two signs are positive. Negating
gives the corresponding conclusion at sum minus two. If its sum is
zero, half the weight is on each sign, so the first two signs are
opposite. Every clean column therefore annihilates
\(\mathbf1-e_1-e_2\). This contradicts the one-dimensional kernel,
since \(R\ge4\) and \(a\) has no zero entries. Thus \(T\ge3\)
when \(R\) is even and \(a\) is nonconstant.

If (3) holds, both singular vectors must now be constant. For a
nonaligned rectangle with both vectors constant we saw that
\(\max(R,C)\le k<RC/2\). The function \(4k(1-k/(RC))\) increases
on this range, giving \(h\ge4\max(R,C)(1-1/\min(R,C))\ge3\max(R,C)\).
This proves (3).

## From rectangle sizes to pair counts

Put \(D=e_r+e_c-n\). The projector count gives
\[
 D\ge0,\qquad
 1+D/n\ge \tfrac12(r/c+c/r)\bigl(2-2n/(rc)\bigr),
 \qquad 2n\le rc.                                               \tag{4}
\]
Every active row has at least \(n/c\) neighbors, and every active
column at least \(n/r\). Since the graphs are complete bipartite,
\(r_i\ge n/c\) and \(c_j\ge n/r\) for both parts.
[Projector count](gram_rank_pair_probability.md#the-projection-onto-the-gram-defect)

It suffices to consider unrepairable inputs with \(D=O(\sqrt n)\).
Both factors on the right of (4) are at least one. Hence \(rc\sim2n\)
and \(r/c\to1\), giving \(r,c\sim\sqrt{2n}\) and eventually
\(rc<3n\). All four part sizes are at least \((1-o(1))\sqrt{n/2}\).
Failure of (3) on each of the four rectangles yields
\[
 H:=rc-2n\ge(3-o(1))\sum_{i,j}\min(r_i,c_j)
      \ge(12-o(1))\sqrt{n/2}.
\]
Finally (4) gives \(D\ge nH/(2n+H)\), proving
\(D\ge(3\sqrt2-o(1))\sqrt n\).

For a law **supported on Gram defect rank at most two**, let \(p_n\)
be the chance that a uniform distinct pair is nonorthogonal, choosing
the row or column axis with equal probability. Then
\(\mathbb E(e_r+e_c)=n(n-1)p_n\), so after the four flips are tried
the success probability is at least
\[
              1-\frac{n(n-1)p_n}{n+\gamma\sqrt n}
\]
for fixed \(\gamma<3\sqrt2\) and all sufficiently large admissible
orders with positive denominator. Obtaining a positive bound at
each such order still requires constructing a law with the stated
rank and pair counts.

The finite replay enumerates all 512 dephased inputs of order four
and tests the exceptional blocks of a Walsh perturbation of order
sixteen directly in the integer Grams. It also checks a local
limitation on the estimate. Use four columns, make four different
rows negative once each, and set all other signs positive. The
right singular vector is constant, the left has magnitudes in the
ratio two to one, and the loss is exactly \(3C\). At each tested
height from five through eight the sign vectors perpendicular to
the left vector span its whole hyperplane. This is a rectangular
example; a full square would also have to realize the other three
rectangles and the two exterior panels.
[Exact finite controls](../tests/test_rank_two_rectangle_gap.py)
