# Extending both near-half sign frames at the same positions

For every sufficiently large multiple of four \(n\), set
\[
        D=n^{7/8}(\log n)^2,\qquad t=\lfloor(\log_2 n)/100\rfloor .
\]
There exist Hadamard orders \(a+b=n\), \(2D\le b-a<4D\), and a
symmetric square of signs of order \(n\) with trace zero and the
following properties. The first \(a\)
rows are a join of two Hadamard sources. The first \(a\) columns are
their transposes. One can prescribe \(t\) further full sign rows and
their transposed columns at matching positions. All \(a+t\) prescribed
rows are mutually perpendicular, as are all \(a+t\) prescribed columns.
Each of the \(t\) additional rows is perpendicular to **every** other
row of the sign square, and each additional column is perpendicular
to **every** other column.

The earlier fiber construction gives more additional rows on a single
axis. Here their heads must also be actual columns of the other donor
panel, and the two sets of suffixes must agree at all \(t^2\)
intersections. The construction chooses the larger donor with a Walsh
factor for precisely these requirements. Orthogonality between two
unspecified lines remains open.
[One-axis extension](sign_row_join_extension.md) ·
[One added row and column with arbitrary donors](two_axis_score_extension.md)

## Selecting the two matrices

Let \(L\) and \(K\) be the largest power of two and the largest
integer of the form \(4\cdot9^s\), respectively, at most \(n^{1/8}\).
Take \(P=2^{2t}\) and the dyadic \(Q=n^{o(1)}\) for which every
multiple of \(Q\) up to \(n\) is a Hadamard order. Choose
\(h\in\{1,2\}\) different from \(n\bmod3\). We use a prime with
\[
  n/2-2D<h(p+1)\le n/2-D,\qquad
  p\equiv n/h-1 \pmod {PLKQ/h}.
\]
The residue is odd and prime to three. The modulus grows with fixed
radical six and size at most \(n^{27/100+o(1)}\). The interval length
divided by the totient is at least \(n^{121/200-o(1)}\), which exceeds
\(n^{7/12+1/100}\) by a fixed power. The prime follows from (3.2)
of Thorner and Zaman.
[Prime estimate](https://arxiv.org/pdf/2108.10878#page=7) ·
[Uniform dyadic factor](symmetric_hadamard_orders.md)

Set \(a=h(p+1)\) and \(b=n-a=PLKz\). The smaller source \(A\) can
be taken symmetric. For \(p\equiv3\bmod4\), use the normalized
Paley matrix with all-positive border and core
\(\chi(i-j)-\mathbf1_{i=j}\). Permuting the finite columns by
\(j\mapsto-j\) makes the core symmetric. Double by the order-two
Walsh matrix when \(h=2\). For \(p\equiv1\bmod4\) we have \(h=2\).
The symmetric Paley conference matrix \(C\) gives the symmetric
Hadamard matrix with block rows \([C+I,C-I]\) and \([C-I,-C-I]\).
Choose a border coordinate \(c\) of \(A\) with diagonal \(+1\),
negating the whole matrix if necessary. Conjugating by a diagonal
sign matrix makes its row and column \(c\) positive.
In the symmetrized first construction the finite diagonal sums to
\(\sum_i\chi(2i)-1=-1\), canceled by the border. The Walsh double and
the symmetric conference construction both have trace zero as well.
[Paley's constructions](https://doi.org/10.1002/sapm1933121311)

For the larger matrix take \(H=W_P\otimes W_L\otimes H_K\otimes H_z\)
with the same \(K,z\) sources as in the one-axis construction.
The first factor has labels in \(\mathbb F_2^{2t}\). A fiber in
the argument below ranges over all \(L\) coordinates or all \(K\)
coordinates at fixed values of the other three. A slice fixes the
\(P,z\) coordinates and allows the \(L,K\) coordinates to vary.

## Matching the heads by ordinary donor columns

Choose distinct \(u_1,\ldots,u_t\ne c\) in \(A\). They can be chosen
so that the counts of the full \(t\)-bit column patterns on these
rows are all \(a/2^t+O(\sqrt a)\). Indeed two distinct columns agree
on exactly \(a/2\) rows, including \(c\). Sampling these row labels
without replacement outside \(c\) gives agreement probability at
most \(2^{-t}\). Counting ordered column collisions now bounds the
expected sum of squared deviations of the pattern counts by \(a\).
Thus random selection and checking take bounded expected time in
units of one trial. Let \(x_i\) be row \(u_i\) of \(A\) with position
\(c\) reversed. The target patterns
\((-x_1(r),\ldots,-x_t(r))\), indexed by \(r\le a\), have the same
count estimate, since only the pattern at \(c\) changed beyond a
common reversal.

Choose an incident column \(j_0\) of \(H\) of Walsh tag zero. The
selected columns \(\ell_i\) agree with \(j_0\) on \(L,K,z\) and
have Walsh tags \(e_i\) for \(1\le i\le t\). Choose \(t\) pivot
rows in the larger matrix with distinct \(L\)-labels and distinct
\(K\)-labels. Reserve one more unused label of each kind. Orient
the pivots at \(j_0\) positively for \(8\mid n\), negatively for
\(n\equiv4\bmod8\); write that sign as \(\epsilon\).
At \(\ell_j\) a pivot of tag \(\theta_i\) has sign
\(\epsilon(-1)^{(\theta_i)_j}\). Choose its first \(t\) bits so
these signs equal \(-x_j(u_i)\) for all \(j\). Its last \(t\) bits
are the \(i\)-th coordinate vector. Pair this pivot with row \(u_i\).

For the remaining rows of \(A\), exclude every larger label using a
pivot or reserved \(L\)- or \(K\)-label, and orient all eligible rows
positively at \(j_0\). These exclusions cost at most
\((t+1)(b/L+b/K)=O(n^{7/8}\log n)=o(b-a)\) rows. On every eligible
triple of \(L,K,z\) labels the patterns on the \(\ell_j\) are exactly
uniform as the Walsh tag varies. Every type thus has capacity at
least \((b-o(b-a))/2^t\), exceeding the target count since
\((b-a)/2^t\gg\sqrt a\). Pair all the remaining rows by type.
Denote the selected signed donor panel by \(B\). We have achieved
\[
                         B_{r,\ell_i}=-x_i(r)
                      \qquad(r\le a,\ i\le t).                 \tag{1}
\]

## Agreement of all the prescribed rows and columns

Use the one-axis fiber construction at these paired labels. For
\(8\mid n\), take a union \(S\) of whole fibers of size
\((b-a)/2\) and flip \(S\cup\{j_0\}\) in every pivot suffix.
For \(n\equiv4\bmod8\), take \(|S|=(b-a)/2+2\), including the
fiber of \(j_0\). Flip \(S\setminus\{j_0\}\) with the private
pair corrections in the one-axis proof. In both cases avoid the
entire \(t\) slices of the \(\ell_j\) in choosing the fibers and
corrections. There is room for this choice. The private sets for
all ordered pairs use \(O(t^2)\) slices, comprising \(O(t^2LK)\)
positions, and \(t^2LK=o(b-a)\). The remainder of \(S\) has size
divisible by four, much larger than \(LK\), and can be written as
a nonnegative combination of \(L\) and \(K\), since
\(\gcd(L,K)=4\). Its fibers take at most \(|S|/(LK)+2\) further
slices. In total these exclusions and allocations use \(o(b/(LK))\)
of the available slices. Adding the Walsh factor leaves all fiber
inner products unchanged up to a constant sign on the given fiber.

Write \(y_i\) for the resulting suffix from row \(B_{u_i,*}\). The
one-axis identities give \(Ax_i^{\mathsf T}=By_i^{\mathsf T}\);
the words \([x_i,y_i]\) are mutually perpendicular. To recall the
identities, each head is one flip from its parent and each suffix is
\((b-a)/2+1\) flips from its parent. Thus the parent score on both
sides is \(a-2\). Every other score on both sides equals \(-2\).
For the second congruence class the private correction for pair
\((i,j)\) changes the pivot overlap by two; the two changes to the
mutual suffix inner product from \((i,j)\) and \((j,i)\) cancel.
All head inner products for distinct heads vanish because they share
the same coordinate flip.
[Fiber identities and private pair corrections](sign_row_join_extension.md#polynomially-many-added-rows-in-both-congruence-classes)

Prescribe the first \(a\) rows as \([A,-B]\) and the first \(a\)
columns as their transposes. At the lower position \(\ell_i\) prescribe
the row \([x_i,y_i]\) and the corresponding transposed column. Equation
(1) gives their correct first \(a\) entries. The selected suffix
positions escaped every flip. Since \(u_i\ne c\), at their intersections
\[
       y_i(\ell_j)=B_{u_i,\ell_j}=-x_j(u_i)
                  =-A_{u_j,u_i}=-A_{u_i,u_j}=y_j(\ell_i).
\]
This proves that the two perpendicular frames occupy one common boundary.

## Making all the new lines globally perpendicular

Write the square as \([A,-B;-B^{\mathsf T},Z]\). Let \(J\) consist of
the \(t\) positions \(\ell_s\), with complement \(I\) in the suffix.
For head and suffix coordinates put
\[
    g_r=x_1(r)(x_s(r))_{s\le t},\qquad
    f_j=y_1(j)(y_s(j))_{s\le t}.
\]
Each vector has first entry one. Let \(V\) have as its columns all
\(G=2^{t-1}\) such types \(\tau\). Let \(m_\tau\) count the head
coordinates with \(g_r=\tau\) and \(N_\tau\) the suffix coordinates
in \(I\) with \(f_j=\tau\). The head estimate gives
\(m_\tau=a/G+O(\sqrt a)\). Before flipping, the \(t\) pivot rows of
the large donor have exactly uniform full signs on each group of
\(P\) coordinates with fixed \(L,K,z\), since the private Walsh bits
make their \(t\) row tags independent over \(\mathbb F_2\). The common
suffix mask leaves every projective type unchanged. The private pair
corrections can change types on at most \(O(t^2LK)\) coordinates in
total. Removing \(J\) changes any count by at most \(t\). It follows
uniformly, with \(d=b-a\), that
\[
       N_\tau\asymp b/G,\qquad N_\tau-m_\tau=(1+o(1))d/G .       \tag{2}
\]

Put \(F_{ij}=y_1(i)Z_{ij}y_1(j)\) and seek a symmetric \(F\).
Write \(R_{i\tau}\) for the desired signed sum of the entries in free
row \(i\) over columns of type \(\tau\). To make row \(i\)
perpendicular to every prescribed extra row we need
\[
       \sum_\tau \tau R_{i\tau}
        =y_1(i)\sum_{r\le a}B_{ri}x_1(r)g_r
             -\sum_{j\in J} F_{ij} f_j .                         \tag{3}
\]
Begin with provisional margins
\[
 R_{i\tau}=y_1(i)\sum_{r:g_r=\tau}B_{ri}x_1(r)+h_{i\tau}.
\]
The integers \(h_{i\tau}\) can be chosen with parities \(N_\tau-m_\tau\),
magnitudes \(O(tG)\), and \(Vh_i=-\sum_{j\in J}F_{ij}f_j\), using
column-vector notation for \(h_i\). To check this, subtract \(V(N-m)\)
from the required right side. The resulting vector is
\[
        w=\sum_{r\le a}g_r-\sum_{j\in I}f_j-\sum_{j\in J}F_{ij}f_j .
\]
Every coordinate is even since \(a+b\) is even. Modulo four,
\(w_s-w_1\) is twice the number of coordinates where the two full
marked words \(s,1\) disagree. At a disagreement the contribution is
\(2\bmod4\), including at a pinned coordinate whatever the sign of
\(F_{ij}\). The distance is zero or \(n/2\), which is even.
Consequently \(w/2\) is in the lattice of integer vectors of common
parity. The all-positive column and its \(t-1\) single-flip columns
in \(V\) form an integer basis of that lattice. For an input \(v\),
each single-flip coefficient is \((v_1-v_s)/2\) and the first
coefficient is \(v_1\) minus their sum. Write \(q\) for the vector
of residues of \(N-m\) in \(\{0,1\}\). Replacing \(N-m\) by \(q\)
preserves membership in the lattice after division by two. Apply
the basis formula to
\((-\sum_{j\in J}F_{ij}f_j-Vq)/2\), of size \(O(t+G)\), and add
twice the resulting coefficients to \(q\). This gives \(h_i\) as
claimed. In particular every \(R_{i\tau}\) has the right parity,
and (2) gives at least \(c d/G\) room to both signed endpoints.

## Symmetric block totals and a symmetric binary fill

Put \(E_{\nu\tau}=\sum_{i\in I:f_i=\nu} R_{i\tau}\) and
\(D_1=(E-E^{\mathsf T})/2\). This is an integer skew matrix because
both block totals have parity \(N_\nu N_\tau\). We also have
\[
                       V D_1 V^{\mathsf T}=0.                    \tag{4}
\]
Indeed a symmetric real orthogonal completion, after scaling by
\(1/\sqrt n\), exists for the prescribed boundary. Exchange each
prescribed coordinate vector with the corresponding prescribed
normalized row (as a column). This assignment on their span is an
isometric involution, because the prescribed rows are orthonormal and
the common submatrix is symmetric. Extend by the identity on the
orthogonal complement. After undoing the scale and applying the
gauge, its free block totals \(S\) are symmetric and satisfy
\(SV^{\mathsf T}=EV^{\mathsf T}\) by (3), proving (4).
By \(BB^{\mathsf T}=bI_a\), the contribution of the head sum to an
entry of \(E\) is at most
\(\sqrt{b\,m_\tau N_\nu}=O(b^{3/2}/G)\). The corrections contribute
\(O(tb)\). Both bounds are uniform.

We need an integer matrix \(T_1\) with \(T_1V^{\mathsf T}=0\) and
\(T_1-T_1^{\mathsf T}=D_1\). Let \(J_0\) map an integer vector \(z\)
of type coordinates to the basis representation of \(Vz\) just given.
Then \(VJ_0=V\), \(J_0\) factors through \(V\), and its maximum
absolute row sum is \(O(tG)\). Let \(U\) be the strictly upper
triangular part of \(D_1\). Take
\[
 T_1=J_0D_1(I-J_0)^{\mathsf T}
                   +(I-J_0)U(I-J_0)^{\mathsf T}.
\]
This kills \(V^{\mathsf T}\) on the right. Subtracting its transpose
gives \(D_1-J_0D_1J_0^{\mathsf T}=D_1\) by (4). Its largest entry
in absolute value is \(O((tG)^2(b^{3/2}/G+tb))\).

Distribute each row of \(T_1\) among its \(N_\nu\) physical rows.
For every coordinate first split its integer total into floors and
ceilings of its average. Apply \(I-J_0\) to each resulting physical
vector, written as a column. Their sum is unchanged, and these
integer vectors \(p_i\) lie in \(\ker V\). Each coordinate differs from
the corresponding average by \(O(tG)\). The magnitude of every
correction is therefore at most a constant times
\[
                  U_0=t^2G^2\sqrt b+t^3G^3+tG=o(d/G),
\]
where \(G\le n^{1/100}\). Replace \(R_{i\tau}\) by
\(R_{i\tau}-2p_{i\tau}\). All line moments and parities are preserved.
The block totals are now \(E-2T_1\), a symmetric matrix.

Convert each signed margin in a rectangle of width \(q'\) to its
plus degree by adding \(q'\) and dividing by two. Use the same
corrected physical margins for rows and transposed columns. Every
degree has room \(h_0=c_0d/G\) from both endpoints of its range
for a sufficiently small absolute \(c_0>0\). In any rectangle
of dimensions \(p',q'\asymp b/G\), the sum of all absolute row
and column degree deviations from \(q'/2,p'/2\), respectively, is
\(O((b/G)U_0)\). In fact the head sum on all physical rows has
Euclidean norm at most \(\sqrt{b m_\tau}\). Cauchy–Schwarz on row
type \(\nu\) gives \(O(b^{3/2}/G)\) for its absolute sum there.
The \(h_i\) and \(p_i\) terms contribute \(O((b/G)(tG+U_0))\).

For an off-diagonal rectangle the two degree totals agree. The
Gale–Ryser cuts for \(s\) rows are automatic for \(s\le h_0\) or
\(s\ge p'-h_0\). For an intermediate \(s\), constant degrees give
slack \((q'/2)\min(s,p'-s)\). Changing the degrees costs at most
their total absolute deviation \(o(q'h_0)\). Fill one rectangle
by bipartite integral flow, and the opposite one by transposition.
[Bipartite degree criterion](global_join_marks.md#filling-every-rectangle-with-signs)

The diagonal rectangles must themselves be symmetric. Consider one
of side \(p'\) with degrees \(e_i\). Prescribe any diagonal bits for
which the number of ones has the parity of the total degree. Subtract
the chosen bits from the corresponding degrees. We now seek
a simple undirected graph with these residual degrees. All lie in
\([h_0-1,p'-h_0]\) and their total is even. For \(s\le h_0-1\) the
right side of the Erdős–Gallai inequality is \(s(p'-1)\). For
\(s\ge p'-h_0+1\) the top \(s\) degrees already sum to at most
\(s(s-1)\). In between, the right side
\[
 s(s-1)+\sum_{i>s}\min(s,e_i)
\]
is at least \(\sum_i\min(s,e_i)-s\), after sorting the residual
degrees in decreasing order. The diagonal changes cost only \(O(p')\)
in total absolute deviation, so the bipartite cut slack is at least
\((p'/2)\min(s,p'-s)-o(p'h_0)>s\) there. Thus all the inequalities
hold. Take the graph adjacency matrix and restore the prescribed
diagonal bits. This gives the required symmetric binary rectangle.
Equivalently one may construct the simple graph by successively
joining a largest-degree vertex to vertices of largest remaining
degree.

Returning to signs and undoing the common gauge on both axes preserves
symmetry. Equation (3) gives orthogonality of every remaining physical
row to all \(t\) extra rows. Transposition gives the same assertion
for the columns in this very square.

Finally choose the diagonal so that the whole signed square has
trace zero. First take any admissible diagonal choice. The existence
of even one globally perpendicular row forces the total number of
negative diagonal entries to be even. Indeed conjugate by diagonal
signs and change the overall sign if necessary to make this row and
its transposed column positive. Every other row then has exactly
\(n/2\) negative entries, an even number. The off-diagonal negatives
occur in pairs. Conjugation leaves the diagonal unchanged, and the
overall sign change replaces its negative count by its complement
in the even integer \(n\).

On diagonal type \(\nu\) the attainable numbers of diagonal ones
form an entire parity class in \([0,N_\nu]\). Their sums therefore
fill a parity class from at most \(G\) to at least \(b-t-G\).
The sign gauge leaves diagonals unchanged. The prescribed head has
exactly \(a/2\) positive diagonal entries, and the pinned suffix has
some \(v\le t\). To reach \(n/2\) positives we need \(b/2-v\) from
the free types, well inside this interval. The parity just proved
ensures this value is in the attainable class, since \(n/2\) is even.
Making this diagonal choice in the same graph realization leaves all
the marked inner products exact.

The resulting symmetric sign square \(M\) has at least \(t\)
eigenvalues \(+\sqrt n\) and at least \(t\) eigenvalues \(-\sqrt n\),
counted with multiplicity. For each marked coordinate \(i\),
\(M^2e_i=ne_i\). The vectors \(e_i\pm M e_i/\sqrt n\) give the two
eigenvalues. For either choice of sign their restrictions to the first
\(a\) coordinates are the mutually perpendicular heads, up to a
common scalar. This proves independence. Thus the characteristic
polynomial is divisible by \((X^2-n)^t\).
