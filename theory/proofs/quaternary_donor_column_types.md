# Completing a donor from its restricted column types

Let \(H\) be a fourth-root Hadamard matrix of order \(w\). Keep a specified
list of \(r\) row labels and write \(U\) for the corresponding \(r\times w\)
matrix. Suppose a proposed replacement \(V\) has fourth-root entries,
\(VV^*=wI_r\), and each column of \(V\) is a fourth-root multiple of some
column of \(U\). The proposal can use the same column several times.

**If \(2r\ge w\), the prescribed rows \(V\) extend to a fourth-root
Hadamard square in their literal gauges and row positions.** Above half
height a permutation and phasing of the donor columns suffice. At half
height one additional operation can be needed.

For each proposed column, choose any matching donor label \(j\) and record
its fourth-root phase. Temporarily remove these phases. Write \(m_j\) for
the number of times label \(j\) was chosen, \(u_j\) for column \(j\) of
\(U\), and \(x_j=m_j-1\). The equality of the two row Grams gives
\[
  \sum_j x_j u_j u_j^*=0 .
\]
Taking the squared Frobenius norm gives \(x^{\mathsf T}Kx=0\), where
\(K_{jk}=|u_j^*u_k|^2\). Its diagonal entries are \(r^2\); its row
sums are \(wr\), since \(UU^*=wI_r\). Expanding squares yields
\[
 x^{\mathsf T}Kx
   =r(2r-w)\sum_j x_j^2+
      \sum_{j<k}K_{jk}(x_j+x_k)^2 .
\]
When \(2r>w\), this forces every \(m_j=1\). At \(2r=w\), the deviations
must have opposite signs and equal magnitude wherever \(K_{jk}>0\) for
\(j\ne k\). Each label has positive weighted degree \(r^2\) off the
diagonal. Since \(x_j\) is an integer at least \(-1\), it belongs to
\(\{-1,0,1\}\). Every neighbor of a doubled label has multiplicity zero.
This argument allows identical projective columns to carry different donor
labels. Indeed at half height two parallel labels have \(K_{jk}=r^2\),
using the entire off-diagonal row sum at each endpoint.

Copy a singly used full donor column. For each doubled label, write the
original column in the selected and complementary row positions as
\((u_j,v_j)\). Use the two columns \((u_j,v_j)\) and \((u_j,-v_j)\).
They are perpendicular because the two row sets have the same size.
For any other surviving label \(k\), \(u_j^*u_k=0\). Orthogonality
in \(H\) gives \(v_j^*v_k=0\) as well, so either choice of the lower
sign preserves the cross inner product. Pairs of single columns retain
their original inner product. Restore the prescribed phases and column
order to finish the construction.

## Adding donor rows to reach half height

The choice of matching labels can matter below half height. Fix such an
assignment, and for every unselected donor row form its proposed image by
copying the assigned columns with their recorded phases. We can decide
whether some of these rows enlarge \(V\) to an orthogonal bank of height
\(w/2\). This concerns even \(w\). When every \(m_j=1\) we can already
use the full donor.

Otherwise, form the Hermitian matrix
\[
  L=H\operatorname{diag}(m_j-1)H^*.
\]
All its diagonal entries vanish since the multiplicities sum to \(w\).
Join rows \(i,k\) when \(L_{ik}\ne0\), giving that edge weight
\(|L_{ik}|^2\). A set of distinct rows retains its Gram under the
proposed copying exactly when it contains no edge. Every vertex has the
same strictly positive weighted degree, because
\[
  (L^2)_{ii} = w\sum_j(m_j-1)^2 |H_{ij}|^2 = w\sum_j(m_j-1)^2 .
\]

An independent set containing half the vertices receives exactly half the
total vertex degree. All of this weight crosses to its complement, which
has the same total degree. Consequently the complement has no internal
edge. Conversely, in each bipartite component the two sides have the same
total edge weight and thus equally many vertices. A suitable half set
exists precisely when the graph is bipartite and the prescribed rows in
each component all have the same color. In each component choose their
color, or either color if none were prescribed. The union gives the
required half, where the doubling proof applies verbatim. In particular
any \(m_j>2\) rules out this choice of labels immediately.

The implementation assigns matching labels in cyclic order within each
projective column type. The graph test is exact for this assignment.
A different matching of repeated types can give another graph, and can
succeed after the first matching fails. Computing the weighted Gram,
checking the input, and constructing the square take \(O(w^3)\)
arithmetic operations in total.

The order-four tests exhaust all assignments of four ordered source column
labels on each of a Fourier and a Walsh donor at half height. An order-16
test changes the multiplicities at one column label of the Walsh factor
in a tensor product, retains single columns at the other labels, and reconstructs the entire
square with only five of its sixteen rows prescribed. An order-eight
example illustrates the dependence on matching below half height.
[Implementation](../code/quaternary_donor_column_completion.py) ·
[Tests](../tests/test_quaternary_donor_column_completion.py)
