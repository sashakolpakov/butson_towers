# Repairing local sign errors and the determinant gap

Let \(W(X)=(\det X)^2/n^n\) for a square sign matrix of order \(n\).
At infinitely many orders \(n\equiv4\pmod8\), the binary isometry source
contains a non-Hadamard matrix with \(W=1-96/n+O(n^{-2})\). Thus its
known upper bound \(W\le e^{-4/n}\) for failures has the correct order
of magnitude for the gap. We give a polynomial-time repair whenever
the errors occupy \(a\) rows with at most \(s\) incorrect signs per row
and \(2as<n\). This sufficient condition applies to arbitrary sign
matrices. A determinant estimate alone gives no such locality promise.
[Determinant gap](theta_source_determinant.md#a-positive-determinant-weight-for-the-square-theta-kernel)

A [bounded-distance decoder](hadamard_decoding_radius.md) handles errors
in arbitrary positions whenever fewer than half an order of signs change.

## Finding the changed rows and their original signs

Suppose the unknown Hadamard matrix is \(H\), and put \(d_i=X_i-H_i\).
The graph on the rows of \(X\) joins distinct rows of nonzero inner
product. An unchanged row has degree at most \(a\). If \(e_i>0\) signs
of row \(i\) changed, Parseval in the basis of Hadamard rows gives
\[
       \sum_j(d_i\cdot H_j)^2=4ne_i,\qquad
                         |d_i\cdot H_j|\le2e_i .
\]
At least \(n/e_i\) terms are nonzero. For \(j\) outside the changed
set \(R\) they equal the observed \(X_i\cdot X_j\). Thus row \(i\)
has degree at least \(n/e_i-a>a\). The equation
\(\#\{i:\deg(i)>a\}=a\) identifies \(a\) uniquely by monotonicity,
and the higher-degree rows give exactly \(R\).

In the Parseval expansion \(nd_i=\sum_j(d_i\cdot H_j)H_j\), deleting
the \(a\) unknown terms costs at most \(2as<n\) in each coordinate.
Consequently for each changed row the exact answer is
\[
   H_i=\operatorname{sign}\left(n X_i-
                      \sum_{j\notin R}(X_i\cdot X_j)X_j\right).
\]
The formula works after transposition as well. Without a promise of
an underlying \(H\), the algorithm returns a repair only after an
exact check. [Implementation](../code/parseval_sign_repair.py)

There is also a certificate using only the known rows and a few
columns of the projection. Check that the rows \(Y=X_{R^c,:}\) are
mutually orthogonal. Write \(P=I-Y^{\mathsf T}Y/n\), \(K=nP\) and
\(U=X_{R,:}P\). Choose \(a\) independent columns \(J\) of \(U\) and
set \(B=\operatorname{sign}(U_{:,J})\), requiring nonzero entries.
Suppose

- \(B^{\mathsf T}B=K_{JJ}\) and every entry of
  \(Z=B^{-\mathsf T}K_{J,:}\) is an odd integer.
- The diagonal of \(U_{:,J}B^{-1}\) is positive, and each diagonal
  entry exceeds the sum of absolute values of the other entries in its row.

Since \(K\) has rank \(a\), its independent principal block gives
\(K=K_{:,J}K_{JJ}^{-1}K_{J,:}=Z^{\mathsf T}Z\). Each column of \(Z\)
has \(a\) odd entries and squared norm \(K_{jj}=a\), so each entry is
a sign. Adjoining \(Z\) to \(Y\) gives column Gram \(nI\). Moreover
\(U=(U_{:,J}B^{-1})Z\) since both sides lie in the row space of \(K\)
and agree on \(J\). Diagonal dominance gives \(\operatorname{sign}U=Z\).
Under the promised error bound the certificate always applies. Indeed
\(U=(I+D_R H_R^{\mathsf T}/n)H_R\) with \(D_R=X_R-H_R\); the
correction has absolute row sums at most \(2as/n<1\), giving dominance
and \(\operatorname{rank} U=a\). These tests involve no unknown signs.

## A switch on 24 entries

Take a prime power \(q\equiv1\pmod4\), put \(r=(q+1)/2\), and use
Turyn's Williamson matrix \(H\) of order \(n=4r\). Its four coefficient
matrices are \((S,S,R+I,R-I)\), with \(R,S\) symmetric, zero diagonal
in \(R\), and sign entries off the diagonal. Write each quaternion
block as a right multiplication matrix in the basis \(1,i,j,k\).
[Spence, p. 254](https://doi.org/10.1017/S1446788700020255)

Select three distinct quaternion groups. In each, let \(P_i\) denote
its first pair of rows and \(Q_i\) its last pair of columns. Flip
the six off-diagonal two-by-two rectangles \(P_i\times Q_j\),
\(i\ne j\), among these groups. This changes exactly 24 entries.
To see that the result belongs to the source after dephasing, observe
that the product of the first two rows in any off-diagonal block is
\((1,-1,-1,1)\), while on the diagonal it is \((1,-1,1,-1)\).
Thus the source isometry \(g\) maps the indicator of \(P_i\) to the
same common stripe plus the indicator of \(Q_i\), as classes of even
binary words modulo the constants. With indicators added modulo two,
set \(u=P_1+P_2\) and \(v=P_2+P_3\). Both are singular for the
quadratic form, and their polar pairing is zero. Direct expansion of
the quadratic form gives the isometry
\[
                   Tx=x+B(x,u)v+B(x,v)u .
\]
It is its own inverse. Passing from \(g\) to \(gT\) toggles the two
rectangles \(u\times gv\) and \(v\times gu\) modulo two, up to the
row and column signs used to dephase. Their symmetric difference is
exactly the six rectangles above. [Binary isometry source](normalized_theta_kernels.md#the-binary-orthogonal-group)

For the determinant, the original six-by-six corner is
\(B_0\otimes J+I_3\otimes L\), where \(B_0\) is the symmetric
signed adjacency matrix of a triangle and
\[
 J=\begin{pmatrix}-1&-1\\1&-1\end{pmatrix},\qquad
 L=\begin{pmatrix}-1&1\\-1&-1\end{pmatrix}.
\]
The change in this corner is \(-2B_0\otimes J\). In the determinant
ratio \(\det X/\det H=\det(I+H^{\mathsf T}(X-H)/n)\) only the six
affected columns matter. Here \(J^{\mathsf T}J=2I\), \(L^{\mathsf T}J\)
is twice a skew signed permutation, and the squared eigenvalues of
\(B_0\) are \(4,1,1\). Taking the three two-dimensional determinants gives
\[
 W(X)=\left[(1-32/n+320/n^2)(1-8/n+32/n^2)^2\right]^2.
\]
This lies strictly between zero and one for \(n\ge12\). At order twelve
the switch takes the absolute determinant from 2,985,984 to 512,000.
Tensoring with an order-two Hadamard preserves both Gram congruences
and squares \(W\). Thus at the orders \(N=2n\) divisible by eight one
also has failures with \(1-W=384/N+O(N^{-2})\).
[Exact controls](../tests/test_parseval_sign_repair.py)

## Local sharpness and disjoint switches

Suppose two distinct aligned source arrays at \(n\equiv4\bmod8\)
differ only on \(a\) rows and \(b\) columns, with both \(a,b<n/2\),
and one of them is an ordinary \(H\). Choose a common untouched base
row and column for dephasing. This preserves the binary difference
mask. If the source isometries are \(g\) and \(gT\), the column and row
spans of the mask represent \(U=\operatorname{im}(I-T^*)\) and
\(g\operatorname{im}(I-T)=gU\), respectively. Indeed \(T^*=T^{-1}\)
and \(I-T^{-1}=-T^{-1}(I-T)\) has the same image as \(I-T\).
The fixed base gives unique representative words in each span. Neither
span contains a word of weight two: \(g\) and \(g^{-1}\) both send
every two-coordinate difference to a word of weight \(n/2\) by
Hadamard orthogonality, whereas the opposite span is supported on
fewer coordinates. Each nonzero word in either span therefore has
weight at least four.

At binary rank at least two, two distinct nonzero words and their sum
each have weight at least four. Their combined support has size at
least six, since each position of the union contributes two to the
sum of the three weights. Hence at least six nonzero rows each contain
four or more changes. At rank one, preservation of the polar form
forces \(Tx=x+B(x,u)u\): in a rank-one perturbation \(f(x)u\) the
linear form \(f\) must be proportional to \(B(x,u)\). Preservation of
the quadratic form gives \(Q(u)=1\). The weights of \(u,gu\) are
both two modulo four and at least six, so the rectangle has at least
36 positions. The 24 changes above attain the local minimum when
\(n>12\).

More generally, with \(e\) changes supported in an \(a\)-by-\(b\)
rectangle and \(ab=o(n)\), the correction in the reduced determinant
has trace \(-2e/n\) and squared Frobenius norm at most \(4eab/n^2\).
This follows from \(\|H_{R,C}\|_{\rm op}\le\sqrt{ab}\). Expanding
the log determinant gives \(-\log W=(4e/n)(1+O(ab/n))\). The term
beyond the trace is bounded by a constant times the squared Frobenius
norm once the operator norm is below one half. Thus the leading loss
\(96/n\) is sharp among these local perturbations.

Using \(k\) disjoint triples of groups changes \(e=24k\) entries,
with four changes in each touched row and column. Their isometries
commute and fix the other triples' indicator vectors, since all
pairings between different triples are zero. For \(k=o(n)\),
the whole change matrix has operator norm at most eight by its row
and column sums of absolute values. The reduced determinant correction
has operator norm at most \(8/\sqrt n\) and squared Frobenius norm
at most \(64(6k)^2/n^2\), giving
\(W=1-96k/n+O(k^2/n^2)\). Whenever \(48k<n\), the closest ordinary
matrix is the initial \(H\) and its distance is exactly \(24k\).
Indeed two distinct Hadamard matrices differing in \(a\) rows have
at least \(n/a\) changes per touched row by the same Parseval argument,
as every term at an untouched row vanishes. Their distance is at
least \(n\). The repair theorem recovers \(H\) throughout this range.
Taking \(k\to\infty\) shows that convergence of \(W\) to one can coexist
with an unbounded distance to the nearest ordinary matrix.
