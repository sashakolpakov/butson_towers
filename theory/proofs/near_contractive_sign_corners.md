# Finite-field rank tests for sign corners with spectral error

Let \(4\mid n\) and let \(A\) be a sign matrix with \(h=n-r\) rows and
\(n-7\) columns. The seven missing columns would have to factor
\[
                    K=nI_h-AA^{\mathsf T}.
\]
The two rank tests below are \(\operatorname{rank}_{\mathbb F_p}K\le7\)
for both \(p=19\) and \(p=23\). The first result uses principal blocks
of at most nine rows. The second allows a spectral error growing with
\(n\) and quantifies how many rows can be retained exactly.
[Sign factorization and the completion of remaining rows](six_column_sign_factor.md)

## A local spectral test

**Theorem.** Suppose the two rank tests hold and every principal block
of \(K\) on at most nine rows has least eigenvalue at least \(-3\).
Then \(\operatorname{rank}_{\mathbb R}K\le7\). If \(n>76r\), seven
sign columns can be adjoined to \(A\) to give \(h\) orthogonal rows
of length \(n\). For \(r\le7\) these rows extend to a Hadamard matrix.

Multiply each row of \(A\) by its original row sign product. Since
\(n-7\) is odd, every switched row has sign product one and the Hamming
distance between any two switched rows is even. Thus every switched
Gram deficit entry, including the diagonal seven, is \(-1\bmod4\).
The switch conjugates \(K\) by a sign diagonal and preserves all the
hypotheses. We work with this switched \(K\).

Put \(P=19\cdot23\). A principal minor of size eight is divisible by
\(2\cdot4^7P\). The factor \(P\) comes from the rank tests. For the
power of two, take a principal block \(M\) and pivot on \(M_{11}=7\).
On indices \(i,j>1\) the integer matrix
\[
                   T_{ij}=(7M_{ij}-M_{i1}M_{1j})/4
\]
is symmetric with even diagonal, since odd squares are one modulo
eight. Its reduction modulo two is alternating of odd size seven,
so its determinant is even. The Schur determinant identity gives
\(7^6\det M=4^7\det T\), proving the claim.

A principal minor of size nine is divisible by \(4^8P^2\).
Subtracting its first row from the other eight gives the power of four.
At each test prime the block has rank at most seven, so at least two
Smith invariant factors are divisible by that prime whenever the
minor is nonzero.

For \(k=8,9\) a principal \(k\)-block has trace \(7k\). If it has
\(j\) negative eigenvalues, each of magnitude at most three, the
arithmetic-geometric mean inequality on the other \(k-j\) eigenvalues
gives
\[
       |\det M|\le 3^j\left(\frac{7k+3j}{k-j}\right)^{k-j}.
\]
A zero eigenvalue already makes the determinant zero. Maximizing this
bound over \(0\le j<k\) gives less than \(10{,}956{,}836\) for \(k=8\)
and less than \(81{,}376{,}661\) for \(k=9\). The corresponding
divisors are \(14{,}319{,}616\) and \(12{,}515{,}344{,}384\).
Thus all principal minors of orders eight and nine vanish. The
following integer check replays the two strict inequalities directly.

~~~python
P = 19 * 23
for k, divisor in [(8, 2 * 4**7 * P), (9, 4**8 * P**2)]:
    for j in range(k):
        assert 3**j * (7*k + 3*j)**(k-j) < divisor * (k-j)**(k-j)
~~~

A real symmetric rank-\(s\) matrix has a nonsingular principal block
of order \(s\). Indeed the coefficient of degree \(h-s\) in its
characteristic polynomial is, up to sign, both the product of all its
nonzero eigenvalues and the sum of its principal minors of order \(s\).
Any nonsingular symmetric block of order \(k\ge2\) has a nonsingular
principal subblock of order \(k-1\) or \(k-2\). If the inverse has a
nonzero diagonal entry, delete the corresponding index. Otherwise the
inverse has a nonzero off-diagonal entry and the principal minor on its
two indices is nonzero. Jacobi's complementary minor identity gives
the assertion in each case. Starting at \(s\ge8\) would therefore give
a nonsingular principal block of order eight or nine, a contradiction.

Finally \(K\preceq nI\) and \(\operatorname{tr}K=7(n-r)\). If
\(n>7r\), this trace exceeds \(6n\), so a rank-at-most-seven deficit
must have seven positive eigenvalues. For \(n>76r\) the seven-column
factorization theorem now supplies actual signs. Undo the original
row switches on the enlarged matrix. [Seven-column theorem](six_column_sign_factor.md)

## From a global error bound to exact rows

Use the same row switching and suppose that the entries of the switched
\(K\) lie in one interval of length strictly less than \(76\). For
example, \(|K_{ij}|\le37\) suffices, and this last hypothesis can be
checked before switching. Suppose the two rank tests hold and
\[
                  K\succeq-dI,\qquad d\ge0 .
\]
Group the rows of the switched \(K\) according to their actual
integer row vectors. Write \(q\) for the number of distinct types
and \(f_a\) for their multiplicities. Then \(q\le 19^7\).

To see this, reducing modulo 19 gives at most \(19^7\) row vectors
in the row space. Two entries in the common interval that agree
modulo 19 agree modulo 76, because both are \(-1\bmod4\). The
interval has length less than 76, so these two integers are equal.
Equality of reduced rows therefore implies equality of actual rows.

Discard every type with \(f_a<d/3\), and let \(b\) be the number of
discarded rows. In particular \(b=0\) if every type occurs at least
\(d/3\) times. In general
\[
              b\le q\max(0,\lceil d/3\rceil-1)
               \le 19^7d/3 .
\tag{1}
\]
Symmetry makes \(K\) constant on each type rectangle. With \(C\) the
matrix on representatives (one per type) and \(F=\operatorname{diag}
(f_a)\), the compression to the normalized class indicators is
\(F^{1/2} C F^{1/2}\). The orthogonal complement consists of vectors
summing to zero within each class and is killed by \(K\). Consequently
\(C\succeq-dF^{-1}\). Its principal submatrix \(C_0\) on the retained
types satisfies \(C_0\succeq-3I\). When \(d=0\), the same conclusion
follows directly with every type retained.

Both finite-field ranks pass to \(C_0\) by taking principal submatrices.
It also has diagonal seven and all entries \(-1\bmod4\). The local
determinant argument applies to \(C_0\) itself: it used only these
facts and the local lower spectral bound to deduce rank at most seven.
Repeating its rows and columns according to the retained multiplicities
does not increase the rank. Hence the actual principal deficit on the
remaining \(n-r-b\) rows has real rank at most seven.

**Consequence.** When \(n>76(r+b)\), these \(n-r-b\) rows of the
original \(A\) extend by seven sign columns to mutually orthogonal rows
of length \(n\). They extend to a Hadamard matrix if \(r+b\le7\).
In particular \(r=o(n)\), \(d=o(n)\) give \(n-r-O(d)\) exact rows
for every input meeting the entry and finite-field hypotheses.
If \(b=0\), the original rows are all preserved. For example, when
a group of simultaneous permutations of the row and column indices
of the switched \(K\) preserves \(K\) and acts transitively on those
indices, its types have equal size \(h/q\). Then \(d=o(n)\) and
\(r=o(n)\) retain every row for all sufficiently large orders.

This transfers approximate spectral control to exact sign columns on
a single corner satisfying both rank tests. A construction producing
such corners uniformly in \(n\) is still needed.
