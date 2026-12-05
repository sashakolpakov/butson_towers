# Integer matrices of exact squared norm with almost all entries equal to signs

For every sufficiently large multiple \(n\) of four there is an integer
square \(Y\) of order \(n\) with
\[
 YY^{\mathsf T}=Y^{\mathsf T}Y=nI_n,\qquad
 \#\{(i,j): |Y_{ij}|\ne1\}\le n\,2^{C3^{\log^* n}}
\]
for an absolute constant \(C\). Here \(\log^* n\) counts the base-two
logarithms needed to reach two. The exceptional count is
\(o(n(\log^{(j)}n)^\epsilon)\) for every fixed \(j\ge1\) and
\(\epsilon>0\). We take a Hadamard matrix at a smaller order and use
four squares to make up the difference in squared norm.

## Starting from an arbitrary Hadamard matrix

Let \(H\) be a real Hadamard matrix of order \(b\), and put \(N=8b\).
For any multiples of four \(N\le d\le n\) we will build an integer
\(d\)-by-\(d\) matrix with both Grams \(nI_d\). Put \(r=d-N\). In
the leading square of side \(N\) at most eight entries in each row and
each column differ from signs.

Let \(F\) be the Walsh matrix of order eight, with rows and columns
indexed by three-bit strings and \(F_{uv}=(-1)^{u\cdot v}\). Set
\[
 D=\operatorname{diag}(H,H,H,H,H^{\mathsf T},H^{\mathsf T},
                      H^{\mathsf T},H^{\mathsf T}),\qquad
 A=(F\otimes I_b)D .
\]
The blocks of \(A\) are signed copies of \(H\) or its transpose.
Since \(DD^{\mathsf T}=bI_N\), we have \(AA^{\mathsf T}=NI_N\).
To raise the squared norm to \(n\), we change only the diagonals of
the \(b\)-by-\(b\) blocks.

For quaternion coordinates \(z=(s,t,u,v)\) let
\[
 L(z)=\begin{pmatrix}
 s&-t&-u&-v\\ t&s&-v&u\\ u&v&s&-t\\ v&-u&t&s
 \end{pmatrix}.
\]
Both Gram products of \(L(z)\) equal \(\|z\|^2I_4\). For the four
coordinate units \(e_j\), indexed from zero, take
\[
 J_j=\begin{pmatrix}0&L(e_j)\\-L(e_j)^{\mathsf T}&0\end{pmatrix}.
\]
These are skew signed permutation matrices. The two Gram products
of \(\sum y_jJ_j\) equal \(\|y\|^2I_8\) by the quaternion identity.

Choose integers \(x_1,\ldots,x_4\) with \(\sum x_i^2=(n-N)/4\) by
Lagrange's four-square theorem, allowing four zeros. Put
\[
 S=x_1(J_0+J_1)+x_2(J_0-J_1)+x_3(J_2+J_3)+x_4(J_2-J_3),
 \qquad K=FS/2.
\]
The squared length of the coefficient vector of the four \(J_j\) in
\(S\) is \(2\sum x_i^2\). Since \(FF^{\mathsf T}=8I_8\), this gives
\(KK^{\mathsf T}=(n-N)I_8\). Every \(FJ_j\) is a sign matrix,
so each \(F(J_i\pm J_j)/2\) has entries in \(\{0,\pm1\}\).

Set \(M=A+K\otimes I_b\). Its cross terms vanish. Indeed \(S\)
is skew and interchanges the four \(H\) blocks with the four
\(H^{\mathsf T}\) blocks. Consequently
\[
 D(S\otimes I_b)=(S\otimes I_b)D^{\mathsf T}.
\]
Multiplying \(D(S^{\mathsf T}\otimes I_b)+(S\otimes I_b)D^{\mathsf T}=0\)
on the left by \(F\otimes I_b\) and on the right by its transpose,
and dividing by two, gives the cross-term identity. We obtain
\(MM^{\mathsf T}=nI_N\) and hence \(M^{\mathsf T}M=nI_N\).
An entry can change only where the two inner indices agree. Its new
magnitude is at most \(1+\sum_i|x_i|\le1+\sqrt{n-N}\).

Take \(z\in\mathbb Z^4\) with \(\|z\|^2=n/4\). Complete \(M\) by
the block diagonal sum with \(r/4\) copies of \(2L(z)\). Both full
Gram products are \(nI_d\). Counting the off-diagonal rectangles and
the last square gives at most \(8N+2Nr+r^2\le (8+2r)d\) exceptions.
When \(d=n=N\), there are none.

## Choosing the smaller order

The odd-part theorem in [Hadamard orders in short intervals](../../manuscripts/hadamard_orders_in_short_intervals.tex)
gives a constant \(C_0\) such that \(2^e q\) is a Hadamard order for
each odd \(q\ge1\) and each integer \(e\ge C_0 3^{\log^*q}\).
Put \(Q=2^{\lceil C_0 3^{\log^* d}\rceil}\). Every positive multiple
of \(Q\) through \(d\) is therefore a Hadamard order. Take
\[
             b=Q\left\lfloor\frac d{8Q}\right\rfloor .
\]
For sufficiently large \(d\) we have \(b>0\) and \(0\le r<8Q\).
At \(d=n\) the preceding count proves the theorem. At any prescribed
squared norm \(n\ge d\), it gives \(O(dQ)\) exceptions with the same
choice of \(b\). The comparison with iterated logarithms follows from
the proof of the gap corollary in the linked manuscript.

When \(d=n\), every row has squared length \(n\). If \(Z_i\) counts
its zeros, then
\[
                 Z_i=\sum_{j:\,|Y_{ij}|\ge2}(Y_{ij}^2-1).
\]
Thus removing every zero while preserving integrality and the Gram
identities would finish the Hadamard construction. The present count
permits zeros at each order with \(r>0\). A further orthogonal change
can give each row and each column at least \(n/2-O(r+1)\) signs while
retaining \(O(n(r+1))\) exceptions in total.
[Two-sided changes and sign counts](redistributing_integral_exceptions.md)

The many sign entries also force a change of large rank from any
all-even integer matrix \(V\) of the same order and Gram.
If \(s\) entries of \(Y\) are signs, then \(\|Y-V\|_F^2\ge s\)
by parity. Since \(\|Y-V\|_{\mathrm{op}}\le2\sqrt n\), we obtain
\(\operatorname{rank}(Y-V)\ge s/(4n)\). For the constructed \(Y\)
this is at least \(n/4-O(r+1)\). Such an even starting matrix exists
at every admissible order, by taking \(n/4\) copies of \(2L(z)\).

## How much of the initial sign square must change?

Suppose a Hadamard matrix at \(n=N+r\) exists and \(0<r\le N\).
If \(X\) is its leading square of side \(N\), then any Hadamard matrix
\(A\) of order \(N\) differs from \(X\) in at least
\[
                         \frac r4(\sqrt N-\sqrt r)^2
\]
positions. Write the last \(r\) rows of the full matrix as \([U\ V]\),
with \(V\) square of side \(r\). Then
\(X^{\mathsf T}X=nI_N-U^{\mathsf T}U\) and
\(VV^{\mathsf T}=nI_r-UU^{\mathsf T}\).
The eigenvalues of \(X^{\mathsf T}X\) consist of \(N-r\) copies of
\(n\) and the \(r\) eigenvalues of \(VV^{\mathsf T}\), with multiplicities.
Let \(P\) have as columns the corresponding \(r\) orthonormal right
singular vectors. Then \(\|XP\|_F=\|V\|_F=r\), while
\(\|AP\|_F=\sqrt{Nr}\). The triangle inequality gives
\(\|X-A\|_F\ge\|(X-A)P\|_F\ge\sqrt{Nr}-r\).
Each changed sign contributes four to the squared norm. A border
with \(r=o(N)\) therefore
requires changes to at least \((1-o(1))Nr/4\) entries of the initial
square.

The [construction](../code/integral_near_sign_frames.py) and
[tests](../tests/test_integral_near_sign_frames.py) check individual
matrices in integer arithmetic. From the repository root run

~~~sh
./scripts/run_tests.sh theory/tests/test_integral_near_sign_frames.py theory/tests/test_redistributing_integral_exceptions.py
~~~
