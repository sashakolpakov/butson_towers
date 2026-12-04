# Rounding a real orthogonal completion to signs

Let \(4\mid n\), \(n\ge64\), and let \(Y Y^{\mathsf T}=nI\). Suppose \(n-h\) rows of \(Y\) are prescribed sign rows, and write \(B\) for the other \(h\) rows. Let \(R\) be any entrywise nearest-sign rounding of \(Y\), with either sign allowed at zero. Its squared rounding distance is
\[
 D=\|Y-R\|_F^2=2\left(nh-\sum_{ij}|B_{ij}|\right).
\]
This follows from the squared norm \(n\) of each row. Define
\[
 a_n=\frac{4}{1+\sqrt{1-1/n}},\qquad
 b_n=\bigl(\sqrt{n+4\sqrt{n-2}}-\sqrt n\bigr)^2 .
\]

- If \(D<a_n\), then \(R\) is Hadamard. At every order admitting a Hadamard matrix, equality can give an incorrect rounding at a single zero entry.
- If \(D<b_n\), one can complete the prescribed rows by testing \(R\) and a single-entry repair. If \(h\le n/16\), \(R\) itself is Hadamard throughout this larger range.

Both statements allow every choice of the prescribed rows, including an empty prefix. The two distance bounds tend to \(2\) and \(4\), respectively.

## The one-entry repair and the distance to its sign matrix

Writing \(R=Y+E\) and using \(\|Y\|_{\rm op}=\sqrt n\) gives
\[
 \|R^{\mathsf T}R-nI\|_F\le 2\sqrt{nD}+D.
\]
Thus the Gram energy \(F=\|R^{\mathsf T}R-nI\|_F^2\) is less than \(16(n-2)\) when \(D<b_n\). In this range a sign matrix is either Hadamard or has a unique single-entry repair. The exceptional row of a one-entry error has inner product \(\pm2\) with every other row, so it lies outside a prescribed orthogonal set of at least two sign rows. With just one prescribed row, if the correction affects that row, reversing the corrected column in the resulting Hadamard matrix restores the row. The separate Gram bound \(F<16n\) allows two changes. We use \(F<16(n-2)\) here to retain the one-entry conclusion. [Sign Gram energy and both repair bounds](signed_gram_threshold.md#the-gap-above-a-one-entry-error)

For \(D\le a_n\) the same one-entry theorem applies, since \(a_n<9/4\) and \(3\sqrt n+9/4<4\sqrt{n-2}\) for \(n\ge64\). Suppose \(R\) is a one-entry change from a Hadamard matrix \(H\). Its row Gram differs from \(nI\) only on one row and the corresponding column, where its \(n-1\) off-diagonal entries have magnitude two. Thus \(R\) has \(n-2\) singular values \(\sqrt n\) and two more equal to \(\sqrt{n-1}\pm1\). For any sign matrix \(R\), an orthogonal singular value decomposition gives
\[
 \min_{U\in O(n)}\|\sqrt n\,U-R\|_F^2
 =2n^2-2\sqrt n\sum_i\sigma_i(R).
\]
Indeed the trace pairing with \(U\) is at most the sum of the singular values, with equality by matching the two singular bases. For our one-entry change the minimum equals \(4n-4\sqrt{n(n-1)}=a_n\). This proves the strict rounding claim.

For the assertion at high rank, suppose \(R\) needs the single-entry repair to \(H\), and write \(P\) for the \(n-h\) prescribed rows. We may assume \(h>0\). At the changed cell the corresponding rows of \(Y\) and \(H\) differ by at least one, including in a tie. Their difference lies in \(\ker P\). The orthogonal projector \(I-P^{\mathsf T}P/n\) has diagonal \(h/n\), so every \(v\in\ker P\) satisfies \(\|v\|_\infty\le\sqrt{h/n}\,\|v\|_2\). Hence \(\|Y-H\|_F\ge\sqrt{n/h}\ge4\). But \(b_n<4\), and the triangle inequality gives \(\|Y-H\|_F\le\sqrt D+2<4\).

## Sharpness and ties

Take a Hadamard matrix with positive first row and column, and write \(K\) for its core of side \(n-1\). Set
\[
 Y=\begin{pmatrix}
     0 & t\mathbf1^{\mathsf T}\\
     t\mathbf1 & K+J/(n-1)
    \end{pmatrix},\qquad t=\sqrt{n/(n-1)} .
\]
The rows and columns of \(K\) sum to \(-1\), and \(KK^{\mathsf T}=nI-J\). These identities give \(YY^{\mathsf T}=nI\). All its nonzero entries have the signs of the original matrix. Either choice at the zero gives
\[
 D=1+2(n-1)(t-1)^2+1=a_n .
\]
Choosing the negative sign gives a one-entry error. Rotating the first two rows by an arbitrarily small angle toward a negative first entry preserves every other sign and gives a strict, incorrect rounding with distance tending to \(a_n\). This proves sharpness for unrestricted real orthogonal matrices.

For a random real completion of a given prefix, the probability that rounding and the repair recover a Hadamard completion is at least \(1-\mathbb E[D]/b_n\), by Markov's inequality. The estimate also holds for a real completion observed at a stopping time. An all-order existence argument would still need a process reaching this distance range.
