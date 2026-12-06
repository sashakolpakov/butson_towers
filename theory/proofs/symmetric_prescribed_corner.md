# Prescribing a principal corner in a symmetric Hadamard matrix

Fix \(0<c<1/8\). At every sufficiently large multiple of four \(n\),
there are symmetric Hadamard matrices of orders \(d\) and \(N=n+d\),
both of trace zero, with \(d=(c+o(1))\log_2 n\). The smaller matrix
occurs as a principal submatrix of the larger one. We can alternatively
choose \(d\to\infty\) with \(d=(\log n)^{o(1)}\). Write
\[
          H=\begin{pmatrix}A&B\\ B^{\mathsf T}&D\end{pmatrix},
          \qquad D^2=dI_d.
\]
For each \(\sigma\in\{1,-1\}^d\) and each diagonal sign \(a\), the
number of indices \(i\) with \(B_{i,:}=\sigma\) and \(A_{ii}=a\) is
\((1+O(N^{-1/8}))n/2^{d+1}\), uniformly in \(\sigma,a\).
After simultaneously switching retained rows and columns to make the
first column of \(B\) positive, each of the \(2^{d-1}\) oriented
patterns contains \((1+O(N^{-1/8}))n/2^d\) indices of each diagonal
sign. The [two-sided corner construction](prescribed_hadamard_corner.md)
chooses rows and columns independently. Here one set of indices
controls both axes and the diagonal.

## Choosing the two orders

The symmetric corollary of the [short-interval manuscript](../../manuscripts/hadamard_orders_in_short_intervals.tex)
supplies an order \(2^e q\) for each odd \(q\le2n\), with
\(e\le 2^{C3^{\log^*(2n)}}\) for an absolute \(C\), enlarged for
bounded \(q\). Any greater exponent works by symmetric Walsh doubling.
Set \(E=1+\lceil 2^{C3^{\log^*(2n)}}\rceil\), \(M=2^E\). Every
multiple of \(M\) in \([n,2n]\) has a symmetric Hadamard matrix with
at least one Walsh factor of order two. This factor has trace zero.
Here \(M\to\infty\) and \(M=(\log^{(r)} n)^{o(1)}\) for every fixed
iterate \(r\). Indeed \(3^{\log^* n}=o(\log^{(r+3)}n)\), by removing
\(r+3\) levels in \(\log^* n\) and using \(3^{\log^* y}=o(y)\).
Exponentiating twice gives the claim.

Take \(x=c\log_2 n\) and \(y=x/\log\log x\). The residue \(-n-1\)
is coprime to \(M\), and \(M\le\log x\) eventually. Siegel–Walfisz
therefore supplies a prime \(p\equiv-n-1\bmod M\) in \((x,x+y]\).
Indeed the difference of the prime-counting main terms is
asymptotic to \(y/(\varphi(M)\log x)\), whereas the two errors are
\(O(x\exp(-c_0\sqrt{\log x}))\) for an absolute \(c_0>0\) in this
modulus range. Their ratio to the main term tends to zero uniformly.
Set \(d=p+1\). Then \(p\equiv3\bmod4\), \(N=n+d\) is a multiple of
\(M\) in the required interval, and \(d=(c+o(1))\log_2 n\).
[Walfisz, *Zur additiven Zahlentheorie II*](https://doi.org/10.1007/BF01218882)

For the smaller choice of \(d\), take the representative \(b\in[M,2M)\)
of \(-n-1\bmod M\). Linnik's theorem gives a prime \(p\equiv b\bmod 2M\)
with \(M\le p\ll M^L\) for an absolute \(L\). The same choice \(d=p+1\)
gives \(d\to\infty\), \(d=(\log n)^{o(1)}\). In both constructions
\(d\equiv-n\bmod 8\) for large \(n\).
[Xylouris on Linnik's theorem](https://arxiv.org/abs/0906.2749)

Use Paley's type-I matrix at \(p\). Its normalized border entries are
all positive, and its finite core at \(u,v\) has entry \(\chi(v-u)\)
for \(v\ne u\) and \(-1\) for \(v=u\), where \(\chi\) is the
quadratic character. Permute the finite columns by \(v\mapsto-v\).
The new core depends only on \(-u-v\), so \(D\) is symmetric and
still Hadamard. Its diagonal at infinity and zero is \(+1,-1\).
The remaining entries sum to \(\sum_{u\ne0}\chi(-2u)=0\).
[Paley's construction](https://doi.org/10.1002/sapm1933121311)

## Embedding the smaller matrix

In any trace-zero symmetric Hadamard matrix of order \(N\), the same
argument embeds an arbitrary symmetric sign array of order
\(d\le(\log_2 N)/8\) as a principal submatrix with the stated pattern
counts. Start with the two diagonal-sign classes, each of size
\(N/2\). After choosing distinct indices \(i_1,\ldots,i_j\), subdivide
these classes by the signs on columns \(i_1,\ldots,i_j\). For now the
counts include the chosen labels.

Set \(\eta=N^{-1/6}\). For each present cell \(C\), orthogonality gives
\[
                 \sum_x\left|\sum_{y\in C}H_{xy}\right|^2=N|C|.
\]
At most \(N/(\eta^2|C|)\) labels split \(C\) with either part
outside the interval \([(1-\eta)|C|/2,(1+\eta)|C|/2]\).
Suppose all splits through stage \(j\) have met these bounds.
Each cell has size between \((1-\eta)^j N/2^{j+1}\) and
\((1+\eta)^j N/2^{j+1}\). Over the \(2^{j+1}\) cells, the union of
the failing labels has size \(O(4^j/\eta^2)=O(N^{7/12})\). Choose the
next label in the cell with the desired first \(j\) signs and the
desired diagonal sign. This cell has size \(\gg N^{7/8}\), so we may
avoid all failing and previously chosen labels. Symmetry gives the
newly prescribed entries in both triangles.

After \(d\) steps the cell sizes have relative error \(O(d\eta)\).
Removing the \(d\) chosen labels costs at most \(d\) per cell.
Relative to \(n/2^{d+1}\), the resulting error is
\(O(d\eta+d2^d/N)=O(N^{-1/8})\). Switching a retained index on both
axes negates its panel signature and preserves its diagonal.
Each oriented class combines two raw signatures.

Since \(H^2=NI\) and \(D^2=dI\), block multiplication gives
\[
 B^{\mathsf T}B=nI_d,\qquad AB=-BD,\qquad A^2=NI_n-BB^{\mathsf T}.
\]
The crop has squared eigenvalues \(d\) on the \(d\)-dimensional image
of \(B\) and \(N\) on its orthogonal complement. It has trace zero.
On the image of \(B\) it acts as a copy of \(-D\), also of trace
zero. Thus its positive and negative eigenvalues have equal
multiplicity on each of these spaces separately.

## An integral symmetric action on the missing directions

Write \(n=4m\). At the same \(d\) there is a symmetric even integral
matrix \(W\) of order \(d\) such that
\[
  W^2=nI_d,\qquad \operatorname{tr}W=0,\qquad
  (Wv)_j\equiv 2m\pmod4\quad
          (v\in\{1,-1\}^d,\ 1\le j\le d).
\]
The last condition supplies the parity needed for weighted sign sums.
For any symmetric matrix \(X\), the target \(XB=BW\) then gives
\(X^2B=nB\) on the entire deficient subspace.

If \(m\) is odd, \(d\equiv4\bmod8\). The three-square theorem
gives \(2m=A_1^2+A_2^2+(2b)^2\) with \(A_1,A_2\) odd, since \(2m\)
is two or six modulo eight. The quaternion \(x=(a,b,b,s)\), with
\(a=(A_1+A_2)/2\) and \(s=(A_1-A_2)/2\), has norm \(m\).
Let \(L(x)\) denote left multiplication, and let \(Q\) be conjugation
by \(i-j\), a signed permutation taking \((i,j,k)\) to \((-j,-i,-k)\).
Thus \(Qx=\bar x\), and \(L(x)Q\) is symmetric, squares to \(mI_4\),
and has diagonal \((a,s,-s,-a)\). Take \(d/4\) copies of \(2L(x)Q\)
on the diagonal of \(W\). Each row of \(L(x)Q\) is a signed
permutation of the coefficients of \(x\), whose sum modulo two is
the norm \(m\) modulo two.
[Three-square theorem](https://isa-afp.org/entries/Three_Squares.html) ·
[Symmetric quaternion blocks](symmetric_ternary_frames.md#four-dimensional-symmetric-blocks)

If \(m\) is even, \(8\mid d\). Take an integral quaternion \(x\) of norm
\(m\) by the four-square theorem. Use \(d/8\) copies of
\[
                2\begin{pmatrix}0&L(x)\\L(x)^{\mathsf T}&0\end{pmatrix}.
\]
Again each row before doubling contains a signed permutation of the four
coefficients, now with four additional zeros. This proves the congruence,
symmetry, trace and square identities. In both cases \(W\) prescribes
equal multiplicities of \(+\sqrt n\) and \(-\sqrt n\).

The [finite checks](../tests/test_symmetric_prescribed_corner.py) cover
the Paley diagonal, prescribed principal corners, pattern counts before
and after switching, crop identities and both parity cases for \(W\).
