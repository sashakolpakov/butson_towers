# When can a crop of a weighing matrix be filled with signs?

Let \(W\) be a weighing matrix of order \(R=n+d\) and weight \(n\), with
\(0<d<n\). Every row and column has exactly \(d\) zeros. Delete \(d\)
rows and \(d\) columns, retain every existing sign, and put a sign in
each remaining zero. The question is whether the resulting square can
be Hadamard. The deleted rows and columns may differ, and each hole
may receive its own sign.

The deleted rows must capture almost the entire operator norm of \(W\)
on the zero positions of most individual rows. This gives two bounds.
For any fixed \(\varepsilon>0\), completion is impossible for all large
\(n\) if \(d\le(1-\varepsilon)\sqrt n\). At \(d=\sqrt n\) we give an
infinite family with a symmetric completion. If \(d\le n^{1-\varepsilon}\)
and the deleted row set is chosen uniformly, the probability that
*any* choice of deleted columns and *any* filling work is at most
\[
  \exp\!\left[-(1-o(1))\frac nd\log\frac nd\right].
\]
The bound is uniform in the weighing matrix. It applies to the
[symmetric](low_rank_gram_completion.md) and
[ordinary](paley_gram_defect.md) constructions. It leaves open the choice
of specially arranged deletions for those matrices.

## A necessary condition on the deleted rows

For original row \(i\) let \(S_i\) be its set of zero columns. Given
the deleted row set \(T\), define
\[
  \lambda_i(T)=\frac1n\|W_{T,S_i}\|_{\rm op}^2,\qquad
  0\le\lambda_i(T)\le1.
\]
This uses the original \(d\) columns in \(S_i\) and is independent of
the eventual column deletions. If the crop has a completion, then
\[
  \sum_{i=1}^{R}(1-\lambda_i(T))\le 3d+2\sqrt{nd}.                 \tag{1}
\]
The same bound holds for the columns of \(W\) and the deleted column set.

To prove (1), order the deleted coordinates last on both axes and write
\[
  W=\begin{pmatrix}A&B\\ C&D\end{pmatrix},\qquad H=A+F .
\]
Here \(A,H\) have side \(n\) and \(D\) has side \(d\). The correction
\(F\) is zero on every sign of \(A\) and has a sign at every zero.
Use the Frobenius inner product. Then \(\langle A,F\rangle=0\).
If \(h_i=\|F_{i,:}\|^2\) for each retained row and \(h=\sum h_i\),
the squared norms of the corresponding rows of \(B\) are also \(h_i\).
The last \(d\) columns of \(W\) have total squared norm \(nd\), so
\[
   h=nd-\|D\|_F^2,\qquad d(n-d)\le h\le nd.                       \tag{2}
\]

Assume \(H^{\mathsf T}H=nI\). Comparing with
\(A^{\mathsf T}A+C^{\mathsf T}C=nI\) gives
\[
   F^{\mathsf T}F=C^{\mathsf T}C-A^{\mathsf T}F-F^{\mathsf T}A .
\]
Taking its Frobenius inner product with \(A^{\mathsf T}A\), and using
\(AC^{\mathsf T}=-BD^{\mathsf T}\) and
\(B^{\mathsf T}A=-D^{\mathsf T}C\), yields
\[
 \begin{split}
   \|FA^{\mathsf T}\|_F^2
     &=\|AC^{\mathsf T}\|_F^2-2\langle AA^{\mathsf T}A,F\rangle\\
     &=\|BD^{\mathsf T}\|_F^2-2\langle BD^{\mathsf T}C,F\rangle\\
     &\le n\bigl(\|D\|_F^2+2\|D\|_F\sqrt h\bigr).
 \end{split}
\]
Indeed \(AA^{\mathsf T}A=nA+BD^{\mathsf T}C\), and both \(B\) and
\(C\) have operator norm at most \(\sqrt n\). Also
\(\|FA^{\mathsf T}\|_F^2+\|FC^{\mathsf T}\|_F^2=nh\). The support of
each row of \(F\) lies in \(S_i\). Extending that row by zero on the
deleted columns therefore gives
\[
  h-\|D\|_F^2-2\|D\|_F\sqrt h
      \le \frac1n\|FC^{\mathsf T}\|_F^2
      \le \sum_{i\notin T} h_i\lambda_i(T).                         \tag{3}
\]
To remove the unknown \(h_i\), observe that
\(\sum_{i\notin T}(d-h_i)=nd-h=\|D\|_F^2\) and
\(\|D\|_F\le d\). The \(d\) omitted rows contribute at most \(d\)
to the sum in (1). Applying (3) on the other rows gives
\[
  \sum_{i=1}^R(1-\lambda_i(T))
     \le d+\frac{2\|D\|_F^2+2\|D\|_F\sqrt h}{d}
     \le 3d+2\sqrt{nd}.
\]
Transposing the matrices proves the column assertion.

## The smallest possible deletion scale

Each \(W_{T,S_i}\) has at most \(d^2\) entries of magnitude one, so
\(\lambda_i(T)\le d^2/n\). If \(d\le(1-\varepsilon)\sqrt n\), the
left side of (1) is at least \(R[1-(1-\varepsilon)^2]\) while its
right side is \(o(n)\). This proves the exclusion.

For sharpness let \(s\) be any Hadamard order, \(n=s^2\), and
\(d=s\). Use \(s+1\) blocks of \(s\) coordinates. At each block \(i\)
assign the \(s\) rows of a Hadamard matrix of order \(s\), viewed as
column vectors \(u_{ij}\), bijectively to the other blocks \(j\).
Put
\[
     W_{ii}=0,\qquad W_{ij}=u_{ij}u_{ji}^{\mathsf T}\quad(i\ne j).
\]
The matrix is symmetric. For \(i\ne j\) every product through an
intermediate block \(k\ne i,j\) vanishes since
\(u_{ki}^{\mathsf T}u_{kj}=0\). The diagonal block of \(W^2\) is
\(s\sum_{k\ne i}u_{ik}u_{ik}^{\mathsf T}=s^2 I_s\).
Delete one whole block \(\ell\) on both axes and fill each remaining
diagonal block \(i\) with \(u_{i\ell}u_{i\ell}^{\mathsf T}\). Its
square supplies the term lost in diagonal block \(i\) of the Gram.
Its cross products with all other blocks vanish by the same local
orthogonality. The result is a symmetric Hadamard matrix of order
\(s^2\). For a retained row, \(S_i\) is its whole original block and
\(W_{T,S_i}\) is a rank-one sign square of side \(s\), hence has squared
operator norm \(n\). Powers of two give unbounded \(s\).
[Exact block crops and a nonzero deleted-corner check](../tests/test_weighing_crop_completion.py)

## A random deletion misses the required strips

For a fixed row \(i\), write \(w_k\) for original row \(k\) restricted
to \(S_i\), as a column vector. Then
\[
   \sum_{k=1}^{R}w_kw_k^{\mathsf T}=nI_d,\qquad \|w_k\|^2\le d .
\]
Choose \(T\) uniformly among the \(d\)-subsets of rows. The largest
eigenvalue of \(\sum_{k\in T}w_kw_k^{\mathsf T}\) is \(n\lambda_i(T)\);
its mean matrix is \(\mu I_d\) with \(\mu=dn/R\). The matrix Chernoff
bound for sampling without replacement gives, for \(x>\mu\),
\[
 \Pr(n\lambda_i(T)\ge x)
       \le d\exp\!\left[-\frac{x}{d}\log\frac{x}{\mu}
                         +\frac{x-\mu}{d}\right].
\]
[Tropp, *Improved analysis of the subsampled randomized Hadamard
transform*, Theorem 2.2](https://www.tropp.caltech.edu/papers/Tro11-Improved-Analysis-preprint.pdf#page=4)

Put \(\rho=d/n\), \(x=n(1-\rho^{1/4})\), and assume
\(d\le n^{1-\varepsilon}\). By (1), whenever completion is possible,
the fraction of rows with \(n\lambda_i(T)<x\) is at most
\((3d+2\sqrt{nd})/(R\rho^{1/4})=O(\rho^{1/4})\). Thus at least
half the rows reach \(x\) for all sufficiently large \(n\). Markov's
inequality bounds the probability of this event by twice the mean
fraction reaching \(x\). Insert the fixed-row bound above.
Here \(x/d=(1-o(1))n/d\), \(\log(x/\mu)=(1+o(1))\log(n/d)\), and
\(\log(2d)=o((n/d)\log(n/d))\), uniformly in the stated range.
This gives the probability bound in the introduction. The event already
allows the deleted columns and every individual filling sign to be chosen
after \(T\) has been seen.

The coefficient of the leading exponent is attained at the square-root
scale. In the block construction at \(n=s^2,d=s\), any of the \(s+1\)
whole blocks is a successful deleted row set. The probability is thus
at least
\[
   \frac{s+1}{\binom{s(s+1)}s}
        \ge (s+1)[e(s+1)]^{-s}
        =\exp[-(1+o(1))s\log s].
\]
Since \(s=n/d\), the upper and lower bounds have the same logarithmic
asymptotic along this family.
