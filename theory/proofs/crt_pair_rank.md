# An invertible choice and the pairs that survive

Use the [subproduct construction](crt_pair_probability.md). Write
\(K=C_2^2\), \(L=\prod_i p_i\), and \(w_i=\sqrt{p_i}\).
A row of type \(i\) carries a copy label \(\alpha\le a_i\), a Klein
group label, and one coordinate in each \(W_t\) except \(W_i\).
There are \(N_i=4a_i L/p_i\) such rows and the same number of columns.
Write \(f_S\) for the symmetric Hadamard sign function on
\(K\times\prod_{t\in S}W_t\). Summing out any coordinate \(t\)
gives \(w_t f_{S\setminus\{t\}}\).

Multiply the \((i,j)\) block between copies \(\alpha,\beta\) by
\((C_{ij})_{\alpha\beta}\), where \(C_{ij}\) is any \(a_i\)-by-\(a_j\)
sign matrix. This changes no sign within an individual spatial block
relative to any other sign in that block. In particular it preserves
every cancellation from an orthogonal pair on a shared set of coordinates.
We take
\[
              C_{ij}=J\quad(i\ne j),\qquad C_{ii}=J-2I.          \tag{1}
\]
The arithmetic construction supplies \(a_i\ge5\).

## Exact rank

Use the character basis of \(K\times\prod_i W_i\). A character \(\chi\)
occurs at type \(i\) precisely when it is trivial on \(W_i\).
Write \(F\) for this set of types. In orthonormal character coordinates,
the sign matrix does not mix different characters. For \(i,j\in F\)
its \((i,j)\) block is, up to one common sign, \(2\sqrt L\,C_{ij}\)
when \(i\ne j\), and \(2\sqrt L\,C_{ii}/w_i\) when \(i=j\).
Indeed, off the diagonal, repetition of a kernel on \(4L/(p_i p_j)\)
labels contributes the factor \(\sqrt{p_i p_j}\) to its normalized
matrix element. On the diagonal the kernel already has the full
spatial width \(4L/p_i\). The marginal identity equates the signs
of all these Fourier coefficients to the sign of the parent
coefficient at \(\chi\).

For (1), divide out the common signed \(2\sqrt L\). On the copy
coordinates this leaves \(\mathbf1\mathbf1^T-D\) with \(D\) block
diagonal and
\[
             D_i=(1-1/w_i)J+(2/w_i)I .
\]
Each \(D_i\) is positive definite. For every nonempty \(F\),
\[
 \mathbf1^TD^{-1}\mathbf1
    =\sum_{i\in F}\frac{a_i}{a_i-(a_i-2)/w_i}>1,
\]
since \(a_i>2\) and \(w_i>1\). The rank-one determinant formula gives
an invertible block. Empty sectors have dimension zero. Thus the full
ordinary sign square is nonsingular.

## Exact support and a lower bound independent of the copy signs

For (1), the overlap criterion in the subproduct construction counts
the failed pairs exactly. The copy inner products through any one
column type \(t\) are among \(a_t,a_t-2,a_t-4\), all positive.
Whenever the spatial projections agree, the marginal factors and the
remaining autocorrelation at the origin are positive as well.
Thus no surviving contribution can cancel. Two labels of types \(i,j\)
contribute a nonzero Gram entry precisely when their Klein labels agree
and they differ in at most one coordinate in
\(S_{ij}=\{1,\ldots,k\}\setminus\{i,j\}\).
This includes the diagonal. Consequently the common failure probability
for a uniform pair of distinct rows or columns is exactly
\[
 \frac{1}{n(n-1)}
 \left[
 \sum_{i,j} N_i N_j
       \frac{1+\sum_{t\in S_{ij}}(p_t-1)}
            {4\prod_{t\in S_{ij}}p_t}
 -n\right].
\]
The numerator before subtracting \(n\) counts ordered pairs.

Even if the \(C_{ij}\) are chosen freely, every individual row of type
\(i\) has at least \(\sum_{j\ne i}(p_j-1)\) failed partners. Fix its
copy and Klein labels and change only its \(W_j\) coordinate. The
column block of type \(j\) omits this coordinate entirely. Its
contribution is \(N_j\) because the corresponding two rows agree
entry for entry. All other column types contribute zero by ordinary
Hadamard orthogonality on a space that still contains \(W_j\).
The same proof works for columns. In particular randomizing the
copy signs alone cannot supply the strict mixed-pair estimate.
[Exact pair-count evaluator](../code/crt_pair_probability.py)

## How many entries must change to reach the pair threshold?

Suppose \(X\) differs in at most \(u\) entries from a square \(Z\)
with at most \(r\) distinct rows. Let \(Y\) be another sign square
and \(e_r(Y)\) its number of unordered nonorthogonal row pairs. Then
\[
 d_{\rm Ham}(X,Y)\ \ge\
 \frac{n^2-n\sqrt{r(n+2e_r(Y))}}{2}-u .
 \tag{2}
\]
Partition the row labels into sets \(I_g\) with a common row \(z_g\)
of \(Z\), and write \(S_g=\sum_{i\in I_g}Y_{i,*}\). Expanding the
squared norms and bounding each nonzero inner product by \(n\) gives
\(\sum_g\|S_g\|_2^2\le n(n+2e_r(Y))\). Since \(\|z_g\|_2=\sqrt n\),
Cauchy–Schwarz gives
\(\sum_g\langle z_g,S_g\rangle\le n\sqrt{r(n+2e_r(Y))}\).
The left side is \(n^2-2d_{\rm Ham}(Z,Y)\). The triangle inequality
proves (2). For a random \(Y\), Jensen's inequality gives the same
bound on expected distance with \(\mathbb Ee_r(Y)\) inside the square
root. This holds for every choice of postprocessing.

For the nonsingular square (1), take \(Z\) with all copy signs equal
to \(+1\). Its rows are determined by type and spatial label, giving
\(r\le4L\sum_i1/p_i=O(L)=o(n)\). The distinct prime fourth powers
have bounded reciprocal sum, including the single tuning factor,
and the [choice of parameters](crt_pair_probability.md) gives
\(L=o(n)\). Only the diagonal copy squares change. Their total size is
\[
 u=\sum_i a_i(4L/p_i)^2\le n\max_i(4L/p_i)=o(n^2).
\]
This full-rank square has mixed pair-failure probability
\(O((\log n)^{10}/n)\) at every sufficiently large multiple of four.
Any randomized postprocessing with mixed pair-failure probability
\(O(1/n)\) has \(\mathbb Ee_r(Y)=O(n)\). By (2), its expected number
of changed entries is at least \((1/2-o(1))n^2\). In particular this
applies at the strict target \(p_n<1/(n-1)\). The lower bound concerns
this construction. Other laws with the same pair-count estimate can
have different row geometry.
