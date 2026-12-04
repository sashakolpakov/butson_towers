# Sign squares with polylogarithmically many failed partners on average

For every sufficiently large multiple \(n\) of four there is an ordinary
\(n\times n\) sign matrix for which the row and column failure probabilities
satisfy
\[
 p_r,\ p_c=O\!\left(\frac{(\log n)^{10}}{n(\log\log n)^2}\right).
\]
A failure means that a uniformly sampled pair of distinct labels has
nonzero inner product. In the same square, every individual row and
column has at most \(O((\log n)^{14}/(\log\log n)^2)\) failed partners.
The estimates include orders congruent to four modulo eight.

The construction uses Hadamard matrices on products of odd groups,
each with an additional Klein four-group. Summing over one odd
coordinate recovers the matrix on the smaller product. We use this
identity to compare rows from different types in the final square.
The resulting bound still exceeds the [Hadamard stopping threshold](gram_pair_threshold.md).
There is a [nonsingular choice with an exact pair count](crt_pair_rank.md).
Allowing two omitted coordinates improves the bound to
\((\log n)^{6+o(1)}/n\) on each axis.
[Stronger bound](crt_nested_pair_bound.md)

## Hadamard matrices with compatible coordinate sums

Write \(K=\mathbb F_2^2\) and \(F=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\).
For every odd prime \(\ell\), put \(W=\mathbb F_\ell^4\),
\(p=|W|=\ell^4\), and \(w=\sqrt p\). Muzychuk and Xiang give a
reversible Hadamard difference set in \(K\times W\). Its four slices
have sizes \((p-w)/2\) three times and \((p+w)/2\) once. Label the
larger slice by \((1,1)\). For \(x\in W\) let \(A(x)\) be the two-by-two
table indexed by the two Klein bits, with entry \(-1\) on the
difference set and \(+1\) elsewhere. The group-developed matrix evaluates
this sign function at the difference of its row and column labels.
It is Hadamard. Reversibility makes the sign function even, and the
slice sizes give \(\sum_x A(x)=wF\).
[Muzychuk and Xiang, §3, construction preceding Theorem 3.1](https://arxiv.org/pdf/math/0501026#page=4)

For a character \(\chi\) of \(W\), set
\(\widehat A(\chi)=\sum_x\overline{\chi(x)}A(x)\).
The four entries of \(F\widehat A(\chi)F\) are the Fourier
coefficients after also transforming in \(K\). They are real by
reversibility and equal to \(\pm2w\) by Hadamard orthogonality.
Since \(F^{-1}=F/2\), the inverse Klein transform of these four signs
has either four entries of magnitude \(w\) or just one nonzero entry
of magnitude \(2w\). Indeed, a four-sign vector of even parity is a
signed Klein character, and one of odd parity has all four Walsh
coefficients of magnitude two.

For nontrivial \(\chi\), each entry of \(\widehat A(\chi)\) is twice
a cyclotomic integer, since the constant part of the sign function has
zero transform. The rational integer \(w\) is odd, so \(w/2\) is
not an algebraic integer. The four-entry possibility is excluded.
Thus \(\widehat A(\chi)\) at nontrivial \(\chi\) is a signed matrix
unit times \(2w\).

Take finitely many such factors \(W_i\) in a fixed order. Write
\(p_i=|W_i|\), \(w_i=\sqrt{p_i}\), and \(S_i(x)=A_i(x)F/2\).
Each row of \(S_i(x)\) has exactly one nonzero entry, equal to a sign.
For every subset \(I\) use the inherited order and set
\[
      A_I(x_I)=\left(\prod_{i\in I}S_i(x_i)\right)F .          \tag{1}
\]
The empty product gives \(F\). All entries in (1) are signs. This
is the two-by-two table form of Turyn's composition. The following
Fourier check fixes the normalization on every subset.
[Muzychuk and Xiang, definition of \(\nabla\) and Theorem 3.3](https://arxiv.org/pdf/math/0501026#page=4)

At a trivial factor character, \(\widehat S_i=w_i I_2\). Each
nontrivial factor contributes a signed \(w_i E_{ab}F\), where \(E_{ab}\)
is a matrix unit. Since \(E_{ab}FE_{cd}=F_{bc}E_{ad}\) and \(F^2=2I\),
the transform of (1) over the odd coordinates is either
\((\prod_{i\in I}w_i)F\) at the trivial character or a single signed
matrix unit times \(2\prod_{i\in I}w_i\). Its Klein transform therefore
has constant magnitude \(2\prod_{i\in I}w_i\). Consequently \(A_I\),
read as a scalar sign function on \(K\times\prod_{i\in I}W_i\),
develops to a symmetric Hadamard matrix \(H_I\) of order
\(4\prod_{i\in I}p_i\). Symmetry also follows from \(A_i(-x)=A_i(x)\).

Since \(\sum_{x_j}S_j(x_j)=w_j I_2\), for every \(j\in I\) we have
\[
   \sum_{x_j\in W_j}A_I(x_I)=w_j A_{I\setminus\{j\}}(x_{I\setminus\{j\}}).
   \tag{2}
\]
The remaining factors keep their order. Equation (2) holds after any
coordinate translation. Several consecutive copies of the same prime
factor may be treated as a single group \(W_j\), with order
\(\ell^{4b}\) for \(b\) copies.

## Assembling the square

Choose pairwise coprime fourth powers \(p_1,\ldots,p_k\) from this
family and put \(L=\prod_i p_i,\ N=n/4\). The choice of factors below
gives positive integers \(a_i\) with
\[
                       N=\sum_i a_i L/p_i .                    \tag{3}
\]
There are \(4a_iL/p_i\) row labels of type \(i\) and the same number
of column labels. A label consists of a copy index in
\(\{1,\ldots,a_i\}\), a Klein coordinate, and one coordinate in each
\(W_r\) for \(r\ne i\). Write \(I_{ij}=\{1,\ldots,k\}\setminus\{i,j\}\).
In block \(i,j\), project the two spatial labels onto
\(K\times\prod_{r\in I_{ij}}W_r\) and use the corresponding entry
of \(H_{I_{ij}}\). One may also multiply that entry by any sign
depending only on \(i,j\) and the two copy indices.

Consider the inner product of rows of types \(i,\ell\) across a fixed
column type \(j\) and a fixed column copy. The two row restrictions use
coordinate sets \(I_{ij}\) and \(I_{\ell j}\). If a column coordinate
occurs in exactly one of these sets, sum it out by (2). Coordinates
in neither set contribute their cardinalities. On the remaining
coordinates the sum, up to a scalar, is the inner product of two
rows of the same Hadamard matrix \(H_T\), where
\[
                        T=\{1,\ldots,k\}\setminus\{i,\ell,j\}.
\]
It vanishes unless the two row labels agree on \(K\) and every
coordinate in \(T\). This argument includes repeated type indices.
The same calculation applies on the column axis.

Let \(\pi_i=a_iL/(Np_i)\) be the proportion of labels of type \(i\),
let \(Q=\sum_j p_j\), and write \(\bar p=\sum_i\pi_i p_i\).
For a fixed row of type \(i\) and a uniform independent row of type
\(\ell\), the required agreement has probability
\[
      \frac{1}{4\prod_{r\in T}p_r}\le \frac{p_i p_\ell p_j}{4L}.
\]
Sum over \(j\), average over \(\ell\), and condition on the two labels
being distinct. The chosen row's probability of a failed partner is
at most
\[
          \frac{n}{n-1}\frac{p_i\bar p Q}{4L}.                 \tag{4}
\]
Averaging once more gives \(p_r\le n\bar p^2Q/[4(n-1)L]\), and
the identical estimate holds for \(p_c\).

## Choosing the factors and the multiplicities

Put \(R=(\log N)^5/\log\log N\) and \(T_*=N/R\). Start with
\(p_1=3^4\) and successively include the fourth powers of the primes
from seven onwards while their product with the factors already chosen
stays at most \(T_*\). Let \(L_0\) be the resulting product. If
\(5^4\le T_*/L_0\), add one more factor, the largest power
\(5^{4b}\le T_*/L_0\). Its group is the product of \(b\) copies of
\(\mathbb F_5^4\). Thus \(T_*/5^4<L\le T_*\). The prime number
theorem gives a largest used prime and a next prime of size
\(O(\log N)\), since the sum of log primes up to \(x\) is asymptotic
to \(x\). The tuning factor is smaller than the next unused prime
fourth power. Consequently
\[
 k=O(\log N/\log\log N),\qquad
 p_{\max}=O((\log N)^4),\qquad Q=O(R).
\]

For each \(i\) solve \(a_i(L/p_i)\equiv N\pmod{p_i}\), choosing the
representative \(p_i<a_i\le2p_i\). The moduli are coprime, so
\(N-\sum_i a_iL/p_i\) is divisible by \(L\). It is positive for
large \(N\), because the initial sum is at most \(2kL=o(N)\).
Add the remaining multiple of \(L\) by increasing \(a_1\) in
multiples of \(p_1\). This proves (3), with every \(a_i\ge5\).
Placing the excess at the fixed factor \(p_1\) keeps the weighted
mean bounded. The added type-1 mass contributes at most \(p_1\) and
the initial mass at most \(2LQ/N\), giving
\[
                         \bar p\le p_1+2LQ/N=O(1).
\]
The mean failure probability is therefore \(O(Q/L)=O(R^2/n)\).
For an individual label, (4) gives at most \(O(p_{\max}R^2)\)
failed partners. These are the two claimed bounds.
