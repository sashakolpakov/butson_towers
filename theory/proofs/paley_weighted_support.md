# The support of a weighted Paley Gram matrix

Let \(H\) be a type-I Paley Hadamard matrix of order \(d=p+1\), where
\(p\equiv3\pmod4\) is prime. Give its rows arbitrary real weights \(w_r\) and put
\[
 B=H^{\mathsf T}\operatorname{diag}(w)H,\qquad
 s_j=\#\{k\ne j:B_{jk}\ne0\},\qquad S=\sum_j s_j .
\]
Thus \(S\) counts ordered off-diagonal entries. Constant weights give \(S=0\).
For every other choice, \(S=\Omega(d^{3/2})\), uniformly in the weights as
\(p\) grows. If the weights differ from a constant on \(O(\sqrt d)\) rows,
then \(S=\Omega(d^2)\). Both conclusions hold with \(H\) transposed and
include \(p\equiv3\pmod8\). Each unordered pair counts twice in these estimates.

## Four distinct columns

Write \(H_j\) for column \(j\) and use coordinatewise multiplication.
For four distinct column labels,
\[
 \left|\sum_r H_{rj}H_{rk}H_{rl}H_{rm}\right|
 \le K,\qquad K=3\sqrt p+5.                                      \tag{1}
\]
In the usual Paley normalization the finite core has entries
\(\chi(r-j)\) for \(r\ne j\), with sign entries on the diagonal;
the boundary row and column are constant up to their corner.
If \(s\) of the four chosen labels are finite, then \(s=3\) or \(4\).
Away from their \(s\) positions the product in a finite row is a fixed
sign times \(\chi(\prod_{a}(r-a))\), the product running over those finite
labels. The polynomial is squarefree. Its complete quadratic character
sum has absolute value at most \((s-1)\sqrt p\). Each of its \(s\) zeros
is replaced by a sign, and the boundary row adds one sign. This proves
(1). Transposition reverses the finite differences, changing a fixed
sign in the character product. Sign changes and permutations of rows
or columns preserve the absolute value in (1).
[Weil, *On Some Exponential Sums*](https://doi.org/10.1073/pnas.34.5.204)

## Two orthonormal bases

Subtracting the mean of \(w\) changes only the diagonal of \(B\). Denote
the centered vector by \(v\) and suppose \(v\ne0\).
For each anchor \(j\), the \(d-1\) vectors
\[
 u_{jk}=d^{-1/2}H_jH_k,\qquad k\ne j ,
\]
form an orthonormal basis of \(\mathbf1^\perp\). The expansion of \(v\)
in this basis has exactly \(s_j\) nonzero coefficients. Two bases with
anchors \(j,l\) share \(u_{jl}=u_{lj}\). After this vector is removed
from each, they span the same orthogonal complement in \(\mathbf1^\perp\).
Every cross inner product between the two remaining bases is at most
\(\mu=K/d\) in absolute value. Equal non-anchor labels give zero by
column orthogonality, and all the other products have four distinct labels.

If \(v\) is not parallel to \(u_{jl}\), its projection off this common
vector is nonzero. Normalize the projection to unit norm. If its two
expansions have \(a,b\) nonzero coefficients, taking their inner product
and applying Cauchy–Schwarz gives \(1\le\mu\sqrt{ab}\). With
\(e_{jl}=\mathbf1_{\{B_{jl}\ne0\}}\), this yields
\[
                  (s_j-e_{jl})(s_l-e_{jl})\ge\mu^{-2}.           \tag{2}
\]
Consequently, if \(v\) is parallel to no column product, at most one
degree is below \(\mu^{-1}\), and \(S\ge(d-1)/\mu\).

If \(v\) is parallel to \(u_{ab}\), each anchor \(j\notin\{a,b\}\)
gives an expansion of the unit vector \(u_{ab}\) with every coefficient
bounded by \(\mu\). The coefficients at \(a,b\) vanish, and (1) bounds
the rest. Parseval gives \(s_j\ge\mu^{-2}\); the two remaining anchors
each have degree one. Thus \(S\ge 2+(d-2)/\mu^2\). This argument
requires only a choice of one pair \(a,b\). For \(\mu<1\), two
different unordered pairs cannot give parallel products: pairs sharing
a label give orthogonal products and disjoint pairs have inner product
at most \(\mu\). The two estimates prove the stated uniform lower bound.

## Weights concentrated on a few rows

Choose any \(c\in\mathbb R\) for which \(v=w-c\mathbf1\ne0\) and set
\(k=\|v\|_1^2/\|v\|_2^2\). Write \(A=H^{\mathsf T}\operatorname{diag}(v)H\).
It has the same off-diagonal support as \(B\). The diagonal entries of
\(A\) equal \(\sum_r v_r\) and its squared Frobenius norm is \(d^2\|v\|_2^2\).
Therefore
\[
      \sum_{j\ne l}A_{jl}^2\ge d^2\|v\|_2^2(1-k/d).
\]
To estimate the fourth moment, expand the two column sums first:
\[
 \sum_{j,l} A_{jl}^4
   =\sum_{r,s,t,u} v_rv_sv_tv_u
           \left(\sum_j H_{rj}H_{sj}H_{tj}H_{uj}\right)^2 .
\]
The terms with even multiplicities give exactly
\(d^2(\sum_r v_r^4+6\sum_{r<s}v_r^2v_s^2)\le3d^2\|v\|_2^4\).
Multiplicity patterns \(3+1\) and \(2+1+1\) give zero by row
orthogonality. For four distinct rows, (1) for the transpose bounds
the squared sum by \(K^2\). Their total contribution is at most
\(K^2\|v\|_1^4\), also for weights of either sign. Cauchy–Schwarz on
the nonzero off-diagonal entries now gives
\[
                   S\ge\frac{d^2(1-k/d)^2}{3+(K/d)^2k^2}.        \tag{3}
\]
In particular \(k=O(\sqrt d)\) suffices for quadratic support. This
includes any \(O(\sqrt d)\) selected rows with arbitrary nonzero weights
because \(k\le|\operatorname{supp}(v)|\).

## Integer weights

For any sign matrix with integer row weights put \(q=\sum_r w_r\) and
\(\sigma_j=\prod_{r:\, w_r\ \mathrm{odd}}H_{rj}\). Directly reducing the
weighted inner product gives
\[
                 B_{jl}\equiv q-2\mathbf1_{\{\sigma_j\ne\sigma_l\}}
                           \pmod4 .
\]
For odd \(q\) every off-diagonal entry is nonzero. For
\(q\equiv2\pmod4\) all same-sign pairs survive, giving at least
\(d(d-2)/4\) unordered pairs when \(d\) is even. For \(4\mid q\)
all opposite-sign pairs survive. Their number is
\((d^2-(\sum_j\sigma_j)^2)/4\).

In the last case the number of odd weights is even. For a Paley matrix
let \(t\) be the smaller of this number and its complement in \(d\).
The product over all rows is a constant sign across columns since any
two Hadamard columns differ in \(d/2\) positions and \(d/2\) is even.
Hence the smaller set gives the same imbalance in absolute value.
If \(2\le t=o(\sqrt d)\), at least one selected row is finite, and the
squarefree character argument for (1) gives
\(\left|\sum_j\sigma_j\right|\le(t-1)\sqrt p+t+1=o(d)\).
Thus at least \((1/4-o(1))d^2\) unordered pairs survive in this regime.
