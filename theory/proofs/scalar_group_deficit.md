# Lifting orthogonal sign rows from a smaller length

Let \(r(n)\) be the largest number of pairwise orthogonal sign vectors
of length \(n\). For every sufficiently large \(n\) divisible by four
there are integers \(\ell,G,M\), with \(4\mid M\), such that
\[
 n=\ell G+M,\qquad M\asymp n^{63/68},\qquad
 w:=n-\ell M\le n^{63/68+o(1)},\qquad r(n)\ge\ell r(M).
\]
A Hadamard matrix at the smaller order \(M\) therefore gives at
least \(n-w\) orthogonal sign rows of length \(n\). Under the same
hypothesis one can also find a rational square of Gram \(nI_n\) in
which the first \(n-w\) rows and columns are all signs. Choosing
both sets as in this proof prevents an all-sign completion of the
remaining corner. [Obstruction for these prescribed signs](scalar_group_wings.md)

## A sign square with prescribed inner products

Take a dyadic order \(g\), an order \(t\) admitting a symmetric
Hadamard matrix, a prime power \(p\equiv3\pmod4\), and \(h=p+1\).
Write \(\ell=t-1,\ G=gh\). Suppose \(a,b,c\) are
nonnegative integers satisfying \(a+b+c=g\) and \(n=tah+4c\).
A full three-variable orthogonal design of order \(g\) supplies
coefficient matrices \(U,V,W\) of weights \(a,b,c\). Their ternary
supports partition the square. For two distinct coefficients \(A,D\)
the mixed terms \(AD^{\mathsf T}+DA^{\mathsf T}\) vanish, and each
self-product is the weight times the identity. The transposed
identities follow by applying the square-matrix Gram identity to
every real linear combination.
[Seberry Wallis, *On the existence of Hadamard matrices*, PDF p. 3](https://documents.uow.edu.au/~jennie/WEB/WEBSUNDRY/51_On_the_existence_of_Hadamard_matrices.pdf#page=3)

Let \(C\) be the Paley skew conference matrix at order \(h\), with
first row positive off its diagonal and finite block
\(\chi(x-y)\), where \(\chi\) is the quadratic character.
The signed involution \(P\) negates the coordinate at infinity and
permutes finite coordinates by \(x\mapsto-x\). Thus \(PCP=-C\).
Since \(C^{\mathsf T}=-C,\ CC^{\mathsf T}=(h-1)I\), the matrix
\(H=(I+C)P\) is a symmetric sign Hadamard matrix with \(HC=-CH\).
[Paley's construction](https://doi.org/10.1002/sapm1933121311)

Normalize a symmetric Hadamard matrix at order \(t\) by first
making its top-left entry positive and then conjugating by the
diagonal matrix of signs from its first row. Delete the first row
and column to obtain \(S\). Its row and column sums are \(-1\), and
\(S^2=tI-J_\ell\). Use \(G\) groups of \(\ell\) physical coordinates.
The following formula defines a square \(X\) of side \(\ell G\).
\[
 X=U\otimes H\otimes S
   +V\otimes H\otimes J_\ell
   +W\otimes\bigl(I_h\otimes(J_\ell-2I_\ell)+C\otimes J_\ell\bigr).
\]
Each entry is a sign. Inside a \(W\) block the summands occupy the
diagonal and the off-diagonal inner positions respectively.

Both \(X\) and its transpose preserve group constants and their
orthogonal complement. On the latter the symmetric Hadamard core squares to
\(tI\) and \(J_\ell\) vanishes. The two surviving terms give
Gram \((tah+4c)I=nI\), since \(H\) and \(S\) are symmetric and
the \(U,W\) mixed terms cancel.

On normalized group constants the matrix is
\[
 B=-U\otimes H+\ell V\otimes H+W\otimes D,\qquad
 D=(t-3)I+\ell C.
\]
The identities \(HD^{\mathsf T}=DH^{\mathsf T}\) and
\(H^{\mathsf T}D=D^{\mathsf T}H\) follow from \(HC=-CH\).
They make the mixed terms cancel on both axes. Thus
\[
 BB^{\mathsf T}=B^{\mathsf T}B=\lambda I_G,\qquad
 \lambda=ah+b\ell^2h+c\big((t-3)^2+\ell^2(h-1)\big)
        =\ell^2G-(t-2)n.
\]
With \(M=n-\ell G,\ d=G-M\) this says \(\lambda=n-\ell M=M+\ell d\).
The orthogonal projector onto group constants is
\(I_G\otimes J_\ell/\ell\), so in ordinary sign coordinates
\[
           XX^{\mathsf T}=X^{\mathsf T}X
           =nI_{\ell G}-M(I_G\otimes J_\ell).                 \tag{1}
\]

## Parameters for every sufficiently large multiple of four

Take powers of two \(t\asymp n^{5/68}\), \(g\asymp n^{39/68}\).
First fix \(0<\eta<1/68\), put \(K=\lceil n^{29/68+\eta}\rceil\),
and set \(h_*=n/(t(g-K))\asymp n^{24/68}\).
There is an \(h=p+1\le h_*\) of the required type with
\(h_*-h=O_\eta(h_*^{7/12+\eta})\). Indeed, the prime-number
estimate in short intervals in the class \(3\bmod4\) applies just
below \(h_*-1\). Prime powers of exponent at least two contribute
\(O(\sqrt{h_*}\log^2 h_*)\) to the weighted count.
[Graham and Shparlinski, §3, equation (4)](https://arxiv.org/pdf/0709.2704#page=6)

Set \(a=\lfloor n/(th)\rfloor,\ c=(n-tah)/4,\ b=g-a-c\).
The residual \(c\) is integral and \(0\le c<th/4=O(n^{29/68})\).
Writing \(a=g-K+u\) gives
\[
 0\le u\le (g-K)(h_*-h)/h
       =O_\eta(n^{29/68+(24/68)\eta})=o(K).
\]
Hence \(b>0\) eventually. We have \(d=th(K-u)-4c\sim thK\)
and \(G\asymp n^{63/68}\), so \(d=o(G)\), \(M=G-d\sim G\),
and \(4\mid M\). Also \(w=M+\ell d=O(n^{63/68+\eta})\).
Choose \(\eta\) tending to zero in steps. At each step take the
lower threshold for \(n\) large enough for the preceding estimates
and for \(\ell d/M\) to exceed the step number, which is possible
since this ratio is of order \(n^\eta\) for fixed \(\eta\). Thus
\(w\le n^{63/68+o(1)}\) and \(\ell d/M\to\infty\).

## Partial sign frames and simultaneous rational completion

Choose \(k\le r(M)\) group labels and \(k\) orthogonal sign vectors
of length \(M\). Append the corresponding vector to every physical
row in its group. In (1) distinct groups were already orthogonal.
Within a group the missing inner product is \(M\) for every pair,
including the diagonal deficit. This gives \(\ell k\) orthogonal
sign rows of length \(n\). If all original coordinates of these
rows are kept, equality in Cauchy–Schwarz for two tails of length
\(M\) forces identical tails within each group. One orthogonal
sign vector per group is therefore necessary as well.

For the simultaneous statement delete the same \(d\) groups on
each axis, keeping all \(k\) marked groups. The resulting principal
sign square has side \(s=\ell M\). Its two Gram deficits are positive
semidefinite. On the group constants each has rank at most \(M\).
On their orthogonal complement deleting \(d(\ell-1)\) row or column
coordinates from the original scaled orthogonal map gives rank at
most \(d(\ell-1)\). The total rank is at most
\(M+d(\ell-1)=w-d\). Eventually \(d\ge3\), so the rational
factorization and orthogonal reflections in the linked proof give
a rational square of Gram \(nI_n\) with this leading block.
[Rational factorization and reflections](sign_core_orthogonal_completion.md#completing-the-square-over-the-rationals)

For the marked columns prescribe tails consisting of the deleted
rows of \(X\) followed by the length-\(M\) group vectors. Equation
(1) proves equality of the prescribed and existing tail Grams.
A rational orthogonal change in the last \(w\) rows matches them.
The transposed operation in the last \(w\) columns then completes
the marked rows while preserving the marked columns. Unconditionally
one can take \(k\ge M/2-o(M)\) by the partial Hadamard bound.
Thus the same rational square has a principal sign square of side
\(n-w\) and at least \(n/2-o(n)\) entire sign rows and entire sign
columns. If \(H_M\) exists, take \(k=M\). All remaining rational
entries then lie in the last \(w\)-by-\(w\) square.
[Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

The bound on \(r(n)\) concerns one axis. For the mixed-pair
criterion the sampler must produce full sign squares of order \(n\).
With the row and column tails chosen here, keeping both sets of
specified entries precludes filling the remaining square with signs.
[Rank obstruction](scalar_group_wings.md) ·
[Mixed-pair criterion](gram_pair_threshold.md#a-one-pair-target-for-a-distribution-on-full-sign-matrices)
