# A square sign matrix with orthogonal groups at each admissible order

For every sufficiently large multiple of four \(n\) there is a real
\(n\)-by-\(n\) sign matrix with at most \(O(n^{4/3})\) nonorthogonal
unordered pairs of distinct rows. The same bound holds for its columns.
In the same matrix, for each fixed \(\epsilon>0\) and sufficiently
large \(n\), every such inner product has absolute value
\(O_\epsilon(n^{2/3+\epsilon})\). All off-diagonal inner products are
multiples of eight. Dephasing puts the matrix in the
[binary source for odd parameters](normalized_theta_kernels.md) or the
[source for even parameters](theta_even_source.md), according to the order.

## Construction

First let \(n\equiv4\pmod8\). Choose the largest power of two
\(k\le n^{2/3}\). Set \(d=8k+(n\bmod 8k)\) with least nonnegative
remainder and \(s=(n-d)/k\). Thus \(8k\le d<16k\),
\(d\equiv4\pmod8\), and \(s\asymp n^{1/3}\) is a multiple of eight.

Choose a symmetric sign matrix \(A\) of order \(s\) with positive
diagonal and zero row sums. For the pair count alone one can use
\(A=vv^T\) with any balanced sign vector \(v\). Let \(T\) be a skew
Hadamard matrix of order \(k\), so \(T+T^T=2I\) and \(TT^T=kI\).
Starting from \([1]\), one can double its order by using block rows
\([T,T]\) and \([-T^T,T^T]\). Choose \(k\) mutually orthogonal balanced
sign rows of length \(d\) and write them as the rows of \(R\). The
[partial-row construction](partial_row_join.md) supplies these for
large \(d\), since its library has \(d/2-o(d)\) rows before dephasing
one of them to all plus and discarding it.

With \(J\) the all-one square matrix of the indicated order, put
\[
 M=A\otimes T-2I_{sk},\qquad B=\mathbf1_s\otimes R,\qquad
 Z=2I_d-J_d,\qquad X=\begin{pmatrix}M&B\\B^T&Z\end{pmatrix}.
\]
The subtraction in \(M\) flips positive diagonal entries. Both Grams
of \(X\) equal the same block diagonal matrix, with blocks
\[
 (kA^2-4A+4I_s+dJ_s)\otimes I_k,\qquad
 sR^TR+(d-4)J_d+4I_d.                                      \tag{1}
\]
In fact \(MB=M^TB=-2B\) and \(BZ=2B\), so the cross blocks vanish.
Expand \(MM^T=M^TM\) using the skew identity. The two contributions
from the rectangular block are \(BB^T=dJ_s\otimes I_k\) and
\(B^TB=sR^TR\). These give (1). Its diagonal is \(n\). Away from
the diagonal the only terms in the top block that need checking
modulo eight are \(-4A_{ij}+d\), and these vanish for either sign.

Thus the first \(sk\) rows are partitioned into \(k\) groups of size
\(s\), with the final \(d\) rows in one further group. Every row is
orthogonal over the integers to every row outside its group. The
same partition works for the columns. In either Gram the exceptional
pair count is at most
\[
                k\binom{s}{2}+\binom d2=O(n^{4/3}).
\]

The [matching lower bound](sparse_gram_blocks_optimum.md) shows that the exponent is optimal within this construction at orders congruent to four modulo eight.

A [symmetric version](theta_symmetric_sparse_block.md) attains the pair and peak bounds in one symmetric matrix.

## Controlling the size of the individual correlations

The [symmetric crop and degree correction](modular_transversal.md#exact-margins-with-few-symmetric-edits)
with target row sum zero gives an \(A\) as above with
\(\max_{i\ne j}|(A^2)_{ij}|\le s^{o(1)}\). Its target graph degree
is \(s/2-1\), which satisfies the required parity since \(8\mid s\).

For the tail write \(d=a+b\) as the sum of two Hadamard orders
\(a,b\sim d/2\), as in the partial-row construction. Normalize each
matrix to have an all-plus first row. From each independently sample an
ordered list of \(k\) distinct rows other than the first. Concatenate
the two lists side by side after multiplying each selected row of the
second list by its own independent uniform sign. The resulting rows
are balanced and have Gram \(dI_k\). For two columns from one library,
their dot product over the selected rows is a sample without replacement
from a sign population of sum \(-1\), since the first row contributed
one to their full inner product zero. Its mean has absolute value
at most one. For a cross-library pair the random signs give a sum
of \(k\) independent fair signs, conditional on the selected rows.
The sampling and independent-sign bounds, followed by a union bound
over fewer than \(d^2\) pairs, give a choice for which
\[
                   \max_{j\ne l}|(R^TR)_{jl}|
                        \le C\sqrt{k\log d}.
\]
[Hoeffding, §6](https://doi.org/10.1080/01621459.1963.10500830)

By (1) every top correlation has size at most \(k s^{o(1)}+4+d\),
and every bottom correlation at most \(Cs\sqrt{k\log d}+d\).
Both are \(n^{2/3+o(1)}\).

For general \(4\mid n\) write \(n=L n_0\) with \(L\) dyadic and
\(n_0\equiv4\pmod8\). A Sylvester tensor of order \(L\) multiplies
the number of bad pairs by exactly \(L\). Above each old pair only
equal Sylvester indices contribute. This proves the pair bound since
\(L n_0^{4/3}\le n^{4/3}\). For the peak bound, when
\(L\le\exp(C\log n/\log\log n)\) the old peak is multiplied by
\(L=n^{o(1)}\). For larger \(L\), taking \(C\) sufficiently large,
the [symmetric Golay theorem](symmetric_hadamard_orders.md) already
gives an exact Hadamard matrix at \(n\). This also covers bounded
\(n_0\) for all sufficiently large \(n\).

## What a repair must change

At \(n\equiv4\pmod8\), let \(w\) be the indicator vector of the last
\(d\) coordinates. We have \(w^TXw=2d-d^2\). For any actual Hadamard
matrix \(H\) of order \(n\), its operator norm gives
\(|w^THw|\le d\sqrt n\). Changing one sign within the corner changes
this scalar by two. Hence \(H\) must differ from \(X\) on at least
\[
                        d(d-2-\sqrt n)/2
\]
entries of the corner, even if every entry outside it can change freely.
Here \(d\gg\sqrt n\), so the lower bound is asymptotic to half the corner.
The sparse support in (1) permits a direct count of exact orthogonalities.
It leaves open whether the source contains a matrix with all correlations
zero at every sufficiently large order.

The [integer replay](../code/sparse_gram_blocks.py) constructs all the
entries at \(s=k=8,d=20\) and checks both Grams. At order 84 it finds
224 nonorthogonal pairs in the first eight groups and 138 in the last
group on each axis. All remaining pairs are exactly orthogonal.

## Prescribing the pairs in advance

There is also a uniform result when the desired exact orthogonalities are
specified before choosing the source point. For all sufficiently large
multiples of four \(n\), let \(G_r,G_c\) be any two simple graphs on
the row and column labels respectively, each of maximum degree at most
\(\sqrt n/40\). Some square in the binary source has zero real inner
product on every prescribed edge of both graphs simultaneously. The
graphs may contain cycles, be connected, and use every label.

Choose the largest dyadic \(k\le\sqrt n\) in the construction for
\(n\equiv4\pmod8\), keeping the same rules for \(s,d\). The graph of
failed pairs on each axis has maximum degree less than \(16\sqrt n\).
On tensoring up from \(n_0\), each failed-pair graph is a disjoint
union of copies of the one at \(n_0\). The same degree bound holds
for large \(n_0\), and any fixed smaller base from the source gives
bounded degree at sufficiently large \(n\).

Here is the graph packing argument. Given graphs of maximum degrees
\(D,E\) on \(n>2DE+2\) vertices, relabel the second graph to minimize
common edges. If an edge \(ab\) still belongs to both, interchange
the second-graph labels at \(a\) and some \(x\ne a,b\).
A newly common edge incident to \(a\) requires \(x\) to have a
second-graph neighbor in the first-graph neighborhood of \(a\).
This excludes at most \(DE\) choices. Reversing the two graph roles
excludes at most another \(DE\) choices for new common edges at \(x\).
The edge \(ax\) itself is unaffected. An available interchange
removes \(ab\) without creating a common edge, contradicting minimality.
Apply this argument separately to the row and column labelings. A column
permutation preserves the row Gram and a row permutation preserves the
column Gram. Final dephasing preserves every zero. This proves
positivity of the source count for either graph with its specified
companion, even when the two graphs together impose order \(n^{3/2}\)
prescribed equations. Requiring the two complete graphs is the
full existence question.

## Why independent changes within the groups cannot finish the construction

Let \(V\) be the real span of the final \(d\) rows. It has dimension
\(d\) because \(Z=2I-J\) is invertible for \(d>2\). Every vector in
\(V\) repeats its first \(k\) coordinates identically \(s\) times.
If \(t\) mutually orthogonal sign rows belong to \(V\), assemble
them as the rows of \(Y\). A unit vector supported uniformly on the
\(s\) copies of a single coordinate has image of squared norm \(st\)
under \(Y\). Since \(YY^T=nI_t\), it follows that \(t\le n/s\).
At most \(n-d\) orthogonal rows can lie in \(V^\perp\). Hence any
Hadamard basis of \(\mathbb R^n\) contains at least
\(d-\lfloor n/s\rfloor\) rows with nonzero projections on both
spaces. For the original parameters this is at least
\((7/8-o(1))d\). Thus a theta kernel confined to the separate row
spaces has zero full coefficient here, even if it can choose every
sign vector in each space independently.
