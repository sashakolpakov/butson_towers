# What a further rectangle can change

Consider the [prepared mod-8 matrix](modular_transversal.md) after its
first transversal. Write \(Y\) for that endpoint, \(n=8L+4\), and
\(F(Z)=\|ZZ^T-nI\|_F^2\). Use the deterministic principal crop with
source gap \(g=L^{o(1)}\) and the regular choice of the symmetric
\(L\)-by-\(L\) sign matrix \(B\) in the skew type blocks. Two restrictions
on a repair hold as \(L\) grows.

1. Every single rectangle flip gives \(F\ge c n^2\) for an absolute
   \(c>0\), even with unrestricted row and column masks.
2. Any matrix \(Z=Y+E\) with \(F(Z)=o(n^2)\) must satisfy
   \(\operatorname{rank}_{\mathbb R}E\ge (1/4-o(1))n\).

The first assertion restricts the shape of a sign change and the second
its additive rank. Multiple unrestricted rectangles can change different
sets of inner products.

## The nonzero column correlations

Put \(b=3\), and use the cyclic order \(0,5,6\) on the three types other
than \(b\). Write \(a_i=c_i\cdot b\) modulo two, \(t_i=1\) on type
zero and \(t_i=-1\) otherwise. Call columns of bits zero and one at
label \(i\) respectively \(U_i,V_i\). The ordinary rows \(P_j,Q_j\)
are the selected and unselected partners of label \(j\) in the
[first flip](modular_pair_walk.md#flipping-one-entry-of-every-ordinary-two-by-two-block).
For all \(i,j\),
\[
 U_i^T V_j
 =4[c_j=c_i+b]+2(t_i C_{ij}-t_j C_{ji}),
\]
where type addition is bitwise exclusive-or and \(C\) is the four-type
sign matrix of the construction. In the four special rows the two
column patterns are \(u_{c_i+b},u_{c_j}\) from its order-four border.
On ordinary row pairs the uncorrected column patterns are
\(-C_{ji}(1,1)\) for \(U_i\) and \(-C_{ji}(1,-1)\) for \(V_i\).
The correction in \(U_i\) is in row \(P_i\) with coefficient
\(-2t_i\) when \(a_i=0\), and in row \(Q_i\) with coefficient
\(2t_i\) when \(a_i=1\). In either case its dot with the uncorrected
\(V_j\) is \(2t_i C_{ij}\). The \(V_j\) correction has coefficient
\(2t_j\), giving \(-2t_j C_{ji}\) against the uncorrected \(U_i\).
The two corrections have disjoint coordinates even when \(i=j\).

The table gives the full \(L\)-by-\(L\) blocks of nonzero correlations.
Here \(J\) is the all-one matrix. For comparison the last column uses
the established row formula
\(P_i\cdot Q_j=4[c_j=c_i+b]+2(t_i C_{ji}-t_j C_{ij})\).

| Type of \(i\) | Type of \(j\) | \(U_i^TV_j\) block | \(P_i\cdot Q_j\) block |
|---:|---:|:---:|:---:|
| 3 | 0 | \(4(J-B)\) | \(4(J-B)\) |
| 0 | 3 | \(4(J+B)\) | \(4(J+B)\) |
| 5 | 6 | \(4(J-B)\) | \(4(J+B)\) |
| 6 | 5 | \(4(J+B)\) | \(4(J-B)\) |

Every other type block is zero. In particular the column correlations
of eight form four disjoint bipartite graphs, partitioning all eight
ordinary column classes. In each of these graphs the adjacency matrix
is \(A=(J\pm B)/2\). Each degree is \(L/2+O(1)\), because \(B\) is
symmetric with constant row sum \(-t\), \(|t|\le1\).
Also \(\|B\|_{\rm op}\le (1+o(1))\sqrt L\): the source is a principal
crop of a Hadamard matrix of order \(L+o(L)\), so its norm is at most
the square root of that order. The diagonal and regularization edits
have \(o(\sqrt L)\) maximum absolute line sum on both axes.

## An arbitrary single rectangle

Flip a set of rows against a set of columns. Column dot products are
unchanged when both columns have the same selection status. In one
of the four graphs, approximate the column mask by a choice that
selects one entire class and none of its mate. Choose the better of
the two choices, with \(e=u+v\le L\) exceptions, \(u\) on the left
and \(v\) on the right. An edge has equal actual statuses at its
endpoints exactly when just one endpoint is exceptional.

The number of edges between the two exceptional sets is at most
\((uv+\|B\|_{\rm op}\sqrt{uv})/2\), by the indicator-vector bound
on their \(B\) submatrix sum. The sum of degrees of the exceptions,
less twice that internal count, bounds the number of surviving
eight-correlations from below by
\[
 \bigl(L/2-O(1)\bigr)e-uv-\|B\|_{\rm op}\sqrt{uv}
       \ \ge\ \bigl(L/4-O(\sqrt L)\bigr)e ,
\]
using \(uv\le e^2/4\le Le/4\). Sum the four values of \(e\) to obtain
\(e_C\), the number of ordinary columns where the true mask differs
from the resulting whole-class mask. Each surviving edge contributes
\(2\cdot8^2\) to the column Gram energy, equal to the row Gram
energy of a square sign matrix. Thus \(F\ge c_1 L e_C\).

If \(e_C\) is small, use the nearby whole-class column mask \(V_0\),
keeping exactly the chosen special columns and the *actual*, arbitrary
row mask \(R\). Denote coordinate projections by \(D_R,D_V\). On the
eight-dimensional space of unit vectors \(x\) constant on ordinary
classes and zero on the specials, the ordinary portion of each of
\(Yx,YD_{V_0}x\) has norm at most 26. Indeed each ordinary type-block
sum has magnitude at most three, giving norm at most \(8\cdot3\)
on class constants, and the diagonal corrections have norm at most
two. The same bound applies to inputs of norm at most one. Choose
such a unit \(x\) to kill the four special coordinates of
\((Y-2D_RYD_{V_0})x\); these impose at most four homogeneous equations.
The remaining ordinary part has norm at most \(26+2\cdot26=78\).
Since \(\|x\|_\infty\le L^{-1/2}\) and the first output has
\(\|Y\|_{\rm op}=O(\sqrt n)\), the change back to the actual columns
adds at most \(2\|Y\|_{\rm op}\sqrt{e_C/L}=O(\sqrt{e_C})\).
Hence the true output has smallest singular value at most
\(78+O(\sqrt{e_C})\). For \(e_C\le\varepsilon n\) with a sufficiently
small constant \(\varepsilon\), this gives \(F\ge n^2/4\) for large
\(n\). For larger \(e_C\), the surviving edges give \(F\ge c n^2\).

## A rank requirement for more general edits

Restrict the Gram of \(Y\) to the cross block between the \(4L\)
\(P\)-rows and \(4L\) \(Q\)-rows. Project off constants within
each of the four type classes on both sides. Up to a block permutation,
the resulting operator consists of four diagonal blocks
\(\pm4\Pi B\Pi\), where \(\Pi=I-J/L\). Its squared Frobenius norm
is \(64(L^2-t^2)\), because \(B\) has Frobenius norm \(L\) and its
constant-space eigenvalue is \(-t\). Its operator norm is at most
\(4(1+o(1))\sqrt L\).

The Gram edit \(ZZ^T-YY^T=EY^T+ZE^T\) has rank at most \(2r\), where
\(r=\operatorname{rank}E\). Restriction and projection do not
increase that rank. By the best rank-approximation inequality the
remaining squared Frobenius norm of the projected cross block is at
least its initial mass less \(2r\) times its initial squared operator
norm. The transpose cross block contributes equally to the full
Gram energy. Consequently
\[
 F(Z)\ \ge\ 2\{64(L^2-t^2)-32r(L+o(L))\}.
\]
The claimed rank bound follows. In particular a small-rank correction
to deficient singular directions alone cannot remove the correlations
distributed across these blocks.

## Exact check of the mixed blocks

Run the following from the repository root. It checks all sixteen
ordered type blocks on both axes against the packed endpoint entries
at eight lengths, with two crops for each length. It tests all four
residues of \(L\) modulo four, including the diagonal labels. The
57,600 comparisons use integer Hamming distances.

```python
from random import Random
from theory.code.modular_transversal import (
    TYPES, regularize_symmetric, run_transversal, symmetric_crop,
)
from theory.code.signed_gram_threshold import transpose

for L in (2, 3, 4, 5, 13, 14, 15, 16):
    t = 0 if L % 2 == 0 else (1 if L % 4 == 3 else -1)
    for seed in (3, 11):
        endpoint = run_transversal(L, seed=seed)
        n = endpoint["real_order"]
        core = [int(x, 16) for x in endpoint["final_core_rows_hex"]]
        rows = [(1 << n)-1] + [1 | (x << 1) for x in core]
        cols = transpose(rows)
        source = [int(x, 16) for x in endpoint["source_certificate"]["rows_hex"]]
        crop, _, _ = symmetric_crop(source, L, Random(seed))
        B, _ = regularize_symmetric(crop, -t)
        for i, ci in enumerate(TYPES * L):
            for j, cj in enumerate(TYPES * L):
                entry = 2 * ((B[i//4] >> (j//4)) & 1) - 1
                matched = int(cj == (ci ^ 3))
                U, V = cols[4+2*i], cols[5+2*j]
                P = rows[4+2*i+(ci & 3).bit_count()%2]
                Q = rows[5+2*j-(cj & 3).bit_count()%2]
                col_sign = (-1, 1, -1, 1)[i%4]
                row_sign = (-1, 1, 1, -1)[i%4]
                assert n-2*(U^V).bit_count() == 4*matched*(1+col_sign*entry)
                assert n-2*(P^Q).bit_count() == 4*matched*(1+row_sign*entry)
```
