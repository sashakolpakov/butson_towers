# Symmetric Hadamard orders from Golay pairs

Suppose $q>1$ is odd and $(q-1)/2$ is a sum of $s$ lengths of
binary Golay pairs. There is a real symmetric Hadamard matrix of order
$2^tq$ for every $t\ge\min(16s+1,8s+9)$. The two tensor-word
constructions are given in the short-interval paper. The first one
is replayed below. The second uses an odd cover of two disjoint
complete graphs. To replay it at $q=47$, including all cyclic
Gram identities, run this command from the repository root.
[Short-interval paper, symmetric matrices](../../release/hexagon_short_intervals_20261204/manuscript.pdf)

```sh
env PYTHONPATH=src:. .venv/bin/python -m theory.code.symmetric_hadamard_orders --q 47 --compact --verify
```

For each odd $q>1$ we can take $s=O(\log q/\log\log q)$. Thus for every sufficiently
large $L$ there is a symmetric Hadamard order $h$ satisfying
```math
 L\lt h\le L+\exp\!\bigl(O(\log L/\log\log L)\bigr).
```
After normalization, delete $h-L$ common row and column indices,
including the border. The resulting symmetric sign matrix of order $L$
has all row sums and distinct row inner products bounded in absolute
value by $h-L=L^{o(1)}$. Exact existence at every sufficiently large
multiple of four remains open.

## Three explicit coefficients

Index three sign matrices $E,F,G$ by $x,y\in\mathbb F_2^4$. For
each use the entry $(-1)^{Q(x)+x^T M y+Q(y)}$, with $x=(a,b,c,d)^T$.
The four bit strings in a row of the table are the rows of $M$.

| Matrix | Rows of $M$ | $Q(x)$ |
| --- | --- | --- |
| $E$ | 1000, 0100, 0010, 0001 | $0$ |
| $F$ | 0011, 0111, 1100, 1101 | $b+ab+bd+cd$ |
| $G$ | 1011, 0111, 1110, 1101 | $ab+ac+bd+cd$ |

Each $M$ is symmetric and invertible over $\mathbb F_2$, so each
sign matrix is symmetric with square $16I$. The additional identities
are $EF=FE,\ EG=GE,\ FG=-GF$. They can be verified from the table
by ordinary integer multiplication of the three order-16 matrices.
The [replay](../code/symmetric_hadamard_orders.py) checks these equalities
before using them.

For a family of $p\ge1$ anticommuting matrices
take words of length $p-1$, interpreting juxtaposition as tensor
product. For $i=0,\ldots,p-2$ take
$G^i F E^{p-2-i}$, and for the last word take $G^{p-1}$.
Two distinct words have exactly one slot where $F$ meets $G$.
At every other slot their letters commute. Thus the tensor matrices
anticommute. For $p=1$ the single word is empty and represents $(1)$.

For two families of sizes $p,b\ge1$ use separate groups of $p-1$
and $b-1$ slots. Fill the unused slots in each word with $E$.
Write $P_i$ for the first family and $Q_j$ for the second.
Every word is a symmetric sign matrix of order $d=16^{p+b-2}$ with
square $dI$. Distinct words in the same family anticommute, and
every $P_i$ commutes with every $Q_j$.

## The cyclic construction

Work over $\mathbb R[z]/(z^{2q}-1)$, with $`z^*=z^{-1}`$.
A cyclic sequence stands for its circulant matrix, and the involution
is matrix transposition. Partition $1,\ldots,(q-1)/2$ into consecutive
intervals of the given Golay lengths. For a binary Golay pair of length
$\ell$ put its first sequence $U$ on its interval and its second
sequence $V$ in the corresponding reflected positions. Fill other
entries with zeros. Aperiodic complementarity, translation and reflection
give $`UU^*+VV^*=2\ell`$.

Use the two channels $C=U+V$ and $D=z^q(U-V)$. Their supports are
invariant under reflection, and
```math
 CC^*+DD^*=2(UU^*+VV^*)=4\ell .
```
The intervals, their reflections, and their translates by $q$ partition
the cyclic indices except $0,q$. Add singleton channels $1,z^q$.
The resulting $2s+2$ channels have disjoint supports covering every
cyclic position, with $`\sum C_iC_i^*=2q`$. Craigen uses supplementary
circulants with reflection-invariant supports to construct ordinary
Hadamard matrices. The support and correlation calculations above supply
the inputs explicitly. [Livinskyi, Chapter 3, especially Theorem 3.10](https://mspace.lib.umanitoba.ca/server/api/core/bitstreams/46d98169-d70f-4d13-b3c7-a657d0ce68e2/content)

Split each channel into $`A=(C+C^*)/2`$ and $`B=(C-C^*)/2`$.
At each occupied position exactly one part is $+1$ or $-1$.
All the nonempty parts still partition the cyclic indices.
Write $p,b$ for the numbers of nonempty even and odd parts. The two
singletons are even, so $p\le2s+2$ and $b\le2s$.
Both are positive, since each pair assigns opposite relative signs in
its two channels. The circulant algebra is commutative, so
```math
 \sum_i A_i^2-\sum_j B_j^2=2qI.
```
Form
```math
 T=\sum_i A_i\otimes P_i+\sum_j B_j\otimes Q_j.
```
Every entry is a sign. In $TT^T$, two even terms give a multiple
of $P_iP_j+P_jP_i$, and two odd terms give a multiple of
$-Q_iQ_j-Q_jQ_i$. Both vanish for distinct indices. An even term
and an odd term give $A_i B_j\otimes(-P_iQ_j+Q_jP_i)=0$.
The squares therefore give $TT^T=2qdI$.
Let $R$ be the permutation $u\mapsto-u$ on the cyclic indices.
Each circulant times $R$ is symmetric, and all the coefficient
matrices are symmetric. Hence $T(R\otimes I)$ is symmetric and
Hadamard.

The constructed order is $2q16^{p+b-2}$, with $p+b-2\le4s$.
Tensoring with the symmetric order-two Walsh matrix supplies every
higher dyadic exponent and proves the assertion $t\ge16s+1$.

There is a reason the same coefficient rule does not give order $4q$
just by optimizing the order-16 seeds. At least one even part comes
from each Golay pair, in addition to the two even singletons. Thus
$p\ge3$ when $q>1$. Order $4q$ would leave room for coefficients of
order two. Pairwise anticommuting invertible symmetric matrices in such
a family would all be traceless, by conjugating each with another family
member. They would also be pairwise orthogonal in the trace inner
product. The traceless symmetric two-by-two matrices have dimension
two. Reaching the fixed dyadic exponent two would require different
cancellations among the cyclic channels.

## Gaps and a principal submatrix at any large order

Binary Golay pairs exist at lengths $2^a10^b$ by the length-two and
length-ten pairs and Turyn's product. The bases 2 and 10 are
multiplicatively independent. With digits 0 and 1 all nonnegative integers
are representable because powers of two are included. The upper bound
in Theorem 1 of Krenn, Suppakitpaisarn and Wagner now writes
$(q-1)/2$ as a sum of $O(\log q/\log\log q)$ such lengths.
[Golay's sequences](https://doi.org/10.1109/TIT.1961.1057620) ·
[Turyn's product](https://doi.org/10.1016/0097-3165(74)90056-9) ·
[Krenn, Suppakitpaisarn and Wagner, Theorem 1](https://arxiv.org/pdf/1808.06330)

Choose a single integer $t=O(\log L/\log\log L)$ large enough for all
odd $q\le2L$, increasing the constant to handle the finitely many small
cases. The symmetric order at odd part one follows from Walsh matrices.
The least number $h=2^tq>L$ with $q$ odd satisfies
$h-L\le2^{t+1}$, and its odd part is at most $2L$. This proves the
gap bound.

In fact one power of two works throughout each fixed-ratio interval.
Fix $c>1$ and choose $t$ for every odd part through $\lceil cL\rceil$.
Every multiple of $2^t$ in $[L,cL]$ has sufficient dyadic exponent,
so this progression alone supplies at least
$(c-1)L/2^t-1=L^{1-o(1)}$ distinct symmetric orders. The same
progression argument gives the short-gap estimate without averaging
over the target integer. It supplies no density-one conclusion.

For the final assertion, normalize the symmetric matrix by simultaneous
row and column signs and, when needed, an overall sign, so that its first
row and column are all ones. Every other full row has sum zero.
Delete $h-L$ common row and column indices, including the first.
Any retained row sum is minus the sum on the deleted coordinates.
The same holds for the inner product of two distinct retained rows.
Each has absolute value at most $h-L$.

## Replay and scope

The [tests](../tests/test_symmetric_hadamard_orders.py) check every row
pair of a literal symmetric matrix of order 1,536 from a length-one pair.
With a length-two pair, both parity parts occur in each nonsingleton
channel. The verifier checks all cyclic Gram blocks of the resulting
order-655,360 matrix symbolically, reducing tensor products only by the
integer seed identities. Both orders are known Hadamard orders.
The nearby-order argument for ordinary matrices uses the same sparse
Golay lengths. The additional property proved here is symmetry.
This note makes no priority claim. [Ordinary nearby-order construction](cropped_core.md)


To construct the matrix for a particular odd part, run from the repository root.

```sh
python -m theory.code.symmetric_hadamard_orders --q 47 --exponent 42 \
  --entry 0 0 --entry 1234 98765 --verify
```

The program greedily subtracts the largest available length $2^a10^b$
from $(q-1)/2$. For $q=47$ it uses lengths $20,2,1$, constructing the
length-20 pair by Turyn multiplication. The unpadded exponent is 41.
At exponent 42 the program returns entries of an order-206,708,186,021,888
matrix with one Walsh doubling. Omitting the exponent selects the
unpadded construction. Row and column indices start at zero.

The optional verifier sums each Gram block directly from the signed tensor
words and checks the cancellations with integer arithmetic. It uses the
order-16 factors individually and never expands the full matrix. The CLI
accepts odd parts through 511 and exponents through 4,096. The library
entry point `construct(q, exponent).entry(i, j)` exposes the same recipe.
Greedy subtraction has the required asymptotic length bound by
[Krenn, Suppakitpaisarn and Wagner, §1.6 and Corollary 2](https://arxiv.org/pdf/1808.06330).
