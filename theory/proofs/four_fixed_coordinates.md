# Completing a Hadamard matrix with four fixed coordinates

Let \(m>1\) be odd, \(k=2(m-1)\) and \(s=k/4\). Partition the \(k\)
indices into four sets of size \(s\), and let \(P\) be their
\(k\)-by-4 indicator matrix. Suppose that \(B,C\) are \(k\)-by-\(k\)
matrices over \(\{0,1,-1\}\), with exactly one nonzero entry between
\(B_{ij}\) and \(C_{ij}\) at each position. The two row equations
\[
           BB^{\mathsf T}=mI_k,\qquad
           CC^{\mathsf T}=mI_k-2PP^{\mathsf T}                    \tag{1}
\]
suffice to construct a real Hadamard matrix of order \(4m\). The sign
entries in its four bordering rows and columns follow from (1).

## Recovering the four column classes

Put \(Q=C^{\mathsf T}P\). Since \(P^{\mathsf T}P=sI_4\) and
\(m-2s=1\), the second equation of (1) gives
\[
           CQ=P,\qquad Q^{\mathsf T}Q=sI_4,\qquad \|Q\|_F^2=k.
\]
The square matrix \(B\) also has column Gram \(mI_k\), so each column
of \(C\) has exactly \(k-m=m-2\) nonzeros. This number is odd. Each
row of \(Q\) consists of the four group sums in one such column,
and its coordinate sum is therefore odd. Every row has integer
entries and squared norm at least one. The displayed total leaves
exactly one entry equal to \(1\) or \(-1\) in each row of \(Q\), with
all other entries zero. Each column of \(Q\) has \(s\) such entries.

Choose a normalized Hadamard matrix \(H\) of order four. Form \(F\)
by negating its first column and put \(L=HF^{\mathsf T}/2\). The
matrix \(HF^{\mathsf T}\) equals \(4I_4-2J_4\) because the first
column of \(H\) consists of ones. Thus \(L\) is a sign Hadamard
matrix. Define
\[
 T=PH,\qquad S^{\mathsf T}=-QL,\qquad
 Y=\begin{pmatrix}
     F & S & S\\
     T & C+B & C-B\\
     T & C-B & C+B
    \end{pmatrix}.                                             \tag{2}
\]
Both borders consist of signs, as do \(C\pm B\) by complementarity.
We check the Gram in the orthonormal sum and difference coordinates
of the last two blocks. The difference block is \(2B\). The other
block, of order \(4+k\), is
\[
              \begin{pmatrix}F&\sqrt2 S\\ \sqrt2 T&2C\end{pmatrix}.
\]
Here \(SS^{\mathsf T}=s L^{\mathsf T}L=kI_4\), and
\(4CC^{\mathsf T}+2TT^{\mathsf T}=4mI_k\) by (1). The mixed
product vanishes because
\[
       FT^{\mathsf T}+2SC^{\mathsf T}
          =FH^{\mathsf T}P^{\mathsf T}-2L^{\mathsf T}P^{\mathsf T}=0.
\]
Finally \(4+2k=4m\). Both blocks therefore have row Gram \(4mI\),
which proves that \(Y\) is Hadamard.

## Which symmetry does this describe?

The matrix in (2) is invariant when the last two blocks of \(k\) rows
are exchanged at the same time as the last two blocks of columns.
This permutation involution fixes four rows and four columns. Their
intersection \(F\) is nonsingular. Conversely, any Hadamard matrix of
order \(4m\) admitting a permutation involution with these properties
gives a pair satisfying (1).

Indeed, order the rows and columns by their orbits. In each pair of
two-element orbits the signs have the form
\(\left(\begin{smallmatrix}a&b\\b&a\end{smallmatrix}\right)\).
Put \(C_{ij}=(a+b)/2\), \(B_{ij}=(a-b)/2\). This gives the shape
in (2) with sign blocks \(F,S,T\). On the difference coordinates,
orthogonality gives \(BB^{\mathsf T}=mI_k\). On the other coordinates
it gives \(FF^{\mathsf T}+2SS^{\mathsf T}=4mI_4\).
The dot product of two rows of \(S\) is even since \(k\) is even.
Distinct rows of \(F\) therefore have inner product divisible by
four. A value of \(\pm4\) would make them proportional, contrary to
nonsingularity. Thus \(F\) is Hadamard. The corresponding column
Gram identity gives \(T^{\mathsf T}T=kI_4\).

For each row \(t\) of \(T\), the four entries of \(Ft^{\mathsf T}\)
are \(2\bmod4\), by the mixed equation and the odd number \(m-2\)
of nonzeros in the corresponding row of \(C\). Relative to the first
row of \(F\), the sign word \(t\) therefore differs in an odd number
of positions. These eight sign words fall into four pairs \(\{v,-v\}\).
Representatives of distinct pairs are orthogonal since their Hamming
distance is two. The identity \(T^{\mathsf T}T=kI_4\) forces each
pair to occur on exactly \(k/4\) rows, as seen by evaluating this
identity along its unit direction \(v/2\). Flip the signs of both
physical rows in any two-element row orbit as needed, and group the
orbits by their four directions. Then \(TT^{\mathsf T}=4PP^{\mathsf T}\).
The row Gram identity on the sum coordinates now gives the second
equation of (1).

The orbit decomposition is classical. Crnković, Egan and Švob give
the general row and column equations for permutation orbit matrices.
Here the norm and parity argument recovers the four signed column
classes from the row equations and gives the border explicitly. The
equivalence proved above concerns matrices admitting the specified
involution and nonsingular fixed part. [Crnković, Egan and Švob, §2](https://doi.org/10.1016/j.disc.2018.01.018)

## The remaining existence question

For general odd \(m\) the missing existence result is a weighing
matrix \(B\) *and* a signing of its complementary support with the
prescribed row Gram for \(C\). Fixed-weight asymptotic existence
theorems for weighing matrices allow the order threshold to depend
on the weight. Here the required weight grows with the order, and
the complementary Gram is an additional constraint. [Ghaderpour, *Some Nonexistence and Asymptotic Existence Results for Weighing Matrices*](https://doi.org/10.1155/2016/2162849)

If (1) holds for all sufficiently large odd multipliers, it implies
Hadamard existence for all sufficiently large admissible orders.
Doubling covers the even multiples of these orders. For each of the
finitely many smaller odd multipliers, Seberry Wallis proved eventual
existence along its dyadic multiples, so their thresholds have a
finite maximum. [Seberry Wallis, *On the existence of Hadamard matrices*](https://doi.org/10.1016/0097-3165(76)90062-5)
