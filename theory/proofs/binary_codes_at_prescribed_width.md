# Binary codes at the Hadamard distance

Let \(A_2(n,d)\) be the maximum size of a binary code of length \(n\)
and minimum Hamming distance at least \(d\). Write its words as sign
vectors. Since \(u\cdot v=n-2d(u,v)\), the condition \(d\ge n/2\)
means that distinct words have nonpositive inner product. Two words
are complements when their sign vectors are negatives of one another.

For every sufficiently large multiple of four \(n\), there is a code
at this exact length with minimum distance \(n/2\), no complementary
pair, and at least
\[
                       \frac{4n}{3}-O(n^{21/40})
\]
words. The coefficient \(4/3\) is sharp under the condition on
complements. Full Hadamard existence has a different threshold.
For every multiple of four \(n\ge12\),
\[
           H(n)\text{ exists}\quad\Longleftrightarrow\quad
           A_2(n,n/2)\ge 2n-8 .
\]
Here the code on the right may contain complementary pairs. In
particular the lower bound at prescribed length still falls short of
the sufficient size for a full matrix. For earlier work relating
the Plotkin bound to partial Hadamard matrices, see
[de Launey and Gordon, *A remark on Plotkin's bound*](https://doi.org/10.1109/18.904534).

## Choosing two Hadamard orders

We need \(a+b=n\) with \(a\) close to \(n/3\). The uniform bound on
the dyadic exponent of every odd part gives a power of two
\(Q\ge8\), with \(Q=(\log n)^{o(1)}\), such that every positive
multiple of \(Q\) up to \(2n\) is a Hadamard order. Indeed one can
choose \(\log_2 Q\) to dominate all the required exponents for odd
parts up to \(2n\), then double as needed.
[Uniform bound on the dyadic exponent](friable_packet_orders.md#exact-orders-for-every-odd-part)

Put \(x=n/2\), \(h=x^{21/40}\) and \(y=n/3-1\). For large \(n\),
\(x/2\le y<x\). The prime estimate of Alweiss and Luo gives a prime
\(p\in(y-h,y]\) congruent to \(n-1\bmod Q\). To check the modulus
range, their Theorem 2.3 gives a minorant of the prime indicator
whose sum on this interval in each reduced class modulo \(Q\) is at
least
\[
          c\frac{h}{\varphi(Q)\log x}
                 -O\!\left(\frac{h}{(\log x)^3}\right),
\]
for an absolute \(c>0\). At \(h=x^{21/40}\) the permitted moduli
extend to \(x^\eta\) for some absolute \(\eta>0\). Our \(Q\) lies in
this range, \(n-1\) is odd, and the displayed bound is positive for
large \(n\). This is the same estimate used for the split near \(n/2\),
with a different interval endpoint.
[Alweiss and Luo, Theorem 2.3](https://arxiv.org/pdf/1707.05437#page=8)
· [Application to a prescribed dyadic class](partial_row_join.md)

Take \(a=p+1\). Since \(p\equiv3\bmod4\), Paley's construction gives
\(H(a)\). The remaining length \(b=n-a\) is a positive multiple of
\(Q\), so \(H(b)\) exists as well. Our choice from below gives
\[
        n/3-h<a\le n/3,\qquad b\ge 2a .
\]

## Joining signed rows

List all \(2a\) signed rows of \(H(a)\) as \(x_1,\ldots,x_{2a}\).
These are the \(a\) matrix rows together with their negatives. Choose
\(2a\) different rows \(y_1,\ldots,y_{2a}\) of \(H(b)\). For each \(j\)
include both concatenations \((x_j,y_j)\) and \((x_j,-y_j)\).

The two words at label \(j\) have inner product \(a-b<0\). At distinct
labels \(j,k\) the suffixes are orthogonal, and the inner product is
\(x_j\cdot x_k\), either zero or \(-a\). Zero occurs for heads from
different rows of \(H(a)\). Distinct labels have nonproportional
suffixes, and the two words at a fixed label share their head. Thus
the \(4a\) words are distinct and include no complements. Their minimum
distance is exactly \(n/2\). Since \(4a>4n/3-4h\), this proves the
claimed lower bound.

## Limits of the two-panel construction

Fix two Hadamard matrices of orders \(a<b\), with \(n=a+b\). Allow
every word made by joining a signed row of the first matrix to a
signed row of the second. If \(M\) of these words have minimum
distance at least \(n/2\) and include \(t\) complementary pairs, then
\[
                 M\le\min(4a-2t,\,2b),\qquad 3M+2t\le4n .
\]

Each signed suffix can occur only once. Two words with the same suffix
would have inner product at least \(b-a>0\). Thus \(M\le 2b\).
For a fixed signed head, any two suffixes must have a negative inner
product to offset the head contribution \(a\). Among signed rows of
one Hadamard matrix, this requires opposite orientations of the same
row. Each signed head therefore occurs at most twice, giving at most
four words per head row when both orientations are counted.

If both \(z\) and \(-z\) occur, every other word is perpendicular to
\(z\). The head and suffix contributions to its inner product with
\(z\) lie in \(\{0,\pm a\}\) and \(\{0,\pm b\}\), respectively.
Since \(a<b\), they must both vanish. The complementary pair has
exclusive use of its head row and its suffix row in both orientations.
The \(t\) pairs therefore use \(t\) distinct head rows. The remaining
\(a-t\) head rows each supply at most four words, proving
\(M\le 2t+4(a-t)\). Adding \(M+2t\le 4a\) to \(2M\le 4b\) yields
the second inequality. In particular every such code has
\(M\le 4n/3\), even when complementary words are allowed. For
\(n>12\) this falls below the completion threshold \(2n-8\).

## Counting complements and extracting orthogonal rows

Let \(C\) be any binary code at length \(n\) with minimum distance at
least \(n/2\). Join two words by an edge if their inner product is
strictly negative. Different connected components span orthogonal
spaces. If a component has \(s\) words and its real span has dimension
\(r\), then \(s\le r+1\). Indeed its Gram matrix \(G\) is positive
semidefinite. When \(s>1\), the matrix \(nI-G\) is nonnegative and
irreducible. If \(G\) is singular, the largest eigenvalue of \(nI-G\)
is \(n\). By Perron–Frobenius it is simple and has a strictly positive
eigenvector. Hence \(\ker G\) has dimension one and its generator gives
a dependence among the words with all coefficients positive. A
singleton component has \(r=s=1\).

A complementary pair forms a whole component of rank one, since any
other word must be perpendicular to both members. Every singular
component without a complementary pair has rank at least three.
For rank one this follows because two proportional distinct sign
vectors are opposites. A singular rank-two component would consist of
three words \(u,v,w\) with \(\alpha u+\beta v+\gamma w=0\) for
positive coefficients. In each coordinate one coefficient must equal
the sum of the other two. This coefficient is the unique largest,
so the other two words have equal signs at every coordinate. They
would be the same word.

Consequently every component without a complementary pair has
\(s\le4r/3\). This follows from \(s=r\) in the nonsingular case
and from \(s=r+1\), \(r\ge3\) in the singular case. If \(t\) is the
number of complementary pairs, summing over the mutually orthogonal
component spans gives
\[
                    |C|\le 2t+\frac43(n-t)
                         =\frac{4n+2t}{3}.
\]
At \(t=0\) this proves the upper bound matching the leading term of
the construction.

For the completion criterion, suppose \(|C|\ge2n-8\) and \(4\mid n\),
\(n\ge12\). The number \(k\) of components is at least
\(|C|-n\ge n-8\), since their dimensions sum to at most \(n\) and each
component has \(s\le r+1\). Choosing one representative from each gives
\(k\) mutually orthogonal sign rows. If \(k\ge n-7\), the
small-deficiency completion theorem supplies a full Hadamard matrix.
[Verheiden, Chapter IV, Theorem 4.5](https://thesis.caltech.edu/2899/01/Verheiden_ep_1978.pdf#page=25)

It remains to consider \(k=n-8\). At least one component contains
two nonproportional words \(u,v\). Otherwise each component contains
at most two words, giving \(|C|\le 2(n-8)<2n-8\). Fix the representatives
of all other components and try \(u\) and \(v\) in this one. The
coordinatewise products of the two resulting sets of \(n-8\) rows
differ by the factor \(u\circ v\), which takes both signs. At least
one of those products is therefore nonconstant. At any order divisible
by four the codimension-eight completion criterion extends that choice
to a Hadamard matrix. Conversely the rows of any \(H(n)\), together
with their negatives, give \(2n\) words of minimum distance \(n/2\).
[Codimension-eight criterion for every multiple of four](theta_lattice_completion.md#eight-to-eleven-missing-rows)

## A control at length twelve

With \(a=4,b=8\), use the Sylvester matrices
\(H_q(i,j)=(-1)^{\operatorname{popcount}(i\mathbin{\&}j)}\), with
indices starting at zero. For each \(0\le i<4\), pair the positive
head \(H_4(i,*)\) with suffix row \(2i\), and the negative head with
suffix row \(2i+1\). Both suffix orientations are used in each pair.
Among the resulting 16 words, 96 unordered pairs have distance six
and 24 have distance eight. The four words belonging to one head line
form a complete component. Choosing the positive head and positive
suffix in all four components gives constant coordinatewise product.
Reversing the suffix orientation in the first component gives four
positive entries followed by eight negative entries in the product,
so the second choice passes the completion test.
