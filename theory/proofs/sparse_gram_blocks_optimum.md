# The optimal pair count for the skew block construction

Let \(s,k\) be positive multiples of eight, let \(d\equiv4\pmod8\) be
positive, and set \(n=sk+d\). Take a symmetric sign matrix \(A\) of order
\(s\) with positive diagonal and zero row sums, a skew Hadamard matrix
\(T\) of order \(k\) with \(T+T^t=2I\), and a \(k\)-by-\(d\) sign matrix
\(R\) with zero row sums and \(RR^t=dI\). Form the sign array
\[
 X=\begin{pmatrix}
 A\otimes T-2I_{sk}&\mathbf1_s\otimes R\\
 (\mathbf1_s\otimes R)^t&2I_d-J_d
 \end{pmatrix}.
\]
On each axis of \(X\), at least \(n^{4/3}/68\) unordered pairs of
distinct vectors have a nonzero ordinary inner product. This bound
holds for every choice of the parameters and input matrices above.

The block construction attains \(O(n^{4/3})\) at every sufficiently large
\(n\equiv4\pmod8\). For example, let \(k\) be the largest power of two
at most \(n^{2/3}\) and take \(s=8\lfloor(n-4k)/(8k)\rfloor\).
Then \(4k\le d<12k\), and \(s\) is positive for large \(n\). Skew
Hadamard doubling gives \(T\). The outer product of a balanced sign
vector with itself gives \(A\). At width \(d\) take a collection of
\(d/2-o(d)\) mutually orthogonal sign rows, multiply each column by its
entry in the first row, and use any \(k\) of the other, now balanced,
rows for \(R\). The Gram matrices below allow at most
\(k\binom{s}{2}+\binom d2=O(n^{4/3})\) nonorthogonal pairs on each
axis. [Partial Hadamard rows](partial_row_join.md)

## Lower bound

The two Grams \(XX^t\) and \(X^tX\) agree. Their off-block rectangles
are zero and their diagonal blocks are
\[
 [k A^2-4A+4I_s+dJ_s]\otimes I_k,\qquad
 s R^tR+(d-4)J_d+4I_d .
\]
These identities follow by multiplying blocks and using both
\(A\mathbf1_s=0\) and \(R\mathbf1_d=0\). The balanced independent
rows of \(R\) lie in a hyperplane, so \(d\ge k+1\). In particular
\(k,s\ge8\), \(d\ge12\), and \(n\ge76\).

Every off-diagonal entry of \(A^2\) is divisible by four. Indeed,
two balanced sign rows have even Hamming distance and \(4\mid s\).
For an off-diagonal entry of \(k A^2-4A+dJ_s\) to vanish, we must have
\(d\equiv4A_{ij}\pmod{4k}\). At most one sign can satisfy this
congruence since \(4k>8\). In each row of \(A\) there are \(s/2\)
negative and \(s/2-1\) positive off-diagonal signs. The first Gram
block therefore has at least
\[
                     \frac{ks(s-2)}{4}
                     \ \ge\ \frac{3ks^2}{16}
                     \tag{1}
\]
nonzero unordered off-diagonal pairs.

For the second block pick a uniform unordered pair of distinct columns
and let \(Y\) be their inner product in \(R\). The sum of all entries of
\(R^tR\) is zero. Also \(\mathrm{tr}((R^tR)^2)=kd^2\), and each diagonal
entry of \(R^tR\) is \(k\). Subtracting the diagonal contributions gives
\[
 \mu=\mathbb E Y=-\frac{k}{d-1},\qquad
 \mathbb E Y^2=\frac{k(d-k)}{d-1}\le k.
\]
Put \(L=(d-4)/s\). A pair has zero inner product in the second block
exactly when \(Y=-L\). When \(a=L+\mu>0\), its probability \(p\) of
having nonzero inner product satisfies
\[
                 p\ \ge\ \frac{a^2}{k+a^2}.                  \tag{2}
\]
To see this, the centered variable \(Y-\mu\) equals \(-a\) on the
zero event. Its integral on the complementary event is \(a(1-p)\).
Cauchy–Schwarz there gives
\(\operatorname{Var}(Y)\ge a^2(1-p)+a^2(1-p)^2/p\), proving (2).
If \(a>0\), the zero-mean identity already excludes \(p=0\).

If \(d\ge n/2\), then \(d\ge sk\), so
\(L\ge d/(2s)\ge k/2\ge4\). Since \(\mu\ge-1\), we have
\(a\ge3k/8\), whence \(a^2\ge k\). By (2) the second block has at
least \(\tfrac12\binom d2\ge n^2/32\) nonorthogonal pairs.

Suppose then that \(sk>n/2\). If \(k\le n^{2/3}\), (1) gives at
least \(3n^2/(64k)\ge3n^{4/3}/64\) pairs. If \(k>n^{2/3}\), then
\[
              L\ge\frac{d}{2s}\ge\frac{k^2}{2n}>
                       \frac{\sqrt{k}}{2}.
\]
Here \(k>16\) since \(n\ge76\). Thus \(a\ge L-1>\sqrt k/4\), and (2)
gives \(p\ge1/17\). There are at least
\(\binom d2/17\ge d^2/68>n^{4/3}/68\) nonorthogonal pairs. This proves
the asserted bound on both axes.

## How much of the corner must change?

For any real Hadamard matrix \(H\) of order \(n\), the sum over its
last \(d\) rows and columns has absolute value at most \(d\sqrt n\).
Indeed the two coordinate indicators each have length \(\sqrt d\), and
the operator norm of \(H\) is \(\sqrt n\). The same corner of \(X\)
has sum \(-d(d-2)\). Each entry change alters the sum by at most two.
Every such \(H\) therefore differs from \(X\) within that corner in at
least
\[
                   \max\{0,d(d-2-\sqrt n)/2\}
\]
entries. With \(d\asymp n^{2/3}\) this is \((1/2-o(1))d^2\) entries.
The estimate permits arbitrary changes anywhere outside the corner.

The [order-84 replay](../code/sparse_gram_blocks.py) verifies both full
integer Gram identities on a finite control. The lower bound above uses
only the identities and the indicated balance, sign, and dimension
hypotheses.
