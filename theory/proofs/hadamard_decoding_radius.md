# Recovering a Hadamard matrix from fewer than half an order of sign errors

Let \(X\) be an \(n\times n\) real sign square. A deterministic
polynomial-time test decides whether an ordinary Hadamard matrix differs
from \(X\) in fewer than \(n/2\) entries. It recovers the matrix with
its original labels and signs. The errors may occur anywhere.

This radius is sharp for labelled sign squares of even Hadamard order.
Negate an entire row of a Hadamard matrix. Changing just half that row
gives a square equidistant from the original and the negated matrix.
The general minimum distance \(n\) also follows from the trade theorem
of Ó Catháin and Wanless. [Minimum size of a real Hadamard trade](https://arxiv.org/abs/1502.02353)

## Recognizing and recovering individual rows

Write \(h_i\) for row \(i\) of a Hadamard matrix \(H\), viewed as a
column vector, and \(e_i\) for the corresponding coordinate vector.
Suppose that \(H\) and \(X\) differ in \(k\) entries. For a sign word
\(z\) put \(R_i(z)=\|Xz-ne_i\|_1\). Then
\[
        R_i(h_i)\le 2k,\qquad R_i(z)\ge 2n-2k\quad(z\ne h_i).
\]
Indeed \(Hh_i=ne_i\) and \(\|(X-H)z\|_1\le2k\). If \(z\ne h_i\),
then \(\|z-h_i\|_\infty=2\). The inverse \(H^{\mathsf T}/n\) gives
\(n\|w\|_\infty\le\|Hw\|_1\) for every real \(w\). Apply this to
\(z-h_i\). In particular a different Hadamard matrix \(X\) gives
\(R_i(X_{i,*}^{\mathsf T})=0\) at a changed row, so \(k\ge n\).

For \(2k<n\) the strict test \(R_i(z)<n\) accepts exactly \(h_i\).
Applied to \(X\)'s own rows, it compares the sum of the absolute
off-diagonal entries in each row of \(XX^{\mathsf T}\) with \(n\).
It identifies exactly the unchanged rows. Transposition identifies
exactly the unchanged columns as well.

Retain the words that pass at their own labels. With \(r>0\) rows
unrecovered, put
\[
                   K=nI-\sum_{g\ \mathrm{retained}}h_g h_g^{\mathsf T}.
\]
For each unrecovered label \(i\), round \(KX_{i,*}^{\mathsf T}\) to
coordinate signs, breaking ties arbitrarily. Test each word against
the **original** \(X\) using \(R_i\). Add all passing words and repeat.

Indeed \(K\) is the sum of \(h_g h_g^{\mathsf T}\) over the unrecovered
labels, so each entry has magnitude at most \(r\), and \(Kh_i=nh_i\)
for those labels. If row \(i\) has \(b_i\) errors, the difference
between \(KX_{i,*}^{\mathsf T}\) and \(nh_i\) is at most \(2rb_i\)
in every coordinate. At least one unrecovered row has \(2rb_i<n\),
since otherwise those rows alone contain at least \(n/2\) errors.
Every such row is recovered. If \(k\le(1/2-\epsilon)n\), at most
\((1-2\epsilon)r\) rows can remain after the round.

On arbitrary input the test reports an empty open ball if a round adds
no row. Upon collecting all labels it verifies the entire integer Gram
and the strict Hamming distance. These final checks are necessary
without a promise.

Even arbitrarily close to the radius, three rounds reduce the number
of unresolved labels by a factor of at least four. Write
\(r_0>r_1>r_2>r_3>0\) for the successive counts. Each row surviving
round \(j\) had at least \(n/(2r_{j-1})\) errors initially. Counting
the nested sets of these rows once each gives
\[
       (r_1-r_2)/r_0+(r_2-r_3)/r_1+r_3/r_2\le 2k/n<1.
\]
Writing \(x=r_1/r_0\), \(y=r_2/r_1\), \(z=r_3/r_2\), the left
side minus one is \((1-y)(x+z-1)\). Since \(y<1\), we get
\(r_3<r_2(1-r_1/r_0)\le r_0/4\). The test may report
an empty ball whenever this necessary contraction fails. Then
\(\sum_j r_j=O(n)\) even on arbitrary inputs. Scoring each remaining
row in \(O(n^2)\) operations costs \(O(n^3)\) in total. The projected
inputs are updated by subtracting only the contributions of newly
recovered rows, costing another \(O(n^3)\). Storage is \(O(n^2)\).
[Exact decoder](../code/parseval_sign_repair.py)
The [earlier Parseval test](parseval_sign_repair.md) recovered all
changed rows at once under a bound on the maximum errors in a row.

## Where a sampler must put its mass

The decoding balls are disjoint. Under the law uniform on sign squares,
the probability of successful decoding equals the probability of a
Hadamard draw times the ball volume
\[
           \sum_{j=0}^{\lfloor(n-1)/2\rfloor}\binom{n^2}{j}
             =\exp\big((1/2+o(1))n\log n\big).
\]
This identity supplies no positive lower bound on the number of centers
at an unproved order.

An enrichment of the same logarithmic size holds for the uniform law
on normalized fixed-margin squares. Fix a normalized Hadamard matrix
of order \(n=4m\) and its binary core of side \(v=4m-1\). Choose
\(t=m-1\) distinct rows in cyclic order. Between each row and the next
there are exactly \(m\) columns with entries \((1,0)\).
Choose one such column for each transition, with no column reused,
and interchange these two entries in it. Each row loses and gains
one entry. The resulting core has its original margins and differs
in \(2t<n/2\) places. Its changed entries form a simple alternating
cycle, counted at most \(2t\) times by the ordered choices.
Thus each normalized center has at least
\[
                    \frac{(v)_t(m)_t}{2t}
\]
distinct decodable fixed-margin neighbours for \(t\ge2\), where
\((x)_t=x(x-1)\cdots(x-t+1)\). The logarithm of this bound is
\((n/2)\log n-O(n)\), by Stirling's formula. The unrestricted ball
above gives the matching upper bound \((n/2)\log n+O(n)\) for its
logarithm. This counts fixed-margin neighbours of normalized centers;
one may require the decoded output to have the same normalization.

There is a separate restriction on candidates with few failed partners.
Let \(X\) be imperfect, with maximum failed row and column degrees
\(\Delta_r,\Delta_c\). If some Hadamard matrix differs from \(X\)
in \(0<k<n\) entries, then
\[
                           (n-k)^2\le k\Delta_r\Delta_c .
\]
Let \(r,c\) count the changed rows and columns. In a changed row set
\(f_i=X_{i,*}^{\mathsf T}-h_i\). Since
\(\|Hf_i\|_2^2=4nb_i\) and each component has magnitude at most
\(2b_i\), at least \(n/b_i\) components are nonzero. Outside the
\(r\) changed rows, these are failed inner products with row \(i\)
of \(X\). Thus \(n\le b_i(r+\Delta_r)\). Summing over the changed
rows gives \((n-k)r\le k\Delta_r\). Transpose and use \(k\le rc\)
to obtain the bound. When \(\Delta_r\Delta_c=o(n)\), every Hadamard
matrix is at distance at least \(n-o(n)\) from \(X\). This applies to
the known all-order constructions with uniformly polylogarithmic
degrees whenever the output is imperfect. A lower bound on the chance
that a construction reaches a decoding ball at every large order
remains to be proved.
[Maximum-degree estimate](crt_pair_probability.md) ·
[Mixed-pair stopping rule](gram_pair_threshold.md)

## Recovery under a bound on signed bilinear sums

The same method also works for a real input \(X\). Define
\[
   \nu(F)=\max_{u,v\in\{-1,1\}^n}|u^{\mathsf T}Fv|
         =\max_{\|v\|_\infty\le1}\|Fv\|_1 .
\]
The second equality follows by maximizing one linear form at a time
over the cube. Suppose \(F=X-H\) satisfies \(\nu(F)<n\). The row
test above still accepts exactly \(h_i\), since the two residual
bounds are now \(\nu(F)\) and \(2n-\nu(F)\).

To prove that rounding finds a row, let \(I\) be the unrecovered
labels and write \(f_i\) for the transpose of row \(i\) of \(F\).
With \(K=\sum_{j\in I}h_jh_j^{\mathsf T}\), one has
\[
 \sum_{i\in I}\|K f_i\|_\infty
 \le\sum_{j\in I}\sum_{i\in I}|\langle f_i,h_j\rangle|
 \le |I|\,\nu(F)<n|I|.
\]
Thus at least one unrecovered row has coordinate errors strictly below
\(n\) in the projection, and it rounds correctly. The proof also applies
to the first round with \(K=nI\), rounding the input to signs.
If \(\nu(F)\le\rho n\) with \(\rho<1\), the unrecovered count falls by
a factor at most \(\rho\) on each round. The procedure costs
\(O(n^4)\) arithmetic operations in general and \(O_\rho(n^3)\) with a
fixed margin. It always verifies the final sign Gram. On an arbitrary
input it can recover matrices outside the promised ball. Testing the
norm of the error is a different calculation.

The radius is again sharp. For two distinct Hadamard matrices \(H,H'\),
choose a differing row \(i\). Then
\(\|(H'-H)h_i\|_1=\|H'(h_i-h_i')\|_1\ge2n\). A row negation attains
distance \(2n\), as does exchanging two nonborder rows of a normalized
Hadamard matrix. For real inputs the midpoint shows the ambiguity at the
closed radius. When \(X\) has an all-positive first row and column and
all its other row and column sums vanish, every center of an open ball
containing \(X\) has the same normalization. Indeed the residual at the
first label of the all-one word is zero on either axis.

At \(\nu(F)<n/2\) there is a shorter recovery formula. Write
\(X=H(I+B)\), where \(B=H^{\mathsf T}F/n\). The induced maximum row-sum
norm of \(B\) is at most \(\nu(F)/n=\rho\), since each row of
\(H^{\mathsf T}\) is a sign word. The Neumann series gives
\(\|(I+B)^{-1}-I\|_{\infty\to\infty}\le\rho/(1-\rho)<1\).
Every entry of \(nX^{-1}=(I+B)^{-1}H^{\mathsf T}\) therefore differs
by less than one from the corresponding sign of \(H^{\mathsf T}\).
Taking entry signs recovers the center. The volume of this smaller ball
already grows faster than the Hamming ball, even in the fixed-margin space.
[Neighbourhood sizes](inverse_decoder_neighbourhoods.md)
