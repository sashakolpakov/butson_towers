# Collecting orthogonal sign rows from independent frames

Let \(4\mid n\), \(n>8\). A draw returns a set \(F\) of mutually
perpendicular sign words of length \(n\). Different draws are independent.
For a word \(u\) in the support define
\[
       b(u)=\Pr_G\{\langle u,v\rangle\ne0
                         \text{ for some }v\in G\}.
\]
A repeated word counts as a conflict. The finite sign cube ensures that
\(b(u)>0\) whenever \(u\) occurs with positive probability. A sufficient
condition for an ordinary Hadamard matrix of order \(n\) is
\[
                      \mathbb E_F\sum_{u\in F}\frac1{b(u)}>n-8 .
                                                               \tag{1}
\]
For frames of a common size \(k\), choose \(u\) uniformly in \(F\) and
put \(\bar b=\mathbb E_{F,u} b(u)\). Then \(\bar b<k/(n-8)\) suffices.
With \(\bar b\le k/(n-7)\), a verified matrix can be recovered with
probability at least \(3/32\) from
\(s=\lceil (n/k)\log(4n)\rceil\) independent draws. Repeating independent
batches \(O_A(\log n)\) times raises that probability to at least
\(1-n^{-A}\), for each fixed \(A>0\).

## Which rows to keep

From the \(i\)-th draw retain each row perpendicular to **all** rows
of every earlier draw, including the discarded ones. The retained
rows are mutually perpendicular within each draw and across draws.
Writing \(R_s\) for their number after \(s\) draws, independence gives
\[
  \mathbb E R_s=\mathbb E_F\sum_{u\in F}\sum_{j=0}^{s-1}(1-b(u))^j .
\]
The limit is the left side of (1). Since \(R_s\) is an integer bounded
by \(n\), condition (1) gives at least \(n-7\) orthogonal sign rows
with positive probability in a finite batch. Verheiden's theorem
completes them. To find the missing \(d\le7\) rows, choose \(d\) pivot
coordinates on the orthogonal complement and enumerate their
\(2^d\) sign assignments. Test the resulting vectors for sign entries
and choose a perpendicular basis from the passing list.
[Verheiden, Theorem 4.5](https://thesis.caltech.edu/2899/01/Verheiden_ep_1978.pdf#page=25)

For frames of size \(k\), convexity of the reciprocal gives
\(k/\bar b\le\mathbb E R_\infty\le n\). The finite geometric sum is
also convex in \(b\in[0,1]\), term by term. Hence
\[
       \mathbb E R_s\ge\frac{k}{\bar b}\bigl(1-(1-\bar b)^s\bigr)
                  \ge\frac{k}{\bar b}-n e^{-sk/n}.
\]
The stated finite batch gives \(\mathbb E(n-R_s)\le7+1/4\).
Markov's inequality bounds \(\Pr(n-R_s\ge8)\) by \(29/32\).
For \(k=1\) this selection rule is the one used for
[independent sign words](iid_word_recovery.md). For larger \(k\),
\(b(u)\) measures the union of the conflicts in one draw. Their
dependence can change the estimate substantially.

## An all-order source with correlated failures

Take the [scalar group construction](scalar_group_row_iteration.md).
At every sufficiently large multiple of four it supplies
\(n=\ell G+M\), \(4\mid M\), \(G>M\), and a sign matrix \(X\) of
side \(\ell G\) whose row Gram is
\[
                   XX^{\mathsf T}=nI-M(I_G\otimes J_\ell).
\]
For any fixed \(\alpha>2\) one can take \(\ell\asymp(\log n)^\alpha\),
\(M\sim n/(\ell+1)\). Supply any \(u\) mutually orthogonal sign
words \(f_1,\ldots,f_u\) of length \(M\). Since \(u\le M<G\), assign
a distinct physical row group to each word. A draw chooses a uniform
assigned group \(i\) and an independent fair sign \(\sigma\). It returns
all \(\ell\) physical rows of that group with \(\sigma f_i\) appended
to each. The tail sign is chosen afresh on each draw.

Words from different groups are perpendicular on both parts. Inside
one group the product of two completed words, with inner labels \(z,z'\)
and independent orientations \(\sigma,\sigma'\), is
\[
                n\mathbf1_{z=z'}-M+\sigma\sigma' M .
\]
The rows of each draw are therefore perpendicular. Two draws of
the same group and orientation conflict only at equal labels.
Opposite orientations make every pair fail, since
\(n-2M=\ell G-M>0\). As a result each row has \(b=1/u\), while
two independent individual words from the same marginal conflict
with probability
\[
                      q=\frac{1+1/\ell}{2u}.
\]
The frame estimate certifies \(\ell u\) rows, a factor
\((\ell+1)/2\) above the \(1/q\) certificate for independently
chosen words. Every first occurrence of a group contributes its
entire frame. After \(\lceil u\log(u/\eta)\rceil\) draws all
\(\ell u\) rows have been collected with probability at least
\(1-\eta\), by a union bound. This also attains the largest frame in
this particular bank: each group contributes at most \(\ell\) words,
since different orientations in that group cannot be mixed.

At every sufficiently large \(4\mid n\) the
[two-source join](partial_row_join.md) supplies
\(u\ge M/2-O_\epsilon(M^{17/30+\epsilon})\). The frame sampler
therefore recovers at least \((1/2-o(1))n\) rows there. On the
[relative-density-one orders](scalar_group_ramanujan_intervals.md)
with a full source at \(M\), the same calculation recovers
\(\ell M=n-w\), where the existing construction gives
\(w=O_A(n/(\log n)^A)\) in fixed-ratio intervals for any fixed \(A>0\).
Its measured row-against-frame failure probability is precisely
\(\ell/(n-w)\). The gain concerns how many rows the sampling estimate
recovers from the same word marginal. These row counts agree with the
underlying construction. A full Hadamard matrix by (1) still requires
a bank whose corresponding estimate exceeds \(n-8\).
