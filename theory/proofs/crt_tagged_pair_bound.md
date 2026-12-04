# Using the omitted coordinate to reduce the number of failed pairs

For every sufficiently large multiple of four \(n\), there is a symmetric
ordinary sign square \(X\) of order \(n\) for which
\[
 p_r=p_c\asymp\frac{(\log n)^5}{n\log\log n}.
\]
Here a failure is a nonzero inner product between two uniformly chosen
distinct rows or columns. The construction gives an orthogonal set of
\(4L\) rows, where \(L\asymp n\log\log n/(\log n)^5\). Its rank is
\(O(n/(\log n)^4)\). A [different choice of copy matrix](crt_tagged_full_rank.md) gives a
nonsingular square at the same pair probability.

## The widths and the sign words

Write \(N=n/4\). Use the [compatible Hadamard matrices on subproducts](crt_pair_probability.md).
Their spatial labels consist of a Klein coordinate and one coordinate
from each retained odd group \(W_i\). Write \(p_i=|W_i|\),
\(L=\prod_{i=1}^k p_i\), and \(Q=\sum_i p_i\). We need
\[
 X_0=\log N,\qquad R=N/L\asymp Q\asymp X_0^5/\log X_0,
 \qquad k=O(X_0/\log X_0),\qquad \sum_i 1/p_i=O(1).       \tag{1}
\]
For completeness, multiply the fourth powers of successive odd primes,
omitting five, until the next product would exceed
\(N\log X_0/X_0^5\). Multiply by the largest power \(5^{4b}\) that
still fits, treating it as one group when \(b>0\). The resulting product
is within a factor \(5^4\) of the target. The prime number theorem gives
a last ordinary prime \(z\sim X_0/4\), since the next ordinary prime is
\(O(z)\), the tuning factor is smaller than its fourth power, and
\(4\sum_{\ell\le z}\log\ell\sim4z\). The primes between \(z/2\)
and \(z\) alone contribute \(\gg z^5/\log z\) to \(Q\), and the
whole sum is \(O(z^5/\log z)\). This proves (1). The groups have
pairwise coprime orders, and the original subproduct construction
allows the repeated factors at five.

For each \(i\), choose a multiple of four \(a_i\) in the interval
\[
  12(p_i+k+2)\ \le a_i<12(p_i+k+2)+4p_i
\]
satisfying \(a_i(L/p_i)\equiv N\pmod{p_i}\). There is one such
choice since \(p_i\) is odd. Then
\[
 A=(N-\sum_i a_iL/p_i)/L
\]
is an integer by the Chinese remainder theorem. We have
\(\sum_i a_i/p_i=O(k)\), so \(A=R-O(k)>0\). Write \(A=a_D+e\)
with \(4\mid a_D\) and \(0\le e<4\). Type \(D\) has \(a_D\) copies
of the full spatial group and type \(E\) has the remaining \(e\) copies.
Omit \(E\) if \(e=0\). Type \(i\) has \(a_i\) copies of the spatial
group missing \(W_i\). Thus the total number of labels is exactly \(n\).
The proportion of type \(D\) is \(a_D/R=1-O(k/R)\).

For each type \(j\ne E\) choose a family of mutually orthogonal
sign words of length \(a_j\). For \(j=i\in\{1,\ldots,k\}\) use
one word for each label below.

- \((D,z)\) for every \(z\in W_i\),
- each type \(1,\ldots,k\), and
- the exceptional type \(E\).

The family for \(j=D\) uses the type names \(D,1,\ldots,k,E\).
Graham and Shparlinski give at least \(m/2-o(m)\) mutually orthogonal
sign rows of length \(m\) for every sufficiently large multiple of
four. The resulting \(m/3\) lower bound suffices. Each \(a_i\)
tends to infinity uniformly, each exceeds \(3(p_i+k+1)\), and
\(a_D\asymp R\gg k\). Multiply coordinates of all words in a family
by the corresponding entries of its word for \(E\), making that word
constant \(+1\). [Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

## Which row pairs can survive?

Let \(U_j(\alpha,x)\) denote the word in family \(j\) assigned to
type \(\alpha\) at spatial label \(x\). Its index is the type name,
except that a full type \(D\) row uses \((D,x_j)\) at a singleton
type \(j\). For the exceptional family use the constant word of length
\(e\) for every input. Between labels \((\alpha,a,x)\) and
\((\beta,b,y)\), take the symmetric Hadamard entry on their common
spatial coordinates and multiply it by
\[
                  U_\beta(\alpha,x)_b\,U_\alpha(\beta,y)_a.
                                                        \tag{2}
\]
All entries are signs and (2) is symmetric. Every block meeting \(E\)
is the original spatial kernel.

Consider the contribution to a row inner product from columns of a
type \(\beta\ne E\). The sum over its copy index \(b\) separates
from the spatial sum. It is an inner product of words from family
\(\beta\), so two rows of different types contribute zero. Two rows
of type \(D\) contribute zero through \(\beta=i\) unless their
\(W_i\) labels agree. The remaining spatial kernel tests agreement
on every other coordinate, including the Klein group. The opposite
word in (2) for these two rows depends only on the column type.
Through \(\beta=D\) the full spatial kernel itself tests agreement.
Thus two type \(D\) rows with different spatial labels are orthogonal,
including their contribution through \(E\).

For two rows of the same singleton type \(i\), the opposite word in
(2) may depend on \(y_i\) when \(\beta=D\). That coordinate is
absent from both spatial kernels, so its sum is a separate scalar.
For all singleton column types the opposite word depends only on
the type name. Consequently a nonzero contribution requires agreement
on the Klein coordinate and on every retained coordinate except
possibly the coordinate omitted by the column type. The same necessary
condition holds for two type \(E\) rows through the nonexceptional
columns, since every block touching \(E\) is unaltered.

Finally, through columns of type \(E\), a row pair of arbitrary types
can contribute only if its labels agree on the Klein group and every
coordinate both rows retain. Indeed, summing out an odd coordinate
that occurs in just one kernel gives the corresponding smaller kernel
times \(\sqrt{p_i}\). The remaining sum is an ordinary Hadamard row
inner product on the common group. This is the coordinate-sum identity
of the [subproduct construction](crt_pair_probability.md).

## Counting pairs and checking rank

Draw two labels independently, allowing equality for the moment. Set
\(d_i=p_i\), \(d_D=d_E=1\), and let \(\pi_\alpha\) be the type
proportions. In particular \(\pi_i=a_i/(R p_i)\), \(\pi_E=e/R\).
Two specified types \(\alpha,\gamma\) agree on their common spatial
coordinates with probability at most \(d_\alpha d_\gamma/(4L)\).
Thus the total probability of this agreement is bounded by
\(\bar d^2/(4L)\), where
\[
       \bar d=\sum_\alpha\pi_\alpha d_\alpha
             =(A+\sum_i a_i)/R=O(1).
\]
Here \(\sum_i a_i=O(Q+k^2)=O(Q)\) by (1).
This accounts for the exceptional column contributions and for
type \(D\) pairs. The additional possible pairs of singleton type \(i\)
have conditional probability at most
\(p_i(1+Q)/(4L)\). After fixing the first label, there are at most
\(1+\sum_{j\ne i}(p_j-1)\) permitted choices of the second spatial
label. Likewise two type \(E\) labels have conditional probability
at most \((1+Q)/(4L)\). The overall upper bound is
\[
 \frac{1}{4L}
 \left(\bar d^2+
       \frac{1+Q}{R^2}\sum_i\frac{a_i^2}{p_i}
       +(1+Q)\frac{e^2}{R^2}\right)
 =O(1/L).
\]
Indeed \(\sum_i a_i^2/p_i=O(Q+k^2+k^2\sum_i1/p_i)=O(Q)\).
Conditioning on distinct labels costs at most \(n/(n-1)\). Symmetry
gives the same estimate for columns.

The order of magnitude is attained. Two type \(D\) rows at the same
spatial label agree up to one overall sign on every column of type
\(D\). These columns comprise more than half the square. Distinct
copies at that label therefore have nonzero inner product. For two
independent labels the probability that both are of type \(D\), at
the same position and in different copies, is
\(\pi_D^2(1-1/a_D)/(4L)\asymp1/L\).

At fixed copy, the \(4L\) type \(D\) rows at different positions are
mutually orthogonal. At fixed position, changing the copy multiplies
each whole column type by a sign determined by its type. The words in the \(D\)
family are indexed only by type. Those rows span a space of dimension
at most \(k+2\). All other rows together number
\(4L(e+\sum_i a_i/p_i)=O(kL)\). Hence
\[
                       4L\le\operatorname{rank}X=O(kL)=o(n).
\]
The concentrated failures between full copies account for the lower
bound even though each individual spatial frame is orthogonal.
