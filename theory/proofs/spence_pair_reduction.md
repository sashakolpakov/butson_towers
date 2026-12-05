# Localizing the row correlations in a two-source join

Let \(R(n)\to\infty\), however slowly. At every sufficiently large
multiple of four there is a nonsingular sign square \(Y\) such that
\[
 (n-1)p_c=1+o(1),\qquad p_r\le\tfrac18+o(1),\qquad
 \Pr_{\rm rows}(|\langle Y_i,Y_j\rangle|>R(n))=o(1).
\]
Each probability uses uniformly chosen distinct labels on the stated
axis. At \(n\equiv4\pmod8\), at most \(R(n)\) specified columns give the
entire inner product for all but \(o(1)\) of the row pairs. The limiting
row failure fraction in this case is \(1/8\). The [earlier join](coordinated_two_source_pairs.md)
gives the same probability bound, while a typical pair from the same
top half can receive contributions on all the extra columns.

## A set of columns in the Spence construction

Take a prime \(q\equiv1\pmod4\), let \(w_0=(q+1)/2\), and start with
Turyn's symmetric commuting quadruple \(S,S,P+I,P-I\) of width \(w_0\).
Here \(P\) has zero diagonal. In each Spence step, a pair of sign matrices
\((U,V)\) becomes the two matrices
\[
 \frac{U-V}{2}\otimes J+\frac{U+V}{2}\otimes(K+I),\qquad
 \frac{U-V}{2}\otimes J+\frac{U+V}{2}\otimes(K-I),
 \qquad K_{xy}=\chi(x-y),\quad x,y\in\mathbb F_q ,
\]
where \(\chi(0)=0\). After \(k\) steps let \(A_0,\ldots,A_3\) be the
four resulting matrices, of width \(h=w_0q^k\). They are symmetric and
commuting, with \(\sum A_i^2=4hI\). The [Spence recurrence and its
norm calculation](../../manuscripts/new_hadamard_orders_via_multiplicative_functions.tex) give these identities.

For any prime \(s\equiv3\pmod8\), put \(t=s^2\). T-matrices of order
\(t\) give four disjoint coefficient matrices \(X_i\) of a full
orthogonal design of order \(4t\) and type \((t,t,t,t)\).
Cooper–Wallis substitution gives the order-\(a\) Hadamard matrix
\[
                H=\sum_{i=0}^3 X_i\otimes A_i,\qquad a=4th.
\]
At any pair of outer indices exactly one \(X_i\) contributes a sign.
The Gram calculation uses \(X_iX_i^{\mathsf T}=tI\) and
\(X_iX_j^{\mathsf T}+X_jX_i^{\mathsf T}=0\) for \(i\ne j\).
[Xia, Xia, Seberry and Zuo, Theorem 7](https://documents.uow.edu.au/~jennie/WEBPDF/2005_11.pdf#page=16)
and [Cooper and Wallis](https://doi.org/10.1017/S0004972700045019)

Fix a starter column \(\lambda\) and two distinct field elements
\(z_0,z_1\). At any one outer column label use the \(2^k\) actual
columns of \(H\) with inner labels
\((\lambda,z_{\alpha_1},\ldots,z_{\alpha_k})\), \(\alpha\in\mathbb F_2^k\).
Call a top row good when its starter label differs from \(\lambda\)
and its \(k\) field labels \(x_i\) avoid \(\{z_0,z_1\}\).
The omitted fraction is at most \(1/w_0+2k/q\), regardless of how
many outer labels are used.

On a good row the two starter signs in either pair agree. Every Spence
step multiplies both by the same sign \(\chi(x_i-z_{\alpha_i})\).
On the selected columns the row is therefore a signed Walsh row
\((-1)^{\beta\cdot\alpha}\), with the same \(\beta\) for every outer
label. The overall sign may depend on that label. In fact
\((-1)^{\beta_i}=\chi((x_i-z_0)(x_i-z_1))\). Conditional on a uniform
row being good, the bits are independent. The quadratic character sum
over \(x_i\) equals \(-1\), so their joint law has total variation
distance at most \(k/(2(q-2))\) from uniform on \(\mathbb F_2^k\).

## Choosing two source orders

Write \(n=4u\) with \(u\) odd. At stage \(j\) put \(k=20j\),
\(w=2^{2k}\), and \(v=4\cdot 5^{4j}\). We use a Walsh matrix of order
\(w\) and a Hadamard matrix of order \(v\) from the odd-fourth-power
construction of [Muzychuk and Xiang](https://arxiv.org/abs/math/0501026).
We can choose the Spence prime \(q\ge k^3\) so that
\[
 h=(q+1)q^k/2\equiv 9u\pmod {16},\qquad
 h\sigma^2\equiv u\pmod {5^{4j}}
\]
for a unit \(\sigma\in\{1,2\}\). For the first condition prescribe
\(q\equiv18u-1\pmod {32}\), which gives \(q\equiv1\pmod4\).
For the second, choose \(\sigma\) so that
\(r=2u\sigma^{-2}-1\ne0\pmod5\). The polynomial
\(h(X)=(X+1)X^k/2\) has \(h(r)=u\sigma^{-2}\) and
\(h'(r)=1/2\) modulo 5, so this root lifts. Dirichlet's theorem supplies
a prime in the combined reduced residue class. At fixed \(j\) only
finitely many choices of \(q\) are needed for all \(u\). By choosing
\(j=j(n)\to\infty\) sufficiently slowly we have \(h,w,v=n^{o(1)}\)
and \(wv\le R(n)\).

Take \(Q=2^{\lceil C\log n/\log\log n\rceil}\), with \(C\) large enough
for the [dyadic existence bound](symmetric_hadamard_orders.md). The
unit \(u/h\equiv9\pmod{16}\) has a square root \(s\equiv3\pmod8\)
modulo \(wQ\) (lift an odd root one bit at a time). Also prescribe
\(s\equiv\sigma\pmod {5^{4j}}\). Put \(x=\sqrt{n/(8h)}\).
The combined modulus is \(x^{o(1)}\), so the prime number theorem in
short intervals and progressions gives a prime \(s\) in this class in
\((x-2x^{9/10},x-x^{9/10}]\). Writing \(M\) for the modulus,
the possible exceptional-zero factor is \(\gg\min(1,M^{-1/2}\log x)=x^{-o(1)}\).
Thus its product with the interval length divided by \(\varphi(M)\)
exceeds \(x^{4/5}\). The theorem counts primes with relative error
\(o(1)\) in this range. [Thorner and Zaman, Theorem 1.1, (1.2) and (1.7)](https://arxiv.org/html/2108.10878#S1)

The upper width is \(a=4hs^2\), the lower width is \(b=n-a\), and
\(d=b-a\asymp hx^{19/10}=n^{19/20+o(1)}\). The congruences give
\(wvQ\mid b\); in particular \(F\) of order \(b/(wv)\) has a Hadamard
matrix by the dyadic bound. Use the lower source
\(H_b=H_w\otimes H_v\otimes F\), normalizing \(H_v\) to have first
row all ones. We have \(4t>d\), \(wv<d\), and \(d=o(b/(wv))\).

## The square and its two Gram matrices

Write \(d=cw+ev\) with \(0\le e<w/4\). Such an \(e\) exists because
\(v/4\) is odd; the bound \(wv<d\) gives \(c\ge0\). As
\(d\equiv4\pmod8\), \(e\) is odd. Select \(d\) columns \(K\) of
\(H_b\) in \(c\) complete \(w\)-fibers and \(e\) complete \(v\)-fibers.
Use a separate \(F\)-column for each fiber, fixing the unused coordinate.
Denote the complementary \(a\) columns by \(J\). For each fiber assign
a distinct outer column label of \(H\), possible since \(4t>d\).
Over a \(w\)-fiber indexed by \(z\in\mathbb F_2^{2k}\) let the top
column have label \(\alpha=(z_1,\ldots,z_k)\). Over a \(v\)-fiber fix
a nonconstant row \(g\) of \(H_v\). Use the top label \(\alpha=0\) on
its positive positions and \(\alpha=e_1\) on its negative positions.
Call the resulting upper rectangle \(D\), and set
\[
                  Y=\begin{pmatrix}H&H&D\\J&-J&K\end{pmatrix}.
\]
Sums and differences of matched columns span the upper space and the
lower \(J\)-space. The lower projections of the remaining columns are
\(K\), giving full rank. Among the first \(2a\) columns, exactly the
\(a\) matched pairs fail, with inner product \(a-b\). Each extra
column fails against precisely the two copies of its top direction.
Two extra columns fail precisely when their top directions agree.
Every direction occurs at most \(\max(w,v)\) times since distinct
fibers have distinct outer labels. The number of failed column pairs
is \(a+O(d\max(w,v))=n/2+o(n)\), proving the column estimate.

For a pair of good top rows with different types \(\beta\), Walsh
orthogonality makes the contribution of every \(w\)-fiber zero. The
probability of a repeated type or an excluded row is \(o(1)\). On
the \(v\)-fibers a good row is a signed copy of the constant row or
of \(g\) according to its first type bit. Opposite bits give zero dot
product. Equal bits give \(\pm v\) on each of an odd number of fibers,
so their sum is nonzero. The conditional failure rate for a top pair
is consequently \(1/2+o(1)\), and the specified \(ev\) entries give
its entire dot product except on an \(o(1)\) fraction.

The cross Gram is \(DK^{\mathsf T}\). On every \(w\)-fiber, a good top
row is a Walsh word whose last \(k\) bits are zero. All those fibers
vanish together unless the lower row has those last bits zero, an event
of probability \(2^{-k}\). Likewise, the \(v\)-fibers all vanish unless
its lower \(v\)-row equals the constant row or \(g\), with probability
\(2/v\). On the bottom block the Gram is \(2bI-KK^{\mathsf T}\).
For two bottom rows with different labels in both \(w\) and \(v\), each
fiber separately has zero dot product, by orthogonality of its source.
The omitted fraction is \(O(1/w+1/v)\). This proves the assertion about
the \(ev<wv\) residual positions for all three sorts of pairs. Sampling
rows without replacement changes these estimates by \(O(1/n)\).
Top pairs have weight \(1/4+o(1)\), giving \(p_r=1/8+o(1)\).

## Higher powers of two

Write \(n=2^\ell n_0\) with \(n_0\equiv4\pmod8\). Tensoring a sign
square of order \(m\) with any Hadamard matrix of order \(N\) preserves
its mean number of failed partners, \((m-1)p_c\), on the column axis.
On the row axis only matching Hadamard labels can fail, and their
correlations are multiplied by \(N\).

If \(2^\ell<\sqrt n\), apply the preceding construction at \(n_0>\sqrt n\)
with budget \(R_0(n_0)=\sqrt{\inf_{N\ge n_0}R(N)}\), and tensor with
the order-\(2^\ell\) Walsh matrix. When \(2^\ell\le\sqrt{R(n)}\), all
previously controlled pairs have absolute correlation at most \(R(n)\).
When \(2^\ell>\sqrt{R(n)}\), even matching tensor labels have probability
\(O(R(n)^{-1/2})\). The row failure rate is at most \(1/8+o(1)\) in
both regimes.

If \(2^\ell\ge\sqrt n\), instead take \(m=2^{\lfloor\ell/2\rfloor}\)
and use a nonsingular square with column degree \(1+o(1)\) at order
\(m\) from the [near-half join](join_pair_probability.md#reaching-the-pair-threshold-on-one-axis).
Here \(m\to\infty\), and \(n/m\) is divisible by a power of two at
least \(n^{1/4}\), which suffices for the dyadic Hadamard existence
bound. Tensor with that Hadamard matrix. A random row pair even shares
the corresponding tensor label with probability \(O(m/n)=o(1)\).
This proves the asserted bounds through all dyadic valuations.
