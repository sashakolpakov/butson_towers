# How many entries from one row must a source moment see?

Let \(4\mid n\) and let \(g\) be the source map supplying the dephased
square sign array \(S(g)\). At \(n\equiv4\bmod8\) take the uniform
binary isometry. At \(8\mid n\) take two independent uniform maximal
totally singular planes and a uniform binary matrix of coefficients
between them. All expectations below use the respective source law.
One test at \(g\) takes the product of selected entries of \(S(g)\).
Call the largest number selected in any one row or column \(p\).
Equivalently, the selected positions can be partitioned into \(p\)
matchings, each using at most one entry per row and per column. This
is the edge-coloring theorem for bipartite graphs. One can prove it
by adding edges (with multiplicity) to get a regular bipartite graph
and taking a perfect matching repeatedly by Hall's theorem.

**Theorem.** There is an absolute \(a>0\) such that, at every
sufficiently large multiple of four \(n\), a probability measure supported
entirely on failures has the exact source expectation of
*every* such product with \(p\le an\), simultaneously. In particular
it has the exact source expectations of \((\det S(g))^{2j}\) for
\(2j\le an\). The assertion also covers orders at which a Hadamard
matrix exists. Knowing how the source is sampled imposes other constraints;
the two laws agree on the specified observations.

## Entry products on the finite-field source

Put \(b=n-1\) and delete the positive row and column. Encode the
selected entries by \(A\in\mathbb F_2^{b\times b}\), and write
\(J:\mathbb F_2^b\to V\) for the map sending \(e_i\) to the source
vector \(v_i=[e_i+e_n]\) in the \((b-1)\)-dimensional quadratic
space. The kernel of \(J\) consists of the constants. Its adjoint
\(J^*\), taken with the polar form on \(V\) and the dot product on
\(\mathbb F_2^b\), has image the even vectors. Thus
\[
 \prod_{A_{ij}=1}S(g)_{ij}
          =(-1)^{\operatorname{tr}(\rho(A)g)},\qquad
 \rho(A)=JAJ^*,\qquad
 \operatorname{rank}A\le\operatorname{rank}\rho(A)+2 .
\]
[Isometry source and quadratic space](normalized_theta_kernels.md#the-binary-orthogonal-group) ·
[Source at multiples of eight](theta_even_source.md)

If every row and column of \(A\) has weight at most \(2p\), with
\(4p<b\), then \(\rho(A)=0\) implies \(A=0\). Indeed differences
of columns must lie in the kernel of \(J\). Their weights are less
than \(b\), so all columns coincide. A nonzero row would then have
weight \(b\).

Let \(\mathcal S_p\) be the set of masks with row and column weights
at most \(p\), and put \(D=|\mathcal S_p|\). For the characters of
these masks, take the Gram matrix \(K\) of their inner products for
the specified law. Its diagonal is one. In a fixed row the other entries
are Fourier coefficients \(\Phi(\rho(A+A'))\), where \(A+A'\) has
weights at most \(2p\) and \(\rho(A+A')\ne0\). For a fixed \(A\),
distinct \(A'\) give distinct masks. The rank count for determinant
moments therefore bounds the sum of their absolute values by
\(\eta=2^{-c n}\) for \(p\le an\) and sufficiently small fixed
\(a>0\). More explicitly, at rank \(r\ge1\) of \(\rho(A+A')\), the
original mask has rank \(R\le r+2\le3r\). Its pivot rows and columns
give at most \(b^{2R}(\sum_{i=0}^{2p}\binom bi)^{2R}\) choices at
rank \(R\), whereas \(|\Phi|\le2^{-c_0(n-2)r}\). The binary entropy
of \(2p/b\) can be made arbitrarily small by decreasing \(a\).
Thus \(K\succeq(1-\eta)I\). [Fourier decay and sparse rank count](theta_source_determinant.md)

## A measure with the same moments and zero successes

At a given \(g\), the vector of character values has Euclidean norm
\(\sqrt D\). Therefore every function \(f\) in their span \(U\)
satisfies \(|f(g)|^2\le L\|f\|_2^2\) for \(L=D/(1-\eta)\).
There are at most \((\sum_{i=0}^p\binom bi)^b\) masks. The fraction
\(\alpha\) of successes in the source is at most \(2^{-c_1 n^2}\), with an
absolute \(c_1>0\), by the determinant moment estimate. At odd \(n/4\)
the labeled Hadamard count and the group order also give this bound.
Choose \(a\) smaller if necessary so that \(\alpha L<1/2\).
[Determinant estimate](theta_source_determinant.md) ·
[Ferber, Jain and Zhao, Theorem 1.2](https://doi.org/10.1017/S0963548321000377) ·
[Group normalization](theta_source_marginals.md)

For completeness, let \(P\) project onto \(U\) and let \(h\) indicate
success. On \(U\), the positive operator \(T:f\mapsto P(hf)\) has
norm at most \(\alpha L\), by integrating \(|f|^2\) over successes.
Also \(\|Ph\|_2\le\alpha\sqrt L\) by duality. Consequently
\(v=(I-T)^{-1}Ph\) satisfies \(\|v\|_\infty\le\alpha L/(1-\alpha L)<1\).
The density \(w=(1-h)(1+v)\) is positive on failures and zero on
successes. Its projection is \(Pw=1-Ph+v-Tv=1\), which proves the
claim since \(U\) contains the constant. Each term of the permutation
expansion of \((\det S)^{2j}\) uses at most \(2j\) entries per row
or column after repeated entries are canceled.

## An explicit sufficient collection of moments

There is also a linear upper bound in this same measure of complexity.
On both sources all off-diagonal row correlations are divisible by eight. Write
\(C_{ih}(g)=\sum_{j=1}^n S(g)_{ij}S(g)_{hj}\). Then
\[
 h(g)=\prod_{i<h}\prod_{\ell=1}^{\lfloor n/8\rfloor}
                \left(1-\frac{C_{ih}(g)^2}{(8\ell)^2}\right)
\]
is exactly the indicator of an ordinary endpoint. The formula can be
expanded without knowing any endpoint. Cancel squared signs in each
monomial and discard the positive row and column. In any resulting
mask we may complement an entire row or column without changing its
character: those masks lie in the kernel of \(A\mapsto JAJ^*\).

For every mask, complement each row and column independently with
probability one half. The weight of each particular row or column then
has the binomial \((b,1/2)\) law. By Hoeffding and the union bound
there is a representative of that same character with every row and
column weight at most
\[
                \left\lceil b/2+\sqrt{(b/2)\log(4b)}\right\rceil .
\]
Thus the full success probability is an explicit rational linear
combination of source moments at this bound. Multiplying by the
number of equally likely source parameters counts successful parameters.
At multiples of eight several parameters can give the same array. The number of
terms may be exponential. The matching count measures how many
entries a product uses in each row and column. It is distinct from
the number of automorphic theta lifts or the degree of a polynomial
in the determinant. To prove existence by this formula we still need
a positive estimate for the resulting signed sum.
