# Sparse failure and a repeated singular value near the Hadamard scale

For every sufficiently large multiple of four \(n\), there are a
symmetric real sign square \(X\) of order \(n\) and an integer \(n'<n\)
with the following properties. The probability that a uniformly chosen
distinct row pair has nonzero inner product is
\[
 p_r=p_c=O\!\left(\frac{(\log n)^5}{n\log\log n}\right).
\]
Write \(d=n-n'\). Then \(d=\Theta(n/(\log n)^4)\) and at least
\(n-O(d)\) of the singular values of \(X\) are exactly \(\sqrt{n'}\).
In particular
\[
 \frac1n\sum_{j=1}^n\left(\frac{s_j(X)}{\sqrt n}-1\right)^2
      =\Theta(d/n),\qquad
 \|XX^{\mathsf T}-nI\|_F^2=\Theta(n^2d).
\]
The integer \(n'\) is itself a Hadamard order. The construction
controls the singular values and failed pairs of one square at the
prescribed order \(n\).

## A balanced sign square with a large Hadamard core

Let \(b\) be even and sufficiently large. Choose a power of two
\(Q=\exp(O(\log b/\log\log b))\) large enough that every positive
multiple of \(Q\) up to \(b\) is a symmetric Hadamard order. The
uniform dyadic bound gives this by bounding the required exponent
for every odd part at most \(b\). Take \(g\) to be the largest
multiple of \(Q\) not exceeding \(b/4-1\), and put \(h=4g\).
Thus \(4\le b-h<4Q+4=b^{o(1)}\).
[Symmetric orders in a dyadic progression](symmetric_hadamard_orders.md#gaps-and-a-principal-submatrix-at-any-large-order)

Normalize a symmetric Hadamard matrix of order \(g\) by simultaneous
row and column sign changes, first negating the whole matrix if its
initial diagonal entry is negative. Delete its first row and column.
Its core \(A_0\) satisfies \(A_0\mathbf1=-\mathbf1\) and
\(A_0A_0^{\mathsf T}=gI-J\).

Take the symmetric Walsh matrix \(W_4\) on \(\mathbb F_2^2\) in the
order \(00,01,10,11\). Put \(w=(1,1,-1,1)^{\mathsf T}\) and
\(F=\operatorname{diag}(w)W_4\operatorname{diag}(w)\). Its row
sums are \(2,-2,-2,2\), whose sum is zero. The symmetric sign square
\(A=F\otimes A_0\) has side \(s=4(g-1)=h-4\). Write its row sums
as \(-2z\), so \(z\) is a balanced sign word.

Let \(t=b-s\). Since \(t\) is even and at least four, take a sign word
\(u\) of length \(t\) and sum two, and a balanced sign word \(v\) of
that length. Put \(U=zu^{\mathsf T}\) and \(V=vv^{\mathsf T}\).
The symmetric \(b\)-square
\[
              T=\begin{pmatrix}A&U\\U^{\mathsf T}&V\end{pmatrix}
\]
has every row and column sum zero. Also
\(AA^{\mathsf T}=hI-4I_4\otimes J_{g-1}\), so \(AA^{\mathsf T}\)
has eigenvalue \(h\) of multiplicity at least \(s-4\).
On this eigenspace impose \(U^{\mathsf T}y=0\) and
\(U^{\mathsf T}A^{\mathsf T}y=0\). They cost at most two dimensions
since \(U\) has rank one. Then \(TT^{\mathsf T}(y,0)=(hy,0)\),
showing that \(h\) has multiplicity at least \(s-6\).

## The copy matrix and its pair counts

Use the [tagged construction](crt_tagged_full_rank.md) with its \(k\)
odd coordinate groups. Write \(M=4L\) for the full spatial Hadamard
order and \(R=n/M\). We may take \(q\) to be any symmetric Hadamard order
in \((k,2k]\). Label its \(q\) classes by the coordinates of a normalized
symmetric Hadamard matrix \(H_q\). Its nonconstant rows replace the
\(q-1\) Walsh characters in the original construction. The argument
uses their pairwise orthogonality and orthogonality to \(\mathbf1\).
For \(x=\log(n/4)\), the width construction gives
\[
 R\asymp x^5/\log x,\qquad q\asymp k\asymp x/\log x .
\]
Duplicate omissions as needed to form \(q-1\) types. Each odd coordinate
is omitted by one or two types. The types omitting one coordinate
occupy \(O(kM)\) labels in all, uniformly in this range of \(q\).
The number \(a\) of available full spatial copies is an integer
\(R-O(k)\). For every type \(i\) let \(d_i\) denote its omitted
group size and \(a_i\) its copy count. Use the choice of coprime
group sizes with \(d_i\ge x^4\). Then the original intervals give
\(a_i\asymp d_i\), \(\sum_i a_i^2/d_i=O(R)\), and
\(\sum_i d_i=O(R)\). Take \(b\) to be the greatest multiple of four
at most \(a/q\) and use \(qb\) full copies as type \(D\). The remaining
\(e=a-qb<4q\) full copies form type \(E\). In particular
\(b\asymp x^4\) and the number of labels outside \(D\) is
\(l=n-Mqb=O(n/b)\).
[Width estimates](crt_tagged_pair_bound.md#the-widths-and-the-sign-words) ·
[Comparable coordinate sizes](crt_flat_pair_bound.md#widths-and-spatial-groups)

Keep its singleton blocks and the blocks connecting them to \(D,E\).
In the \(D\)-by-\(D\) block, use \(C\otimes H_M\), where \(H_M\)
is its spatial Hadamard matrix,
\(C=H_q\otimes T\).
Each word \(w_i\) on the \(D\) copies used by a singleton type
is constant on every class of \(b\) copies. Thus \(Cw_i=0\).
This is the contraction required of \(C\) in the upper bound on
the number of surviving pairs. Within \(D\), two spatial labels
must agree for a contribution through \(D\) columns, irrespective
of the entries of \(C\).

Between \(D\) and \(E\), take the spatial factor \(H_M\). For each
\(E\) copy \(\ell\) give its column on the \(qb\) full copies the
word \(m_\ell=\mathbf1_q\otimes u_\ell\), with \(u_\ell\) mutually
orthogonal sign words of length \(b\). Such \(e=O(k)=o(b)\) words
exist by the partial-Hadamard bound since \(4\mid b\). Keep the
original sign corner on \(E\). A singleton and an \(E\) row still
give zero through \(D\) since \(m_\ell^{\mathsf T}w_i=0\). Two
full spatial kernels through \(D\) still require matching positions,
and a term through \(E\) copies still requires agreement on all
shared spatial labels because its copy coefficients are independent
of the spatial summation. These cover the comparisons affected by
the choice of \(m_\ell\). The count uses \(e^2=O(k^2)\). The two off-diagonal rectangles are transposes of each other.
The square is symmetric. The pair count on either axis is consequently \(O(1/L)\).
[Contractions and the full count](crt_tagged_full_rank.md#surviving-row-pairs) ·
[Partial-Hadamard bound, Graham and Shparlinski §3](https://arxiv.org/pdf/0709.2704#page=6)

## Choosing the number of classes

We choose \(q\) so the even class size \(b\) differs by only a constant
from four times a symmetric Hadamard order. Let \(B\) be a power of two
large enough that every positive multiple of \(B\) up to \(R\) is a
symmetric Hadamard order. As in the dyadic progression above, we can
take \(B\to\infty\) with \(B=\exp(O(\log R/\log\log R))\). The number
\(a=a(q)\) of full copies satisfies \(R-C_0 k\le a\le R\) with an
absolute \(C_0\). This follows also by summing the width bounds
\(a_i/d_i\le16+12(q+2)/d_i\) for the singleton types.

Set \(U_0=R-(C_0+40)k\), \(J=k/B\) and \(z=U_0/(4B^2)\). We claim
there is an integer \(j\in[4J/3,5J/3]\) satisfying
\[
                    0\le \{z/j\}<1/(4B).
                    \tag{1}
\]
Then \(q=Bj\) is a symmetric Hadamard order between \(k+1\) and
\(2k\). The order \(g=B\lfloor z/j\rfloor\) is also symmetric
Hadamard, and \(h=4g\) satisfies \(0\le U_0-qh<q\). Since \(b\)
is the greatest multiple of four at most \(a/q\),
\(b-h\) lies between \(40k/q-4\) and \((C_0+40)k/q+1\).
This gives the promised positive bounded difference.

Here is a short exponential-sum proof of (1). Write
\(e(u)=\exp(2\pi\mathrm{i}u)\). The width estimates imply
\(B=J^{o(1)}\) and \(z=J^{5+o(1)}\).
Uniformly for integers \(1\le v\le B^3\), the function
\(f(u)=vz/u\) on \([J,2J]\) has fifth derivative of constant sign
and magnitude \(J^{-1+o(1)}\). Let \(D=\lfloor J^{1/12}\rfloor\).
Apply the forward difference \(f(u)\mapsto f(u+a)-f(u)\) three
times, with arbitrary positive integer steps \(a_1,a_2,a_3\le D\).
The second derivative of the resulting phase is the triple integral
of \(f^{(5)}\) over the corresponding box. On the summation interval
its magnitude lies between \(\lambda\) and \(C\lambda\) for an
absolute \(C\), where
\[
   J^{-1-o(1)}\le \lambda\asymp a_1a_2a_3\,vz/J^6
                          \le J^{-3/4+o(1)} .
\]
The shifted arguments stay in \([J,2J]\).

For a phase \(G\) on an interval of length \(O(J)\) with
\(\lambda\le |G''|\le C\lambda\), the second derivative bound is
\(O(J\sqrt\lambda+1/\sqrt\lambda)\). For completeness, \(G'\) is
monotone and ranges over an interval of length \(O(J\lambda)\).
The portions within \(\sqrt\lambda\) of an integer contain altogether
\(O((J\lambda+1)(1+1/\sqrt\lambda))\) integer points. Each remaining
portion has exponential sum \(O(1/\sqrt\lambda)\). Indeed the successive
phase increments are monotone and separated from the integers by
\(\sqrt\lambda\), after omitting the endpoint if necessary. The formula
\(\sum e(G(j))=\sum(e(G(j))-e(G(j+1)))/(1-e(G(j+1)-G(j)))\)
and summation by parts give the bound, since the reciprocal factor has
variation \(O(1/\sqrt\lambda)\) between consecutive integers. There are
\(O(1+J\lambda)\) such portions. In our application the resulting bound
for every threefold difference sum is \(O(J^{4/5})\).

To undo the three differences, at each stage Cauchy–Schwarz on \(D\)
translates of the sum, extended by zero outside its interval, gives
\[
 (|S|/J)^2\ll D^{-1}+\max_{1\le a<D}|S_a|/J ,
\]
where \(S_a\) sums the exponential of the difference phase on the
intersection of the two intervals. Consequently
\(\left|\sum_{4J/3\le j\le5J/3}e(vz/j)\right|\ll J^{1-c}\)
for an absolute \(c>0\), uniformly through \(v\le B^3\).

Finally use the nonnegative Fejér kernel
\(K_m(u)=m^{-1}|\sum_{l=0}^{m-1}e(lu)|^2\) with \(m=B^3\).
Its constant Fourier coefficient is one, and all other coefficients
have magnitude at most one. The preceding sums show that the average
of \(K_m(z/j-1/(8B))\) over the indicated \(j\) is \(1+O(mJ^{-c})\).
If (1) always failed, the distance of its argument from an integer
would always be at least \(1/(8B)\). The geometric sum would then
bound every value by \(O(B^2/m)=o(1)\). This contradiction proves (1).

## Multiplicity in the full square

The order of the dominant block \(B=C\otimes H_M\) is \(n-l\).
Its Gram has eigenvalue \(n'=qhM\) of multiplicity at least
\(qM(s-6)=n-l-O(qMt)\), since \(H_q\) and \(H_M\) are
Hadamard. Extending any square \(B\) by \(l\) labels can reduce the
multiplicity of a prescribed squared singular value by at most
\(2l\). Indeed, write the upper right and lower left rectangles as
\(P,Q\). In the old Gram eigenspace impose \(P^{\mathsf T}v=0\)
and \(QB^{\mathsf T}v=0\). The full Gram then takes \((v,0)\) to
the same eigenvalue times \((v,0)\). This proves a multiplicity of
\(n-O(qMt+l)\) for \(n'\) in \(XX^{\mathsf T}\).

Now \(d=n-n'=l+qM(b-h)\), \(qM\asymp n/b\) and \(t=b-h+4\).
Consequently \(qMt+l=O(d)\). For any fixed admissible choice of
\(q\), the short-gap bound for \(g\) in the first section gives
\(n/b\ll d\le(n/b)b^{o(1)}\). The preceding choice of \(q\) gives
\(4\le b-h=O(1)\), hence \(d\asymp n/b\asymp n/x^4\).
The product of the Hadamard matrices of orders \(q,4,g,M\) witnesses
the order \(n'\). Since \(\sum_j s_j^2=n^2\), writing
\(\|X\|_*=\sum_j s_j\), the established multiplicity gives
\(\|X\|_*\ge n^{3/2}(1-O(d/n))\). The mean square in the
introduction equals \(2-2\|X\|_*/n^{3/2}\).

The relative error here also has a lower bound. Write \(d=n-n'\) and
\(r=\operatorname{rank}(XX^{\mathsf T}-n'I)=O(d)\). The remaining
\(r\) normalized singular values \(s_j/\sqrt n\) have mean square
\(1+(1-r/n)d/r\) because the total squared norm is fixed. Their sum
of squared distances from one is at least
\[
 r\bigl(\sqrt{1+(1-r/n)d/r}-1\bigr)^2
 =\frac{((1-r/n)d)^2}
        {(\sqrt{r+(1-r/n)d}+\sqrt r)^2}
 \gg d .
\]
Here \(d>0\) forces \(r>0\). This proves the claimed two-sided
estimate. For any Hadamard matrix \(H\) of order \(n\), trace
duality gives
\[
 4d_{\rm Ham}(X,H)=\|X-H\|_F^2
       \ge 2n^2-2\sqrt n\|X\|_* = \Omega(nd).
\]
Thus closeness to the orthogonal group in relative Frobenius norm
still requires at least order \(nd\) individual
sign changes to reach any Hadamard matrix.

The same estimate explains how these signs avoid large clusters of
nearly identical rows. If a sign square \(Z\) has at most \(r\)
distinct rows, let \(P_0\) be the projector onto its column space,
of dimension at most \(r\). Choose an orthogonal matrix \(O\) from a
singular-value decomposition of \(X\) so that
\(\|X-\sqrt n O\|_F^2=2n^2-2\sqrt n\|X\|_*\).
Since \(\|P_0 O\|_F\le\sqrt r\), this gives
\(\|P_0X\|_F\le\sqrt{nr}+O(\sqrt{nd})\).
Cauchy–Schwarz in the Frobenius inner product gives
\[
 d_{\rm Ham}(X,Z)\ge\frac{n^2}{2}
                 \left(1-\sqrt{r/n}-O(\sqrt{d/n})\right).
\]
This conclusion also holds for every \(Z\) of real rank at most \(r\)
with sign entries.

There remains an arithmetic obstruction to reducing the failure
probability throughout this same construction. When \(n\equiv4\bmod8\),
two distinct \(D\) copies at one full spatial position differ on
entire spatial column copies. Each copy has width divisible by
four, so their inner product is \(4\bmod8\). There are
\(\binom{qb}{2}M\) such unordered pairs, giving \(p_r=p_c\gg1/L\)
at these orders. Thus even the exact concentration at \(\sqrt{n'}\)
leaves these pairs above the [stopping threshold](gram_pair_threshold.md).
[Parity bound for the full copies](crt_flat_pair_bound.md#counting-the-failed-pairs-and-bounding-their-inner-products)

## The sum of squared correlations

The same square also has \(\|XX^{\mathsf T}-nI\|_F^2=\Theta(n^2 d)\).
For the lower bound, the \(n-r\) eigenvalues of the Gram at \(n-d\)
contribute \(-(n-r)d\) to the trace of its defect. Since that trace
is zero, the remaining eigenvalues of the defect contribute at least
\(((n-r)d)^2/r\gg n^2d\) to its squared Frobenius norm.

For the upper bound, extend the dominant block by zeros to a square
\(B_0\) of order \(n\), and put \(Z=X-B_0\). As the class size now
satisfies \(t=O(1)\), we have \(\|T\|_{\mathrm{op}}=O(\sqrt b)\).
Indeed \(\|A\|_{\mathrm{op}}\le\sqrt h\),
\(\|U\|_{\mathrm{op}}\le\sqrt{bt}\) and \(\|V\|_{\mathrm{op}}\le t\).
The tensor factors give \(\|B_0\|_{\mathrm{op}}=O(\sqrt n)\).
All but \(O(d)\) eigenvalues of \(B_0B_0^{\mathsf T}\) equal \(n-d\);
therefore \(\|B_0B_0^{\mathsf T}-nI\|_F^2=O(n^2 d)\). Also
\(\|Z\|_F^2\le2nl\), so the cross term \(B_0Z^{\mathsf T}\) has
squared Frobenius norm \(O(n^2d)\).

It remains to bound \(\|Z\|_{S_4}^4=\operatorname{tr}((ZZ^{\mathsf T})^2)\).
We use the notation of the [tagged blocks](crt_tagged_full_rank.md#entries-of-the-square).
Write \(a_D=qb\). The triangle inequality for the Schatten \(4\)-norm
lets us treat the following fixed number of rectangles separately,
including their transposes. In each line the fourth power is at most
\(O(M^3R^2 k)=O(n^2d)\).

* Between \(D\) and all singleton types, the rectangle to type \(i\)
  has row Gram \(a_i(M/d_i)(w_iw_i^{\mathsf T})\otimes I_M\). This
  uses the orthogonal signs assigned to the \(d_i\) omitted positions.
  The \(w_i\) for different types are perpendicular and have squared
  norm \(a_D\). Thus the fourth power for the whole rectangle is
  \(M^3 a_D^2\sum_i(a_i/d_i)^2=O(M^3R^2 k)\).
* Between \(D\) and \(E\), the \(e\) copy words are perpendicular and
  have squared norm \(a_D\). The fourth power is \(M^3e a_D^2\).
  The \(E\)-square alone has fourth power \(O(M^3 e^4)\) by its
  copy size.
* Between \(E\) and singleton \(i\), there is a rank-one all-plus copy
  factor and a projected spatial Hadamard factor. The latter has
  rank \(M/d_i\) and all nonzero squared singular values \(M\), by
  repeating its \(M/d_i\) rows \(d_i\) times. The Frobenius norm of
  this rectangle's row Gram is \(e a_i M\sqrt{M/d_i}\).
  Row Grams add across the singleton types. Their sum therefore has
  squared norm at most
  \(M^3 e^2(\sum_i a_i/\sqrt{d_i})^2=O(M^3 k^3R)\).
* Within each singleton type the block is
  \((J_{a_i}-2I_{a_i})\otimes H_{M/d_i}\). These diagonal blocks
  together have fourth power \(O(M^3\sum_i a_i^4/d_i^3)=O(M^3R)\).
  In an off-diagonal block between distinct singleton types the
  copy factors are orthogonal across partners, both in the domain and
  in the image. Its fourth power thus adds over ordered pairs. If the
  two omissions are different, the spatial factor is a Hadamard
  matrix on \(M/(d_i d_j)\) points with each row and column repeated
  along the private coordinates. Its nonzero squared singular values
  are \(M\). The block contributes
  \(M^3(a_i a_j)^2/(d_i d_j)\). If the omissions agree, the factor is
  the Hadamard matrix on \(M/d_i\) points, and the contribution is
  smaller by \(d_i\). The sum is
  \(O(M^3(\sum_i a_i^2/d_i)^2)=O(M^3R^2)\).

Adding the four terms of \(XX^{\mathsf T}-nI\) by the Frobenius
triangle inequality proves the upper bound. Equivalently, a
uniform pair of distinct rows has squared inner product of mean
\(\Theta(n/(\log n)^4)\).

## What happens under mixing that preserves the singular values?

Let \(Y\) be any sign square with \(n-r\) or more singular values
equal to \(\sqrt\lambda\), where \(\lambda\ne n\) and \(r>0\).
Any set of pairwise orthogonal rows has size at most \(r\). Indeed
\(YY^{\mathsf T}-\lambda I\) restricts on those labels to the
nonzero scalar matrix \((n-\lambda)I\), whereas its rank is at most
\(r\). In a graph with \(n\) vertices and \(e\) edges, the vertices
preceding all their neighbors in a uniform random ordering form an
independent set of expected size
\(\sum_i(1+\deg i)^{-1}\ge n/(1+2e/n)\).
Applying this to the failed-pair graph on each axis gives
\[
       (n-1)p_r(Y),\ (n-1)p_c(Y)\ \ge\ n/r-1 .
\]
For the square constructed here this is
a lower bound of order \(n/d\asymp(\log n)^4\) on both axes at every
sufficiently large admissible order. It applies after any left and right orthogonal changes of
basis for which all the resulting entries are signs.

The same rank comparison also covers changes to the singular values.
If \(Y=X+F\), the difference
\(YY^{\mathsf T}-XX^{\mathsf T}=FY^{\mathsf T}+XF^{\mathsf T}\)
has rank at most \(2\operatorname{rank} F\). Thus a repair reaching
\((n-1)p_r(Y)\le C\) must have
\[
     2\operatorname{rank} F\ \ge\
       n/(1+C)-\operatorname{rank}(XX^{\mathsf T}-n'I).
\]
For this construction, reducing even one of its pair probabilities
to \(O(1/n)\) requires a change of rank proportional to \(n\).
