# Recovering deleted rows of a Hadamard matrix

Let \(n=4m\), where \(m>1\) is odd. If \(m=p^a\) is a prime power,
every real Hadamard matrix \(H\) of order \(n\) admits a recoverable
deletion of \(\operatorname{rank}_p H\) rows. The rank can be sublinear
in \(n\), even at orders \(4\cdot3^a\). For general \(m\) the test
requires the deleted rows to be independent at every prime dividing
\(m\). The retained rows alone determine whether this lattice test passes.

When \(m\) is squarefree, every full matrix admits a deletion of
\(\lceil n/(1+\omega(m))\rceil\) rows that can be recovered from the
retained rows up to signs and order. Here \(\omega(m)\) is the number
of prime factors of \(m\). If \(m\) is prime or has two prime factors,
one can delete **half the rows**. The test for a given prefix uses
modular ranks and the number of sign vectors perpendicular to it.

A second test below finds sign rows forced by a given partial matrix
at every multiple of four. It extends the squarefree deletion bound to
even \(m\). For the density-one grouped frames it gives a closest-vector
criterion using the orthogonal tail columns.
[Projected lattice and tail distances](#a-projected-lattice-at-every-multiple-of-four)

At every multiple of four, a prefix missing nine, ten or eleven rows
can always be extended until eight are missing. At eight, a nonconstant
product of the retained rows ensures a full completion.
[Eight to eleven missing rows](#eight-to-eleven-missing-rows)

The same congruence on the integer kernel decides whether a prefix
of any length admits a rational orthogonal completion with odd entries
modulo two and denominators supported on one prescribed odd prime.
[Rational completion at a prescribed prime](#rational-completion-at-a-prescribed-prime)

## The count on a given prefix when \(m\) is squarefree

Write \(R\) for \(n-c\) mutually orthogonal sign rows of width \(n\),
where \(0<c<n\). Negate columns to make one retained row all plus,
and undo the same negations after recovery. Suppose
\(\operatorname{rank}_{\mathbb F_p}R=n/2\) for each \(p\mid m\).
On the integer lattice
\[
 L_R=\{x\in\mathbb Z^n: Rx=0,\quad
             x_1\equiv\cdots\equiv x_n\pmod 2\}
\]
the inner product \(x\cdot y/n\) is integral. In fact the row space
of \(R\) modulo \(p\) is totally isotropic of dimension \(n/2\), so
it equals its perpendicular space. The reductions of \(x,y\) belong
to that space, proving \(p\mid x\cdot y\) for each \(p\mid m\).
Write \(x=s\mathbf1+2u\), \(y=t\mathbf1+2v\) with \(s,t\in\{0,1\}\).
Both coordinate sums vanish, hence \(x\cdot y=-nst+4u\cdot v\).
This accounts for the factor four, and squarefreeness accounts for \(m\).

The vectors with \(x\cdot x=n\) are exactly the perpendicular sign rows.
Indeed an even vector \(2u\) would give \(\sum u_j^2=m\), whereas
\(\sum u_j=0\) makes this sum even. For an odd vector, equality forces
every coordinate to have absolute value one. Distinct lines in this
shell are orthogonal by integrality and strict Cauchy–Schwarz. Thus,
with
\[
       N_R=\frac12[q]\sum_{x\in L_R}q^{x\cdot x/n},
\]
we have \(0\le N_R\le c\). Equality is necessary and sufficient for
completion of this prefix. In that case the \(c\) lines supply exactly
\(2^c c!\) ordered completions. One direct extraction chooses \(c\)
coordinate positions that determine a vector in the rational nullspace
of \(R\). Fix the first selected sign positive, solve for each of the
\(2^{c-1}\) assignments on these positions, and keep the sign vectors.

## Choosing the deletion when \(m\) is squarefree

Fix a full matrix \(H\) and \(p\mid m\). Its \(p\)-rank is \(n/2\).
Orthogonality gives the upper bound. For the lower bound, the
\(p\)-adic valuation of \(\det H=\pm n^{n/2}\) is \(n/2\).
Each Smith factor divisible by \(p\) uses at least one of those powers.
The column space \(D\) of \(H\) over \(\mathbb F_p\) is consequently
self-dual under the dot product.
[Lee and Viola, Claims 3.3–3.5](https://toc.cs.uchicago.edu/articles/v013a016/v013a016.pdf#page=17)

For a set \(T\) of row indices put \(r_p(T)=\operatorname{rank}_p H_T\).
The dependencies on \(T\) belong to the subcode \(D^\perp[T]=D[T]\)
supported there. This subcode is totally isotropic in
\(\mathbb F_p^{T}\), so its dimension is at most \(|T|/2\) and
\(r_p(T)\ge |T|/2\). Moreover, whenever \(S\) is independent at \(p\),
we have \(D[S]=0\). Projection onto the complementary indices then
preserves the dimension of \(D\), giving \(r_p(S^c)=n/2\).

Build \(S\) one row at a time. At size \(t\), at most \(2t\) rows
lie in its span modulo any one \(p\), by the bound on \(r_p(T)\).
Each of these sets contains \(S\), so their union has at most
\((1+\omega(m))t\) members. While this is less than \(n\), a further row
can be chosen independently at every prime. A single prime permits any
basis of \(n/2\) rows. For two primes \(p,q\), the matroid intersection
theorem gives a common independent set of size
\(\min_T(r_p(T)+r_q(T^c))\), which is at least \(n/2\).
[Edmonds, *Matroid Intersection*](https://www.sciencedirect.com/science/article/pii/S0167506008708173)

## The exact criterion at repeated prime factors

Now allow any odd \(m>1\). On a deletion from a full matrix let \(h_i\),
\(i\in S\), be the missing rows after normalization. For \(x\in L_R\),
\(x\cdot h_i=-2\sum_{j:h_{ij}=-1}x_j\) is divisible by four. There
are \(2m\) summands of the same parity, whether \(x\) is even or odd.
Writing \(a_i=x\cdot h_i/4\), orthogonality gives \(mx=\sum_{i\in S}a_i h_i\).
If the \(h_i\) are independent modulo \(p\mid m\), reduction of this
identity gives \(p\mid a_i\) for every \(i\). Divide the identity by
\(p\) and repeat \(v_p(m)\) times. Independence at every such prime
therefore gives \(m\mid a_i\) and
\(L_R=\sum_{i\in S}\mathbb Z h_i\). Conversely, a nontrivial dependence
modulo \(p\) gives an integer vector \(p^{-1}\sum b_i h_i\) with some
\(p\nmid b_i\). Its coordinates all have the same parity because
\(p\) is odd and every entry of every \(h_i\) is odd. It belongs to
\(L_R\) and pairs to \(b_i/p\) with \(h_i\) under the scaled form.
Thus the scaled form on \(L_R\) is integral **exactly** on the deletions
independent at every \(p\mid m\).

For an input prefix, compute an integer basis of \(L_R\) by imposing
the nullspace and parity equations, then check whether every entry of
its ordinary Gram matrix is divisible by \(n\). If it is, the same
unit-shell count \(N_R\) above decides completion and supplies all
missing sign rows. This uses only the given rows. For \(m=p^a\), a
maximal independent deletion has precisely \(r=\operatorname{rank}_p H\)
rows, for every exponent \(a\ge1\). This is the largest deletion
of that particular matrix that passes the integrality test. The
criterion concerns recovering a full matrix, conditional on its existence.

There is a quantitative bound without knowing the matrix. The sums
of the rows in all \((p-1)\)-subsets are distinct modulo \(p\).
Otherwise their difference would have even entries divisible by the
odd prime \(p\), each of absolute value at most \(2(p-1)\). The
difference would be zero over the integers, contradicting real row
independence. All sums lie in a space of size \(p^r\), so
\[
                 r\ \ge\ \left\lceil\log_p\binom n{p-1}\right\rceil .
\]
In particular one can recover a set of at least \((1+o(1))p\) deleted
rows from every full matrix of order \(4p^2\) as the odd prime \(p\) grows.
For any \(m=p^a\), choose \(c=\lceil\log_p\binom n{p-1}\rceil\).
Weight each degree-\((n-c)\) sign prefix by the integrality test
and \(N_R=c\). Its coefficient at \(nI_{n-c}\) is positive exactly
when \(H(n)\) exists, both on the unrestricted source and on the
two curves. A full matrix has an independent deletion of that size,
which can be moved into the last \(c\) positions before dephasing.
Conversely a passing prefix gives the full matrix from its shell.

For several primes, put \(\delta_p=n/2-\operatorname{rank}_pH\).
If \(D\) is the column space modulo \(p\), then
\(D\subset D^\perp\) and \(D^\perp/D\) has dimension \(2\delta_p\).
For row indices \(T\), the dependency space \(W=D^\perp[T]\) in
\(\mathbb F_p^T\) has restricted bilinear form of rank at most
\(2\delta_p\), since the form factors through that quotient. Its
radical is contained in the orthogonal of \(W\) in \(\mathbb F_p^T\).
Thus \(2\dim W\le |T|+2\delta_p\), or
\(r_p(T)\ge |T|/2-\delta_p\). At a current common independent set
of size \(t\), the span at \(p\) therefore contains at most
\(2t+2\delta_p\) row indices. The union bound in the preceding section
gives a recoverable deletion of at least
\(\lceil(n-2\sum_{p\mid m}\delta_p)/(1+\omega(m))\rceil\) whenever
this bound is positive. For two primes the same matroid intersection
formula gives \(n/2-\delta_p-\delta_q\). In particular the half-order
conclusion extends to arbitrarily large prime powers, and products of
two prime powers, whenever every relevant field rank is \(n/2\).

## Why a linear rank bound fails already at \(4\cdot3^k\)

There are ordinary Hadamard matrices \(H_k\) of orders
\(n_k=4\cdot3^k\) with \(\operatorname{rank}_3 H_k=o(n_k)\).
Use the unreal tripling recurrence, starting with \(A_0=B_0=(1)\).
At each step put \(A'=B\otimes J_3\) and
\(B'=A\otimes I_3+B\otimes C\), where
\[
 C=\begin{pmatrix}0&1&-1\\-1&0&1\\1&-1&0\end{pmatrix}.
\]
The sign matrices satisfy \(AA^{\mathsf T}+3BB^{\mathsf T}=4\cdot3^k I\)
and \(AB^{\mathsf T}=BA^{\mathsf T}\), by the tripling identity.
Take any skew conference matrix \(S\) of order four. Then
\(H_k=A_k\otimes I_4+B_k\otimes S\) has sign entries and Gram
\(4\cdot3^k I\) because \(SS^{\mathsf T}=3I\) and
\(S^{\mathsf T}=-S\).
[Tripling identity and construction](../../search/docs/TRIPLED_UNREAL_SCALAR_ENDPOINTS.md) ·
[Compton, Craigen and de Launey, *Unreal BH(n,6)'s and Hadamard matrices*](https://doi.org/10.1007/s10623-015-0045-y)

Over \(\mathbb F_3\), \(C^2=J_3\ne0\) and \(C^3=0\). Its single
Jordan block identifies its action with multiplication by \(x\) on
\(\mathbb F_3[x]/(x^3)\). Thus \(A_k,B_k\) act by multiplication on
\(R_k=\mathbb F_3[x_1,\ldots,x_k]/(x_1^3,\ldots,x_k^3)\).
The recurrence for the polynomials reads \(A'=x_{k+1}^2 B\) and
\(B'=A+x_{k+1}B\). By induction their terms have total degree at
least \(k\) and \(k-1\), respectively. Hence \(H_k\) on four copies
of \(R_k\) raises degree by at least \(k-1\).

Split the domain at degree \(\lfloor k/2\rfloor\). Inputs above that
degree map into degrees at least \(\lfloor k/2\rfloor+k\).
Complementing each exponent \(e_i\) to \(2-e_i\) shows that both
the low-degree domain and the high-degree target have dimension at
most four times the number of monomials of degree \(\le\lceil k/2\rceil\).
Evaluating their generating polynomial at \(1/2\) bounds this number
by \(2^{\lceil k/2\rceil}(1+1/2+1/4)^k\). Consequently
\[
 \operatorname{rank}_3 H_k=O\!\left((7\sqrt2/4)^k\right)
       =o(3^k).
\]
No fixed positive fraction of the rows is guaranteed to be recoverable
by primewise independence, even for a single odd prime divisor.
Other tests may recover rows from these matrices.

The following exact replay checks the ordinary full Gram and computes
the field rank at orders \(4,12,36,108\). Their ranks are
\(4,6,14,30\), respectively.

```python
from sympy import GF, Matrix, eye, kronecker_product as kron, ones

C = Matrix([[0, 1, -1], [-1, 0, 1], [1, -1, 0]])
S = Matrix([[0, 1, 1, 1], [-1, 0, 1, -1], [-1, -1, 0, 1], [-1, 1, -1, 0]])
A = B = ones(1)
for rank in (4, 6, 14, 30):
    H = kron(A, eye(4)) + kron(B, S)
    assert set(H) == {-1, 1} and H * H.T == H.rows * eye(H.rows)
    assert H.to_DM().convert_to(GF(3)).rank() == rank
    A, B = kron(B, ones(3)), kron(A, eye(3)) + kron(B, C)
```

## A half-degree coefficient for prime \(m\)

Take \(c=n/2\). In the degree-\(c\) integral theta series, give a
prefix weight one if it has \(p\)-rank \(c\), has row Gram \(nI_c\),
and \(N_R=c\), with \(p=m\). Give all other prefixes weight zero.
The coefficient at \(nI_c\) counts passing source points. It is positive
if and only if \(H(n)\) exists for either the source containing every
ordered sign prefix or the two-curve source evaluated on the retained
rows. Indeed any full matrix has a passing deletion, and its rows can
be permuted before dephasing so the chosen rows occupy the retained
positions. Column signs preserve the test, as do independent row signs.
Conversely each passing prefix supplies a full matrix by the shell test.
[Integral theta coefficient](function_field_theta_kernel.md) ·
[Two-curve source](normalized_theta_kernels.md)

For the source with each ordered sign prefix counted once, write \(A\)
for this coefficient and \(h_n\) for the number of ordered, labeled full
Hadamard matrices. Then
\[
     \frac{2^c}{\binom{2c}{c}}h_n\ \le\ 2^c c! A\ \le\ h_n .
\]
In fact the row matroid modulo \(p\) has at least \(2^c\) bases. The
complement of any basis \(B\) is a basis by self-duality, and every
subset \(J\subseteq B\) extends to a basis using elements of \(B^c\).
Its intersection with \(B\) is exactly \(J\). Thus a uniform deletion
of \(c\) rows from any full matrix has probability at least the displayed
fraction of leaving a basis. Count full matrices by their first \(c\)
rows and use the exact multiplicity \(2^c c!\) of each passing prefix.
On the two curves the multiplicities depend on the labels. Proving that
a qualifying prefix occurs at an unsettled order remains the open step.

## Eight missing rows at every order \(4\bmod 8\)

Let \(n=4m\ge12\), with \(m\) odd, and let \(S\) consist of \(t=n-8\)
mutually orthogonal sign rows. **These rows complete to a Hadamard
matrix if and only if their componentwise product is nonconstant.**
When the product is constant, even a single further sign row is
impossible. This assertion covers odd \(m\) with repeated prime factors.

Negate columns to make one retained row positive. As \(t\) is even,
this preserves its column products. Any new perpendicular sign row
would have \(2m\) negative entries, meeting the negative set of each
other nonbase retained row in exactly \(m\) places. Modulo two, its
negative-set indicator therefore pairs to one with the sum of the
retained indicators, since \(t-1\) and \(m\) are odd. A constant
sum would instead pair to zero, by the even weight \(2m\).

For the converse, the prescribed half-rows \(S_i/2\) split off \(t\)
unit directions in a positive definite unimodular lattice \(M\) inside
\(D_n^+=D_n\cup(\tfrac12\mathbf1+D_n)\), with inner product
\(x\cdot y/m\). Here \(D_n\) consists of integer vectors of even
coordinate sum. The residual lattice \(K\) is odd precisely when the
column products are nonconstant. In general this gives a rational
completion with a controlled denominator. Here \(K\) has rank eight,
so the classification of unimodular lattices gives \(K\cong I_8\) in
the odd case. Each integral unit vector in its orthonormal basis has
ordinary squared norm \(m\), which is odd. It must lie in the half-integer
coset of \(D_n^+\). Since \(n/4=m\), every coordinate has absolute
value \(1/2\). Doubling the eight unit vectors completes the original
rows. Verheiden proved unconditional completion with seven missing rows.
[Prescribed half-rows and residual parity](partial_odd_frames.md#the-parity-test) ·
[Griess, rank-eight classification](https://sites.lsa.umich.edu/rlg/wp-content/uploads/sites/1335/2024/09/uniqe8.pdf) ·
[Verheiden, thesis](https://thesis.caltech.edu/2899/)

For an unrestricted sign source, give each \(t\)-row prefix weight one
when its product is nonconstant and zero otherwise. Its coefficient at
\(nI_t\) detects existence if the source contains every ordered prefix.
Every deletion from a full matrix passes the product test, since an
unused row is perpendicular to the retained rows. On the two curves
the weight is one automatically. For an isometry \(g\), the product
exponent of a nonempty proper even set \(T\) of rows is
\(g[\mathbf1_T]\) in \(\mathbf1^\perp/\langle\mathbf1\rangle\).
This is nonzero, so the product cannot be constant. Thus the unweighted
degree-\((n-8)\) coefficient on the two curves is positive exactly when
\(H(n)\) exists. [Two-curve source](normalized_theta_kernels.md)

## A projected lattice at every multiple of four

Let \(n=4m\), with \(m\) of either parity. Suppose \(R\) consists of
\(n-c\) orthogonal sign rows of length \(n\), where \(0<c<n\).
Factor the residual Gram matrix
\[
 K=nI-R^{\mathsf T}R=Y^{\mathsf T}Y,\qquad YY^{\mathsf T}=nI_c,
\]
and write \(y_j\) for the columns of \(Y\). Map the checkerboard
lattice \(D_n=\{z\in\mathbb Z^n:\sum_j z_j\text{ is even}\}\) into
the residual space by setting \(\Lambda=YD_n/2\). A *unit* is a
lattice vector of squared norm one.

Each unit \(u\) of \(\Lambda\) supplies the sign row
\((u\cdot y_j)_{j=1}^n\), perpendicular to \(R\). Distinct unit
lines give perpendicular rows. Every Hadamard completion of \(R\)
contains all these rows up to signs. Hence \(c\) unit lines give a
unique completion up to signs and order of the new rows. Finding at
least \(c-7\) unit lines suffices for existence by the seven-row
completion theorem. [Verheiden, *Arithmetical Properties of Combinatorial Matrices*](https://thesis.caltech.edu/2899/)

For the proof take \(z,z'\in D_n\) and put \(s=Rz/2,\ s'=Rz'/2\).
Both are integral since every entry of \(R\) is odd. For \(u=Yz/2\)
and \(v=Yz'/2\), the Gram identity gives
\[
 u\cdot v=m\,z\cdot z'-s\cdot s',\qquad
 u\cdot y_j=2m z_j-s\cdot R_{*j}.
\]
The first identity proves integrality. Since \(\|z\|^2\) is even
and \(s\cdot R_{*j}\equiv\|s\|^2\bmod2\), the second gives
\(u\cdot y_j\equiv\|u\|^2\bmod2\) for every \(j\). In lattice
terminology each \(y_j\) is characteristic, and \(y_j\in\Lambda\)
because \(2e_j\in D_n\). If \(u\) is a unit, all \(n\) pairings
are odd and their squares sum to \(n\|u\|^2=n\). Each pairing is
therefore a sign. The resulting row belongs to the nullspace of
\(R\), and nonparallel units are orthogonal by integrality. In a
sign completion one may take \(Y\) itself to be the missing sign
rows. Then \(\Lambda\subseteq\mathbb Z^c\), so a unit must be a
signed coordinate vector. This proves that its row is forced.

The test uses only the given rows. Under \(u\mapsto Y^{\mathsf T}u\),
the lattice becomes \(KD_n/2\subseteq\mathbb Z^n\) with inner product
scaled by \(1/n\). It has rank \(c\), so finite enumeration at squared
length \(n\) in an integer lattice basis finds its entire unit shell.
The column-pair test searches the generators \((\pm y_i\pm y_j)/2\).
Here arbitrary integer combinations are available. A prefix can still
admit a completion when this shell has fewer than \(c\) lines.
[Column-pair recovery](theta_prefix_completion.md)

## A unimodular lattice containing the projected columns

Let \(4\mid n\), let \(0<c<n\), and let \(R\) consist of \(n-c\)
mutually orthogonal sign rows of length \(n\). There is a positive
definite integral unimodular lattice \(M\) of rank \(c\) containing
vectors \(y_1,\ldots,y_n\) with Gram matrix \(nI-R^{\mathsf T}R\).
Every \(y_j\) is characteristic in \(M\), meaning that
\(u\cdot y_j\equiv u\cdot u\bmod 2\) for every \(u\in M\).
Each orthogonal family of unit vectors in \(M\) then gives a family
of sign rows that can all be appended to \(R\).

Verheiden connected rational completion with the representation of
integral quadratic forms of determinant one, and studied the
denominators of Hadamard completions in detail at deficiency twelve.
[Verheiden, 1979](https://doi.org/10.1016/0097-3165(79)90046-3) ·
[Verheiden, 1980](https://doi.org/10.1016/0097-3165(80)90028-X)

First choose the residual factor \(Y\) with rational entries.
Write \(n\) as a sum of four integer squares. Left multiplication by
the corresponding quaternion on four coordinates gives an integral
matrix with Gram \(nI_4\). Take \(n/4\) copies on the diagonal.
A rational orthogonal change of coordinates takes its first \(n-c\)
rows to the rows of \(R\) in order. Indeed, when the next two rows
differ, reflection perpendicular to their difference takes one to the
other and fixes all previously matched rows. The remaining rows form
\(Y\). In particular \(YY^{\mathsf T}=nI_c\) and \(RY^{\mathsf T}=0\).

Let \(y_j\) denote column \(j\) of \(Y\). These vectors have squared
length \(c\). The projected lattice \(\Lambda=YD_n/2\) above has
rank \(c\), contains every \(y_j\), and satisfies
\(y_i-y_j\in2\Lambda\). To see its integrality and the characteristic
condition directly, take \(u=Yz/2,\ v=Yz'/2\) with \(z,z'\in D_n\).
Set \(s=Rz/2,\ s'=Rz'/2\), both integral because the coordinate sums
of \(z,z'\) are even. For \(m=n/4\),
\[
 u\cdot v=m z\cdot z'-s\cdot s',\qquad
 u\cdot y_j=2m z_j-s\cdot R_{*j}.
\]
The squared norm of \(z\) is even. As \(R_{*j}\) consists of signs,
both \(u\cdot u\) and \(u\cdot y_j\) reduce modulo two to
\(\sum_i s_i\).

Choose a rational orthogonal map carrying \(y_1\) to
\((1,\ldots,1)\in\mathbb Q^c\), using the same reflection argument.
The inverse image \(U\) of \(\mathbb Z^c\) is unimodular and \(y_1\)
is characteristic in it. Write \(\Lambda^*\) for the dual lattice
and set
\[
                         M=\Lambda+(U\cap\Lambda^*).
\]
The two summands are integral and pair integrally with each other.
They are commensurable because they have full rank in \(\mathbb Q^c\).
For commensurable full lattices the dual of a sum is the intersection
of the duals, and taking duals again gives the corresponding identity
for an intersection. Therefore
\[
 M^*=\Lambda^*\cap(U+\Lambda)
     =(U\cap\Lambda^*)+\Lambda=M,
\]
where the second equality uses \(\Lambda\subseteq\Lambda^*\).
The congruence defining a characteristic vector holds for \(y_1\)
on each summand, hence on their sum. Since \(y_j-y_1\in2M\), it holds
for every \(y_j\). This proves the lattice assertion.

If \(u\in M\) has squared length one, all \(n\) entries of
\(Y^{\mathsf T}u\) are odd integers and the sum of their squares is
\(n\). They must all be signs. Also,
\((Y^{\mathsf T}u)\cdot(Y^{\mathsf T}v)=n(u\cdot v)\), so orthogonal
units give mutually orthogonal sign rows perpendicular to \(R\).

## Eight to eleven missing rows

At deficiency eight, the [odd-null-vector criterion](eight_row_completion.md)
removes the squared-norm condition in the earlier test below.

In ranks at most seven the only positive definite integral unimodular
lattice is the standard one. In rank eight the possibilities are
\(\mathbb Z^8\) and the even lattice \(E_8\). In ranks \(9\le c\le11\)
they are \(\mathbb Z^c\) and \(E_8\perp\mathbb Z^{c-8}\). These
classical classifications give the following consequences for every
\(4\mid n\) and \(0<c<n\). Write \(p_j=\prod_a R_{aj}\).
[Small-rank classification, p. 3](https://people.math.harvard.edu/~elkies/M272.19/sep04.pdf#page=3)

* At \(c\le7\), the \(c\) standard units give a full completion. Hall
  proved the assertion through four missing rows and Verheiden through
  seven. [Verheiden, Chapter IV, Theorem 4.5](https://thesis.caltech.edu/2899/01/Verheiden_ep_1978.pdf#page=25)
* At \(c=8\), a nonconstant \(p\) ensures a full completion. Choose
  columns \(i,j\) on which \(p\) differs. Their Hamming distance
  \(d_{ij}\) in \(R\) is odd. Since \(i\ne j\), their entry in the
  residual Gram matrix \(K\) is \(K_{ij}=-(n-c)+2d_{ij}\).
  Thus \((y_i-y_j)/2\in\Lambda\) has squared length
  \((c-K_{ij})/2=n/2-d_{ij}\), an odd integer. This rules out \(E_8\)
  for \(M\). The converse at \(n\equiv4\bmod8\) was proved above.
  At \(n=16\), retaining the eight rows \([H_8\ H_8]\) of the
  Sylvester matrix gives a constant row product and a full completion.
* At \(c=9,10,11\), either lattice has at least \(c-8\) perpendicular
  units. Hence \(R\) extends to \(n-8\) mutually orthogonal sign rows.
  A sign row perpendicular to the current rows can be found using only
  those rows. Take a rational basis of the nullspace and choose as
  many pivot coordinates as its dimension. Each assignment of signs
  on the pivot coordinates determines one vector in the nullspace.
  Check its other entries. Any passing choice can be used at these
  three ranks, since the same guarantee applies until eight rows
  are missing.

At \(c=8\) one can decide the constant-product case as well.
Write \(n=2^s b\) with \(b\) odd, and let \(L=\ker_{\mathbb Z}R\).
The prefix completes if and only if there is an \(x\in L\) satisfying
\[
  x_j\equiv1\bmod2\quad(1\le j\le n),\qquad
  x\cdot x\equiv n\pmod{2^{s+1}}.
\]
Any missing sign row gives such an \(x\). Conversely take
\(v=bYx/n\in\mathbb Q^8\). Since \(Rx=0\),
\(Y^{\mathsf T}Yx=nx\). Thus \(v\cdot y_j=bx_j\) is odd, and
\(v\cdot v=b(x\cdot x)/2^s\) is an odd integer. For \(z\in D_n\),
\(v\cdot(Yz/2)=b(x\cdot z)/2\) is integral. This makes
\(\Lambda'=\Lambda+\mathbb Z v\) an odd integral lattice, with \(y_1\)
characteristic on \(\Lambda'\). Apply the preceding construction of
\(M\) to \(\Lambda'\) with the same reference lattice \(U\). The
resulting \(M\) is odd of rank eight, so its units give a full
completion.

One can test the congruences on \(L/2^sL\) using an integer kernel
basis. Changing \(x\) by \(2^s z\) with \(z\in L\) preserves parity
and the squared norm modulo \(2^{s+1}\). Taking residue classes of
this exact kernel ensures that the vectors tested lift to solutions
of \(Rx=0\). At \(s=2\) the norm congruence holds for every odd vector
since every odd square is one modulo eight.

At \(c=9\) a prefix that fails to complete has exactly one possible
next row up to sign, namely \(p\). Indeed, at least one eligible sign
row \(x\) exists. If \(x\ne\pm p\), the product of the rows after
appending \(x\) is nonconstant, so the eight-row criterion finishes
the matrix. Conversely a full completion supplies nine distinct
eligible lines, one for each missing row. Thus two eligible lines
already guarantee completion. So does \(Rp^{\mathsf T}\ne0\), with
\(p\) viewed here as a row.

At \(c=10\) a full completion exists if \(\sum_j p_j\ne0\). It also
exists if both signs occur in \(p\) and the restriction of \(R\) to
either sign class has full column rank. Indeed, suppose a completion
fails and choose any eligible row \(x\). The nine-row result forces
the coordinatewise product \(px\) to be eligible after \(x\). Then
\(x\cdot(px)=\sum_jp_j=0\). Both \(x\) and \(px\) are perpendicular
to \(R\), so their sum and difference give nonzero null vectors on
the two sign classes. Both restricted matrices must lose column rank.

The obstruction at eight missing rows persists as \(n\) grows.
Juxtapose three copies of \(H_4\). A sign row perpendicular to the
result would have to sum to zero separately on all four triples of
identical columns, which is impossible. Given a maximal partial
matrix \(A\) of width \(n\) and a full Hadamard matrix \(H\) of that
order, stack \([H\ H]\) above \([A\ {-A}]\). The retained rows are
orthogonal, and a further sign row would have to be \((v,-v)\) with
\(Av^{\mathsf T}=0\). Start with the order-twelve example and the
Paley matrix \(H_{12}\), then double the full matrix at each step.
This gives maximal partial matrices with eight missing rows at every
order \(12\cdot2^a\), \(a\ge0\).

The guarantee of \(c-8\) new rows for \(9\le c\le11\) is sharp at
arbitrarily large orders. In the doubling construction omit one top
row \((h,h)\). If \((x,y)\) is an eligible sign row, then \(x+y\) is a
multiple of \(h\), by orthogonality to the remaining top rows. This
multiple is \(0\) or \(\pm2\), since its entries belong to
\(\{0,\pm2\}\). In the second case \((x,y)=\pm(h,h)\). In the first
case \((x,y)=(x,-x)\) with \(Ax^{\mathsf T}=0\). Thus omitting that
one top row adds precisely one eligible line and raises the deficiency
by one. All lifted eligible lines are perpendicular to \((h,h)\).
Starting with the maximal \(4\)-by-\(12\) array and iterating gives,
for each fixed \(c\ge8\), a prefix with precisely \(c-8\) eligible
lines, all mutually perpendicular. Further doublings with every top
row present preserve these properties and the deficiency. Even after
all \(c-8\) rows have been appended the matrix still lacks eight rows.
The completion tests require a prescribed orthogonal prefix of the
stated length. Constructing such a prefix at every sufficiently large
order remains open.

## How many different residual column directions force completion?

Let \(R\) have \(n-c>0\) mutually orthogonal sign rows of width \(n\),
where \(4\mid n\) and \(c>0\). Count the lines through the residual
columns \(y_j\), and call this count \(b\). It uses only the integer
Gram matrix \(K=nI-R^{\mathsf T}R\). Two indices have the same line
exactly when \(|K_{ij}|=c\). Put \(M=2^{c-1}\), the number of sign
columns of height \(c\) up to negation.

* For \(8\le c\le15\), more than \(15M/16\) residual lines guarantee
  a full completion. In particular, 121 lines suffice at \(c=8\).
* For \(16\le c\le22\), more than \(199M/200\) lines suffice.
* At \(c=23\), more than \(319M/320\) lines suffice.

For a given full Hadamard matrix, a uniform deletion of \(c\) rows
passes the corresponding test with probability at least
\(1-C(M-1)/n\), where \(C=15,199,319\), respectively. Thus for fixed \(c\) in these ranges
and large \(n\), existence is equivalent to existence of an orthogonal
prefix passing the indicated test. An actual completion can be recovered
by enumerating sign choices on \(c\) nullspace pivots, then selecting
\(c\) mutually perpendicular eligible lines.

For the diversity bounds, use the unimodular lattice containing all
the \(y_j\) as characteristic vectors. Split off its unit lines, writing
it as \(\mathbb Z^{c-d}\perp L\), where \(L\) has no units. Each unit
pairs to a sign with every \(y_j\), since these pairings are odd and
their squares sum to \(n\). If \(d=0\) the units complete \(R\).
Otherwise \(d\ge8\), and the projections of the \(y_j\) into \(L\)
are characteristic of squared norm \(d\). If \(A_d\) counts that shell,
then \(b/M\le A_d/2^d\).

Here the needed shell counts follow from two terms of Elkies's shadow
formula. Write \(q=e^{\pi i t}\),
\(T=2q^{1/4}(1+q^2+O(q^6))\) for the shadow series of \(\mathbb Z\),
and \(E=1+240q^2+2160q^4+O(q^6)\) for the theta series of \(E_8\).
For \(8\le d\le15\), the shadow series is
\((1-d/8)T^d+(d/8)T^{d-8}E\). The coefficient of \(q^{d/4}\) is
\[
 A_d=2^d\left(1-\frac{d(24-d)}{2048}\right)\le(15/16)2^d.
\]
For \(16\le d\le23\), the theta polynomial has degree at most two in
\(E\), so its ordinary coefficients at \(1,q,q^2\) determine it.
Transforming to the shadow adds the term
\((N_2-2d(23-d))T^{d-16}(T^8-E)^2/256\), where \(N_2\) counts the
roots of \(L\). Its addition to \(A_d/2^d\) is
\[
 \frac{N_2-2d(23-d)}{2^{24}}
 \left(\binom{d-16}{2}-32(d-16)+480\right).
\]
Indeed \((T^8-E)^2=1-32q^2+480q^4+O(q^6)\). The roots of an integral
lattice have simply laced components. A component of type \(A_r\) or
\(D_r\) has \(r(r+1)\) or \(2r(r-1)\) roots, and one of type
\(E_6,E_7,E_8\) has 72, 126 or 240. Thus \(N_2\le2d(d-1)\)
for \(d\ge16\), by bounding the number per dimension in each component
by \(2(d-1)\). Substituting this bound at \(d=16,\ldots,22\)
gives \(1-A_d/2^d\ge5863/1048576>1/200\).
[Elkies, equations (5)–(9)](https://arxiv.org/pdf/math/9906086#page=2)

At \(d=23\), Conway and Sloane's classification gives \(N_2\le480\).
The same formula gives \(1-A_{23}/2^{23}\ge1733/524288>1/320\).
The shell bound itself stops working at the next dimension. In the
even unimodular lattice \(D_{24}^+\), characteristic vectors of squared
norm 24 are twice lattice vectors of squared norm six. Their number is
\(2^6\binom{24}{6}+8\cdot24\binom{23}{2}+2^{23}=17\,051\,328>2^{24}\).
The integer vectors have six unit entries or absolute entries \(2,1,1\);
the half-integer vectors have all entries of absolute value \(1/2\)
with an even number of minus signs. This obstruction concerns the size
of the whole shell. A given prefix may use far fewer directions.
[Conway and Sloane, Theorem 1 and Table 1, pp. 221–222](https://neilsloane.com/doc/Me102.pdf#page=3)

For the deletion estimate, let \(N_v\) count the deleted sign columns
in projective class \(v\). Distinct columns of the full matrix agree
in \(n/2\) positions. Their restrictions coincide up to sign with
probability \(2\binom{n/2}{c}/\binom nc\le1/M\). Consequently
\(\mathbb E(\sum_v N_v^2-n^2/M)\le n(1-1/M)\). If
\(b\le(1-\delta)M\), Cauchy–Schwarz makes the expression in parentheses
at least \(\delta n^2/((1-\delta)M)\). Markov's inequality gives the
claimed bounds. This sampling begins with a full matrix.

### Recovering a logarithmic number of missing rows from column pairs

There is also a test using only pairs of columns, at every deficiency
\(3\le c<n\). For \(i\ne j\) and \(\sigma\in\{1,-1\}\) with
\(\sigma K_{ij}=c-2\), collect the line of the integer vector
\[
                  w_{ij}=\tfrac12(K_{*i}-\sigma K_{*j}).
\]
If the list contains \(c\) different lines, appending one vector
from each completes the matrix. Every completion must contain those
lines, so only their signs and order are free.

Indeed \(K^2=nK\) gives \(\|w_{ij}\|^2=n\), and \(RK=0\).
The columns \(R_{*i},\sigma R_{*j}\) differ in
\((n-c+\sigma K_{ij})/2=n/2-1\) positions. This is odd, so
every entry of \(R^{\mathsf T}(R_{*i}-\sigma R_{*j})/2\) is odd.
The diagonal contribution from \(nI/2\) is even. Thus all \(n\)
entries of \(w_{ij}\) are odd, and their squared sum forces each
to be a sign. For any two such vectors their inner product divided
by \(n\) is integral by the projected lattice identity above, applied
to \(e_i-\sigma e_j\). Cauchy–Schwarz now makes distinct lines
perpendicular. In a full completion with missing block \(Y\),
\(K=Y^{\mathsf T}Y\) and the sign columns \(Y_{*i},\sigma Y_{*j}\)
differ in exactly one coordinate. The formula for \(w_{ij}\)
extracts precisely that missing row, up to sign.

For *every* full Hadamard matrix, deleting \(c\) uniformly random
rows passes this test with probability at least
\[
                         1-\frac{2^{c-1}-1}{n}.
\]
To see this, write \(M=2^{c-1}\). The preceding collision estimate
with \(\delta=1/2\) bounds the probability of seeing at most \(M/2\)
projective sign patterns by \((M-1)/n\). Flipping a specified
coordinate pairs up all \(M\) patterns without fixed points. More
than \(M/2\) occupied patterns therefore give two occupied partners
for every coordinate. Each partner pair supplies its corresponding
missing row. In particular, at \(c=\lfloor\log_2 n\rfloor+1\) the
bound is strictly positive. Existence at order \(n\) is equivalent
to finding just one orthogonal prefix of that deficiency which
passes the pair test. For \(2^c=o(n)\) almost every deletion works.
The probability is conditional on starting from a full matrix.

If \(P_c(n)\) counts ordered, labelled prefixes passing the test
and \(N(n)\) counts all labelled Hadamard matrices, then
\[
 \left(1-\frac{2^{c-1}-1}{n}\right)N(n)
        \ \le\ 2^c c!\,P_c(n)\ \le\ N(n).
\]
For a qualifying prefix there are exactly \(2^c c!\) ways to fill
the ordered missing rows. Permuting the rows of a complete matrix
uniformly gives the deletion probability above.

The logarithmic cutoff is sharp for this test. In a Sylvester
matrix of order \(n=2^d\), a column is the character
\((-1)^{x\cdot y}\) at the row label \(x\). On any \(c\) deleted
rows, the binary column patterns form a subspace of dimension at
most \(d\). Allowing column negation adjoins the all-one vector.
To recover row \(i\) by the test, the resulting subspace must contain
the \(i\)-th coordinate vector. Recovering every row therefore
requires \(c\le d+1\).

### Two rounds when four columns have small correlation

Suppose a full Hadamard matrix of order \(n\) satisfies
\[
  \max_{i,j,k,l\ {\rm distinct}}
    n^{-1}\left|\sum_x H_{xi}H_{xj}H_{xk}H_{xl}\right|
       \le\mu_0=\sqrt2-1.
\]
Delete \(c\le2\log_2 n-\omega(1)\) uniformly random rows. With
probability tending to one, the column-pair test recovers all of
them in at most two rounds. In a round append every distinct line
the test finds and recompute \(K\). For \(c=2\) use both signs at
a zero inner product, and for \(c=1\) take any column of \(K\).
The separate [Schur-independence algorithm](theta_schur_completion.md)
uses more of the Gram matrix and can handle larger deletions.

Mark a deleted row \(r\). For a column pair \(e=\{i,j\}\), write
\(v_e=H_{*i}\circ H_{*j}\). Exactly \(n/2\) row positions have
\(v_e(x)=-v_e(r)\). If all \(k=c-1\) other deleted rows belong
to this set \(G_e\), the pair recovers \(r\). The number \(X_r\)
of such pairs has mean \(\binom n2p_1\asymp n^22^{-c}\), where
\(p_1=(n/2)_k/(n-1)_k\) and \((a)_k\) denotes a falling factorial.

Put \(\rho_{ef}=v_e^{\mathsf T}v_f/n\) and
\(u_{ef}=v_e(r)v_f(r)\rho_{ef}\). For \(f\ne e\), we have
\(|u_{ef}|\le\mu_0\), including zero when the pairs share a column.
The matrix \(V\) of the \(v_e\) has \(VV^{\mathsf T}=(n^2I-nJ)/2\):
off the diagonal its entries are
\(((H_{x*}H_{y*}^{\mathsf T})^2-n)/2\).
Since \(v_e\) sums to zero, for each \(e,r\),
\(\sum_f u_{ef}=\sum_f u_{ef}^2=n/2\), including \(u_{ee}=1\).
The proportion of rows in \(G_e\cap G_f\) is \((1+u_{ef})/4\).
For \(k=O(\log n)\) the joint probability divided by \(p_1^2\)
is at most \((1+O(k^2/n))(1+u_{ef})^k\). For \(|u|\le\mu_0\)
the binomial expansion gives
\((1+u)^k\le 1+ku+\mu_0^{-2}(1+\mu_0)^ku^2\).
Averaging this inequality over \(f\ne e\) and putting the diagonal
term back in the second moment yields
\[
 \Pr(X_r=0)\le\frac{\operatorname{Var}X_r}{(\mathbb E X_r)^2}
       \ll\frac{2^c}{n^2}+\frac{k^2+2^{k/2}}n=o(1).
\]
Uniformly in \(r\), the expected fraction missed in the first
round thus tends to zero.

The set left by the first round depends on its outcome. Consider
all subsets of at most \(c/32\) positions in the original deletion.
Each specified \(j\)-subset selects uniform rows. The preceding
one-round bound and a union bound show that the probability of
*any* such subset failing on its own is at most
\[
 \frac1n\sum_{j\le c/32}\binom cj 2^j
 \le n^{-1+2H_2(1/32)+2/32+o(1)}=o(1),
\]
where \(H_2(t)=-t\log_2t-(1-t)\log_2(1-t)\).
Markov's inequality puts the actual remaining set in this range
with probability \(1-o(1)\). Each row already recovered is correct
up to sign, so the next residual Gram is exactly the one for that
subset. Conversely, at \(c\ge(2+\epsilon)\log_2 n\) for fixed
\(\epsilon>0\), the expected number of first-round witnesses is
\(O(cn^22^{-c})=o(1)\) for every full matrix, since
\(p_1\le e\,2^{-(c-1)}\). This establishes the leading threshold
for the pair algorithm.

The hypothesis holds for all sufficiently large Paley matrices of
order \(q+1\) with \(q\equiv3\bmod4\) an odd prime power. Use the
all-one border and block \(\chi(x-a)-[x=a]\). With one border
column, Hasse's bound for the squarefree cubic character sum gives
an absolute bound \(2\sqrt q+4\), including the border and the three
diagonal corrections. With four finite labels single out \(d\) and
put \(t=1/(x-d)\). The quartic character away from \(d\) equals
the character of the squarefree cubic \(\prod_{a\ne d}(1+(d-a)t)\)
over the other three labels. The omitted \(t=0\) term cancels the
border contribution. At most four diagonal corrections remain,
giving the same bound.
[Hasse's theorem](https://ocw.mit.edu/courses/18-783-elliptic-curves-spring-2021/5e4e3bd15c9a81db2ac186628da095bf_MIT18_783S21_notes7.pdf#page=2)

### Which rows can be replaced after a failed completion?

Suppose \(c=8\) and \(R\) does not complete. It admits no further sign
row, by Verheiden's seven-row theorem. The preceding rank-eight lattice
must be \(E_8\); its characteristic vectors of squared norm eight
are twice its 240 roots. In particular \(b\le120\).
Orient all columns consistently within each residual line. Let \(V\)
be the \(b\)-dimensional space of vectors constant on each oriented
class. It contains \(\ker R\), of dimension eight.

Only the retained rows in \(V\), at most \(b-8\le112\) of them,
can be replaced by a different sign line while keeping all other
rows fixed. To prove this, delete a row \(h\). Any eligible sign row
is \(s=\alpha h+w\), with \(w\in\ker R\) and \(|\alpha|\le1\).
If \(s\ne\pm h\), then \(0<|\alpha|<1\). Two coordinates of \(h\)
that differ on the same oriented class would make the corresponding
difference in \(s\) equal to \(\pm2\alpha\), impossible for signs.
Thus \(h\in V\). All candidate rows are orthogonal to \(\ker R\),
giving the dimension bound.

This yields an exact one-row repair algorithm. Compute the classes
and their orientations from the signs of \(K_{ij}\) against one
representative per class. For each retained row constant on those
oriented classes, remove it and enumerate sign assignments on nine
independent nullspace coordinates. The original \(h\) supplies one
eligible line. A second line guarantees a full completion of this
reduced prefix by the [nine-row criterion](#eight-to-eleven-missing-rows).
Concretely, append an eligible line different from the product of the
retained rows up to sign. The resulting eight-row prefix has nonconstant
product and completes. If none of the deletions yields a second line,
every full matrix differs from the original prefix in at least two
retained lines.

More generally, take any maximal proper prefix, at any deficiency
\(c\), and release \(1\le k\le n-c\) uniformly chosen retained rows.
With probability at least \(1-b(2^k-1)/n\), its only eligible sign
lines are the \(k\) released lines. To see this, take a largest
oriented residual class, of size \(L\ge n/b\). Any two distinct
retained columns in that class have inner product \(-c\), so they
agree on at most half of the retained rows. Their \(k\)-bit patterns
coincide with probability at most \(2^{-k}\) under sampling without
replacement. Applying the preceding collision estimate to these \(L\)
columns and \(2^k\) ordinary patterns bounds the probability that at
most half the patterns appear by \((2^k-1)/L\).

If more than half appear, then for each of the \(k\) coordinates two
patterns differ only in that coordinate. Decompose an eligible sign
row as \(\sum_i\alpha_i h_i+w\), where the \(h_i\) are the released
rows, \(w\in\ker R\), and \(\sum_i\alpha_i^2\le1\). The two columns
for coordinate \(i\) have the same \(w\) value, so their difference
forces \(\alpha_i\in\{0,\pm1\}\). Maximality excludes all coefficients
zero, and a unit coefficient forces the sign line to be \(h_i\).
At deficiency eight the escape probability is therefore at most
\(120(2^k-1)/n\), even for growing \(k\).

For any \(c\), one can use \(b\le\binom{2c-2}{c-1}\). Choose a
representative \(v_i\) of each residual line. Different lines have
inner products in \(\{-c+2,-c+4,\ldots,c-2\}\), by the parity and size
of the entries of \(K\). For each \(i\), the product of
\(v_i\cdot x-s\) over these \(c-1\) possible values \(s\) vanishes at
every other representative and is nonzero at \(v_i\). Its monomials
have degrees congruent to \(c-1\) modulo two. Multiplying each
homogeneous term by the appropriate power of \(\|x\|^2/c\) makes
the polynomial homogeneous of degree \(c-1\) without changing its
values on this sphere. The \(b\) resulting polynomials are independent,
giving the dimension bound. In particular a random release from any
maximal prefix has escape probability tending to zero whenever
\(k+2c\le(1-\varepsilon)\log_2 n\) for fixed \(\varepsilon>0\).

## Rational completion at a prescribed prime

Let \(4\mid n\), fix an odd prime \(\ell\), and prescribe \(n-c\)
mutually orthogonal sign rows \(R\) of width \(n\), with \(1\le c\le n\).
Write \(n=2^s b\), with \(b\) odd. The following are equivalent.

1. There is an \(n\)-square matrix \(A\) over \(\mathbb Z[1/\ell]\)
   whose first \(n-c\) rows are \(R\), with every entry congruent to
   one modulo two and \(AA^{\mathsf T}=nI\).
2. The exact integer kernel of \(R\) contains a vector \(x\) with
   all coordinates odd and \(x\cdot x\equiv n\bmod 2^{s+1}\).

As above, the second condition can be tested on
\(\ker_{\mathbb Z}R/2^s\ker_{\mathbb Z}R\). In particular it is
independent of \(\ell\), even when \(\ell\mid n\). The empty prefix
\(c=n\) passes with \(x=(1,\ldots,1)\). When \(c=0\), the prescribed
square is already Hadamard.

For necessity, multiply one new row by \(\ell^e\) to clear its
denominators. The resulting \(x\) is odd in every coordinate and
\(x\cdot x=n\ell^{2e}\equiv n\bmod 2^{s+1}\).

Conversely, \(v=bYx/n\) gives an odd integral lattice
\(\Lambda+\mathbb Zv\) on which the \(y_j\) are characteristic, by
the computation at deficiency eight. That computation used only the
norm congruence and \(Rx=0\). The same gluing therefore supplies an
odd unimodular lattice \(M\) of rank \(c\) on which all \(y_j\) are
characteristic. With an empty prefix the quaternion block matrix
itself supplies \(Y\), and the same construction applies.

If \(M\) is standard, use its integral orthonormal basis. Otherwise
its rank is at least nine. Chenevier's Theorem B implies that for
every sufficiently large odd \(d\), \(M\) has a cyclic \(d\)-neighbor
\(N\) isometric to \(\mathbb Z^c\). Indeed the proportion of such
neighbors tends to the positive mass of the standard class divided
by the mass of the odd unimodular genus. Take \(d=\ell^e\) with \(e\)
sufficiently large for this fixed \(M\). Then \(N/(M\cap N)\) is
cyclic of order \(d\). In the standard case take \(N=M,\ d=1\).
[Chenevier, *Unimodular Hunting*, §1.2 and Theorem B](https://arxiv.org/pdf/2410.18788#page=3)

Choose an orthonormal basis \(u_1,\ldots,u_c\) of \(N\).
The vectors \(d u_i\) belong to \(M\) and have odd squared norm
\(d^2\), so their pairings with every \(y_j\) are odd integers. Append the rows
\((u_i\cdot y_j)_{j=1}^n\) to \(R\). Their Gram matrix is \(nI_c\)
because \(YY^{\mathsf T}=nI_c\), and \(RY^{\mathsf T}=0\) gives
orthogonality to the prescribed rows. This proves sufficiency. The
fractional parts of the new rows also generate a cyclic group in
\((\mathbb Q/\mathbb Z)^n\). Indeed the homomorphism
\(u\mapsto(u\cdot y_j\bmod\mathbb Z)_{j=1}^n\) on \(N\) vanishes on
\(M\cap N\), so its image is a quotient of \(N/(M\cap N)\).

Two direct sufficient conditions are \(8\nmid c\) and a nonconstant
coordinatewise product of the prescribed rows. Under the first
condition the original unimodular lattice containing \(\Lambda\)
must be odd, since a positive definite even unimodular lattice has
rank divisible by eight. Under the second, two columns of \(R\)
have odd Hamming distance \(d_{ij}\). Their projected half-difference
\((y_i-y_j)/2\) has odd squared length \(n/2-d_{ij}\), which again
makes the original lattice odd. In either case the neighbor argument
applies directly. In particular, dropping any one prescribed row
when \(8\mid c\) gives the first condition at deficiency \(c+1\).
[Rank restriction for even unimodular lattices, p. 3](https://people.math.harvard.edu/~elkies/M272.19/sep04.pdf#page=3)

At \(c=8\) the odd unimodular lattice is already \(\mathbb Z^8\).
Its eight integral basis vectors give eight sign rows, since each
row consists of \(n\) odd integers with squared lengths summing to
\(n\). At \(c=9\) the examples in the preceding section pass the
rational test yet can have only one eligible sign line.

## Choosing the deletion when the squarefree quotient is even

Suppose a full Hadamard matrix of order \(n=4m\) is given, with
\(m>1\) squarefree. The projected lattice recovers a deletion of at
least \(\lceil n/(1+\omega(m))\rceil\) rows. For one or two prime
divisors of \(m\), it recovers \(n/2\) deleted rows. This includes
the prime 2 among the divisors of \(m\).

Normalize the first column of the full matrix to ones. On a set \(I\)
of \(c<n\) candidate rows let \(B_I\) be the binary array marking
their minus signs, and let \(A_I=[\,\mathbf1\mid B_I\,]\). In the
coordinates of the missing sign rows, \(\Lambda\) is precisely the
integer column span of \(A_I\). Indeed, \(D_n\) is generated by
\(2e_1\) and the \(e_j-e_1\) for \(j>1\). Their images are the
all-one column and the negatives of the columns of \(B_I\).
Changing column signs to make a retained row positive preserves this
span and the ranks of \(A_I\) at every prime, since complementing a
binary column replaces it by \(\mathbf1\) minus that column. One
can then assume that each missing row is balanced and any two differ
in \(2m\) positions. Thus
\[
                         B_I B_I^{\mathsf T}=m(I_c+J_c).
\]
Subtracting \(m\mathbf1\) from each column of this product puts
\(m\mathbb Z^c\) in \(\Lambda\). Hence the lattice equals
\(\mathbb Z^c\) exactly when \(A_I\) has full row rank at each
prime dividing \(m\). On such a deletion its units recover every
missing row. This rank equivalence also holds if \(m\) has repeated
prime factors.

For squarefree \(m\) and any \(p\mid m\), we claim
\(\operatorname{rank}_p A_I\ge |I|/2\). Lift two dependencies
\(u,v\in\ker_{\mathbb F_p} A_I^{\mathsf T}\) to integer vectors.
Their coordinate sums vanish modulo \(p\), as do \(B_I^{\mathsf T}u\)
and \(B_I^{\mathsf T}v\). Taking the inner product of the last two
vectors gives
\[
             p^2\mid m\bigl(u\cdot v+(\textstyle\sum u)(\sum v)\bigr).
\]
Since \(p\) divides \(m\) exactly once, \(u\cdot v=0\bmod p\).
The dependency space lies in its orthogonal complement in
\(\mathbb F_p^I\), so its dimension is at most \(|I|/2\). The
dot product is nondegenerate also at \(p=2\). The full set of
\(n\) row labels has rank at least \(n/2\) by applying the bound
to \(n-1\) labels and rounding up.

Starting with \(r\) labels independent at every \(p\mid m\), at
most \(2r\) labels belong to their span at any one prime. These
sets all contain the selected labels, so their union has size at
most \((1+\omega(m))r\). This proves the greedy bound. For one
prime take \(n/2\) independent labels. For two primes use matroid
intersection as above, since the sum of their ranks on complementary
sets is at least \(n/2\). These conclusions concern recoverable
deletions from a full matrix.

## Testing the orthogonal tails of the grouped frames

The one-sided grouped construction at the density-one orders gives
\(n-w\) prescribed orthogonal sign rows \(R\), with
\(w=M+k,\ k=\ell d\) and \(k/M\to0\). Their final \(M\) columns
have Gram \((n-w)I_M\). Thus the corresponding columns \(y_j\)
of the residual factor are orthogonal of squared length \(w\).
The construction also supplies a \(w\)-by-\(M\) sign matrix \(T\)
with \(T^{\mathsf T}T=wI_M\). In this section \(c=w\).
[Compatible tail frame](scalar_group_compatible_tail.md) ·
[One-sided frame](scalar_group_one_wing.md)

Let \(V\) be the span of the \(M\) residual tail columns. For a row
\(t\) of \(T\), solve the integer equations in \(\Lambda\) prescribing
the pairings \(u\cdot y_j=t_j\) on these columns. If a solution
exists, all such \(u\) have the same projection on \(V\), namely
\(\sum_j t_j y_j/w\), of squared norm \(M/w\). Their projections
on \(V^\perp\) form a translate of the rank-\(k\) lattice
\(\Lambda\cap V^\perp\). Indeed the \(M\) pairing functionals are
independent and integer-valued on \(\Lambda\).

One can test nonemptiness on the group labels before computing a
closest vector. In the notation of the one-sided frame let \(B_R\)
be the retained rows of the action on group constants, \(P\) the
matrix that repeats each group coordinate, and \(H\) the order-\(M\)
Hadamard matrix used in the prescribed tails. The tail rows of
\(K\) are \([\, -H^{\mathsf T}B_RP^{\mathsf T}\mid wI_M\,]\).
Thus a fiber is nonempty precisely when integer vectors
\(a\in\mathbb Z^G,\ b\in\mathbb Z^M\) solve
\[
 w b-H^{\mathsf T}B_R a=2t,\qquad \sum_i a_i+\sum_j b_j\equiv0\pmod2 .
\]
Here \(a\) records the group sums of the physical coordinates of
\(z\in D_n\); every integer vector of group sums can be realized.
This is a linear integer system, including the parity equation by
introducing one further integer unknown.

Every \(u\) in that fiber has positive odd squared norm because
its tail pairings are odd and its tail projection is nonzero.
Consequently the squared lengths in the translated lattice belong to
\[
                     k/w+2\mathbb Z_{\ge0}.
\]
A vector of squared length strictly below \(2+k/w\) therefore has
squared length \(k/w\). It lifts to a unit, giving an exact new sign
row with the prescribed tail. This test involves a closest-vector
problem of dimension \(k\). It permits any method of producing the
short vector.

For \(M>k\) distinct rows of \(T\) differ even up to sign. In fact
\(I-TT^{\mathsf T}/w\) is a projector with diagonal \(k/w\), so the
inner product of distinct rows has magnitude at most \(k<M\).
Successful tests on \(w-7\) tails thus give distinct forced rows
and suffice for a Hadamard completion. If all the integer fibers are
nonempty and the sum of their minimum squared lengths in \(V^\perp\)
is less than \(k+16\), at most seven can miss the minimum \(k/w\).
The compatible tail frame and the lower bound on the original
contrast-lattice minimum are both available at density one. Whether
these fibers meet the displayed threshold often enough is open.
Fixing the two maximal grouped wings together already prevents a
sign completion. [Known contrast-lattice bound](scalar_group_deletions.md) ·
[Two-sided obstruction](scalar_group_wings.md)

## When the prime factors of the order force eligible rows to be perpendicular

Let \(n=4m\) and let \(R\) consist of \(n-c>0\) perpendicular sign rows.
Call a sign row *eligible* if it is perpendicular to \(R\), and identify
each eligible row with its negative. Put
\[
                         B_c=\frac{c^{c/2}}{2^{c-1}}.
\]
If every prime factor of \(m\) exceeds \(B_c\), any two distinct eligible
lines are perpendicular. Consequently **\(c-7\) distinct eligible lines
suffice for completion** when \(c\ge8\). If a completion exists, its
\(c\) missing lines are precisely all the eligible lines, so they are
unique. These conclusions apply to every prescribed prefix of the stated
size. For example, at \(n=4p\) with \(p\) prime, they apply uniformly for
\[
                c\le (2-\epsilon)\,\frac{\log p}{\log\log p}
\]
for each fixed \(0<\epsilon<2\) and all sufficiently large \(p\). Indeed
\(\log B_c=(c/2)\log c-(c-1)\log2<\log p\) in that range.
The criterion requires the stated supply of eligible rows. It gives
no lower bound on their number for an arbitrary prefix.

**The denominator of an inner product.** Negate columns to make one
retained row all plus. As above, factor
\(K=nI-R^{\mathsf T}R=Y^{\mathsf T}Y\) with \(YY^{\mathsf T}=nI_c\),
and let \(y_j\) be the columns of \(Y\). Thus \(Y\mathbf1=0\).
For an eligible row \(x\), written as a column, set \(u_x=Yx/n\).
Since \(Kx=nx\),
\[
 \|u_x\|=1,\qquad Y^{\mathsf T}u_x=x,\qquad
             u_x\cdot u_z=\frac{x\cdot z}{n}.
\]
For any set \(I\) of \(c\) columns with \(\det K_{II}>0\), this also
gives the exact pivot formula
\[
             \frac{x\cdot z}{n}=x_I^{\mathsf T}K_{II}^{-1}z_I ,
\]
because \(Y_{:,I}\) is square and invertible. Consequently the
denominator divides each such \(\det K_{II}\). It also divides \(m\):
the two sign words are balanced and their inner product is divisible
by four.

The lattice \(\Lambda=YD_n/2\) above gives a smaller bound. It is
integral and lies in the integral unimodular lattice \(M\) constructed
in this note. Its covolume \(b=[M:\Lambda]\) is therefore a positive
integer. For a pivot set \(I=\{i_1,\ldots,i_c\}\), the independent
vectors
\[
          y_{i_1},\quad (y_{i_j}-y_{i_1})/2\quad (2\le j\le c)
\]
belong to \(\Lambda\). Their volume is
\(b_I=\sqrt{\det K_{II}}/2^{c-1}\), a positive integer multiple of
\(b\). Every \(y_j\) has norm \(\sqrt c\), so Hadamard's determinant
inequality gives \(b\le b_I\le B_c\).

In fact \(m\Lambda^*\subseteq\Lambda\). Given \(u\in\Lambda^*\),
write \(z=Y^{\mathsf T}u\). Its entries are integers of a common
parity \(q\in\{0,1\}\), by pairing with \(y_i\) and
\((y_i-y_j)/2\) in \(\Lambda\). Their sum is zero. Hence
\((z-q\mathbf1)/2\) is integral with even coordinate sum \(-2mq\), and
\[
              m u=\tfrac14Y(z-q\mathbf1)\in\Lambda .
\]
The finite group \(\Lambda^*/\Lambda\) has order \(b^2\) and exponent
dividing \(m\). In particular every prime dividing \(b\) divides \(m\).
An eligible \(u_x\) belongs to \(\Lambda^*\), since pairing it with
\(Yv/2\), \(v\in D_n\), gives the integer \(x\cdot v/2\). It follows
that the denominator of \(u_x\cdot u_z\) divides
\[
                        g=\gcd(m,b^2).
\]
For a criterion computed directly from \(K\), one can replace \(b\)
by \(b_I\) from any one pivot set, or by the gcd of several such
\(b_I\). This can certify the conclusion even when \(m\) has small
prime factors.

Under the stated prime-factor hypothesis \(b=1\). The inner product of
two eligible unit vectors is then an integer, so two different lines
are perpendicular. Appending \(c-7\) such rows leaves seven missing,
which Verheiden's theorem supplies. If the prefix already has a
completion, its \(c\) missing lines span the residual space and exclude
any further eligible line. Verheiden studied the integral and rational
completion problem, including restrictions on denominators of completing
matrices. The denominator bounded here is that of the normalized inner
product of two individually eligible *sign* rows.
[Verheiden's seven-row theorem](https://thesis.caltech.edu/2899/) ·
[Verheiden on denominators](https://doi.org/10.1016/0097-3165(80)90028-X)

**An even parameter and an exact second moment.** Suppose the eligible
rows carry a law with \(\mathbb E xx^{\mathsf T}=K/c\). If \(g=1\),
the support spans the residual space and its distinct lines already
supply the missing orthogonal basis. If \(g=2\), every normalized
inner product of supported rows belongs to \(\{0,\pm1/2,\pm1\}\).
Give each retained direction weight \(1/n\) and the residual law total
weight \(c/n\). The combined second moment is \(I_n\); retained lines
are perpendicular to the rest. The two-angle extraction theorem now
gives an orthogonal sign basis. It preserves the prefix because each
retained line forms its own rank-one component of the root lattice in
that proof. This proves completion also when \(g=2\).
[Extraction from the two allowed absolute inner products](two_angle_root_extraction.md#recovering-signs-from-roots)

In particular, for \(m=2s\) with \(s\) odd and every prime divisor
of \(s\) larger than \(B_c\), the only possible prime factor of \(b\)
is two, and \(g\mid2\). Thus an exact residual second moment suffices
at every such prefix, including \(n=8p\) in the same growing range
of \(c\) as above. For \(4\mid m\) the prime-factor bound on the odd
part alone allows higher powers of two in the inner-product denominator.
