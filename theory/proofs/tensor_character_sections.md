# How often is a coordinate section Hadamard?

Fix all but two coordinates of a sign tensor. The remaining square array is
a *coordinate section*. A tensor built from multiplication in a binary field
lets us count its Hadamard sections exactly.

A different way of choosing a section gives each row its own control. At every sufficiently large width this produces many inequivalent, nearly orthogonal sign matrices, and every combination of row choices works. [Independent row sections](independent_row_sections.md)

## The binary-field construction

Let \(F=\mathbb F_{2^r}\) have order \(n\), where \(r\ge1\). Choose any
nonzero linear functional \(\ell:F\to\mathbb F_2\). For \(d\ge3\) set
\[
 T(x_1,\ldots,x_d)=(-1)^{\ell(x_1\cdots x_d)}.
\]
**Theorem.** For any two free coordinates, the section is Hadamard
exactly when every fixed coordinate is nonzero. Uniformly and independently
choosing the fixed coordinates gives success probability
\[
 \left(1-\frac1n\right)^{d-2}.
\]

**Proof.** Let \(a\) be the product of the fixed coordinates. Rows \(x,x'\)
of the section have inner product
\[
 \sum_{y\in F}(-1)^{\ell(a(x+x')y)}
 =\begin{cases}n,&a(x+x')=0,\\0,&a(x+x')\ne0.\end{cases}
\]
In the second case multiplication by \(a(x+x')\) permutes \(F\), and a
nonzero linear functional takes each of its two values equally often.
Thus \(a\ne0\) gives mutually perpendicular rows. When \(a=0\) every
entry is \(+1\). There are \((n-1)^{d-2}\) successful choices out of
\(n^{d-2}\). \(\square\)

At fixed \(d\) the probability tends to one. If \((d-2)/n\to\lambda\)
as \(n\to\infty\), it tends to \(e^{-\lambda}\), interpreted as zero for
\(\lambda=\infty\). Each successful section is the Walsh character table
of the additive group of \(F\), up to row and column labels. This supplies
many sections at powers of two. An order \(4m\) with odd \(m>1\) lies
outside this construction.

## The optimal fraction for a fixed order and alphabet

Let \(G_1,\ldots,G_d\) be finite abelian groups of the same order \(n>1\),
and let \(\mu_q\) be the complex \(q\)-th roots of unity. Assume
\(T:G_1\times\cdots\times G_d\to\mu_q\) is a homomorphism in each variable
when the others are held fixed. A section \(S\) is Hadamard when \(SS^*=nI\).
Write \(n=\prod_{p\mid n}n_p\), where \(n_p\) is the full power of \(p\)
dividing \(n\).

**Theorem.** The largest possible fraction of Hadamard sections in a given
orientation, over all such groups and maps, is
\[
 \begin{cases}
 \displaystyle\left[\prod_{p\mid n}(1-1/n_p)\right]^{d-2},
       &\prod_{p\mid n}p\ \mid\ q,\\[4pt]
 0,    &\text{otherwise}.
 \end{cases}
\]
One tensor attains the bound simultaneously for every orientation.

**Proof.** Write each group as a product of its primary components. Expand
\(T\) in those components, one variable at a time. The order of its value
on a tuple divides the order of every argument. A term using components at
two distinct primes therefore equals one. What remains is the product of
one local tensor for each \(p\mid n\).

If a fixed argument has zero \(p\)-component, that local tensor contributes
only ones to the section. Its \(n_p\) rows coincide, so the full section
cannot have rank \(n\). The same happens in every section if \(p\nmid q\).
For each fixed argument, the number of choices with all primary components
nonzero is \(\prod_{p\mid n}(n_p-1)\). This proves the upper bound.

To attain it when the alphabet permits, take each group to be the product
of the additive groups of the fields \(F_p=\mathbb F_{n_p}\). Choose a
nonzero \(\mathbb F_p\)-linear functional \(\ell_p:F_p\to\mathbb F_p\)
and use the tensor
\[
 T(x_1,\ldots,x_d)=
 \prod_{p\mid n}\exp\!\left(\frac{2\pi i}{p}\,
       \ell_p\!\left(\prod_{j=1}^d x_{j,p}\right)\right).
\]
Interpreting \(\ell_p\)'s value modulo \(p\) makes the exponential
well defined. Every value belongs to \(\mu_q\). At each prime a nonzero
product of fixed coordinates gives a character table. For distinct local
rows the inner product is a sum of all \(p\)-th roots with equal
multiplicities, hence zero. The full section is the Kronecker product of
these local tables. \(\square\)

In particular a sign-valued multicharacter can have a Hadamard section
only at a power of two. In fact, multiplicativity in the free **row**
coordinate alone forces this. The row indexed by the square of any group
element consists of ones, as does the identity row. Orthogonality makes
the two row labels equal. Thus every element has square one, and the
finite row group has order a power of two. At every other order the two equal rows force determinant zero, ruling out even a well-conditioned section in this model. The binary-field construction attains the bound
at every such order. Finite-field multiplication is the classical source
here. Its relation to nondegenerate three-coordinate tensors extends to
semifields. [Knuth, *Finite semifields and projective planes*](https://doi.org/10.1016/0021-8693(65)90018-9)

## What a failed section looks like

For a section \(S\) of any multicharacter, each row is a character of the
column group. The map from row labels to characters is a homomorphism.
If its image has size \(s\), it has fibers of size \(n/s\). Distinct
characters are perpendicular, as translating their inner product by an
argument on which they differ multiplies the sum by a factor other than
one. The rank is therefore \(s\). After we group equal rows, \(SS^*\)
has \(s\) diagonal blocks \(nJ_{n/s}\) and zero entries between blocks.
Here \(J_k\) is the \(k\)-by-\(k\) matrix of ones. In particular
\[
 \frac{\|SS^*-nI\|_F^2}{n^3}=\frac ns-1 .
\]
This is the squared Gram error per row after scaling \(S\) by \(1/\sqrt n\).
Any singular section has normalized error at least one, since \(n/s\)
is then an integer at least two.

In the field-product construction, let \(b\) be the product of the
\(n_p\) for which some fixed coordinate has zero \(p\)-component. Each
of those local sections has rank one and each other one has full rank.
Thus \(s=n/b\) and the error is exactly \(b-1\). One can retain one row
per distinct character and fill the other \(n-s\) positions with the
missing characters of the column group. This gives a Hadamard matrix in
the same alphabet. At least \(n-s\) whole rows must change in any such
repair because equal rows cannot both be retained.

For example, at order \(12=4\cdot3\) with sixth roots of unity, a
four-coordinate tensor has \(12^2=144\) sections for a given free pair.
Of the \(4^2\) local pairs of fixed coordinates, nine have nonzero
product in \(\mathbb F_4\). Four of the \(3^2\) pairs have nonzero product
in \(\mathbb F_3\). This gives 36 sections of rank 12, 45 of rank 4,
28 of rank 3 and 35 of rank 1.

## Approximate sections in every dimension

Without the separate homomorphism hypothesis, every section can be good.
Given a sign matrix \(H\) of order \(n\), index every axis by its row
labels, using the same labeling for its columns, and put
\[
 U(x_1,\ldots,x_d)=\prod_{i<j} H(x_i,x_j).
\]
For free coordinates \(i<j\), the pair \((i,j)\) contributes \(H\);
every other factor is constant or depends on just one free coordinate.
Thus each section is \(D_1HD_2\) for diagonal sign matrices \(D_1,D_2\).
It has exactly the singular values and normalized Gram error of \(H\).
In particular a tensor with every coordinate section Hadamard exists at
order \(n\) if and only if a Hadamard matrix exists at order \(n\).

This identity also transfers a bound on the condition number to every
section at once. Alexeev, Jasper and Mixon proved that for every fixed
\(0<\alpha<17/92\), all sufficiently large widths admit a square sign
donor with \(\kappa(H)\le1+n^{-\alpha}\). The same bound therefore holds
for every section of one tensor, with any number of axes. Our short-interval
theorem and the sign rounding argument give the stronger rate
\(\kappa(H)-1\le n^{-1/4+o(1)}\). The next proof gives a weaker
Gram estimate using just orders 2 and 12.
[Alexeev, Jasper and Mixon](https://arxiv.org/abs/2511.14653)
· [Donor estimate and hypotheses](near_binary_signal_transforms.md#how-the-donor-distance-controls-binary-rounding)

**Corollary.** For every \(n\ge2\) there are sign tensors of width \(n\) on
any number \(d\ge2\) of axes such that, as \(n\to\infty\), every
two-coordinate section \(S\) satisfies
\[
 \frac{\|SS^{\mathsf T}-nI\|_F^2}{n^3}=o(1),
 \qquad
 \max_{x\ne x'}\frac{|\langle S_x,S_{x'}\rangle|}{n}=o(1).
\]
Both bounds are uniform over the fixed coordinates, the two free axes,
and \(d\) itself.

**Proof.** We first find a Hadamard order \(h\ge n\) with \(h/n\to1\).
Orders \(2^a12^b\) are available by taking Kronecker products. For an
explicit order-12 donor, take the cyclic shifts of the length-11 sign
word positive on \(\{1,3,4,5,9\}\subset\mathbb Z/11\). Each nonzero
difference occurs twice among ordered pairs of those five residues, so
distinct shifts have inner product \(-1\). Each word sums to \(-1\).
Adjoin a column of ones and a row of ones to obtain order 12.

The fractional parts of \(b\log_2 12\) have arbitrarily fine finite
nets on the unit circle. Indeed, \(\log_2 12\) is irrational, and the
pigeonhole principle gives a positive multiple at distance
\(0<\delta<\varepsilon\) from an integer. Its first
\(\lfloor 1/\delta\rfloor\) multiples, together with zero, leave gaps
of at most \(\delta\). For any sufficiently large \(n\), choose a net
point within \(\varepsilon\) clockwise of \(\log_2 n\bmod1\). Its
index \(b\) comes from a finite list. Taking
\(a=\lceil\log_2 n-b\log_2 12\rceil\ge0\) gives
\(n\le 2^a12^b\le2^\varepsilon n\). The least available \(h\ge n\)
therefore satisfies \(h/n\to1\).

Keep any \(n\) rows and \(n\) columns of the order-\(h\) donor, obtaining
an \(n\)-by-\(n\) sign matrix \(H\). Write \(s=h-n\) and let \(V\) be
the \(s\) discarded columns on the retained rows. Then
\(HH^{\mathsf T}-nI=sI-VV^{\mathsf T}\). Each off-diagonal entry has
absolute value at most \(s\). The eigenvalues of \(P=VV^{\mathsf T}\)
lie in \([0,h]\) and \(\operatorname{tr}P=ns\). Consequently
\[
 \|sI-P\|_F^2
 =\operatorname{tr}(P^2)-ns^2
 \le hns-ns^2=n^2s .
\]
Both normalized bounds are at most \(s/n\). The tensor built from \(H\)
above transfers them to every section. \(\square\)

The average in the squared Gram error matters. For example, deleting
one row and one column from an order-\(h\) Hadamard donor leaves a
matrix with smallest singular value \(1\), even though its squared
Gram error per row after normalization tends to zero along such orders.

## Formal verification

Lean constructs a nontrivial rational sign character, computes every row
inner product, and counts exactly \((2^r-1)^k\) successful choices of \(k\)
fixed coordinates. Lean also proves the power-of-two obstruction for a multiplicative row coordinate. A separate proof shows that each section of the product
over pairs is obtained from the donor by row and column signs. The complex
optimality result and the all-width asymptotic estimates above have written
proofs. [Character calculation](../../formal/ButsonTowers/TensorCharacterSections.lean)
· [Exact count](../../formal/ButsonTowers/TensorSectionCounts.lean)
· [Obstruction](../../formal/ButsonTowers/TensorSectionObstruction.lean)
· [Switching identity and Gram polynomial](../../formal/ButsonTowers/TensorSignSections.lean)

From `formal/` run

```sh
lake build ButsonTowers.TensorSectionCounts ButsonTowers.TensorSectionObstruction ButsonTowers.TensorSignSections
lake env lean AuditTensorSections.lean
```
