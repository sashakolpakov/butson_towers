# Orthogonal row spaces in the compatible-product construction

The nonsingular [compatible-product square](crt_pair_rank.md) at
order \(n=4m\) splits its rows into four sets of size \(m\), indexed
by the Klein label \(\kappa\in K=\mathbb F_2^2\). We identify the four
rational row spaces, including every sign word in them, irrespective
of the particular copy signs used to produce the square. Taking a
pair of these spaces gives a constructive sufficient condition for
an ordinary Hadamard matrix of the same order.

## The four spaces

A physical column copy \(j\) carries \(K\) and odd coordinates \(I_j\).
Write \(u_j=\prod_{t\in I_j}p_t\), so \(\sum_j u_j=m\). Each \(p_t\)
is a fourth power, hence so is \(u_j\). Let \(H_j\) be the native
Hadamard matrix on this copy, of order \(4u_j\). With the original
column labels, the row space of the \(\kappa\) set is
\[
 V_\kappa=\bigoplus_j
 \operatorname{span}_{\mathbb Q}\{(H_j)_{(\kappa,z),*} :
                         z\in\textstyle\prod_{t\in I_j} W_t\}.
\]
Here the summands use disjoint column copies. To see the inclusion,
restrict a physical source row to copy \(j\). Up to its copy sign,
it is the kernel on the odd coordinates common to the row and column
types. The [coordinate-sum identity](crt_pair_probability.md#hadamard-matrices-with-compatible-coordinate-sums)
writes this kernel as a rational multiple of a sum of native rows
on copy \(j\), all with Klein label \(\kappa\). Sum over the
unshared coordinates of the native row index. The displayed direct
sum has dimension \(\sum_j u_j=m\), since its displayed bases are
orthogonal. The original \(m\) rows are independent by nonsingularity,
giving equality. The four spaces are mutually perpendicular, and
simultaneously translating the Klein column labels permutes them.
The construction and this description hold at every sufficiently
large multiple of four.

## What can be achieved over the rationals

For \(S\subseteq K\), put \(V_S=\bigoplus_{\kappa\in S}V_\kappa\)
and \(D=|S|m\). Its displayed orthogonal basis has squared lengths
\(4u_j\), which are rational squares. After rescaling these basis
vectors, the quadratic space \(V_S\) is therefore the standard
sum of \(D\) squares over \(\mathbb Q\). An orthogonal basis of squared
length \(n\) exists there under precisely these conditions:

* When \(4\mid D\), it always exists.
* When \(D\equiv2\bmod4\), \(n\) must be a sum of two rational squares,
  and this suffices.
* When \(D\) is odd, \(n\) must be a rational square, and this suffices.

In the first case left multiplication by an integer quaternion of
norm \(n\) gives the change on each group of four coordinates, by
Lagrange's four-square theorem. In dimension two the first column
represents \(n\) by two squares, and its quarter-turn supplies
the second column. Witt cancellation removes identical four-dimensional
summands on the two sides, since the four-dimensional form represents
its multiple by \(n\) in this way. In odd dimension the determinant
identity forces \(n^D\) to be a square.

There is a sharper bound on partial frames when \(m\) is odd and
not a square. In a single \(V_\kappa\) the maximum number of
mutually perpendicular rational vectors of squared length \(n\) is
\(m-1\) for \(m\equiv1\bmod4\), \(m-2\) for \(m\equiv3\bmod8\),
and \(m-3\) for \(m\equiv7\bmod8\). For the last two cases cancel the
four-dimensional summands, leaving three coordinates. Two perpendicular
vectors of squared norm \(n\) in these coordinates would have a
rational perpendicular line of square discriminant. Cancelling that
line in the rational isometry would make \(n\) a sum of two squares.
This is impossible since \(m\equiv3\bmod4\): at least one prime three
modulo four has odd valuation. A single vector exists exactly when
\(m\) is a sum of three rational squares. The three-square theorem
supplies one at \(m\equiv3\bmod8\). At \(m\equiv7\bmod8\), clearing
denominators and removing common factors of two gives the usual
obstruction modulo eight. The quaternion blocks attain all the stated
bounds. Consequently four separately constructed sign frames, one
in each \(V_\kappa\), contain at most \(n-8\) rows throughout
\(m\equiv3\bmod4\).

## Pairing the row spaces

Choose any two-element coset \(S\) of an order-two subgroup of \(K\).
One Klein translation takes \(V_S\) to its perpendicular complement.
If \(V_S\) contains \(2m-3\) mutually perpendicular **sign** words,
adjoining their translations gives \(4m-6\) perpendicular sign rows.
[Verheiden's completion theorem](https://thesis.caltech.edu/2899/)
then gives an ordinary Hadamard matrix of order \(4m\). Only one
of the two row spaces needs a sign frame. The rational form on \(V_S\)
always contains at least \(2m-2\) mutually perpendicular vectors of
squared length \(n\), by quaternion blocks on the largest multiple
of four at most \(2m\).

Equivalently as a sufficient probability estimate, take a law on
sign words in \(V_S\) and let \(q\) be the probability that two
independent draws have nonzero inner product, with repeats included.
For \(2m>4\), \(q<1/(2m-4)\) suffices. The
[independent-word argument](gram_pair_threshold.md#drawing-two-independent-sign-words)
gives at least \(\lceil1/q\rceil\) orthogonal words in its support.
The estimate is for independent words in the prescribed space.

There is an exact isotropic sampler in \(V_S\) at every such order.
On each copy choose one of the \(2u_j\) native rows at the two
permitted Klein labels uniformly, give it an independent fair sign,
and concatenate the independent choices. Its second moment as a
matrix is \(2P_{V_S}\), where \(P_{V_S}\) is the orthogonal projector.
On copy \(j\), averaging the outer products of an orthogonal family
of squared length \(4u_j\) gives twice its projector, and different
copies have zero cross moment. Two independent draws therefore have
mean squared inner product \(4\dim V_S=2n\).

Using just this list of native choices restricts how many orthogonal
rows can be obtained, even if choices across copies and rows are
coordinated. In any family of perpendicular words, normalized by
\(1/\sqrt n\), project onto a unit vector along one native direction
in copy \(j\). Each word using this direction, up to sign, contributes
\(4u_j/n\) to its squared projection. Bessel's inequality permits at
most \(\lfloor m/u_j\rfloor\) such uses. Thus the total family has at
most \(2m-2(m\bmod u_j)\) words for each \(j\). The isotropic law and
the rational frame by themselves do not establish the needed estimate.

## The Fourier projector and an obstruction for all sign choices

In fact the \(2m-3\) target cannot be met in this paired space whenever
the product \(L=\prod_t p_t\) fails to divide \(m\), at sufficiently
large orders. The obstruction applies to every sign word in the
space, including words outside the native lists.

On a single physical copy of odd width \(u=u_j\), put
\(U=H_j/(2\sqrt{u})\). The projector onto the local paired row space
is \(U^{\mathsf T}D_SU\), where \(D_S\) is the diagonal indicator of
the two chosen Klein row labels, constant on the odd coordinates.
Transform the odd coordinates to their character basis. By the
[native Fourier formula](crt_pair_probability.md#hadamard-matrices-with-compatible-coordinate-sums),
at each nontrivial odd character the four-by-four matrix of \(U\)
is a signed Klein translation. Hence the corresponding projector is
diagonal in the physical Klein coordinates. At the trivial odd
character the matrix is \(U_0=(F(x+k)/2)_{x,k\in K}\), where
\(F(y)=(-1)^{y_1y_2}\).

Write \(S=\{x:a\cdot x=\sigma\}\) for \(a\ne0\) in \(K\).
For different \(k,l\), the \(k,l\) entry of
\(U_0^{\mathsf T}D_SU_0\) equals
\[
 \tfrac18(-1)^\sigma \sum_{x\in K}
 (-1)^{a\cdot x+(x_1+k_1)(x_2+k_2)+(x_1+l_1)(x_2+l_2)} .
\]
By character orthogonality this has magnitude \(1/2\) when
\(l=k+(a_2,a_1)\), and is zero otherwise. Inverting the odd Fourier
transform, the full coordinate projector \(P_{V_S}\) has an entry
of magnitude \(1/(2u)\) between *any* odd labels in these two
different Klein slices. Its entries between distinct physical
copies are zero.

This calculation also identifies an exact way to generate more sign
words. On each copy the two pairs of Klein slices coupled by
\(k\mapsto k+(a_2,a_1)\) are invariant coordinate sets for the
projector. On either pair use the restriction of any permitted native
row with either sign. The choices on the other pair and on other copies
are independent, because the projector fixes each restricted vector.

Let \(T\) have any \(2m-s\) perpendicular sign rows in \(V_S\).
Then \(B=nP_{V_S}-T^{\mathsf T}T\) has rank \(s\), since
\(T^{\mathsf T}T/n\) projects onto the span of those rows. Choose
an odd prime \(\ell\) with \(v_\ell(L)>v_\ell(m)=v\). In every copy
retaining the group containing \(\ell\) we have \(v_\ell(u_j)>v\).
Select a row coordinate and a column coordinate in the two different
Klein slices just identified, one pair per such copy. In the resulting
square minor of \(B\), multiply row \(j\) by \(2u_j/\ell^v\). All
entries from \(T^{\mathsf T}T\) are now integers divisible by
\(\ell\). The remaining matrix is diagonal with entries
\(\pm n/\ell^v\), which are units modulo \(\ell\). Its determinant
is nonzero modulo \(\ell\), proving
\[
      s\ \ge\ \#\{j:v_\ell(u_j)>v_\ell(m)\}.
\]
The original nonsingular construction has at least five copies of
each type and only one type omits the group containing \(\ell\).
There are \(k\to\infty\) types. Thus \(s\ge5(k-1)>3\) for large
\(n\). This argument uses only the integrality of the sign Gram,
so increasing the number of samples within these paired row spaces
cannot evade the bound.

The same rank bound holds for every nonempty proper \(S\subset K\).
For a singleton, all off-diagonal entries of the trivial-character
projector have magnitude \(1/4\), since it projects onto one row of
\(U_0\). For three labels, take the complementary projector. At
nontrivial odd characters the projectors are still diagonal. Each
selected off-diagonal coordinate entry now has magnitude \(1/(4u_j)\),
so multiplying row \(j\) by \(4u_j/\ell^v\) gives the same invertible
diagonal minor modulo \(\ell\). In particular, splitting the original
four labels into any two or more disjoint packets loses more than
seven rows for all sufficiently large \(m\) with \(L\nmid m\).

The uncovered orders in this argument satisfy \(L\mid m\). In an
interval \(X\le m\le2X\) each such \(m\) is \(a^4 b\), with
\(L=a^4\asymp X\log\log X/(\log X)^5\) and
\(b=O((\log X)^5)\) by the source parameters. There are
\(O(X^{1/4}(\log X)^5)\) possibilities. This counts exceptions to
the restriction on these row spaces. It gives no upper bound on
the set of Hadamard orders.

## A rank test for an arbitrary rational row space

The denominator test can be applied before sampling sign words in any
proposed rational row space \(V\subseteq\mathbb Q^n\). Let \(P_V\)
be its orthogonal projector and define for a rational matrix \(A\)
\[
 e(A)=\min_{Z\text{ integral}}\operatorname{rank}_{\mathbb Q}(A-Z).
\]
If \(V\) has dimension \(D\) and contains \(D-s\) mutually perpendicular
sign words of length \(n\), then \(s\ge e(nP_V)\), by taking \(Z=T^{\mathsf T}T\)
for the matrix of those words. Thus a decomposition into independent
packets that is to supply at least \(n-7\) orthogonal sign rows must
satisfy \(\sum_V e(nP_V)\le7\). In particular, each packet of a
complete frame must have integral \(nP_V\).

There is an exact formula for \(e(A)\). Take \(d>0\) such that \(dA\)
is integral. Write its Smith diagonal as \(a_1,\ldots,a_h\) followed
by zeros, with \(a_i\mid a_{i+1}\). Then \(e(A)\) is the number \(t\)
of \(a_i\) not divisible by \(d\). Unimodular changes of rows and
columns preserve the minimum, so work with the rational diagonal
\(a_i/d\). Its nonintegral entries are exactly its first \(t\) entries.
Replacing those by integers gives the upper bound. If \(t>0\), choose
a prime dividing the reduced denominator of \(a_t/d\). It divides
the reduced denominator of each of the preceding entries as well.
For any integral \(Z\), multiply each of the first \(t\) rows of the
leading \(t\)-square minor of \(A-Z\) by its reduced denominator.
The result is diagonal with nonzero diagonal entries modulo that
prime. The minor therefore has rank \(t\), which proves the formula.
The minimum here is over all integral matrices. A realizing matrix
need not be the Gram matrix of a sign frame.

The parity of sign entries sharpens the test without any further input.
Let \(C\) have columns \(e_1\) and \((e_i-e_1)/2\) for \(2\le i\le n\).
Then \(TC\) is integral for every sign matrix \(T\), and \(C\) is
invertible. Congruence of the residual by \(C\) preserves its rank, so
\[
        s\ge e(C^{\mathsf T}nP_V C)\ge e(nP_V).
\]
The second inequality follows because \(C^{-1}\) is integral. Every
integer approximation in the new coordinates yields one of the same
residual rank in the original coordinates.

One natural way to mix the four Klein labels is to take two Klein
characters in place of two coordinate labels on every native copy.
The projector onto those characters commutes with all Klein
convolutions, hence with the translations at nontrivial odd frequencies
and the convolution by \(F/2\) at zero frequency. The physical
projector acts identically at every odd label. The ratio of the two
characters has a kernel of order two. Translating by its nonzero
element pairs the four Klein coordinates, and on each pair the
entries differ by a fixed factor \(\pm1\). Consequently the space
consists of \(2m\) free coordinates together with a signed duplicate
of each. Its projector multiplied by \(n\) has integral entries at
every order. On one representative of each coordinate pair its
principal block is \(2m I_{2m}\). For odd \(m\), choose the distinguished
coordinate of \(C\) among those representatives. The block on their
other \(2m-1\) contrasts in \(C^{\mathsf T}nP_V C\) is \(m(I+J)/2\).
Doubling this block after subtracting any integral matrix gives
\(I+J\) modulo two. Its kernel is the span of the all-ones vector,
so its rank is \(2m-2\). The sharpened test thus permits at most two
orthogonal sign words in this space at every odd \(m\).
