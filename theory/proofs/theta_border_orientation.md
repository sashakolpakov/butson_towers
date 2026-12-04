# Most independent orientations of the three-block border admit no sign completion

Take the [three-order border](theta_three_prime_border.md) with
\(a\sim b\sim c\), and fix the two outer panels \(B,C\), each with
\(a\) rows. Retain \(a-1\) upper rows indexed by \(I\) and mark
\(a-1\) of the left-hand columns, indexed by \(J\). Fix the signs
in those columns at all \(b+c\) bottom positions as in the border
theorem. Independently choose a uniform row permutation \(P\) and a
uniform diagonal sign matrix \(D\) for the order-\(a\) block. The upper
panel becomes \([PAD\mid B\mid C]\).

For every fixed \(L>0\), with probability \(1-O_L(a^{-L})\), **none
of the \(b+c\) bottom rows can be filled with signs perpendicular to
the retained upper rows**. This counts the original bottom positions.
The one omitted upper row is already a sign row. The estimate is
uniform in the fixed panels and the bottom signs.

## The equation for a single bottom row

Complete its prescribed left signs on \(J\) by either value in the one
remaining position, giving \(v\in\{\pm1\}^a\). A sign completion
would require some \(z\in\{\pm1\}^b\), \(z'\in\{\pm1\}^c\) with
\[
             (PA\eta)_I=-B_I z-C_I z',\qquad \eta=Dv.
\]
For either fixed choice of \(v\), the vector \(\eta\) is uniform on
the cube and independent of \(P\). The right side belongs to a fixed
set of size at most \(2^{b+c}\). The signs \(z,z'\) may be chosen
after seeing both switches. The union over this entire set allows
that dependence.

Let \(M\) be the largest multiplicity of any integer among the \(a\)
entries of \(A\eta\). Given \(\eta\), revealing the permuted entries
on any fixed \(a/2\) positions in \(I\) samples without replacement.
A particular ordered list therefore occurs with probability at most
\((2M/a)^{a/2}\). If \(M\le a/128\), the probability of matching
even one right side is at most \(2^{b+c-3a}\), exponentially small
since \(b+c=(2+o(1))a\).

## Repeated values of \(A\eta\)

Two distinct rows give identical sums with probability
\(2^{-a/2}\binom{a/2}{a/4}=O(a^{-1/2})\), because they differ
in precisely \(a/2\) positions. If \(m_s\) counts the entries
equal to \(s\), then \(\mathbb E\sum_s m_s^2=O(a^{3/2})\).
This alone gives \(\Pr(M>a/128)=O(a^{-1/2})\), proving that even
one specified bottom row is unlikely to extend.

For the simultaneous estimate fix \(r\ge2\) distinct rows. Subtract
the first from each of the other \(r-1\) and divide by two, forming
\(F\) with entries in \(\{0,1,-1\}\). Orthogonality gives
\(FF^{\mathsf T}=a(I+\mathbf1\mathbf1^{\mathsf T})/4\).
There are at most \(3^{r-1}\) column types. Types occurring fewer
than \(\gamma_r a\) times contribute operator norm at most
\((r-1)3^{r-1}\gamma_r a<a/4\) for sufficiently small fixed
\(\gamma_r>0\). The remaining types span the full \((r-1)\)-space,
so take \(r-1\) independent ones. Conditional on the signs in all
other positions, \(F\eta=0\) prescribes a unique scalar sum of signs
for each of these types. Each such sum has largest point probability
\(O_r(a^{-1/2})\) by the central binomial bound. Their index sets are
disjoint. Hence the probability that the \(r\) row sums agree is
\(O_r(a^{-(r-1)/2})\).

Counting ordered tuples of distinct rows gives
\(\mathbb E\sum_s(m_s)_r=O_r(a^{(r+1)/2})\), where
\((u)_r=u(u-1)\cdots(u-r+1)\). On \(M>a/128\) one term is
\(\gg_r a^r\) for large \(a\). Together with the permutation bound,
a union over the two choices of \(v\) and the \(b+c\) bottom positions
gives \(O_r(a^{1-(r-1)/2})+2(b+c)2^{b+c-3a}\). Taking \(r>2L+3\)
proves the assertion. No independence between different bottom rows
or the two choices of \(v\) enters this last bound.

As a finite check of the multiplicities, enumerating all \(256\) switch
vectors for the dephased Paley matrix of order eight gives
\(\mathbb E\sum_s(m_s)_r=21,105/2,126\) for \(r=2,3,4\), respectively.
The first value also follows from \(8\cdot7\binom42/2^4=21\).

## Consequence for the rational source

Every orientation above preserves the upper Gram identities. Because
\(a\) is even, it also preserves the product of all \(a\) upper rows
on the left block, while the other two blocks are fixed. The rational
border theorem still applies. Dephasing the resulting whole border by
row and column signs carries any putative completion bijectively to one
of the original border. Thus the estimate applies after normalization
and to any source constrained to keep those marks.

Correlations can change the outcome for an individual row. Given one
bottom pattern on \(J\), choose \(D\) so that the omitted upper row
agrees with that pattern there. Its full sign row is perpendicular to
the retained upper rows. In a rational frame for this orientation,
exchanging those two rows keeps the retained rows and marked columns
fixed and gives a sign row at that bottom position.

One extra row is the most one can obtain by filling both right panels
with signed rows of the respective component Hadamard matrices.
To see this, the two terms \(B_I z,C_I z'\) each vanish or have
a single entry \(\pm b,\pm c\). Since every entry of \((PADv)_I\)
has absolute value at most \(a<b,c\), the two terms must either
both vanish or both occur at the same index with opposite signs.
In the second case \(v\) is orthogonal to all rows of \(PAD\) except
that indexed row and the omitted row. The only sign vectors in the
span of two orthogonal sign rows are those rows up to sign. Indeed
their agreement and disagreement coordinates give
\(|\alpha+\beta|=|\alpha-\beta|=1\) for the two coefficients.
The absolute value at the indexed row is therefore zero or \(a\),
whereas \(0<|b-c|<a\) for the three orders. Hence both terms must
vanish, and \(v\) is the omitted row up to sign. Two such completed
rows would have mutual inner product \(\pm a+e_b b+e_c c\) with
\(e_b,e_c\in\{0,1,-1\}\), which cannot vanish for these orders.

A full matrix with this border would therefore require new sign
vectors in at least one right panel of almost every remaining row.
Simultaneous success for suitably correlated borders remains open.
The probability estimate concerns orientations of these prescribed
blocks and does not bound the existence of unrestricted Hadamard matrices.
