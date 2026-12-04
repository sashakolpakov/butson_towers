# Prescribing further orthogonal pairs of rows

Let \(n=4m\) with \(m\) odd. Fix \(t\) mutually orthogonal sign rows
of length \(n\), where \(t\) is odd and \(1\le t<n/2\). Prescribe any
matching of \(n/2-t\) pairs among the unused row labels. There is a
square sign matrix containing the given rows in which every matched pair
has real inner product zero and every off-diagonal row inner product is
divisible by eight. The same conclusion holds for up to \(n/2-t\) pairs
whose binary roots are linearly independent modulo the span of the
fixed roots. In particular one can prescribe a star with \(n/2-t\)
unused leaves. These conclusions count selected pairs. Completing all
rows requires further inner products to vanish.

One can also require several new rows to be orthogonal over the reals
to the same fixed rows, keeping the square-matrix congruence. For any
two fixed rows and \(3\le t\le m\), one can add \(m-t+1\) such rows.
For any three fixed rows and \(3\le t\le(m+1)/2\), one can add
\((m+3)/2-t\). The new rows need only satisfy the congruence with
one another.

## The binary roots

Multiply columns and rows by signs so that a chosen fixed row \(h\)
and a chosen column consist of \(+1\). Undo these operations at the end
to recover the original rows. Write signs as \((-1)^x\) and put
\[
 V=\mathbf1^\perp/\langle\mathbf1\rangle,\qquad
 Q([x])=\operatorname{wt}(x)/2\bmod 2 .
\]
The underlying field is \(\mathbb F_2\). Complementation preserves
\(Q\), and the dot product induces its nondegenerate polar form on
\(V\), of dimension \(n-2\). For row labels \(i,j\), write
\(a_{ij}=[e_i+e_j]\). A class is balanced if its representatives
have weight \(n/2\). Every balanced class has \(Q=1\).

Under an isometry \(g\) of \(V\), row \(i\) has binary exponent
\(g a_{ih}\), represented with zero in the chosen column. Rows \(i,j\)
are orthogonal precisely when \(g a_{ij}\) is balanced. Every root
has \(Q=1\), so its image has weight \(2\bmod4\), giving the
off-diagonal row Gram congruence. [Normalized theta kernels](normalized_theta_kernels.md)

The \(t-1\) vectors \(a_{ih}\) for the fixed rows other than \(h\)
have Gram matrix \(I+J\) over \(\mathbb F_2\). The prescribed
exponents have the same Gram matrix because each has weight \(2m\) and two
distinct nonzero exponents intersect in \(m\) positions. Because
\(t-1\) is even, \((I+J)^2=I\). Both lists are independent, and the
map between them preserves \(Q\) on their spans by polarization.

## Multiplicity at an unconditional theta coefficient

Fix the base row and column as above. For any odd \(1\le t<n\), let
\(A_t\) count the ordered, dephased, mutually orthogonal sign prefixes
on \(t\) specified labels including the base row. Let \(W_t\) be the
span of their \(t-1\) marked source vectors. The preceding argument
shows that \(W_t\) is nondegenerate. Every one of the \(A_t\) prefixes
occurs in the finite kernel by Witt's lemma. Once one isometry has given
a prefix, all isometries giving that same prefix form its coset of the
pointwise stabilizer of \(W_t\). Since \(V=W_t\perp W_t^\perp\), this
stabilizer is precisely \(O(W_t^\perp)\).

Consequently the degree-\(t\) theta coefficient at \(nI_t\), with
one copy of each group element in the source, is exactly
\[
                  A_t\,|O(W_t^\perp)|.
\]
The affine-line source gives at least this many evaluations because
it reaches every group element. Its word multiplicities can differ.

Put \(k=\dim W_t^\perp=n-t-1\). A fixed prefix occurs in at least
\((2/3)2^{k(k-1)/2}\) **distinct dephased square arrays**. Indeed,
the symplectic group of the polar form has order
\(\prod_{j=1}^{k/2}(2^{2j}-1)2^{2j-1}\), by successive choices
of a symplectic basis pair and its perpendicular complement. Its orbit
on quadratic refinements of that form has size at most \(2^k\),
since two refinements differ by a linear functional. Dividing by
\(2^k\) gives the bound because
\(\prod_{j\ge1}(1-4^{-j})\ge1-\sum_{j\ge1}4^{-j}=2/3\).

At every sufficiently large \(n\equiv4\bmod8\), take an odd number
\(t=(1/2-o(1))n\) of rows from the [known partial-row
construction](partial_row_join.md). These rows therefore give a
positive coefficient with at least \(2^{(1/8+o(1))n^2}\) distinct
square arrays in its fiber. This lower bound uses no full Hadamard
matrix of order \(n\). The other rows of these arrays obey the binary
quadratic-form condition. Their real orthogonality remains to be proved.

The exact formula isolates the missing step for an iteration. If
\(A_t>0\) and \(t+2<n\), then \(A_{t+2}/A_t\) is the mean number of
ordered pairs of dephased sign rows that are orthogonal to one another
and to the fixed prefix, averaged uniformly over the \(A_t\) prefixes.
The factor \(|O(W_t^\perp)|\) counts how often each *existing* prefix
occurs. A lower bound for those pairs beyond the available partial
rows would propagate positivity to a higher degree.

## An affine family in which the marked rows vary

At every sufficiently large \(n\equiv4\bmod8\) there is an affine
binary family of \(2^{(1/32+o(1))n^2}\) distinct dephased square arrays
in the isometry source. Every member has \(t=(1/2-o(1))n\) mutually
orthogonal marked rows. The marked prefix takes at least
\(2^{(t-1)/2-1}\) distinct values.

Take an odd number \(t\) of rows of the [near-half join](partial_row_join.md).
Write their two blocks as \([A\mid D]\), of widths \(a,b\) divisible by
four. Normalize the two source matrices, include their common all-plus
row, and choose the base column in \(A\). Let \(W\) be the span of the
\(t-1\) nonbase row exponents. Its polar Gram is \(I+J\), so \(W\) is
nondegenerate. The characteristic vector \(w\) of the second block gives
a nonzero singular class because its weight is divisible by four. It lies
in \(W^\perp\) since each marked row has zero or \(b/2\) negative entries
on that block. By Witt extension choose
an isometry \(g_0\) giving the marked rows.

Let \(U_0\subset W^\perp\) be a maximal totally singular space
containing \(w\), and \(U_1\subset W\) a maximal totally singular space.
Write \(k=\dim U_0\), \(r=\dim U_1\). A nondegenerate binary quadratic
space of even dimension \(2h\) has Witt index \(h\) or \(h-1\).
Thus \(k=(n-t-1)/2+O(1)\) and \(r\ge(t-1)/2-1\).
For \(v,z\in U_0\oplus U_1\) identify \(v\wedge z\) with the map
\(x\mapsto B(x,v)z+B(x,z)v\). For each
\[
             N\in\bigwedge{}^2 U_0 + w\wedge U_1
\]
the map \(I+N\) preserves \(Q\), because \(Nx\) lies in a totally
singular space and \(B(x,Nx)=0\). The wedge maps are independent
on basis pairs since every linear functional on \(U_0\oplus U_1\)
is induced by pairing with some \(x\in V\). Hence the maps \((I+N)g_0\)
give \(2^s\) distinct isometries, where \(s=\binom{k}{2}+r\).
Their sign arrays are distinct and their normalized binary exponent
matrices all have rank \(n-2\), since the source roots span \(V\).

On a marked row exponent \(x\in W\), the first summand of \(N\)
vanishes and \(w\wedge z\) adds \(B(x,z)w\). This changes the
sign of the second block precisely in the rows with \(B(x,z)=1\). The two
blocks each have scalar row Gram, so all marked rows remain orthogonal.
Distinct \(z\in U_1\) give distinct prefixes by nondegeneracy on \(W\).
A change of parameter can also give a high-rank difference of exponent
matrices. The sum of wedges of \(\lfloor k/2\rfloor\) disjoint basis pairs in \(U_0\)
has rank \(2\lfloor k/2\rfloor\).

Identify the binary parameter space with \(\mathbb F_{2^s}\).
Every entry exponent is affine in the scalar parameter \(P\), so
trace duality writes it as \(\operatorname{Tr}(c_{ij}+b_{ij}P)\).
The [sign-coset theta coefficient](function_field_theta_kernel.md#the-coefficient)
at \(nI_t\) receives one contribution from every field point.
The remaining rows satisfy the source congruences. Their ordinary
orthogonality is open.

## Choosing a balanced image

We use the following consequence of the binormal form lemma. In
\(\mathbb F_2^{2s}\), every affine subspace of dimension at least \(s\)
whose words have weight congruent to \(s\bmod 2\) contains a word of
weight \(s\). To see this, write the space as \(Dx=y\) with \(d\le s\)
independent checks. Append to \(D\) the sum of its columns. The new
matrix has odd length \(2s+1>2d\), full row rank and even row sums.
The lemma gives \(d\) disjoint pairs of columns whose differences form
a basis. Fix \(s-d\) further indices outside the pairs, and choose one
index in each pair to obtain syndrome \(y\). The parity check is in
the row span of \(D\) and its value on the appended column is zero.
Selecting that column would leave \(s-1\) original indices of parity
opposite to the one prescribed. The chosen \(s\) indices therefore
belong to the original coordinates. Different choices outside the pairs
give different words, so the affine set contains at least
\(\binom{2s+1-2d}{s-d}\) words of weight \(s\).
[Enomoto, Frankl, Ito and Nomura,
Proposition 2.1 and Lemma 2.2](https://doi.org/10.1007/BF01788526)

Suppose the isometry has been specified on a subspace of dimension
\(r\le n/2-2\), with image \(U\). For a new independent root \(a\),
prescribe the pairings of its image \(x\) with \(U\) from the source.
Nondegeneracy makes this an affine space with direction \(U^\perp\).
Since \(\dim U^\perp=n-2-r>r\), there is a linear functional
vanishing on \(U\) which is nonconstant on this affine space. Set it
equal to one so that \(x\notin U\). Lifting to even words gives an
affine space of dimension \(n-2-r\ge n/2\), including the choice
between complementary representatives. The lemma gives a balanced
\(x\), whose \(Q\)-value and pairings extend the prescribed isometry.

Starting at \(r=t-1\), we may repeat this \(n/2-t\) times. Disjoint
unused pairs give independent roots modulo the fixed span because their
supports are disjoint and at least one unused coordinate is outside
all of them, so no dependence can arise from the all-ones vector.
The same induction works for every sequence satisfying the stated
independence hypothesis. Witt's lemma extends the resulting subspace
isometry to \(V\). Its ambient polar radical is zero, so the theorem
applies in characteristic two even if the enlarged subspace has a
degenerate restriction. [Sprehn and Wahl, Theorem 3.4](https://web.math.ku.dk/~wahl/Forms.pdf#page=13)

## Two or three fixed neighbours

Take \(a\) to join a new row to the
first chosen row. Let \(b\in U\) be the image of the root joining the
two chosen rows. It has weight \(2m\) in either representative.
The two source roots share one endpoint, so \(x\cdot b=1\). Start with
any word in the affine space just constructed and fix its syndrome
separately on the support of \(b\) and its complement. Every word
in either of these two affine sets has odd weight because the starting
word is even and pairs to one with \(b\). On each half of length
\(2m\), the check rank is at most \(r+1\). The original checks
are total parity, \(r\) pairings including \(b\), and the extra
functional. On either half, \(b\) restricts to the all-ones check or zero.
While \(r\le m-1\), each half has dimension at least \(m\). Apply
the lemma to choose exactly \(m\) entries in each half. The joined
word satisfies the original syndrome and makes both \(x\) and \(x+b\)
balanced. Each unused row gives a root independent of the existing
ones, since its label has not appeared and at least one other unused
label remains. Increasing \(r\) by one at each step gives the stated
number of rows.

For three fixed rows let \(b,c\) be the two differences from the first
one. Their four coordinate cells \(I_{ij}=\{\ell:(b_\ell,c_\ell)=(i,j)\}\)
each have size \(m\) by real orthogonality. If \(p_{ij}\) is the parity
of the starting word on \(I_{ij}\), then \(x\cdot b=x\cdot c=1\)
and the total weight is even. Hence \(p_{00}=p_{11}=1-p_{01}=1-p_{10}\).
Put \(h_0=(m-1)/2\). On each cell, \(b\) and \(c\) restrict to
constant checks, so the check rank is at most \(r\). For
\(r\le h_0\) this affine set has a coordinate that takes both values.
Fix that coordinate to the value \(\delta\in\{0,1\}\) for which
\(h_0+\delta\) has parity \(p_{ij}\).
Deleting it leaves \(2h_0\) coordinates, check rank at most \(h_0\),
and weight parity \(h_0\bmod2\). The lemma supplies exactly \(h_0\)
ones there. Restoring the coordinate gives \(h_0\) or \(h_0+1\) ones
on each cell. The parity pattern makes the two counts equal on opposite
cells and sum to \(m\) on adjacent cells. Thus \(x,x+b,x+c\) are all
balanced. Iterating through \(r=h_0\) proves the assertion.
