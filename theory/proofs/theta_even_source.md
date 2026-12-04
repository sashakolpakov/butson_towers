# A characteristic-two source at orders divisible by eight

Let \(n=8k\), \(k\ge1\), and dephase a sign matrix by making its last
row and column positive. There is a bijection between dephased arrays
whose two Gram matrices vanish modulo eight and linear maps \(L\) on
a split binary quadratic space for which both \(L\) and its adjoint
have totally singular image. This includes every dephased Hadamard
matrix of order \(n\). The corresponding source for \(n\equiv4\pmod8\)
uses isometries instead. [Odd-parameter source](normalized_theta_kernels.md)

## The map and its adjoint

Work in \(V=\mathbf1^\perp/\langle\mathbf1\rangle\) over \(\mathbb F_2\),
with \(Q([x])=\mathrm{wt}(x)/2\bmod2\) and \(B([x],[y])=x\cdot y\).
The quadratic form descends because \(4\mid n\), and \(B\) is
nondegenerate. Write \(2h=\dim V=n-2\). Put \(v_i=[e_i+e_n]\) for
\(i<n\) and \(v_n=0\). The first \(n-1\) vectors span \(V\) with the
single relation \(\sum_{i<n}v_i=0\). For any linear \(L:V\to V\) set
\[
                  S(L)_{ij}=(-1)^{B(Lv_i,v_j)}.
\]
Pairing a class with \(v_j\) reads the \(j\)-th bit of its unique
representative with last coordinate zero. Thus the exponents of row
\(i\) give \(Lv_i\). Transposition gives \(S(L)^{\mathsf T}=S(L^*)\),
where \(B(Lx,y)=B(x,L^*y)\).

For sign rows with exponent words \(x,y\), their inner product is
\(n-2\mathrm{wt}(x+y)\). In this order it vanishes modulo eight
exactly when \(\mathrm{wt}(x+y)\) is divisible by four. If the two
images are totally singular, all row and column differences satisfy
this condition. Conversely, let a dephased array satisfy both Gram
congruences. Comparison with the base row shows that each row word
\(b_i\) has weight divisible by four. The same holds for every
\(b_i+b_j\). Polarization gives \(B(b_i,b_j)=0\), so the row words
span a totally singular space. Comparison with the base column
shows that each column has even exponent weight, hence
\(\sum_{i<n}b_i=0\) as words. Thus \(v_i\mapsto[b_i]\) defines a
unique linear map. Its adjoint has totally singular image by applying
the column congruence. The array is exactly \(S(L)\).

## A source over a function field

Index each block of eight coordinates by \(\mathbb F_2^3\). The
evaluations of the affine linear functions on one block form the
four-dimensional Reed–Muller code \(\mathrm{RM}(1,3)\), with weights
0, 4 and 8. The direct sum of \(k\) copies contains the all-one word
and is doubly even. Its image in \(V\) is a totally singular plane of
dimension \(4k-1=h\). This proves that \(V\) is split and supplies an
explicit initial maximal plane.

Choose ordered bases \((u_i)\), \((w_j)\) of two maximal totally
singular planes. For an arbitrary binary \(h\)-by-\(h\) matrix \(C\)
set
\[
            Lx=\sum_{i,j=1}^h C_{ij} B(x,w_j)u_i.
\]
Its image lies in the first plane and its adjoint image in the
second. Every admissible map occurs: extend its two images to such
planes by Witt extension. Its kernel is \((\operatorname{im}L^*)^\perp\),
so it factors through the \(h\) functionals \(B(\cdot,w_j)\).
Witt extension also carries an ordered basis of the initial plane
to either prescribed basis under the full orthogonal group.

This gives a function-field source with two independently chosen
orthogonal matrices and the \(h^2\) entries of \(C\). Explicitly put
\(d=2h\) and supply \(2d(d+4)+h^2\) trace bits using a trace-dual
basis over \(\mathbb F_2\). Use two words of \(d+4\) reflections from
the earlier construction, choosing either Dickson component for each
word. The reflection bound applies since \(d\ge6\). The remaining
bits give \(C\). On the four resulting open curves the two rational
orthogonal matrices carry the initial plane to totally singular
planes identically over the function field. The trace polynomials
for \(C\) therefore give a map with the same image conditions there.
At rational parameters all binary choices occur. The sign in each
entry is the additive character of a trace-one scalar times
\(B(Lv_i,v_j)\). [Trace coordinates and rational reflection words](normalized_theta_kernels.md#an-orthogonal-matrix-over-the-function-field-itself)

Over an algebraic closure the rank-\(h\) locus has dimension
\(h(2h-1)\). Each maximal plane has a chart of dimension
\(h(h-1)/2\): planes transverse to a fixed hyperbolic summand are
graphs of alternating \(h\)-by-\(h\) matrices. At rank \(h\) the two
planes are determined by \(L\), and the invertible matrix between
them contributes \(h^2\) parameters.

## Counting the distinct arrays

Let \(s_h(r)\) denote the number of totally singular \(r\)-planes
in the split space of dimension \(2h\). Then
\[
 s_h(r)={h\brack r}_2\prod_{i=h-r}^{h-1}(2^i+1),\qquad
 \#\{S(L):\operatorname{rank}L=r\}=s_h(r)^2\,|\mathrm{GL}_r(2)|.
\]
For the first formula, a split \(2a\)-space has
\((2^a-1)(2^{a-1}+1)\) nonzero singular vectors by counting
\((x,y)\) with \(x\cdot y=0\). Apply this at \(a=h-j\) in the quotient
of a singular \(j\)-plane's perpendicular by that plane. Each
\((j+1)\)-plane has \(2^{j+1}-1\) hyperplanes. This recurrence from
\(s_h(0)=1\) gives the displayed Gaussian binomial formula. For the
second formula choose the two rank-\(r\) images, say \(U,W\). The
remaining datum is an isomorphism \(W^*\to U\), since
\(V/W^\perp\simeq W^*\).

An independent enumeration at \(n=8\) gave the following counts.
Using seven-bit row words, start with the zero space and adjoin words
of weight four whenever the enlarged span still has weights 0 and 4.
In each span enumerate the first six rows, form the seventh by their
binary sum, and retain tuples spanning that exact space. Take the
last row zero, transpose the words, and check the column distances
directly. The final column counts arrays of ordinary row distance four.

| Rank | Row spaces | Arrays satisfying both congruences | Ordinary arrays |
|---:|---:|---:|---:|
| 0 | 1 | 1 | 0 |
| 1 | 35 | 1,225 | 0 |
| 2 | 105 | 66,150 | 0 |
| 3 | 30 | 151,200 | 151,200 |

Indeed eight distinct rows need rank at least three. At rank three
the kernel is a maximal singular plane because it is the perpendicular
of the maximal singular adjoint image. No difference \(v_i+v_j\)
for \(i\ne j\) is singular. The rows are therefore distinct, and
the only possible nonzero weight is four. At higher orders additional
nonzero multiples of four are possible.

## The checkerboard coefficient at every allowed multiplier

Put \(m=n/4\), let \(D=D_n\) be the checkerboard lattice and
\(I=\mathbb Z^n\). For a positive integer \(u\equiv m\pmod2\) and a
distinct array \(A=S(L)\), let \(K_A(u)\) count rational similarities
\(g^{\mathsf T}g=uI_n\) with \(gD\subset D\), \(g^{\mathsf T}D\subset D\)
and \(2g\equiv A\pmod4\). Then
\[
 S_u^{\pm}(D)-S_u(I)=2^{2n-1}\sum_{A} K_A(u),\qquad
                         K_{S(L)}(u)=K_{S(L^*)}(u).
\]
The sum ranges over distinct arrays, equivalently over the distinct
maps in the bijection. Reflection words, choices of planes and
rational parameter points may represent the same array.

The checkerboard identity identifies the difference on the left
with the number of all-odd integer matrices \(M=2g\) of Gram
\(4uI_n\). Write \(M=A_0+4E\) using its entrywise sign representative.
The squared norm of every row gives
\(\sum_jE_{ij}\equiv (u-m)/2\pmod2\). In the inner product of distinct
rows the two cross terms thus cancel modulo eight, so the
off-diagonal row Gram entries of \(A_0\) vanish modulo eight. The
same calculation on columns proves the other congruence. The row
and column sign action has \(2^{2n-1}\) distinct choices after
identifying simultaneous negation, with exactly one dephased
residue per orbit. Finally, transposition of \(g\) exchanges the two
inclusions and transposes its residue, giving the adjoint equality.
At \(u=m\) the norm forces \(M\) to consist of signs. Thus \(K_A(m)\)
equals one for an ordinary Hadamard array and zero otherwise.
Positivity in all sufficiently large orders remains open.
[Two-sided checkerboard identity](theta_checkerboard_similitudes.md#the-lattice-and-its-dual-at-every-order)
