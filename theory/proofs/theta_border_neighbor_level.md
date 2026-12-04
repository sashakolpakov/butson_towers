# Prescribing the residue of a frame with a fixed sign border

Take the [three-prime border](theta_three_prime_border.md) at a sufficiently
large \(n\equiv4\bmod8\), with \(n=a+b+c\), \(a\equiv0\bmod8\) and
\(h=b+c\equiv4\bmod8\). Keep \(t=k=a-1\) rows and columns, dropping one
nonbase row from the order-\(a\) block and leaving out one nonbase
column there. Use a retained row and column to dephase the entire
border, so both are exactly all plus. Write \(\mathcal A\) for the
dephased arrays in the finite orthogonal-group source that agree with
these signs. This is a finite set of distinct arrays.

For \(A\in\mathcal A\), let \(B_A(p)\) count the labeled odd integer
matrices \(M\) such that \(M/p\) has the exact prescribed border and
\[
 MM^{\mathsf T}=np^2I_n,\qquad M\equiv pA\pmod4,\qquad
                   \operatorname{rank}_{\mathbb F_p}(M\bmod p)=1 .
\]
Every \(B_A(p)\) is positive for every sufficiently large prime \(p\)
at this fixed \(n\). In fact
\[
       \lim_{p\to\infty}\frac{B_A(p)}{\sum_{A'\in\mathcal A}B_{A'}(p)}
                    =\frac{1}{|\mathcal A|}.
\]
All arrays in this count have the same full ordinary border.
The open rectangle is prescribed entry by entry modulo four.

## The lattice at two

In the standard lattice \(I_{h+1}\) on the unmarked row coordinates,
let \(v_1,\ldots,v_k\) be the lower parts of the marked sign columns,
with \(v_1=\mathbf1\) the base column. Their Gram is \(hI_k+ss^{\mathsf T}\),
where \(s\) lists the signs in the dropped row at these columns. Let
\(F\) be their saturated span and \(B=I_{h+1}\cap F^\perp\), of rank
\(r=n-2a+2\). The lattice \(B\) is even because \(v_1\) is characteristic.
The basis change to \(v_1,(v_2-v_1)/2,\ldots,(v_k-v_1)/2\) gives
integral vectors of Gram determinant
\[
       4^{1-k}h^{k-1}(h+k)=(h/4)^{k-1}(n-1),
\]
which is odd. These vectors are therefore a basis of \(F\) over
\(\mathbb Z_2\), and \(I_{h+1,2}=F_2\perp B_2\), with both factors
unimodular. Here subscripts \(2\) denote completion at two.

The map sending \(u\bmod2B_2\) to the binary class of \((0,u\bmod2)\)
identifies \(B_2/2B_2\), with \(Q(u)=u^2/2\bmod2\), with the
quadratic space on which the border stabilizer acts. Indeed the first
\(t\) positions vanish, the remaining bits have even sum since
\(u\cdot v_1=0\), and they pair to zero with the exponent vectors of
the marked columns because \(u\cdot(v_j-v_1)/2=0\). This map is
injective by the dyadic splitting and the vanishing top positions.
Its image has dimension \(r\), the dimension of the perpendicular
space in the finite stabilizer calculation. The quadratic form there
is half the weight modulo two, which equals \(u^2/2\bmod2\).
[Finite stabilizer of the border](theta_border_stabilizer.md)

Each nonsingular binary normal has a lift \(u\in B_2\) with
\(q(u)=u^2/2\) odd. Its integral reflection
\[
                      R_u x=x-u(u\cdot x)/q(u)
\]
acts on the bottom coordinates and fixes \(F_2\) pointwise. For
every odd column \(x\) of the bottom block, write its residue
\(x\equiv\mathbf1-2y\bmod4\). Since \(u\cdot\mathbf1=0\), the
reflection acts on its binary exponent by
\(y\mapsto y+(y\cdot\bar u)\bar u\). It fixes the whole base column
and the top coordinates. These reflections generate the orthogonal
group of the finite residual space, whose dimension is at least six.
Their action on the arrays in \(\mathcal A\) is transitive by the
finite stabilizer calculation.

## Remembering the residue in the neighbor count

Use the rational space \(B\otimes\mathbb Q\) with the same quadratic form
\(q(x)=x^2/2\) at every place. At odd \(\ell\) take the
inertial subgroup \(K_\ell=\ker(O(B_\ell)\to O(B_\ell^\vee/B_\ell))\).
At two take \(K_2=\ker(O(B_2)\to O(B_2/2B_2))\). This is an open
subgroup of the dyadic inertial group, which equals \(O(B_2)\) here.
Each member, extended by the identity on \(F_2\), fixes every
odd-coordinate vector modulo four. Indeed such a vector has the form
\(v_1+2y\), and the action on \(y\bmod2\) is trivial. Take
\(K=\prod_\ell K_\ell\).

There is one spinor genus at this level. At each odd \(\ell\),
the discriminant group of \(B\) has at most \(k\) generators, since
it is identified by unimodular gluing with that of \(F\).
As \(2k\le h+1-2\), Lemma 7.11 of Chenevier gives both determinant
signs in \(K_\ell\) and all local unit spinor norms in
\(K_\ell\cap SO\). At two choose a nonsingular binary normal with
lift \(u\), and take \(v\in B_2\) with \(u\cdot v\) odd, using
unimodularity. The norms on \(u+2\mathbb Z_2 v\) run over all
dyadic units, since
\[
 q(u+2zv)=q(u)+2\bigl(z(u\cdot v)+2z^2q(v)\bigr).
\]
The polynomial in parentheses reduces to \(z\bmod2\) and has odd
derivative. Two normals in this coset give reflections with the same
binary action. Their product belongs to \(K_2\cap SO\), and its
spinor norm, the product of their norms, can be any dyadic unit
squareclass. Thus all finite local units occur as spinor norms in
the determinant-one part of \(K\). Positive rationals account for
the valuations, so the spinor-norm quotient \(\Delta_1(K)\) is
trivial. The determinant quotient \(\Delta_2(K)\) is trivial as
well. Only the dyadic determinant sign could be missing from \(K\),
and the global diagonal sign accounts for it. Chenevier's exact
sequence now gives a trivial spinor quotient.
[Chenevier, (3.3)–(3.5)](https://arxiv.org/pdf/2104.06846#page=12) ·
[Lemma 7.11](https://arxiv.org/pdf/2104.06846#page=34)

Write \(x\) for the standard class in
\(\mathcal X=O(B_{\mathbb Q})\backslash O(B_{\mathbb A_f})/K\).
To interpret a class \(y\), transport \(B\) and its discriminant
gluing with \(F\) by an adelic representative \(g\) of \(y\).
Gluing gives the unimodular lattice \(L_y\) containing the same
marked \(F\). At two the splitting gives a marking
\((L_y)_2\to I_{h+1,2}\) by the identity on \(F_2\) and \(g_2^{-1}\)
on the complementary factor, up to \(K_2\). Thus \(r_A(y)\) can count
ordered columns of Gram \(nI\) in \(I_t\perp L_y\), with their top
rows exactly as prescribed, the \(k\) marked bottom columns exactly
the images of the \(v_j\), and full residue \(A\) in this marking.
These counts are independent of the representative. At two the
ambiguity fixes odd residues, and rational isometries of the glued
objects give bijections of the ordered frames. [Chenevier, §7.13 and
(7.6)](https://arxiv.org/pdf/2104.06846#page=35)

For every prime \(p\nmid 2n\det(hI_k+ss^{\mathsf T})\), the isotropic
lines in \(B/pB\) parametrize the \(p\)-neighbors of \(I_{h+1}\)
containing \(F\). Their dyadic marking is inherited unchanged.
Writing \(N_p(x,y)\) for the number in class \(y\), one has the
exact count
\[
                         B_A(p)=\sum_{y\in\mathcal X}N_p(x,y)r_A(y).
\]
For each individual line, the transported marking agrees with the
ordinary coordinates at two because the neighbor operation changes
only the lattice at \(p\). A frame in that neighbor gives \(M\) by
multiplication by \(p\). Its columns span the full lattice locally
at \(p\), since their Gram determinant is a unit, so \(M\bmod p\)
has rank exactly one. Conversely, the columns of \(M/p\) determine a
unique \(p\)-neighbor of \(I_n\) by the rank-one bijection. This
neighbor contains the first \(t\) coordinate units, by
\(ne_i=\sum_j (M_{ij}/p)(M_{*j}/p)\) and \(p\nmid n\) at \(p\).
After splitting them off, it contains the residual \(v_j\), hence
\(F\). Indeed their span is saturated locally at \(p\) by the Gram
condition, and away from \(p\) the lattice is standard. This recovers
the individual line and its canonical marking. Counting each frame in
its physical neighbor needs no division by its automorphism group.
[Rank-one neighbor bijection](theta_neighbor_coefficient.md) ·
[Marked neighbor lines, Chenevier's Lemma 7.15](https://arxiv.org/pdf/2104.06846#page=36)

Let \(c_B(p)\) be the number of these isotropic lines. Chenevier's
Theorem 5.9 applies to the refined compact open subgroup \(K\) of the
orthogonal group of the positive definite rational space of dimension
\(r\ge5\). With one spinor genus it gives, for each \(A\),
\[
 \frac{B_A(p)}{c_B(p)}
  =\frac{\sum_{y\in\mathcal X} r_A(y)/|\Gamma_y|}
         {\sum_{y\in\mathcal X}1/|\Gamma_y|}+O_n(p^{-1}),
\]
where \(\Gamma_y\) is the automorphism group at the refined level.
The order and the chosen border are fixed. One of these means is
positive because the three-prime theorem already supplies a
rank-one frame at an auxiliary good prime. Its neighbor with the
unchanged dyadic marking contributes to the mean for its own residue.
[Chenevier, Theorem 5.9](https://arxiv.org/pdf/2104.06846#page=21)

Finally, \(O(B_2)\) normalizes \(K_2\). Right multiplication by its
elements permutes \(\mathcal X\) and preserves \(|\Gamma_y|\). It keeps
the same lattice, discriminant gluing and marked \(F\), and changes
only the dyadic identification. The reflections above therefore
carry the mass sum for any one array to that for any other. Every
mean is the same positive constant. Each frame counted with the
given border already has the all-plus base row and column. Its full
residue belongs to \(\mathcal A\) by the mod-four recognition theorem.
Consequently the individual counts partition the total for the border,
and their limiting proportions follow by division.
[Residues of rational frames](theta_residue_lift.md)
