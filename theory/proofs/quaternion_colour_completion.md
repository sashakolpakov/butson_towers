# Recovering four-sheet signs from an edge colouring

Fix an odd positive integer \(m\) and write \(w=(1+i+j+k)/2\). Consider \(m\)-square quaternion matrices \(Q\) with \(Q_{ii}=w\) and every off-diagonal entry in \(\{\pm1,\pm i,\pm j,\pm k\}\). We seek \(QQ^*=mI\), where \(Q^*\) is the conjugate transpose. In this class it suffices to choose a colouring of the **undirected** edges of the complete graph on \(m\) vertices by \(\mathbb F_2^2\), with the sum of the incident colours zero at each vertex. The colours determine the signs in both directions by an explicit formula. The resulting matrix passes or fails a single exact quaternion Gram test.

An exact solution gives an ordinary Hadamard matrix of order \(4m\). Multiply the entries on the left by \(w\). Its product with any signed basis unit has all four coefficients in \(\{\pm1/2\}\), as does \(w^2=w-1\). Replacing each entry \(u\) of \(wQ\) by twice its real matrix of left multiplication therefore gives a sign matrix. Left multiplication respects products, and quaternion conjugation becomes transposition, so its Gram is \(4mI\).

This is the fixed parity pattern with the exceptional unit coset on the diagonal. If the exceptional entries are \(w\) times arbitrary signed basis units, multiplying each row by a suitable signed basis unit normalizes its diagonal to \(w\) and preserves the off-diagonal alphabet. Indeed \(w\) normalizes the eight signed basis units. The argument allows different starting colours in the two directions and does not require circulant blocks or commuting component matrices. Existence of a successful colouring for every large \(m\) remains open. [Four-sheet quaternion convention and other admissible parity patterns](quaternion_mixed_pairs.md#a-parity-restriction-for-odd-m)

Williamson's odd-order product theorem states a sign-product relation for four symmetric circulant sequences. Quaternionic Turyn sequences provide an established special case of the alphabet used here: they are palindromic, with one exceptional term and signed basis units elsewhere. The results below concern the signs and changes of coordinates of a general square with this prescribed diagonal pattern. [Williamson's theorem as stated by Bright](https://cs.uwaterloo.ca/~cbright/reports/williamson-product-theorem.pdf#page=1) · [Barrera Acevedo et al., Theorem 2.4 and Proposition 3.2](https://ajc.maths.uq.edu.au/pdf/73/ajc_v73_p207.pdf#page=5)

## The colour and sign of a directed entry

Use \(V=\{0,I,J,K\}\cong\mathbb F_2^2\), with \(I+J=K\), to index the basis \(e_0=1,e_I=i,e_J=j,e_K=k\). Quaternion multiplication adds the colours up to a central sign. For \(i\ne j\) write \(Q_{ij}=(-1)^{b_{ij}}e_{c_{ij}}\). Initially the directed colours \(c_{ij}\) and \(c_{ji}\) are independent. Given the colours, let \(f\) be the sum of the four real coordinates and calculate the integer
\[
 \Gamma_{ij}=f\left(e_{c_{ij}}\bar w+w\bar e_{c_{ji}}+
                  \sum_{\ell\ne i,j}e_{c_{i\ell}}\bar e_{c_{j\ell}}\right).
\]
Every \(\Gamma_{ij}\) is even. In basis order \(0,I,J,K\), the four values of \(f(e_c\bar w)\) are \((-1,1,1,1)\), and those of \(f(w\bar e_c)\) are \((2,0,0,0)\). Each of the \(m-2\) interior terms has coordinate sum \(1\) or \(-1\). For \(m>1\) this is an odd number of odd terms.

Put \(s_i=\sum_{\ell\ne i}b_{i\ell}\) modulo two. Evaluating \(f((QQ^*)_{ij})\) modulo four, the forward endpoint changes by \(-2b_{ij}\) modulo four and the reverse endpoint contributes no sign change. The interior signs change the sum by
\(-2\sum_{\ell\ne i,j}(b_{i\ell}+b_{j\ell})\) modulo four. Consequently a solution satisfies
\[
                   b_{ji}=s_i+s_j+\Gamma_{ij}/2\pmod2.
\]
Multiplying row \(i\) and column \(i\) by the same sign \((-1)^{s_i}\) keeps the diagonal fixed. It changes \(b_{ji}\) to \(b_{ji}+s_i+s_j\). Thus the colour table has just one possible signing up to these vertex switches. Its representative is
\[
                   b_{ji}=\Gamma_{ij}/2\pmod2,\qquad i\ne j.       \tag{1}
\]
This is a necessary congruence. To decide the original problem for these colours, use (1) and evaluate the full off-diagonal quaternion inner products. The diagonal Gram entries already equal \(m\).

## Why symmetric colours suffice

Let \(T\) be the linear map on \(V\) taking \(I\) to \(K\), \(J\) to \(I\), and \(K\) to \(J\). It satisfies \(1+T=T^2\) and \(T^3=1\). For an integer quaternion define its value in \(V\) by adding the labels of its odd coordinates. For a half unit, whose four coordinates are all \(\pm1/2\), instead add the labels of its negative coordinates. The latter value is unchanged by negation because the four labels sum to zero. It is unchanged by conjugation because the three imaginary labels sum to zero.

The value on the sum of two half units, using the integer rule, is the sum of their two values using the half-unit rule. At each coordinate the integer sum is odd precisely when the two signs agree; the extra copy of all four labels contributes zero. The half units \(e_c\bar w\), in basis order, have values \(0,K,I,J\), respectively. Their conjugates \(w\bar e_c\) have the same values. Each interior product \(e_a\bar e_b\) has value \(a+b\) under the integer rule, independently of its sign.

Let \(r_i=\sum_{\ell\ne i}c_{i\ell}\in V\). Applying the preceding rules to a zero row inner product gives
\[
                    r_i+r_j=(1+T)(c_{ij}+c_{ji}).                  \tag{2}
\]
The omitted interior labels account for \(c_{ij}+c_{ji}\) on the right, and the two endpoints account for \(T(c_{ij}+c_{ji})\).

For any \(a_i\in V\), multiply row \(i\) on the left by \(e_{a_i}\), and column \(i\) on the right by \(w^{-1}\bar e_{a_i}w\). These changes preserve the Gram equation and the diagonal \(w\). Conjugation by \(w^{-1}\) acts on signed basis units by \(T\) on their labels. The new directed colours are
\[
                c'_{ij}=c_{ij}+a_i+T a_j .
\]
Take \(a_i=T^2r_i\). By (2) the new colours satisfy \(c'_{ij}=c'_{ji}\). Summing along row \(i\), and using that \(m-1\) is even, gives \(r'_i=T\sum_j a_j\), independent of \(i\). For symmetric colours the sum of the \(r'_i\) is zero, since each edge appears twice. As \(m\) is odd, their common value is zero.

Conversely, from any undirected colouring satisfying the zero sums, (1) gives a concrete candidate and the quaternion Gram test verifies it exactly. These operations exhaust the stated diagonal class. For \(m\ge3\) a spanning tree gives a simple parametrization: choose the colours of the \(\binom m2-m+1\) edges outside the tree, then determine the remaining edges successively at the leaves. The last vertex sum holds because every edge occurs twice. This gives \(4^{\binom m2-m+1}\) candidate colourings before permutation equivalences, each requiring one signing test. At \(m=1\) the scalar \(Q=(w)\) already works.

## Every such colouring passes a stronger congruence

Put \(D_4=\{v\in\mathbb Z^4:\sum v_i\text{ is even}\}\). For **every**
symmetric colouring with zero incident sums, signing by (1) gives
\((QQ^*)_{ij}\in2D_4\) for all \(i\ne j\). Thus the four coordinates
of the Gram error are even and their sum is divisible by four.

Here is the product formula for (1) in this case. Let
\(\eta(a,b)=f(e_a\bar e_b)\in\{-1,1\}\).
The two unsigned endpoints are conjugate and sum to one, so
\[
      (-1)^{b_{ji}}=(-1)^{(m-1)/2}
         \prod_{\ell\ne i,j}\eta(c_{i\ell},c_{j\ell}).
\]
To check the row sums of these bits, write the colours in two binary
symmetric matrices \(A,B\) with zero diagonals, using the convention
\(e_{(u,v)}=i^u j^v\). Both \(A\mathbf1\) and \(B\mathbf1\) vanish.
Write \(C=A\circ B\) for their entrywise product and \(\rho=C\mathbf1\).
Multiplication of two basis representatives of colours \(a,b\) has sign
bit \(a_1b_1+a_2b_1+a_2b_2\). Conjugating the second representative
adds \(b_1+b_2+b_1b_2\). Substituting these in the product gives, for
\(i\ne j\), the binary formula
\[
 b_{ij}=(m-1)/2+(A^2+AB+B^2)_{ij}+\rho_i+(A+B+C)_{ij}.
\]
All products apart from \(\circ\) are ordinary matrix products.
The matrix \(A^2+AB+B^2\) has zero row sums and diagonal \(\rho\).
Summing the formula off the diagonal therefore gives \(s_i=0\):
its two contributions \(\rho_i\) cancel and the constant terms occur
an even number of times. The calculation preceding (1) now proves
\(f((QQ^*)_{ij})=0\bmod4\) without assuming exact orthogonality.

It remains to check individual coordinate parities. Let \(h\) be the
number of \(\ell\ne i,j\) with \(c_{i\ell}=c_{j\ell}\). Since
\(\eta(a,b)=-\eta(b,a)\) for distinct colours and \(\eta(a,a)=1\),
the product formula gives \(b_{ij}+b_{ji}=m-2-h=1+h\bmod2\).
The real coordinate of the signed Gram entry is therefore even:
its parity is \(h+1+b_{ij}+b_{ji}\). The two endpoint half units
always sum to an integer quaternion. The sum in \(V\) of its odd
coordinate labels and those of the interior terms is zero by (2)
and the two zero star sums. Among four parity bits whose total
and whose label sum vanish, only \(0000\) and \(1111\) are possible.
The real coordinate excludes \(1111\), proving the claim.

The [colour completion code](../code/quaternion_colour_completion.py)
constructs the missing tree colours, supplies the signs and tests the
real square. The [exact tests](../tests/test_quaternion_colour_completion.py)
exercise the diagonal-pattern construction.

## Sign recovery for other parity patterns

Return to quaternion matrices whose entries have coordinates
\((\pm1,\pm1,\pm1,\pm1)/2\). One may specify the residue of every entry
in the four-element field before specifying its central sign. Write
\(\mathcal H\) for the Hurwitz order and reduce by its two-sided ideal
generated by \(1+i\). This sends \(1,i,j,k\) to \(1\), sends \(w\)
to a root \(\omega\) of \(\omega^2+\omega+1=0\), and identifies
conjugation with the nontrivial field automorphism. The residue
matrix is \(R=U+\omega J_0\), where \(J_0=\mathbf1\mathbf1^{\mathsf T}\)
and \(U\) is binary. [Direct verification of the residue map](quaternion_mixed_pairs.md#a-parity-restriction-for-odd-m)

Let \(S_1,\ldots,S_h\) be any disjoint even subsets of the \(m\) index
labels, of arbitrary sizes. Take
\[
               U=I+\sum_{\alpha=1}^h
                  \mathbf1_{S_\alpha}\mathbf1_{S_\alpha}^{\mathsf T}
                    \quad\text{over }\mathbb F_2.
\]
For **every** table of quaternion entries specified up to central sign
with this residue, independent row and column switches account for all
possible exact signings. One linear system gives the only signing that
needs an exact Gram test. The same conclusion holds after independently
permuting rows and columns, and when \(U\) is replaced by \(U+J_0\).
This does not require the projective entries in any two positions to
commute or to agree up to transposition.

Choose a representative \(A_{ij}\) at each position. First check that
every entry of \(E=AA^*-mI\) belongs to \(2\mathcal H\). Changing
central signs changes the Gram by a multiple of two in \(\mathcal H\),
so failure excludes all signings. Otherwise reduce \(E/2\) in
\(\mathbb F_4\), then solve for the binary sign-bit matrix \(X\) in
\[
        Z+Z^*=\overline{E/2},\qquad Z=(X\circ R)R^* .              \tag{3}
\]
Here the overline on \(E/2\) denotes reduction to the field. Equation
(3) is linear over \(\mathbb F_2\). Indeed the signed matrix is
\(A-2(X\circ A)\); expand its Gram, divide its defect by two and
reduce. If (3) is inconsistent there is no signing. If it is
consistent, take any one solution \(X\) and test the exact Gram.

To justify the last step we show that the homogeneous solutions of
(3) are precisely sums of a row-switch matrix and a column-switch
matrix. The evenness and disjointness hypotheses give
\(UU^{\mathsf T}=I\) and \(U\mathbf1=U^{\mathsf T}\mathbf1=\mathbf1\).
Consequently \(RR^*=I\), as seen by expanding \(R=U+\omega J_0\)
and using \(m\) odd. Row and column switches are therefore homogeneous
solutions. In the remaining argument all unmarked matrices and
arithmetic are binary.

For a homogeneous solution put \(M=XU^{\mathsf T}\) and
\(a_i=M_{ii}\). The coefficient of \(\omega\) in \(Z\) is
\(M+a\mathbf1^{\mathsf T}\), because
\((X\circ U)\mathbf1=a\) and \(\bar\omega=1+\omega\).
The condition \(Z=Z^*\) makes this coefficient a symmetric matrix
with zero diagonal. A row switch by \(a\) gives a representative with
\[
          L=XU^{\mathsf T}=L^{\mathsf T},\qquad L_{ii}=0,\qquad X=LU .
\]
Write \(d=L\mathbf1=X\mathbf1\). The remaining field coefficient in
the Hermitian equation gives
\[
 L_{ij}+d_i+d_j
     =\sum_{t\ne i,j} T_{ijt}(L_{it}+L_{jt}),\qquad
 T_{ijt}=\sum_\ell U_{i\ell}U_{j\ell}U_{t\ell},\quad i\ne j.      \tag{4}
\]
Indeed the constant coefficient of \(Z\) is
\((X\circ U)U^{\mathsf T}+d\mathbf1^{\mathsf T}\).
Its sum with its transpose is \(L\), since conjugation changes
\(\omega L\) to \(\omega L+L\). Expanding \(X=LU\) gives (4);
the repeated-index coefficients vanish by orthogonality of \(U\).

A column switch followed by the row switches that restore zero
diagonal in \(L\) adds \(b_i+b_j\) to \(L_{ij}\) for any chosen
binary vector \(b\). In fact a column switch by \(g\) changes
\(XU^{\mathsf T}\) by \(\mathbf1(Ug)^{\mathsf T}\), and \(U\)
is invertible. Take \(b=d\). The sum of the degrees \(d_i\) is
zero and \(m\) is odd, so the new \(L\) has \(d=0\).

For distinct indices, \(T_{ijt}=1\) exactly when all three are in
the same \(S_\alpha\). Their three rows then intersect in
\(|S_\alpha|-3\) positions; outside such a block their common
support is empty. Thus (4) makes \(L_{ij}=0\) for every pair outside
a common block. Inside a block its right-hand side is the sum of
the within-block row sums of \(i\) and \(j\), since omitting their
common edge removes two equal terms. Those row sums are also zero:
there are no entries outside the block and \(d=0\). Hence \(L=0\),
which proves uniqueness up to switches. Complementing \(U\) conjugates
the residue matrix in the field and leaves the same homogeneous
kernel. For an inhomogeneous (3), any two solutions now differ by
switches that preserve the exact Gram test, as required.
