# Repairing a sign matrix while retaining its exact action

Let \(Z\) be any symmetric sign square of order \(n=4m\). Write
\(D=Z^2-nI\), \(k=\operatorname{rank}D\), \(E=\ker D\) and
\(S=\operatorname{im}D=E^\perp\), over \(\mathbb Q\). The restriction
of \(Z\) to \(E\) already squares to \(nI\). We ask for a full matrix
that takes every vector in \(E\) to its prescribed image under \(Z\).

**Rational completion.** There is always a symmetric rational matrix
\(Y\) with \(Y^2=nI\) and \(Y|_E=Z|_E\). In particular,
\(\operatorname{rank}(Y-Z)\le k\). When \(n\) is nonsquare its trace
is zero, since its characteristic polynomial over \(\mathbb Q\) has
the two roots \(\sqrt n,-\sqrt n\) with equal multiplicities.

To construct \(Y\), represent \(n\) as a sum of four integer squares.
Left multiplication by the corresponding quaternion scales squared
lengths by \(n\). Repeating its four-dimensional matrix on the
diagonal gives an integral \(Q_0\) of order \(n\) with
\(Q_0^{\mathsf T}Q_0=nI\). The map \(x\mapsto Q_0^{-1}Zx\) preserves
the inner product on \(E\). It extends to a rational orthogonal matrix
\(O\). Indeed, process a rational basis of \(E\) in order. If the
current image \(u\) differs from its target \(v\), reflection in the
hyperplane perpendicular to \(u-v\) sends \(u\) to \(v\). The
reflection is rational and fixes every target already reached because
those targets have equal inner products with \(u\) and \(v\).

Now \(Q_0O\) agrees with \(Z\) on \(E\). It maps \(E\) onto \(E\),
so it also preserves \(S\). Write \(T\) for its restriction to \(S\)
and \(T^*\) for the adjoint there. Then \(T^*=nT^{-1}\).
For a nonzero rational \(v\in S\), the cyclic space \(\mathbb Q[T]v\)
is invariant under both \(T\) and \(T^*\), as is its orthogonal
complement. On this cyclic space define
\[
             R\bigl(p(T)v\bigr)=p(T^*)v .
\]
The two sides have equal norm because \(p(T)\) commutes with its
adjoint. This makes \(R\) well defined and isometric. It fixes \(v\)
and interchanges \(T\) and \(T^*\) under conjugation, using
\(T^*=nT^{-1}\) for the reverse interchange. Hence \(R^2=I\) on
the cyclic space. Repeat on its orthogonal complement. On all of
\(S\) we now have \((TR)^*=TR\) and \((TR)^2=nI\). Taking \(Y=Z\)
on \(E\) and \(Y=TR\) on \(S\) proves the claim.

**The sign test.** Choose \(k\) independent rows \(I\) of a rational
basis matrix for \(S\), and change basis to obtain \(V\) with
\(V_{I,:}=I_k\). A symmetric Hadamard matrix \(H\) with \(H|_E=Z|_E\)
exists if and only if the following finite test finds one. Try each
symmetric sign square \(B\) of side \(k\) and form
\[
         H=Z+V(B-Z_{I,I})V^{\mathsf T}.
\]
Keep it precisely when all its entries are signs and \(H^2=nI\).
Every symmetric correction that vanishes on \(E\) has the form
\(VTV^{\mathsf T}\), and its restriction to \(I\times I\) is \(T\).
This proves completeness of the test. For \(k=0\) its sole output is
\(Z\). The cost is at most \(2^{k(k+1)/2}\) trials with rational
arithmetic. For the [all-order sign construction](low_rank_gram_completion.md) this is
\(2^{n^{8/5+o(1)}}\) trials. One may also enumerate arbitrary sign
squares \(B\) and check \(H^{\mathsf T}H=nI\) in at most \(2^{k^2}\)
trials. Indeed any such \(H\) with the prescribed action maps
\(E\) onto \(E\) and \(S\) onto \(S\), so its correction still has
the displayed form. Neither test decides unrestricted existence at
order \(n\).

The test also applies to the [ordinary sign square with the smaller
defect](paley_gram_defect.md). For a general \(Z\), take
\(E=\ker(Z^{\mathsf T}Z-nI)\) and \(F=\ker(ZZ^{\mathsf T}-nI)\).
The map \(Z:E\to F\) is onto and scales inner products by \(n\).
An exact repair \(H\) agreeing there must map \(E^\perp\) onto
\(F^\perp\). Choose basis matrices \(V,U\) of \(E^\perp,F^\perp\)
with identity submatrices on row sets \(J,I\), respectively. Then
every repair has the form
\[
      H=Z+U(B-Z_{I,J})V^{\mathsf T}.
\]
Trying the \(k\times k\) sign matrices \(B\) again suffices. A rational
repair exists by the same four-square and reflection argument used
above, stopping at \(Q_0O\).

One can also eliminate variables as rows of \(B\) are chosen. Let
\(P_E,P_F\) denote orthogonal projection and let \(p_i\) be row \(i\)
of \(ZP_E\), for \(i\in I\). These are the fixed parts of the pivot
rows. Their unknown parts \(v_i\in E^\perp\) must have Gram matrix
\[
  G_{ij}=n\delta_{ij}-\langle p_i,p_j\rangle
        =n(I-P_F)_{ij},\qquad i,j\in I .
\]
This principal matrix is positive definite since the pivot rows of
\(U\) are independent. After \(j\) pivot rows pass their Gram tests,
their unknown parts are therefore independent. The next unknown part
must have specified inner products with all \(j\). Its \(k\) pivot
entries on \(J\) determine it because \(V_{J,:}=I_k\); shifts by
the known row \(p_i\) just translate these coordinates. Thus the next
row of \(B\) obeys \(j\) independent affine equations. Choose the
\(k-j\) free signs, solve the equations, and test the remaining signs
and the diagonal of \(G\). There are at most \(2^{k-j}\) possibilities
at this stage. The full tree consequently has at most
\((k+1)2^{k(k+1)/2}\) nodes, with rational linear algebra and the
entry tests at each node. For the ordinary construction the resulting
bound is \(2^{n^{3/2+o(1)}}\). The obstruction below explains why
exhausting this tree can yield no sign matrix even at a Hadamard order.

There is a recovery guarantee when \(Z\) comes from an ordinary
Hadamard matrix \(H\) by a low-rank change \(C=UV^{\mathsf T}=Z-H\)
of rank \(r\), with \(U,V\) of full column rank. Direct multiplication
gives
\[
 D=[H^{\mathsf T}U,\ V]
       \begin{pmatrix}0&I_r\\I_r&U^{\mathsf T}U\end{pmatrix}
       [H^{\mathsf T}U,\ V]^{\mathsf T}.
\]
Thus \(k\le 2r\). If equality holds, \(\operatorname{im}V\subseteq S\),
so \(C\) vanishes on \(E\) and the appropriate test finds \(H\).
Equality always holds for changes confined to a rectangle
\(I_0\times J_0\) with \(|I_0||J_0|<n\), even if the rectangle's
location is unknown. A vector \(x\) supported on \(I_0\) satisfies
\(\|H^{\mathsf T}x\|=\sqrt n\,\|x\|\). Its projection on \(J_0\) has
norm at most \(\sqrt{|I_0||J_0|}\,\|x\|\) by the Frobenius norm of
the rectangular submatrix. Consequently \(\operatorname{im}(H^{\mathsf T}U)\)
and \(\operatorname{im}V\) intersect trivially. The outside factor in
the displayed identity has full column rank and the middle factor is
invertible, proving equality.

Even rank two leaves room for an obstruction. If \(E\) contains an
integral all-odd vector \(v\), any Hadamard repair agreeing there must
satisfy \(H\mathbf1\equiv Z\mathbf1\pmod4\), because \(H-Z\) and
\(v-\mathbf1\) have even entries. Distinct Hadamard rows have Hamming
distance \(n/2\), which is even. Their minus counts therefore have the
same parity and their row sums agree modulo four. At order twelve,
index \(G\) by residues modulo eight and \(P\) by residues modulo four.
Set \(G_{ij}=[i+j\bmod8\in\{0,1,3\}]\),
\(N_{ij}=[j=i\bmod4]\) of shape \(8\times4\), and
\(P_{ij}=[i+j=2\bmod4]\). Take the symmetric sign matrix with upper
left, upper right and lower right blocks \(J-2G,J-2N,J-2P\).
The nonzero differences of \(0,1,3\) represent each residue other
than \(0,4\) once, giving \(G^2=3I+J-NN^{\mathsf T}\). The missing
residue modulo four gives \(GN+NP=J\). Thus \(D\) has diagonal
blocks zero and both off-diagonal blocks \(2J\). Its kernel contains
the alternating sign vector. The row sums of \(Z\) are four and six
in the two groups, which precludes a sign repair on this kernel.
Rank two is the smallest possible positive rank here since \(D\) is
symmetric with zero trace. The exact replay compares the pivot test
with exhaustive search at order four and constructs the rational
completion of this order-twelve example. [Replay](../tests/test_gram_defect_repair.py)
