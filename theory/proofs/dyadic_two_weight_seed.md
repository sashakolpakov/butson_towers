# A dyadic orthogonal design with two prescribed weights

Let \(\alpha,b\) be nonnegative integers. For every power of two
\[
                    K\ge 32\max(1,\alpha,b)
\]
there are two ternary matrices \(P,Q\) of order \(K\) with disjoint
supports and a symmetric real Hadamard matrix \(H_K\) such that
\[
\begin{split}
 PP^{\mathsf T}&=\alpha I,& QQ^{\mathsf T}&=bI,&
 PQ^{\mathsf T}+QP^{\mathsf T}&=0,\\
 PH_K^{\mathsf T}&=H_KP^{\mathsf T},&
 QH_K^{\mathsf T}&=H_KQ^{\mathsf T}.
\end{split}
\]
Thus \(xP+yQ\) is an orthogonal design of type \((\alpha,b)\),
with a zero coefficient allowed. Moreover, at every larger dyadic
order \(g\ge K\) we can obtain the same identities with weights
\((g-K+\alpha,b)\) and a symmetric Hadamard matrix \(H_g\).

## Disjoint tensor factors

Use
\[
         F=\begin{pmatrix}1&1\\1&-1\end{pmatrix},\qquad
         J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
\]
Here \(F^{\mathsf T}=F\), \(F^2=2I\), \(J^{\mathsf T}=-J\),
\(JJ^{\mathsf T}=I\), and \(FJ=-JF\). For \(d\) tensor positions set
\[
 T_0=I_{2^d},\qquad
 T_i=F^{\otimes(i-1)}\otimes J\otimes I_2^{\otimes(d-i)}
 \quad(1\le i\le d),\qquad S_d=F^{\otimes d}.
\]
The diagonal belongs to \(T_0\). For unequal binary row and column
labels, their rightmost differing position is the unique \(i\) with
a nonzero entry in \(T_i\). Hence the supports partition the square.
The weights are \(1\) for \(T_0\) and \(2^{i-1}\) for \(T_i\).
The positive-index matrices are skew-symmetric. For \(0<i<j\)
they anticommute because the factors \(J,F\) anticommute in position
\(i\) and all other factors commute. It follows, also when \(i=0<j\),
that
\[
              T_iT_j^{\mathsf T}+T_jT_i^{\mathsf T}=0 .
\]
Similarly \(T_iS_d^{\mathsf T}=S_dT_i^{\mathsf T}\) for every \(i\),
since at positive \(i\) there is precisely one anticommuting position.
These two-by-two factors also occur in the classical dyadic construction
of weighing matrices with one prescribed weight.
[Geramita, Pullman and Wallis, *Families of weighing matrices*](https://doi.org/10.1017/S0004972700040703)

## The auxiliary weights

We need commuting symmetric ternary matrices of weights \(1,2,3,4,6\)
on a common set of 16 labels. They must also commute with a full
symmetric Hadamard matrix on those labels.

At order four put \(D=J\otimes J\), \(L=J\otimes F\), \(G=F\otimes F\)
and set
\[
                       C=(I_4+L)D,\qquad A=GD .
\]
The signed permutation \(D\) is symmetric, satisfies \(D^2=I\),
commutes with \(G\), and anticommutes with \(L\). Thus \(C,A\)
are symmetric. Since \(I_4\) and \(L\) have disjoint supports and
\(L^{\mathsf T}=-L,\ LL^{\mathsf T}=2I\), the matrix \(C\) is
ternary of weight three. The matrix \(A\) is a full Hadamard matrix
of order four. Also \(LG=-GL\), so
\[
                      CA=(I_4+L)G=G(I_4-L)=AC .
\]

On another four labels use the commuting symmetric matrices
\(R_1=I_4,\ R_2=F\otimes I_2,\ R_4=F\otimes F\), of the indicated
weights. Take \(B_0=0\) and
\[
\begin{array}{lll}
 B_1=I_4\otimes R_1,& B_2=I_4\otimes R_2,& B_3=C\otimes R_1,\\
 B_4=I_4\otimes R_4,& B_6=C\otimes R_2,& E=A\otimes R_4 .
\end{array}
\]
Then \(B_jB_j^{\mathsf T}=jI_{16}\), the \(B_j\) commute pairwise,
and they all commute with the symmetric Hadamard matrix \(E\).

## Allocating the digits

Write \(\alpha=\sum_{j=0}^\ell a_j4^j\) and
\(b=\sum_{j=0}^\ell b_j4^j\), allowing leading zeros. Take
\(\ell=\lfloor\log_4\max(1,\alpha,b)\rfloor\) and
\(d=\log_2(K/16)\). The assumed size of \(K\) ensures \(d\ge2\ell+1\).
We assign distinct indices to the two coefficients by setting
\[
\begin{aligned}
 P&=T_0\otimes B_{a_0}
       +\sum_{j=1}^\ell T_{2j}\otimes B_{2a_j},\\
 Q&=\sum_{j=0}^\ell T_{2j+1}\otimes B_{b_j},\qquad
 H_K=S_d\otimes E .
\end{aligned}
\]
For \(j\ge1\) the first sum contributes \(2^{2j-1}(2a_j)=4^ja_j\)
to the row weight. Each term of the second sum contributes \(4^jb_j\).
Disjoint supports of the \(T_i\) ensure that \(P,Q\) are ternary
with disjoint supports. For different indices \(i,k\) the cross term
in the Gram is
\((T_iT_k^{\mathsf T}+T_kT_i^{\mathsf T})\otimes B_uB_v=0\),
using the symmetry and commutativity of the two auxiliary factors.
This proves both weight formulas and the mixed Gram identity.
Amicability with \(H_K\) follows term by term from the identity for
\(S_d\) and commutation with \(E\).

For \(g=2^eK\), use \(d+e\) tensor positions in all these formulas,
so the previous \(T_i\) acquire identity factors on their right.
Add \(\sum_{i=d+1}^{d+e}T_i\otimes E\) to \(P\), and take
\(H_g=S_{d+e}\otimes E\). The new terms respect the same support
and Gram identities. Their total weight is
\(16\sum_{i=d+1}^{d+e}2^{i-1}=g-K\), as required.

## Three weights, one even

For nonnegative integers \(c,b,z\), the same construction has a
three-variable version of type \((c,b,2z)\). Put \(R=16^{14}\).
Every dyadic order
\[
                   K\ge 4R\max(1,c,b,z)
\]
admits disjoint ternary coefficient matrices of these three weights.
Each pair is anti-amicable, and all three are individually amicable
with a single symmetric Hadamard matrix of order \(K\). At dyadic
order \(g\ge K\) one may add \(g-K\) to any one of the weights.

First build commuting auxiliary matrices of weights up to 14. On
four tensor positions, with the \(T_i\) just defined, put
\[
 D_4=J\otimes I_2\otimes I_2\otimes J,\qquad G=F^{\otimes4}.
\]
If the binary digits of \(v\in\{0,\ldots,14\}\) are
\(\epsilon_0,\ldots,\epsilon_3\), let
\[
             U_v=\epsilon_0 I_{16}
                       +\sum_{i=2}^4\epsilon_{i-1}T_i .
\]
Thus \(U_vU_v^{\mathsf T}=vI_{16}\) and
\(U_vG=GU_v^{\mathsf T}\). The symmetric signed permutation
\(D_4\) commutes with \(G\), since two tensor positions anticommute.
It anticommutes with \(T_i\) for \(2\le i\le4\) because the first
slot anticommutes and in the last slot \(J\) meets \(I_2\) or \(J\).
It follows that \(U_vD_4\) and \(GD_4\) are symmetric, and then
\[
 (U_vD_4)(GD_4)=(U_vD_4)(GD_4)^{\mathsf T}
       =U_vG=GU_v^{\mathsf T}=(GD_4)(U_vD_4).
\]
On 14 independent factors of order 16, take
\(E_*=(GD_4)^{\otimes14}\). For \(1\le v\le14\), let \(B_v^*\)
act as \(U_vD_4\) on factor \(v\) and as the identity on every
other factor. Take \(B_0^*=0\). All \(B_v^*\) are symmetric, have
the indicated weights, and commute with each other and with \(E_*\).
The reservoir \(E_*\) is a full symmetric Hadamard matrix of order
\(R\).

Write \(c_j,b_j,z_j\) for the base-eight digits of \(c,b,z\),
respectively, padded to \(j=\ell\) with zero digits as necessary.
Take \(\ell=\lfloor\log_8\max(1,c,b,z)\rfloor\) and use
\(d=\log_2(K/R)\) outer tensor positions. Since \(d\ge3\ell+2\),
we can set
\[
\begin{aligned}
 P_c&=T_0\otimes B_{c_0}^*
       +\sum_{j=1}^\ell T_{3j}\otimes B_{2c_j}^*,\\
 P_b&=\sum_{j=0}^\ell T_{3j+1}\otimes B_{b_j}^*,\\
 P_{2z}&=\sum_{j=0}^\ell T_{3j+2}\otimes B_{z_j}^*,\qquad
 H_K=S_d\otimes E_* .
\end{aligned}
\]
The three lowest slots have weights \(1,1,2\). At \(j\ge1\) their
respective weights are \(8^j/2,8^j,2\cdot8^j\). Multiplying by
the indicated auxiliary weights and summing gives \(c,b,2z\).
The pairwise mixed Gram and Hadamard identities follow from the
same tensor calculation as for two weights. To enlarge the order
to \(g=2^eK\), append the terms \(T_i\otimes E_*\) at
\(d<i\le d+e\) to the chosen coefficient. This adds exactly
\(R(2^{d+e}-2^d)=g-K\).

The even weight matters for this general statement. Three
coefficients of weight one would be signed permutation matrices.
Right-multiplying the coefficients and their common Hadamard
matrix by the transpose of the first coefficient preserves all
Gram identities and makes the first coefficient \(I\). The
transformed Hadamard matrix \(H\) is symmetric. The other
coefficients \(B,C\) are skew-symmetric, anticommute with each
other and anticommute with \(H\). Consequently \(BC\) is a skew
signed permutation commuting with \(H\), so \(HBC\) is skew-symmetric.
But multiplying a sign matrix by a signed permutation gives nonzero
diagonal entries. Thus this particular triple cannot have a common
full amicable endpoint at any order.

For use in an integer decomposition, suppose \(4\mid n\),
\(t,h\) are positive integers, and \(4\mid t\). Set
\[
 a=2\left\lfloor\frac{n}{2th}\right\rfloor,\quad
 w=\frac n4-\frac{th}{4}a,\quad b=\lfloor w/h\rfloor,\quad c=w-hb.
\]
Then \(a\) is even, \(0\le w<th/2\), \(0\le b<t/2\), and
\(0\le c<h\). In particular
\(n/4=(th/4)a+hb+c\). For even dyadic orders \(g\ge K\),
the residual \(u=a-(g-K)\) is even. If \(u\ge0\) and
\(K\ge4R\max(1,c,b,u/2)\), the three-weight result applies with
\(z=u/2\). Extending its third coefficient gives exactly the
weights \((c,b,a)\) at order \(g\).

## Signing the unused positions in the two-weight design

For the two-weight matrices \(P,Q,H_K\) above, there is a ternary matrix
\(Z_K\) supported on exactly the positions left empty by \(P,Q\), with
\[
 Z_KH_K^{\mathsf T}=H_KZ_K^{\mathsf T},\qquad
 H_K^{\mathsf T}Z_K=Z_K^{\mathsf T}H_K.
\]
In particular, \(P+Q+Z_K\) has a sign in every position. The construction
preserves the original signs in both coefficients.

Call \(X\) amicable with \(H\) if \(XH^{\mathsf T}=HX^{\mathsf T}\).
This identity is linear in \(X\) and is preserved by tensor products of
amicable pairs. For a symmetric \(H\), a skew-symmetric matrix
anticommuting with \(H\) is amicable with it.

First complete each nonzero four-label factor on the support it leaves
empty. The following table lists the extra summands. Write \(I=I_2\)
and \(M=FJ\), so \(A=M\otimes M\) and \(G=F\otimes F=R_4\).

| Reference matrix | Occupied factor | Extra summands |
| --- | --- | --- |
| \(A\) | \(I_4\) | \(J\otimes I,\ M\otimes J\) |
| \(A=GD\) | \(C=(I_4+J\otimes F)D\) | \((I\otimes J)D\) |
| \(G\) | \(R_1=I_4\) | \(J\otimes I,\ F\otimes J\) |
| \(G\) | \(R_2=F\otimes I\) | \(F\otimes J\) |
| \(G\) | \(R_4=G\) | none |

For the two rows with occupied factor \(I_4\), the extra terms cover,
respectively, the positions where only the first binary label differs
and where the second label differs. Each extra term is skew-symmetric
and anticommutes with its reference matrix, since \(J\) anticommutes
with both \(F\) and \(M\). The same argument applies to the
\(R_2\) row, where the empty positions are those with unequal second
labels. For the \(C\) row, first remove the common right factor \(D\).
The diagonal and the positions with unequal first labels are already
occupied by \(I_4+J\otimes F\). The missing support is that of
\(I\otimes J\), which is skew-symmetric and anticommutes with \(G\).
Right multiplication by the signed permutation \(D\) preserves both
the support partition and the amicability identity.

For each \(j\in\{1,2,3,4,6\}\), write \(B_j=X\otimes Y\) as above,
and let \(\widehat X,\widehat Y\) be the full sign completions in the
table. Then \(N_j=\widehat X\otimes\widehat Y-B_j\) has a sign exactly
where \(B_j\) has a zero, and is amicable with \(E=A\otimes G\). Indeed,
both terms are amicable with \(E\), and the first agrees with \(B_j\)
at every occupied position. Set \(N_0=E\).

In each outer slot \(i=0,\ldots,d\), let \(j(i)\) be the auxiliary
weight assigned to that slot in \(P\) or \(Q\), taking \(j(i)=0\)
for an unused slot. Set
\[
                       Z_K=\sum_{i=0}^d T_i\otimes N_{j(i)}.
\]
The supports of the \(T_i\) partition the outer square, so this fills
each hole once. Each summand is amicable with \(S_d\otimes E=H_K\).
Multiplying the resulting row identity on the left by \(H_K^{\mathsf T}\)
and on the right by \(H_K\) gives the column identity, since both Gram
products of \(H_K\) are \(KI_K\).
