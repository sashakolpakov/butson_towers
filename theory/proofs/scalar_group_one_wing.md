# Completing the prescribed rows of a grouped sign frame

Suppose the [scalar-deficit construction](scalar_group_deficit.md)
gives a square \(X\) on \(G=M+d\) groups of \(\ell\) coordinates with
\[
 XX^{\mathsf T}=X^{\mathsf T}X=nI-MPP^{\mathsf T},\qquad
 P=I_G\otimes{\boldsymbol 1}_\ell,\qquad n=\ell G+M .
\]
Put \(w=n-\ell M=M+\ell d\) and take an order-\(M\) Hadamard matrix
\(H\). Select \(M\) row groups \(R\), leaving \(d\) groups \(D\).
For \(S=R,D\), let \(X_S\) contain the corresponding physical rows
and put \(P_S=I_{|S|}\otimes{\boldsymbol 1}_\ell\). Fix the
\(\ell M\) sign rows
\[
                       A=[\,X_R\ \ P_RH\,].
\]
They have Gram \(nI\). We describe all real ways to supply the last
\(w\) rows. Only the rows of \(A\) are prescribed.

Write \(B=P^{\mathsf T}XP/\ell\), with \(B_R,B_D\) its selected
row blocks. Since \(X\) commutes with \(PP^{\mathsf T}/\ell\),
\[
        XP=PB,\qquad P^{\mathsf T}X=BP^{\mathsf T},\qquad
        BB^{\mathsf T}=B^{\mathsf T}B=wI_G .
\]
On the complement of the group constants \(X\) has squared scale
\(n\). The square root in the next formula is the positive real root.

## The remaining freedom

Define the matrix of \(\ell d\) rows
\[
  C_D=\left(I_{\ell d}
       +(\sqrt{n/w}-1)\frac{P_DP_D^{\mathsf T}}{\ell}\right)X_D .
\]
It satisfies \(C_DC_D^{\mathsf T}=nI_{\ell d}\), since \(X_DX_D^{\mathsf T}\)
has eigenvalue \(w\) on its group constants and \(n\) on their complement.

Write the unknown rows as \([\,Z\ \ T\,]\), with \(T\) of size \(w\times M\).
Choose \(T\) with \(T^{\mathsf T}T=wI_M\), and let \(V\) have
\(\ell d\) orthonormal columns in the orthogonal complement of
the columns of \(T\) in \(\mathbb R^w\). Then set
\[
               Z=-\frac1w T H^{\mathsf T} B_RP^{\mathsf T}+VC_D .
                                                               \tag{1}
\]
These choices give all real completions of \(A\) at squared scale \(n\).
In particular, sign completion is equivalent to finding a sign matrix
\(T\) of the indicated Gram and one choice of \(V\) making (1) a sign
matrix. The first condition alone asks for \(M\) orthogonal sign
columns of length \(w\). [Availability of the required tail frame](scalar_group_compatible_tail.md)

To prove the formula, compute the contributions still needed to the
three blocks of the column Gram:
\[
 \begin{aligned}
 T^{\mathsf T}T &= wI_M,\\
 T^{\mathsf T}Z &= -H^{\mathsf T}B_RP^{\mathsf T},\\
 Z^{\mathsf T}Z &= X_D^{\mathsf T}X_D+MPP^{\mathsf T}.
 \end{aligned}
\]
The first two equations determine the orthogonal projection of \(Z\)
on the range of \(T\). The squared Gram left for its perpendicular
component is
\[
 X_D^{\mathsf T}X_D+\frac Mw P B_D^{\mathsf T}B_D P^{\mathsf T}
                 = C_D^{\mathsf T}C_D.
\]
Here \(B_R^{\mathsf T}B_R+B_D^{\mathsf T}B_D=wI_G\) and
\((n/w-1)/\ell=M/w\). Since \(C_D\) has full row rank, every factor
of this Gram inside that perpendicular subspace is \(VC_D\), by the
isometry equating the columns of the two factors. Its dimension is
\(w-M=\ell d\). Conversely (1) gives all three required Grams, hence
an orthogonal square at the stated scale.

## An integer criterion for the full sign square

Put \(k=\ell d\), \(S_D=X_DX_D^{\mathsf T}\), and
\[
 J_D=wI_k+M P_DP_D^{\mathsf T},\qquad
 S_D=nI_k-MP_DP_D^{\mathsf T},\qquad S_DJ_D=nw I_k .
\]
Fix any sign \(T\) with \(T^{\mathsf T}T=wI_M\). A Hadamard
completion with this \(T\) exists if and only if an integer
\(w\)-by-\(k\) matrix \(K\) satisfies
\[
 \begin{aligned}
 T^{\mathsf T}K&=0, & K^{\mathsf T}K&=n S_D,\\
 KJ_D X_D-nT H^{\mathsf T} B_R P^{\mathsf T}
     &\equiv nw\,{\bf1}_{w\times\ell G} &&\pmod {2nw}.
 \end{aligned}                                                  \tag{2}
\]
Each column of \(K\) has squared norm \(n(n-M)\), so the integer
search in (2) is bounded.

For necessity take \(K=ZX_D^{\mathsf T}\). The known three Gram
blocks give \(T^{\mathsf T}K=0\), since \(B_R B_D^{\mathsf T}=0\).
They give \(K^{\mathsf T}K=S_D^2+MwP_DP_D^{\mathsf T}=nS_D\)
because \(S_DP_D=wP_D\). The part of \(Z\) perpendicular to the
columns of \(T\) has row space equal to the row space of \(X_D\),
by (1). Thus
\[
        Z=K S_D^{-1}X_D-\frac1w T H^{\mathsf T}B_RP^{\mathsf T}.
                                                                  \tag{3}
\]
For sufficiency start with any \(K\) satisfying the first line
of (2) and use (3). The first term has Gram
\(n X_D^{\mathsf T}S_D^{-1}X_D\), equal to
\(X_D^{\mathsf T}X_D+(M/w)P B_D^{\mathsf T}B_D P^{\mathsf T}\).
Its columns are perpendicular to the columns of \(T\). Hence the
three ordinary column Gram equations hold exactly. The second line
of (2) says every entry of \(Z\) is an odd integer, since
\(S_D^{-1}=J_D/(nw)\). Each column of \(Z\) has squared norm \(w\)
and exactly \(w\) entries. Every one must therefore be a sign.

## Determining the completion from a square of signs

Fix a sign tail \(T\) with \(T^{\mathsf T}T=wI_M\), and suppose
\(k=w-M>0\). A square of \(k^2\) entries of \(Z\) determines every
real completion with this tail. An exhaustive search has at most
\(2^{k(k+1)/2}\) final candidates and polynomial work per search node.

Put \(Q=I_w-TT^{\mathsf T}/w\) and
\(Z_0=-TH^{\mathsf T}B_RP^{\mathsf T}/w\). Choose \(k\) row labels
\(I\) so \(Q_{I,I}\) is nonsingular, and \(k\) physical column labels
\(J\) for which \(X_D[:,J]\) is nonsingular. Such sets exist because
\(Q\) is an orthogonal projector of rank \(k\) and \(X_D\) has row
rank \(k\). Define
\[
     L=Q_{:,I}Q_{I,I}^{-1},\qquad R_0=X_D[:,J]^{-1}X_D .
\]
For a proposed sign square \(U=Z[I,J]\), put \(V=U-Z_0[I,J]\).
It gives a full Hadamard completion precisely when
\[
    V R_0R_0^{\mathsf T}V^{\mathsf T}=nQ_{I,I},
    \qquad Z=Z_0+LVR_0\ \text{has only sign entries}.           \tag{3a}
\]
All the quantities in (3a) are rational.

Indeed, (1) says the columns of \(Z-Z_0\) lie in the range of \(Q\),
its rows in the row space of \(X_D\), and
\((Z-Z_0)(Z-Z_0)^{\mathsf T}=nQ\). Interpolation in the two spaces
gives \(Z-Z_0=LVR_0\), and restricting the Gram to \(I\) gives (3a).
Conversely, \(Q_{:,I}Q_{I,I}^{-1}Q_{I,:}=Q\), since these columns
span its range. The first equation gives \(LVR_0\) row Gram \(nQ\).
Its rank is \(k\) and its row space equals that of \(X_D\), so its
column Gram is \(nX_D^{\mathsf T}S_D^{-1}X_D\). Its columns are
orthogonal to \(T\). These are exactly the Grams used in (3).

To obtain the search bound, choose the rows of \(U\) successively.
After \(j\) rows have passed their Gram checks, the corresponding
rows of \(V\) are independent, since their Gram with the positive
definite metric \(R_0R_0^{\mathsf T}\) is positive definite. Their
\(j\) required inner products with the next row give \(j\)
independent linear equations on its \(k\) unknown signs. Choose free
coordinate labels by elimination, try their \(2^{k-j}\) sign choices,
solve for the pivot entries, and check their signs and squared length.
Multiplying these bounds for \(0\le j<k\) gives the asserted count.
The existence of a successful choice of \(U\) at a prescribed order
remains open.

## A lattice obstruction with only the first rows fixed

Let \(\mathcal L\subset\mathbb Z^k\) consist of the vectors of sum
zero on each of the \(d\) deleted row groups. In it, take the
lattice \(\Lambda\) generated by
\[
  \Delta_{j,v,v'}=\frac{X_D[:,(j,v)]-X_D[:,(j,v')]}2
        \qquad(1\le j\le G,\ 1\le v,v'\le\ell).
\]
Equal column sums in each physical block put every generator in
\(\mathcal L\). Any Hadamard completion of the fixed rows \(A\)
requires
\[
           \boxed{\quad \|x\|_2^2\ \ge\ w/k
                    \quad(0\ne x\in\Lambda).\quad}             \tag{4}
\]
This test uses only the deleted physical rows. It applies to every
possible choice of the other sign entries, including the tail \(T\).
Indeed \(K/n\) is an isometry on the real span of \(\mathcal L\)
because \(S_D\) there is \(nI\). By differencing (3), it sends
\(\Delta_{j,v,v'}\) to the difference of the two corresponding
columns of \(Z\) divided by two. In a sign completion its image
on \(\Lambda\) is therefore integral and perpendicular to \(T\).
The projection \(I-TT^{\mathsf T}/w\) onto this perpendicular
space has every diagonal entry \(k/w\). For any vector \(y\) in
that space the projector bound gives
\(|y_i|^2\le(k/w)\|y\|_2^2\). A nonzero integral \(y\) has a
coordinate of absolute value at least one, proving (4).

The presence in \(\Lambda\) of a single difference of two standard
basis vectors rules out the fixed frame whenever \(w>2k\).
One also has \((n/4)\mathcal L\subseteq\Lambda\). For two deleted
rows \(a,b\) in the same group,
\(X_DX_D^{\mathsf T}(e_a-e_b)=n(e_a-e_b)\). In each column group
the coefficients in \(X_D^{\mathsf T}(e_a-e_b)\) sum to zero and
are even. Subtract one fixed column in that group and divide by
four to express \((n/4)(e_a-e_b)\) as an integral combination of
the generators. These row differences generate \(\mathcal L\).
The [deletion theorem](scalar_group_deletions.md) constructs sets
of exactly the required size passing (4) at a relative-density-one
set of admissible lengths. Solving (2) still requires an integral
\(K\) and a compatible choice of [tail signs](scalar_group_tail_code.md).

## Restrictions on further sign rows

Suppose \(j\) additional orthogonal sign rows of length \(n\) have
been found, and stack their last \(M\) entries as \(T_0\). Complete
the rows over the reals. The last \(w-j\) rows have to supply
\(wI_M-T_0^{\mathsf T}T_0\). Therefore
\[
      \|T_0\|\le\sqrt w,\qquad
      \operatorname{rank}(wI_M-T_0^{\mathsf T}T_0)\le w-j .
\]
If \(\|T_0\|<\sqrt w\), this forces \(j\le\ell d\). At \(d>0\) it
applies whenever the tails are distinct rows, up to sign, of any
order-\(M\) Hadamard basis. For rows reused with multiplicities
\(m_i\), the squared norm is \(M\max_i m_i\), so the same conclusion
holds while this is less than \(w\). In particular \(M<w<2M\)
rules out even a single repeated tail up to sign. Passing \(\ell d\)
additional rows requires that the top singular value of their tail
array be exactly \(\sqrt w\). This restriction already holds for
partially extended families of orthogonal rows.

There is also a restriction on each new row's first \(\ell G\) signs.
Let \(Q=I_{\ell G}-PP^{\mathsf T}/\ell\) subtract group means.
The first term of (1) vanishes after multiplication by \(Q\).
Also \(\|C_DQ\|\le\sqrt n\) and
\(VV^{\mathsf T}=I_w-TT^{\mathsf T}/w\). For a new sign row with
physical part \(z\), its tail has squared length \(M\), giving
\[
                         \|zQ\|^2\le n\,\ell d/w .
\]
In a group with \(m\le\ell/2\) minority signs the contribution to
\(\|zQ\|^2\) is \(4m(1-m/\ell)\ge2m\). Thus in each new sign row,
replacing every group by its majority sign changes at most
\(n\ell d/(2w)\) entries. This becomes a vanishing fraction when
\(\ell d=o(M)\), as in the [density-one construction](scalar_group_density_one.md).

## Testing the deletion on the group labels

In the [scalar group construction](scalar_group_deficit.md), let
\(U,W\) be the outer coefficients of weights \(a,c\), and \(H_h\) the
inner symmetric Hadamard matrix. Put
\[
  A_1=U\otimes H_h,\qquad A_2=W\otimes I_h,\qquad
  N=A_1 A_2^{\mathsf T}=(UW^{\mathsf T})\otimes H_h,
  \qquad b_0=n/4=(t/4)ah+c.
\]
The coefficient identities give \(A_1A_1^{\mathsf T}=ahI\),
\(A_2A_2^{\mathsf T}=cI\), \(N^{\mathsf T}=-N\), and
\(NN^{\mathsf T}=ahcI\). Form the lattice on the \(d\) deleted
group labels
\[
          E_D=N[D,R]\,\mathbb Z^{G-d}+b_0\mathbb Z^d.
\]
Let \(L_0=\{v\in\mathbb Z^\ell:\sum_i v_i=0\}\), so that
\(\mathcal L=\mathbb Z^d\otimes L_0\). Then
\[
              E_D\otimes L_0\ \subseteq\ \Lambda.              \tag{5}
\]
In particular, taking \(v=e_i-e_j\) in (5) shows that a completion
requires \(2\|x\|^2\ge w/k\) for every nonzero \(x\in E_D\).

To prove (5), write \(S\) for the normalized symmetric Hadamard core
of order \(\ell=t-1\). On \(L_0\) the map \(F=S/2\) has integer
values because the differences of two columns of \(S\) have even entries
and zero sum. The image of \(\mathbb Z^G\otimes L_0\) under \(X_D/2\)
is precisely \(\Lambda\), by its definition from column differences.
On this domain the all-one inner blocks vanish, so \(X_D/2\) acts as
\(A_1[D,:]\otimes F-A_2[D,:]\otimes I\). For each \(j\in R\), apply
this map to \((A_1^{\mathsf T}e_j)\otimes v\). The first term is zero
because \(j\) lies outside \(D\), and the second gives
\(N[D,j]\otimes v\) by skew symmetry. This supplies the first
summand of (5). The second follows from \(b_0\mathcal L\subseteq\Lambda\).

The index of \(E_D\) is particularly easy to test. Multiplication by
\(b_0\) kills \(\mathbb Z^d/E_D\). For each prime \(p\mid b_0\), put
\(u_p=d-\operatorname{rank}_{\mathbb F_p}N[D,R]\). The quotient
\(\mathbb Z^d/(E_D+p\mathbb Z^d)\) has dimension \(u_p\) over
\(\mathbb F_p\). Thus \(E_D=\mathbb Z^d\) if every \(u_p=0\), in
which case (5) gives \(\Lambda=\mathcal L\). More quantitatively,
if \(p^v\Vert b_0\), the \(p\)-part of the index is at most
\(p^{v u_p}\), by the Smith normal form. If a sign completion exists,
the binary vectors of any fixed weight \(j\le d\) with \(4j<w/k\)
must be distinct modulo \(E_D\). Indeed their nonzero differences
have squared norm at most \(2j\). Consequently
\[
      \log\binom dj\ \le\ \log[\mathbb Z^d:E_D]
               \ \le\sum_{p^v\Vert b_0} v u_p\log p.           \tag{6}
\]

## Deletions excluded by invertible cross minors

Suppose \(d\ge1\), \(\ell\ge2\), \(b_0>1\) is odd,
\(\gcd(c,b_0)=1\) and \(w>2k\). Write
\(\omega(b_0)\) for its number of distinct prime factors. There is a
set of at least \(G/2^{\omega(b_0)}\) group labels such that every
\(d\)-element subset of it, used as \(D\), fails (4). This supplies
excluded deletions whenever \(d\le G/2^{\omega(b_0)}\).

For each \(p\mid b_0\), the relation \(b_0=(t/4)ah+c\) implies
\(p\nmid ahc\). The skew matrix \(N\) is therefore invertible over
\(\mathbb F_p\). We claim that some partition \(S,S^c\) into two
equal halves has \(\det N[S,S^c]\ne0\) in this field. For a diagonal
matrix \(D_x=\operatorname{diag}(x_1,\ldots,x_G)\), expand
\[
                       \operatorname{Pf}(D_xN+ND_x).
\]
Each matching in the Pfaffian contributes one factor \(x_i+x_j\)
for every matched pair. The polynomial is multilinear, and the
coefficient of \(\prod_{i\in S}x_i\), for \(|S|=G/2\), is
\(\pm\det N[S,S^c]\). Only matchings that pair each element of \(S\)
with its complement contribute. Ordering the two parts consecutively
reduces their signed sum to the determinant expansion, up to one
overall sign. At \(x_i=1\) the polynomial takes the nonzero value
\(2^{G/2}\operatorname{Pf}(N)\), since \(p\) is odd and \(N\) is
invertible. This proves the claim.

Fix one such partition for each prime. Successively intersect the
current set of labels with a half of the next partition containing
at least half the current set. At least \(G/2^{\omega(b_0)}\) survive.
For any \(D\) in the statement and each \(p\), the rows indexed by
\(D\) of the invertible cross minor stay independent over
\(\mathbb F_p\), and its opposite half lies entirely in \(R\). Either
orientation works by skew symmetry. This proves \(u_p=0\) for every
\(p\mid b_0\). Hence (5) puts an ordinary root of squared length two
in \(\Lambda\), contradicting (4). The contradiction excludes the row
frames obtained from these particular deletions. A different deletion
or a different choice of prescribed rows can give a different lattice.
