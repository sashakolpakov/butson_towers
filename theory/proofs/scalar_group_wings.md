# A rank obstruction for the wings of a grouped sign core

Let \(X\) be a sign matrix on \(G\) groups of \(\ell\) coordinates on
each axis. Suppose
\[
 XX^{\mathsf T}=X^{\mathsf T}X=nI-M(I_G\otimes J_\ell),\qquad
 n=\ell G+M,\qquad d=G-M>0.
\]
Write \(w=n-\ell M=M+\ell d\). The scalar deficit allows a Hadamard
matrix of order \(M\) to complete the Grams of any \(M\) retained
groups on either axis. We show that the resulting sign rows and sign
columns cannot have a common Hadamard completion when
\(\ell\ge2\) and \(d=o(G)\). The argument also gives a bound when
fewer groups are retained. [Construction of the scalar deficit](scalar_group_deficit.md)

## Retaining different sets of row and column groups

Delete sets \(D_r,D_c\) of \(e_r,e_c\) row and column groups, with
\(d\le e_r,e_c\le G\). Call the retained sets \(R,C\), and put
\(k_r=G-e_r\), \(k_c=G-e_c\). For any group set \(S\), write \(P_S\)
for the \(\ell|S|\)-by-\(|S|\) incidence matrix that repeats each
group coordinate \(\ell\) times. Subscripts of \(X\) select whole
groups. Take sign frames \(H_r,H_c\) of sizes \(k_r\)-by-\(M\) and
\(k_c\)-by-\(M\), with row Grams \(MI\). Any corresponding sets of
rows from a Hadamard matrix of order \(M\) suffice.

The prescribed rows and columns occupy the indicated blocks of an
order-\(n\) square
\[
 Y=\begin{pmatrix}
 X_{R,C}   & X_{R,D_c}           & P_R H_r\\
 X_{D_r,C} & X_{D_r,D_c}+\Delta & Z\\
 H_c^{\mathsf T}P_C^{\mathsf T} & * & *
 \end{pmatrix}.
\]
The retained physical rows already have Gram \(nI\), as do the
retained physical columns. Suppose \(Y\) is a real completion with
Gram \(nI\). If the \(\ell e_r\)-by-\(M\) band \(Z\) consists of
signs, then
\[
                         (e_r+e_c)w\ \ge\ dn.                 \tag{1}
\]
This condition uses only the top two block rows and the Gram of the
last \(M\) columns. Transposition gives the same condition for the
lower band of size \(M\)-by-\(\ell e_c\).

To prove it, let \(P\) be the incidence matrix for all \(G\) groups.
Associativity gives \(X(X^{\mathsf T}X)=(XX^{\mathsf T})X\).
The scalar-deficit identity then shows that \(X\) commutes with the
orthogonal projection \(PP^{\mathsf T}/\ell\) onto the vectors
constant in each group. Thus, with \(B=P^{\mathsf T}XP/\ell\),
\[
       XP=PB,\qquad P^{\mathsf T}X=BP^{\mathsf T},\qquad
                         BB^{\mathsf T}=wI_G.
\]
In \(X\), rows in \(R\) are perpendicular to rows in \(D_r\).
Subtract these original inner products from the corresponding zero
inner products of \(Y\). This gives
\[
                X_{R,D_c}\Delta^{\mathsf T}+P_RH_rZ^{\mathsf T}=0.
\]
Average over the retained row groups by multiplying on the left by
\(P_R^{\mathsf T}/\ell\). With
\(\overline\Delta=\Delta P_{D_c}/\ell\), the result is
\[
                   H_rZ^{\mathsf T}=-B_{R,D_c}\overline\Delta^{\mathsf T}.
                                                               \tag{2}
\]
The right side has rank at most \(e_c\), regardless of the entries
of \(\Delta\). Let \(\Pi=H_r^{\mathsf T}H_r/M\), the orthogonal
projection onto the row space of \(H_r\). Equation (2) gives
\(\operatorname{rank}(Z\Pi)\le e_c\). In the Gram of the last
\(M\) columns, the top block contributes \(\ell M\Pi\), so
\[
                    Z^{\mathsf T}Z\preceq nI_M-\ell M\Pi.
\]
On the range of \(\Pi\) the right side is \(wI\), and on its
orthogonal complement it is \(nI\). That complement has dimension
\(M-k_r=e_r-d\). Consequently
\[
  \|Z\|_F^2=\|Z\Pi\|_F^2+\|Z(I-\Pi)\|_F^2
             \le e_c w+(e_r-d)n.                               \tag{3}
\]
A sign band has squared norm \(\ell e_r M\). Substituting this in
(3) and using \(\ell M=n-w\) proves (1).

For maximal wings, \(e_r=e_c=d\) and \(\Pi=I_M\). The band has
rank at most \(d\) and squared norm at most \(dw\), so at most a
fraction \(1/\ell+d/M\) of its entries can have magnitude at least
one. An entire sign band requires \(d\ge(1-1/\ell)M\). For
symmetric deletion \(e_r=e_c=e\), (1) requires \(e\ge dn/(2w)\).
In the regime \(d=o(G)\) and \(\ell d/M\to\infty\), one has
\(dn/w=(1-o(1))G\), so each axis must lose at least
\((1/2-o(1))G\) groups under symmetric deletion.

## How much must a repair change?

Keep the top block row fixed, and replace \(X_{D_r,C}\) by
\(X_{D_r,C}+T\). If \(h=\operatorname{rank}T\), the right side of
(2) acquires the additional term
\(-P_R^{\mathsf T}X_{R,C}T^{\mathsf T}/\ell\), of rank at most
\(h\). The retained rows still contribute \(\ell M\Pi\) to the
Gram of the last \(M\) columns. Repeating (3) therefore gives
\[
                 \ell e_r M\le(e_c+h)w+(e_r-d)n,
                 \qquad h\ge dn/w-e_r-e_c                     \tag{4}
\]
whenever the band \(Z\) consists of signs. With maximal wings this
is \(h\ge\ell dM/w-d\). When \(d=o(G)\) and \(\ell d/M\to\infty\),
it requires \(h\ge(1-o(1))M\). The transposed bound applies when
the retained columns are held fixed instead.

## How large is the Gram error for a sign filling?

Keep the specified rows and columns above and fill every other entry
of \(Y\) with a sign. Let
\[
 D=YY^{\mathsf T}-nI,\qquad D'=Y^{\mathsf T}Y-nI,\qquad
 F=\|D\|_F^2=\|D'\|_F^2,\qquad s=\operatorname{rank}D
                              =\operatorname{rank}D'.
\]
The two defects have the same eigenvalues by singular value decomposition.
For any numbers \(e_r,e_c\) of omitted physical groups as above,
\[
     dn-(e_r+e_c)w
        \ \le\ \sqrt{(e_r+e_c-d)F}+\frac{F}{\ell M}.               \tag{5}
\]
In particular, the earlier necessary condition (1) follows when \(F=0\).

To prove (5), write \(m_r=e_r-d\), so \(\ker H_r\) has dimension
\(m_r\) and \(\Pi=H_r^{\mathsf T}H_r/M\) projects onto its orthogonal
complement. Denote by \(T\) the part of the last \(M\) columns below
the retained rows. Its Gram is
\[
               T^{\mathsf T}T=nI_M-\ell M\Pi+C,
\]
where \(C\) is the principal submatrix of \(D'\) on the last \(M\)
labels. Restrict \(D\) to the retained physical rows and omitted
physical rows, writing this cross block as \(D_{R,D_r}\). The averaged
equation (2) now reads
\[
 H_rZ^{\mathsf T}=-B_{R,D_c}\overline\Delta^{\mathsf T}
                   +(P_R^{\mathsf T}/\ell)D_{R,D_r}.
\]
The first term on the right has rank at most \(e_c\).
The last has squared Frobenius norm at most \(F/\ell\), since
\(P_R^{\mathsf T}/\sqrt\ell\) has orthonormal rows.
Multiplication by \(H_r^{\mathsf T}/M\) therefore gives a
rank-at-most-\(e_c\) approximation to \(\Pi Z^{\mathsf T}\) with
squared error at most \(F/(\ell M)\).

In \(\operatorname{im}\Pi\), take the leading \(e_c\) right singular
directions of \(Z\Pi\), or the entire space if it has smaller dimension.
Adjoin \(\ker H_r\) and call the resulting subspace \(S\).
The squared norm of \(Z\) on \(S^\perp\) is at most \(F/(\ell M)\)
by the rank approximation just proved. On \(S\), use
\(Z^{\mathsf T}Z\preceq T^{\mathsf T}T\). The trace of the compression
of \(nI_M-\ell M\Pi\) to \(S\) is at most \(nm_r+we_c\).
The trace contribution from \(C\) is bounded above by
\(\sqrt{(m_r+e_c)F}\), by Frobenius Cauchy–Schwarz against the
orthogonal projection onto \(S\). Adding the two traces and using
\(\|Z\|_F^2=\ell e_r M\) and \(n-w=\ell M\) proves (5).

With the maximum number of retained groups on both axes,
\(e_r=e_c=d\) and \(\Pi=I_M\). There is also a rank bound
\[
                       s\ge\frac d2\left(\frac{\ell M}{w}-1\right).      \tag{6}
\]
Indeed the averaged equation gives \(\operatorname{rank}Z\le d+s\).
Here \(T^{\mathsf T}T=wI_M+C\), and \(C\) has zero trace because
all columns of \(Y\) have squared norm \(n\). Each negative eigenvalue
of \(C\) has magnitude at most \(w\), and \(\operatorname{rank}C\le s\).
The sum of its positive eigenvalues is therefore at most \(ws\).
On the row space of \(Z\), the trace of \(T^{\mathsf T}T\) is at most
\(w(d+s)+ws\). It bounds \(\ell dM=\|Z\|_F^2\), proving (6).
Changing \(Y\) to a Hadamard matrix requires an edit of rank at least
\(s/2\), since changing a matrix by rank \(a\) changes its Gram by
rank at most \(2a\).

In the [pointwise transfer](scalar_group_row_iteration.md), one has
\(w=(1+\delta)M\), with \(\delta=\ell d/M\to0\) and \(\ell\to\infty\).
Thus (6) gives \(s\ge(1-o(1))\ell d/2\) whenever the input frames
are full. In particular every sign filling preserving these maximal
groups on both axes fails, even before the additional row and column
are specified. If more groups are released, (1) requires that
the total number released beyond the original \(2d\) be at least
\(dn/w-2d=d(\ell/(1+\delta)-1)\).

The energy estimate has a direct consequence for pair sampling.
For maximal groups, put \(x=\sqrt{F/d}/(\ell M)\). Then (5) gives
\(x^2+x\ge1-w/(\ell M)\). For \(w\le\ell M/2\), this implies
\(x\ge(\sqrt3-1)/2>1/3\). Since \(n\le3\ell M/2\),
\[
                             F\ge\frac{4}{81}\,d n^2.                  \tag{7}
\]
Let \(N_b\) count failed unordered pairs on the two axes together,
and let \(U\) be the largest absolute inner product among distinct
rows or distinct columns. The sum of squared inner products over
these unordered pairs equals \(F\), so \(N_b U^2\ge F\). For the
fixed square the mixed failure probability is
\(p_Y=N_b/[n(n-1)]\). Thus (7) gives
\[
                 (n-1)p_Y U^2\ge \frac{4}{81}\,dn .
\]
In particular, if \(N_b\le C_0 n\), some inner product has magnitude
at least \(2\sqrt{dn}/(9\sqrt{C_0})\). The large Gram error forces
either many failed pairs or a large correlation. An upper bound
on the correlations would be needed to deduce a superlinear number
of failures from (7).
