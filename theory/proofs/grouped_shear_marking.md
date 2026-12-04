# Ordinary sign rows and columns in the exact shear completion

At every sufficiently large multiple of four \(n\), the
[three-pair shear core](grouped_shear_completion.md) admits a rational
completion \(Y\) of Gram \(nI\) in which at least
\[
                         \frac{n-M}{2R}
\]
entire rows and the same number of entire columns consist of signs.
Here \(n-M\) is the side of the prescribed sign square, \(M\asymp n/t\)
is its native border width, \(t\to\infty\), and \(R=16^{14}\) is the
fixed auxiliary order of the outer design. The core stays intact.
The assertion concerns this particular core. Larger partial sign
frames at the same orders are known from other constructions.
[Comparison with a different rational completion](scalar_group_deficit.md#partial-sign-frames-and-simultaneous-rational-completion)

## The marked coordinates

Keep the widths of the three-pair construction, taking \(s=4^j\) with
\(j\ge3\) fixed or growing as allowed there. Write \(\ell=t-1\),
\(b=m^2\), \(G=gsb\), and \(K=g/R\). The outer index consists of a
dyadic index in \([K]\) and an auxiliary index in \([R]\). All \(K\)
dyadic indices are used; fix a single auxiliary index \(v_*\).

The spatial index is in \((\mathbb F_2^j)^2\). Fix
\(\gamma\in\mathbb F_2^j\setminus\{0\}\) and choose three distinct
unordered pairs \(\{\alpha_i,\alpha_i+\gamma\}\). There are
\(2^{j-1}\) such pairs. Use the characters \(p_i,q_i\) with respective
frequencies \((\alpha_i,\alpha_i+\gamma)\) and
\((\alpha_i+\gamma,\alpha_i)\). Their products are the same nontrivial
character \(\psi\) of frequency \((\gamma,\gamma)\). On the subgroup
\(\mathcal X=\ker\psi\) of size \(s/2\), each pair restricts to one
character \(\chi_i\). The three restrictions are distinct, since two
ambient characters agree on \(\mathcal X\) exactly when they coincide
or differ by \(\psi\).

Mark the groups with auxiliary index \(v_*\), any dyadic index,
spatial index in \(\mathcal X\), and any inner index \((a,c)\in[m]^2\).
Include all \(\ell\) tag positions of each group. Their number is
\(\ell K(s/2)b=(n-M)/(2R)\) on each axis.

## The native Gram on these coordinates

Let \(B\) be the core operator on the normalized tag constants.
The tag contrasts already have squared scale \(n\). In physical
coordinates the missing row Gram is \(L_r\otimes J_\ell\), where
\(\ell L_r=nI_G-BB^{\mathsf T}\). The column formula uses
\(\ell L_c=nI_G-B^{\mathsf T}B\). Both group Grams have diagonal \(M\),
since each physical row or column has \(n-M\) sign entries.

Use \(D_{(a,c),(a',c')}=A_{a,c'}A_{a',c}\) for the symmetric inner
Hadamard matrix built from the order-\(m\) matrix \(A\). It has positive
diagonal and \(D^2=bI\). Let \(u,v,w\) be the weights of the three
outer coefficients \(U,V,W\). The fourth coefficient \(F\) uses the
specified vacant auxiliary masks on the low dyadic levels and vanishes
on the high levels. Its row and column support counts are
\(z=g-u-v-w\), since the three other supports are disjoint and have
constant counts on both axes. We use the masks and their layer signs
without assuming that \(F\) is an orthogonal design coefficient.

Write the outer decomposition of \(B\) as \(\sum_i T_i\otimes Z_i\).
Every auxiliary block in \(Z_i\), up to its scalar sign, is one of
\[
 -H_s\otimes D,\qquad
 \ell p_1q_1^{\mathsf T}\otimes D,\qquad
 \ell p_2q_2^{\mathsf T}\otimes D-2P,\qquad
 \ell p_3q_3^{\mathsf T}\otimes D,
 \qquad P=T\otimes I_b ,
\]
where \(T\) swaps the two spatial coordinates. For any two such blocks
\(C,E\), the restriction of \(CE^{\mathsf T}\) to
\(\mathcal X\times[m]^2\) is symmetric. To check this, the product of
two different rank-one spatial terms is zero. A product with \(H_s\)
reduces to a scalar times \(q_i p_i^{\mathsf T}\) or its transpose,
since both characters in a pair have the same \(H_s\) eigenvalue.
These products are symmetric on \(\mathcal X\). A product with \(P\)
uses \(p_iq_i^{\mathsf T}T=p_ip_i^{\mathsf T}\) or its transpose.
Also \(T\) commutes with \(H_s\). The inner factors are scalar
multiples of \(I_b\) or \(D\), both symmetric. The transposed blocks
have the same properties, with \(p_i,q_i\) interchanged.

At auxiliary position \((v_*,v_*)\), the block of \(Z_iZ_j^{\mathsf T}\)
is a sum of the products just checked. It equals the corresponding
block of \(Z_jZ_i^{\mathsf T}\) on our spatial set. Consequently all
mixed dyadic levels cancel by
\(T_iT_j^{\mathsf T}+T_jT_i^{\mathsf T}=0\).
For the column Gram the same argument uses auxiliary column \(v_*\)
and \(T_i^{\mathsf T}T_j+T_j^{\mathsf T}T_i=0\). The equal-level
terms give an identity factor on \([K]\). Their scalar multiplicities
are the outer support counts \(u,v,w,z\).

Put \(v_1=v,\ v_2=w,\ v_3=z\). On the marked groups both deficits
therefore equal \(I_K\) tensored with
\[
 us b\,I_{\mathcal X}\otimes I_b
 -\ell s b\sum_{i=1}^3 v_i\chi_i\chi_i^{\mathsf T}\otimes I_b
 +4w\,\chi_2\chi_2^{\mathsf T}\otimes D.                 \tag{1}
\]
Indeed the two terms without a shear in a self Gram give
\((usb+4w)I\), and \(n-(usb+4w)=\ell usb\). Squaring a rank-one
block gives \(sb\,p_ip_i^{\mathsf T}\otimes I_b\) before its scalar
and projection. The cross terms in the \(W\) self Gram give
\(-4\ell\,p_2p_2^{\mathsf T}\otimes D\).

Expand \(I_{\mathcal X}=(2/s)\sum_\chi\chi\chi^{\mathsf T}\) over all
characters of \(\mathcal X\). Define \(v_\chi=v_i\) at \(\chi_i\)
and \(v_\chi=0\) elsewhere, and set \(c_\chi=2u-\ell s v_\chi\).
For the character \(\chi\) the required Gram on dyadic and inner
indices is
\[
 I_K\otimes\bigl[c_\chi b I_b+
                  4w\,\mathbf1_{\{\chi=\chi_2\}}D\bigr].          \tag{2}
\]
Here \(u=tsv\sim g\), \(w=o(v)\), and \(0\le z\le E_0=o(v)\)
by the width and support construction. Thus \(c_\chi\ge g/2\) for
all \(\chi\) and all sufficiently large \(n\).

## An exact sign factor for the inner Gram

For \(\chi\ne\chi_2\), take \(Kb\) perpendicular sign rows of length
\(c_\chi b\). This length is a multiple of four and at least \(5Kb\).
We use throughout the uniform partial-frame bound that a sufficiently
large length \(L\) divisible by four admits at least \(L/4\)
perpendicular sign rows.
[Partial frames at every sufficiently large admissible width](partial_row_join.md)

For \(\chi=\chi_2\) write \(Q=c_\chi m\). Choose \(Q'\) within \(8\)
of \(Q/2\) and congruent to \(4w\) modulo eight. The following columns
realize \(I_K\otimes(mQ'I_b+4wD)\). Partition the edges on the \(m\)
labels into \(m-1\) perfect matchings, possible since \(m\) is even.
Write \(\pi\) for the fixed-point-free involution of a matching.
Also use the identity permutation. For each \(a\) the \(m\) values
\(\pi(a)\) exhaust all labels.

For a matching take two independent choices of partial sign frames
on \(Km/2\) row labels, of widths \((Q'+4w)/2\) and \((Q'-4w)/2\).
The row labels are a dyadic index and a matched edge. At row
\((k,a,c)\) take its two frame rows and multiply both by
\(A_{\pi(a),c}\). In the second segment reverse the sign at one
endpoint of each edge. Before the factors from \(A\), rows belonging
to the same vertex have dot product \(Q'\); rows at opposite endpoints
of one edge with the same \(k\) have dot product \(4w\). Distinct
edges or dyadic indices give zero. For the identity bank take \(Km\)
orthogonal rows of length \(Q'+4w\), indexed by \((k,a)\), and multiply
the corresponding row at \((k,a,c)\) by \(A_{a,c}\).

For two labels with the same \(k,a\), the sum over the \(m\) banks is
\[
 Q'\sum_{h=1}^m A_{h,c}A_{h,c'}+4w A_{a,c}A_{a,c'}
       =mQ'\,\mathbf1_{\{c=c'\}}+4wD_{(a,c),(a,c')}.
\]
For \(a\ne a'\) only the bank matching these two vertices contributes,
and it gives \(4w A_{a',c}A_{a,c'}=4wD_{(a,c),(a',c')}\). Across
different dyadic indices every contribution vanishes. Finally append
\(Kb\) perpendicular sign rows of length \(m(Q-Q')\) to obtain (2).

All four widths used for this character are multiples of four by the
choice of \(Q'\) and \(4\mid m\). They are large enough for the stated
frames. In fact \(Q\ge gm/2\), \(4w=o(g)\), and \(K=g/R\). Each of the
two matching segments and the identity bank has length at least
\(5Km\) eventually. The last segment has length at least \(5Kb\).

For each character multiply its sign factor by \(\chi(x)\) on row
\((k,x,a,c)\), then concatenate the factors. Equation (1) gives the
required group Gram. Its diagonal \(M\) shows that the concatenation
has exactly the available border width. Repeat each row on all \(\ell\)
tag positions to realize the physical deficit.

The rational completion of the exact core supplies rational tails with
this same Gram on the marked rows. Equality of Grams allows rational
reflections in the last \(M\) column coordinates to match those tails
to the sign factor. Next use the transposed construction and reflections
in the last \(M\) row coordinates to match the marked column tails.
The second rotation fixes every top row, and the first fixes every core
column. Both preserve the full Gram \(nI\) and the prescribed principal
square. The entries in the rest of the border are rational.
