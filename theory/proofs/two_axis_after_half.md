# Choosing further columns and rows after the spectral rank passes half

Fix \(0<\eta<13/60\). At every sufficiently large \(4\mid n\) there is a normalized fractional square with \(a\) complete sign rows, \(q\asymp n/\log n\) complete sign columns and exactly \(a+q>n/2\) saturated singular directions. It admits two simultaneous choices. There are \(t\ge n^{13/60-\eta}\) additional row positions, each with its own family of sign words, and a disjoint pool of \(r\gg\sqrt n\) additional column positions with complete sign words. For **every subset on each axis** and every independent suffix choice, their common canonical completion lies in the sign cube and has operator norm \(\sqrt n\). Its rank is exactly the number of prescribed rows plus the number of prescribed columns. Earlier lines can be kept fixed throughout, with the additions on either axis interleaved in any order.

The pool is drawn from a larger set of \(q\) orthogonal sign columns. All \(q\) can be installed in one further stage, optionally after making any of the individual selections. There is also a sequence of nested stages, on the same primary data, that doubles the column count \(\Theta_\eta(\log n)\) times after the first crossing. Every individual pool has size \(\gg\sqrt n\), including at the earliest post-crossing stage.

## The two Walsh factors and the common data

Use the construction and notation of [Further sign rows after half the singular directions are fixed](diffusion_across_half.md#installing-further-ordinary-rows-after-crossing-half). Its larger source here is
\[
               W_M\otimes W_N\otimes W_L\otimes H_K\otimes H_z .
\]
The \(W_N\) factor is new and independent of \(W_L\). Explicitly \(D=n^{1-\eta/4}\), \(M\) is the least dyadic integer at least \(10^5\log n\), and \(N\) is the largest dyadic integer at most \(n^{\eta/8}\). Keep \(L,K\asymp n^{13/60-\eta/2}\), the same \(Q=n^{o(1)}\), and the fixed-radical prime progression, enlarging its modulus to \(MNLKQ/h\). This has exponent \(13/30-7\eta/8+o(1)\). In the interval of length \(D/h\) the available exponent in its length divided by the totient is at least \(17/30+5\eta/8-o(1)\). The smooth-modulus and zero-free-region conditions still hold with \(\epsilon=\eta/4\), exactly as in the linked proof. Consequently \(a+b=n,\ 2D\le d=b-a<4D,\ Q\mid z\). The row construction, including its estimate \(t\asymp n^{13/60-3\eta/4}\), only requires the \(L,K\) coordinates and fresh \((L,K)\)-slices. Take the pivots at tag zero in both new coordinates. Choose each omitted mate by changing only the \(M\)-tag row. Choose the marker \(j_0\) at a nonzero \(M\)-tag column and place all possible suffix flips outside the entire \(M\)-tag-zero slice. This reserves \(O((t^2+1)LK)=o(d)\) fixed columns and leaves \(\asymp n/L\) variable fibers as before. In particular each mate agrees with every version of its pivot suffix on the entire largest slice. [Chen–Gupta–Li, Corollary 1.4](https://arxiv.org/html/2507.08296v2#S1) · [Thorner–Zaman, Section 3.1](https://arxiv.org/pdf/2108.10878#page=6)

Write \(N=2^s\). Let \(J_i\), \(0\le i\le s\), consist of the columns at \(M\)-tag zero and with the last \(s-i\) bits of the \(N\)-tag column zero. Fix \(i<s\), abbreviate \(J=J_i,\ \Lambda=J_{i+1}\setminus J,\ q=|J|=|\Lambda|\), and put \(m=M2^{s-i}\). Then \(mq=b\) and
\[
    q\ge b/(MN)\gg n^{1-\eta/8}/\log n,\qquad d\log n=o(q).
\]
Every \(a+q\) already exceeds \(n/2\). The largest split, \(i=s-1\), gives \(q=b/(2M)\asymp n/\log n\). The \(q\) donor row classes relative to \(J\) each have \(m\) members, with identical raw traces \(w_g\), orthogonal of squared norm \(q\) across classes. They vary only in their \(M\)-tag and the last \(s-i\) bits of their \(N\)-tag. Since the different pivots have distinct \(K\)-labels, there is at most one per class. A pivot class has only the pivot retained at the baseline. The individual row-orientation signs at the marker \(j_0\) sum to zero in each full class before the special pivot reversals, because its \(M\)-tag column is nonzero.

Choose the omitted donor labels with some care. A coarse class of size \(MN\) has fixed \(L,K,z\) labels. All forced exclusions by \(L,K\) are therefore complete coarse classes, except that the single pivot in each pivot class is retained. The total forced omissions cost at most \((t+1)(b/L+b/K)<d/2\) eventually. Allocate the remaining omission budget to full coarse classes. If a remainder \(0<u<MN\) is left, allocate one full class fewer and instead omit \(\lfloor(MN+u)/2\rfloor\) and \(\lceil(MN+u)/2\rceil\) rows of two fresh classes. This is possible because the remaining budget is \(\asymp d\gg MN\) and many coarse classes are still available. Distribute each partial occupancy as evenly as possible among its \(N\) tag-row labels, taking at least \(M/2\) of the \(M\) rows at each label. At every slice, all classes of size \(m\) in these two coarser classes consequently have at least \(m/2\) omissions. In a pivot coarse class the smaller classes have either \(m\) or \(m-1\) omissions, decreasing only to \(m-2\) if its mate is installed. Every other finer class is either full or empty on the omitted side. Thus at every endpoint and every level, every uninstalled donor row belongs to a class with
\[
                      s_g\ge m/2-2 .
\]

Fix the columns on all of \(J_s\) using \([-B_{J_s};\,T_{J_s};\,(D_1)_{J_s}]\) in vertically stacked notation. Here \(B\) consists of the signed retained larger rows, \(D_1\) contains all the omitted larger rows including the oriented mates, and \(T_{J_s}\) uses distinct columns of \(H_a\) with independent column signs. At every smaller slice use the restriction of these very same columns. The native heads \(A\) are matched to the retained labels by one permutation. For each \(J_i\), the baseline canonical entry estimates in the linked proof now hold with \(m\) in place of \(M\). Their failure probabilities are summable over the \(s+1=O(\log n)\) slices because \(m^2\le(MN)^2=o(n^{1/2})\) in the permutation bound, and \(m\ge10^5\log n\) in the signing bound. The elementary permutation estimates below are imposed in the same draw. Thus we can use a single matching and a single signing. At every reference center, for every subset of the extra rows and every word choice, the slack outside the prescribed cells is at least \(1/4\) for large \(n\). In fact the middle rows have absolute value at most \(3/4\) as in the linked estimate. On an uninstalled donor row write \(s=s_g\). Larger-panel entries have magnitude at most \((s+2)q/(a+sq)<3/5\). Smaller-panel entries are bounded by \((m-s)q/(a+sq)<2/5\), since \(s\ge m/2-2\), \(mq=b\), and \(b/a\to1\). Its complete row and column words agree with those at every larger slice whenever the prescribed sets and word choices are nested.

## The residual matrix

Let \(P\) be the installed rows, \(E=[T_J;(D_0)_J]\) the unused-row restrictions of the fixed columns, and \(G=E^{\mathsf T}E=aI+(D_0)_J^{\mathsf T}(D_0)_J\). Let \(s_g\) count the remaining omitted donor rows in class \(g\). For \(l\notin J\) put
\[
 C_l=-P_J^{\mathsf T}P_l=\sum_g c_g(l)w_g^{\mathsf T}.
\]
The canonical center \(X\) and the residual operator \(R=nI-X^{\mathsf T}X\) satisfy, for physical indices \(l,j\notin J\),
\[
 R_{lj}=n\delta_{lj}-P_l^{\mathsf T}P_j-C_l^{\mathsf T}G^{-1}C_j,\qquad
 C_l^{\mathsf T}G^{-1}C_j=q\sum_g\frac{c_g(l)c_g(j)}{a+s_gq}.
 \tag{1}
\]
In particular \(|c_g(l)|\le m+2\) on either panel, since the class contains \(m\) rows and at most one replacement. Installing an extra row changes one \(s_g\) by \(-1\), changes each \(c_g(l)\) in that class by a sign, and changes \(P_l^{\mathsf T}P_j\) by a sign. From (1) the absolute change in *every* \(R_{lj}\) is at most
\[
  1+(2m+5)q/a+(m+2)^2q^2/a^2\le 40
\]
for large \(n\), since \(mq=b\) and \(b/a\to1\). Relative to the no-extra-row center, all later residual entries therefore differ by at most \(40t\), uniformly over the suffixes.

Every proposed set \(S\subset\Lambda\) has \(R_{SS}\succeq aI\) before adding its columns. Indeed \(F_S=[T_S;(D_0)_S]\) gives their free-row values and \(E^{\mathsf T}F_S=C_S\) by orthogonality to the old columns. Their residual Gram is
\[
 \begin{split}
 R_{SS}&=F_S^{\mathsf T}(I-EG^{-1}E^{\mathsf T})F_S\\
 &=aI+(D_0)_S^{\mathsf T}
  \bigl(I-(D_0)_JG^{-1}(D_0)_J^{\mathsf T}\bigr)(D_0)_S\succeq aI .
 \end{split}
 \tag{2}
\]
Here \(T_J^{\mathsf T}T_S=0\), and the middle operator is positive semidefinite by \(G=aI+(D_0)_J^{\mathsf T}(D_0)_J\). This holds at every row choice even for \(S=\Lambda\).

## Bounds before the extra rows

In the next estimates \(P=[A,-B]\) consists only of the \(a\) native rows. All Euclidean norms of vectors over \(\Lambda\) omit the diagonal index \(\ell=j\), when present.

First take a column \(j\) of the larger panel. For \(\ell\in\Lambda,\ell\ne j\), the native product \(P_\ell^{\mathsf T}P_j\) is the negative of the product of the omitted donor columns at \(\ell,j\). Thus its magnitude is at most \(d\), and the squared norm over \(\Lambda\) is at most \(bd\) by Bessel's inequality for the larger Hadamard matrix. At baseline \(|c_g(j)|\le s_g\) on the larger panel, so \(\|C_j\|^2\le qmd=bd\). Also \(\|C_\Lambda\|_{\rm op}=\|P_J^{\mathsf T}P_\Lambda\|_{\rm op}\le b\). Hence the projection correction in (1) has Euclidean norm at most \((b/a)\sqrt{bd}\) over \(\Lambda\) and magnitude at most \(bd/a\) at each entry.

At the special smaller marker \(c\), the same conclusions hold with absolute constant factors. On all native labels, \(P_c=\mathbf1\). The vector of raw larger-row orientation signs giving \(P_\Lambda^{\mathsf T}\mathbf1\) coincides, up to a common minus, with the physical donor column \(j_0\) except for the \(d\) omitted entries and at most \(t\) signs reversed at pivots. Since \(j_0\notin\Lambda\), Bessel bounds the squared norm by \(b(d+4t)\), and each magnitude is at most \(d+2t\). For the correction, summing the nontrivial marker character in each tag class gives \(\|C_c\|^2\le9bd\), as in the linked proof. Uniformly for the larger panel and for \(c\), (1) has therefore given
\[
 \sum_{\substack{\ell\in\Lambda\\ \ell\ne j}}R_{\ell j}^2\le 100nd,
 \qquad
 \max_{\substack{\ell\in\Lambda\\ \ell\ne j}}|R_{\ell j}|\le 10d .
 \tag{3}
\]

For each other smaller column \(j\), \(z=P_j\) is a uniform permutation of a balanced sign word. The whole vector in (1) is
\[
  R_{\Lambda j}=Kz,\qquad
  K=-P_\Lambda^{\mathsf T}+C_\Lambda^{\mathsf T}G^{-1}P_J^{\mathsf T},
 \qquad \|K\|_{\rm op}\le \sqrt b(1+b/a)\le3\sqrt n .
\]
The indexing of \(B\), its signs, and \(K\) are fixed independently of the matching. A uniform balanced \(z\) has the law of independent fair signs conditioned on balance, an event with probability at least \(c/\sqrt a\) by the central binomial estimate. For each unit \(v\in\mathbb R^q\), Hoeffding gives
\[
  \Pr(|v^{\mathsf T}Kz|\ge x)\le C_2\sqrt a\,\exp(-x^2/(18n)).
\]
A \(1/2\)-net of the unit sphere in \(\mathbb R^q\) has size at most \(5^q\), by the disjoint-ball volume estimate. The supremum over the sphere is at most twice the maximum on the net. Taking \(x=12\sqrt{nq}\) on the net, and \(x=18\sqrt{n\log n}\) on the coordinate vectors, gives simultaneously
\[
 \|R_{\Lambda j}\|\le24\sqrt{nq},\qquad
 \max_{\ell\in\Lambda}|R_{\ell j}|\le18\sqrt{n\log n}
 \tag{4}
\]
for all ordinary smaller \(j\) and all the \(O(\log n)\) slices with probability tending to one. Neither this union bound nor the earlier baseline entry estimates require the different small columns to be independent.

## Selecting a pool that works for all subsets

Independently keep each \(\ell\in\Lambda\) with probability \(p_*=10^{-5}\sqrt n/q\), giving a pool \(S_0\). For each physical \(j\notin J\) let
\[
 Z_j=\sum_{\substack{\ell\in S_0\\ \ell\ne j}} |R_{\ell j}|
\]
at the no-extra-row center. At an ordinary smaller \(j\), (4) and Cauchy–Schwarz give \(\mathbb EZ_j\le24p_*q\sqrt n<n/1000\). For larger \(j\) and the smaller marker, (3) instead gives \(10p_*\sqrt{qnd}=o(n)\). Thus all expectations are at most \(n/1000\) eventually. Every summand is bounded by \(30d\) since \(d\gg\sqrt{n\log n}\), and the variance sum is at most \(30d\mathbb E Z_j\). Bernstein's inequality gives
\[
 \Pr(Z_j>n/300)\le\exp(-c_3 n/d).
\]
Here \(n/d\gg\log n\), and \(p_*<1\) even on the smallest slice. Each pool has expected size \(10^{-5}\sqrt n\). A union bound covers every physical column and every stage. The binomial size of each pool simultaneously lies between \(p_*q/2\) and \(2p_*q\), with probability tending to one, by the binomial tail bound. Fix such pools.

For a reference center after any allowable row choices, (1) and the preceding uniform change estimate add at most \(40t\,|S_0|=o(n)\) to any of these sums, since \(t=o(\sqrt n)\). We have therefore fixed, independently of subsequent row choices and without a union bound over subsets, pools such that
\[
  \sum_{\substack{\ell\in S_0\\ \ell\ne j}}|R_{\ell j}|\le n/200
                \qquad (j\notin J).
 \tag{5}
\]
For any \(S\subset S_0\), the diagonal entries of \(R_{SS}\) are at least \(a\) by (2), and its off-diagonal column sums are at most \(n/200\). Symmetry gives the same row bounds. The triangle inequality in the row of maximum absolute input gives \(\|R_{SS}^{-1}\|_\infty\le1/(a-n/200)\), hence \(\|R_{SS}^{-1}\|_1\le4/n\).

The canonical completion after adding those columns with their given full sign words \(W_S\) is
\[
 X'=X+(W_S-Xe_S)R_{SS}^{-1}e_S^{\mathsf T}R .
 \tag{6}
\]
Indeed \(W_S-Xe_S\) is orthogonal to the old left space because the prescribed row entries agree and the columns are orthogonal to \(W_J\). Its Gram is \(R_{SS}\), and \((Re_S)^{\mathsf T}Re_S=nR_{SS}\), since \(R/n\) is a projection. Formula (6) installs the requested columns, fixes the old actions, and adds a \(\sqrt n\)-scaled partial isometry of rank \(|S|\). At any still unprescribed column \(j\notin J\cup S\), all entries of \(W_S-Xe_S\) have magnitude at most two. Equations (5) and (6) bound each change by
\[
     2\|R_{SS}^{-1}\|_1\,\|R_{Sj}\|_1
      \le 2(4/n)(n/200)=1/25.
\]
The pre-existing slack was at least \(1/4\). Thus the new square stays in the cube, with slack at least \(1/5\) in every unprescribed cell. This estimate proves the independent selections on both axes. It also explains why using only \(\max|R_{\ell j}|=O(d)\) loses most of the selectable columns. Equations (3) and (4) bound the aggregate correlations needed in (6).

## Reaching the choices

At every level use the same normalization at a native row and a column of \(J_0\). In the canonical completion, the old and new action spaces are nested whenever one adds lines or passes from \(J\cup S\) to the larger set \(J_{i+1}\supset J\cup S\). The new center minus the old one is a scaled partial isometry on the two orthogonal increments. The straight chord, and the rank-at-least-two Brownian rotation along that chord from the linked proof, preserve both old actions, the cube, and pathwise monotonicity of both Grams. The perturbation can use the displayed slack \(1/5\) at a pool endpoint. Rank-one steps use the chord. Start at the normalized one-row, one-column center and reach the \(J_0\) baseline in one stage. Thereafter rows and pool columns may be installed individually in any order. On choosing to install the remaining columns of \(\Lambda\) together, the next stage again has its own pool of independently selectable columns. The last nested slice has \(b/M\asymp n/\log n\) complete sign columns.

The remaining entries here are fractional. A second diffusion can sign them while keeping selected rows and columns perpendicular to every other line. [Rounding on both axes](sign_rounding_after_half.md)
