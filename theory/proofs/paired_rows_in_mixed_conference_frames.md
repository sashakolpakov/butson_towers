# Choosing reciprocal pairs in a mixed conference frame

Fix a real symmetric conference matrix \(C\) of order \(a\), a real Hadamard matrix \(H\) of order \(h\), and a nonempty proper selection \(K\) of \(k\) rows of \(H\). Let \(V\) consist of the \(v=h-k\) omitted rows. Assume \(a=h+k\) and \(N=a+2h\equiv2\pmod4\). The native rows and the two possible outside heads at physical column \(c\) are
\[
 P=[A\mid B],\quad A=C+iI,\quad
 B=\begin{pmatrix}H&H\\K&-K\end{pmatrix},\qquad
 e_c^\pm=(H_{:c}^{\mathsf T},\,\pm K_{:c}^{\mathsf T}).
\]
An eligible row has entries in \(\mu_4=\{1,i,-1,-i\}\) and is perpendicular to \(P\). Each completion has exactly one row with each of these heads, after fixing phases and order. We work in those physical gauges. [Proof of the head classification](forced_reciprocal_heads_in_mixed_frames.md#all-possible-outside-heads)

## One row determines its partner

For any head \(e\), the shortest complex row with that head perpendicular to \(P\) is
\[
 m(e)=\left(e,-\frac{eA^*B}{2h}\right).
\]
Indeed \(BB^*=2hI\), and all differences from this row have zero head and tail in the orthogonal complement of the rows of \(B\). Using \(A^*A=aI\) we get
\(\langle m(e),y\rangle=(N/(2h))\langle e,f\rangle\) for every row \(y\) with head \(f\) perpendicular to \(P\). Our inner product is linear in its first argument.

Put \(s_c=m(e_c^++e_c^-)\). Against either outside head at \(j\) its inner product with the eligible row is \(N\delta_{cj}\), and \(\langle s_c,s_j\rangle=2N\delta_{cj}\). In a completed square the outside rows form an orthogonal basis of the complement of \(P\). Expanding \(s_c\) in that basis gives
\[
                         u_c^++u_c^-=s_c .
\]
The formula also constructs a pair before a square is known. Check whether \(s_c\in(1+i)\mathbb Z[i]^N\). If this fails, two fourth-root rows cannot sum to \(s_c\). If it holds, take **any** eligible \(u\) with head \(e_c^+\). Each entry of \(s_c-u\) is a Gaussian integer nonzero modulo \(1+i\). Its squared norm is therefore at least one. On the other hand,
\[
                  \|s_c-u\|^2=2N+N-2N=N .
\]
Every entry must have norm one. The resulting row has head \(e_c^-\); it is perpendicular to \(P\) and to \(u\). Subtracting from \(s_c\) again returns the original row. For a finite test one may immediately require every entry of \(s_c\) to belong to \(\mu_4+\mu_4=\{0,\pm2,\pm2i,\pm1\pm i\}\).

For \(c\ne j\), the four cross scores between \((u_c,s_c-u_c)\) and \((u_j,s_j-u_j)\) equal \(\langle u_c,u_j\rangle\) with signs \(+,-,-,+\). Thus one perpendicular representative per pair suffices. Even \(h-1\) compatible pairs suffice since the resulting prefix lacks only two rows. Alternatively, \(h-2\) pairs and one compatible row at a remaining head suffice. [Completion with at most three missing rows](quaternary_adjacent_column_completion.md)

In a full square the imaginary support choices at different positive
heads form an undirected graph. Distinct completions can differ in rank
one only if \(m\) is a sum of two squares. A simultaneous rank-two
switch is already attainable at width 14.
[Multihead constraints and a switch preserving the specified frame](simultaneous_changes_in_mixed_conference_frames.md)

## How much of a single family can vary?

The pair identity restricts **all eligible rows** at a head, including
rows never used by a given square. If a square exists, its pair sum
\(s_c\) is even in the Gaussian integers. The preceding norm argument
then gives a valid partner \(s_c-u\) for *each* eligible \(u\).

The head of \(s_c\) is \((2H_{:c}^{\mathsf T},0)\). Hence its tail
has squared norm \(2N-4h=2a\). Its imaginary part is \(+1\) on both
legs at \(c\) and zero elsewhere, by the formula for \(m\). At those
two markers it must equal \(i\pm1\). Each other entry is \(0\) or
\(\pm2\). Thus exactly \((a-2)/2\) off-marker tail entries of \(s_c\)
are \(\pm2\). At each such site **every** eligible plus row has the
same real sign, namely half the pair sum. Even two different values
at that site force its pair sum to vanish.

Within a physical pair, the sum of the two entries of the plus row
is prescribed. A variation in one leg therefore entails variation in
the other. Consequently the number \(u\) of off-marker pairs on which
some two eligible rows differ satisfies
\[
                      u\le h-1-(a-2)/4 .
\]
Different pairs may be witnessed by different choices. Shrinking the
advertised list after fixing the frame cannot reverse an exclusion
proved from other eligible rows of that same frame.

This rules out a square for the construction that permits signs to
be reversed on almost every outer site of a marked row. Its variable
pairs number \((1-o(1))h\), while \(a=2h-o(h)\). In the width-3498
replay, all but one of 108 available Walsh slices are optional. Their
856 pairs already exceed the permitted 853. A replacement donor
must enforce fixed entries even on choices that were not used in
the replay. [Marked families and the donor construction](anchored_rows_in_mixed_conference_frames.md) ·
[Finite comparison](../tests/test_anchored_mixed_conference_rows.py)

## A conference column cannot supply the upper signs of a head

There is a stronger test that applies even to a family containing
only one row. Write \(S\) for the tail of \(s_c\). The preceding
entry count gives the *exact* real \(\ell^1\) norm
\[
                 \|\Re S\|_1=2\,(a-2)/2+2=a .
\]
Let \(x=H_{:c}\), let \(C_{\mathrm{up},p}\) be the first \(h\)
entries of conference column \(p\), and let \(b_*\) be row \(p\)
of \(B\). From the minimum-norm formula for \(s_c\) and
\(BB^{\mathsf T}=2hI\),
\[
             \Re S\, b_*^{\mathsf T}
                  =-2x^{\mathsf T} C_{\mathrm{up},p}.
\]
Every entry of \(b_*\) is a sign. Hence every outside head in an
extending frame must pass, simultaneously for every native axis,
\[
                       2|x^{\mathsf T} C_{\mathrm{up},p}|\le a .
\]
For a lower axis \(p\) all \(h\) entries of \(C_{\mathrm{up},p}\)
are signs. Even after choosing its overall sign, this column must
differ from \(x\) in at least \(\lceil v/4\rceil\) places.
An upper axis has a zero on the diagonal, so on its other \(h-1\)
coordinates the analogous inequality is
\(h-1-2t\le a/2\), with \(t\) the smaller distance to the two signs
of the punctured column.

For a lower axis the bound improves to \(2|x^{\mathsf T}
C_{\mathrm{up},p}|\le a-2\). To see this, take the two perpendicular
representatives \(u,s_c-u\). Every off-marker coordinate contributes
a real number to their mutual product: the two entries coincide at
a nonzero sum and are opposites at a zero sum. At the two markers,
their two-by-two tail cell has one \(i\) per column and per row,
since both the row and column pair sums have imaginary part one.
The other two entries are real signs. The imaginary part of the
mutual product vanishes only if those signs are equal. Thus the two
marker entries of \(\Re S\) are equal. A lower row \(b_*=(b,-b)\)
cancels their contributions. The other coordinates have total real
absolute value \(a-2\). This proves the sharper bound. In the
two-by-two Walsh cell test it also excludes the diagonal case
\(P_{cc}=0,\ |Q_{cc}|=1\) at every head of a completing frame.

In particular, an exactly aligned lower conference axis already
excludes a square for \(v>0\), irrespective of how many tail entries
are fixed. Changing one additional upper coordinate still excludes
a square when \(2(h-2)>a-2\). At the every-width parameters, repairs
to these particular upper heads must change a growing number of
coordinates. This test concerns the frame with a real donor panel
and mandatory reciprocal heads. [Classification of all heads](forced_reciprocal_heads_in_mixed_frames.md) ·
[One- and two-marker constructions](anchored_rows_in_mixed_conference_frames.md)

## Choosing a basis of the omitted columns

There is a second reduction when \(v\) is small. Write \(m_c=m(e_c^+)\) and \(u_c=m_c+z_c\). The possible variations \(z_c\) are perpendicular to all \(m_j\); their first \(a\) entries vanish. For any set of eligible plus rows, perpendicularity is exactly the system
\[
             \langle z_c,z_j\rangle
                  =\frac{N}{2h}(V^{\mathsf T}V)_{cj}.
\]
Indeed the Gram of the minimum rows is \(N(hI+K^{\mathsf T}K)/(2h)\) and \(K^{\mathsf T}K+V^{\mathsf T}V=hI\).

Choose any \(v\) indices \(T\) for which \(V_T=V[:,T]\) is invertible, and set \(L=V_T^{-1}V\). Choose mutually perpendicular eligible plus rows \(u_j\) for \(j\in T\). Their deviations have exactly the prescribed Gram on \(T\). Every other deviation in a square is then forced, giving
\[
           \widehat u_c=m_c+\sum_{j\in T} L_{jc}(u_j-m_j).
\]
To see uniqueness, the prescribed Gram gives squared norm zero to the difference between \(z_c\) and that linear combination. Conversely the interpolated deviations have the prescribed Gram everywhere. The \(\widehat u_c\) therefore have perpendicular rows of squared length \(N\) and their prescribed heads. Test whether their entries are fourth roots. If they are, and the \(s_c\) pass the Gaussian test, appending them and their partners gives a square. Every square occurs exactly once as the tuple on \(T\) varies. This test lists only \(v\) single-head pools.

Sometimes the entry test follows in advance from the donors. Suppose \(L\) is integral and each \(m_c-\sum_jL_{jc}m_j\) belongs to \((1+i)\mathbb Z[i]^N\). Every column of \(L\) has odd sum, by reducing \(V_T L_{:c}=V_{:c}\) modulo two. All fourth roots are one modulo \(1+i\). Thus every entry of \(\widehat u_c\) is a Gaussian integer nonzero modulo \(1+i\), and its row norm forces it to be a fourth root. If the pair sums also pass, **every perpendicular choice on the basis gives a square**. Whether such a choice exists remains a separate question.

For integral \(L\), the congruence on the offsets is necessary for a square as well: subtract the integral combination of its basis rows from its \(c\)-th row and reduce modulo \(1+i\). Under these donor conditions one can apply the sampling test to just the basis. If its pools are nonempty, let \(p_{ij}\) be the fraction of conflicting choices at basis positions \(i,j\). A single independent draw on the basis gives a square with probability at least \(1-\sum_{i<j}p_{ij}\). If the incident sums are at most \(1/4\), redrawing the endpoints of conflicting pairs succeeds almost surely with at most \(4\sum_{i<j}p_{ij}\le v/2\) redraws in expectation. Both statements are conditional on the specified donors and pools. [Pair resampling proof](sections_of_sign_tensors.md#when-a-row-dependent-section-works)

At width 14 the order-six conference and the four-column Hadamard from the Paley square leave two omitted rows. Each of two independent omitted columns has two eligible plus rows. Precisely two of the four choices are perpendicular, and both extend by integral interpolation. The exact chance of drawing a square by independent uniform choices on the basis is \(1/2\). On all eight physical heads the same two squares occur among \(2^8\) choices, giving probability \(1/128\). Changing the sign of one coordinate of the conference donor can already invalidate the pair sums. [Exact constructor](../code/mixed_conference_pairs.py) · [Independent comparisons](../tests/test_mixed_conference_pairs.py)

## When a row has only one imaginary entry

For an eligible row with real canonical head \(e_c^\sigma\), let \(g,g'\) be the imaginary parts of its two physical tail halves. Put \(\lambda=(1+\sigma)/2\) and let \(\delta_c\) be the unit coordinate vector. The native equations give
\[
      g=\lambda\delta_c+t,\qquad g'=(1-\lambda)\delta_c-t,\qquad Kt=0 .
\]
Indeed \(H(g+g')=H\delta_c\) and \(K(g-g')=\sigma K\delta_c\). At \(c\) exactly one entry is \(+i\). Away from \(c\) the two imaginary parts are opposite, each in \(\{0,\pm1\}\). If they are nonzero at \(d\) off-marker positions, the row has \(1+2d\) imaginary entries. Its real tail \(r\) therefore has squared norm \(2h-1-2d\). The real native equation and \(BB^*=2hI\) give
\[
        a(a-1)=\|Ce_c^{\sigma\,\mathsf T}\|^2
            =\|Br^{\mathsf T}\|^2\le 2h(2h-1-2d).
\]
Substituting \(a=2h-v\) yields \(d\le v-v(v+1)/(4h)<v\). The marker may have moved to the other half, in which case \(t_c\ne0\). Counting that position too gives \(|\operatorname{supp}t|\le d+1\le v\). Consequently, if every set of at most \(v\) columns of \(K\) is independent, **every eligible row**, even in a frame with no completion, has its only imaginary entry \(+i\) at the canonical physical tail coordinate. In particular it cannot have moved to the other half.

One can check a sufficient condition without enumerating such column sets. Put \(\mu=\max_{i\ne j}|(V^{\mathsf T}V)_{ij}|\). For \(Kt=0\) we have \(V^{\mathsf T}Vt=ht\). Taking a largest entry in absolute value yields \(h-v\le \mu(|\operatorname{supp}t|-1)\) for every nonzero \(t\). Therefore \(\mu(v-1)<h-v\) suffices. This support test concerns one chosen donor frame. The pairing and interpolation results above do not require it.
