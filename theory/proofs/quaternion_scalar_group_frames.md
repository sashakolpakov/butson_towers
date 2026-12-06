# Near-full quaternion frames in every long interval

Let $\mathcal S=\{(\pm1\pm i\pm j\pm k)/2\}$, with independent choices of signs. Let $r_{\mathcal S}(m)$ be the maximum number of rows of a quaternion matrix $A$ of width $m$, with entries in $\mathcal S$, satisfying $AA^*=mI$. For fixed $a,e>0$ and every sufficiently large $H$, uniformly for $x\ge0$,

$$
\#\{m\in[x,x+H]\cap\mathbb Z_{>0}:
        m-r_{\mathcal S}(m)>m/(\log H)^a\}
      \ll_{a,e}H/(\log H)^e .
$$

Each such frame with $s$ rows expands to $4s$ orthogonal sign rows at width $4m$, or $2s$ quaternary rows at width $2m$. The extra structure is that every group of four real rows carries the same two quaternion actions as the columns. At odd widths a density-one choice of the full Paley donor also permits one additional quaternion row beyond all its grouped descendants, or two additional complex rows simultaneously. [Additional quaternion row](quaternion_scalar_group_extra_row.md)

## Reading quaternion entries in a sign matrix

Let $I_0,J_0$ be signed permutations with $I_0^2=J_0^2=-I$ and $I_0J_0=-J_0I_0$. They act on coordinate axes in orbits of four. Indeed $I_0,J_0,J_0I_0$ each square to $-I$ and hence none can fix a real coordinate axis. Choose a positive unit vector $v$ on each orbit. In its signed basis $(v,I_0v,J_0v,J_0I_0v)$ the two operators are right multiplication by $i,j$ in the quaternion basis $(1,i,j,k)$.

Suppose a rectangular sign matrix $Y$ intertwines each row action with its corresponding column action. In the chosen bases every $4\times4$ block commutes with right multiplication by both $i$ and $j$. Such a block is left multiplication by its first column, since its value on $1$ determines its values on $i,j,k$. Thus each sign block is $2L_s$ for a unique $s\in\mathcal S$, where $L_s$ denotes left multiplication. If $Y$ has width $4m$ and $YY^{\mathsf T}=4mI$, its quaternion matrix $A$ satisfies $AA^*=mI$: the identity follows from $L_s L_t^{\mathsf T}=L_{s\bar t}$. Conversely this formula expands every rectangular $\mathcal S$-frame into an intertwining sign frame.

## A full terminal frame from Paley

Let $q\equiv3\pmod4$ be a prime power. Choose a nonzero vector $v_L$ on each line of $\mathbb F_q^2$ and let $C_{LK}=\chi(\det(v_L,v_K))$, with $\chi$ the quadratic character and $\chi(0)=0$. Paley's skew conference identity gives $(I+C)(I+C)^{\mathsf T}=(q+1)I$. A determinant-one map $T$ acts by the signed permutation $P_T e_L=\chi(\lambda)e_{TL}$ where $Tv_L=\lambda v_{TL}$. Multiplicativity gives $P_TP_U=P_{TU}$, and determinant preservation gives $P_T^{\mathsf T}CP_T=C$. [Paley's construction](https://doi.org/10.1002/sapm1933121311)

Choose $a,b\in\mathbb F_q$ with $a^2+b^2=-1$. The sets of squares and of $-1$ minus squares both have $(q+1)/2$ elements and must intersect. The matrices

$$
 T_i=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
 T_j=\begin{pmatrix}a&b\\b&-a\end{pmatrix}
$$

have determinant one, square to $-I$, and anticommute. Since $\chi(-1)=-1$, the signed permutation representing $-I$ negates every coordinate. Hence $P_{T_i},P_{T_j}$ are the required two right actions, and $I+C$ commutes with both. Compression gives a full $\mathcal S$-matrix at width $(q+1)/4$.

## Transferring a rectangular tail

In the [scalar-group construction](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products) there are $G=gh$ groups of $\ell$ coordinates and a residual width $M$ with $4\mid M$, $0<M\le G$ and $n=\ell G+M$. Its physical sign matrix $X$ has Gram

$$
 XX^{\mathsf T}=nI-M(I_G\otimes\mathbf1_\ell\mathbf1_\ell^{\mathsf T}).
$$

The dyadic coefficient matrices used to form $X$ commute with both quaternion actions. At order four the coefficients are left multiplications, which commute with every right multiplication. At each doubling the new coefficients are sums of old coefficients tensored with real two-by-two matrices. Both old right actions tensored with $I_2$ still commute with each term. Tensoring further with identities on the Paley and physical coordinates gives the two actions on $X$; their signed permutations of group labels preserve the physical index inside each group. This is the same construction for every triple of design weights. [Paired design and doubling identity](quaternary_scalar_group_frames.md#a-signed-pairing-for-every-design-type)

Take any $s$-row $\mathcal S$-frame at width $M/4$ and expand it to $4s$ sign rows of width $M$. Select $s$ distinct four-element group orbits, possible because $4s\le M\le G$. Assign a different orbit of four donor rows to each. In the signed orbit bases just described, append the same ordered quartet of donor rows at each of the $\ell$ physical indices of its assigned group orbit. Undoing the signed basis change gives one signed tail repeated within each physical row group. The tails contribute $M$ within a group and zero across distinct groups. They restore Gram $nI$ to the retained rows of $X$. The assignment is the identity between two copies of the right quaternion action in these signed bases, so the rectangular sign matrix intertwines both actions. Compressing yields

$$
                    r_{\mathcal S}(n/4)\ \ge\ \ell\,r_{\mathcal S}(M/4).
$$

This permits a fresh choice of orbit bases at every stage. A full terminal Paley donor gives $\ell M/4$ rows at width $n/4$.

The [translated-interval count](quaternary_scalar_group_frames.md#intervals-arbitrarily-far-from-the-origin) depends only on the parameters $n,\ell,G,M$ and the retained proportion $\ell M/n$. Its terminal prime-pair construction has $M=q+1$ as above. At a preceding stage the transfer just proved multiplies the input proportion by exactly the same factor $\ell M/n$ in its guaranteed lower bound. Thus all unmarked admissible real widths give the same proportion of quaternion rows after compression by four. Explicitly, take dyadic $H<Q\le2H$. The count marks $O_{a,e}(Q/(\log Q)^{e+2})$ residue classes, and every unmarked admissible width has fractional deficit $O_{a,e}((\log Q)^{-a-2})$. Each marked class occurs at most five times in $[4x,4x+4H]$. This gives the assertion for $m=n/4$.

## Independent choices for pairs of complex rows

Write a quaternion as $s=z+jw$ with $z,w\in\mathbb C$. In the right complex basis $(1,j)$ its left multiplication is represented by

$$
 \rho(s)=\begin{pmatrix}z&-\bar w\\w&\bar z\end{pmatrix}.
$$

Replacing $s$ by $2\rho(s)/(1+i)$ produces fourth-root entries and gives a $2s_0$-row complex frame of Gram $2mI$ from $s_0$ quaternion rows. Each quaternion row can independently be multiplied on the left by any of $\{\pm1,\pm i,\pm j,\pm k\}$. This preserves $\mathcal S$ and orthogonality. In the complex frame the choice acts by $\rho(u)$ on the two rows of that quaternion block together. The $8^{s_0}$ choices are distinct as labeled arrays and are monomially equivalent. The independence is between complete pairs of complex rows.

For $g=32$, $h=4$, $\ell=3$, and weights $(29,2,1)$, one has $M=84$ and $n=468$. The exact replay uses a Paley donor of quaternion width $21$ to produce $63$ rows at width $117$. Taking just five donor rows gives $15$ rows at the same width. It checks the integer matrix entries of every block and all four coordinates of the quaternion Gram, as well as the two signed Paley actions at five primes. [Exact tests](../tests/test_quaternary_scalar_group_frames.py)
