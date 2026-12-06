# Extending a thick conference frame at prescribed reciprocal heads

Let $N=2m$. For every fixed $A>0$ and every sufficiently large odd $m$, there is a quaternary frame with $a=N/2-O_A(N/(\log N)^A)$ fixed native rows and $s=\lfloor\log_2\log N\rfloor$ further positions. Each position has a specified real head and at least $\exp(N/(\log N)^{O_A(1)})$ fourth-root rows with that head. Choosing one row at each position independently gives $a+s$ mutually perpendicular rows. Both native donors constructed here are uncompletable at the stated widths. Their prescribed heads correlate too strongly with a conference column. Even the version in which every eligible row agrees on almost all tail sites has this obstruction. The theorem gives independently selectable partial rows below half-height. At the real order $2N=4m$, the same construction gives $2a$ fixed sign rows and $2s$ independently selectable additional positions. The two real positions may choose their rows separately. A second parameter choice below gives $c\log N$ additional complex positions and a power saving in the distance to half-height.

## Which head can be extended?

Use the [mixed frame](forced_reciprocal_heads_in_mixed_frames.md) with native panel $[C+iI\mid B]$, $B=[H,H;K,-K]$ in block notation. Here $C$ is symmetric conference of order $a$, $H$ is real Hadamard of order $h$, $K$ consists of $k=a-h$ of its rows, $v=h-k$, and $N=a+2h$. Rows of $K$ are indexed by the lower $k$ native labels. A positive reciprocal head at physical pair $c$ is $e=(H[:,c],K[:,c])$.

Suppose this head has the form $e=\mu(C[:,p]+d\,\mathbf e_p)$ for a lower index $p$ and signs $\mu,d$. Write $b_p$ for the corresponding row of $K$. Then
\[
     Ce=d e+\mu(a-2)\mathbf e_p,
     \qquad b_p(c)=\mu d.
\]
If a real sign word $r$ of length $h$ has $r(c)=d$ and $Kr^\mathsf T=-\mu(a-2)\mathbf e_p/2$ in the lower indices, the row
\[
         [\ e^\mathsf T\mid r+(i-d)\mathbf e_c^\mathsf T\mid -r\ ]
         \tag{1}
\]
is flat and perpendicular to all native rows. Indeed its tail sum is $(i-d)\mathbf e_c^\mathsf T$, and the lower tail difference sends $2r^\mathsf T+(i-d)\mathbf e_c$ to $-\mu(a-2)\mathbf e_p+(i-d)K[:,c]$. Together these cancel the head products.

Construct $r$ from $-\mu b_p$ by reversing its signs on a set $F$ containing $c$. The required size is
\[
      q=|F|=(v+2)/4=(m-(a-1))/2.
\]
For every other retained row $b$, one needs $\sum_{j\in F}b(j)b_p(j)=0$. This is a condition on which donor rows to keep. We shall choose those rows after specifying the allowed shape of $F$.

For two distinct anchors $p_i,p_j$ suppose $r_i\cdot r_j=0$ and each reversal set contains both marker columns $c_i,c_j$. Then $r_i(c_j)=r_j(c_i)=\mu_i\mu_j C_{p_i p_j}$. Their real heads have inner product $(d_i+d_j)\mu_i\mu_j C_{p_i p_j}$. Expanding (1), the remaining marker terms are $(i-d_i)r_j(c_i)+(-i-d_j)r_i(c_j)$, which cancel that head product. This proves exact compatibility for any reversal sets satisfying these conditions.

There is a parity restriction even if arbitrary quaternary tails are allowed for this particular head. The tail pair sum is zero away from $c$ and equals $-d+i$ at $c$, by the upper $H$ equations. Write the pair difference as $2u+(-d+i)\mathbf e_c^\mathsf T$. Away from $c$, $u$ is its first entry. At $c$, the two possible orderings give $u(c)=d$ or $-i$. Thus $u\in\mu_4^h$ and the lower equations force $Ku^\mathsf T=-\mu(a-2)\mathbf e_p/2$. Put $f=(1+\mu b_p u)/2$ entrywise. Its sum is $q$, and for another retained row $b$, its dot product with $b_pb$ is zero. On the positive half of that sign word $f$ therefore sums to $q/2$. Every real sum of numbers in $\{0,1,(1+i)/2,(1-i)/2\}$ is an integer. Consequently $q$ is even if $k\ge2$. For $a=2\bmod4$ this requires $m=1\bmod4$.

## A second marker for the other odd indices

When $m=3\bmod4$ the preceding parity test excludes a single completed column. Choose disjoint pairs of conference axes for the new positions. For one pair $p,p'$ write $\gamma=C_{p p'}$. Use two reciprocal heads, aligned to different markers $c,c'$,
\[
 e=\mu(C[:,p]+d\mathbf e_p-2\gamma\mathbf e_{p'}),\qquad
 e'=\nu(C[:,p']-d\mathbf e_{p'}-2\gamma\mathbf e_p).
\]
The changes reverse one sign in each completed column. Their relation is
\[
             Ce=d e-2\mu\nu\gamma e'+\mu(a-6)\mathbf e_p .
\]
In particular there is only one exceptional coordinate left, and its required score is smaller by four. Choose $r$ by reversing $-\mu b_p$ on
\[
           q=(v+6)/4=(m-(a-1))/2+1
\]
positions including $c,c'$. Now $q$ is even and $Kr^\mathsf T=-\mu(a-6)\mathbf e_p/2$. The new row is
\[
 [\ e^\mathsf T\mid r+z\mid-r\ ],\qquad
 z=(i-d)\mathbf e_c^\mathsf T+2\mu\nu\gamma\mathbf e_{c'}^\mathsf T .
\]
At $c$ its first leg is $i$; at $c'$ the real sign changes from $-\mu\nu\gamma$ to $\mu\nu\gamma$. The two upper and lower panel equations follow from the displayed identity for $Ce$. Only the primary axis $p$ needs a distinguished lower row.

For completeness, write $e_i=\mu_i C[:,p_i]+u_i$ where $u_i$ is supported on the two axes of its pair. For different slots this gives
$e_i^\mathsf T e_j=\mu_j(Cu_i)_{p_j}+\mu_i(Cu_j)_{p_i}$ by disjointness and $C^\mathsf TC=(a-1)I$. Include all markers in every reversal set. Then $r_j(c_i)=\mu_i\mu_j C_{p_i p_j}$ and $r_j(c'_i)=\nu_i\mu_j C_{p'_i p_j}$, since the axes of pair $i$ differ from those of pair $j$. Consequently
\[
 z_i r_j^\mathsf T=i\mu_i\mu_j C_{p_i p_j}-\mu_j(Cu_i)_{p_j}.
\]
Adding its conjugate with $i,j$ exchanged cancels the head product. Also $z_i z_j^*=0$ by disjoint markers. Thus $r_i\cdot r_j=0$ again suffices for arbitrary cross-slot choices.

## Allocating the columns and rows

Take $H=H_t\otimes H_U\otimes W_V$ with normalized real Hadamard factors; $W_V$ is Walsh, $V$ dyadic, $U=4\bmod8$, and $h=tUV$. Use $b_0=s$ markers in the one-column construction and $b_0=2s$ in the paired construction. They are $(0,0,w_i)$ where $w_1=0$ and $w_2,\ldots,w_{b_0}$ are independent binary vectors. The $b_0-1$ relative sign bits partition the donor rows into $P=2^{b_0-1}$ equal classes. A class contains $V/P$ Walsh row labels.

We may permute and switch the conference axes. Take $b_0$ distinct finite axes in a Paley conference of order $a=p+1$. Form the completed columns $g_i$ (with the mutual sign reversals in the paired case). Conjugate the conference by $G=\operatorname{diag}(g_1)$. The words $Gg_i$ have exactly the required forms, with global signs given by the diagonal of $G$ at their own axes. In the paired case the switched entry $C_{pp'}$ acquires the product of the same two diagonal signs. The first word is all ones. Permuting the axes together preserves these assertions. Each relative sign class has
\[
                a/P+O(s\sqrt a+s)
                \tag{2}
\]
conference axes, uniformly in the pattern. Outside infinity and the $b_0$ special axes, each nonconstant character of the $b_0-1$ relative bits is a quadratic character of a nonconstant squarefree product of at most $b_0$ distinct linear factors. The factor at $p_1$ is present precisely when the number of other factors is odd. The complete character sum is bounded by $(b_0-1)\sqrt p$; deleting the special axes costs $O(s)$. Expanding a pattern indicator as the average of its $P$ characters gives (2). [Weil's character-sum bound](https://doi.org/10.1073/pnas.34.5.204)

Give distinguished axis $p_i$ a lower donor row $(0,z_i,\tau_i)$ in its required class. Choose all $z_i$ distinct and all $\tau_i$ distinct. This is possible when $V/P\ge s$ and $U>s$. Choose one more $U$ row $y$ outside the $z_i$. For slot $i$, reserve the union of the rows with Walsh label $\tau_i$ and the rows with $U$ label $z_i$ or $y$. Of the union over all slots, retain only the $s$ distinguished rows. The number reserved is at most
\[
               s h(1/V+2/U).
               \tag{3}
\]
Every other row may still be retained or omitted. A class with $n_\gamma$ conference axes needs $h/P$ of them assigned to upper rows and $n_\gamma-h/P$ assigned to lower rows, including its distinguished axes. The required number of omitted donor rows in that class is $2h/P-n_\gamma=v/P+O(s\sqrt a+s)$. Thus it suffices that this number exceed (3) and that $n_\gamma-h/P\ge s$ in each class. Match the upper rows and the remaining lower rows arbitrarily within each class. All $e_i$ are now the literal positive reciprocal heads in the same mixed frame.

## Reversing a prescribed number of signs

Let $q$ be even. Since $\gcd(U/2,V)=2$, choose $0\le j<V/2$ with $jU/2\equiv q\bmod V$. Then choose $0\le l<U$ with $l\equiv(q-jU/2)/V\bmod U$. Write
\[
                 q=bUV+lV+jU/2.
\]
For the parameters below $b\ge2$. Give each slot two private nonzero outer sites and exclude all $2s$ private sites from every variable set. The reversal set in slot $i$ consists of:

* all $UV$ points above each of $b$ variable outer sites, including site zero;
* at its first private site, all $V$ Walsh coordinates above each of $l$ chosen $U$ columns;
* at its second private site, $j$ chosen Walsh columns, restricted to $U$ coordinates $u$ where $H_U[z_i,u]H_U[y,u]=1$.

The last cut has $U/2$ points per Walsh column by orthogonality. On the first two sorts of slices, the restriction of $b_{p_i}$ is perpendicular to any donor row with a different Walsh label. On the last slice its $U$ factor times the indicator is $(H_U[z_i,:]+H_U[y,:])/2$. Thus only the reserved labels can have nonzero correlations. Every other distinguished row is perpendicular separately on each kind of slice, since its $U$ and Walsh labels both differ as required.

For $i\ne j$, the underlying rows $b_{p_i},b_{p_j}$ are perpendicular. Their product sums to zero separately on $F_i$ and $F_j$ by the preceding check. Their intersection consists solely of whole outer sites, on which the product again sums to zero. Expanding the two sign reversals proves $r_i\cdot r_j=0$. Site zero contains every marker, proving cross-slot orthogonality by (1). Distinct choices for one slot give distinct phase lines because the head stays fixed. Each slot has $\binom{t-2s-1}{b-1}$ choices.

There is more freedom if the extra rows need larger pools. Keep only the half-$U$ slices at the private outer sites. Instead of whole outer sites and the fixed $V$ slices, choose any $T=(q-jU/2)/V$ whole $V$ slices at different (outer, $U$-column) pairs, including $(0,0)$ and avoiding the $s$ private outer sites. There are $F=(t-s)U$ available slices. Any two variable parts intersect in a union of $V$ slices. Each such slice kills the cross product because the distinguished Walsh labels differ. The private parts are mutually disjoint and avoided by every variable part. All earlier checks therefore hold for $\binom{F-1}{T-1}$ choices per slot.

The native rows also retain some of their original choices. If a donor label lies outside every reserved fiber then its row $b$ satisfies $b\cdot r_i=0$ for every allowed variant in every extra slot, by the slice calculation. The second tail half of each extra row is exactly $-r_i$. Hence all native rows using $b$ can multiply their second half by any common fourth root. Their Gram stays unchanged because different labels are orthogonal on that half. An omitted lower label corresponds to just one upper row, which can thus vary individually. At least $v-sh(1/V+2/U)$ native positions have four independent choices even while the new pools vary. Each of the $k-s$ undistinguished retained labels supplies a further independent common phase for its upper and lower native rows as a pair.

## Obtaining the factors at every large odd index

Write $L=\log N$. Choose $V$ dyadic of size comparable to $L^{A+4}$. We also need a real Hadamard order $U=4\bmod8$, larger than $L^{A+4}$, at most a fixed power of $L$, and coprime to $2m-1$. Here is one way to find it for each $m$.

For some fixed $\eta>0$, there are $\gg X/(\log X)^2$ primes $\ell\in[X,2X]$, $\ell=3\bmod8$, for which $(\ell+1)/4$ has no odd prime divisor below $X^\eta$. For clarity, sift these shifted primes by the odd primes up to $X^\eta$. Divisibility by an odd squarefree $d$ specifies one reduced class modulo $8d$. Bombieri–Vinogradov gives level $X^{1/3}$ with remainder $O_M(X/(\log X)^M)$ for arbitrarily large fixed $M$. The local densities $1/(p'-1)$ over odd primes $p'$ have dimension one by Mertens' product estimate. The lower fundamental lemma, with $1/(3\eta)$ fixed sufficiently large, gives the asserted count. [Fundamental lemma and Bombieri–Vinogradov calculation for shifted primes](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)

At most $O(\log m)$ distinct primes divide $2m-1$. Each of these above $X^\eta$ excludes at most $X^{1-\eta}+1$ candidates by the progression $\ell=-1$ modulo that prime. Take $X=L^C$ with $C>A+4$ and $C\eta>2$. At least one candidate remains. Its Paley Hadamard order $U=\ell+1$ has the required properties.

Let $Q$ be the dyadic modulus for which every multiple up to $2N$ is a real Hadamard order, with $Q=L^{o(1)}$. Choose a prime $p\equiv2m-1\bmod 2UVQ$ for which $N/(2L^A)\le N-2(p+1)\le N/L^A$. The class is reduced, and Siegel–Walfisz on the two endpoints gives a prime since the modulus has polylogarithmic size and the interval has length comparable to $N/L^A$. Now $p=1\bmod4$, $a=p+1$, $h=(N-a)/2$, $v=N-2a$, and $t=h/(UV)$ is a multiple of $Q$. For $m=1\bmod4$ use $q=(m-p)/2$; for $m=3\bmod4$ use $q=(m-p)/2+1$. Both are even. [Uniform Hadamard modulus](friable_packet_orders.md#the-uniform-bound) · [Siegel–Walfisz in polylogarithmic progressions](https://arxiv.org/html/2108.10878#S1.SS2)

With $s=\lfloor\log_2 L\rfloor$, $P\le L^2$ and both inner factors exceed a constant times $L^{A+4}$. Hence $s h(1/V+2/U)+O(s\sqrt a+s)=o(v/P)$ and $n_\gamma-h/P\asymp N/P$. All allocations fit. Also $b=q/(UV)+O(1)\asymp t/L^A$, $t=N/L^{O_A(1)}$, and $2s=o(t)$. In particular $t-2s-1\ge2(b-1)$ eventually, so the binomial count is at least $2^{b-1}$. This proves the stated lower bound for each independently chosen row.

The [polynomial-size factor lemma](quaternary_tensor_row_families.md#choosing-the-orders) gives another tradeoff. Use its sufficiently small absolute $\eta>0$, take $V$ to be its dyadic factor of size $N^\eta$, and set $U=2(s_0^2+1)$ with the prime $s_0\asymp N^{\eta/2}$ provided there. Its Paley symmetric conference of order $s_0^2+1$ gives a real Hadamard matrix of order $U$ by the usual order-two doubling. Thus $U=4\bmod8$. Set the lemma's additional dyadic factor to four, giving exactly the required modulus $2UVQ$ and $v\asymp N^{1-\eta/2}$. Take $s=\lfloor(\eta/8)\log_2 N\rfloor$. Then $P\le N^{\eta/4}$, $V/P\gg s$, and
\[
       sh(1/V+2/U)+O(s\sqrt a)=o(v/P).
\]
There are $T\asymp N^{1-3\eta/2}$ variable $V$ slices per row, since $jU=O(VU)=o(q)$, and $F/T\asymp N^{\eta/2}$. The larger-pool choice therefore gives at least $\exp(c N^{1-3\eta/2}\log N)$ words per slot. The same earlier lemma obtains these exponents with a different complex donor. Here the second panel is real, every head in a possible full square is forced, and the independently movable native rows coexist with the added rows.

To pass to sign rows, take the real two-dimensional representation of each fourth root after multiplication by $1+i$. All entries are signs. The real $2\times2$ cross Gram is twice the real representation of the complex inner product, so different slots remain perpendicular. Within one slot the imaginary entry of each candidate is supported on the same single site $c$, with real part zero there. The inner product of any two candidates from that slot is therefore real. Its real $2\times2$ Gram has zero off-diagonal entries. This permits the first real row to use one choice and the second real row to use an independent choice. Each real row records both real and imaginary parts and keeps fixed nonzero head signs, so the alternatives remain different sign lines.

[Exact Gram and alignment replays](../tests/test_anchored_mixed_conference_rows.py)

[Paired-marker replay](../tests/test_paired_mixed_conference_anchors.py)

## Testing a proposed alignment for a whole square

Partition the conference by its $h$ upper and $k$ lower axes. Put $P_0=H^\mathsf TC_{11}H/h$ and $Q_0=K^\mathsf TC_{21}H/h$. In each prospective tail cell of size two by two, conjugate by the normalized order-two Walsh matrix. At an off-diagonal pair $i,j$, three of the four resulting entries are $p=-(P_0)_{ij}$, $q=-(Q_0)_{ji}$, $r=-(Q_0)_{ij}$, from the required row and column sums. The fourth entry $t$ has exactly the following possibilities.

| $(p,q,r)$ | $t$ |
| --- | --- |
| $(0,0,0)$ | Any member of $2\mu_4$ |
| Exactly one of $p,q,r$ is $\pm2$, the others zero | $0$ |
| $p,q,r$ are all signs | $-pqr$ |

Indeed all row and column sums of an off-diagonal physical cell are real. If an entry is imaginary, its opposite partner must occur in its row and column, forcing a checkerboard. An all-real cell with four identical or two-plus-two signs has one Walsh coefficient equal to $\pm2$. A three-plus-one pattern has four sign coefficients with product $-1$. Conversely these formulas invert to fourth roots. At a diagonal cell the first coefficient is $i+p$, the second and third both equal $q$. For $p=\pm1,q=0$ one has $t=\pm(p-i)$. For $p=0,q=\pm1$ one has $t=-i$. These follow by placing one $i$ in each physical row and column. Every other triple rules out a square in this alignment.

Thus full local feasibility forces both $P_0$ and $Q_0$ to be integral. Let $u_P,u_Q$ count their entries of magnitude two, and $d_Q$ the nonzero diagonal entries of $Q_0$. Their off-diagonal entries of magnitude one occur at the same positions and their nonzero diagonal entries are complementary. Orthogonality gives $\|P_0\|_F^2=h(h-1)$ and $\|Q_0\|_F^2=hk$. Subtracting yields $4(u_P-u_Q)=h(v-2)+2d_Q$. Global orthogonality still has to be checked. [Exhaustion of all 256 local cells](../tests/test_anchored_mixed_conference_rows.py)

## Why neither anchored donor can complete

For a physical label $c$, let $w_+,w_-$ be the two outside tails with the mandatory heads $(H[:,c],\pm K[:,c])$ in a hypothetical square. The column equations with the top $h$ native axes fix $S=w_++w_-$ uniquely in the row space of $B$. Indeed the upper $h$ rows of $BW$ are $H$ times the sum of the two outside blocks of rows, and $BW$ is fixed by the native column equations. The entries of $S$ are Gaussian integers divisible by $1+i$. For *any* eligible tail $w$ at the positive head, the difference $w-w_+$ is perpendicular to the row space of $B$ by the native row equations. Hence $\|S-w\|^2=\|S-w_+\|^2=2h$, since $\|w\|^2=\|w_+\|^2=2h$. Every entry of $S-w$ is nonzero modulo $1+i$, so all its entries are units. In particular a coordinate where eligible positive tails realize both $+1$ and $-1$ forces $S_j=0$.

The two outside rows are orthogonal and their heads have inner product $v$. Their tail sum thus has squared norm $4h-2v=2a$. Its entries have magnitude at most two, so $S$ must be nonzero on at least $a/2$ tail coordinates. In the construction above, at all but $o(h)$ physical labels the variable $V$ slice can be included or omitted. Both legs of each such pair realize opposite signs. Only $o(h)$ coordinates remain for the required norm. Thus these canonical real-tail native frames have no full completion at sufficiently large widths, despite their independent extensions. A [native phase change on the second tail](two_head_types_in_phase_modified_frames.md) preserves the independently chosen rows and gives a different parity test. In the width-3498 replay, 107 variable slices of size eight leave at most 592 tail coordinates for the partner sum, already fewer than the required $a/2=597$.

For these anchored heads there is a stronger necessary count. We may assign every secondary conference pivot to an undistinguished lower row of its type: the lower count in every class exceeds $2s$, and there are $s$ secondary pivots. This changes no reserved labels. Let $b_p$ be the distinguished lower row and $b_*=(b_p,-b_p)$. The upper column equations give
\[
 S=-H[:,c]^\mathsf T(C-iI)_{\rm upper,:}B/h,\qquad
 B b_*^\mathsf T=2h\mathbf e_p .
\]
With both marked pivots lower, $H[:,c]$ agrees with $\mu C_{\rm upper,p}$ everywhere. Hence $|S b_*^\mathsf T|=2h$. Cauchy–Schwarz and $\|S\|^2=2a$ force at least $2h^2/a$ nonzero tail coordinates. If a secondary pivot was assigned an upper row, the same calculation gives $2(h-2)^2/a$ instead. Both bounds exceed $h$ by order $v$ for the near-half parameters used here. Fixing exactly one half of the physical labels can still leave too few sites.

In fact the correlation alone rules out every square for either donor. In any putative completion the imaginary part of $S$ consists of a $+i$ contribution at each of the two marker coordinates and zero elsewhere, by the upper column equations. The real part at each marker is therefore a sign. Away from the markers the two fourth roots must sum to $0$ or $\pm2$. As $\|S\|^2=2a$, exactly $(a-2)/2$ off-marker coordinates are nonzero. Hence
\[
                 \|\Re S\|_1=2+2(a-2)/2=a.
\]
The two imaginary marker terms cancel against $b_*=(b_p,-b_p)$, so $|S b_*^\mathsf T|\le a$. For an unmodified head the value is $2h>a$. The same holds for a paired head with both pivots lower. A secondary upper pivot gives $2(h-2)>a$ whenever $v>4$, as in both asymptotic constructions. More generally, if $H[:,c]$ differs from the nearer sign of $C_{\rm upper,p}$ at $t$ coordinates for a lower pivot $p$, the absolute correlation against $b_*$ is $2(h-2t)$. A full square requires $t\ge v/4$. No choice of inactive rows, coordinate locking, or exact choice among the known extra rows changes this correlation. The conclusion concerns completion of the stated canonical quaternary native frame. It imposes no nonexistence at its order for other frames or for unrestricted real Hadamard matrices.

## Fixing coordinates for every eligible tail

A different real donor preserves the partial-frame theorem and fixes almost all physical coordinates at each prescribed positive head, even for eligible rows outside all the constructed pools. Choose a dyadic integer $D\to\infty$ such that $Dsv=o(h)$. For the logarithmic parameter choice take $D\asymp(\log N)^{A/2}$, and for the power-saving choice take any fixed positive power of $\log N$. Include $D$ as an additional dyadic factor in the congruence modulus so that $g=h/D$ has the earlier factorization $tUV$ with $H_t$ available. Use a real Hadamard matrix of order $h$ with entries
\[
     H_{(r,\ell),(b,j)}=W_D(r,b)(A_b)_{\ell j},
     \quad 0\le r,b<D,\quad 0\le\ell,j<g .
\]
Its row Gram follows from each $A_bA_b^\mathsf T=gI$ and the Walsh row products. The active donor $A_0=H_t\otimes H_U\otimes W_V$ contains all markers and all reversals. The pattern of each active label at the markers is repeated across the $D$ values of $r$. Reserve all copies of each forbidden active label, retaining one distinguished $(0,\ell_i)$ per slot. Bound (3) on the total reserved still holds since $Dg=h$. The same class counts assign the $h$ upper and $k$ lower rows. The previous slice cancellations apply for every superimposed Walsh row since $W_D(r,0)=1$. At least $g-v$ base labels $\ell$ have all their $D$ copies retained in $K$: each incomplete label uses some omitted row.

Use the same inactive matrix for each $b>0$. Start with $J\otimes W_2$, where $J$ is a real Hadamard matrix of order $g/2$ (use $W_{V/2}$ in the factorization of $A_0$). Assign the $s$ distinguished base labels to different rows $(j_i,0)$. Assign the remaining $g/2-s$ rows $(j,0)$ to completely retained base labels. There are enough since $g-v\ge g/2$ eventually. Complete the row permutation arbitrarily. This permutation and the actual choice of rows in $K$ are part of the donor.

At any eligible row of a distinguished positive head the variable $u\in\mu_4^h$ satisfies the single-peak lower equation. For the paired construction the secondary marker has sum $2\mu\nu\gamma$, so both physical entries there equal $\mu\nu\gamma$. Set $u(c')=-\mu\nu\gamma$ and use the same possibilities $u(c)=d,-i$ at the first marker. The difference of the two tail halves equals $2u+(-d+i)\mathbf e_c^\mathsf T+2\mu\nu\gamma\mathbf e_{c'}^\mathsf T$, giving the required single peak $-\mu(a-6)\mathbf e_p/2$. In either construction $f=(1+\mu b_pu)/2$ has total $q$, nonnegative real part and support at most $2q$, since each nonzero entry has real part at least one half. Every undistinguished retained row $b'$ gives $\sum b'b_p f=0$.

Fix an inactive block. For a completely retained label these equations hold for all $D$ Walsh rows, so inverting $W_D$ separates the contribution from each block. Write $G(x)=f(x,0)+f(x,1)$ in the inactive $J\otimes W_2$ block. Because the distinguished label there is $(j_i,0)$, the completely retained $(j,0)$ give
\[
      \sum_x J_{j,x}J_{j_i,x}G(x)=0
                 \quad(j\notin\{j_1,\ldots,j_s\}).
\]
The word with entries $J_{j_i,x}G(x)$ belongs to the span of those $s$ distinguished rows of $J$. The orthogonal projector onto their span has diagonal $2s/g$, so every nonzero word in the span has at least $g/(2s)$ nonzero entries by Cauchy–Schwarz. Yet $G$ has support at most $2q<g/(2s)$. Thus $G=0$, and nonnegative real parts force $f$ to vanish on both sites above every $x$. This proves $u=-\mu b_p$ identically on every inactive block for all eligible tails with this head.

Both legs are therefore individually fixed on $h(1-1/D)$ physical labels, for the entire eligible pool at each specified head. This provides $2h(1-1/D)$ possible support sites for its partner sum. For $D\ge4$ and the near-half parameters, this number exceeds both necessary lower bounds $a/2$ and $2h^2/a$. The positive pools remain large: in the polynomial regime the number $T$ of selected $V$ slices is unchanged and the number available is only reduced by a factor $O(D)$. Its ratio to $T$ still grows as $N^{\eta/2+o(1)}$. In the logarithmic regime with $D\asymp(\log N)^{A/2}$ this ratio also tends to infinity. Independent reversal sets for different slots still satisfy the cross-slot proof. The lock applies to each whole eligible pool separately, including rows that need not be mutually compatible. The modified donor therefore has enough fixed sites to satisfy both support counts. Its prescribed heads still violate the exact correlation bound, so the native frame has no square completion.

At width $962$ a four-block donor gives $28$ different eligible rows at one fixed head on $450$ native rows. Every eligible row there agrees at all $192$ inactive physical labels, or $384$ tail entries. Both support lower bounds fit in the fixed portion: they require at least $225$ and $292$ entries respectively. Here $2q=g/(2s)$; a nonzero inactive sum would use all the available positive mass, but the active marker uses at least one half. The required pivot correlation is $512$, exceeding the allowed $450$. The replay also finds a nonintegral off-marker entry in the forced sum. It checks the three sets of contrast equations on the actual donor and the Gram. [Finite locked-coordinate replay](../tests/test_locked_mixed_conference_anchors.py)
