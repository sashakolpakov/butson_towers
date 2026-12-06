# An extra quaternary row in a near-full grouped frame

Write $r_4(N)$ for the maximum number of perpendicular fourth-root rows of length $N$. At every sufficiently large $n\equiv4\pmod8$, one can choose the parameters of the [paired scalar-group construction](quaternary_scalar_group_frames.md) so that

$$
                 r_4(n/2)\ \ge\ \ell\,r_4(M/2)+1,\qquad M\sim n/(\ell+1).
$$

More precisely, any nonempty orthogonal quaternary frame of width $M/2$ can be used. We retain all $\ell$ descendants of each of its rows and construct one more orthogonal row. The assignments of the donor rows to the groups are chosen in the proof. For every fixed $A,E>0$, all but $O_{A,E}(X/(\log X)^E)$ integers $n\equiv4\pmod8$ in $[X,2X]$ admit a full donor at $M/2$ and have $n-\ell M\le n/(\log n)^A$. The additional row then raises the height of this particular near-full frame from $\ell M/2$ to $\ell M/2+1$. Even a full donor leaves $(n-\ell M)/2-1$ rows to find.

## A target with only one exceptional pair

Use real paired signs before converting to fourth roots. The bulk sign matrix $X_0$ acts on group-constant vectors by $X_0P=PB$, where $P$ repeats a group coordinate $\ell=t-1$ times. There are $G=gh=M+d$ groups. The group pairing $J$ is signed, $J^2=-I$, and commutes with $B$. In the signed basis $(e_i,Je_i)$ a score pair of $By$ is defined up to quarter-turn when assigning a pair of real donor rows. In particular the four vectors $(\pm2,\pm2)$ form a single orbit.

Let $F$ be the realification of the input donor, with $M$ columns, paired orthogonal sign rows and real row Gram $MI$. Choose one row as a sign word and flip one coordinate to obtain $z$. Its score against that row is $M-2$. Its score against the partner is $2$ or $-2$, and either sign can be chosen by the location of the flip, since those two rows were perpendicular. Every other row has score $\pm2$. It suffices to find a group sign word $y$ with a distinguished pair of scores of magnitudes $(M-2,2)$ and at least $M/2-1$ ordinary pairs of magnitudes $(2,2)$. The donor flip and the quarter-turns make its scores the negatives of the assigned group scores. Then $(Py,z)$ is perpendicular to every retained physical row. Its signed partner under the column pairing is perpendicular to the same rows and to $(Py,z)$, since the pairing is skew-symmetric. Compressing the pair gives the additional quaternary row.

## Localizing the group scores

The group matrix is

$$
B=(-U+\ell V)\otimes H+W\otimes[(\ell-2)I+\ell C].
$$

Here $U,V,W$ have disjoint supports and weights $a,b,c$. The Paley skew conference $C$ has $+1$ on the finite part of its infinity row, and $H=(I+C)P_0$ uses the signed involution negating infinity and sending a finite $x$ to $-x$. Thus $H\mathbf1$ equals $2$ at every finite index and $h-2$ at infinity. Likewise $C\mathbf1$ equals $-1$ on finite indices and $h-1$ at infinity. [Bulk and group Gram identities](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products)

Let $f$ be dyadic with $f\mid b$, $c$ odd, and $c+b/f<g/f$. Put $g_0=g/f$. Begin with a paired three-variable dyadic design $(U_0,V_0,W_0)$ of weights $(g_0-b/f-c,b/f,c)$ and order $g_0$. Double it $\log_2 f$ times by the rule

$$
 U'=W\otimes K+U\otimes T,\quad V'=V\otimes T,\quad W'=W\otimes I,\qquad
 T=\begin{pmatrix}1&-1\\-1&-1\end{pmatrix},
 \quad K=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
$$

This is the odd-weight doubling identity of the paired design proof with the two variables for $W,U$ in the split. The identities $T=T^{\mathsf T}$, $T^2=2I$, $KT=-TK$ verify its mixed products. The final weights are $(a,b,c)$ and the final pairing acts on the coarse label alone. Set $S=U+V+W$, $S_0=U_0+V_0+W_0$, and $v=(1,-1)^{\otimes\log_2 f}$ as a column. Both $T$ and $I+K$ send $(1,-1)^{\mathsf T}$ to $2e_0$. Consequently, for every coarse vector $x$,

$$
S(x\otimes v)=f S_0x\otimes e_0,\quad
V(x\otimes v)=f V_0x\otimes e_0,\quad
W(x\otimes v)=W_0x\otimes v.
$$

For a coarse sign word $x$ take $y_0=(x\otimes v)\otimes\mathbf1_h$. At finite Paley indices its scores are $2(-S+tV)(x\otimes v)$, supported on the inner label $0$. At infinity and inner label $0$ the entire coarse score vector is

$$
             Q=f(h-2)(-S_0+tV_0)x+(th-4)W_0x.                 \tag{1}
$$

One additional freedom will be needed. At a chosen coarse input $j$ we can use $v_\lambda x_{j,k}$ with arbitrary signs $x_{j,k}$ at the $h$ Paley positions $k$. The $S,V$ parts still take values only at inner label $0$ after summing over $\lambda$. All other changes are supported on the $c$ coarse row labels in the support of column $j$ of $W_0$, or at most $cfh$ groups. This follows by writing $-U+\ell V=-S+tV+W$ in $B$.

## Making the exceptional score exactly $(M,4)$

Choose any coarse row $i$ and its distinct unsigned partner $i'$. Call an input label common if both rows use $U_0$ there. At most $2(b/f+c)$ labels are noncommon. On a common label the pair of coefficients of $x_j$ in (1) is $f(h-2)$ times a vector $(\pm1,\pm1)$. Exactly half of the common labels have equal signs and half opposite signs. Indeed the coarse signed pairing sends a common label to another common label and rotates the two signs by a quarter-turn, up to signs from the chosen bases.

We first pick signs on the noncommon labels. The two rows of $W_0$ in question have odd weight $c$ and are perpendicular. Provided $c/f\to\infty$, a reserve of $O(f)$ of their nonzero columns permits both row sums to be prescribed modulo $f$ with any requested odd residues, regardless of the other signs. To see this, let $s$ be the number of positions exclusive to the first row, also the number exclusive to the second. If $s\ge f$, reserve $f$ exclusive positions of each kind. Their signs give all residues of the required parity on each axis. If $s<f$, the overlap has $c-s$ positions, equally divided between the two projective directions $(1,1)$ and $(1,-1)$ by perpendicularity. Reserve $f$ positions in each direction. Their sign changes generate twice the lattice spanned by these directions modulo $f$. This has index two in the even-coordinate subgroup for $4\mid f$. One exclusive position exists, since the overlap is even and $c$ is odd. Its flip exchanges the two cosets. This proves the assertion for the large $f$ used below.

Modulo $4f$ the first term of (1) vanishes: each row of $-S_0+tV_0$ has $g_0$ odd entries, $g_0$ is even, and $4\mid h$. Since $(th-4)/4$ is odd, prescribing the odd residues of the two $W_0$ sums makes $(Q_i,Q_{i'})\equiv(M,4)\pmod{4f}$, independently of the common signs. These choices can also keep the actual contribution of all noncommon labels to each peak $o(d)$. Give the nonreserved labels independent fair signs. Each coefficient has size $O(tfh)$, so some realization has both sums bounded by $O(tfh\sqrt{g/f})$, by their second moments. Whatever signs the reserve then needs add at most $O(tf^2h)$. The parameter estimates below make both quantities $o(d)$.

Write the two score coordinates as their half-sum and half-difference. Each common label contributes to precisely one of these directions, where its unsigned magnitude is $f(h-2)$. Let $k$ be the number of labels in each direction. Their available contribution in either direction satisfies

$$
      kf(h-2)\ \ge\ G/2-O(g+bh+cfh)=M/2+d/2-o(d).
$$

In each direction let one common label use an arbitrary word in the $h$ Paley coordinates. At rows $i,i'$ its coefficients come entirely from $U_0$. Thus its projected contribution divided by $f$ can be any even integer between $-h$ and $h$, using the signs in the infinity row of $H$. The other $k-1$ labels give signs times $h-2$. Their consecutive sums differ by $2(h-2)$, so the adjustable label fills every even integer between $-k(h-2)$ and $k(h-2)$. For the all-constant choices each directional contribution is an even multiple of $f$, and the preceding congruence modulo $4f$ in both raw coordinates guarantees the same for the amount required. The target projections $(M+4)/2,(M-4)/2$, after subtracting the $o(d)$ noncommon contributions, lie inside both intervals. This constructs $Q_i=M,\ Q_{i'}=4$ exactly.

Now flip one group input sign for which both distinguished raw summands are $+1$. Such a sign exists on a constant common label in the equal-sign direction. Its total projected score is $M/2+o(M)$, so at least one constant label contributes positively even after ignoring the single adjustable label of size at most $fh=o(M)$. At every finite Paley position of that label the raw sign products are then both $+1$. The flip changes the peak to $(M-2,2)$. Outside the exceptional groups from the unflipped word, the changed scores are $\pm2$ except where the flipped column of $B$ has a nonunit entry. That costs at most $(b+c)h$ more labels, from the $V,W$ coefficients. Before closing under the signed pairing, all exceptions therefore lie on at most

$$
       G/f+g+2cfh+(b+c)h=o(d)
$$

labels. Pair closure at most doubles the count. There are more than $M/2$ ordinary pairs for large parameters, as well as the distinguished pair. This proves the extension even for a square donor.

## Alternatives on the same fixed frame

The same assignment of **all** native rows admits at least

$$
 \exp\!\left(c_1\,\frac{d}{fh}\log\frac{G}{d}\right)
$$

distinct labeled choices for the additional quaternary row, with an absolute $c_1>0$ for sufficiently large parameters. Keep the noncommon signs, the two adjustable words, both flipped coordinates and the donor word fixed. In the equal-sign direction also fix the constant common label containing the physical flip. Among the other constant labels in that direction, choose which contributions are negative, keeping their number $v_-$ fixed.

There are $k'=k-O(1)\sim G/(2fh)$ such labels. Their positive capacity minus the required projection is $d/2+o(d)$: the noncommon terms cost $o(d)$, the removed labels cost $O(fh)=o(d)$, and $kf(h-2)=G/2-o(d)$. One negative contribution costs $2f(h-2)$. Hence $v_-\sim d/(4fh)$ and $v_-/k'\to0$. The binomial coefficient $\binom{k'}{v_-}\ge(k'/v_-)^{v_-}$ gives the displayed bound.

All these choices preserve both peak scores. Before the physical flip, the scores on the **same** ordinary groups still vanish by the localization identity. After the flip their values are unchanged across choices, since the sign at the flipped site was fixed. The assigned donor rows, their quarter-turns and the resulting native frame can therefore all be kept fixed. Changing any of the chosen labels changes the physical word. The extra tail stays the same and is nonzero, so the resulting quaternary rows are distinct even up to a common phase.

These alternatives cannot be appended simultaneously to each other. Two choices differ on at most $2v_-$ common labels. Each such change affects $fh\ell$ real sign coordinates, so their real Hamming distance is $O(\ell d)=o(n)$. Their real inner product is positive for all sufficiently large $n$. This is twice the real part of their quaternary inner product in the paired compression.

## Choosing parameters at a given width

Here are explicit scales for the estimates. Write $L=\log X$, where $n\asymp X$, fix $\alpha>\max(A,E)+5$, put $j=2\alpha+2$, and take dyadic $g\asymp\sqrt X\,L^{4j+10}$ and $f\asymp L^{j+2}$. For the pointwise theorem take $t$ dyadic with $t\asymp L^\alpha$ and $K_0=\lfloor g/L^j\rfloor$. As in the [pointwise parameter construction](scalar_group_row_iteration.md#choosing-the-group-sizes-at-a-prescribed-length), take $h=p+1\le n/[t(g-K_0)]$, with $p\equiv3\pmod4$ prime and $h$ within $O(h^\theta)$ of that bound for some fixed $7/12<\theta<1$. Thus $g-n/(th)\sim K_0$, $d=tgh-n\asymp X/L^j$, $G=gh\sim M\sim n/t$.

The numbers $g,h,t$ already determine $M=n-(t-1)gh$. Lower $a_*=\lfloor n/(th)\rfloor$ by some integer between $f$ and $2f$ so that $b=g-a-(n-tah)/4$ is divisible by $f$. The coefficient of $a$ in $b$ is $th/4-1$, an odd integer. Then $c=(n-tah)/4\asymp fth$ is odd, $b\sim g/L^j>0$, and $g/f>b/f+c$. These scales give $G/f,g,cfh,(b+c)h=o(d)$, $tfh\sqrt{g/f}+tf^2h=o(d)$ and $c/f\to\infty$. Since $M\equiv n\pmod8$, the recursion stays in the same admissible quaternary width class.

For the dyadic density result take $\ell=t-1\asymp L^\alpha$ prime, $\ell\equiv3\pmod4$, and use the [prime-pair count](scalar_group_ramanujan_intervals.md) with modulus $\ell g$, reference point $h_0=n_0/[t(g-K_0)]$, and cell radius proportional to $X/L^j$. The first prime scale is $P\asymp X/(tg)=X^{1/2+o(1)}$ and the first interval length is comparable to $P/L^j$. The second prime scale is $X/t$, and the cell radius is this scale divided by a fixed power of $L$. The modulus has the single odd prime factor $\ell\asymp L^\alpha$. These are the hypotheses of the Fourier estimate, fixed-modulus variance bound and final truncated-series argument in that count. The excluded residue modulo $\ell$ costs $O(X/L^\alpha)$ and its error exponents may be taken larger than $E$. The resulting $h=p+1$, $M=q+1$ for prime powers $p,q\equiv3\pmod4$ satisfy $d\asymp X/L^j$. In these cells $g-n/(th)=d/(th)\asymp K_0$; comparability gives $b\asymp K_0$ and suffices for each of the error estimates above. Adjusting $a$ leaves both inputs intact. The [paired Paley construction](quaternary_scalar_group_frames.md#the-terminal-paley-width) supplies the full donor. Finally $n-\ell M=M+\ell d=O(X/L^\alpha+X/L^{j-\alpha})$.

The finite replay uses $n=212$, $t=h=4$, $g=16$, $(a,b,c)=(13,2,1)$ and $M=20$. It checks the peak $(20,4)$, the ordinary score pairs and the integer Gram of all $31$ resulting quaternary rows at width $106$. [Exact replay](../tests/test_quaternary_scalar_group_extra_row.py)
