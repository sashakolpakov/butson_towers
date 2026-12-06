# Which donor rows can satisfy the group scores modulo eight?

Let $G=gh$ be the number of bulk groups and let $M=G-d\equiv4\bmod8$ be the real order of the full donor $F$. We keep all $\ell$ physical rows in each of its $M$ assigned groups. The real width is $n=\ell G+M$. A new sign row has $\ell G$ bulk entries and a tail of length $M$. The signed injection $E$ places the $M$ donor row labels on the retained group labels, including their orientations. At suitable placements the modulo-eight native equations admit exactly $2^{r_B}$ tails, the affine binary space described in (6). Other placements have no possible tail. In particular one can prescribe a quaternary-equivariant placement at which the native frame is maximal even among unrestricted real sign rows. The [simultaneous-donor proposal](quaternion_simultaneous_donor_rows.md) uses the orthogonal tails $F-2I$ when $F$ is skew.

For **any full Hadamard donor**, at most $(1/2+o(1))M$ mutually perpendicular sign tails can each pass the modulo-eight score test on one assignment if $g,h\to\infty$ and $d=o(G)$. The tails can be chosen arbitrarily. For the diagonal-flipped rows of a Paley donor the bound improves to $O(\sqrt M)$. A viable quaternion row contributes four viable physical rows when the assignment respects the quaternion actions. The general estimate uses mutual orthogonality of the tails themselves. Nonorthogonal tails can also have scores canceled by their bulk words. Both upper bounds apply to physical signs that may vary inside each group.

## A relation between four group scores

Use the [group matrix](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products)
\[
 B=(-S+tV)\otimes H+W\otimes D,\qquad
 D=H+(t-3)I+(t-1)C,\quad H=(I+C)P_0=P_0(I-C).
\]
Here $S=U+V+W$ is a sign matrix, $4\mid t$, and $P_0$ fixes zero, negates the infinity coordinate and exchanges finite $x,-x$ with positive signs. For two coarse indices $i,j$ and a finite $x\ne0$, form the rectangle with corners $(i,x),(i,-x),(j,x),(j,-x)$. Write $\Delta$ for the alternating sum in this order with coefficients $1,-1,-1,1$. For **every** sign word $y$,
\[
                             \Delta(By)=0 \pmod8.                      \tag{1}
\]
Indeed $D\equiv (I+P_0)(I-C)\pmod4$, whose two rows at $x,-x$ agree. In $-S\otimes H$ the alternating sum of entries in each column is a product of two even differences. The remaining $tV$ term vanishes modulo four. Thus $\Delta B$ is zero modulo four in every column. Reversing any input sign changes $\Delta(By)$ by a multiple of eight. On the all-ones word the alternating sum is zero over the integers, because all finite spatial rows of $H$ have sum two and all finite rows of $C$ have sum minus one.

For an unrestricted physical bulk word $x$, let $s_j$ be the sum of its $\ell$ signs on group $j$. Let $P$ repeat a group coordinate $\ell$ times. The group decomposition gives $P^{\mathsf T}X=BP^{\mathsf T}$, because $X$ acts by $B$ on group constants and preserves their orthogonal complement. Summing the native equations on each assigned group therefore gives
\[
                        E^{\mathsf T}B s+\ell Fz=0
\]
for any exact extension with tail $z$. The entries of $s$ are odd. Formula (1) holds for every odd vector, by the same column divisibility argument. Since $\ell$ is odd, the four appropriately signed entries of $Fz$ on a retained rectangle must satisfy (1), without any assumption on $x$ inside its groups.

Let $I$ be the set of the four *donor row labels* assigned to a completely retained rectangle. Row signs of the assignment are allowed. For a passing donor column $s$, (1) applied to the target $2F_{:,s}-Me_s$ gives a sign $\sigma_I$ fixed by the rectangle and the assignment such that
\[
              \sigma_I\prod_{j\in I}F_{js}=(-1)^{[s\in I]}.           \tag{2}
\]
After dividing the alternating score sum by two its four ordinary terms are signs. Their sum is zero modulo four exactly when their product is positive. The peak, if present, changes that sum by $M/2\equiv2\bmod4$. This proves (2), including arbitrary orientations of the assigned rows.

The same rectangle calculation excludes large banks based on a *single* flipped donor coordinate $k$, with arbitrary choices of bulk signs. Normalize each proposed word by the sign of its donor row at $k$. Its target has a common background $2F_{:,k}$ and a peak $\pm M$ at its own label. If one proposed peak lies on a completely retained rectangle, every other proposed peak must lie on that same rectangle for (1) to give the same background sum. Pair the $g$ coarse indices, obtaining $g(h-2)/4$ disjoint rectangles on all spatial labels except zero and infinity. Deleting $d$ groups leaves at most $2g+3d$ retained coordinates outside the intact rectangles. Thus more than four single-coordinate proposals require *all* their peaks to lie in this exceptional set. This bound does not require a common bulk flip or a localized word.

## A rank bound for arbitrary orthogonal tails

Suppose $F$ is any full real Hadamard donor of order $M=4m$ with $m$ odd. Let $z_0,\ldots,z_{r-1}$ be mutually perpendicular sign tails of length $M$. Suppose each satisfies the modulo-eight native score equations for its own group-constant bulk word, on the same assignment. Then
\[
                                 r\le M-R+1,                         \tag{3}
\]
where $R$ counts independent rectangle indicators. No equation between the bulk words is needed for this estimate.

For each finite spatial pair $\{x,-x\}$ with $x\ne0$, let $k_x$ be the number of coarse indices where both members are retained. The space $\mathcal R$ spanned over $\mathbb F_2$ by the four-site rectangle indicators $1_I$ consists, at each pair, of the even sums of its $k_x$ disjoint two-site indicators. Different spatial pairs are disjoint, so
\[
 R=\dim\mathcal R=\sum_{\{x,-x\}}\max(k_x-1,0)
          \ \ge\ (g-1)(h-2)/2-d.                                    \tag{4}
\]
Each deletion destroys at most one of the originally available two-site indicators. In particular $R\ge(1/2-o(1))M$ in the near-full regime above.

The signed sum $w$ of the four donor rows on an intact rectangle has even entries. Its signs include those of the assignment and of the alternating sum. By (1), $w z_s^{\mathsf T}=0\bmod8$ for every passing tail, so $u=w/2$ has $u z_s^{\mathsf T}=0\bmod4$. Negating a tail and its bulk word preserves the equations. Choose the overall sign of each tail to agree with $z_0$ in its first coordinate. Its binary distance mask $b_s=(z_s-z_0)/2\bmod2$ is now perpendicular to $u$ over $\mathbb F_2$, by subtracting the equations for $z_0$ and $z_s$. For $s>0$ its weight is exactly $M/2$, which is even. All masks thus lie in
\[
                   U=\{b:b_1=0,\ \mathbf1^{\mathsf T}b=0\},
                   \qquad \dim U=M-2.
\]

Write $A=(J-F)/2$ over $\mathbb F_2$. The functional defined by $u$ on $U$ equals that defined by $A^{\mathsf T}1_I$: expanding $w/2$ gives $A^{\mathsf T}1_I$ plus a constant vector. On even-weight donor row indicators $v$, the map $v\mapsto (b\mapsto b^{\mathsf T}A^{\mathsf T}v)$ on $U$ has kernel exactly $\langle\mathbf1\rangle$. To see this, normalize the first row and column of $F$ to ones. Changing row signs of $F$ adds only a constant to $A^{\mathsf T}v$. Changing column signs adds zero when $v$ is even. In the normalized $A$ the first row and column are zero. The remaining core $A_0$ has row and column weights $2m$, and two distinct rows meet in $m$ coordinates. Hence $A_0A_0^{\mathsf T}=I+J$ over $\mathbb F_2$. This latter matrix has rank $M-2$ since its size $M-1$ is odd. It follows that $A_0^{\mathsf T}$ has kernel precisely $\langle\mathbf1\rangle$.

For even $v$, the normalized $A^{\mathsf T}v$ belongs to $U$, and $U\cap U^\perp=0$: the all-ones vector on the last $M-1$ coordinates has odd weight. Thus the functional vanishes on $U$ exactly when $A^{\mathsf T}v=0$. Its last $M-1$ coordinates then force the corresponding coordinates of $v$ to be all equal. Even parity fixes its first coordinate to the same bit. This proves the kernel statement.

The rectangle constraints impose at least $R-1$ independent linear conditions on $U$. On the other hand any two distinct nonreference distance masks have intersection $m$, since their individual weights and their mutual distance are $2m$. Their binary Gram is $I+J$ of size $r-1$, giving span dimension at least $r-2$. Comparing with $\dim U-(R-1)$ proves (3), with $r=0,1$ immediate. This bound applies in particular to $F-2I$ whenever $F$ is skew, since those tails are mutually perpendicular.

The same calculation constructs the full set of tails satisfying the rectangle test, without requiring mutual orthogonality. Write $z=\mathbf1-2b$ in sign coordinates. The single rectangle condition is exactly
\[
       ((w/2)\bmod2)\cdot b=(\mathbf1^{\mathsf T}w)/4\bmod2.
\]
If the right numerator is not divisible by four there are no solutions. For each spatial pair compare every complete coarse index with a single reference index. These $R$ tests imply all the other comparisons by subtraction. The rank calculation gives at least $R-1$ independent equations. In particular at most $2^{M-R+1}$ of all $2^M$ sign tails can pass, even when the tails have no prescribed form. Whenever a retained group lies at zero or infinity, the rectangle space omits that coordinate, so it cannot contain $\mathbf1$. The $R$ equations are then independent and exactly $2^{M-R}$ sign words pass them: each row sum of a sign Hadamard of order $4m$ has the same residue zero or two modulo four, since all row distances are even, so all the right numerators are divisible by four. The function rectangle_tail_space returns a particular mask and a binary basis of the allowed changes, or reports inconsistency. Its spatial indices use the standard prime-field ordering.

## A character bound for a Paley donor

Let $M=q+1$ for a prime power $q\equiv3\bmod4$, and use the projective-line [Paley donor](quaternion_scalar_group_frames.md#a-full-terminal-frame-from-paley). Choose disjoint completely retained rectangles, with distinct donor label sets $I_1,\ldots,I_L$. The coarse pairing above gives $L\ge g(h-2)/4-d$. Put $f_a(s)=\sigma_{I_a}\prod_{j\in I_a}F_{js}$. For distinct rectangles,
\[
                  \left|\sum_s f_a(s)f_b(s)\right|\le7\sqrt q+9 .
\]
Indeed outside the eight row labels, the product is the quadratic character of the product of the eight determinant linear forms belonging to eight distinct projective points. Signs from the choice of row representatives multiply to a constant and any column orientation occurs to the eighth power. On an affine chart this gives a scalar times a squarefree polynomial of degree seven or eight. The character sum is bounded by $7\sqrt q$. Adding the chart's missing point and replacing the eight zero values on the diagonal costs at most nine. [Weil bound, Theorem 3.7](https://people.cs.uchicago.edu/~laci/papers/span1.pdf#page=14)

If $s$ passes, (2) gives $\sum_a f_a(s)\ge L-2$ since at most one rectangle contains $s$. Squaring this inequality and summing the expanded square over **all** donor columns gives, for $L>2$,
\[
               |K|\le\frac{LM+L(L-1)(7\sqrt q+9)}{(L-2)^2}.          \tag{5}
\]
If $L\gg\sqrt M$ this is $O(\sqrt M)$. Near-full assignments with $h\ge4$ and $d=o(G)$ in fact have $L\gg M$. The bound includes the actual intersections with all retained group equations and is uniform in their assignment.

## Counting all sign words for a prescribed residue vector

For any odd rectangular integer matrix $B$ with $p$ columns and at least one row, the following algorithm returns the number of sign vectors $y$ satisfying $By=t\bmod8$ and one witness if the count is positive. Write $y=\mathbf1-2z$ with $z$ binary. An odd entry has the form $1+2D_{ij}\bmod4$, with $D_{ij}\in\mathbb F_2$. In every row the difference $(B\mathbf1-t)_i$ must be even. Write $r_i$ for half this difference modulo four. Then
\[
              |z|+2D_i z=r_i\pmod4 .
\]
All $r_i$ must have the same parity. Use one reference row to impose $|z|=r_0\bmod2$ and the linear differences $(D_i+D_0)z=(r_i-r_0)/2\bmod2$. Gaussian elimination returns an affine space $z_0+V$ or certifies inconsistency. The one remaining condition is
\[
             q(z)=\sum_{i<j}z_i z_j+D_0z=\lfloor r_0/2\rfloor
                        \quad\text{in }\mathbb F_2 ,
\]
because $\binom{|z|}{2}\equiv\lfloor |z|/2\rfloor\bmod2$.

Write $k=\dim V$. The polar form of $q$ on $V$ is the ordinary binary dot product, since each member of $V$ has even weight. Split it into $a$ pairs $u_j,v_j$ with $u_j\cdot v_j=1$, orthogonal to each other pair, and a radical. One constructs each pair by picking a vector with a nonperpendicular partner and subtracting both pairings from the remaining basis vectors. Put $Q(w)=q(z_0+w)+q(z_0)$. If $Q$ is nonzero on the radical, exactly $2^{k-1}$ points have the requested value. Otherwise the count is
\[
  \frac{2^k+(-1)^{\,q(z_0)+\lfloor r_0/2\rfloor+
                        \sum_j Q(u_j)Q(v_j)}\,2^{k-a}}{2}.
\]
This follows by summing $(-1)^Q$ separately over each two-dimensional pair, which contributes $2(-1)^{Q(u_j)Q(v_j)}$, and then over the radical. A witness requiring a change in the value at $z_0$ can use a basis vector with $Q=1$, or the sum of the two vectors of a pair on which both separate values are zero. Thus enumeration of $2^k$ sign masks is unnecessary. The implementation uses packed binary basis vectors. For $r$ rows and $p$ columns it takes $O(rp+p^2)$ elimination or pairing operations on $p$-bit integers, in addition to reading the $rp$ input entries and packing their masks. The rank of the polar form also satisfies $2a\ge 2k-p$, since $V\cap V^\perp$ has dimension at most $p-k$. In particular $k>p/2$ guarantees both quadratic values on every consistent affine space. [Exact solver](../code/odd_scores_mod_eight.py)

For a uniform witness, view each two-dimensional pair as four choices with known binary contributions to $Q$, and each radical coordinate as two. Compute the counts of both values on successive suffixes of this list by addition. Drawing one uniform integer from zero through the solution count minus one and decoding it with the suffix counts selects each witness with the same probability. The optional random generator in the solver uses this procedure.

A later bulk word can be tested against prescribed earlier words as well: append the four oriented real group words of each earlier quaternion row as additional odd matrix rows, with the requested cross scores modulo eight. This solves for the later word with the earlier choices fixed.

At real order 396, with $g=32,h=t=4,M=12$, assign the three Paley donor quartets to the first three oriented group quartets. The replay finds all three diagonal-flipped quaternion tails compatible **modulo eight** on this one assignment, including every mutual quaternion Gram equation. When the previous witnesses are frozen in the displayed order, the successive counts are $2^{115},2^{111},2^{107}$. Their actual integer Gram has nonzero off-diagonal entries. At real order 996 use $(g,h,t)=(32,8,4)$ and weights $(31,0,1)$, giving $M=228$. For the assignment of the donor to the first 57 oriented group quartets, 36 disjoint intact rectangles reject all 228 proposed physical donor rows. At this assignment the rectangle rank is 81 and $2^{147}$ tails pass those equations. The full coupled calculation below gives $2^{119}$ tails with an actual modulo-eight bulk witness. The test compares the general solver and the rectangle space against sign enumeration, and checks uniform sampling by testing each possible rank through small widths. [Exact replays](../tests/test_odd_scores_mod_eight.py)

## How many tails pass all the modulo-eight native equations?

Suppose $16\mid G$, $M\equiv4\bmod8$, $4\mid t$, and a full real sign Hadamard donor of order $M$ is supplied. At a fixed assignment let $T$ count the tails $z\in\{\pm1\}^M$ for which *some* $y\in\{\pm1\}^G$ satisfies all native group equations modulo eight. Let $r_B$ be the rank of the parity mask and the binary row contrasts of the retained bulk (defined below). There are just two possibilities. Either the coupled linear system is inconsistent, or the allowed tail sign bits form one affine space, with
\[
             T=2^{r_B},\qquad G/2-d\le r_B\le G/2.                   \tag{6}
\]
Every such tail has exactly $2^{G-r_B-1}$ bulk witnesses. Thus in the second case there are exactly $2^{G-1}$ pairs and $\log_2 T=(1/2+o(1))M$ when $d=o(G)$. For quaternion-equivariant assignments a choice between two placements always suffices to attain the second case when $g>4$ and $d\ge4$. The final argument gives a larger family of placements as well.

At the given assignment form the odd matrix $D_*=[E^{\mathsf T}B\mid F]$ with $M$ rows and $G+M$ columns. Its integer row Gram is $(\lambda+M)I$, where $\lambda=M+\ell d$ and $\ell=t-1$. The formula $\lambda=\ell G-(\ell-1)M$ gives $\lambda\equiv8\bmod16$, so $(\lambda+M)/4$ is odd. The linear conditions for a sign vector in the kernel modulo eight have row masks $\mathbf1$ and $u_i=(D_{*,i}-D_{*,0})/2\bmod2$ for the $M-1$ nonreference rows. Their sums are compatible at the initial parity check: taking inner products of distinct odd rows modulo four gives equal parity for the counts of entries equal to three modulo four, since $G+M$ is divisible by four. Consequently the sums of the rows are all equal modulo four.

The Gram of the $u_i$ over $\mathbb F_2$ is $I+J$: the exact integer Gram before reduction is $(\lambda+M)(I+J)/4$. All $u_i$ are even. Any nontrivial dependence among the $M$ row masks must therefore use every nonreference contrast, since the kernel of $I+J$ at the odd size $M-1$ consists precisely of the constant vectors.

Write $V=\sum_{i>0}(D_{*,i}-D_{*,0})/2$ over the integers and $v=V\bmod2$. It is the sum of the contrast masks and is perpendicular to them and to $\mathbf1$. Consider a particular solution $b$ of the linear system. For a homogeneous direction $w$, the slope of the remaining quadratic at $b$ is $q(w)+b\cdot w$. For the direction $v$ the linear difference equations give $b\cdot v=\sum_j V_j/2\bmod2$. Also
\[
       \|V\|^2=(\lambda+M)M(M-1)/4,\qquad
       D_{*,0} V^{\mathsf T}=-(M-1)(\lambda+M)/2.
\]
The first number is zero modulo four, so the even weight of $v$ is zero modulo four as well (an integer square modulo four detects parity). Substituting the binary shadow $(D_{*,0}-\mathbf1)/2$ in $q(v)$ shows that the slope at $v$ equals $D_{*,0}V^{\mathsf T}/2\bmod2$, which is one. This slope is the same at every linear solution: $v$ belongs to the span of the equation masks and is therefore perpendicular to their common kernel.

The slope of the global mask $\mathbf1$ is zero, since reversing every sign preserves all the native zero-score congruences, or directly because its weight $G+M$ is divisible by four and the parity equation is satisfied. Thus $v$ can be neither zero nor $\mathbf1$ on a consistent system. This rules out the only possible row dependence. Conversely full rank $M$ guarantees consistency of the linear equations. The joint affine space then has dimension $G$.

The restriction of $v$ to the donor coordinates is constant. Indeed it is the sum of the binary sign shadows of all the rows of $F$, up to a constant. After normalizing $F$, every column has either zero or $2m$ minus signs; the sum is therefore zero. Switching row signs adds a constant, and switching a column toggles an even number of entries. Add the global mask $\mathbf1$ to $v$ if needed to get a mask supported entirely in the bulk. The resulting mask still preserves the linear equations and changes the quadratic value on *every* joint linear solution. Thus each projected linear tail has witnesses, and exactly half the bulk choices in its fiber are witnesses. In particular a uniform joint linear word followed, if necessary, by this one bulk change gives a uniform exact modulo-eight pair with a uniform tail.

For a fixed compatible $z$, the binary bulk fiber has dimension $G-r_B$. The projection of the $G$-dimensional joint affine space onto the tail consequently has dimension $r_B$. It remains to bound this rank. First use the full $G$-square $B$. The rank of the binary masks consisting of its row contrasts and $\mathbf1$ is exactly $G/2$. Work over the integers localized at 2 and let $a_1\le\cdots\le a_G$ be the 2-adic exponents of the Smith invariant factors of $B$. Since $B^{\mathsf T}=\lambda B^{-1}$, transpose preserves the invariants and reversal gives $a_i+a_{G+1-i}=3$. There is exactly one zero exponent since $B\bmod2=J$ has rank one. The counts of exponents zero, one, two and three are therefore $1,G/2-1,G/2-1,1$.

Negate rows and columns to make the first row and column all one modulo four. Column sign changes do not alter the reductions modulo two of the row contrasts. A row sign change adds only a multiple of the mask $\mathbf1$ to each affected contrast. Pivot at the resulting odd top-left entry. The remaining Schur complement divided by two reduces modulo two to the deleted row-contrast matrix: the quotient of a first-column entry by the pivot is one modulo four. Its rank is the number of invariant factors of exponent one, namely $G/2-1$. The full contrast masks have first coordinate zero in this normalization. Adding $\mathbf1$ gives the claimed rank. Deleting $d$ rows loses at most $d$ binary dimensions, taking the full matrix's reference row among the retained rows. This proves (6). At the order-996 control the retained bulk has rank $119$, so exactly $2^{119}$ tails have witnesses and each has $2^{136}$ bulk witnesses. The function project_group_tails computes the entire projected affine space, checks the bulk change, and directly samples uniform pairs. [Implementation](../code/odd_scores_mod_eight.py)

### Choosing the assigned groups

Suppose $B$ commutes with the two signed group actions and $F$ is their compatible full donor. For any integer
\[
               1\le b\le\min\{g/4-1,\ M/4,\ d/4\},
\]
choose $b$ distinct coarse quaternion orbits. For each, reserve the two copies at the spatial positions zero and infinity as alternative locations for a different donor quartet. Fix all other $M/4-b$ donor locations outside these reserves, which is possible because $M/4-b\le G/4-2b$. Thus there are $2^b$ placements. At least $2^b-1$ give full rank $M$ in the coupled binary linear system and therefore satisfy (6).

Indeed a dependence among $\mathbf1$ and the $M-1$ contrast masks $u_i$ must use *every* $u_i$ or none. Taking dot products with all the $u_i$ proves this from the Gram $I+J$ and the even weights of the $u_i$. In a dependent placement their sum must therefore be globally constant. We examine its restriction to the bulk columns modulo constant vectors. It is the sum of the retained rows of $B$ divided by two, modulo two: any assignment sign changes contribute only constant masks, and the subtracted $M/2$ copies of the reference row vanish modulo two. Equivalently it is the sum of the binary sign shadows $(B_i-\mathbf1)/2$ of the retained rows modulo constants.

Move a coarse quartet $I$ from infinity to zero. In the shadow of $(-S+tV)\otimes H$, the change cancels: the $S$ shadow is common to the two spatial sites, and the remaining spatial shadow occurs four times. In the term $W\otimes D$ of the group matrix, $D$ is even. Its infinity row is zero modulo four, whereas its row at zero divided by two is $\mathbf1$ modulo two, by $D\equiv(I+P_0)(I-C)\bmod4$. Thus the move contributes exactly
\[
                     ((W^{\mathsf T}1_I)\bmod2)\otimes\mathbf1_h
\]
to the bulk shadow modulo constants. The coefficient matrix $W$ has odd weight $c$, so $WW^{\mathsf T}=cI$ makes it invertible modulo two, and its odd column weights give $W^{\mathsf T}\mathbf1=\mathbf1$. The indicators of the reserved disjoint coarse quartets remain independent modulo constants because they leave at least one coarse quartet out. Their images above are therefore also independent modulo constants. At most one placement has a constant bulk sum and could permit the dependence. Every other placement achieves full binary rank, which permits any right-hand sides of the $M$ equations. This proves the claimed modular feasibility across the stated placements. It supplies no estimate for how many of their modulo-eight witnesses have zero integer scores.

At real order 116 take $g=8,h=t=4$, weights $(7,0,1)$ and a Paley donor of order 20. There are 56 ways to choose five of the eight oriented quaternion group orbits in increasing order. The exact replay finds 53 consistent placements, with projected tail dimensions 11, 12, 13, 15 and 16 attained 1, 16, 4, 24 and 8 times, respectively. Each of these placements has $2^{31}$ modulo-eight pairs; the other three have none. For every fixed choice of four other orbit locations, at least one of the two candidates at zero and infinity passes, as the placement argument predicts.

## Physical sign rows and maximal native frames

The affine space in (6) is also the exact projection of the physical native modulo-eight equations when the bulk signs may vary inside each group. For a physical solution the averaged equation above gives
\[
                  E^{\mathsf T}B(\ell^{-1}s)+Fz=0\bmod8 .
\]
Replace each odd coordinate of $\ell^{-1}s$ by the unique sign $y_j$ congruent to it modulo four. Since $B$ has odd entries, the resulting change in every output coordinate is the same multiple of four modulo eight. Consequently $(y,z)$ satisfies all the coupled linear equations, including row differences. Only their final common quadratic bit could be wrong. On a consistent placement the bulk change in the proof of (6) corrects it with $z$ fixed. Conversely any group-constant modulo-eight witness gives a physical modulo-eight witness by repeating its signs. Thus even the averaged native equations have the same projection onto $z$ as all the physical native congruences. An integer-orthogonal physical row must have a tail in this affine space.

**An obstruction for a prescribed prefix.** An orthogonal sign prefix of length $n\equiv4\bmod8$ cannot be extended if a nonempty even subset of its rows has constant coordinatewise product. Suppose a new sign row existed and multiply columns by its entries. Each old negative-entry mask $b_i$ now has weight $n/2$, which is even. Every pair of these masks meets in the odd number $n/4$, by orthogonality. For a subset of even size the sum of its masks over $\mathbb F_2$ is constant, since the column normalization preserves the product. Taking its dot product with one constituent mask gives zero from that constant vector and one from the other masks in the subset, a contradiction. A subset of four rows with constant product is the familiar closed quadruple. [Orrick, *Switching operations for Hadamard matrices*](https://doi.org/10.1137/050641727)

When the total number $k$ of old rows is $4\bmod8$, the modulo-eight version has an exact count. There are zero words satisfying all the inner-product congruences when the total product of the $k$ rows is constant, and exactly $2^{n-k-1}$ words when it is nonconstant. Apply the contrast calculation from (6) to the $k$-by-$n$ sign prefix itself: its row Gram is $nI$, the binary contrast Gram is $I+J$ of size $k-1$, and the sum of its contrasts is the total binary sign shadow of the rows modulo a constant. Thus a dependence together with the parity mask exists precisely when the product is constant. The radical slope computation uses only $n/4$ odd, $k\equiv4\bmod8$, and divisibility of the number of columns by four. As before it rules out a modular solution under that dependence and bisects the $2^{n-k}$ linear masks otherwise.

For a consistent native placement the physical count is therefore $2^{n-\ell M-1}$. Each of the $2^{r_B}$ admissible tails occurs equally often. Indeed in the physical version of the contrast calculation the donor columns consist of the same full donor repeated $\ell$ times, up to the signed assignment. The sum of its donor sign shadows is again constant. The physical quadratic change therefore acts entirely in the bulk, and bisects every fiber of the physical linear space. The number of physical modulo-eight bulk witnesses per admissible tail is $2^{n-\ell M-r_B-1}$. A positive count alone gives no integer-orthogonal row.

**Making a maximal assignment.** Suppose $4\mid t$, $16\mid G$, $M\equiv4\bmod8$, $0<M\le G$, and $d=G-M\le g(h-2)$. A full compatible donor is given. Pair the $g$ coarse labels and the $h-2$ spatial sites outside zero and infinity, using spatial pairs $\{x,-x\}$. This produces $g(h-2)/4$ disjoint rectangles. Delete any $d/4$ of them, so exactly $M$ group labels remain. Down each bulk column, the unsigned sum of the four $B$ rows on a deleted rectangle vanishes modulo four: its alternating sum vanishes there and the difference is twice a sum of two odd entries. The full $B$ sums down its columns also have a common residue modulo four. To see this, write each column as $\mathbf1+2c_j\bmod4$. Distinct columns have dot product zero and $4\mid G$, so the parity of $\sum c_j$ is the same for all columns. The retained group column sums therefore share one even residue.

The donor likewise has one even column-sum residue modulo four. Include in its rows any signs used in assigning them to the retained groups. If the two residues differ, reverse one assigned donor row when working with real signs. For a quaternary-equivariant placement, choose the coarse pairs $(i,Ji)$ for the fixed signed quarter-turn on coarse coordinates. Every deleted rectangle then consists of two full group orbits. Assign real pairs of the full quaternary donor to the remaining orbits. A quarter-turn on one assigned pair permutes two physical donor rows and negates one of them, changing the donor column-sum residue by two throughout. This also holds on returning from oriented pair bases to physical coordinates: conjugating the quarter-turn by the fixed basis signs gives a signed swap with exactly one minus sign. Thus the residues can be made equal while preserving the quaternary action.

In the actual $\ell M$ native rows the sum on each bulk physical column is the sum of the corresponding retained $B$ column, by $P^{\mathsf T}X=BP^{\mathsf T}$. The sum on a donor column is $\ell$ times its assigned donor column sum. Multiplying an even residue by the odd $\ell$ preserves it modulo four. All physical column sums now agree modulo four. The parity of the number of minus signs per column is determined by that residue, so the product of all native rows is constant. The prefix criterion applies since $k=\ell M$ and $n=\ell G+M$ are both $4\bmod8$. These prescribed native rows form an inclusion-maximal real partial Hadamard matrix of deficiency $n-\ell M=M+\ell d$. At widths where the scalar-group construction supplies a full Paley donor and a near-full native height, this assignment gives a maximal frame at precisely that height. Row and column signed permutations preserve maximality. The placement above preserves a single quaternary action. The next construction preserves both quaternion actions when enough group orbits are available for deletion.

The order-116 replay gives a specific maximal assignment that does preserve **both** quaternion actions. At $(g,h,t)=(8,4,4)$ with donor order 20, its five oriented group quartets are numbered $0,2,3,4,5$ in the zero-based order of the test. The replay forms all 60 native real rows of length 116, verifies their quaternion blocks and integer Gram, and checks their constant product. A second assignment using the same parameters admits $2^{55}$ physical modulo-eight words, including words that vary within groups. Another control at the same width deletes three quarter-turn-invariant rectangles and checks both orientations of one donor pair. Both assignments preserve the complex action; their physical modulo-eight counts are zero and $2^{55}$. [Physical replay](../tests/test_odd_scores_mod_eight.py)

### Preserving both quaternion actions

Suppose the coefficient design and the full donor have the two compatible
quaternion actions. The maximal assignment can preserve both actions when
\[
              2g-4\ \le d\ \le g(h-2).
\]
These inequalities hold in the near-full parameter ranges where \(g=o(d)\)
and \(d=o(G)\). We use entire quaternion orbits of group labels, each of
size four.

Let \(I_1,\ldots,I_q\) be the coarse quaternion orbits, with \(q=g/4\).
For an odd integer \(b\) put \(\beta(b)=(b-1)/2\bmod2\). At coarse
input column \(j\) define
\[
       s_i(j)=\sum_{k\in I_i}\beta(S_{kj}),\qquad
       w_i(j)=\sum_{k\in I_i}W_{kj}\pmod2 .
\]
Both vectors are constant within each input orbit. In signed orbit bases
all four columns of a sign block of left quaternion multiplication have
the same product. Undoing the row orientations changes that product by a
fixed sign. Reversing a column preserves the product of its four entries.
This proves the assertion for \(s_i\). For \(w_i\), the matrix \(W\)
reduced modulo two commutes with the two unsigned orbit permutations.
Moreover \(W W^{\mathsf T}=cI\) with \(c\) odd, so \(W^{\mathsf T}\) is
invertible over \(\mathbb F_2\). Its images \(w_i=W^{\mathsf T}1_{I_i}\)
of the orbit indicators form a basis of the \(q\)-dimensional space of
orbit-constant vectors.

For a spatial label \(r\), put \(e_r=D_{r,:}/2\bmod2\), using the even
matrix \(D\) at the start of this note. The sum of the four binary
shadows of \(B\) over the group orbit \(I_i\times\{r\}\) is exactly
\[
                  s_i\otimes\mathbf1_h+w_i\otimes e_r.
\]
In the sign term \(-S\otimes H\), the extra signs in each spatial
entry occur four times. The term \(tV\otimes H\) vanishes modulo four.
The remaining term is \(W\otimes D\). As in the placement calculation,
\(e_\infty=0\), \(e_0=\mathbf1_h\), and \(e_x=e_{-x}\) at every
nonzero finite label.

Fix one coarse orbit \(I_a\) and write \(s_a=\sum_i\epsilon_i w_i\).
Delete this orbit at zero if \(\epsilon_a=1\) and at infinity otherwise.
For each \(i\ne a\) with \(\epsilon_i=1\), delete its copies at both
zero and infinity. The total deleted shadow is zero. This uses an odd
number of quaternion orbits, at most \(2q-1\), while the required number
\(d/4\) is also odd. The lower bound on \(d\) gives sufficient room.
Complete the deletion with pairs \(I_i\times\{x\},I_i\times\{-x\}\),
each contributing zero shadow. These supply \(q(h-2)/2\) disjoint
pairs, enough by the upper bound on \(d\). The retained bulk column sums
therefore have a common residue modulo four.

In signed quaternion bases, assign the full donor to these remaining
orbits. Its expanded columns have constant product. If the tail and
bulk products differ, apply the quaternion algebra automorphism
\(i\mapsto j,\ j\mapsto-i,\ k\mapsto k\) to every donor entry. It
preserves the flat quaternion alphabet, conjugation and the donor Gram.
On the four real components of each symbol it permutes two and reverses
one, changing the product of every physical donor column in each
quaternion row block. The number \(M/4\) of blocks and their replication
factor \(\ell\) are both odd, so this reverses the entire tail product.
The resulting native frame is quaternion-equivariant and has constant
column product, hence it admits no additional real sign row.

### A maximal frame at every sufficiently large order congruent to four modulo eight

The [pointwise quaternion juxtaposition](independent_quaternion_extensions_across_scales.md#initial-frames-and-the-count-of-orders)
also admits a maximal choice. For every sufficiently large odd \(m\),
it gives \(a+b=m\) with \(a=m/2-O(m^{3/4})<b\), a full flat quaternion
Paley matrix at width \(a\), and a real Hadamard matrix \(H_b\).
Keep all \(a\) quaternion rows on the left. On the right use \(a\)
distinct rows \(h_i\) of \(H_b\), replacing each by \(h_i q_i\) for
a flat unit quaternion \(q_i\) of our choice. For distinct rows the
right-hand inner product is \(q_i\overline{q_j}\langle h_i,h_j\rangle=0\).
The full row Gram after concatenation is \(mI_a\).

The real left panel is a square sign Hadamard matrix of order \(4a\).
Any two of its columns differ in \(2a\) positions, so they have the same
product. On the right, the four real rows belonging to \(h_i q_i\) have
column product equal everywhere to the product of the four component
signs of \(q_i\). Each sign of \(h_i\) occurs four times in that
product. Choose the last symbol's component signs so the two panel
products agree. The \(4a=n/2-O(n^{3/4})\) real rows at width \(n=4m\)
are now inclusion-maximal and still form quaternion blocks. This is an
existence statement about a particular partial frame at each order.

At width 28 the same argument uses the width-three quaternion Paley
matrix and three rows of a real \(H_4\). At width 116 the orbit rule
above deletes quaternion orbits \(0,4,5\). Applying the indicated
automorphism aligns the donor column product with the bulk. The
[integer replays](../tests/test_odd_scores_mod_eight.py) check the
quaternion Grams and both column products.
