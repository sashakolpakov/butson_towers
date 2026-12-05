# Exact cyclic correlations at prescribed shifts

For four sign words on the odd cycle of length \(m\), let
\[
 R(s)=\sum_{t\in C_m}\sum_{i=1}^4 w_i(t)w_i(t+s).
\]
If every nonzero shift gives zero, the four circulants give a real
Hadamard matrix of order \(4m\). Here the words are symmetric under
\(t\mapsto-t\). We can force exact zeros at any chosen set of
\(c(m/\log m)^{1/4}\) shifts while realizing prescribed row sums
and divisibility by sixteen everywhere. The argument first chooses
the signs from two binary words, then uses two-bit changes to
control the individual correlations.
[Array construction](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group) ·
[Simultaneous zeros](#prescribing-exact-shifts-while-keeping-all-the-congruences) ·
[What uniform sampling gives](#the-distribution-at-the-next-modulus)

## Symmetric words with prescribed sums and every correlation divisible by sixteen

At every sufficiently large odd length \(m=2r+1\), prescribe four odd
integers \(g_i\) with \(\sum g_i^2=4m\). There are four symmetric sign
words with these sums such that, simultaneously for \(1\le s\le r\),
\[
             16\mid R(s),\qquad |R(s)|\le C\sqrt{m\log m}
\]
with an absolute \(C\). The symmetric words use the four axes of a
Williamson array. We give the signs explicitly for every choice of axes
and then choose the axes to obtain the four sums.

**The orientation formula.** Write \([t]=\min(t\bmod m,-t\bmod m)\).
A bit attached to a site \(s\in[1,r]\) is extended by reflection, with
value zero at the origin. Two such bit words \(x,y\) give polynomials
\(X,Y\in\mathbb F_2[C_m]\). Take \(c=(1,1,1,1)^{\mathsf T}\), label
the four columns \(h_{ab}\) of \(H=J-2I\) by \((a,b)\in\{0,1\}^2\),
and set
\[
  \eta_s=[z^s](X^2+XY+Y^2),\quad f(a,b)=a+b+ab\pmod 2,\qquad
  w(0)=c,\quad w(\pm s)=(-1)^{r+f(x_s,y_s)+\eta_s}h_{x_s y_s}.
\]
Here \([z^s]\) extracts a coefficient on the cycle. Then \(16\mid R(s)\)
at every nonzero shift. To see this, pair the edge \((t,t+s)\) with
\((-t-s,-t)\). Its unique fixed edge contributes four. The two edges
through zero contribute four times the sign on the axis at \(s\).
The other \(r-1\) pairs contribute eight modulo sixteen when their
axes match. The indicator of matching at \(t,u\) modulo two is
\(1+f_t+f_u+x_ty_u+y_tx_u\). In the sum over those pairs each
reflection class occurs an even number of times in the linear terms
except for the omitted incidences at \([s]\) and \([s/2]\), counted
with multiplicity. Division by two is in \(C_m\). The cross terms add
to \([z^s]XY+x_{[s/2]}y_{[s/2]}\), restoring the omitted fixed edge
in the convolution. Thus the parity of the number of matches is
\(r-1+f_s+\eta_s\). This proves the formula, including uniqueness of
the sign for fixed axes. The search code uses forced signs on the
[Williamson multiplier charts](../../search/docs/WILLIAMSON_SYMMETRY_SEARCH.md#the-signs-are-forced-by-the-axes).

**The target and its congruences.** Change the signs of the requested
rows for now so that \(g_i\equiv m\bmod4\). Let \(u=(g-c)/2\) and
\(z=Hu/4\), so the required vector of signed site counts on the four
axes is \(z\). Indeed \(H^2=4I\). All \(u_i\equiv r\bmod2\) and
\(\sum_i(u_i^2+u_i)=2r\), hence \(\sum_i u_i\equiv2r\bmod4\) and
\(z\) is integral. The norm identity now reads
\[
                  \sum z_{ab}+2\sum z_{ab}^2=r .
\]
In particular \(\sum z_{ab}\equiv-r\bmod4\), and all
\(z_{ab}=O(\sqrt m)\).

Take \(y_s=1\) on \(1\le s\le L\) and zero on the rest of the positive
half. Choose \(.128m<L<.132m\), with \(L\equiv z_{01}+z_{11}\bmod2\).
Below we exclude only a bounded number of such \(L\). Put
\(N_1=L\), \(N_0=r-L\), and \(d_{ab}=(-1)^{r+f(a,b)}z_{ab}\).
It suffices to prescribe the four character sums
\[
 U_b=\sum_{y_s=b}(-1)^{\eta_s}=d_{0b}+d_{1b},\qquad
 W_b=\sum_{y_s=b}(-1)^{\eta_s+x_s}=d_{0b}-d_{1b}.
\]
Both targets in class \(b\) have parity \(N_b\). Their residues modulo
four fix the bits \(u_b=(N_b-U_b)/2\bmod2\) and
\(p_b=(U_b-W_b)/2\bmod2\). For any \(X\), \(u_b\) is the sum of the
\(\eta_s\) in that class and \(p_b\) is the sum of its \(x_s\), both
modulo two.

The only affine relation on these four bits is
\(u_0+u_1=p_0+L\bmod2\). Indeed the sum over positive representatives
of the coefficients of \(XY\) is \(\sum_s x_s y_s\) because two distinct
basis terms \(b_i=z^i+z^{-i}\), \(b_j\) give two terms in their
product, and \(b_i^2=b_{2i}\). Squaring permutes the positive
representatives. To see that \(u_1\) is independent of \(p_0,p_1\),
use the dot product on the positive representatives. Multiplication by
any \(b_t\) is self-adjoint there because the incidence
\(i=[j\pm t]\) is symmetric in \(i,j\), with zero indices omitted.
Consequently \(\langle Y,XY\rangle=\langle X,Y^2\rangle\).
The coefficient of \(x_t\) in \(u_1\) is
\(y_{[2t]}+y_{[t/2]}\), which is one for \(t=1\) and zero for \(t=2\),
both of which belong to the first interval. The other two linear
forms are the independent class indicators. The required residues
satisfy the relation. Indeed \(p_0=z_{10}\bmod2\),
\(U_0+U_1=(-1)^r(2z_{00}-\sum z)\) at the target and
\(L\equiv z_{01}+z_{11}\bmod2\). Substituting
\(\sum z\equiv-r\bmod4\) gives the claim.

**Independent changes of four units.** Write \(X=b_1V\) with \(V\)
symmetric and zero at the origin. This is a bijection on the
\(r\)-dimensional space of such bits. Indeed
\(b_1=z^{-1}(z+1)^2\) is invertible on the augmentation ideal since
\(m\) is odd, and it preserves the symmetric subspace of that ideal.
Choose the \(r\) bits of \(V\) independently and uniformly.
The interval gives \(b_1Y=b_1+b_L+b_{L+1}\).

At a site \(.072m<t<.075m\), changing \(V_t\) reverses both signs
\((-1)^{\eta_s}\) and \((-1)^{\eta_s+x_s}\) at the six sites
\[
     s=[2t-2],[2t+2],[t-L],[t+L],[t-L-1],[t+L+1].
\]
At the two further sites \([t-1],[t+1]\) it reverses only
\((-1)^{\eta_s}\). This follows by adding \(b_t\) to \(V\) and
using \((b_t b_1)^2+b_t b_1Y\) for the change of \(\eta\). Four of
the six common sites are in class zero and two are in class one.
Both further sites are in class one. Thus in each of the four sums
the number of reversed signs is positive and even.

All fourteen signs observed by this change can be prescribed
independently at all but boundedly many sites \(t\) in this range.
Here is a rank check uniform in \(m\). Use the eight bits \(\eta_s\)
and the six bits \(x_s\) at the common sites. Double the variable
indices, still identifying opposite labels. The variable indices in
\(x_s\) are \(2s\pm2\). Those in \(\eta_s\) are
\[
                s\pm2,\quad 2s\pm2,\quad
                 2s\pm2L,\quad 2s\pm(2L+2).
\]
We may use the displayed signed representatives of the sites. Treat
the indices first as affine expressions in \(t,L\), up to sign.
For the six sites \(t\pm L,t\pm(L+1),t\pm1\), the two indices
\(s\pm2\) in each row have coefficient one on \(t\) and are private
to that row. After those rows are removed, the rows for \(2t\pm2\)
have respective private indices \(2t\pm4\). The six remaining
two-entry rows \(x_s\) have disjoint supports. This proves rank
fourteen for the formal labels. Accidental identifications of
different labels modulo \(m\), or a label becoming zero, give only
finitely many affine congruences with bounded integer coefficients.
Those with zero coefficient on \(t\) rule out \(O(1)\) choices of
\(L\), and the others rule out \(O(1)\) choices of \(t\) for each
remaining \(L\). This holds for composite as well as prime \(m\)
since \(at=b\bmod m\) has at most \(|a|\) solutions for \(a\ne0\).

In particular each of the eight changes \(\pm4 e_i\) in
\((U_0,U_1,W_0,W_1)\) occurs at a given eligible site with probability
at least \(2^{-14}\). Choose the sum of its reversed signs to be
\(\mp2\) in coordinate \(i\), zero elsewhere. A fixed observed
neighbourhood uses only a bounded number of \(V\) bits. Each bit
belongs to a bounded number of those neighbourhoods by the same
affine congruences (all their coefficients on \(t\) are nonzero).
Greedy selection gives \(\gg m\) disjoint neighbourhoods, which
include the centre bits being changed. By independence, with
probability tending to one there are \(\gg m\) switches of each
kind, still with disjoint neighbourhoods.

**Size of the required changes.** Each character in the four sums
has zero mean except at \(O(1)\) sites. Indeed at a generic site
either character has both variable indices \(s\pm2\) in the doubled
notation above. They can coincide with other indices only at
boundedly many \(s\). Each bit of \(V\) affects a bounded number of
terms. The bounded-differences inequality therefore gives, with
probability at least \(3/4\), absolute values at most \(C_0\sqrt m\)
for all four sums, for sufficiently large absolute \(C_0\).

The same argument controls the correlations. At a fixed \(y_s\) each
physical row entry at \(s\ne0\) equals one of the two characters up
to a fixed sign, since both \(f(x_s,y_s)\) and the indicator of the
chosen axis are affine in \(x_s\). For a fixed \(k\ne0\), the two
characters at \(s,s+k\) have different supports for all but
\(O(1)\) values of \(s\bmod m\), uniformly in \(k\). Compare their
two doubled indices \(s\pm2\) and \(s+k\pm2\). Coincidences with
indices of slope two, or with an opposite index of slope one,
exclude only boundedly many \(s\). With these excluded, equality
would require translation by \(k\) to preserve the two-point set
\(\{-2,2\}\), which is impossible on the odd cycle for large \(m\).
The two terms involving the origin also have bounded contribution.
It follows that \(\mathbb E R(k)=O(1)\). Each bit changes only a
bounded number of physical columns, so the same bounded-differences
inequality and a union bound give \(\max_{k\ne0}|R(k)|\le
C_1\sqrt{m\log m}\) with probability tending to one.

Choose an outcome satisfying the sum and correlation bounds with
all eight switch classes available. The three independent residue
equations admit three pivot bits in \(V\) since multiplication by
\(b_1\) is bijective. Changing these bits first fixes all four sums
modulo four and affects only boundedly many chosen neighbourhoods.
The outstanding integer differences from the targets are
\(O(\sqrt m)\). Use the disjoint switches to fix them in steps of
four. Each step changes every correlation by at most an absolute
constant. Every step preserves divisibility by sixteen by the original
orientation formula. Finally undo the row signs used to normalize the
targets. This proves the assertion.

The [finite construction](../code/symmetric_mod16.py) uses the same
sign formula. After adjusting the three residue bits, its greedy rule
chooses a switch that reduces the squared error of the four target
sums. A finite run can exhaust its improving switches. From the
repository root, one reproducible run is

~~~sh
python -m theory.code.symmetric_mod16 319 257 281 397
~~~

This gives length 101,095. After 45 switches the four physical sums
are as requested. Direct bit rotations verify that all 50,547
correlations are divisible by sixteen, 343 are zero, and the largest
absolute value is 4,928. The [tests](../tests/test_symmetric_mod16.py)
also compare the sign filter with literal cyclic convolution.

The finite implementation can search for specified integer zeros after
attaining the sums. For example,

~~~sh
python -m theory.code.symmetric_mod16 37 51 65 71 --zero-shifts 1 3 5 11 1103
~~~

At length 3,309 the initial correlations at those shifts were
\(160,-464,352,448,80\). The search made all five zero, including
shift \(1103\) of additive order three. The resulting quartet has 55
zero correlations among the 1,654 independent shifts, and its largest
absolute correlation is 624. This finite search can exhaust its
attempts. The following existence proof uses independent local choices
and Fourier inversion.

## Prescribing exact shifts while keeping all the congruences

There are absolute constants $c,C>0$ with the following property.
Let $m$ be sufficiently large and odd. Choose any four odd sums $g_i$
with $\sum_i g_i^2=4m$, and any $K\le c(m/\log m)^{1/4}$ nonzero shifts on
$C_m$, distinct up to sign. Four symmetric sign words with these sums
satisfy
$$
 R(s)=0\quad\text{at the chosen shifts},\qquad
 16\mid R(s),\quad |R(s)|\le C\sqrt{m\log m}\quad(s\ne0)
$$
with the same $C$ at every length. The shifts can include elements of small
additive order in a composite cycle. Use the four margin statistics $U_0,U_1,W_0,W_1$
of the preceding proof. We may assume $K\ge1$.

**Independent changes at the chosen shifts.** Write $S$ for zero together
with both signs of the chosen shifts. Relabel the cycle by a unit so that
no difference of members of $S$ equals $2,4,6$ or their negatives.
For a nonzero difference $d$ and one of these integers $b$, the
congruence $ad=b\bmod m$ has at most six solutions for $a$, since
if soluble their number is $\gcd(d,m)\mid b$. The $O(K^2)$ excluded
values leave a unit. Indeed $\varphi(m)\ge\sqrt m$ for odd $m$, by
taking the product over prime powers. Choose $L$ with the range, parity
and exclusions of the preceding proof. Also exclude $L$ if a difference
in $S-S$ equals $\pm L+c$ for an integer $|c|\le7$. This removes only
$O(K^2)$ choices from an interval of length proportional to $m$.

For a chosen shift $q$, use two bits $V_{[t]},V_{[u]}$ with
$u=2t+q+3\bmod m$. Flipping the bit at $[h]$ can change the
physical columns at the sites
$$
 2h-2,\quad 2h+2,\quad h-1,\quad h+1,\quad
 h-L,\quad h+L,\quad h-L-1,\quad h+L+1
$$
and their negatives. At $2h\pm2$ it reverses the whole column. At $h\pm1$ it changes
the first axis bit $x$, keeping $y$ fixed. Away from the boundaries
of the interval defining $y$, the positions $2h-2,2h+2$ have
the same $y$, as do $h-1,h+1$, $h-L,h-L-1$, and $h+L,h+L+1$.
Each of the four margins thus sees an even number of sign reversals
and its residue modulo four is preserved. Exclude boundary crossings,
coincident sites up to sign, and the origin in either list. These
exclusions cost $O(1)$ choices of $t$. Require $2t+2,u-1$ both to
have $y=0$. Since doubling permutes $C_m$, at least $m-4L$ values
of $t$ meet this last requirement.

For each displacement in $S$, compare the two lists of positions,
including their negatives. If two positions have different integer
coefficients of $t$, a given difference excludes $O(1)$ values of $t$,
also at composite $m$. For equal coefficients, up to overall sign
the comparison is between $2t\pm2$ and $u+d$ with
$d=\pm1,\pm L,\pm(L+1)$. The differences are $q$ plus one of
$0,2,4,6$ or $\pm L+c$, $|c|\le7$. Our exclusions leave only
the pair $2t+2,u-1$ at distance $q$ and its reflection. They also
exclude distance zero. Discarding $O(K)$ parameters therefore leaves
two disjoint lists with just this interaction at tested shifts.

Fix every other bit. For a function of these two bits put
$\Delta F=F(1,1)-F(1,0)-F(0,1)+F(0,0)$. The four margins have
$\Delta F=0$. At the distinguished pair the first column changes by
$\pm2h_a$, and the second changes from a signed $h_b$ to a signed
$h_{b'}$ with $b\ne b'$. All three axes have $y=0$, so $a$ is one
of $b,b'$. Since $H^{\mathsf T}H=4I$, the changes have dot product
$\pm8$. Reflection contributes a second copy with the same sign.
Thus the vector of tested correlations divided by sixteen has mixed
difference $\pm e_q$, for every setting of the other bits.
[Literal checks of all four states](../tests/test_symmetric_mod16.py)

**Choosing the bits and their probabilities.** Reserve
$M=\lfloor c_0m/K^2\rfloor$ pairs of this kind for each of the $K$
shifts, with a sufficiently small absolute $c_0>0$. Also reserve a
sufficiently large constant times $M$ single bits in the interval used
for the four margin changes in the preceding proof. Choose the placements
before drawing $V$. Distinct placements must have disjoint sets of
changed columns, with no difference in $S$ between them. A previous
placement excludes $O(K)$ choices for the next one, since each listed
site is affine in the new parameter with bounded nonzero integer
coefficient. For single bits require disjoint sets of variables in
their fourteen observed characters, and exclude other placements'
centre bits from those sets. This costs $O(1)$ extra choices per
previous placement, by the same coefficient count. Each type has
$\gg m$ possible placements. Reducing $c_0$ makes greedy selection
possible throughout.

Start with independent uniform bits and expose all except the reserved
ones. With probability tending to one, at least $M$ single bits for
each of the four margins change only that margin by four units, up to
sign. The rank-fourteen calculation gives a fixed positive probability
for each type. The tests for their types are independent, and a bit's
type up to sign is independent of its own value. Select $M$ of each
type and expose all other single bits. The four margin residues are
already determined, since the remaining bits preserve them. Their
required joint value has unconditional probability $1/8$ by the
rank-three residue calculation.

We may fix an exposure which meets these requirements and for which
the conditional means of all four margins and all nonzero correlations
are $O(\sqrt{m\log m})$, simultaneously. Indeed the preceding
bounded-differences proof gives each unscaled statistic $F$ the bound
$\mathbb E\exp(v(F-\mathbb EF))\le\exp(Cmv^2)$ with
$\mathbb EF=O(1)$. Conditional Jensen gives the same bound for
$\mathbb E[F\mid\mathcal F]-\mathbb EF$, where $\mathcal F$ records
the exposure and selection. A union bound proves the assertion with
probability tending to one. For this argument the selection may be
defined arbitrarily when too few bits of a type are available.

Use as statistics the differences from the four required margins
divided by four, and the $K$ correlations divided by sixteen.
They are integers, with target zero. Since different placements have
no interacting sites for the tested shifts, the vector is a constant
plus a sum of independent terms, one per placement. The range of every
coordinate of a term is bounded by an absolute constant. First bias
the $M$ single bits of each type to bring its mean margin to target.
Their margin increments are exactly $\pm e_i$. Since the required
margins are $O(\sqrt m)$, changing each probability by
$O(\sqrt{m\log m}/M)$ suffices. This changes the mean of every
correlation, tested or untested, by $O(\sqrt{m\log m})$, as seen by
changing one bias at a time.

For each pair assigned to $q$, change the probabilities of
$00,01,10,11$ from $1/4$ by $(d,-d,-d,d)$. This moves the mean
vector by exactly $\pm d e_q$. Make all $K$ means zero by taking
$|d|=O(\sqrt{m\log m}/M)$, with the appropriate sign for each
pair. Since $\sqrt{m\log m}/M=O(c^2/c_0)$, taking $c$ sufficiently
small ensures that every local state still has probability at least $1/8$.

At an untested shift the mean is still $O(\sqrt{m\log m})$. Each
individual bit in a pair retains its marginal distribution, so only
an edge joining the two lists of this same pair can contribute a
change. At a fixed shift $\ell$, only $O(K)$ pairs can have such an
edge from positions with unequal coefficients of $t$, by the earlier
congruence count, using each parameter at most once per type. Equal
coefficients give $\ell=\pm(q+b)$ for one of a bounded number of
offsets $b$ depending only on $L$. These occur for $O(1)$ types and
at most $O(M)$ reserved pairs. Each pair changes this mean by
$O(|d|)$, and $K\le M$.

**The probability of hitting the integer target.** We give the estimates
since the number of equations grows with $m$. Write $D=K+4$,
$n_0=O(KM)$ for the number of independent terms and
$\theta=(u,v)\in[-\pi,\pi]^D$, with $u$ on the margins and $v$
on the shifts. The covariance matrix is $\Sigma$ and
$Q(\theta)=\theta^{\mathsf T}\Sigma\theta$. For each single bit of
type $i$ orient its increment as $(e_i,b)$ and let $\bar b_i$ be the
average of those $M$ vectors $b$. They have $\|b\|_\infty\le C$.
The four-state terms of type $j$ have mixed difference $\pm e_j$ in
the lag coordinates. Hence
$$
 Q(\theta)\ge c_1 M\left(\|v\|_2^2+
               \sum_{i=1}^4 |u_i+\bar b_i\cdot v|^2\right).       \tag{1}
$$
Indeed a variance is half the mean squared difference between two
independent copies. Among four states some contrast in direction
$\theta$ has magnitude at least $|v_j|/2$. For the single bits
average $(u_i+b\cdot v)^2$ and use Jensen. All local states have
probabilities bounded away from zero.

For each possible centered state vector $x$ of a term, (1) gives
$x^{\mathsf T}\Sigma^{-1}x\le\lambda=C_2 K/M$. Indeed
$|x\cdot\theta|$ is bounded by a constant times
$\sum_i|u_i+\bar b_i\cdot v|+\sqrt K\|v\|_2$, since its coordinates
are bounded. Square and use (1), then take the supremum over $Q=1$.
Let $\phi$ be the characteristic function of the integer target
statistics. For each lag type its mixed contrast also holds on the
circle. Some two of the four phases have circular separation at least
$|v_j|/2$. Expanding the squared modulus of the average in cosines
gives
$$
                       |\phi(\theta)|\le \exp(-c_3M\|v\|_2^2).   \tag{2}
$$

Put $r_0=A\sqrt{K\log m/M}$ with a large fixed $A$. Use the region
$\mathcal I$ given by $\|v\|_2\le r_0$, $\|u\|_\infty\le C_3\sqrt K r_0$.
For sufficiently large $C_3$ and sufficiently small constant $c$ in
the theorem this is inside the torus integration cube. Outside
$\mathcal I$ in that cube, (2) gives decay $\exp(-c_4 A^2 K\log m)$
if the lag bound fails. If only a margin bound fails, its $M$ single-bit
phases $u_i+b\cdot v$ have wrapped distance at least $|u_i|/2$ from
zero. They give the same decay. Within $\mathcal I$ every centered
state phase has magnitude at most $C_4\sqrt K r_0$. This is
$O(AK^2\sqrt{\log m/m})$ and is smaller than any required fixed
positive constant by decreasing $c$.

Compare the integral in $\mathcal I$ to
$Z=\int_{\mathbb R^D}\exp(-Q/2)\,d\theta$. Its normalized value
$Z/(2\pi)^D$ is at least $\exp(-C_5 K\log m)$, since bounded coordinate
ranges give $\|\Sigma\|\le C D n_0$. Take $A$ large enough that the
integral of $|\phi|$ outside $\mathcal I$ is $o(Z)$. Under the Gaussian
law of covariance $\Sigma^{-1}$, (1) also gives $Q\ge c_6A^2K\log m$
outside $\mathcal I$ in all of $\mathbb R^D$. Since $Q$ has the
chi-square law with $D$ degrees of freedom, that set has probability $o(1)$.

Write $b(\theta)=\max_x|x\cdot\theta|$ over all possible centered
states and $X_h$ for the centered random state of term $h$. For
small $b(\theta)$, Taylor expansion gives
$$
 \log\phi(\theta)=-Q(\theta)/2-iT(\theta)/6+O(b(\theta)^2 Q(\theta)),
 \qquad T(\theta)=\sum_h\mathbb E(X_h\cdot\theta)^3.             \tag{3}
$$
The fixed and linear phases cancel because the mean is zero. For
each term, the fourth moment remainder is bounded by $b^2$ times
its variance, and taking the logarithm costs at most a constant times
the squared variance. This proves the indicated error.

To bound the cubic term put $Y_h=\Sigma^{-1/2}X_h$. Then
$\sum_h\mathbb E Y_hY_h^{\mathsf T}=I_D$ and $\|Y_h\|^2\le\lambda$.
For a standard Gaussian vector $G$ and fixed $y,z$, pairing its
six factors gives
$$
 \mathbb E[(G\cdot y)^3(G\cdot z)^3]
   =9\|y\|^2\|z\|^2(y\cdot z)+6(y\cdot z)^3.
$$
Apply this to independent draws from each pair of terms, also when
their indices coincide. In the first contribution,
$\|\sum_h\mathbb E(\|Y_h\|^2Y_h)\|^2\le\lambda D$. Project onto any
unit direction and apply Cauchy–Schwarz, using the covariance identity
and $\sum_h\mathbb E\|Y_h\|^4\le\lambda D$. In the second, the
sum of expected squared inner products is $D$ by the covariance
identity, and every inner product is bounded by $\lambda$. Thus
$\mathbb E T^2\le15\lambda D$ under the Gaussian law for $\theta$.

Take $B=C_6\sqrt{\lambda\log m}$ for a large fixed $C_6$. Each
state phase has variance at most $\lambda$ under this Gaussian.
There are $O(n_0)$ possible states in total, so $b>B$ has probability
$o(1)$. On $\mathcal I\cap\{b\le B\}$, (3) gives an integrated
absolute error in replacing $\phi$ by $\exp(-Q/2)$, divided by $Z$,
of at most
$$
     \mathbb E(e^{C_7B^2Q}-1)+\mathbb E|T|/6
                  \le O(DB^2)+O(\sqrt{\lambda D}).
$$
The chi-square exponential moment is $(1-2C_7B^2)^{-D/2}$.
Since $DB^2=O(K^4\log m/m)$ this error is less than $1/4$ for
sufficiently small $c$.

The remaining part of $\mathcal I$ has small integral of $|\phi|$.
On a shell $w<b\le2w$, (3) bounds it by
$\exp(-(1/2-C_8w^2)Q)$. The largest $w$ is small by the choice of $c$.
Relative to $Z$, the integral of this bound over the shell is at most
$$
        \exp(C_9 D w^2)\,O(n_0)\exp(-c_9 w^2/\lambda).
$$
Indeed the Gaussian with its precision multiplied by $1-2C_8w^2$
has state variances at most $2\lambda$. Its determinant accounts for
the first factor. Since $D\lambda$ is small, the last exponential
dominates. Sum over $w=B,2B,4B,\ldots$ to get $o(1)$ for large $C_6$.
Thus the real integral of $\phi$ is at least $Z/2$ for all sufficiently
large $m$. Fourier inversion on the integer lattice gives probability
at least $\exp(-C_{10}K\log m)$ of attaining the exact target.

At any untested shift, changing one of the $O(KM)=O(m/K)$ remaining
independent choices changes only boundedly many physical columns and
hence changes the correlation by $O(1)$. Bounded differences about
its adjusted mean gives probability at most
$2\exp(-c_{10} A_1^2 K\log m)$ of a deviation exceeding
$A_1\sqrt{m\log m}$. Choose $A_1$ large enough that the sum of
these probabilities over all untested shifts is smaller than the
probability of the exact target. Some quartet meets all the asserted
requirements. Undo the unit relabeling and row sign changes to recover
the original shifts and the requested signs of the row sums.
If all nonzero shifts are tested, every two distinct changed columns
are separated by a tested displacement. The placement argument can
then no longer make different pairs of free bits independent in the
correlation equations. Exact vanishing at all shifts remains open.

**Ordinary sign squares at every sufficiently large admissible order.**
Fix $\epsilon>0$. At every sufficiently large $n=4m$, label the rows
and the columns of a sign square by four copies of $C_m$. Prescribe
up to $n^{1/4}/(\log n)^{1/4+\epsilon}$ nonzero displacements.
One can make all pairs in different copies perpendicular, together
with all pairs in a single copy at a prescribed displacement, on both
the row and the column side. Every other off-diagonal inner product
is divisible by sixteen and has magnitude at most
$O_\epsilon(\sqrt n(\log n)^{1/2+\epsilon})$.

Write $m=2^v h$ with $h$ odd. The [short-interval theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex)
already supplies a full matrix when $v+2\ge C3^{\log^*h}$.
Otherwise $2^v=O_\epsilon((\log(2h))^{\epsilon})$ for every fixed
$\epsilon>0$, and $h$ tends to infinity in this range. Keep just the
prescribed displacements divisible by $2^v$, divide them by $2^v$
and identify opposite shifts in $C_h$. Their number is at most
$c(h/\log h)^{1/4}$ for all sufficiently large $n$, by the stated
bound and the freedom to use a smaller exponent on $\log(2h)$.
To obtain admissible odd row sums at any odd $h$, apply an order-four
Walsh matrix to an integral four-square vector of squared norm $h$.
All four outputs are odd since the sum of the inputs is odd.

Take the quartet just proved at $h$. To double the word length,
replace each of its two pairs $A,B$ by
$A(z^2)+zB(z^2), A(z^2)-zB(z^2)$. Even and odd sites separately
contain signs, and adding the two norms cancels the cross terms.
After $v$ doublings all total correlations vanish except at multiples
of $2^v$, where the value is $2^vR_h(s/2^v)$. This gives the claimed
bound and congruence. Use the four circulants in the
[Goethals–Seidel array](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group).
Both Gram matrices have four diagonal circulant blocks with the stated
correlations, and zero blocks elsewhere.

## The distribution at the next modulus

Let $m$ be sufficiently large and odd and fix admissible sums. For any
$k\le c\sqrt{\varphi(m)}$ chosen nonzero shifts up to sign, the interval and
unit relabeling can be chosen so that the following holds for the uniform
bits $V$, conditional on the exact four sums. For every integer $B\ge2$
and every vector $b\in(\mathbb Z/B)^k$,
$$
 \left| B^k\Pr\big((R(s)/16)_s=b\bmod B\mid
                        \text{the four sums}\big)-1\right|
       \le C m^2 B^k\exp\big(-c_1m/(kB^2)\big),\qquad k\ge1 .
$$
For $B=2$ and small enough $c$ this gives exponentially small relative
error. Every pattern of divisibility or failure modulo 32 occurs on
physical words with the required sums.

First, the required sums have probability $\gg m^{-2}$. Reserve a
positive fraction of the disjoint single-bit switches in the margin
proof. Expose everything except a fixed number $\gg m$ of each of
the four successful types. There are that many with probability tending
to one. The four conditional mean margins lie within $C_0\sqrt m$ of
target with probability at least $15/16$, by the conditional exponential
moment estimate for large fixed $C_0$. The required residues have
probability $1/8$, so the intersection has probability bounded away
from zero. Under each such exposure, each margin divided by four is
a constant plus a fair binomial on $\gg m$ bits, possibly after
reversing individual bits. The four binomials are independent and each
required count is within $O(\sqrt m)$ of its mean. Stirling's formula
gives probability $\gg m^{-1/2}$ in each coordinate.

Choose the unit and $L$ as before. The new bound on $k$ still leaves
choices after the $O(k^2)$ exclusions. Take a nontrivial character
of $(\mathbb Z/B)^k$, supported on $w$ shifts, and pick a shift $q$
in its support. We now need pairs only for the single type $q$ and
isolation only from the $w$ shifts actually tested. Each previous
pair excludes $O(w)$ placements, so we may reserve $\gg m/w$ pairs.
Condition on all other bits. The character phase on each pair has mixed
difference at circular distance at least $2\pi/B$ from zero. Multiplying
by any Fourier character of the four margins preserves this mixed
difference. Taking the average over the independent pairs as in (2)
bounds the modulus by $\exp(-c_1 m/(wB^2))$, uniformly in the margin
frequencies. Integrating over the four frequencies inserts the indicator
of the target margins. Fourier inversion on $(\mathbb Z/B)^k$ and the
lower bound for the probability of these margins give the estimate.

For any one allowed interval $L$ there is also a test of
$k=\lfloor c_2\sqrt m\rfloor$ shifts without relabeling. Select the
shifts so that no two among zero and their signed representatives
differ by an element of
$\{\pm2,\pm4,\pm6\}\cup\{\pm L+j:|j|\le7\}$. Each chosen shift
forbids only boundedly many further candidates. Differences between
$q$ and $-q$ exclude only boundedly many candidates initially, since
doubling permutes the cycle. Use the same estimate with $B=2$. Thus
for this particular uniform sampling law, even after conditioning on
the exact margins, the probability of obtaining a full Hadamard
quartet in one draw is at most $\exp(-c_3\sqrt m)$. The estimate
applies to the algorithm that draws the remaining bits uniformly.

**How many shifts vanish in a typical draw?** For a fixed allowed $L$,
let $Z_0$ count the individually zero shifts among $1,\ldots,(m-1)/2$.
Under the same conditioning on the four prescribed sums,
$\mathbb E Z_0\asymp\sqrt m$, and $Z_0\ge c\sqrt m$ with probability
at least a positive absolute constant. These statements can also be
required together with the uniform $C\sqrt{m\log m}$ correlation bound.

To see this, keep $L$ fixed and use the pair placements above without
relabeling. All but $O(1)$ single shifts are eligible. All but $O(m)$
pairs of distinct shifts are jointly eligible, since the list of
forbidden differences is bounded. For $j=0,1,2$ eligible tests, the
unconditional probability of the specified margins and $j$ exact
zeros is $O(m^{-(4+j)/2})$. In fact it is also bounded below by a
positive constant times this quantity. Here the dimension $4+j$ is
fixed. Reserve a fixed positive fraction of $m$ placements for each
type. Failure to obtain the single-bit types has probability
$\exp(-\Omega(m))$ by the independent type tests. With those types
available, the covariance bound (1) and bounded state ranges put all
eigenvalues between $c_1m$ and $C_1m$. The phase bounds used in (2)
give exponential decay $\exp(-c_2 m\|\theta\|_2^2)$ over the
integration cube. When the lag coordinates are small compared to the
largest margin coordinate, use its single-bit phases, and otherwise
use the lag bound. This gives the upper estimate for every exposure
of the other bits. When the margin residues miss, the probability
of the exact target is zero.

For the lower estimate, with probability bounded away from zero the
residues match and the conditional mean is within $C_2\sqrt m$ of
the target in all $4+j$ coordinates. Use conditional Jensen as above,
choosing $C_2$ large enough for the finitely many estimates. On these
exposures retain the original fair probabilities. On
$\|\theta\|_2\le(\log m)/\sqrt m$ the remainder after the quadratic
term in the centered log characteristic function is
$O((\log m)^3/\sqrt m)=o(1)$. Outside this region the preceding
decay suffices. Fourier inversion therefore gives the Gaussian
density at the target plus $o(m^{-(4+j)/2})$. Explicitly the density
is $(2\pi)^{-(4+j)/2}(\det\Sigma)^{-1/2}
\exp(-\mu^{\mathsf T}\Sigma^{-1}\mu/2)$ for the mean difference
$\mu$ from target. The lower covariance bound and $\|\mu\|=O(\sqrt m)$
give the required positive lower estimate.

Divide by the $j=0$ bounds. At each eligible single shift the
correlation equals zero with probability between $c_3/\sqrt m$ and
$C_3/\sqrt m$.
For two jointly eligible shifts the probability is $O(m^{-1})$.
Counting the exceptional pairs with the trivial bound of one gives
$\mathbb E Z_0^2=O(m)$. Cauchy–Schwarz applied on
$Z_0\ge\mathbb E Z_0/2$ gives the asserted positive probability.
Finally the original bounded-differences tail can be made $O(m^{-4})$
by increasing the constant in the maximum correlation bound. Dividing
by the margin probability $\gg m^{-2}$ still leaves a failure
probability tending to zero.

## Prescribing the next bit on a positive fraction of the shifts

Fix any sufficiently large odd $m$, the four admissible sums, and any
interval endpoint $L$ allowed in the margin proof. Keep the uniform
independent bits of $V$ used above. There is an explicit progression $S$
of $k=\lfloor\lfloor m/128000\rfloor/10\rfloor$ positive shifts on which
one can prescribe every parity $R(s)/16\bmod 2$. Even after conditioning
on the four exact sums, each pattern has probability
$2^{-k}(1+O(2^{-c m}))$, for some absolute $c>0$. A randomized algorithm
can impose a chosen pattern and all four sums in expected polynomial
time.

In particular an unmodified uniform draw with those sums has probability
at most $2^{-k}(1+O(2^{-cm}))$ of giving a Hadamard quartet. With
probability $1-O(2^{-c' m})$, at least $k/4$ of these shifts fail
divisibility by 32, by the binomial tail bound. The estimate concerns
this interval model and sampling law. The prescribed-parity algorithm
still leaves both the other shifts and the higher bits of the
correlations to be controlled.

**The positions.** Put $N=\lfloor m/128000\rfloor$,
$t_0=\lfloor73m/1000\rfloor$ and $q_0=16\lfloor m/32000\rfloor$. Use
two lists of variable bits, at
$$
 t_i=t_0+8i,\qquad u_j=2t_0+q_0+3+16j,\qquad 0\le i,j<N.
$$
Take $S=\{q_0+16h:1\le h\le k\}$. The sixteen signed positions
affected by a bit $V_a$ are the eight positions from the two-bit
calculation above and their negatives. All these supports are disjoint
as $a$ ranges over the two lists. No two sites in the first list of
supports, or in the second, have a tested displacement.

Here are the separation estimates. For fixed $L$, the positive
representatives in each list fall into four groups centered at
$2t_0,t_0,L-t_0,L+t_0$ and $2u_0,u_0,u_0-L,u_0+L$, respectively.
Each group's diameter is at most $32N+4<q_0$. Since
$.128m<L<.132m$, the distance between any two different centers is
larger than $.01m$ for large $m$, with one exception, $2t_0,u_0$.
Opposite signs of representatives cannot give a tested displacement,
as all the absolute representatives lie between $.014m$ and $.294m$.
Within a group the sites for two different bits are disjoint: their
centers have spacing at least eight, and the offsets at each center
span at most four. The two exceptional groups have disjoint supports
since $q_0-16N-6>0$.

Across these exceptional groups the four possible differences for
$t_i,u_j$ are $q_0+16(j-i)+d$ with $d=0,2,4,6$. Consequently there
are edges at a tested displacement precisely when $h=j-i$ is in
$[1,k]$. In that case the edges connect $2t_i+2$ to $u_j-1$ and the
two reflected sites. Both sites have $y=0$. The first column reverses
under its switch, and the second changes to the other axis with $y=0$.
The two edges therefore contribute a mixed difference of $\pm16$ to
$R(q_0+16h)$, for every setting of the other bits.

**The binary equations.** Freeze the other $V$ bits and denote the
bits on the two lists by $a,b\in\mathbb F_2^N$. Each column depends
on at most one unfrozen bit. Every correlation is a sum of dot products
of two columns. The separation just proved makes
$\Phi_h=R(q_0+16h)/16\bmod 2$ affine in $a$ for fixed $b$, and affine
in $b$ for fixed $a$. Division by 16 causes no ambiguity because
every choice of the bits gives correlations divisible by 16. The
mixed coefficient of $a_i b_j$ in $\Phi_h$ is one exactly when
$j-i=h$. Each row sum is a sum of a function of $a$, a function of
$b$, and a constant.

Given $0\ne\xi\in\mathbb F_2^k$, write $h_*$ for its last nonzero
index, and extend $\xi$ by zero off $[1,k]$. The cross coefficient
matrix of $\xi\cdot\Phi$ is $B_{ij}=\xi_{j-i}$. Its rows
$0,\ldots,N-h_*-1$ and columns $h_*,\ldots,N-1$ form a lower triangular
matrix with ones on the diagonal. Thus $\operatorname{rank}B\ge N-k$.

For unit-modulus weights $f(a),g(b)$, Cauchy–Schwarz and character
orthogonality give
$$
 \left|\mathbb E_{a,b} f(a)g(b)(-1)^{a^{\mathsf T}B b}\right|
 \le \Pr_{b,b'}\{B(b-b')=0\}^{1/2}
 =2^{-\operatorname{rank}B/2}.
$$
We may include the affine terms and any Fourier character of the four
margins in the weights. Fourier integration inserts the indicator of
the four target sums. Inversion on $\mathbb F_2^k$ and the probability
$\gg m^{-2}$ of those sums, proved above from the independent single
switches, give a relative error at most $C m^2 2^{k-(N-k)/2}$ for
each prescribed pattern. This is exponentially small in $m$.

**Solving for the selected bits.** Fix any background of frozen
bits. For uniform $a$, a given nonzero $\xi$ makes
$b\mapsto\xi\cdot\Phi(a,b)$ constant with probability at most
$2^{-(N-k)}$, since its slopes are a fixed vector plus
$B^{\mathsf T}a$. The union bound shows that the affine map from $b$
onto the $k$ prescribed bits has full row rank except with probability
at most $2^{2k-N}$. One can read its coefficients by toggling the $N$
bits separately and evaluating the correlations. Binary Gaussian
elimination then provides a uniform solution for $b$ at any requested
pattern.

Draw the background and $a$ uniformly, discard deficient rank, and
choose $b$ this way. This samples the uniform law conditioned on the
pattern and full rank, because every accepted linear system has
$2^{N-k}$ solutions. Before the rank test the pattern has probability
$2^{-k}(1+O(2^{-cm}))$, by the same Fourier estimate with constant
weights. Conditional on the pattern, the discarded event consequently
has probability $O(2^{3k-N})$. The four prescribed margins still occur
with probability $\gg m^{-2}$, using the joint estimate above and Bayes'
formula. Repeating this polynomial-time procedure therefore takes
$O(m^2)$ trials on average to impose the four sums as well.

### More than one binary digit on the same progression

Keep the same two lists of $N$ bits and use the first $k$ shifts of the
progression, with $1\le k\le N/10$. For any integer $B\ge2$ and any
prescribed vector $v\in(\mathbb Z/B)^k$, the conditional probability
of $R(s)/16\equiv v_s\pmod B$ at all these shifts satisfies
$$
 \left| B^k\Pr(v\mid\text{four prescribed sums})-1\right|
       \le C m^2 B^k \exp\big(-c(N-k)/B^2\big).
$$
In particular, for each fixed $B$ one can prescribe this residue on a
positive fraction of the shifts. If $B=B(m)$ grows and
$m/B^2\gg\log m$ with ratio tending to infinity, one can prescribe
$\lfloor c_0 m/(B^2\log B)\rfloor$ residues for sufficiently small
absolute $c_0$. These are existence and distribution statements. The
binary elimination algorithm above applies at $B=2$.

Freeze the exterior bits. The same disjoint supports show that the
integer vector of tested correlations divided by sixteen is affine
in each list separately. Its mixed coefficient at $i,j$ is $+1$ or
$-1$ in coordinate $j-i$ when $1\le j-i\le k$, and is zero elsewhere.
For a nonzero Fourier character $\xi$ let $h_*$ be its largest
nonzero index modulo $B$. Write $T_{ij}=\pm\xi_{j-i}$ on the tested
diagonals and zero elsewhere. The signs may depend on the frozen
bits. Factors depending on just one list, including the margin
characters, have absolute value one. Cauchy–Schwarz over the first
list and averaging its independent bits bound the **square** of the
character expectation by
$$
   \mathbb E_{b,b'}\prod_{i=0}^{N-h_*-1}
    \left|\cos\!\left(\frac{\pi}{B}
                   \sum_j T_{ij}(b_j-b'_j)\right)\right|.
$$
We have dropped factors of size at most one. In row $i$ the last
possibly nonzero coefficient is $T_{i,i+h_*}=\pm\xi_{h_*}$.
Integrate these last variables in decreasing row order. At each step
the difference of the two new bits equals $0,1,-1$ with probabilities
$1/2,1/4,1/4$. For any offset $x$ and $d=\pi\xi_{h_*}/B$, the mean
of $\cos^2(x+d(b-b'))$ is
$(1+\cos(2x)\cos^2 d)/2$. Cauchy–Schwarz bounds the mean absolute
cosine by $\sqrt{1-\tfrac12\sin^2 d}\le\exp(-c_1/B^2)$,
uniformly in the offset and the sign of the diagonal. Multiplication
over the $N-h_*$ rows proves the stated exponential character bound,
with a change of absolute constant for the square root. Integrating
over the four margin frequencies, dividing by their probability
$\gg m^{-2}$, and summing over the nontrivial characters gives the
displayed inequality.
