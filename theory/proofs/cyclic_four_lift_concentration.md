# Small correlations with a linear interval of exact zeros

For every sufficiently large odd \(m\), the four disjoint cyclic ternary
words can be sampled with squared total norm \(m\) and every nonzero
scalar correlation divisible by four. Every draw also satisfies \(R(h-j)=0\)
in the integers for \(0\le j\le b\), where \(h=(m-1)/2\). For odd \(h\)
one may take \(b=\lfloor h/4\rfloor\), and for even \(h=2t\) take
\(b=\lfloor t/32\rfloor\). Symmetry gives zero at the negative lags.
For each fixed \(A>0\), with
probability at least \(1-m^{-A}\) the sample also satisfies
\[
             \max_{1\le s<m}|R(s)|\le C_A\sqrt{m\log m}.
\]
Here \(R(s)=\sum_j F(j)\cdot F(j+s)\) for the signed coordinate word
\(F\) on \(C_m\). When \(h=(m-1)/2\) is odd, the two equal blocks have
their reflection bits fixed before sampling.
[Odd-half construction and concentration](cyclic_four_lift.md#choosing-signs-with-small-correlations)
When \(h\) is even, the first sampled block determines which reflected
positions in the second block must have equal signs. We prove the bound
for this conditional choice below.
[Even-half construction](cyclic_four_lift_even.md)

## How many short-block pairs can take equal signs?

Put \(h=2t\), so \(m=4t+1\). Write \(B\) for the long block on
positions \(0,\ldots,h\) and \(X\) for the scalar short block of
length \(h\). The axes in these blocks are disjoint. The two endpoints
of \(B\) have sign \(+1\) and different axes. Each interior pair
\(\{j,h-j\}\) lies on one axis and has a prescribed sign product.
Call a pair aligned if this product is \(+1\); an opposed pair always
contributes zero to its coordinate sum. Fix a feasible choice of the
long-block centre sign and of the three square roots giving the target
sums, as in the even-half proof. Each target has magnitude at most
\(\sqrt m\). On each long-block axis there are at least \(c m\)
aligned pairs, for an absolute \(c>0\) and large \(m\). Use the interval
mask with holes on \(C_t\) of radius
\(b\) about \(0,\pm d,\pm3d,\pm4d\), with \(d=\lfloor t/15\rfloor\).
Convolving their indicator with the four steps \(\pm d,\pm3d\) over
\(\mathbb F_2\) leaves the eight intervals about
\(\pm2d,\pm5d,\pm6d,\pm7d\). The seven holes supply linearly many
aligned pairs on the first axis and the eight intervals supply linearly
many on the second. Indices \(1,\ldots,b\) and their reflections
are aligned on the colour of \(B_0\).
[Interval mask and its sign equations](cyclic_exact_window.md)

Independently on the two axes, distribute the required positive signs
uniformly among the aligned pairs. Orient each opposed pair by an
independent fair sign. For an aperiodic long-block correlation \(C_B(j)\)
write \(P_j=(h-j+C_B(j))/2\bmod2\), \(1\le j\le t\), and \(P_0=0\).
The short-block reflection bits are \(P_{j-1}+P_j\bmod2\). Thus the
number of aligned short pairs is
\[
                M=\sum_{j=1}^{t}{\bf1}_{P_{j-1}=P_j}.
\]
For \(1\le j<t\), \(P_j\) is a fixed bit plus the orientation bit
of long pair \(\{j,h-j\}\). Indeed, reversing a pair changes its
interior edge contributions in reflected pairs, whose combined change
is divisible by four. An edge joining the reflected positions
has unchanged product. At lag \(j\) exactly one of the two endpoint
edges matches its interior axis and its product changes sign when
this pair is reversed. No other long pair changes \(P_j\). At
\(j=t\) the matching endpoint edge meets the fixed centre, so \(P_t\)
is fixed as well.

Writing \(\beta_i\) for the long sign, fix the short signs
\[
            X_i=\beta_i,\qquad X_{h-1-i}=-\beta_{h-1-i}\qquad(0\le i<b).
\]
For \(1\le j\le b\) the \(j\) short edges at lag \(h-j\) cancel the first
\(j\) long edges term by term. The last long edge runs from \(j\) to \(h\)
and has distinct colours. At lag \(h\) only the distinct-colour endpoints
meet. These exact zeros also verify the prescribed reflection bits on the
fixed pairs. For each such \(j\), the lag congruence at \(h-j\) determines
the sum of the first \(j\) short reflection bits modulo two. Subtracting
successive prefix sums recovers each bit.

The signs assigned to \(p\) aligned pairs on an axis have fixed sum
\(w=O(\sqrt m)\). Each has expectation \(w/p=O(m^{-1/2})\), and the
expected product at two distinct pairs is
\((w^2-p)/(p(p-1))=O(m^{-1})\). For distinct axes independence gives
the same product bound, and an independent opposed pair gives zero.
Hence \(\mathbb E M=t/2+O(1)\) by writing each indicator using the
product of the two corresponding signs. The two tests involving a
fixed endpoint contribute at most a constant. Swapping two labels
in either shuffle changes at most four tests in \(M\), and reversing
one opposed pair changes at most two. Expose the shuffle labels and
the independent bits in order. Two possible next labels are coupled
by a transposition of the as-yet-unrevealed labels. The martingale
therefore has at most \(m\) steps with differences bounded by four.
Azuma–Hoeffding gives
\[
                         \Pr\{M<t/4\}\le e^{-c_1m}
\]
for some absolute \(c_1>0\) and all sufficiently large \(m\).

Let \(T\) be the sum of the \(2b\) fixed short signs and let \(M'\) count
the aligned short pairs outside these fixed ends. Then \(M'\ge M-b\).
The long pairs at \(1,\ldots,b\) are aligned, so
\[
              T=\sum_{i=0}^{b-1}(\beta_i-\beta_{i+1})
                     =\beta_0-\beta_b,\qquad |T|\le2 .
\]
Accept \(B\) if \(M\ge t/4\); otherwise draw it again. Then \(M'\ge t/4-b\)
and \(|s_X-T|\le\sqrt m+2\le2M'\) for all sufficiently large \(m\), where
\(s_X\) is the prescribed even short sum. The rejection probability is at
most \(e^{-c_1m}\). The residue condition holds automatically.
A provisional completion has short sum \(v\equiv T+2M'\pmod4\).
The lag congruences imply \(\|\sum F\|^2\equiv m\pmod8\); subtracting
the two fixed long squares gives \(v^2\equiv s_X^2\pmod8\). As both
integers are even, \(v\equiv s_X\pmod4\). Distribute the required positive
signs uniformly among the \(M'\) free aligned short pairs, and orient
the free opposed short pairs independently and fairly. The resulting law
gives the prescribed sums and exact zeros on every draw. It needs
\(1+O(e^{-c_1m})\) long trials in expectation.

## Controlling all lags

For each \(1\le s\le h\), write \(D_s\) for the contribution to \(C_X(s)\)
from edges whose two endpoints lie in the fixed ends. Its summands are
signed products of the corresponding long signs. At most one such edge
joins a single long reflected pair, since its smaller index must solve
\(i+s=h-i\). Only a bounded number meet a singleton. All other
products have expectation \(O(1/m)\). Thus \(|\mathbb ED_s|=O(1)\).
The same argument gives \(|\mathbb E C_B(s)|=O(1)\) before acceptance.
Interchanging two long assignments changes at most four entries, each
incident to at most two edges at this lag. The change in either statistic
is at most 16, so each has a two-sided tail about its mean bounded by
\(2\exp(-u^2/(512m))\).

Fix \(A>0\) and put \(q=K_A\sqrt{m\log m}\). The long-block estimates
and a union bound, followed by conditioning on acceptance, give
\[
       |D_s|\le q,\quad |C_B(s)|\le q\qquad(1\le s\le h)
\]
with failure probability at most \(m^{-A}/2\) for large enough \(K_A\).
Conditioning increases the unconditioned bound by a factor at most
\((1-e^{-c_1m})^{-1}\).

Given an accepted \(B\) with these bounds, the free aligned short pairs
have fixed sign sum \(w'=(s_X-T)/2=O(\sqrt m)\) and population \(M'\gg m\).
Every free aligned sign has conditional mean \(O(m^{-1/2})\), and every opposed
sign has conditional mean zero. The at most \(h\) edges with just one
fixed end contribute \(O(\sqrt m)\) in total to the conditional mean of
\(C_X(s)\). Edges joining distinct free pairs have expected product
\(O(1/m)\) by the fixed-sum formula, or zero if one pair
is opposed. At most one edge joins a free short pair to itself.
Together with \(D_s\), this gives \(|\mathbb E[C_X(s)\mid B]|=O(q)\)
uniformly in the lag. A short shuffle transposition
changes at most four entries, giving the same \(2\exp(-u^2/(512m))\)
conditional deviation bound at each lag. Summing over all \(h\) lags and
increasing the final constant leaves conditional failure probability
at most \(m^{-A}/2\). Now \(R(s)=C_B(s)+C_X(s)\). Adding the long-block
failure probability proves the theorem.

The exact interval occupies a fixed positive fraction of the independent
lags. A Hadamard matrix from these cyclic words requires integer zero at
every lag outside that interval as well.

To read the result in terms of matrices, let \(W\) be the order-four
Walsh matrix and set \(u_j=WF(j)\). Every entry of \(u_j\) is a sign.
Since \(W^{\mathsf T}W=4I\), the sum of the four sign-word
autocorrelations at lag \(s\) is \(4R(s)\). Put the four corresponding
circulants in the [Goethals–Seidel array](../../search/code/h668_width12.py).
Multiplying its blocks, the off-diagonal blocks cancel in pairs by
commutativity of the circulants and reversal of the cyclic indices.
Each diagonal block is the sum of the four circulant Grams. Thus the
order-\(4m\) sign matrix has row Gram
\(4I_4\otimes (R(j-i))_{i,j\in C_m}\).
Within each block of \(m\) rows, every pair separated by a lag in the
stated interval is perpendicular. Each remaining off-diagonal entry
is a multiple of 16, and the squared total norm condition makes the
sum of the off-diagonal entries in every row zero.

## Changing the axes of a quadratic character

Let \(q\) be a sufficiently large odd prime power. On the additive
group of \(\mathbb F_q\), fix the sign function \(\sigma=\chi+\delta_0\),
where \(\chi\) is the quadratic character with \(\chi(0)=0\).
There is a random choice of four axes such that
\[
 F(x)=\sigma(x)e_{a(x)},\qquad
 \left\|\sum_x F(x)\right\|^2=q
\]
on every draw. For each fixed \(A>0\), with probability at least
\(1-q^{-A}\),
\[
 \max_{s\ne0}\left|\sum_x F(x)\cdot F(x+s)\right|
       \le C_A q^{1/4}\sqrt{\log q}.
\]
The signs at all positions, including zero, are prescribed. The
axis changes below give the exact coordinate sums. This construction
controls the absolute sizes of the lags. The divisibility and interval
of zeros earlier in this note come from different words.

By the three-square theorem, \(4q-1=r_1^2+r_2^2+r_3^2\). All three
roots are odd since \(4q-1\equiv3\pmod8\). Choose their signs so that
each is one modulo four. Let \(W\) be the symmetric order-four Walsh
matrix with its first row and column positive. The other rows have
two positive and two negative entries. Thus
\[
 z=\tfrac14 W(1,r_1,r_2,r_3)^{\mathsf T}\in\mathbb Z^4,\qquad
 \sum_i z_i=1,\qquad \sum_i z_i^2=q .
\]
Start with all sites on axis zero. Keep the origin there. For each
\(i=1,2,3\), move \(|z_i|\) distinct nonzero sites of sign
\(\operatorname{sgn}(z_i)\) to axis \(i\), making no moves when
\(z_i=0\). There are \(h=(q-1)/2\) sites of each sign away from
zero, and the total number of moves is
\[
 K=|z_1|+|z_2|+|z_3|\le\sqrt{3q}<h
\]
for large \(q\). Independently on each sign class, choose its sites
uniformly without replacement and assign the requested axes in a
fixed order. The three moved totals are precisely \(z_1,z_2,z_3\).
The original sign sum was one, giving the remaining total \(z_0\).

### Mean correlation

Write \(u_i,v_i\) for the numbers on axis \(i\) among the nonzero
squares and nonsquares, respectively. The law is invariant under
multiplication by a square. The expectation of \(R(s)\) at nonzero
\(s\) therefore takes at most two values. Their sum is zero since both
classes have size \(h\), and on every draw
\(\sum_{s\ne0}R(s)=\|z\|^2-q=0\). When \(q\equiv3\pmod4\),
negating \(s\) exchanges the two classes and leaves \(R(s)\) unchanged.
Both means are then zero.

For \(q\equiv1\pmod4\) put
\[
 U=\frac{\sum_i u_i(u_i-1)}{h(h-1)},\qquad
 V=\frac{\sum_i v_i(v_i-1)}{h(h-1)} .
\]
These are the match probabilities for two distinct sites in the
respective classes. For a given \(s\ne0\), exactly
\((q-3-2\chi(s))/4\) ordered pairs \((x,x+s)\) consist of two
nonzero squares. The count for two nonsquares has the opposite sign
on the \(2\chi(s)\) term. Indeed, expand the square indicator
\((\mathbf1_{x\ne0}+\chi(x))/2\) and use
\(\sum_x\chi(x)\chi(x+s)=-1\). This last identity follows by
substituting \(y=x/(x+s)\), which takes all values except one
as \(x\ne-s\) varies. The total number of pairs meeting opposite
classes is independent of \(\chi(s)\), and their expected signed
axis match is the same for both shifts. The two edges incident with
zero contribute \(2u_0/h\) for square \(s\), and \(-2v_0/h\)
for nonsquare \(s\). Hence the square-class mean minus the
nonsquare-class mean equals
\[
             V-U+2(u_0+v_0)/h .
\]
Since \(0\le U,V\le1\) and \(u_0+v_0\le2h\), each of the two
opposite means has absolute value at most \(5/2\).

### Concentration in the number of moved sites

Fix \(s\ne0\). Expose only the ordered choices of the \(K\) moved
sites. For two possible next sites in one sign class, interchange
these sites in the remaining random assignment to couple the
completions. The two full words differ in axis labels at most at
these two sites. Each site meets two directed edges of lag \(s\),
and changing an equality of labels changes a signed edge contribution
by at most one. Consequently one exposure changes the conditional
mean of \(R(s)\) by at most four. Azuma–Hoeffding gives
\[
 \Pr\bigl(|R(s)-\mathbb E R(s)|\ge t\bigr)
 \le 2\exp\bigl(-t^2/(32K)\bigr).
\]
Take \(t=\sqrt{32K\log(2q^{A+1})}\) and sum over the \(q-1\)
nonzero lags. Since \(K\le\sqrt{3q}\), the asserted bound follows.
Walsh transformation and the group-developed Goethals–Seidel array
give a real sign matrix of order \(4q\) whose off-diagonal row
inner products satisfy four times this bound. The group indices in
this statement are additive field elements. For \(q=p^d\) the
translation group is \(C_p^d\).

## A prescribed nonzero reflection center

Fix any \(c\in\mathbb F_q^\times\), and write \(\bar x=2c-x\).
The sparse construction can meet one further condition. There is a
pair of axes whose joint support \(E\) satisfies \(E=2c-E\).
The signs remain \(\sigma=\chi+\delta_0\), the total vector is
exactly \(z\), and the maximum absolute correlation is still at
most \(C_A q^{1/4}\sqrt{\log q}\) with probability at least
\(1-q^{-A}\). The estimate is uniform in the choice of the nonzero
center. For each chosen center it describes its own sampling law.

Among \(z_1,z_2,z_3\), choose two of the same parity, call them
\(z_j,z_k\), and let \(i\) be the remaining minority axis. Put
\(T=z_j+z_k\), an even integer. Keep \(0,c,2c\) on axis zero.
The other sites come in distinct pairs \(\{x,\bar x\}\) of three
possible sign types. The numbers of \(++\), \(--\), and mixed
pairs satisfy
\[
 n_{++}=q/8+O(1),\qquad n_{--}=q/8+O(1),\qquad
 n_{+-}=q/4+O(1).
\]
Indeed the sum of either single character over the remaining sites
is bounded, and \(\sum_x\chi(x)\chi(2c-x)=-\chi(-1)\) by the
quadratic correlation identity and \(2c\ne0\). Expanding the
two sign indicators gives the displayed unordered counts.

Set \(L=\lceil4\sqrt q\rceil\). Select the following numbers of
distinct pairs, uniformly without replacement within each type and
independently across types:
\[
 m_{++}=L+T/2,\qquad m_{--}=L,\qquad m_{+-}=m_{++}+m_{--}.
\]
All counts fit for large \(q\). Let \(E\) be their union. It has
signed sum \(2(m_{++}-m_{--})=T\), and each sign occurs at least
\(\sqrt q\) times in it. To realize \(z_j\), give axis \(j\) a
uniform subset of \(|z_j|\) sites of its required sign in \(E\),
and give the rest to axis \(k\). Outside \(E\cup\{0,c,2c\}\),
give axis \(i\) a uniform subset of \(|z_i|\) sites of its required
sign. The remaining sites belong to axis zero. Each choice of an
empty subset requires no sign. All four sums are as prescribed, and
\(E\) is the union of axes \(j,k\).

Let \(M\) be the union of all three minority axes. For a
nonexceptional site put \(a=\chi(x)\), \(b=\chi(\bar x)\).
Its probability of belonging to \(E\) is \(p_{ab}=m_{ab}/n_{ab}\).
The choice of the mixed count gives
\[
 p_{+-}=(p_{++}+p_{--})/2+O(q^{-3/2}).
\]
In fact \(p_{++}=8m_{++}/q+O(q^{-3/2})\), with the same formula
for \(--\), while \(p_{+-}=4m_{+-}/q+O(q^{-3/2})\).
Thus \(p_{ab}=\alpha+\beta(a+b)+O(q^{-3/2})\), with
\(\alpha=(p_{++}+p_{--})/2\), \(\beta=(p_{++}-p_{--})/4\),
both \(O(q^{-1/2})\). Conditional on lying outside \(E\), a
nonexceptional site of sign \(a\) goes to axis \(i\) with
probability \(d_a=O(q^{-1/2})\). The value is fixed by the sign,
since the sign counts removed in \(E\) are fixed. Therefore
\[
 \Pr(x\in M)=\alpha+\beta(a+b)+d_a+O(1/q).
\]

For \(s\ne0\), the expected number of edges \((x,x+s)\) with
both sites in \(M\) is \(O(1)\). There is at most one edge
whose two sites form a reflected pair, since \(2x=2c-s\) has a
unique solution. At any other edge the probability is \(O(1/q)\).
For two distinct pairs selected for \(E\), this follows from
independence between types and sampling without replacement within
a type. Conditional on \(E\), each eligible outside site has
probability \(O(q^{-1/2})\) of going to \(i\), and two distinct
outside sites have joint probability \(O(1/q)\). These estimates
also bound the mixed case after averaging over the first site's
membership in \(E\).

Begin with the correlation of the all-axis-zero word \(\sigma\).
At each edge subtract its signed contribution once for each
endpoint in \(M\). The only errors in doing so occur on edges
with both endpoints in \(M\), and each such error has magnitude
at most two. Taking expectations consequently gives
\[
 \mathbb E R(s)=R_\sigma(s)
 -\sum_x \sigma(x)\Pr(x\in M)\,[\sigma(x+s)+\sigma(x-s)]+O(1).
\]
Here \(|R_\sigma(s)|\le3\) by the quadratic correlation identity.
Away from the three exceptional sites, multiplying the preceding
marginal formula by \(\sigma(x)\) gives a linear combination of
\(1,\chi(x),\chi(x)\chi(2c-x)\), with coefficients
\(O(q^{-1/2})\) and an error \(O(1/q)\). This uses that \(a d_a\)
is affine in \(a\in\{-1,1\}\). The constant and single character
have bounded sums against \(\chi(x+s)\). The remaining character
sum is
\[
               \sum_x\chi\big(x(2c-x)(x+s)\big).
\]
It has absolute value at most \(2\sqrt q\) when the three roots
are distinct, by the Hasse bound for the elliptic curve with this
cubic on its right-hand side. If two roots coincide, discarding
the repeated root reduces the sum to that of a linear character
polynomial, up to a bounded error. Replacing \(\chi(x+s)\) by
\(\sigma(x+s)\), or excluding the three exceptional sites, changes
the relevant sums by \(O(1)\). The same proof works for \(-s\).
We obtain \(|\mathbb ER(s)|=O(1)\) uniformly in \(q,c,s\).
[Hasse's bound over a finite field](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf#page=1)

Finally expose the chosen pairs by type, then the subset for axis
\(j\), then the outside subset for axis \(i\). The total number
of draws is \(m_{++}+m_{--}+m_{+-}+|z_j|+|z_i|=O(\sqrt q)\).
To couple two choices of the next pair, exchange those two pairs,
matching sites of equal sign. This permutation fixes earlier
choices, preserves reflection and the type, and sends every later
uniform choice, including the outside subset, to the correct
conditional law. It moves at most four sites. For either later
subset a transposition of two equal-sign sites suffices. Thus a
coupled completion can change a fixed lag at no more than eight
directed edges, each by at most one. The exposure martingale has
increments bounded by eight. Azuma–Hoeffding and a union bound over
the \(q-1\) lags give the claimed estimate.

### Two restrictions on symmetry

For \(q\equiv3\pmod4\), consider a word with these prescribed
signs and require the support of two axes to be invariant under
\(x\mapsto-x\). Every nonzero reflected pair has opposite signs.
After exchanging the two axis pairs so that the first contains the
origin, the two grouped sums must be one and zero. Thus the four
individual sums are \((u,1-u,v,-v)\). Exact squared norm \(q\)
requires
\[
                      2q-1=(2u-1)^2+(2v)^2 .
\]
For prime \(q=p\equiv3\pmod4\), the primes passing this condition
have relative density zero. For any fixed prime \(r\equiv3\pmod4\),
exact valuation one of \(r\) in \(2p-1\) rules out a sum of two
squares. Of the \(r(r-1)\) reduced classes modulo \(r^2\), there
are \(r-1\) of this kind. For any finite list of such \(r\), the
Chinese remainder theorem and the prime number theorem in fixed
progressions bound the upper relative density by the product of
\(1-1/r\). The reciprocals of primes three modulo four have
divergent sum, so these bounds tend to zero. This obstruction
uses reflection about the prescribed exceptional site zero.
Moving the center changes its paired sign sums.
[Primes in fixed arithmetic progressions](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf)

For any odd \(q\), suppose a subgroup \(H\) of \(\mathbb F_q^\times\)
acts by permutations of the axis labels on the nonzero sites, so that
\(a(hx)=\pi(h)a(x)\) there. Write \(k\) for the order of the kernel
on the occupied labels. If \(\chi\) is nontrivial on the kernel, each
of its nonzero site orbits has signed sum zero, leaving squared norm
one. Otherwise the kernel lies in the squares. Every nonzero orbit
then contributes \(+k\) or \(-k\) to one axis, and the four sums
have the form \(e_0+k b\) with integral \(b\) of sum zero. For
\(q>1\), \(b\ne0\). If \(b_0\ge0\), at least two coordinates of
\(b\) are nonzero and the squared norm is at least \(1+2k^2\).
If \(b_0<0\) some other coordinate is positive, giving a lower
bound of \((k-1)^2+k^2\). A cyclic permutation group on at most
four letters has order at most four. Thus any such coloring with
the required total obeys
\[
          q\ge 2k^2-2k+1,\qquad
          |H|\le 4k\le2(1+\sqrt{2q-1}).
\]
In particular a coloring with this equivariance needs at least
\((q-1)/(2+2\sqrt{2q-1})\) multiplicative orbits of nonzero sites.

## Correcting arbitrary prescribed lags one unit at a time

Let \(q\) be a sufficiently large odd prime power. Choose \(k\) nonzero
elements \(T\) of its additive group, taking at most one of \(t,-t\).
For any fixed \(0<\eta<1/16\) suppose \(1\le k\le(1/16-\eta)\log_2 q\).
There is a word \(F(x)=\sigma(x)e_{a(x)}\), with the signs
\(\sigma=\chi+\delta_0\) fixed in advance, such that

- its four coordinate sums have squared norm \(q\),
- the sites on axes 2 and 3 are invariant under one reflection,
- \(R(t)=R(-t)=0\) for every \(t\in T\), and
- \(\max_{t\ne0}|R(t)|=O(q^{1/4}(\sqrt{\log q}+k))\).

Only \(O(\sqrt q)\) sites lie outside axis 0. The reflection center
can be chosen after \(T\) is specified. The result allows any spacing
among the prescribed lags and includes fields of characteristic three.

### One move

Write \(V=\{0\}\cup T\cup(-T)\) and
\(K=(\{0\}\cup T)+(V-V)\). Choose \(\ell,d,d+\ell\notin K\):
first choose \(\ell\) outside \(K\), then \(d\) outside
\(K\cup(K-\ell)\). This is possible since \(|K|=O(k^3)\). Use the
reflection \(z\mapsto d-z\). For a selected \(s\in T\), the four
sites to be moved and their new axes are

| Site | \(x\) | \(x+s\) | \(d-x-s\) | \(x+\ell\) |
|---|---:|---:|---:|---:|
| Sign | \(+\) | \(+\) | \(-\) | \(-\) |
| New axis | 1 | 2 | 2 | 1 |

Start with these sites and all their \(T\)-neighbors on axis 0.
Use placements where the only internal edge at a tested lag up to sign
is the one from \(x\) to \(x+s\). Each new axis receives two opposite
signs, and the sites added to axis 2 are a reflected pair. The move
preserves all four signed totals and the stated support symmetry.

Prescribe sign \(+\) at every exterior \(T\)-neighbor of the four
sites. To obtain the negative move prescribe sign \(-\) instead at
the sole exterior site \(d-x\), the \(+s\) neighbor of \(d-x-s\).
Take this site to be a tested neighbor of no other moved site.
For \(t\in T\) the change in its integer correlation is
\[
 -\sum_{z\in S}\sigma(z)\big(\sigma(z+t)+\sigma(z-t)\big)
 +\sum_{z,z+t\in S}\sigma(z)\sigma(z+t)
                     \big(1+{\bf1}_{a(z)=a(z+t)}\big),
\]
where \(S\) is the four-site set. The first sum removes both incident
edges at each site. The second corrects the double removal of an
internal edge and adds its new contribution. With positive exterior
neighbors, all signs seen in the first sum are positive, including
the two ends of the sole internal edge as seen from one another.
This sum is zero. The internal edge contributes \(+1\) at \(s\).
Changing the exterior neighbor of the negative third site decreases
the change at \(s\) by two. We can therefore change \(R(s)\) by either
one or minus one, preserving every other \(R(t)\) for \(t\in T\).

### Enough placements for successive moves

All sign prescriptions are evaluations of the quadratic character
at linear polynomials in \(x\). With coefficient of \(x\) made
positive, their offsets fall in
\[
          V\cup(s+V),\qquad \ell+V,\qquad s-d+V .
\]
The last cluster has the common character factor \(\chi(-1)\).
The choice of \(\ell,d\) makes these three clusters disjoint.
Repeated offsets in the first cluster request the same positive
sign. We exclude the roots themselves and coincidences of actual
sites between clusters having opposite slopes. The latter exclude
\(O(k^2)\) placements since 2 is invertible. These exclusions cover
unwanted internal edges and ensure the exceptional exterior sign
appears only once. In characteristic three the first two sites may
share an exterior neighbor. Both require its sign to be positive.

For \(r\le8k+4\) distinct offsets, the number of placements with
the requested signs, before the geometric exclusions, is
\(q/2^r+O(r\sqrt q+r)\). To see this, expand the product of the
\(r\) indicators \((1\pm\chi(x+b))/2\) off their roots. Every
nonempty subset gives a squarefree polynomial with distinct
linear factors, so its character sum is at most \((r-1)\sqrt q\)
in absolute value. Removing the roots costs \(O(r)\).
[Multiplicative Weil bound, Theorem A.1](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/subgraphs-of-the-projective-norm-graph/0E40F7783A6A1E41E4D7285DCEDB6DDB)

If \(M\) sites are already off axis 0, at most \(4(2k+1)M\)
placements encounter one of them on a center or a tested neighbor.
For \(M=O(\sqrt q)\) the lower bound
\[
            q/2^{8k+4}-O(k\sqrt q+kM+k^2)
\]
is positive throughout the stated range of \(k\). It applies to
either sign of a move, after every previous choice of placements.

Start with the sparse sampling construction for the nonzero center
\(d/2\) in this note. Its bounded means and the individual
subgaussian tail on scale \(q^{1/4}\) give
\(\mathbb E\sum_{t\in T}|R(t)|=O(kq^{1/4})\), by integrating the
tail. Markov's inequality and the simultaneous tail bound allow
one starting word with this same sum bound and maximum
\(O(q^{1/4}\sqrt{\log q})\). Use \(\sum_{t\in T}|R(t)|\) moves to
bring each selected correlation to zero. They add
\(O(kq^{1/4})=o(\sqrt q)\) occupied sites beyond the original
\(O(\sqrt q)\), so there is always another placement. At any other
lag a move affects at most eight directed edges, each by at most one
because the signs stay fixed. This gives the claimed maximum.

Under the four-sign Walsh transform and the abelian Goethals–Seidel
array, the result is a sign matrix of order \(4q\). Row pairs in
different block rows are orthogonal. Within a block row their inner
product at displacement \(s\) is \(4R(s)\). A full Hadamard matrix
here requires every nonzero displacement up to sign. The placement
count above only covers the stated logarithmic number.
