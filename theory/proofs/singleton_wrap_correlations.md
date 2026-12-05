# Two intervals of exact cyclic correlations at prescribed Hadamard orders

Let \(m=2r+1\) be odd. At each position \(t\) on the cycle of length
\(m\), write the entries of four binary words as a column
\(w(t)\in\{-1,1\}^4\). Their combined correlation at displacement
\(\ell\) is
\[
 R(\ell)=\sum_{t\bmod m} w(t)\cdot w(t+\ell).
\]
Thus \(R(0)=4m\) and \(R(\ell)=R(-\ell)\). If
\(R(1)=\cdots=R(r)=0\), the Goethals–Seidel array of the four
circulants is a real Hadamard matrix of order \(4m\). Its word sums
\(g_i\) are then odd and satisfy \(\sum_i g_i^2=4m\), as one sees
by summing the correlation over all cyclic displacements.
[Array and Gram identity](goethals_seidel_pair_probability.md#four-sequences-on-an-abelian-group)

**Theorem.** There is an absolute \(c>0\) such that for every
sufficiently large odd \(m=2r+1\) and every such tuple \(g\), four
binary words simultaneously have these sums and satisfy
\[
 \begin{aligned}
 R(\ell)&=0 &&(1\le\ell\le\lfloor c r^{2/5}\rfloor
                \ \text{or}\ \lceil r/2\rceil\le\ell\le r),\\
 R(\ell)&\equiv0\pmod8 &&(1\le\ell\le r).
 \end{aligned}
\]
They can also have zero aggregate correlation on each pair of opposite
residue classes modulo four and modulo six in the intervening shifts.
One may impose those aggregate conditions modulo any fixed positive
integer. Yet on this mask, with matching orientations away from the
pivot, exact zeros at eleven short shifts force at least \(r/132-O(1)\)
individual middle correlations to be nonzero, for either pivot.
[Fixed grids and the obstruction to full cancellation](singleton_wrap_fourier_grids.md#eleven-initial-zeros-force-nonzero-middle-correlations)

The shorter interval can be placed elsewhere. For any fixed \(h\),
one may prescribe \(h\) intervals of at most \(c_h r^{2/5}\) shifts
anywhere between \(1\) and \(2^{-15}r\), retaining the upper interval,
the word sums and the residue-class conditions. With an arbitrary
choice of shifts in that range one may prescribe
\(\lfloor c' r^{2/7}\rfloor\) individual zeros. The proof gives the
more precise condition in terms of the sums of two chosen signed
shifts. [Prescribed shifts](#extending-the-initial-interval-by-filtering-two-golay-words)

Assigning four coordinate axes to sufficiently short intervals forces
the zeros at the long shifts. Within each of two long intervals on a
single axis, interchanging signs at a pair of sites gives controlled
changes at the short shifts. Two complementary Golay words provide
initial real entries for which the correlations to be corrected are
small.
[Long shifts](#the-entire-upper-half-of-the-shifts-with-prescribed-sums) ·
[Short shifts](#extending-the-initial-interval-by-filtering-two-golay-words) ·
[Residue-class sums](#four-square-interpolation-for-the-remaining-correlations)

## The lag equations for variable singleton wraps

Put \(m=2r+1\) and index the cycle by \(-r,\ldots,r\), taking the
singleton centre at zero. Write \(H=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\).
The [packet readout](packet_fibre_obstruction.md#four-complementary-sign-words-from-one-row) gives the following four sign words. At a positive
site \(t\) choose signed coordinate vectors \(p_t,q_t\) in two dimensions
and put \(w(t)=(Hp_t,Hq_t)\). At the reflected site put
\(w(-t)=\epsilon_t(Hp_t,-Hq_t)\), with an independent
\(\epsilon_t\in\{\pm1\}\). Take \(w(0)=(Hp_0,Hq_0)\). All these choices
are available in that readout: the mask comes from the singleton signs, and each
reflected pair has its own labels for the two free sign pairs.

Let \(R(\ell)=\sum_{t\in C_m}w(t)\cdot w(t+\ell)\), and put
\(d(u)=\min(u,m-u)\) for \(1\le u<m\). For \(1\le\ell\le r\),
\[
\begin{aligned}
 \frac{R(\ell)}4
 &=c_\ell
   +\sum_{\substack{1\le t<s\le r\\ \epsilon_t=\epsilon_s\\s-t=\ell}}
                  (p_t\cdot p_s+q_t\cdot q_s)\\
 &\hspace{9mm}
   +\sum_{\substack{1\le t<s\le r\\ \epsilon_t=\epsilon_s\\d(s+t)=\ell}}
                 \epsilon_t(p_t\cdot p_s-q_t\cdot q_s),          \tag{5}
\end{aligned}
\]
where \(c_\ell=p_0\cdot p_\ell\) for \(\epsilon_\ell=1\) and
\(c_\ell=q_0\cdot q_\ell\) otherwise. The edges involving zero give
\(4c_\ell\). For distinct positive \(s,t\), the two same-side edges
at distance \(s-t\) contribute the first sum and the two opposite-side
edges at distance \(d(s+t)\) contribute the second, using \(H^TH=2I\).
Different mask classes cancel in both sums. The edge between \(t\) and
\(-t\) contributes zero since both signed coordinate vectors have norm one.

As one direct consequence, for **every mask** the axis choices making all
\(R(\ell)\) divisible by eight can be determined explicitly. In each
plane label the centre's axis zero and the other axis one. Denote the
axis bits of \(p_t,q_t\) by \(P_t,Q_t\) and freely choose \(D_t=P_t+Q_t\)
in \(\mathbb F_2\). Modulo two, each summand involving \(s,t\) in (5)
is \(D_s+D_t\), independently of the orientations on the axes. For
each \(\ell\), add these terms from both sums and call the result
\(L_\ell\). Set the axis bit selected by \(c_\ell\) to \(1+L_\ell\);
the other follows from \(D_\ell\). These choices are necessary and
sufficient modulo eight, since \(c_\ell\bmod2\) is one plus the
selected bit. Thus there are exactly \(2^r\) axis assignments per fixed
mask and centre with all these divisibilities. The orientations remain
free. Higher divisibility and exact cancellation require more.

**A half-length Golay criterion.** Consider the subclass \(q_t=p_t\)
at every positive site (the two centres remain independent). Put
\(x_t=(p_t,0)\) if \(\epsilon_t=1\) and \(x_t=(0,p_t)\) otherwise;
write \(v=(p_0,q_0)\). Equation (5) becomes the aperiodic identity
\[
        R(\ell)=4v\cdot x_\ell+
                    8\sum_{t=1}^{r-\ell}x_t\cdot x_{t+\ell}.
                                                                    \tag{6}
\]
In particular a full solution in this subclass exists **if and only if
there is a binary Golay pair of length \(r\)**. Indeed modulo eight
every exact solution has \(v\cdot x_\ell=0\) at every site. This leaves
one coordinate axis in each plane. Equation (6) then requires every
aperiodic autocorrelation of the resulting two-axis word to vanish
away from zero. Applying \(H\) to its two coordinate words gives a binary
Golay pair. Conversely half the Walsh transform of any such pair gives
a two-axis word with these cancellations, which can be placed on the
two free axes. For the full variable-wrap problem the two independently
chosen sequences \(p_t,q_t\) in (5) can instead have different Gram
entries. In particular the terms at the folded sums \(d(s+t)\) survive.

**Prescribed sums and a growing interval of exact lags.** At every
sufficiently large odd \(m\), for any four prescribed odd sums \(g_i\)
with \(\sum g_i^2=4m\), a variable singleton readout has these sums and
\[
          R(1)=\cdots=R(b)=0,\qquad
          b\gg m\,\frac{\log\log m}{\log m}.
\]
This uses (6) only on the requested interval. In particular the
two free axes suffice on the first \(b\) sites; the other sites can
use all four.

First choose centre signs \(c\in\{\pm1\}^4\). In each consecutive pair
of coordinates make the two entries of \((g-c)/2\) have a common
parity, choosing the two pair parities to add to \(r\bmod2\).
Each centre sign is available independently. Thus
\[
       z=\tfrac14\operatorname{diag}(H,H)(g-c)\in\mathbb Z^4,
       \qquad \sum z_i\equiv r\pmod2,\qquad \sum|z_i|=O(\sqrt r).
\]
For the parity equality, the sum of the two \(z_i\) in a pair is
the first entry of \((g-c)/2\) there. Use \(v=\tfrac12
\operatorname{diag}(H,H)c\) in (6). A halfword with total \(z\)
then gives sum \(c+2\operatorname{diag}(H,H)z=g\). Let \(P\) be
the coordinate plane spanned by the two axes orthogonal to \(v\),
and \(Q\) the complementary coordinate plane.

We describe the needed aperiodic packing, using the Golay blocks and
their mates from the [zero-zone construction](cyclic_zero_correlation_zone.md#more-choices-of-block-length).
For \(u\in\mathcal G=\{2^i10^j:i,j\ge0\}\) a length-\(u\) block on
two signed axes has zero aperiodic autocorrelation away from zero.
Its mate has the same property and zero cross-correlation with it at
every lag in either direction. A length-\(u^2\) block in either
coordinate plane can have net sum \(\pm u\) on either axis of that plane.

Let \(S=\log r/\log\log r\). Every positive integer up to \(r\) is a
sum of \(O(S)\) members of \(\mathcal G\), by the two-base bound with
digits zero and one. Take \(b\) the largest power of four at most
\(r/(C S)\) for a sufficiently large fixed \(C\), and put \(L=\sqrt b\).
For each \(|z_i|\), use as many copies of \(L\) as fit, followed by a
two-base representation of the remainder. For each term \(u\), reserve
a length-\(u^2\) block giving the prescribed signed axial sum. The
total length \(W\le L\sum |z_i|=O(\sqrt{br})=o(r)\) has the parity of
\(r\). There are \(O(\sqrt{r/b})+O(S)\) reserved blocks and each
has length at most \(b\).
[Krenn, Suppakitpaisarn and Wagner, Theorem 1](https://arxiv.org/abs/1808.06330)

Set \(k=4\lfloor(r-W)/(8b)\rfloor\). After setting aside \(k\) large
blocks of length \(b\) in each plane, an even remainder smaller than
\(8b\) is left. Write half that remainder as at most three copies of
\(b\) plus a two-base expansion of the part below \(b\). Use two opposite
Golay blocks for each term, giving this remaining length with zero
net sum. Together with the reserved blocks the number of blocks
needing insertion is less than \(k\) for large \(r\): the coefficient
in their \(O(S)\) count is independent of \(C\),
\(\sqrt{r/b}=O(\sqrt{CS})=o(S)\) for fixed \(C\), and
\(k\ge CS/3\) eventually.

Place the \(k\) large blocks in \(P\) first and the \(k\) in \(Q\)
second. In each run repeat \(G,G',-G,-G'\), where \(G'\) is the
mate of \(G\). The large blocks sum to zero. Put each shorter or reserved
block into a different interior gap of the opposite-plane run.
For lags \(1\le\ell\le b\), correlations within blocks vanish.
Neighbouring large blocks in the same plane are mates up to sign,
so their correlation vanishes even with an insertion between them.
An inserted block lies in the plane perpendicular to its neighbours.
Every other pair either lies in different planes or has an entire
large block between it. Hence the aperiodic sum in (6) is zero there.
The first \(b\) sites lie in \(P\), making the centre term zero
as well. Finally \(b>r/(4CS)\) gives the stated bound. The claim
controls these lags together with the sums; the separate modulo-eight
construction above does not assert those sums for every mask.

### Prescribing the sums while passing the congruence at every shift

For every sufficiently large odd \(m=2r+1\) and every four odd integers
\(g_i\) with \(\sum_i g_i^2=4m\), one variable singleton readout has
word sums \(g_i\) and \(8\mid R(\ell)\) at every nonzero cyclic shift.
The two positive-site sequences can use corresponding axes at every
site except the first. In the same construction one may attain
\(\max_{\ell\ne0}|R(\ell)|=O(\sqrt{m\log m})\).

Choose the centre signs \(c\), their two signed axes \(v=(p_0,q_0)\),
and the integral halfword sums \(z\) as in the preceding proof. The
first plane uses only sites with positive mask for its sums, the second
only sites with negative mask. Their required size parities add to
\(r\bmod2\), since \(\sum z_i\equiv r\bmod2\). Squaring
\(g=c+2\operatorname{diag}(H,H)z\) gives \(r=v\cdot z+\|z\|^2\).
Hence \(v\cdot z\) is even. The target counts on the centre axis in
each of the two planes must have the same parity.

Let \(\alpha_t\) be one for a positive mask and zero otherwise, with
\(\alpha_1=1\). Choose \(D_1=1\) and \(D_t=0\) elsewhere in (5).
The only pairs contributing to \(L\) modulo two are \(\{1,s\}\)
with \(s\ge2\) and \(\alpha_s=1\). Each contributes at \(s-1\) and
at \(\min(s+1,r)\). Consequently
\[
 \sum_{\ell:\alpha_\ell=1}L_\ell
  =\sum_{s=2}^r\alpha_s(\alpha_{s-1}+\alpha_{\min(s+1,r)})
  =\alpha_2+\alpha_r\pmod2.
\]
Interior adjacent products occur twice, and \(\sum_\ell L_\ell=0\bmod2\).
At site \(\ell\) the axis used for its sum is the centre axis exactly
when \(L_\ell=1\), by (5). Thus both centre-axis counts have parity
\(\alpha_2+\alpha_r\).

Start with the repeating pattern \(111000\). Set \(\alpha_r\) to
obtain the desired centre-axis parity, then choose \(\alpha_3\) to
obtain the required parity for the number of positive sites. These
choices settle all four count parities. Away from the endpoints and
the changed sites and their neighbours,
\(L_\ell=\alpha_{\ell-1}+\alpha_{\ell+1}\bmod2\). Each constant run of
three has \(L=1\) at both ends and \(L=0\) in the middle. Each of the
four counts is therefore at least \(r/6-O(1)\), exceeding
\(|z_i|=O(\sqrt r)\) for large \(r\). Assign signs in each set to
give its prescribed sum. In the unused plane use the axis fixed by
\(D\) and the same sign as in the used plane. Equation (5) proves
all the congruences independently of these signs.

For the magnitude bound, permute the assigned signs uniformly and
independently within the four sets. Each sign has mean \(O(r^{-1/2})\).
For two distinct sites in a set of size \(N\) and total \(u\), the
expected product is \((u^2-N)/(N(N-1))=O(1/r)\). Signs in different
sets are independent. In (5) the centre term is bounded and the
other \(O(r)\) terms each use two distinct sites, giving
\(|\mathbb E R(\ell)|=O(1)\). At a fixed shift, swapping two signs
affects only the edges incident on their four reflected positions,
so changes \(R(\ell)\) by an absolute constant. Expose each permutation
one position at a time and couple the two possible signs by a swap.
The bounded-differences inequality gives a tail
\(2\exp(-u^2/(Cr))\) about the mean. Summing over the \(r\) shifts
proves the maximum bound. This result and the preceding exact zero
zone use separate choices of the words.

There is an integer test for what remains. Relabel the axes of the
second plane to match the first. Then \(q_t=p_t\) for \(t>1\), and
\(\delta=q_1-p_1\) has two entries of magnitude one. As in (6), put
\(x_t=(p_t,0)\) on positive mask sites and \(x_t=(0,p_t)\) elsewhere,
using the relabelled coordinates. Write \(C_x(\ell)=\sum_{t=1}^{r-\ell}
x_t\cdot x_{t+\ell}\) and set \(b_s=\alpha_s\,\delta\cdot p_s\)
for \(2\le s\le r\). Formula (5) gives exactly
\[
 \frac{R(\ell)}4=2C_x(\ell)+v\cdot x_\ell+
 \sum_{s=2}^r b_s\bigl({\bf1}_{\ell=s-1}-
                         {\bf1}_{\ell=\min(s+1,r)}\bigr).
\]
Indeed only pairs containing the first site change from (6), and the
centre contribution at that site uses \(p_1\). The sum on the right
has at most two terms even at the upper endpoint. Together with the
centre it has magnitude at most three. It is even by the congruence
already proved. Thus the remaining task in this family is to attain
a value in \(\{-1,0,1\}\) for every aperiodic correlation
\(C_x(\ell)\), with that value prescribed by the centre and its two
boundary terms. These values still depend on the signs. A single
assignment attaining all of them would give order \(4m\).

### The entire upper half of the shifts with prescribed sums

Let \(m=2r+1\). For all odd \(m\ge513\), prescribe any four odd
integers \(g_i\) with \(\sum_i g_i^2=4m\). One quartet of binary
words with those sums satisfies
\[
 R(\ell)=0\quad(\lceil r/2\rceil\le\ell\le r),\qquad
 8\mid R(\ell),\quad |R(\ell)|=O(\sqrt{m\log m})\quad(1\le\ell\le r).
\]
Since \(R(-\ell)=R(\ell)\), only the smaller shifts remain to be
cancelled. Admissible sums exist at every odd \(m\): multiply a
four-square representation of \(m\) by the order-four Walsh matrix.
Its four output entries are odd and their squares sum to \(4m\).

Take the centre \(v\) and target \(z\) as above. The two centre-axis
totals have common parity. Set \(j=1\) if that parity is odd and
\(j=2\) otherwise. Choose \(A\) from
\(\{\lfloor r/2\rfloor-1,\lfloor r/2\rfloor\}\) with the parity
of the sum of the first plane's two targets. Start with positive mask
through \(A\) and negative mask thereafter. Replace its final \(4jN\)
positive sites by \(N\) repetitions of \(2j\) negative sites followed
by \(2j\) positive sites. Take the least \(N\) for which \(2jN\)
exceeds both absolute centre targets by at least twelve.

Take \(D_j=1\) and all other difference bits zero. Each positive site
\(s\ne j\) toggles \(L\) at \(|s-j|\) and \(s+j\), both at most
\(A+j<r\). For \(j=1\) the preceding calculation gives
\(\sum_{\ell:\alpha_\ell=1}L_\ell=\alpha_2+\alpha_r=1\bmod2\).
For \(j=2\), sum the endpoint indicators on the positive sites.
Each edge \(\{s,s+2\}\) within the positive set cancels twice,
except the edge from 2 to 4 since site 2 is omitted. The term from
\(s=1\) to \(|s-2|=1\) occurs once. The sum is
\(\alpha_1+\alpha_4=0\bmod2\). The negative-mask sum has the same
parity in either case. The positive mask size is \(A-2jN\), so all
four axis counts have the required parities.

In every run of the patterned interval exactly one of \(t-j,t+j\)
is positive at each site \(t\). Thus \(L_t=1\) there, including
in the last positive run. Each centre axis has at least \(2jN\) sites.

Identify the axes in the two planes and give them the same orientation
at each site. Then \(q_t=p_t\) except at \(j\); put \(\delta=q_j-p_j\).
In the integer identity above, replace \(s-1\) by \(|s-j|\),
replace \(\min(s+1,r)\) by \(s+j\), and sum over positive sites
\(s\ne j\). This follows directly from (5). Both entries of \(\delta\)
have magnitude one. In the halfword \(x_t\), the positive-plane axes
have support in \([1,A]\). The negative centre axis lies between the
start of the patterned interval and \(A+j\). The negative spare axis
lies in \([A+j+1,r]\), since the first \(j\) sites of the negative
suffix also have \(L=1\).

Here are bounds for the stated cutoff. Put \(T=\max_i|z_i|\). From
\(\sum g_i^2=4m\) and the expression for \(z\) we have
\(T\le\sqrt{m/2}+1/2<\sqrt r+1\). The patterned interval has length
\(4jN\le2T+30\). The constant positive prefix has length
\(P=A-4jN\ge r/2-2T-33\). At least \(P-3j\) of its sites use
the spare axis, by taking \(2j<t\le P-j\). The negative spare has
at least \(r-A-j\) sites. Since \(r/2-3\sqrt r\ge80\) for \(r\ge256\),
both spare sets exceed their absolute targets by at least twelve.
The negative centre support has diameter at most \(4jN+j-1\),
strictly less than \(\lceil r/2\rceil\). The same diameter bound
of strictly less than \(\lceil r/2\rceil\) holds for each other axis
by the displayed support intervals. Hence \(C_x(\ell)=0\) throughout
the stated upper interval.

For \(\ell>A+j\) the centre and exceptional-pair terms vanish too.
When \(\lceil r/2\rceil\le\ell\le A+j\), the only exceptional-pair
term comes from the positive site \(\ell-j\) in the last run. The
equation to solve is \(v\cdot x_\ell=\delta\cdot p_{\ell-j}\).
Since \(L_\ell=1\), the sign at \(\ell\) gives either value on the
left. Fix the sign at \(j\) and impose these equations in increasing
order of \(\ell\), fixing the sign at \(\ell-j\) first if needed.
There are at most six fixed sites including the pivot: there are
at most \(j+1\) consecutive target sites, and if there are \(j+1\)
the first target is also the last source. Twelve spare signs in each
set therefore suffice even if every assigned sign opposes its target.
Assign the rest to obtain the four specified sums.

For the magnitude bound, permute the remaining signs independently
within each set. At every shift the terms incident on the \(O(\sqrt r)\)
centre-axis sites and the finitely many fixed sites contribute
\(O(\sqrt r)\) in absolute value. The two other sign populations have
size \(\asymp r\) and total \(O(\sqrt r)\). The expectation and
concentration calculation above gives the same simultaneous bound.
[Construction](../code/singleton_wrap_readout.py) ·
[Exact cyclic checks](../tests/test_singleton_wrap_readout.py)

**An aperiodic identity for the remaining shifts.** Write
\(X(z)=\sum_{t=1}^r x_tz^t\). In the common coordinate system set
\(\Delta=(\delta,0)\) in the positive mask plane, and form
\[
 Y(z)=2X(z)+v+\Delta(z^j-z^{-j}).
\]
The ordinary Laurent norm, with no reduction modulo \(z^m-1\), is
\[
  Y(z)^*Y(z)=2m+
         \frac12\sum_{\ell=1}^r R(\ell)(z^\ell+z^{-\ell}).
\]
To check it, the terms from \(X\) and \(v\) at a positive lag
are \(4C_x(\ell)+2v\cdot x_\ell\). The cross terms with \(\Delta\)
give twice the exceptional-pair sum, except at the coincident
index \(t=j\). Here \(\Delta\cdot x_j=-1\), since \(q_j\) and \(p_j\)
occupy different axes. The additional coefficient at \(2j\) is 2
and cancels \(-\|\Delta\|^2=-2\). The constant term is
\(4r+\|v\|^2+2\|\Delta\|^2+4\Delta\cdot x_j=4r+2\).
Also \(\Delta\cdot x_t=0\) for \(t>A\), so no term folds from a lag
above \(r\). This proves the identity. In particular full cancellation
in this family is equivalent to \(Y^*Y=2m\). The given row sums
already impose this at \(z=1\); at \(z=-1\) it requires
\(\|2X(-1)+v\|^2=2m\) as a second, integer four-square test.

### Divisibility by sixteen with an exact upper interval

At **every odd length** \(m=2r+1\), there is a variable singleton
readout with \(16\mid R(\ell)\) for every nonzero lag and
\(R(\ell)=0\) for \(\max(1,\lceil r/2\rceil)\le\ell\le r\). Here lags are
taken up to sign. The construction also gives a test for attaining
the required squared sum of the four word totals within the sign
choices described below. Write \(A_u(j)=\sum_i u_i u_{i+j}\) for the
aperiodic correlation of a binary word, with terms outside the word
omitted. Use \(p_0=q_0=e_0\), where \(e_0,e_1\) are the two coordinate
axes in each plane.

For \(r=2k\), give the first \(k\) positions mask \(+\) and the next
\(k\) mask \(-\). Put \(p_t=q_t\) on axis \(e_1\) everywhere, with
arbitrary sign words \(u,v\) on the two intervals. The centre and
folded sums in (5) vanish. Thus
\[
                 R(\ell)=8\big(A_u(\ell)+A_v(\ell)\big).
\]
Both correlations have the same parity, and both vanish for
\(\ell\ge k\). When \(k\) is even we can obtain \(32\mid R(\ell)\)
as well. Take \(v_i=(-1)^{b_i}u_i\) with
\(b_i+b_{k+1-i}=1\). Modulo two, the number of pairs
\(i,i+\ell\) with equal bits is
\(k-\ell+\sum_{i=1}^{\ell}(b_i+b_{k+1-i})=0\). Only these pairs
contribute to \(A_u(\ell)+A_v(\ell)\), each with weight \(2\) or \(-2\).

For \(r=2h-1\), use axis \(e_0\) at \(1,\ldots,h-1\) and \(e_1\)
at \(h+1,\ldots,2h-1\), with \(p_t=q_t\) off the midpoint.
Give \(h\) mask \(+\). Of \(h-j,h+j\), for \(1\le j<h\), give
\(+\) to the right site when \(j\) is odd and to the left site
when \(j\) is even. Give the other site \(-\). At the midpoint put
\[
 (p_h,q_h)=
 \begin{cases}(-e_0,-e_1),&h\ \text{even},\\
               (-e_1,-e_0),&h\ \text{odd}.
 \end{cases}
\]
Let \(k=\lfloor(h-1)/2\rfloor\), \(\delta=h-1-2k\). Choose a
palindromic sign word \(u\) of length \(k\) and any sign word
\(v\) of the same length. Below \(h\) use the signs
\(u_1,u_1,u_2,u_2,\ldots,u_k,u_k\); above \(h\) use
\(u_1,v_1,u_2,v_2,\ldots,u_k,v_k\), in increasing site order.
Append \(+1\) on each side when \(\delta=1\). Denote \(u\) with
this optional last sign by \(u'\).

In (5), the centre term at \(j<h\) cancels the difference-lag
term from the unique site of mask \(+\) at distance \(j\) from \(h\).
For \(j=2i-1,2i\) these centre signs are both \(u_i\).
The signs at their matching sites are \(u_i\) and \(u_{k+1-i}=u_i\).
The two folded terms have opposite signs and the same lag
\(r-(2i-1)=r+1-2i\). If \(\delta=1\), the last unpaired site
gives \(+1\) at folded lag \(h\), cancelling \(c_h=-1\).
When \(\delta=0\), \(c_h=0\). The ordinary sites in different
halves use perpendicular axes. Within either half, only sites of
the same parity have matching masks and their folded terms vanish.
Reading the four parity subsequences gives
\[
 R(2j)=8\big(2A_{u'}(j)+A_u(j)+A_v(j)\big)\quad(j>0),
 \qquad R(\ell)=0\quad(\ell\ \text{odd}).
\]
The bracket is even because \(u,v\) have equal length. Taking all
signs positive gives the particularly simple formula
\(R(\ell)=16(h-1-\ell)\) at even \(1\le\ell\le h-2\), and zero at
every other nonzero lag up to sign. This is divisible by 32 when
\(h\) is odd. Together with the even-\(r\) choice above this proves
divisibility by 32, with the same exact interval, at \(m\equiv1,3\bmod8\).

For the totals \(g_i\) of the four output words, the DC condition
\(\sum_i g_i^2=4m\) is equivalent to \(\sum_{\ell=1}^r R(\ell)=0\).
Write \(U=\sum u_i,\ V=\sum v_i\). Summing the two displayed
correlation formulas, using \(2\sum_{j>0}A_u(j)=U^2-k\), gives
the following tests for these sign families:
\[
 \begin{array}{ll}
 r=2k:   & U^2+V^2=2k,\\
 r=2h-1: & 3U^2+4\delta U+V^2=4k .
 \end{array}
\]
In the first line this is attainable exactly when \(k\) is a sum
of two integer squares: the change of variables is
\(U=a+b,\ V=a-b\). These have parity \(k\) and magnitude at most
\(k\) for \(k\ge2\); the smaller cases follow directly.
In the second line \(V\) can be any sum of \(k\) signs. The same
holds for \(U\) when \(k\) is odd; when \(k\) is even the additional
requirement is \(U\equiv k\bmod4\), from the palindrome. These
conditions characterize the totals available here. For example,
with \(\delta=0\) the second equation is impossible if \(5\mid k\)
and \(25\nmid k\). With \(\delta=1\) the same obstruction applies
to \(3k+1\), since \((3U+2)^2+3V^2=4(3k+1)\). Divisibility of
\(x^2+3y^2\) by five forces both \(x,y\) divisible by five. These
obstructions concern these choices of orientations; other variable
singleton readouts can attain the DC norm at the same lengths. [Literal cyclic correlation and word-sum checks](../tests/test_singleton_wrap_upper_lags.py)

### Cancelling the initial shifts without losing the terminal interval

There is an absolute \(c_*>0\) with the following property. At every
sufficiently large odd \(m=2r+1\), prescribe any four odd word sums
\(g_i\) with \(\sum_i g_i^2=4m\). For any integer \(K\ge1\) with
\(K^3\sqrt{\log(2K)}\le c_*r\), one variable singleton readout has
these sums and
\[
 R(s)=0\qquad
 (1\le s\le K\quad\hbox{or}\quad \lceil r/2\rceil\le s\le r).
\]
Every other correlation is divisible by eight. The same quartet gives
both intervals. For the signs tied together as in this proof, at least
\(r/132-O(1)\) intervening shifts have correlation \(8\bmod16\)
once \(K\ge44\) and \(r\) is sufficiently large.
[Proof of the obstruction](singleton_wrap_fourier_grids.md#eleven-initial-zeros-force-nonzero-middle-correlations)

Finding a quartet with zeros at *all* shifts at every sufficiently large odd \(m\)
would suffice for all sufficiently large multiples of four. Indeed
write the desired order as \(4\cdot2^a u\) with \(u\) odd. When \(u\)
is above the cutoff, tensor the resulting order-\(4u\) matrix with
the Walsh matrix of order \(2^a\). There are only finitely many
smaller odd \(u\); the [dyadic existence theorem](../../manuscripts/hadamard_orders_in_short_intervals.tex)
already covers them once \(a\) exceeds the largest of their required
exponents. The same tensor operation on the present partial result
multiplies each remaining row dot product by \(2^a\) and adds only
orthogonal pairs between distinct Walsh labels.

Use the [upper-interval construction](#the-entire-upper-half-of-the-shifts-with-prescribed-sums)
with the same centre, prescribed halfword sums \(z_a\), exceptional
site \(j\in\{1,2\}\) and cut \(A\). This time take \(N\) so that
\(r/9\le4jN\le r/8\), which is possible for large \(r\). The counts
retain their required parities. Each centre axis now has at least
\(2jN\) sites, the positive spare axis contains the interior of the
constant prefix of length \(A-4jN\), and the negative spare axis
contains the suffix from \(A+j+1\) through \(r\). Thus all four
populations have size at least \(\gamma r\) for an absolute
\(\gamma>0\). Their support diameters remain strictly below
\(\lceil r/2\rceil\): the only estimate changed in the earlier proof
is the negative centre diameter, now at most \(r/8+j-1\).
Choose the sign at \(j\) and impose the at most six fixed-site
conditions of that proof. All later choices respect the upper zeros.

With the common orientation on the two planes, write the exact
formula from (5) as
\[
 F_s=R(s)/8=C_x(s)+B_s/2,\qquad
 B_s=v\cdot x_s+
 \sum_{\substack{t\ne j\\\alpha_t=1}}(\delta\cdot p_t)
   \big({\bf1}_{s=|t-j|}-{\bf1}_{s=t+j}\big).
\]
Here \(\alpha_t\) denotes the positive mask, \(\delta=q_j-p_j\)
has one entry of magnitude one on each axis, and \(B_s\) is even.
Its absolute value is bounded by an absolute constant. The parity
of \(C_x(s)\) counts matching-axis edges and is independent of signs.
Fix the remaining signs through site \(j\), then choose the signs
at \(s+j\) in order \(s=1,\ldots,K\). Each lies in the positive
prefix. Its coefficient in \(B_s\) is \(1\) or \(-1\), and its other
possible occurrences are at the later shifts \(s+j,s+2j\). Its two
choices give opposite parities for \(B_s/2\). We can therefore
require every \(F_s\) to be even, independently of the remaining
signs. Only \(O(K)\) sites have been fixed outside the following
reserved intervals.

**A change of four at one prescribed shift.** Inside the constant
positive spare run, away from both ends and the fixed sites, reserve
two disjoint windows of radius \(2K\). Give their centres opposite
signs \(+,-\). For a specified \(s\le K\) and \(d\in\{-1,1\}\), give
the sites at offset \(+s\) from the centres the signs \(d,-d\),
respectively. At every other noncentral offset use the same sign in
both windows. Each such shared sign is a single free variable.
Interchange the centre signs. At \(t\le K\) the change in \(C_x(t)\)
is twice the difference between the two sums of neighbouring signs
at offsets \(-t,+t\). The change is \(-4d\) if \(t=s\) and zero
otherwise. The four axis totals stay fixed, and the windows avoid
every site entering \(B_t\) for \(t\le K\).

For every \(s\le K\) use \(M\) copies with each polarity \(d\),
where \(M=\lceil C_0(K+1)\sqrt{\log(2K)}\rceil\). All windows are
disjoint, so distinct switches leave each other's required signs
intact. They use \(4KM(4K+1)\) sites. Choose \(C_0\) as specified
below, then \(c_*\) small enough that all these sites occupy less
than \(\gamma r/10\) and fit in the interior of the constant run.
The four distinguished signs of each switch sum to zero. At the
tested shifts their only mutual edges join a centre to the site at
offset \(+s\), contributing \(2d\) to \(C_x(s)\). Indeed all sites
within distance \(K\) of a distinguished site belong to its own
window. These contributions cancel between the two polarities.

**Choosing signs with small integer errors.** Give each free shared
variable in the windows initial value zero. On each axis give all
unfixed single sites a common initial value chosen to attain \(z_a\).
Its magnitude is \(O((\sqrt r+K)/r)=O(r^{-1/2})\): there are
\(\gg r\) such sites on each axis, the fixed signs outside the windows
have total \(O(K)\), and \(|z_a|=O(\sqrt r)\).
Initially \(|C_x(s)|=O(K+1)\) for \(1\le s\le K\).
Edges incident on fixed sites outside the windows contribute \(O(K)\)
at a given shift; edges between unfixed single sites contribute \(O(1)\).
Inside the windows only pairs of distinguished sites have nonzero
product, and their contributions cancel as above.

For clarity, the [affine rounding argument](prescribed_cyclic_correlations.md#balancing-the-background-before-using-the-switches)
also works with these repeated variables. Each free variable occurs on
one or two sites, and the two occurrences are farther than \(K\)
apart. Thus every tested correlation is multilinear in the free
variables. Join two variables if their sites share a tested edge.
The maximum degree is at most \(4K\). Whenever more than
\((4K+1)(K+4)\) variables are strictly between \(-1\) and \(1\),
greedy selection gives \(K+5\) independent ones. On those variables
all \(K\) correlations are affine. Choose a nonzero direction
preserving these and the four weighted sums, and move until another
variable reaches a sign. A shared variable has weight two in its
own sum. Repeating leaves \(O((K+1)^2)\) variables to round.

Round these independently to signs with their current means. The
expectation of every tested correlation is preserved by multilinearity.
Changing one rounded variable alters a correlation by at most eight,
and an axis sum by at most four. Bounded differences and a union bound
over the \(K+4\) quantities give an assignment in which every
deviation is \(O((K+1)\sqrt{\log(2K)})\). Restore each required sum
by flipping single signs outside the windows and the fixed sites.
The error in every sum is even, since it is a sum of as many signs
as the prescribed population parity requires. Both signs occur on
\(\gg r\) available single sites of each axis: its full sum after
rounding is \(O(\sqrt r+(K+1)\sqrt{\log(2K)})=o(r)\), and the fixed
or reserved sites together use fewer than \(\gamma r/10+O(K)\)
positions. Hence there are enough signs of the needed kind. Each
flip changes a given \(C_x(s)\) by at most four. All \(|F_s|\) for
\(s\le K\) are now \(O((K+1)\sqrt{\log(2K)})\).

**The remaining residue and integer corrections.** At step
\(s=1,\ldots,K\), the suffix site \(r-s+1\) has two negative-spare-axis
neighbours at each smaller shift and just one at shift \(s\).
Flipping its sign therefore changes the smaller \(C_x(t)\) by zero
modulo four and \(C_x(s)\) by two modulo four, regardless of the
neighbours' signs. This site is absent from all the tested \(B_t\).
Flip it if necessary to make \(F_s\) divisible by four. Whenever
a flip is made, compensate it with an opposite sign more than \(K\)
from both ends of the constant negative spare suffix. This second
site has two same-axis neighbours at every tested shift, so its
flip changes every \(C_x(t)\) by zero modulo four. The suffix
has length \(\asymp r\), its signed total is \(O(\sqrt r)\), and all
but \(O(K)\) of the negative spare sites lie in its interior at
distance greater than \(K\) from its ends. Each sign is available
there on \(\gg r\) sites. These \(O(K)\) flips retain the established
error bound.

Finally, at shift \(s\) use \(|F_s|/4\) of the reserved switches
of the required polarity. The constants in the error bound are
independent of \(C_0\) as long as the reserved positions obey the
stated population limit. Taking \(C_0\) sufficiently large supplies
all the required copies. The switches preserve the four sums, the
upper interval and the other initial shifts. This proves the theorem.

### A lower interval of cubic-root length

There is an absolute \(c>0\) such that the preceding two-interval
theorem holds whenever \(1\le K\le c r^{1/3}\). Thus, for every
sufficiently large odd \(m=2r+1\), the same four binary rows have the
prescribed sums, zero correlation at \(1,\ldots,K\) and at
\(\lceil r/2\rceil,\ldots,r\), and correlation divisible by eight
at every remaining shift.

Use the four axis populations of size at least \(\gamma r\) from the
preceding proof. Fix the same signs that impose the upper zeros and
the prefix signs that make \(F_s=R(s)/8=C_x(s)+B_s/2\) even for
\(1\le s\le K\). These choices use \(O(K)\) sites. Each \(B_s\) is
now fixed and bounded. The rest of the proof takes place among the
signs, so it preserves the modulo-eight equations.

**Switches with several effects.** Work inside the constant positive
spare-axis interval, leaving a distance greater than \(K\) from its
ends and from every fixed site. A switch has two centres, with initial
signs \(+1,-1\). Reserve \(2K\) sites on both sides of each centre.
All reserved intervals used below are disjoint. At each negative
offset \(-s\), \(1\le s\le K\), give the two copies the same sign.
At positive offset \(s\), give them respectively the values \(-d_s,d_s\).
Interchanging the two centres preserves every axis total and changes
\(C_x(s)\) by \(4d_s\): their two neighbours on the left cancel from
the difference, and those on the right differ by \(2d_s\). The same
interchange has these effects at all \(K\) shifts at once. No other
switch uses either centre or one of its neighbours.

Take \(n=\lfloor\eta r/K\rfloor\) independent random vectors
\(d_i\in\{-1,1\}^K\), each with independent fair coordinates.
For every \(i\), reserve one switch with vector \(d_i\) and a second
one with vector \(-d_i\). We may later apply either switch or leave
both unused. Set aside another \(K\) switches of each polarity at
each individual shift, using the single-shift construction above.
The first collection takes \(4n(4K+1)\) sites, the second
\(4K^2(4K+1)\). Fix \(\eta>0\) small enough and then \(c>0\)
small enough that together they occupy less than \(\gamma r/10\).
They fit in the constant prefix, with the required distance from its
ends. This leaves a positive fraction of every axis population free.

**Size of the correction.** Draw independent fair signs at the
remaining sites. Copies required to agree share one random sign.
Inside the single-shift switches only the two centres and the two
signs at the special offset are prescribed. Inside a switch for
\(d_i\) the left neighbours are independent apart from the indicated
copies; the four appearances of a given \(d_{i,s}\), with their
indicated signs, comprise one random variable. The unused sites
of the radius-\(2K\) intervals can be filled independently. Each
random variable therefore appears on at most four sites. Two
appearances of the same variable are more than \(K\) apart.
Consequently a product at a tested shift containing a random sign
has mean zero. The centres of distinct windows are too far apart
to contribute with one another. In each single-shift switch the
only products of its prescribed signs at tested shifts are the
two centre-to-offset products. These cancel in the sum over the
two polarities. No prescribed sign in a window is within distance
\(K\) of a site fixed in the prefix or at the upper endpoint.
It follows that \(\lvert\mathbb E C_x(s)\rvert=O(K)\).
The expected signed totals of the four axes are also \(O(K)\):
the prescribed signs in each switch sum to zero.

For one shift a change of one random variable affects at most eight
edges, each by at most two. It changes any axis total by at most
eight. The bounded-differences variance bound is therefore \(O(r)\)
for each correlation and each total. Since \(K^2\le r\), summing
over shifts gives \(\mathbb E\sum_{s=1}^K F_s^2=O(Kr)\).
By Markov's inequality and the variance bounds for the four totals,
with probability at least \(3/4\) the vector \((F_1,\ldots,F_K)\)
has Euclidean norm \(O(\sqrt{Kr})\) and every total is within
\(O(\sqrt r)\) of its prescribed value. The implied absolute
constants can be enlarged to give these simultaneous bounds.

On this event restore all four totals using \(O(\sqrt r)\) single
sign flips outside the windows and the fixed prefix and upper sites.
The discrepancies are even by the occupancy parities. On each axis
there are \(\gg r\) unreserved signs of either kind, since its
population is at least \(\gamma r\), its current signed total is
\(O(\sqrt r)\), and the frozen or reserved sites occupy less than
\(\gamma r/10+O(K)\). Each flip changes any \(F_s\) by at most four
and preserves its evenness. Now use the suffix adjustments of the
preceding proof: if \(F_s=2\pmod4\), flip the negative-spare site
\(r+1-s\) and compensate with an opposite sign more than \(K\)
from both ends of the constant negative-spare suffix. These paired
flips preserve the sums and correct the shifts in increasing order.
The integer target
\[
                      y=-(F_1,\ldots,F_K)/4
\]
then has norm at most \(C\sqrt{Kr}\). Indeed a single flip changes
this correlation vector, before division by four, by at most
\(4\sqrt K\), and \(K=O(\sqrt r)\).

**Choosing the switches.** With probability tending to one the set
\[
             Z=\Big\{\sum_{i=1}^n b_i d_i: -1\le b_i\le1\Big\}
\]
contains a Euclidean ball of radius \(c_0n\) about zero, for an
absolute \(c_0>0\). To see this, fix a unit vector \(u\). The random
variable \(X=u\cdot d_i\) has second moment one and fourth moment at
most three, by expansion in independent signs. Cauchy–Schwarz gives
\(1\le1/4+\sqrt{3\Pr(|X|\ge1/2)}\), so the displayed probability
is at least \(3/16\). A binomial lower-tail bound now gives
\(\sum_i |u\cdot d_i|\ge c_1 n\) except with probability
\(e^{-c_2 n}\), for absolute positive \(c_1,c_2\).
A Euclidean net of radius \(c_1/(2\sqrt K)\) on the unit sphere
has at most \((1+4\sqrt K/c_1)^K\) points, by packing disjoint balls.
Since \(n\gg K\log(2K)\) uniformly in the asserted range as
\(r\to\infty\), the bound holds on the entire net with probability
tending to one. Moving from a net point to any unit vector changes
each summand by at most \(c_1/2\). Thus the support function of \(Z\)
is at least \(c_0 n=c_1n/2\) in every direction. Separation of a
point from the compact convex set \(Z\) proves the ball inclusion.

This event and the preceding \(3/4\)-probability event can be
imposed together even though the residual depends on the switches.
For \(c\) small enough, \(C\sqrt{Kr}\le c_0 n\), so \(y\in Z\).
At a vertex of the nonempty polytope of coefficients representing
\(y\), at most \(K\) coefficients are strictly between \(-1\) and
\(1\). Otherwise their \(d_i\) are dependent and a short motion
in both directions keeps the same image. Round those coefficients
to the nearest of \(-1,0,1\), and use the corresponding signed
switches. The error in each coordinate is now an integer of
absolute value at most \(K/2\). The \(K\) unused single-shift
switches of each polarity suffice to remove it. Every switch
preserves the four sums, the upper zeros, and all earlier
congruences. This proves the stated cubic-root length.

The bounded replay at \(m=49{,}999\), \(K=3\), starts from four
physical binary rows with sums \((1,1,95,437)\) and checks the effect
of every centre interchange by cyclic dot products. Both pivot
choices require a prefix correction, a compensated suffix correction,
three independent directions of interchange, and a final change at
one shift. It then checks all \(24{,}999\) distinct nonzero shifts.
[Physical-row regression](../tests/test_singleton_wrap_corrections.py)

### Four-square interpolation for the remaining correlations

The two intervals of exact shifts, including the
[stronger lower bound below](#extending-the-initial-interval-by-filtering-two-golay-words),
can be imposed together with
\(Y(\xi)^*Y(\xi)=2m\) at every root of unity of orders \(1,2,3,4,6\),
where \(Y\) is the four-component Laurent polynomial above. This
statement uses the unwrapped identity. For example, the check at \(-1\)
forces the correlations at the remaining even shifts to sum to zero,
and the same for the odd shifts. The other evaluations impose further
linear equations on those same integer correlations. The evaluation
uses the ordinary polynomial also at points outside the odd cyclic grid.

Use twelve long sections of the \(2j\)-negative, \(2j\)-positive
pattern in the middle mask, inserting extra positive sites between
sections. Choose each section to consist of a multiple of twelve
complete repetitions; use one extra positive site after each of the
first eleven sections. Each section still has length proportional to
\(r\), with their combined length between \(r/9\) and \(r/8\).
The starting residues of the sections modulo twelve run through all
twelve classes. The negative runs keep their lengths and their adjacent
positive runs each have at least \(2j\) sites. Every patterned negative
site remains on the centre axis. Both centre axes now have \(\gg r\)
sites in each time residue modulo twelve (discard boundary runs), as
do the two spare axes in the long constant prefix and suffix. The
parity of the total positive count remains \(A\bmod2\), by counting
the even-length negative runs before \(A\). The proof for the exceptional
site, the two axis-count parities and the terminal interval is unchanged.
Fix the pivot sign and the bounded number of terminal orientations.

We shall prescribe a signed total of magnitude \(O(\sqrt r)\) in
each of these 48 sets, with the parity of its population. Those
totals can be attained together with the two zero intervals. In the
switch construction place the two centres of each interchange at
congruent time positions modulo twelve, adding at most eleven
unused sites for each window. This preserves all 48 totals in every
interchange. Each opposite pair of fixed gadget signs also lies in
one residue class. Restore the individual totals on their own sets;
the suffix compensation uses the residue of the flipped site.
Choosing the window occupancy to be less than a tenth of the
smallest set leaves the required signs of either orientation. There
are only 48 totals in the variance bound. This proves the assertion
in the cubic-root range above. The proof below accommodates these
same 48 prescribed totals.

**The two real evaluations.** Write \(z=X(1)\) as in the construction
and let \(o\) count the odd sites on each of the four axes. To prescribe
\(b=2X(-1)+v\), its required residue is
\(b_0=2z+v-4o\bmod8\). We have \(\|2z+v\|^2=2m\), while
\(\sum_{\ell\ {\rm odd}}L_\ell=0\bmod2\): each exceptional pair
contributes at two distances of equal parity, with no cyclic folding.
Thus \(v\cdot o\) is even and \(\|b_0\|^2=2m\bmod16\).
One can lift this residue to a vector of norm \(2m\) over
\(\mathbb Z_2\). At each bit \(k\ge4\), adding \(2^{k-1}\) to
an odd coordinate toggles bit \(k\) of the norm without changing
earlier bits or the residue modulo eight.

To obtain an integer point, put the two odd coordinates in one
pair and the two even coordinates in the other. In each pair replace
\((u,w)\) by \(((u+w)/2,(u-w)/2)\). The local vector becomes integral
at two with norm \(m\). Prescribe its residue modulo eight after
the transformation. At all odd primes the norm equation has a local
solution by the ordinary four-square theorem. Sardari's Theorem 1.2
now gives an integer vector of norm \(m\) in the prescribed class
for all sufficiently large odd \(m\). Inverting the two pair
transformations gives the wanted integer \(b\). Here and below the
quadratic forms and moduli are fixed; in each use one can fix any
real ball on the corresponding unit ellipsoid.
[Sardari, Theorem 1.2](https://arxiv.org/pdf/1510.00462#page=2)

Put \(z'=(b-v)/2\). The target signed totals on the even and odd
time sites are \(E=(z+z')/2\) and \(O=(z-z')/2\). The residue of
\(b\) makes these integral with the right parities; both are
\(O(\sqrt r)\) coordinatewise. Choose reference signs with these
totals. The fixed pivot and terminal signs can be kept throughout
because all populations grow linearly.

**The fourth roots.** Write \(S_h\) for the signed totals at times
\(h\bmod4\). For \(Y(i)=U+iV\) the equations are
\[
       U=v+2E-4S_2,\qquad
       V=2O-4S_3+2\,\operatorname{Im}(i^j)\Delta .
\]
Prescribing \(U,V\) modulo eight from the reference signs protects
all four class parities on every axis. Their combined squared norm
is \(2m\bmod16\): the real tests give \(\sum_{\ell\ {\rm even}}R(\ell)=0\),
so its difference from \(2m\) is
\(-2\sum_{\ell\equiv2\bmod4}R(\ell)\), divisible by sixteen.
An odd coordinate of \(U\) permits the same lift at two. Apply
Sardari's theorem to the sum of eight squares and target \(2m\);
in eight variables the theorem permits even targets. At odd primes
four squares already represent \(2m\). The resulting \(U,V\)
determine \(S_2,S_3\) by the displayed equations and
\(S_0=E-S_2,\ S_1=O-S_3\), all \(O(\sqrt r)\). Thus the fourth-root
test can be attained while keeping both real tests.

**Third and sixth roots.** Let \(\omega^2+\omega+1=0\). Write \(T_k\)
for the axis totals at time \(k\bmod3\). Then \(X(\omega)=P+Q\omega\),
where \(P=T_0-T_2,\ Q=T_1-T_2\). Inversion uses
\[
     T_2=(z-P-Q)/3,\qquad T_0=P+T_2,\quad T_1=Q+T_2.
\]
Writing \(Y(\omega)=a+b\omega\), its norm is the positive definite
rank-eight form \(\sum_i(a_i^2-a_ib_i+b_i^2)\). The coefficient
vectors are \(2P,2Q\) plus the coefficients of
\(v+\Delta(\omega^j-\omega^{-j})\). At two prescribe \(a,b\bmod4\)
from reference signs with the preceding totals. Their norm equals
\(2m\bmod4\) by the Laurent identity and \(8\mid R(\ell)\). A
coefficient in the negative plane is odd, since the exceptional term
lies in the positive plane. Thus one of the partial derivatives
\(2a_i-b_i,2b_i-a_i\) is odd and the local norm equation lifts with
the prescribed residues. At three use the exact constant solution
\(a=Y(1), b=0\). It imposes \(P+Q=z\bmod3\), since evaluation
of \(\omega\) at one is well-defined modulo three. Other odd primes
admit the same constant solution. Sardari's theorem with modulus
twelve gives integral \(a,b\) of norm \(2m\) in these classes. If
the class at three is zero, divide the variables by three and the
target by nine, dropping the condition at three and rescaling the
residues at two before applying the theorem. The inverse formulas
give \(T_0,T_1,T_2\) of size \(O(\sqrt r)\); their parities agree
with the populations by the residues at two.

At \(-\omega\) use alternating totals \(T'_k\) on the same three
classes. Their sum is \(z'\). To split \(T_k\) into its even and odd
parts we need \(T'_k=T_k-2o_k\bmod4\), where \(o_k\) counts the
odd-time sites on each axis in class \(k\). First choose reference
signs realizing the preceding four-class and three-class margins. On
each axis fill a \(4\)-by-\(3\) table with the required signed margins
and the actual cell parities. Start with those parity bits, subtract
their margins and divide the discrepancies by two. Put the required
integer corrections in the last row and last column; the grand totals
agree at the final cell. Doubling the corrections and adding the
parity bits gives entries \(O(\sqrt r)\), within a capacity of
\(\gg r\) in each cell.

Prescribe \(a',b'\bmod8\) from the reference evaluation at \(-\omega\).
Its norm differs from the norm at \(\omega\) by a multiple of eight:
the terms in the difference are \(-R(\ell)(\omega^\ell+\omega^{-\ell})\)
at odd shifts. So its norm equals \(2m\bmod8\), and the same odd
derivative gives a lift. At three use the constant solution
\(a'=Y(-1),b'=0\). The exceptional term now has the factor
\((-1)^j\), and its two coefficients still sum to zero modulo three.
Apply Theorem 1.2 with modulus twenty-four, dividing out a common
three if necessary. Inversion with total \(z'\) gives \(T'_k\)
of the correct size with the reference residues modulo four.
Thus \((T_k+T'_k)/2,(T_k-T'_k)/2\) give the six signed totals
with the right bin parities.

The four-class and six-class margins agree on the two time parities:
their even totals are \(E\) and their odd totals are \(O\). In each
parity fill a \(2\)-by-\(3\) table by the same argument. This gives
the 48 totals with the required sizes and parities. The switches
then preserve all five orders of evaluation while imposing both
intervals of exact shifts.

For either \(q=4\) or \(q=6\), and every residue \(a\bmod q\), this gives
\[
       \sum_{\substack{K<\ell<\lceil r/2\rceil\\
                        \ell\equiv a\ {\rm or}\ -a\bmod q}} R(\ell)=0.
\]
Indeed every \(q\)-th root is among the tested points. Fourier
inversion on \(C_q\) applied to the Laurent identity gives the
displayed equality; when \(a=-a\) it gives twice the same equality.
Individual middle correlations can still cancel one another in
these sums.

An exact length-37 example has \(R(5)=-24\) and \(R(7)=24\) as its
only nonzero positive half-shifts. The norm squared of its four-component
polynomial equals \(74\) at all five orders of evaluation. This example
illustrates the cancellation that the residue tests allow.
[Physical rows and Laurent coefficients](../tests/test_singleton_wrap_spectral.py)

### Extending the initial interval by filtering two Golay words

**Prescribed shifts.** There are absolute constants \(c_0,c>0\)
with the following property. Let \(m=2r+1\) be sufficiently large,
let \(S\) be a nonempty set of \(k\) positive integers, and put
\[
   d=\max S,\qquad B=\{0\}\cup S\cup(-S),\qquad
   2B=B+B=\{b+b':b,b'\in B\}.
\]
These sums are ordinary integer sums. If
\[
                  d\le c_0r,\qquad k^{3/2}|2B|\le cr,
\]
then for any four odd integers \(g_i\) with \(\sum_i g_i^2=4m\)
there is a variable singleton readout with these sums and
\[
    R(s)=0 \quad\text{for }s\in S
       \quad\text{and for }\lceil r/2\rceil\le s\le r.
\]
Every other correlation is divisible by eight. In particular one
can take \(S=[1,K]\cap\mathbb Z\) with \(K\le c' r^{2/5}\), since
\(|2B|=4K+1\).

The same proof permits prescribed halfword signed totals within
each axis according to \(t\bmod q\), for fixed \(q\). One may use
individual residues or a partition into unions of residues. Each
prescribed class must contain at least \(\gamma_q r\) sites, have
a target of its population parity and magnitude \(O_q(\sqrt r)\),
and the targets must add to the required total of its axis. The
constant \(c\) and the cutoff in \(r\) may depend on these bounds
and \(q\). The distance constant \(c_0\) is absolute. Every fixed
odd \(q\) satisfies the population condition for individual
residues: in the alternating run each centre axis occurs with
positive frequency on a pattern of period \(4j\) coprime to \(q\),
and the two spare axes each occupy a long unbroken interval.
For other \(q\) this population condition must be checked.

**Which signs to fix first.** Use the mask from the earlier
two-interval proof with \(r/9\le4jN\le r/8\), the same axis
assignment, and the same finitely many signs enforcing the upper
zeros. Write \(F_s=R(s)/8=C_x(s)+B_s/2\), with \(B_s\) the
centre and exceptional-site terms of that proof. The symbol \(B_s\)
here is the scalar in the lag equation, distinct from the set \(B\).
Process \(s\in S\) in increasing order. All indices occurring in
\(B_s\) are at most \(s+j\), and the sign at the positive-mask
site \(s+j\) has coefficient \(1\) or \(-1\). Fix any smaller signs
in this expression that have yet to be chosen, and set the sign at
\(s+j\) to make \(F_s\) even. The parity of \(C_x(s)\) depends only
on the axes. Thus the last choice works without knowing the other
orientations and cannot affect an earlier equation. At most \(O(k)\)
sites have been fixed in the first \(d+j\) positions. No signs in
the gaps of \(S\) need to be fixed unless they enter an actual
equation.

**Space for the switches.** Let \(V=|2B|\). Use
\(n=\lfloor\eta_q r/V\rfloor\) dense directions as in the
[cubic-root proof](#a-lower-interval-of-cubic-root-length), now
indexed by \(s\in S\). Reserve a switch in each direction and its
negative. Also reserve \(\lceil D\sqrt k\rceil\) single-shift
switches of each polarity for every \(s\in S\); the absolute
constant \(D\) is fixed by the final discrepancy bound. A centre
at \(a\) needs its signs at \(a+B\). Make these sets disjoint.
A previously chosen \(a'\) excludes at most \(V\) possible centres,
since intersecting sets require \(a-a'\in B-B=2B\). In addition,
keep the union of all \(a+2B\) available for the initialization.
It contains every tested neighbour of every switch sign. These
larger sets may overlap, including at another switch sign. Give
each switch site its specified value and start the rest of this
union at zero.

For a concrete placement take \(c_0=2^{-15}\). The interval
\([r/12,r/8]\) is inside the constant positive spare prefix for
large \(r\); that prefix extends to at least \(3r/8-O(1)\).
Use candidate centres in this interval in one residue modulo \(q\).
There are \(\gg r/q\) candidates, and their protected translates
stay away from the first \(d+j\) sites and the alternating run.
The required number of centres is
\(4n+4k\lceil D\sqrt k\rceil\). Greedy choice succeeds by taking
\(\eta_q\) small and then \(c\) small in \(k^{3/2}V\le cr\).
The protected sites occupy at most this many translates of size
\(V\). The same choices of constants keep their total below
\(\gamma_q r/10\). Centres in the same residue preserve all
prescribed class totals when interchanged.

As before, a dense switch with vector \(d_i\in\{-1,1\}^S\)
has centres \(+,-\), matched signs at negative offsets and
opposite signs \(-(d_i)_s,(d_i)_s\) at positive offset \(s\).
Swapping its centres changes \(C_x(s)\) by \(4(d_i)_s\).
A single-shift switch has a mismatch at just its designated offset.
Every tested neighbour of a centre is in its own \(a+B\), so all
centre interchanges act independently even if there are edges
between neighbours of different centres. Copies of the same sign
at the same offset from two centres cannot be a tested distance
apart, because their difference is the difference of the centres.

**A real starting point for rounding.** Give the \(n\) dense
directions independent fair coordinates, and set the required
positions for those directions and their negative copies. Prescribe
the switch centres and special offsets of the single-shift switches.
For now put zero at every other site except the finitely many upper
and \(O(k)\) prefix signs already fixed. Write \(\beta_s=C_x(s)\)
for this assignment. Distinct direction coordinates are independent.
Each one occurs at most four times, at the same offset from four
distinct centres, without any tested edge between its appearances.
For each switch independently, toss a further fair sign and multiply
its initially nonzero entries at both centres and their neighbours
by that sign. This leaves the effect of the switch unchanged. The
centre signs and the mismatched neighbour signs have both been
multiplied by the same factor, whose square is one. The other
neighbours need only agree in pairs when they are eventually filled.

Condition on these further signs. Every edge product containing
a direction coordinate has conditional expectation zero. Changing
one direction coordinate alters at most eight edges at any one
shift. Since \(nk=O(r)\), the bounded differences variance bound
gives conditional variance \(O(r)\) for each \(\beta_s\). Its
conditional mean is determined by the two centres of every dense
switch, the four initially fixed signs of every single-shift
switch, and the \(O(k)\) fixed sites outside the switches. Changing
the additional sign of one switch changes at most eight edge
products in this conditional mean. There are \(O(r)\) switches,
so the variance of the conditional mean is also \(O(r)\).

On averaging over the additional signs, products between two
different switches disappear. Within a single-shift switch at
shift \(v\), the four sites have offsets \(0,v\) from its two
centres. An edge between the two sets of sites at a tested shift
would put the centre difference in \(2B\), which was excluded.
The two centre-to-offset products at \(v\) cancel with those of
the opposite-polarity switch. This leaves \(O(k)\) outside
contributions at each shift. The formula for total variance gives
\[
      |\mathbb E\beta_s|=O(k),\qquad
      \operatorname{Var}(\beta_s)=O(r),\qquad
      \mathbb E\sum_{s\in S}\beta_s^2=O(kr).
\]
Here \(k^{5/2}=O(r)\) by the hypothesis on \(V\). With probability
at least \(3/4\), \(\sum_{s\in S}\beta_s^2\le Ckr\). The same
directions have a zonotope containing a Euclidean ball of radius
\(c_1 n\) with probability tending to one, by the unit-sphere
net estimate of the cubic-root proof. Indeed \(n\gg_q k^{3/2}\)
in the admissible range, which dominates \(k\log(2k)\) when
\(k\to\infty\); for bounded \(k\), \(V\le(2k+1)^2\) and
\(n\to\infty\). Fix an outcome satisfying both conditions. The
nonzero prescribed switch signs sum to zero in each time class,
by the matching of the two centre residues.

Take \(T\) to be the largest power of two at most \(r/256\), so
\(r/512<T\le r/256\). Place an interval of length \(T+d\) near
\(r/4\) in the positive spare run and another near \(3r/4\) in
the negative spare run. Leave a guard of \(d\) initially zero
ordinary variables on both sides of each interval. These placements
fit inside their indicated axes and are farther than \(3d\) from
the switch-centre region, prefix conditions and alternating run
for sufficiently large \(r\).

Let \(G,H\) be the binary Golay polynomials of length \(T\).
The dyadic recursion starts with \(1,1\) and replaces a length-\(u\)
pair by \(G+z^uH,G-z^uH\). In the ordinary Laurent polynomial ring
it gives \(GG^*+HH^*=2T\), where \(J^*(z)=J(z^{-1})\).
Set
\[
       A(z)=\sum_{s\in S}a_sz^s,\qquad a_s=-8\beta_s/T,
       \qquad P=1+A,\qquad U=GP/4,\quad W=HP/4.
\]
The squared coefficient norm of \(A\) is \(O(k/r)\), so its
coefficient \(\ell^1\) norm is \(O(k/\sqrt r)=o(1)\). Every
coefficient of \(U,W\) therefore has magnitude below one half.
The words fit their length-\(T+d\) intervals exactly, with zeros
permitted at this real starting point. Their combined aperiodic
correlation polynomial is \((T/8)PP^*\). At \(s\in S\) its coefficient
is
\[
          -\beta_s+(T/8)[z^s]AA^*=-\beta_s+O(k),
\]
because \(\lvert[z^s]AA^*\rvert\le\sum |a_u|^2\). The two guards
at either interval prevent any product with a nonzero outside site
at a tested shift. This bound does not depend on the distance \(d\).

The sum of the coefficients in any time residue of either filtered
word is \(O_q(\sqrt T)\). In fact, \(|G(z)|,|H(z)|\le\sqrt{2T}\)
on the unit circle, and \(|P(z)|\le 1+\|A\|_1\). Averaging the
polynomial times the appropriate phase at the \(q\)-th roots of
unity extracts a residue sum, including the translation of the
interval. No divisibility of \(T\) by \(q\) is required.

On the still untouched single sites outside the protected sets,
filters, guards and fixed sites, choose a common real value for each
prescribed class to attain its signed target. There are \(\gg_q r\)
such sites in each class. Indeed the filters and guards occupy
short intervals in the two spare runs; for any set of residues
occupying a fraction \(\rho\) of the integers they remove at most
\(\rho(T+3d)+O(q)\) sites on that axis, while its long run alone
supplies at least \(\rho(3r/8-O(1))-O(q)\). They remove no sites
on the centre axes. Choosing the switch fraction sufficiently
small now gives the asserted lower bounds. The assigned real
values have magnitude \(O_q(r^{-1/2})\), since the previously
assigned class sums are \(O_q(\sqrt r+k)\).
Products of two such entries total \(O_q(1)\) at any tested shift.
No such entry shares a tested edge with a nonzero switch entry,
because all tested neighbours of \(a+B\) were reserved in \(a+2B\).
The guard similarly separates the filters. Edges involving the
\(O(k)\) other fixed sites cost \(O(k)\). Thus every tested
\(C_x(s)\) is \(O_q(k)\) at this fractional assignment.

**Rounding the background.** Keep the distinguished window signs
fixed. Each free variable occurs once or twice. The linked copies
share no tested edge. Join variables whose sites share such an edge;
the maximum degree is at most \(4k\). If more than
\((4k+1)(k+4q)\) variables are fractional, an independent set
contains more than \(k+4q\) of them. All tested correlations and
at most \(4q\) totals are affine on this set. Move in a common null
direction until one more variable reaches a sign. The resulting
fractional point preserves these quantities and has \(O_q(k^2)\)
fractional variables. The ordinary variables initially zero in
the guards or at unused protected positions may move in this
process, since only the specified neighbour equalities and the
distinguished signs are required for the eventual switches.

Round the remaining variables independently to signs with their
current means; the correlation expectations are unchanged by
multilinearity. One variable changes a tested correlation by at
most eight and a total by at most four. Each variance is
\(O_q(k^2)\), and \(\mathbb E\sum_{s\in S}F_s^2=O_q(k^3)\).
Markov's and Chebyshev's inequalities give a common outcome
with \(\|F\|_2=O_q(k^{3/2})\) and error \(O_q(k)\) in every
prescribed total. Restore the totals using \(O_q(k)\) ordinary
sign flips outside the protected translates and the fixed sites.
The error in each class is even; its signed total is \(O_q(\sqrt r)\)
and its population is \(\gg_q r\), so both signs are available
in linear quantity. The filters and guards are now unrestricted
ordinary sites.

Process \(s\in S\) in increasing order. The suffix sign at \(r+1-s\)
has two same-axis neighbours at each earlier tested shift and one at
shift \(s\). If necessary flip it to make \(F_s\) divisible by four,
then compensate with an opposite sign in the same prescribed class
in the suffix more than \(d\) from both ends. Such a compensating
site has two same-axis neighbours at every tested shift. Availability
holds also for residue classes: the negative spare axis is confined
to the constant suffix of length \(r/2+O(1)\); deleting both end
intervals removes at most \(2\rho d+O(q)\) of the
\(\rho(r/2+O(1))+O(q)\) sites in a union of residues of density
\(\rho\). Both signs occurred on half the class up to
\(O_q(\sqrt r+k)\) and \(c_0\) is small. These corrections preserve
the sums and the earlier divisibilities. Each of the \(O_q(k)\)
flips changes the Euclidean norm of \(F\) by at most \(4\sqrt k\).
We now have an integer vector \(y=-F/4\) of norm \(O_q(k^{3/2})\).
By reducing \(c\), the hypothesis \(k^{3/2}V\le cr\) gives
\(\|y\|_2\le c_1n\).

**Rounding the switch coefficients.** At a vertex representing
\(y\) at most \(k\) switch coefficients require rounding. For a
matrix with \(k\) rows, at most \(k\) columns, and real entries
of magnitude at most one, the hereditary sign discrepancy is
\(O(\sqrt k)\). Here hereditary means that one can sign any subset
of the columns with this maximum row error. To recall the bound,
the partial-colouring theorem of Lovett and Meka applied to \(s\)
remaining columns fixes at least half and costs
\(O(\sqrt{s\log(16k/s)})\) in each row, whose restricted norm is
at most \(\sqrt{s}\). The nearly fixed coordinates in their theorem
can be taken fixed by compactness as the tolerance tends to zero.
Summation over the successive halvings gives \(O(\sqrt k)\) for
every column subset. [Lovett and Meka, Theorem 4 and Section 6](https://arxiv.org/pdf/1203.5747)

For completeness the conversion to linear discrepancy uses binary
rounding. For dyadic weights in \([0,1]\) with denominator \(2^b\),
sign the columns whose numerators are odd and use those signs to
round the weights, up or down by \(2^{-b}\), to denominator
\(2^{b-1}\). The error in each row is at most \(2^{-b}\) times
the hereditary sign discrepancy. Sum this geometric series, then
approximate arbitrary real weights by dyadics and pass to a
subsequence with the same final binary rounding. Applying this
argument to the fractional part of each switch coefficient rounds
it to either adjacent integer in \(\{-1,0,1\}\) with row error at
most \(D\sqrt k\) for an absolute \(D\). The error is integral
here. The single-shift switches previously reserved remove it and
preserve all requested totals and upper zeros. This proves the
claimed exponent. [Lovász, Spencer and Vesztergombi, *Discrepancy of Set-systems and Matrices*](https://doi.org/10.1016/S0195-6698(86)80041-5)

**Translated intervals.** In particular \(S\) may be the union of at
most \(h\) intervals of \(L\) consecutive positive shifts, with
arbitrary starting positions subject to \(\max S\le c_0r\).
The set \(B\) is contained in the union of \(2h\) intervals and
the singleton zero, and \(2B\) is covered by at most \((2h+1)^2\)
intervals of at most \(2L\) integers. Since \(k\le hL\), every
\(L\le c_h r^{2/5}\) is allowed for fixed \(h\). Without any
interval structure one can use \(|2B|\le(2k+1)^2\), which gives
every prescribed set of \(k\le c' r^{2/7}\) shifts below the same
distance cutoff. These are simultaneous integer zeros with the
entire upper half and the prescribed row sums. The next construction
uses the freedom to vary one sign at each site to control correlations
farther into the lower half.

For a small arithmetic check on the ordinary filter, take \(T=16\)
and \(P=1+z^3/4-z^6/8\). The coefficients at shifts 3 and 6 of
the two filtered autocorrelations are respectively
\((16/8)(1/4-1/32)=7/16\) and \((16/8)(-1/8)=-1/4\).
The former contains a quadratic contribution, which the proof bounds
before rounding the real words. The separate physical-row and
dyadic-rounding replays exercise the underlying integer switches.
[Exact arithmetic checks](../tests/test_singleton_wrap_corrections.py)

## Independent orientations in the two Walsh planes

At a positive-mask site only \(p_t\) contributes to the four row sums, and
at a negative-mask site only \(q_t\) contributes. The other vector can be
reversed independently. This follows directly from
\(w(t)+w(-t)=(2Hp_t,0)\) or \((0,2Hq_t)\). These reversals leave the
modulo-eight equations unchanged, since those equations only see the
axes. They also give the following simultaneous result.

**Theorem.** Let \(m=2r+1\) be sufficiently large. For every four odd
integers \(g_i\) with \(\sum_i g_i^2=4m\), four binary words with those
sums satisfy
\[
\begin{array}{ll}
 R(\ell)=0 & \lceil r/2\rceil\le\ell\le r,\\
 R(\ell)\equiv0\pmod{16}
    & \lceil r/6\rceil+4a+16\le\ell\le\lfloor r/3\rfloor-4a-16,\\
 R(\ell)\equiv0\pmod8 &1\le\ell\le r .
\end{array}
\]
Here \(a=O(\sqrt r)\) uniformly in the target. In the middle interval
one parity subsequence of the selected signs can follow a Rudin–Shapiro
word. In particular the congruence there does not force the period-eight
recurrence that arises when the two plane orientations are identified.
This construction does not impose the integer equations at those middle
shifts.

**The mask and the selected signs.** Apply \(H/2\) to each pair
\((g_1,g_2),(g_3,g_4)\), giving an integral vector \(b\) with exactly
one odd coordinate in each plane. On each odd coordinate take the signed
unit \(v_i\equiv b_i\pmod4\), putting zero on the other coordinate.
The required selected-axis totals are \(z=(b-v)/2\), with both
centre-axis totals even. Thus the upper-half construction applies with
pivot \(j=2\) to every target. Use its cut \(A\), its \(N\) runs of four
negative sites followed by four positive sites, and put
\[
 P=A-8N,\qquad H_0=P-2,\qquad L=r-A-2,\qquad
 a=L-H_0,\qquad h=2a-1,\qquad k=\lceil r/2\rceil .
\]
Here \(k-2\le L\le k-1\), \(a=8N+r-2A=O(\sqrt r)\).
Apart from the centre axes, the selected words have supports
\[
 {\cal P}=[1,H_0]\setminus\{2,4\},\qquad
 {\cal N}=[1,L]\quad\text{in the reversed index }i=r+1-t .
\]
Indeed the positive centre sites are \(2,4,P-1,P\) and the positive
sites in the repeated runs. The negative centre sites are the negative
sites in those runs and \(A+1,A+2\). These lists follow by counting
the positive sites at distance two in the mask, with the pivot omitted
as in (5). The unused coordinate on the positive spare axis also occurs
at site \(2\), where the two axes differ. We keep the pivot fixed. Take
the bounded set of centre signs giving the upper zeros as in the
[upper-half proof](#the-entire-upper-half-of-the-shifts-with-prescribed-sums).
Those equations use only centre sites. All selected spare signs are still
available. Write them \(\sigma_t=(-1)^{\theta_t}\) on \({\cal P}\).

Initially use the same orientation on the two planes at every site.
Write \(I\) for the middle interval in the theorem. There
\[
       R(\ell)/8\equiv r+\theta_{\ell-2}+\theta_{\ell+2}\pmod2.       \tag{18}
\]
Indeed the parity of \(C_x(\ell)\) counts matching selected-axis
edges. On the two spare axes their numbers are \(H_0-\ell-2\) and
\(L-\ell\). The two holes \(2,4\) each delete one edge. The late
centre sites occupy an interval of width \(8N+O(1)\) at distance \(r/2-O(\sqrt r)\) from the early centre sites \(2,4\).
Thus no centre edge occurs at a shift in \(I\). As \(H_0+L\equiv r
\pmod2\), the autocorrelation contributes \(r\). The centre term at
\(\ell\) is zero, and the remaining exceptional term in \(R(\ell)/8\)
is \(\pm(\sigma_{\ell+2}-\sigma_{\ell-2})/2\). This proves (18).

**Two reversals and their two affected shifts.** For each even
\(\ell\in I\) introduce the label \(t=\ell/2\), and for each odd
\(\ell\in I\) introduce \(t=(\ell+h)/2\). Let \(M\) be the largest
label. At label \(t\) we may reverse the unused orientations at
\(t\in{\cal P}\) and \(i=t+1-a\in{\cal N}\). On \(I\) the change in
\(R(\ell)/8\bmod2\) has support exactly at the members of
\(\{2t,2t-h\}\) belonging to \(I\).

To verify this directly, (5) shows that a reversal toggles the parity at
each distance to another site on the same unused axis and in the same
mask, counting both the ordinary difference and the folded sum. The
number of incidences modulo two is independent of all orientations,
also after earlier reversals. For a positive reversal and \(\ell\in I\)
the possible partners are \(t+\ell\) and \(\ell-t\). Both are greater
than four and at most \(H_0\). The latter partner must be excluded
precisely when \(\ell=2t\), as the edge would use the same index twice.
In particular the unused axis at the pivot creates no further term on
\(I\). For a negative reversal the folded sum in reversed indices is
\(i+i'-1\), so the partners are \(i+\ell\) and \(\ell+1-i\), with a
single exclusion when \(\ell=2i-1=2t-h\). The displayed endpoints of \(I\) place all labels between
\(r/12-O(1)\) and \(r/6-a-7\), \(\min I>M+4\),
\(\max I+M\le H_0\), and \(1\le i\le M\). Also \(2M<k\).
All these inequalities hold for sufficiently large \(r\), uniformly
because \(a=O(\sqrt r)\).

Give every even \(x\) needed in (18) a sign, also including the translates
\(x+h\) of the odd \(x\) needed there. For each such odd \(x\), set
\(\sigma_x=\sigma_{x+h}\). On a label giving two shifts the parities in
(18) now agree. Use the pair of reversals at exactly those labels \(t\)
where this common parity is one, using the sole parity if only one shift
belongs to \(I\). Denote these labels by \(D\). Distinct labels have
disjoint tested shifts. The resulting \(R(\ell)\) is divisible by
sixteen throughout \(I\).

**Keeping the integer zeros.** The selected signs at the reversal sites
have not yet been assigned, since these sites have \(t\le M<\min I-4\).
On the reversed negative axis give site \(i=t+1-a\) the opposite of the
selected sign at \(t\), for \(t\in D\). In addition, for every
\(M+a<i\le L\) copy there the selected positive sign at \(i-a\).
The two rules act on disjoint sets. The following calculation explains
why these signs suffice.

For each spare axis let \(E_+(z),O_+(z)\) and \(E_-(z),O_-(z)\)
record the **selected** signs on its unflipped and flipped sites,
respectively, with indices \(t\) on the positive axis and \(i\) on the
negative axis. From (5) a folded edge with exactly one reversed endpoint
adds twice the product of the selected signs to \(R/4\), on either
mask. On the negative mask both the role of the unused plane and the
prefactor in the folded term change sign. All same-side difference
edges have length \(<k\). All extra edges to the unused positive
axis at the pivot have shifts at most \(M+2<k\). As \(2H_0<r\)
and \(2L-1<r\), the exponents for the folded sums are \(t+t'\)
and \(i+i'-1\) with no further folding. At \(\ell\ge k\) the
change in \(R(\ell)/8\) is therefore the coefficient of \(z^\ell\) in
\[
         E_+O_+ + z^{-1} E_-O_-
           = z^{-a}\bigl(z^a E_+-E_-\bigr) O_+ .
\]
The equality uses \(O_-=-z^{1-a}O_+\). Copying the tail gives
\(\deg(z^a E_+-E_-)\le M+a\), so the product on the right has top
exponent at most \(2M<k\). This proves the integer zeros on the full
upper half, including its first shift.

**Meeting the row sums.** Choose the previously requested even signs as
\(\sigma_{2u}=(-1)^{\operatorname{popcount}(u\,\&\,\lfloor u/2\rfloor)}\),
the Rudin–Shapiro signs (the exponent counts adjacent pairs of ones in
the binary expansion). On an aligned dyadic block of length \(2^e\) the signs are a signed
member of the Rudin–Shapiro complementary pair, of sum at most
\(\sqrt{2^{e+1}}\). An interval of length \(u\) is a disjoint union
of at most two aligned blocks of each length, giving sum \(O(\sqrt u)\). The prescribed
indices on each parity are a bounded union of intervals in their
own subsequence. Thus the chosen even signs, the odd signs copied
at offset \(h\), and their copies on the negative tail each
have total \(O(\sqrt r)\). The even subsequence, in particular, has
square-root cancellation on every subinterval. The same dyadic
estimate on the unit circle and a four-term roots-of-unity filter
give this bound on any one residue class modulo four. Hence the
middle congruences allow selected signs with no long constant
step-eight progression there.

Balance the other freely chosen common signs in the copied tail to
within one of zero. Do the same with the signs at \(D\), whose negative
partners have opposite signs. Positions \(t\le r/20\) on \({\cal P}\)
and \(i\le r/20\) on \({\cal N}\) are independently free because they lie
below every reversal site for large \(r\) and outside the copied tail.
Each spare-axis target is \(O(\sqrt r)\), and the total already
assigned on each is \(O(\sqrt r)\). The unassigned positions have
linear cardinality and the right parity, so their signs give each
exact target. The centre-axis equations and totals were fixed above
and are unaffected. The original Walsh map now gives the required
physical sums \(g\).

There is a different tradeoff if the selected signs are prescribed in
advance. On the negative spare interval a single unused reversal at
reversed index \(i\) changes \(R(\ell)/8\bmod2\), for \(1\le\ell\le L\),
by
\[
                 [\,\ell>L-i\,]+[\,\ell=2i-1\,]\pmod2 .
\]
Indeed the two difference neighbours contribute \([i>\ell]+[i+\ell
\le L]\), and the folded neighbour contributes \([i\le\ell]\) with
its possible self-edge deleted. For \(T=\lfloor2L/3\rfloor\), use the
indices \(i=L-u\), \(0\le u<T\). Their self-edge corrections lie above
\(T\), leaving the steps \([\,\ell>u\,]\), which form a basis on
\([1,T]\). Thus one may prescribe all these \(R(\ell)/8\bmod2\) with
arbitrary selected signs and their exact row sums. The paired construction
above also cancels upper folded changes by linking selected orientations.

As a physical-row check, at \(m=4393\), \(g=(61,-59,73,-71)\),
the mask has \((A,H_0,L)=(1098,1072,1096)\) and \(I=[478,620]\).
Exactly 48 paired reversals remove 72 odd values of \(R/8\) there.
Direct cyclic bit rotations of the four sign words give all 1,099
upper correlations zero. At \(m=11123\), \(g=(99,-93,119,-109)\),
the same check on \(I=[1075,1705]\) removes 314 odd values with
173 paired reversals and gives all 2,781 upper zeros. In both
checks every nonzero correlation is divisible by eight and the four
row sums have the values shown.
