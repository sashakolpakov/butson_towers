# Fixed-margin sign squares near a normalized Hadamard matrix

For every sufficiently large order \(n\) admitting a normalized real
Hadamard matrix \(H\), there are at least \(\exp(c n^{4/3})\) distinct
sign squares \(X\) with the same first row, first column, and row and
column sums as \(H\), such that
\[
                         \|X-H\|_{\infty\to1}<n/2 .
\]
The positive constant \(c\) is absolute, and the bound holds for
**every** such \(H\). For a real \(h\)-by-\(w\) matrix \(A\) we use
\[
             \|A\|_{\infty\to1}
                =\max_{y\in\{\pm1\}^w}\sum_{i=1}^h |(Ay)_i|
                =\max_{\alpha\in\{\pm1\}^h,\,y\in\{\pm1\}^w}
                       \alpha^{\mathsf T}Ay .
\]
This norm decreases weakly under restriction to a set of rows and
columns. One can allow coordinates of the sign test vectors to lie
in \([-1,1]\) without changing the maximum and set deleted coordinates
to zero. Adding zero rows and columns preserves the norm.

## Selecting a rectangle with small norm

Let \(t=\lfloor c_0 n^{2/3}\rfloor\), where \(c_0>0\) will be fixed
at the end. Fix any \(t\) columns away from the first column, and
let \(v\) be their signs in a uniformly selected row of \(H\).
Orthogonality of the full columns gives
\(\mathbb E|\langle v,y\rangle|^2=t\) for every sign word \(y\) of
length \(t\). Take \(q=2t\) independent copies \(v_k\). For the
matrix \(V\) of these rows,
\[
       \mathbb E\|V\|_{\infty\to1}
       \le q\sqrt t+2t\sqrt q .
\]

Here are the symmetrization details. Put
\(f_y(v)=|\langle v,y\rangle|\). Subtract \(\mathbb E f_y(v)\)
in each summand of the defining maximum, at cost at most \(q\sqrt t\).
Jensen's inequality bounds the expectation of the remaining maximum
by \(\mathbb E\max_y\sum_k(f_y(v_k)-f_y(v'_k))\) for an independent
second sample. Independently exchange \(v_k,v'_k\) in each pair.
Splitting the two maxima bounds the last quantity by
\(2\,\mathbb E\max_y\sum_k\varepsilon_k|\langle v_k,y\rangle|\),
where the \(\varepsilon_k\) are independent uniform signs.

The absolute values inside that expectation can be removed for an
upper bound. Indeed, for arbitrary finite lists \(a_i,x_i\),
\[
 \max_i(a_i+|x_i|)+\max_j(a_j-|x_j|)
    \le \max_{i,j}(a_i+a_j+|x_i-x_j|)
    =\max_i(a_i+x_i)+\max_j(a_j-x_j).
\]
The equality uses interchange of \(i,j\). Apply the inequality
successively when averaging each sign \(\varepsilon_k\), holding
the other signs fixed. Finally
\(\max_y\sum_k\varepsilon_k\langle v_k,y\rangle
=\|\sum_k\varepsilon_k v_k\|_1\), whose expectation is at most
\(t\sqrt q\) by the coordinate second moments. This proves the bound.

The expected number of coincident pairs of sampled *indices* is
\(\binom q2/n=o(t)\). With probability tending to one there are at
least \(t\) distinct indices outside the first row, since dropping
repetitions costs at most the number of coincident pairs and one
further distinct index may be the first row. Markov's inequality on
the norm now supplies a sample with this property and norm
\(O(t^{3/2})\). Retain \(t\) distinct nonborder rows to obtain a
square patch of \(H\) with this norm bound.

The sums of the absolute row margins and of the absolute column
margins of the patch are both \(O(t^{3/2})\), by using a constant
sign test vector. Delete every row or column whose initial absolute
margin exceeds \(t/1000\). At most \(O(\sqrt t)\) labels on each axis
are deleted. In the remaining rectangle \(A\), of dimensions
\(h,w=t-O(\sqrt t)\), each absolute signed margin is at most
\(t/1000+O(\sqrt t)\le t/500\) for large \(t\). Its norm is still
\(O(t^{3/2})\), so the two sums of absolute margins have that
bound as well.

## Sampling rows and correcting the column sums

Write \(s_i\) for the signed row margins of \(A\) and \(b_j\) for
its signed column margins. Let
\(r_i=(w+s_i)/2\), \(c_j=(h+b_j)/2\) be their counts of plus signs.
Independently in each row \(i\), choose its \(r_i\) plus positions
uniformly among all subsets of size \(r_i\), and call the sign
rectangle \(Y\). Each \(r_i/w\) lies in \([0.49,0.51]\) for large \(t\).
The mean row has every entry \(s_i/w\), hence
\(\|\mathbb EY\|_{\infty\to1}=\sum_i|s_i|=O(t^{3/2})\).

For fixed test signs \(\alpha,y\), expose the \(r_i\) positions in
row \(i\) as successive draws without replacement. Revealing one
position changes the conditional expectation of the final signed test
sum by at most four. In fact the sum of the \(y_j\)'s in the selected
set changes by at most two when comparing two possible current draws:
couple the remaining draws by interchanging the two candidate positions.
Converting a plus-set sum to a signed row sum multiplies this by two.
There are at most \(hw\) draws. The martingale bounded-differences
inequality and a union bound over \(2^{h+w}\) tests therefore give
\(\|Y-\mathbb EY\|_{\infty\to1}\le C_1t^{3/2}\) with probability
tending to one, for an absolute \(C_1\).

Let \(N_j\) be the sampled number of plus signs in column \(j\).
Its mean is \(\bar c=\sum_i r_i/w\) and its variance is at most \(h/4\).
The signed-margin bounds imply
\[
 \max_j|\bar c-c_j|\le O(\sqrt t)+t/1000,\qquad
 \sum_j|\bar c-c_j|\le
       \tfrac12\Big(\sum_i|s_i|+\sum_j|b_j|\Big)=O(t^{3/2}).
\]
Independence across rows and Hoeffding's inequality consequently give
\(\max_j|N_j-c_j|\le t/100\) with probability tending to one.
Also \(\mathbb E\sum_j|N_j-c_j|=O(t^{3/2})\) by the variance bounds.

For each ordered pair \(j,k\) of distinct columns, row \(i\) has
signs \(+,-\) there with probability
\(r_i(w-r_i)/(w(w-1))>0.24\) for sufficiently large \(t\). A lower
tail bound across independent rows and a union bound show that every
such pair has at least \(h/8\) eligible rows with probability tending
to one. Combining the preceding events with Markov's inequality on
the sum of discrepancies gives, with probability at least one half
for large \(t\), all these bounds and \(\sum_j|N_j-c_j|\le C_2t^{3/2}\)
for an absolute \(C_2\).

In any such sample choose a surplus column \(j\) and a deficit column
\(k\), and change their signs \(+,-\) to \(-,+\) in one eligible row.
The column errors move monotonically to zero. At every step each
column has undergone at most its initial discrepancy, at most \(t/100\).
Thus at least \(h/8-2t/100>0\) of the originally eligible rows still
work on any selected pair. The procedure terminates after exactly
\(\frac12\sum_j|N_j-c_j|\) steps since the discrepancies sum to
zero. The resulting rectangle \(Z\) has all the margins of \(A\).
Each step changes two signs, increasing the distance from \(Y\) in
the displayed norm by at most four per step. It follows that
\(\|Z-A\|_{\infty\to1}\le Kt^{3/2}\) with an absolute \(K\).

## Counting the repaired rectangles

The row sampler is uniform on \(\prod_i\binom{w}{r_i}\) outcomes.
This product is at least \(\exp(c_1t^2)\), since the row proportions
stay in \([0.49,0.51]\) and \(h,w\sim t\). At least half are good
samples. Fix any deterministic choice of repairs. Each input yielding
a particular repaired rectangle differs from it in at most
\(C_2t^{3/2}\) entries. The number of inputs per output is at most
\(\sum_{k\le C_2t^{3/2}}\binom{hw}{k}
       \le\exp(O(t^{3/2}\log t))\).
There are therefore at least \(\exp(c_2t^2)\) distinct outputs for
all sufficiently large \(t\).

Use each of these rectangles in place of \(A\) in the original \(H\).
The normalized border and every full row and column sum are retained,
and \(\|X-H\|_{\infty\to1}=\|Z-A\|_{\infty\to1}\) since all other
entries of the difference vanish. Taking \(c_0\) small enough that
\(Kc_0^{3/2}<1/2\) proves the stated lower bound.

## A matching upper bound

Fix any sign square \(H\). At most \(\exp(Cn^{4/3})\) sign squares \(X\)
satisfy \(\|X-H\|_{\infty\to1}<n\), even with unrestricted margins.
Write \(d_i,e_j\) for the degrees of the support of \(F=X-H\) on
its row and column axes. For a uniform sign vector \(v\), the \(i\)th
entry of \(Fv\) is distributed as twice the sum of \(d_i\) independent
signs. A sum \(S\) of \(d\) signs has second moment \(d\) and fourth
moment at most \(3d^2\). Hölder's inequality gives
\(\mathbb E|S|\ge(\mathbb ES^2)^{3/2}/(\mathbb ES^4)^{1/2}
\ge\sqrt{d/3}\) for \(d>0\). Averaging the norm test and transposing gives
\[
       \sum_i\sqrt{d_i}\le Cn,\qquad \sum_j\sqrt{e_j}\le Cn.
       \tag{1}
\]

Fix the two degree sequences and put \(T=n^{1/3}\). The rows with
\(\sqrt{d_i}\le T\) together meet at most \(T\sum_i\sqrt{d_i}\)
entries of the support. The same estimate holds for the low-degree
columns. At most \(Cn/T\) rows and as many columns remain, so there
are \(k=O(n^{4/3})\) entries in the entire support.

Consider an auxiliary random mask with independent entries of probabilities
\[
           p_{ij}=\min\{1/2,\sqrt{d_i e_j}/T^2\}.
\]
Their sum is \(O(n^{4/3})\) by (1). For any particular mask with
the prescribed degrees, a missing entry contributes at most \(2p_{ij}\)
to its negative log probability. An occupied entry contributes at most
\(\log 2+\log_+(T/\sqrt{d_i})+\log_+(T/\sqrt{e_j})\), where
\(\log_+ x=\max(0,\log x)\). Summed over occupied entries, the
row term is at most \((T/e)\sum_i\sqrt{d_i}\), because
\(x\log_+(T/x)\le T/e\) for \(x>0\). The column term has the same
bound. Each compatible mask thus has probability at least
\(\exp(-C'n^{4/3})\), and there are at most \(\exp(C'n^{4/3})\)
of them. There are at most \((n+1)^{2n}\) degree profiles. For a
fixed sign square \(H\) each mask determines \(X\), proving the claim.

## What the volume says about a random fixed-margin draw

Let \(X\) be uniform over normalized sign squares of order \(n=4m\)
with every nonborder row and column sum zero. Write \(q_n=\Pr(X
\text{ is Hadamard})\), and let \(b_n(a)\) be the probability that
\(\|X-H\|_{\infty\to1}<an\) for some normalized Hadamard matrix \(H\).
The open balls of radius \(n\) are disjoint by the
[distance bound](hadamard_decoding_radius.md#recovery-under-a-bound-on-signed-bilinear-sums).
Summing their sizes gives absolute constants \(c,C>0\) such that for
every sufficiently large multiple of four,
\[
       e^{c n^{4/3}}q_n\ \le\ b_n(1/2)\ \le\ b_n(1)\
            \le\ e^{C n^{4/3}}q_n .
\]
This includes the possibility \(q_n=0\).

Under this uniform law even \(b_n(1)\) is exponentially small in
\(n^2\). The orthogonal complement of \(j\) mutually orthogonal rows
has dimension \(n-j\). Projection to suitable \(n-j\) coordinates
is injective on it, so it contains at most \(2^{n-j}\) sign words.
This bounds the number of labelled Hadamard matrices by \(2^{n(n+1)/2}\).

For the denominator, put \(v=n-1\) and \(r=(v-1)/2\). The binary
cores have all margins \(r\). There are \(\binom vr^v\) matrices with
these row margins and at most \((v+1)^v\) possible column profiles.
The balanced profile has the largest count. Indeed, fix the entries
outside two columns whose counts differ by at least two. Each row
then requires zero, one or two further ones. The rows requiring one
give a binomial coefficient for the number of allocations, which
increases weakly when the column counts move one unit towards
equality. Sum over the fixed entries and repeat until all counts
equal \(r\). Since \(\binom vr\ge2^v/(v+1)\), the fixed-margin space
has size at least \(2^{v^2}/(v+1)^{2v}\). Combining the estimates gives
\[
 b_n(1)\le\exp\!\left(-\tfrac{\log 2}{2}n^2+O(n^{4/3})\right).
\]
This counts the guaranteed recovery region. The decoder can also
succeed on inputs outside it.

For the [simultaneous repair](simultaneous_margin_transport.md),
one can rule out entry into this region along the constructed path.
Write \(M\) for the order of its original Hadamard block and
\(s=n-M\asymp n^{13/25}\) for the added width. In any Hadamard matrix of
order \(n\), choose the \(t=\lfloor M/2\rfloor\) original row labels
with the fewest changes inside that block. Their number \(k_t\) of
changed entries satisfies \(16M k_t\ge s(t-s)^2\) by the
[projection inequality](cropped_core.md#how-many-core-entries-must-change-to-obtain-few-failed-pairs).
Hence at least \(M-t\) rows each require \(\Omega(s)\) changes.
The repair path touches only \(O(s)\) original rows. On the remaining
rows the same comparison holds. The random-sign test preceding
(1) gives distance \(\Omega(M\sqrt{s})\) from every Hadamard
matrix of order \(n\), throughout the repair. For these parameters
this is \(\Omega(n^{63/50})\).
