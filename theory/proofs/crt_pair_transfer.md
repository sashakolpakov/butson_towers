# Transferring a pair bound from a dyadic multiple to all admissible orders

For every sufficiently large \(n\in4\mathbb N\) there is a symmetric
sign square whose row and column failure probabilities satisfy
\[
 p_r=p_c=O\!\left(
 \frac{(\log n)^{5/2}(\log\log n)^2}
      {n\sqrt{\log\log\log n}}\right).
 \tag{1}
\]
A failure is a nonzero inner product between two uniform distinct labels.
For \(n\equiv4\pmod8\), both constructions below attain the order of
magnitude in (1). The first duplicates the core and has rank at most
\(n/2+O(n\sqrt{\log\log\log n}/((\log n)^{5/2}(\log\log n)^2))\).
The second reserves one orthogonal word per row type and has rank
\(n-o(n)\) at every sufficiently large multiple of four.
When \(64\nmid n\), its core cannot be kept in any orthogonal
completion, even over the reals. Multiplying rows within individual
copies by signs still forces exceptional pairs to fail when the
exceptional part is present. Changing the coordinate partitions to
intervals can reduce these exceptional pairs, but the cross Grams
then change as well.
[Completion criterion](crt_core_completion.md) ·
[Copywise signs](crt_exceptional_gauges.md) ·
[Interval partitions](crt_interval_fibres.md)

The transfer works with any fixed power of two \(D\ge4\) and any
sign square \(A\) at the smaller order specified below. We use \(D=64\)
and the [private-rectangle construction](crt_private_rectangles.md)
to obtain (1). For axis \(j\), write \(d_j(A)\) for the mean number of
*other* labels with nonzero inner product. At order \(n\) the corresponding
probability is \(d_j/(n-1)\).

## Choosing the core order

Set \(N=n/4,\ x=\log N,\ y=\log x\) and
\[
 T_0=\frac{x^{5/2}y^2}{\sqrt{\log y}} .
\]
Use the fourth powers \(h_1,\ldots,h_s\) of the odd primes up to
\(4y\), omitting five, with \(h_1=3^4\). Write \(F=\prod_j h_j\)
and \(U=\sum_j h_j\). Start with \(F\), multiply by fourth powers of
successive primes above \(4y\) as long as their product stays at most
\(N/T_0\), then by the largest power \(5^{4b}\) that fits. Include
this last factor only when \(b>0\). Call the additional sizes
\(p_1,\ldots,p_k\), let \(P=\prod_i p_i\), \(L=PF\), and \(R=N/L\).
They support the [compatible Hadamard kernels on subproducts](crt_pair_probability.md).
All factor sizes are odd and pairwise coprime. The product \(L\)
depends on \(N\), independently of the core matrix.

The tuning factor makes \(T_0\le R<5^4T_0\). The prime number theorem
gives \(s=O(y/\log y)\), \(F=x^{16+o(1)}\), and
\(U\asymp y^5/\log y\). The last ordinary primary prime is asymptotic
to \(x/4\), since \(4\sum_{\ell\le z,\ \ell\ {\rm prime}}\log\ell\sim4z\)
and the logarithms of the tuning factor, \(R\) and omitted small
factors are \(o(x)\). Equivalently one can first bound the stopping
point between two fixed multiples of \(x\), after which the next
prime and the tuning factor contribute only \(O(\log x)\) to this
comparison. Consequently \(k\asymp x/y\), \(\max_i p_i=O(x^4)\),
and \(\sum_i p_i\asymp x^5/y\). In the last estimate the primes
between half the final ordinary prime and that prime give the lower
bound. In particular \(F\ge\max_i p_i\) eventually. Put
\[
              Q=1+U+U\sum_i p_i .
\]
Then \(Q\asymp T_0^2\), and \(kU=o(R)\).

Since \(L\) is odd, there is a unique \(0\le e<D/2\) for which
\(N-eL\equiv0\pmod{D/2}\). The integer
\[
           r=(n-4Le)/2=2(N-eL)
\]
is divisible by \(D\) and is asymptotic to \(n/2\). The exceptional
part has \(4Le\) labels. When \(e=0\) it is empty.

## A second index for the \(r\) core rows and columns

Let \(m=r/4=(N-eL)/2\). The full spatial group \(G\) has \(4L\)
positions including a Klein coordinate. We use a full type \(0\), a
type \(j\) omitting the auxiliary group of size \(h_j\), and a type
\((i,j)\) omitting the groups of sizes \(p_i\) and \(h_j\).
For type \(\alpha\), write \(d_\alpha\) for the product of its omitted
sizes and \(G_\alpha\) for the group on its retained coordinates.
One copy of the type has \(4L/d_\alpha\) positions, and
\(\sum_\alpha d_\alpha=Q\).

Here are positive multiplicities \(b_\alpha\) with
\[
 m=\sum_\alpha b_\alpha L/d_\alpha,\qquad
 b_0\sim R/2,\qquad B:=\sum_\alpha b_\alpha=O(R+kU)=O(R).     \tag{2}
\]
For each \(i\) choose \(M_i\in[2sF,2sF+p_i)\) with
\((P/p_i)M_i\equiv m\pmod{p_i}\). Choose \(1\le b_{ij}\le h_j\)
with \(b_{ij}F/h_j\equiv M_i\pmod{h_j}\). The difference
\(M_i-\sum_j b_{ij}F/h_j\) is a nonnegative multiple of \(F\) because
the sum is at most \(sF\), and the congruences hold for every
auxiliary factor. Add \(h_1\) times the quotient to \(b_{i1}\).
Since \(M_i\le(2s+1)F\) and \(h_1\) is fixed,
\[
       \sum_j b_{ij}F/h_j=M_i,\qquad \sum_j b_{ij}=O(U).
\]
The cost \(C=\sum_i (P/p_i)M_i\) is at most \((2s+1)kL=o(RL)\),
and \(P\mid m-C\). Set \(M'=(m-C)/P\). Choose \(1\le b_j\le h_j\)
with \(b_j F/h_j\equiv M'\pmod{h_j}\). Their cost is at most \(sF\).
The unspent \((M'-\sum_j b_j F/h_j)/F\) is the integer \(b_0\).
It equals \((R-e)/2-O(ks+s)\sim R/2\), so it is positive for all
sufficiently large \(n\). This proves (2). Assign these \(r\) secondary
labels to the rows and columns of \(A\) in any bijection.

## The block matrix and the upper bound

Write \(H\) for the symmetric Hadamard matrix on \(G\) and \(H_\alpha\)
for the one on \(G_\alpha\). The \(4Le\) exceptional indices are \(e\)
copies of \(G\). Define the \(r\)-by-\(4Le\) sign matrix \(Z\) by
\[
 Z_{(\alpha,c,u),(\ell,v)}= H_\alpha(u,v|_{G_\alpha}).
\]
Both copy indices are ignored in this formula. Put \(E=J_e\otimes H\),
where \(J_e\) is all ones, and form
\[
 X=\begin{pmatrix}
          A&A&Z\\
          A&A&-Z\\
          Z^{\mathsf T}&-Z^{\mathsf T}&E
    \end{pmatrix}.                                              \tag{3}
\]
This is an ordinary sign square of order \(n\). Symmetric \(A\) gives
symmetric \(X\).

For either axis \(j\), the construction satisfies
\[
 d_j(X)\ \le\ 1+2d_j(A)+\frac{e^2Q}{R}+\frac{(2B+e)^2}{R}.   \tag{4}
\]
To see this on the row axis, the regular-regular blocks of the Gram
matrix are \(2AA^{\mathsf T}\pm ZZ^{\mathsf T}\). The regular-exceptional
blocks are \(\pm ZE^{\mathsf T}\), since the two products involving
\(A\) cancel. The exceptional-exceptional block is
\(2Z^{\mathsf T}Z+EE^{\mathsf T}\). The column calculation replaces
\(AA^{\mathsf T}\) by \(A^{\mathsf T}A\) and uses the symmetry of \(E\). Each regular label has at most \(2d_j(A)+1\)
partners due to the core term on average over such labels, counting two
copies of each failed core partner and its own other copy. Its share of the
overall mean is at most this quantity.

For \(ZZ^{\mathsf T}\), two secondary spatial labels must agree on every
coordinate retained by both, including the Klein coordinate. Indeed,
summing out a coordinate occurring only in one kernel replaces that
kernel by a positive scalar times the one on the smaller group.
The remaining inner product is zero at unequal positions. The same
agreement test applies to \(ZE^{\mathsf T}\) and \(EE^{\mathsf T}\).
For any two chosen copies there are at most \(4L\) ordered pairs of
positions passing this test. Their shared-group size is
\(4L/d_{\rm union}\), where \(d_{\rm union}\) is the product over
the union of the omissions, so the count is
\(4L d_{\rm union}/(d_\alpha d_\gamma)\le4L\).
There are \(2B+e\) copies including the regular twins. Dividing the
resulting pair count by \(n=4LR\) gives the last term in (4).

For \(Z^{\mathsf T}Z\) two exceptional labels can contribute through
a secondary type \(\alpha\) only when their projections to
\(G_\alpha\) agree. Once one exceptional label is fixed there are
at most \(e\sum_\alpha d_\alpha=eQ\) such partners. The exceptional
labels constitute a proportion \(e/R\) of the square, giving the
remaining term in (4).

Choose \(D=64\) and take the symmetric regular core with
\(d_j(A)=O((\log r)^2(\log\log r)^8)\) from the
[private-rectangle theorem](crt_private_rectangles.md).
This is \(o(T_0)\) since \(r\sim n/2\). As \(e\) is bounded,
\(Q\asymp T_0^2\), \(B=O(R)\), and \(R\asymp T_0\), (4) gives
\(d_j(X)=O(T_0)\). Division by \(n-1\) proves (1).

## Forced partners when the order is four modulo eight

At such an order \(N\) is odd, and the congruence defining \(e\)
makes \(e\) odd and positive. Fix a regular index whose secondary
type is full, including its copy, position and choice of twin.
For any *different* secondary full copy choose its core label at
the same position. The two choices of target twin give inner products
\[
                  2(AA^{\mathsf T})_{uv}+4Le,\qquad
                  2(AA^{\mathsf T})_{uv}-4Le
\]
on the row axis, with \(A^{\mathsf T}A\) on the column axis.
Their difference is nonzero. Every such original label has at
least \(b_0-1\) failed partners. These rows have proportion
\(2b_0/R\to1\), so their contribution to the mean is \(\Omega(R)\).

For exceptional rows there is also a lower bound of order \(e^2Q/R\).
Hold the Klein label fixed and change exactly one primary and one
auxiliary coordinate. The regular secondary type omitting those two
coordinates is populated, so its two restrictions in \(Z\) are
identical. Every other type contributes either zero or a positive
diagonal Gram entry on its projected group. The \(EE^{\mathsf T}\)
term vanishes at the two distinct positions. Thus each exceptional
row has at least
\[
             e\Big(\sum_i(p_i-1)\Big)\Big(\sum_j(h_j-1)\Big)
                       \asymp eQ
\]
failed partners of this form. The fraction of exceptional rows is
\(e/R\), and the column calculation is identical. These lower bounds
hold for any core \(A\) in (3).

Finally, every \((v,-v,0)\) with \(Z^{\mathsf T}v=0\) belongs to the
kernel of \(X\). This gives
\(\operatorname{rank}X\le n-(r-4Le)=n/2+6Le\).
Together with \(e=O(1)\) and \(L\asymp n/T_0\) it gives the rank
estimate above.

## Reserving one word and retaining \(n-o(n)\) independent rows

For every sufficiently large \(4\mid n\) there is also a symmetric
sign square of rank \(n-o(n)\) satisfying (1). Its mean number of
failed partners is again \(\Theta(T_0)\) when \(n\equiv4\bmod8\).
The rank upper bound for the duplicate rows in (3) concerns that
first construction. Here the regular rows occupy one principal block
of side \(n_R\sim n\).

Use the exceptional spatial product \(L\) already chosen at scale
\(T_0\). Choose \(0\le e<16\) by \(N-eL\equiv0\bmod16\). Then
\[
               n_R=n-4Le=4(N-eL)\equiv0\pmod{64}.
\]
Construct the [high-rank regular square](crt_private_rectangles.md#keeping-n-on-independent-rows)
at the actual order \(n_R\), with its own spatial product. Make one
change in the number of types. If that product has \(k_R\) coordinate
factors, take \(q\) the smallest power of two at least \(k_R+1\)
and use \(q-1\) types. Duplicate at most one type per coordinate
to reach this number. Thus the two tag lengths \(T_A=q\) and
\(T_B=p+1\sim q\) each have an extra Hadamard row, in addition
to the \(q-1\) rows used in the regular square. Write \(v_i\) for
this extra row at type \(i\); it is orthogonal to all the regular
words in that bank. The two tag lengths still occur on \(\asymp q\)
types each. The width proof is unchanged, using \(q-1\) terms when
forming \(\sum_i T_i\). In the rank sum there are now \(q-1\)
active directions per type, and \((q-1)/T_i\to1\) uniformly.
Consequently the regular square \(A\) has rank \(n_R-o(n_R)\)
and mean failed degree \(O(x^2y^8)=o(T_0)\).

A regular label has the form \((i,s,u,z)\), where the tag position \(s\) has \(T_i\)
choices and \((u,z)\) specifies the private copy and spatial position.
Give \((i,u,z)\) a second label, constant over its tag positions.
Make two separate assignments, one for each value
\(t\in\{T_A,T_B\}\). If \(h_t\) is the number of labels before
tag positions in this pool are counted, then
\[
             h_t=\sum_{i:T_i=t} b_i|G_i|,\qquad
             4\mid h_t,\qquad h_t\asymp n/q .
\]
Indeed \(|G_i|=4L_R/d(i)\), where \(L_R\) is the regular spatial
product, and \(b_i/d(i)=g+O(1)\) uniformly with \(g\to\infty\).
Both pools contain \(\asymp q\) of these comparable terms, while
\(\sum_t t h_t=n_R\) and \(t\asymp q\). Also \(q\asymp x/y\).

Use (2)'s secondary decomposition with the same exceptional product
\(L\) in both pools, taking \(m=h_t/4\) separately in its residue
equations. Here \(h_t/(4L)\asymp R/q\gg ks+s\), so the costs before
the final full type still leave a positive integer. Every double
omission is populated in each pool. Writing \(b_{t,\alpha}\) for
the new multiplicities and \(B_t=\sum_\alpha b_{t,\alpha}\), we get
\[
 h_t=\sum_\alpha b_{t,\alpha}\,4L/d_\alpha,\qquad
 B_t=O(R/q+kU+U),\qquad
       \sum_t t B_t=O(R).
\]
For the last bound, \(q kU=O(x^2 y^3/\log y)=o(T_0)\). Match
the secondary labels bijectively to \((i,u,z)\) in their own pool.
Each secondary copy thus appears with a constant physical
multiplicity \(t\) at every one of its spatial positions.

For a regular label of type \(i\) with secondary spatial position
\(a\) of type \(\alpha\), put the sign
\(v_i(s)H_\alpha(a,b|_{G_\alpha})\) in every exceptional copy
at position \(b\). Fill the transpose by symmetry and use
\(J_e\otimes H\) on exceptional rows and columns. In a regular
column block of type \(j\), a regular row of type \(i\) uses
the word \(w_{ji}\), while an exceptional row uses \(v_j\).
The other factors are constant over the column tag, so these two
rows have zero inner product on that block.

For two exceptional rows, each secondary copy in the regular columns
contributes \(t\) times its spatial inner product, since
\(v_i(s)^2=1\) and the pool has fixed \(t\). The same projected
agreement test as in (4) gives mean degree at most \(e^2Q/R\)
from these pairs. Through exceptional columns the reserved signs
are overall row signs. The common-coordinate count for at most
\(\sum_t tB_t+e\) physical copies gives mean degree at most
\((\sum_t tB_t+e)^2/R\). Together with the regular degree these
bounds give \(O(T_0)\), including when \(e=0\). The principal
submatrix \(A\) already has rank \(n-o(n)\), so the full square does
as well.

At \(n\equiv4\bmod8\) we have \(e\ge1\). For each exceptional row,
change exactly one primary and one auxiliary coordinate of its
position, with any target exceptional copy. A populated secondary
type omits precisely these coordinates. Its spatial contribution
is strictly positive, every other regular contribution is
nonnegative, and the exceptional-column contribution vanishes.
Thus the exceptional-exceptional pairs alone contribute
\(\Omega(e^2Q/R)=\Omega(T_0)\) to the overall mean degree. They
account for a positive proportion of the failed ordered pairs,
independently of the regular core's Gram entries. This proves the
matching order in (1) for the high-rank construction as well.
