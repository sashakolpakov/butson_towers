# Extra rows at a near-square-root panel gap

**Theorem.** Fix \(0<\gamma\le1/10\). For every sufficiently large \(X\),
at least \(c_\gamma X\) odd indices \(m\in[X,2X]\) have the following
property. At width \(N=2m=a+b\) one can join **all** \(a\) rows of one
quaternary Hadamard matrix to \(a\) rows of a second, with
\(X^{1/2+\gamma}\le b-a\le2X^{1/2+\gamma}\). This fixed frame has
\((\log X)^{1-o(1)}\) additional row positions. Each has at least
\(\exp(c_\gamma X^{7\gamma/5}\log X)\) distinct labeled candidates,
and every choice of one candidate at each position gives orthogonal
rows. Cohn's doubling gives twice as many orthogonal sign rows at
order \(4m\).

At \(\gamma=1/40\) the gap has the same scale as the guaranteed
every-width near-half construction. The theorem also allows any
smaller fixed positive \(\gamma\). Its coverage is a positive
proportion in each dyadic interval and its enlarged height is below
\(N/2\). The native tail in this construction can have both real
and imaginary entries. A separate theorem with a real native tail
covers every sufficiently large odd index at a wider gap.
[Every-width frame](quaternary_sources_at_odd_indices.md#orthogonal-source-rows-at-every-prescribed-odd-index)
· [Real-tail extensions](real_tail_conference_extensions.md)

## Choosing panel widths for many indices

Take a power of two \(Q\ge8\), \(Q=(\log X)^{o(1)}\), for which all
multiples of \(Q\) through \(8X\) are real Hadamard orders. The same
\(Q\) works on the whole interval. Put
\[
 D=X^{1/2+\gamma},\quad
 \alpha_1=1/2-4\gamma/5,\quad \alpha_2=1/2-2\gamma/5,\quad
 R=\left\lfloor\frac{\gamma\log_2 X}{8Q}\right\rfloor .
\]
Fix any odd \(1\le k<Q\), and set \(M=kR,\ G=2^{M-1}\le X^{\gamma/8}\).
Let \(u=Qt\) with \(t\) prime and \(X^{\alpha_1}\le u\le X^{\alpha_2}\).
We seek primes \(p\in[5X/4,3X/2]\) in the class \(2k-1\bmod 2u\).
This class is reduced since \(t>2Q\). For each such \(p,u\), take
every multiple \(h\) of \(2GQ\) for which \(D\le uh-(p+1)\le2D\).
Then
\[
 a=p+1,\quad b=uh,\quad d=b-a,\quad
 m=(a+b)/2\in[X,2X],\qquad m\equiv k\pmod u .
\]
In particular \(m\) is odd and \(p\equiv1\bmod4\). Write
\(L_u=D/(2uGQ)\); the number of choices of \(h\) is \(L_u+O(1)\),
with \(L_u\gg X^\gamma\) uniformly for large \(X\).
[Uniform dyadic order bound](friable_packet_orders.md#exact-orders-for-every-odd-part)

Let \(n_{m,u}\) count these representations for fixed \(k\).
Mertens' estimate for reciprocals of primes gives
\(\sum_u 1/u\asymp_\gamma1/Q\): the sum over \(t\) tends to
\(\log(\alpha_2/\alpha_1)>0\) before division by \(Q\).
The same bound holds with \(1/\varphi(2u)\), since
\(\varphi(2Qt)=Q(t-1)\). Bombieri–Vinogradov applied at both
endpoints of the long interval therefore gives
\[
       \sum_{m,u}\frac{n_{m,u}}{L_u}
                    \gg_\gamma\frac{X}{Q\log X}.                 \tag{1}
\]
Indeed \(2u\le2X^{\alpha_2}\) is below
\(\sqrt X/(\log X)^B\) for every fixed \(B\) at large \(X\).
The summed prime-count error \(O(X/(\log X)^3)\) is smaller than
the main term, uniformly in \(k\). The long interval here allows an
average over \(u\); we do not need a prime estimate for a particular
large modulus in a short interval. [Bombieri, *On the large sieve*](https://doi.org/10.1112/S0025579300005313)
· [Prime-count formulation of Bombieri–Vinogradov](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0010437X2500747X#page=3)

To count distinct indices we also need
\[
       \sum_{m,u}\left(\frac{n_{m,u}}{L_u}\right)^2
                    \ll_\gamma\frac{X}{Q(\log X)^2}.             \tag{2}
\]
For fixed \(u,m\), two different primes in its representations differ
by \(2uGQ\ell\) for an integer \(1\le\ell\ll L_u\), after ordering
the pair. For given \(u,p,\ell\) there are \(O(L_u)\) possible
centres \(m\) from the allowed interval for \(h\). The same bound
holds for each diagonal pair \(p=p'\). Put \(Y=X/u\).
The number of primes \(p,p+2uGQ\ell\) in question is at most
\[
 \ll \frac{Y}{(\log X)^2}\,
             S(\ell),\qquad
 S(\ell)=\prod_{r\mid\ell,\ r>2\ {\rm prime}}\!
                         \left(1+\frac1{r-2}\right).              \tag{3}
\]

Here are the local factors and an explicit uniform sieve bound for (3).
Write \(p=2k-1+2uw\); the interval for \(w\) has length \(O(Y)\).
For a prime \(r\), the forbidden residues making one of the two
linear forms divisible by \(r\) number zero at \(r=2,t\);
otherwise they number one at \(r\mid\ell\) and two elsewhere.
Apply the arithmetic large sieve with \(z=Y^{1/4}\). Its bound is
\(O((Y+z^2)/J)\), with
\(J=\sum_{q\le z}\mu(q)^2\prod_{r\mid q}\nu(r)/(r-\nu(r))\)
for these forbidden counts \(\nu(r)\). Both primes sought exceed
\(z\). To bound \(J\) below, form the full Euler product over
\(r\le y=z^{1/8}\). Under its normalized weights a squarefree \(q\)
has mean \(\log q=\sum_{r\le y}\nu(r)\log(r)/r\le2\log y+O(1)\);
thus more than half its mass has \(q\le z\). The product equals
\(\prod_{r\le y}(1-\nu(r)/r)^{-1}\). With two forbidden residues
at every odd prime it is \(\asymp(\log y)^2\) by Mertens' theorem.
Each divisor \(r>2\) of \(\ell\) costs a factor
\((r-1)/(r-2)\); omitting \(t\) costs at most an absolute constant.
As \(\log y\asymp\log X\), this proves (3).
[Montgomery, *The analytic principle of the large sieve*](https://doi.org/10.1090/S0002-9904-1978-14497-8)
· [Arithmetic large sieve, Theorem 45](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)

Expanding the product shows \(\sum_{\ell\le L} S(\ell)\ll L\):
the divisor sum after averaging is bounded by the convergent product
\(\prod_{r>2}(1+1/(r(r-2)))\). For the diagonal pairs even the
trivial \(O(Y)\) bound suffices. It follows that
\(\sum_m n_{m,u}^2\ll L_uY+L_u^2Y/(\log X)^2
\ll L_u^2Y/(\log X)^2\). Summing proves (2).

Cauchy–Schwarz in (1) and (2) gives \(\gg_\gamma X/Q\) represented
pairs \((m,u)\). For fixed \(m\) there are at most two eligible
\(u\), because \(t\mid(m-k)/Q\) and \(t>X^{1/3+\epsilon}\)
for some \(\epsilon>0\). Three distinct such primes have product
greater than \(2X\). Thus \(\gg_\gamma X/Q\) distinct indices are
represented for this \(k\). All constants are uniform in \(k\);
the \(Q/2\) odd residue classes modulo \(Q\) are disjoint. Summing
proves the lower bound \(c_\gamma X\).

## Constructing and checking the additional rows

Take \(A=C+iI_a\) from the symmetric Paley conference matrix.
Assign each of \(R\) pivots \(k\) private marker columns of \(A\).
Choose the \(M=kR\) distinct markers so that among the rows real on
them no sign pattern, counted up to overall sign, appears more than
\(a/G+O(\sqrt a)\) times. On independent uniform columns the chance
that two distinct rows are both real and agree up to sign throughout
is at most \(1/G\): away from their two diagonal positions their
products are equally split between signs. Counting collisions gives
expected sum of squared deviations about \(a/G\) at most
\(a+2aM/G=O(a)\), since at most \(M\) rows are omitted. Markov's
inequality and the \(O(M^2/a)\) probability of repeated columns give
the choice. Take the pivots outside the \(M\) diagonal exceptions.

Set \(v=h/G\). Choose real Hadamard matrices \(H_u,H_v\) and the
Walsh matrix \(W_G\). These orders are available because \(Q\mid u,v\).
Use the donor
\[
 B_{(\alpha,\beta,\lambda),(\xi,j,z)}
       =H_u(\alpha,\xi) W_G(\beta,j)
           H_v(\lambda,z)\,\omega_\lambda(j),
 \qquad \omega_\lambda(j)\in\{1,i,-1,-i\}.
\]
Different \(\lambda\) rows are perpendicular by summing over \(z\);
at equal \(\lambda\) the common twists cancel. At fixed \(\xi,z\)
choose the Walsh marker columns \(j=0,e_1,\ldots,e_{M-1}\),
paired with the markers in \(A\). We need \(B_i=A_i\) there on
pivot \(i\)'s own markers and \(B_r=-iA_r\) on those markers
for every other native row \(r\).

Give each pivot a private \(\alpha\), and give all \(R\) pivots
and \(M\) exceptional rows distinct private \(\lambda\)'s. Their
twists can prescribe every marker independently. Use an ordinary
\(\alpha\) at each exceptional row. On the remaining \(\lambda\)'s
leave all twists one. Varying \(\beta\) supplies each ordinary sign
pattern exactly once per \((\alpha,\lambda)\) up to row phase.
Its supply is at least
\[
 (u-R)(v-M-R)\ \ge\ \frac{a+d-Rh-uG(M+R)}G .
\]
This exceeds \(a/G+O(\sqrt a)\). Indeed
\(h=O(X^{1/2+4\gamma/5})\), \(G\le X^{\gamma/8}\),
\(u\le X^{1/2-2\gamma/5}\), \(M+R=O(\log X)\) and
\(d\ge X^{1/2+\gamma}\). The same bounds ensure \(v>M+R\) and
\(u>R\). Match within each class and rephase each retained donor row.

Keep the fixed rows \([A_r,-B_r]\). At each pivot choose its own
union \(S_i\) of \(u\)-fibres (varying \(\xi\)) of size \(s=d/2+k\),
including all \(M\) marker fibres. This is possible since
\(s=b-m+k\equiv0\bmod u\), \(s/u\gg X^{7\gamma/5}\), and \(s<b\).
Multiply the head by \(i\) at its own markers. In its tail use the
row \(B_i\) with multiplier \(+1\) outside \(S_i\), \(-1\) inside
and \(i\) at its own markers. A complete fibre has zero inner product
between a pivot and every other retained row because the pivot has
a private \(\alpha\). At its own old row the head and unsigned-tail
scores agree by \(a+k(i-1)=b-2s+k(i+1)\). For every other old row
the marker contribution agrees because \((i+1)i=i-1\).
For two added rows the symmetric difference of their masks consists
of whole fibres, with zero total contribution. At the first row's
markers the combined change has coefficient
\((i-1)+(-i-1)i=0\), and at the other's markers it is the conjugate.
These checks establish every required orthogonality.

There are \(\binom{h-M}{s/u-M}\) choices at each position. Their
logarithm is \(\gg_\gamma X^{7\gamma/5}\log X\), since
\(s/u\gg X^{7\gamma/5}\) and \(b/s\gg X^{1/2-\gamma}\).
Different masks change actual entries outside the markers and every
combination works on the same fixed frame. Finally \(a+R=m-d/2+R<m\).
[Quarter-turn row identities and the finite width-2078 example](quaternary_quarter_turn_extensions.md#an-exact-finite-check)

The finite replay uses \(u=24=8\cdot3,\ p=53,\ G=32,\ v=16,\ k=3\).
Here \(a=54,\ b=12\,288,\ m=6\,171\equiv3\bmod24\).
For two pivots with two choices of mask each, the integer Gram is
\(12\,342 I_{56}\) in all four cases. The non-dyadic fibre donor is
the tensor product of an order-two Walsh matrix and the real order-12
Paley matrix. This checks the row recipe. The density and narrow gap
are conclusions of the counting proof above. A different construction
can give greater total height on a density-one set of widths.
[Exact replay](../tests/test_narrow_quaternary_frame_extensions.py)
· [Near-full quaternary frames on a density-one set](quaternary_scalar_group_frames.md)
