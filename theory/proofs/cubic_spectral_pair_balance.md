# Exact orthogonal pairs and spectral bounds on one sign square

Put \(\gamma=1/1000\). At every sufficiently large multiple of four
\(n\) there is an invertible sign matrix \(X\) of order \(n\) such that
\[
\begin{split}
 \operatorname{rank}(XX^{\mathsf T}-nI)&=O(n^{2/3+\gamma}),\\
 \|X\|_{\rm op}&\le(1+O(n^{-\gamma/2}))\sqrt n,\\
 \|XX^{\mathsf T}-nI\|_F^2&=O(n^{8/3-\gamma}).
\end{split}
\]
At most \(O(n^{21/32})\) singular values lie outside relative error
\(O(n^{-\gamma/2})\) of \(\sqrt n\). The proof identifies the same
number of small directions, on which the singular values are only
\(O(n^{-\gamma/2}\sqrt n)\).
On both axes every two native physical rows or columns with different
conference labels are exactly orthogonal. In the entire square the
proportion of nonorthogonal distinct pairs is \(O(n^{-1/3+\gamma})\)
on each axis. This construction keeps exact physical pairs; a
[different choice of signs](cubic_full_spectrum.md) gives control of
the smallest singular value.

## Widths

Write \(x=n^{1/3}\). Take the least power of four \(v\ge n^\gamma\)
and the least power of two \(K\ge64xv\), and put \(K_0=K/v\).
The [one-sided two-prime estimate](reciprocal_paley_product_tuning.md#a-one-sided-shrinking-window)
applies at these widths. Here are the changes to its bounds. The prime
scale \(P=(vn/K)^{1/4}\) is comparable to \(n^{1/6}\), and for the
dyadic grid \(Q\) we now have \(vQ=P^{6\gamma+o(1)}\). In the
differencing estimate the lower bound on the second derivative becomes
\(hP^{-3/2-6\gamma-o(1)}\). Its averaged inverse-square-root term is
\(P^{-17/48+3\gamma+o(1)}\), still smaller than \(P^{-197/672}\).
The original upper derivative bound is valid. The normalized Fourier
saving \(197/2688\) exceeds \(1/16+6\gamma\), the exponent of the
reciprocal target interval. The Fejér tail also remains negligible
since \(1/7>2(1/16+6\gamma)\). This proves occurrence of the required
one-sided interval with the same prime window \(\eta=P^{-1/16}\).

Thus the lemma supplies \(m=(p+1)(r+1)\asymp x\), a symmetric
Hadamard order \(t\asymp x/v\), and
\[
\begin{gathered}
 g=mK,\quad T=t-1,\quad
 n=t((m-1)K+u)+4b=Tg+\ell,\quad d=g-\ell=tmK-n,\\
 d_0=g/v\asymp x^2,\quad 0<s=d-d_0=O(x^2n^{-1/96}),\qquad
 vt/m=1+O(n^{-1/96}),\\
 0\le u/K=O(n^{-1/96}),\qquad 0\le b<t/2 .
\end{gathered}
\]
In particular \(\ell\) is divisible by four,
\(K_0\asymp x\), and \((1+u+b)/K_0=O(1/v)\).

## Signing the native blocks

Use the [two-weight design](dyadic_two_weight_seed.md) at order \(K_0\)
with coefficients \(P_0,Q_0\) of weights \(u,b\), and its symmetric
Hadamard matrix \(H_0\). The size bound \(K_0\ge32\max(1,u,b)\)
holds eventually. Its explicit complementary signing gives a full
sign matrix \(M_0\), agreeing with both coefficients on their supports
and amicable with \(H_0\) on both axes. There is also a Hadamard
matrix \(G_0\) of order \(K_0\) such that
\[
                     \|M_0-G_0\|\ll\sqrt{1+u+b}.                   \tag{1}
\]
Indeed at an unused dyadic slot the full auxiliary sign matrix is the
fixed Hadamard matrix \(E\) of order 16. Use this same \(E\) at every
slot to obtain \(G_0=(\sum_i T_i)\otimes E\) in the notation of the
two-weight proof. The disjoint outer matrices have pairwise vanishing
mixed Gram sums, so \(G_0\) is Hadamard. At occupied slots the
operator norm of the difference of the two auxiliary matrices is at most 20,
using their fixed order. The largest occupied outer weight is at most
\(\max(u,b)\). Summing square roots of the dyadic weights gives (1).

At order \(v=4^a\) use the symmetric regular Hadamard matrix \(H_v\)
with entries \((-1)^{q(i+j)}\) on \(\mathbb F_2^{2a}\), where
\(q(y)=\sum_{h=1}^a y_{2h-1}y_{2h}\). The character sum of its
nondegenerate polarization gives row orthogonality. All row and
column sums equal \(2^a\), so \(H_v\) commutes with the all-ones
matrix \(J_v\). Put
\[
 P=P_0\otimes I_v,\quad Q'=Q_0\otimes I_v,\quad
 H_K=H_0\otimes H_v,\quad M=M_0\otimes J_v,\quad D=M-P-Q'.
\]
The full sign matrix \(M\) agrees with \(P,Q'\) on their respective
supports. Thus \(D\) signs precisely the remaining positions. Each of
\(P,Q',D\) is amicable with \(H_K\) on both axes.

Take the [original cubic native square](exact_bulk_cubic_balance.md#the-two-gram-matrices)
with \(U=C_m\otimes H_K+I_m\otimes P\), \(V=I_m\otimes Q'\) and
complement \(I_m\otimes D\). Its \((T-1)g\) fiber contrasts have
singular value exactly \(\sqrt n\). On the normalized constants it acts by
\[
 L=-C_m\otimes H_K+I_m\otimes(TM-tP-2Q').
\]
Both native Grams vanish between different conference labels, by
amicability, before the border is attached. Compare \(L\) with
\(L_*=T I_m\otimes G_0\otimes J_v\). This comparison acts by
singular value \(T\sqrt{vK}\) on the \(d_0\)-dimensional space of
constants on the \(v\)-site groups. Its kernel and its left kernel
are the complementary group contrasts.

## Signing the border at its prescribed width

We require a sum \(\ell=h_1+\cdots+h_k\) of Hadamard orders
\(h_j\ge m\), with \(k\le K-K/v\) and \(h_j/m=1+O(1/v)\).
Use a dyadic symmetric Hadamard grid \(Q\ge4\) for all widths through
\(2m\). Its bound \(Q=(\log m)^{o(1)}\) follows from the
[symmetric-order exponent](../../manuscripts/hadamard_orders_in_short_intervals.tex)
\(\log Q\le2^{O(3^{\log^* m})}=o(\log\log m)\).
There is a prime \(p_*\equiv\ell-1\bmod Q\) in \([m,m+m^{9/10}]\).
Indeed this is an odd residue, and the short-interval prime number
theorem in progressions applies. For dyadic moduli all primitive real
characters have conductor at most eight, so no exceptional real zero
can approach one as \(Q\) increases. The interval length divided by
\(\varphi(Q)\) exceeds \(m^{7/12+1/10}\). The prime is \(3\bmod4\),
so \(h_k=p_*+1\) is a Paley Hadamard order.
[Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878#page=1)

Choose \(k=\lfloor\ell/(m+2Q)\rfloor-1\). Then
\[
  0\le\ell-mk=O(m+KQ),\qquad
  k<\ell/m\le K-K/v .
\]
The total \(\ell-h_k\) is divisible by \(Q\). Allocate it to the
other \(k-1\) banks using the two consecutive grid multiples bracketing
their mean. That mean is at least \(m+Q\) for large \(n\), since
\(\ell-km\ge2Qk\) and \((h_k-m)/k=o(1)\). It is at most
\(m+O(Q+m/k)\). All widths meet the required bounds.

Choose \(k\) distinct Walsh sign columns \(\beta_j\) of order \(K\)
with a nonconstant character on the last \(v\) positions of the tensor
product. At bank \(j\) choose \(m\) rows \(R_{ij}\) of a Hadamard
matrix of order \(h_j\). Define the \(g\)-by-\(\ell\) sign border
at native position \((i,z)\) by concatenating the words
\(\beta_j(z)R_{ij}\). Its Gram satisfies
\[
          BB^{\mathsf T}
           = I_m\otimes\sum_j h_j\beta_j\beta_j^{\mathsf T}.
\]
In particular every two rows in different conference groups are
orthogonal, and the \(mk\) nonzero singular values are
\(\sqrt{Kh_j}\), each bank contributing \(m\) of them. The range
is contained in the group contrasts. Repeat each border row on its
native \(T\)-site fiber and put its transpose below the native square.
For the corner \(F\) use an \(\ell\)-square Walsh crop. As in the cubic
proof, \(L\) is invertible by amicability. We can choose diagonal signs
of \(F\) to give an invertible complete square while retaining
\(\|F\|\le\sqrt{2\ell}+2\).

## Counting the remaining directions

On fiber constants and border sites the matrix acts by
\(\left(\begin{smallmatrix}L&\sqrt T B\\ \sqrt T B^{\mathsf T}&F\end{smallmatrix}\right)\).
Replace \(L,F\) by \(L_*,0\) for comparison. Its nonzero singular
values are \(T\sqrt{vK}\) on \(d_0\) directions and
\(\sqrt{TKh_j}\) on \(2m\) directions per bank. They have relative
error \(O(n^{-1/96}+g/n)\) and \(O(1/v+g/n)\), respectively,
by \(vt/m=1+O(n^{-1/96})\) and \(Tg=n-\ell\). The zero directions
number \(s+2(\ell-mk)=O(n^{21/32})\).

The difference of actual and comparison operators has norm
\[
 O\bigl(\sqrt g+t\sqrt u+\sqrt b+Tv\sqrt{1+u+b}\bigr)
             =O(\sqrt{n/v}).
\]
For the last term use (1), \((1+u+b)/K_0=O(1/v)\), and
\(T^2vK\asymp n\). This proves the singular-value interval and the
upper bound. At most \(g+\ell=O(x^2v)\) singular values can differ
from \(\sqrt n\) because all original fiber contrasts remain exact.

For the energy, the square of the Frobenius norm of the perturbation is
\[
 O\bigl(g^2+g(t^2u+b)+gT^2v(1+u+b)\bigr)=O(x^5/v).
\]
In its last term we used \(\|M_0-G_0\|_F^2\le
K_0\|M_0-G_0\|^2\) and \(\|J_v\|_F=v\). Also \(1+u+b=O(x/v)\)
and \(g^2=O(x^4v^2)\). Both operators have norm \(O(\sqrt n)\), so
their Gram difference costs \(O(nx^5/v)\) in squared Frobenius norm.
The nonzero comparison directions contribute
\(O(n^2[d_0(n^{-1/96}+g/n)^2+g(1/v+g/n)^2])=O(n^2x^2/v)\).
The zero directions contribute \(O(n^2 n^{21/32})\), also within
this bound. Thus the full squared Gram error is \(O(n^{8/3-\gamma})\).

Finally, on each axis a nonorthogonal distinct pair either meets a
border site or has the same conference label at both native sites.
The proportion is \(O(\ell/n+1/m)=O(n^{-1/3+\gamma})\).
[Literal local signs, variable-width border, and physical Gram checks](../tests/test_cubic_spectral_pair_balance.py)
