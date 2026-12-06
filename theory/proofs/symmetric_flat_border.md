# A nearly flat real orthogonal matrix with a prescribed sign border

Write \(n=k+d\) with \(4\mid k\), where \(d\) is an even symmetric
Hadamard order and \(d=o(k/\log k)\). Let \(T\) be any \(k\)-by-\(d\)
sign matrix with \(T^{\mathsf T}T=kI\), and let \(D\) be any
symmetric Hadamard matrix of order \(d\). After a choice of signs
for the columns of \(T\), there is a real symmetric matrix
\[
       Y=\begin{pmatrix}D&T^{\mathsf T}\\ T&X\end{pmatrix},
       \qquad Y^2=nI,\qquad \operatorname{tr}Y=0,\qquad
       \max_{ij}\bigl||X_{ij}|-1\bigr|=o(1).                    \tag{1}
\]
Equivalently one can keep \(T\) itself and conjugate \(D\) by
diagonal signs. If both \(T,D\) are fixed, the proof gives (1)
with an additional error of at most
\(\|TDT^{\mathsf T}\|_{\max}/k\).

In particular choose dyadic \(d\asymp n/(\log n)^{1+\eta}\) with
fixed \(\eta>0\) at any sufficiently large \(4\mid n\). Then
\(k=n-d\) is divisible by four. The near-half partial-row theorem
supplies \(d\) orthogonal sign words at width \(k\); take their
transposes for \(T\). Thus (1) has \(d\) complete sign rows and
the same \(d\) complete sign columns, exactly orthogonal as part of
the full real matrix. The remaining block has real entries.
[Near-half partial sign frames](partial_row_join.md)

## A random sign conjugation at the inner order

Let \(U_0\) be a real symmetric involution of order \(k\) with equal
positive and negative multiplicities. Write
\(\delta_k=\max_{ij}\bigl|\,|\sqrt{k}(U_0)_{ij}|-1\,\bigr|\);
the all-order construction gives \(\delta_k\le k^{-1/2+o(1)}\). In particular all
entries have magnitude \(O(k^{-1/2})\). Set \(L=T/\sqrt k\),
\(P=LL^{\mathsf T}\), and \(\ell=\log(2k)\). Conjugate \(U_0\)
by independent diagonal signs to obtain \(U\), and put
\(C=L^{\mathsf T}UL\). A choice of signs gives simultaneously
\[
\begin{aligned}
 \|UP\|_{\max}&=O(\sqrt{d\ell}/k),&
 \|PUP\|_{\max}&=O(d\ell/k^{3/2}),\\
 \max_i\|e_i^{\mathsf T}UL\|_2&=O(\sqrt{(d+\ell)/k}),&
 |\operatorname{tr}C|&=O(\sqrt{d/k}).
\end{aligned}                                                    \tag{2}
\]
[Starting symmetric involution](symmetric_ternary_frames.md#approximating-all-the-entries-at-a-prescribed-order)

The starting involution can have exactly \(k/2\) positive diagonal
signs. Its donor at order \(N=k+g\) is a symmetric trace-zero
Hadamard matrix. The even \(g\) deleted principal labels can be
chosen half from each diagonal sign, so the retained sign square
has balanced diagonal. The entrywise adjustment proving the stated
\(\delta_k\) is \(o(1)\) for this choice and keeps those signs.
The subsequent random sign conjugation also preserves the diagonal.
Thus physical rows of the given panel \(T\) can be assigned to particular
diagonal signs before (2) is applied, subject only to the available
\(k/2\) sites of each kind. After the column reorientation in (1),
the row labels are still the same, and the \(o(1)\) change from
\(\sqrt k U\) preserves the starting nearest signs in the free block.

For the first bound, after removing its row sign an entry of \(UP\)
is a Rademacher sum whose squared coefficient norm is \(O(d/k^2)\),
since \(\sum_a P_{aj}^2=P_{jj}=d/k\). An entry of \(PUP\) is
a quadratic form in the signs, with coefficient matrix
\(\operatorname{diag}(P_{i,*})U_0\operatorname{diag}(P_{*,j})\).
Its Frobenius norm is \(O(d/k^{3/2})\), as is the magnitude of
its trace. The Hanson–Wright inequality gives the second bound by
a union bound over the entries. For the third bound apply the same
inequality to the squared row norm. Its positive coefficient matrix
is \(\operatorname{diag}((U_0)_{i,*})P\operatorname{diag}((U_0)_{i,*})\),
of trace \(O(d/k)\), norm \(O(1/k)\) and Frobenius norm
\(O(\sqrt d/k)\). Finally, \(\operatorname{tr}C=\operatorname{tr}(PU)\)
has mean zero since \(P_{ii}=d/k\) and \(\operatorname{tr}U_0=0\).
Its variance is \(O(d/k)\), by summing squared off-diagonal
coefficients and using \(\|P\|_F^2=d\). Chebyshev's inequality gives
the last bound with probability arbitrarily close to one by choosing
its absolute constant. The other three hold with probability tending
to one. [Rudelson and Vershynin, Theorem 1.1](https://arxiv.org/abs/1306.2872)

## Completing the compressed involution

On \(L^\perp\) (the perpendicular to the columns of \(L\)) put
\(F=(I-P)U(I-P)\), extended by zero on \(L\). There is a \(k\)-by-\(d\)
orthonormal frame \(K\), perpendicular to \(L\), such that on the
columns of \([L,K]\) the action of \(U\) is
\[
          \begin{pmatrix}C&(I-C^2)^{1/2}\\
                         (I-C^2)^{1/2}&-C\end{pmatrix}.          \tag{3}
\]
In particular \(K(I-C^2)^{1/2}=(I-P)UL\). For an eigenvector of
\(C\) with eigenvalue \(z\in(-1,1)\), use its column of \((I-P)UL\)
divided by \(\sqrt{1-z^2}\). These columns are orthonormal and the
second action follows from \(U^2=I\). An eigenvalue \(z=\pm1\)
already gives a \(z\)-eigenvector of \(U\) inside \(L\). Pair it
with an orthogonal vector from the opposite eigenspace of \(U\)
outside the spaces used so far. Each full eigenspace has dimension
\(k/2\ge d\), so both kinds of padding are available. Returning
to the original column basis gives (3). Its restriction uses \(d\)
dimensions of each sign. The remaining two eigenspaces have equal
dimension \(s=k/2-d\); denote their projectors by \(P_+,P_-\).

Use \(h=d/2\) directions from each of these two spaces. We may
simultaneously change the internal bases of \(L,K,C\) in (3) so
that every diagonal entry of \(C\) is \(\bar c=\operatorname{tr}C/d\).
Indeed choose a unit vector with this Rayleigh quotient between the
least and greatest eigenvalues, and repeat on its perpendicular,
whose compression has the same mean. This basis change leaves
\(P,F\) fixed and does not alter the prescribed physical panel.
Let \(H=[H_+,H_-]\), where \(H_+,H_-\) are independent uniformly
random orthonormal \(h\)-frames in the two \(s\)-dimensional spaces.
Write \(E=\operatorname{diag}(I_h,-I_h)\) for their old action.
For large \(k\), put
\[
   t=h/s,\qquad a=1-t,\qquad b=\frac{ta\bar c}{1+t},\qquad
   A=aC-bI,\qquad R=(I-A^2)^{1/2}.
\]
We have \(0<t<1\) and \(\|A\|\le a+|b|<1\). On the columns
of \([K,H]\), replace the old compression by the symmetric involution
\(\left(\begin{smallmatrix}-A&R\\ R&A\end{smallmatrix}\right)\).
Keep the remaining directions of \(P_+,P_-\) unchanged. The result
is an involution \(J\) on \(L^\perp\), which we extend by zero on
\(L\). It has \((k-d)/2\) eigenvalues of each sign.

The purpose of the choices \(a,b\) is the exact identity
\[
                  \mathbb E J=aF+b(I-P).                         \tag{4}
\]
On \(K\) this reads \(-A=-aC+bI\). The linear cross terms involving
\(H\) have mean zero. On the positive eigenspace of dimension \(s\),
the mean change from \(+I\) is \(t(a\bar c-b-1)I\); on the negative
space the mean change from \(-I\) is \(t(a\bar c-b+1)I\).
Indeed Haar averaging takes the trace on each half of the internal
coordinates and divides it by \(s\), and it kills the mixed block.
The resulting means are \(a+b\) and \(-a+b\), respectively.
Thus (4) holds even if \(C\) has eigenvalues arbitrarily near the
ends of \([-1,1]\).

## Controlling the individual entries

There is an outcome for which
\[
             \|J-\mathbb E J\|_{\max}
                     =O\!\left(\frac{\sqrt{d\ell}+\ell}{k}\right). \tag{5}
\]
The fluctuating terms are \(KRH^{\mathsf T}\), its transpose, and
the centered form of \(H(A-E)H^{\mathsf T}\). For the first term,
\[
 \begin{aligned}
 \|e_i^{\mathsf T}KR\|_2^2
 &\le \|e_i^{\mathsf T}K(I-C^2)^{1/2}\|_2^2+O(d/k)\\
 &=\|e_i^{\mathsf T}(I-P)UL\|_2^2+O(d/k)
   =O((d+\ell)/k).
 \end{aligned}
\]
The first estimate uses \(\|C^2-A^2\|=O(t)\) and
\(\|e_i^{\mathsf T}K\|\le1\). The last uses (2) and
\(\|e_i^{\mathsf T}PUL\|_2\le\sqrt{d/k}\).
For a fixed \(h\)-vector \(v\), \(H_\pm v\) is uniform on a sphere
of radius \(\|v\|\) in dimension \(s\asymp k\); each coordinate
is \(O(\|v\|\sqrt{\ell/s})\) outside probability \(k^{-5}\),
with a sufficiently large constant. This proves (5) for the cross terms.

Here are details for the centered quadratic form. Its internal
matrix \(M=A-E\) has operator norm at most two and Frobenius norm
at most \(2\sqrt d\). For one of its two diagonal blocks, bound
a bilinear entry by polarizing the quadratic forms on
\(e_i+e_j,e_i-e_j\). For either vector \(v\), a diagonal quadratic
term is distributed as \(\|P_\pm v\|^2 g^{\mathsf T}M' g/\|g\|^2\),
where \(g\) has \(s\) independent standard Gaussian entries and \(M'\)
is that diagonal block padded with zeros. Its mean is
\(\|P_\pm v\|^2\operatorname{tr}(M')/s\).
The centered numerator
\(g^{\mathsf T}(M'-(\operatorname{tr}M')I/s)g\) has deviation
\(O(\sqrt{d\ell}+\ell)\) with failure probability \(O(k^{-5})\)
by Hanson–Wright, and \(\|g\|^2\ge s/2\) with exponentially high
probability. For a mixed block, first bound
\(\|H_+^{\mathsf T}e_i\|=O(\sqrt{(h+\ell)/s})\) by the same Gaussian
sphere representation. Conditional on \(H_+\), use the preceding
linear bound for the independent \(H_-\). The mixed mean vanishes.
A union bound over the entries proves (5).

Since \(F=U-UP-PU+PUP\), estimates (2), (4) and (5) yield
\[
       \sqrt k\,\|J-U\|_{\max}
       =O\!\left(\frac{\sqrt{d\ell}+\ell}{\sqrt k}
                          +\frac{d\ell}{k}\right).                \tag{6}
\]
Indeed \(1-a=O(d/k)\) and
\(\sqrt k|b|=O(\sqrt d/k)\) by the trace bound in (2).
This argument does not require the eigenvectors of the compressed
matrix \(C\) to have small coordinates.

Finally, using the original basis for the columns of \(L\), take
\[
                        X=\sqrt n\,J-LDL^{\mathsf T}.
\]
Then \(XT=-TD\) and \(X^2=n(I-P)+dP=nI-TT^{\mathsf T}\);
these identities prove (1)'s square equation. The trace is zero
because \(\operatorname{tr}J=0\) and
\(\operatorname{tr}(LDL^{\mathsf T})=\operatorname{tr}D\).
Replacing \(\sqrt k\) by \(\sqrt n\) costs \(O(d/k)\) on entries of
\(U\). Equations (2)–(6) give the fixed-panel error
\[
 \delta_k+
 O\!\left(\frac{\sqrt{d\ell}+\ell}{\sqrt k}
                      +\frac{d\ell}{k}\right)+\|LDL^{\mathsf T}\|_{\max}.
\]
To control the last term, choose independent signs on the \(d\)
columns of \(T\). An entry becomes a Rademacher quadratic form with
coefficient matrix \(\operatorname{diag}(L_{i,*})D\operatorname{diag}(L_{j,*})\).
Its trace has magnitude at most \(d/k\), its Frobenius norm is \(d/k\),
and its operator norm is \(\sqrt d/k\). Thus a choice of these signs
gives a maximum \(O((d\sqrt\ell+\sqrt d\,\ell+d)/k)\). It leaves
\(P\) and the constructed \(J\) unchanged. This proves the claimed
\(o(1)\) error. [Finite checks of the dilation and its exact mean](../tests/test_symmetric_flat_border.py)
