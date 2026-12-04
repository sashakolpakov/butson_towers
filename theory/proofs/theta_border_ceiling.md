# Determinant ceilings for the symmetric border transfer

Let \(m\) be odd, \(K\) a symmetric sign matrix of order \(m\) with
positive diagonal, and \(H_4\) a skew Hadamard matrix with
\(H_4+H_4^{\mathsf T}=2I\). The sign matrix
\(X=K\otimes H_4-2I\), of order \(n=4m\), has normalized squared
determinant
\[
 W(X)=\det(XX^{\mathsf T}/n)
     =\left(\frac{\det(K^2-K+I)}{m^m}\right)^4.
\]
The [bordered moment bound](theta_bordered_moments.md) gives a lower
bound on the best \(W\) obtained this way. Two upper bounds describe
how close this transfer can come to an ordinary matrix.

## A constant loss at every large odd parameter

Write \(K=I+A\), so \(A\) has zero diagonal and sign entries
elsewhere. Set \(\Delta=A^2+A-(m-1)I\) and \(E=\|\Delta\|_F^2\).
For \(i\ne j\) the product of the \(m-2\) summands in
\((A^2)_{ij}\) equals \(p_i p_j\), where
\(p_i=\prod_{k\ne i}A_{ik}\). Their sum is therefore congruent to
\(\omega p_i p_j\bmod4\), with \(\omega\in\{-1,1\}\) congruent to
\(m-2\bmod4\). Put \(D=\operatorname{diag}(p_i)\). At every
off-diagonal position where \((DAD)_{ij}=\omega\),
\((D\Delta D)_{ij}\equiv2\bmod4\).

Let \(u\) count these ordered positions. We have \(E\ge4u\) and
\[
     |2u-m(m-1)|
       =|\mathbf1^{\mathsf T}DAD\mathbf1|\le m\|A\|_{\rm op}.
\]
If \(E\le3m^2\), then every eigenvalue \(\lambda\) of \(A\) satisfies
\(|\lambda^2+\lambda-(m-1)|\le\sqrt E\), so
\(\|A\|_{\rm op}=O(\sqrt m)\). If \(E>3m^2\) the following lower bound
already holds. Thus uniformly in \(K\),
\[
                      E\ge2m^2-O(m^{3/2}).
\]

Write \(1+x_i>0\) for the eigenvalues of \((K^2-K+I)/m\).
Their sum is \(m\). Put \(s=(\sum x_i^2)^{1/2}=\sqrt E/m\).
On \(x>-1\), the ratio
\((x-\log(1+x))/x^2=\int_0^1 t/(1+tx)\,dt\) is decreasing,
including its continuous value at zero. Since \(x_i\le s\), this gives
\(\sum_i(x_i-\log(1+x_i))\ge s-\log(1+s)\). Consequently
\[
 \limsup_{m\to\infty,\ m\ {\rm odd}}\ \max_K W(X)
       \le \big[(1+\sqrt2)e^{-\sqrt2}\big]^4 < 0.12.
\]
Every consecutive determinant-moment quotient under a law confined
to this transfer is also bounded by its largest \(W(X)\). Exact
equality \(W=1\) at a finite parameter would require \(K\) to have
only eigenvalues \((1\pm\sqrt{4m-3})/2\). Their multiplicities and
\(\operatorname{tr}K=m\) force \(\sqrt{4m-3}\) to be a positive
integer dividing \(m\), and hence a divisor of three. This allows
only \(m=1,3\).

The ceiling also bounds the size of a repair in the full sign space.
If an ordinary matrix \(H\) differs from \(X\) in \(k\le n/9\)
entries, put \(T=(X-H)H^{\mathsf T}/n\). Then
\(\operatorname{tr}T=-2k/n\), \(\|T\|_F=2\sqrt{k/n}\le2/3\), and
\(W(X)=|\det(I+T)|^2\). For \(j\ge2\),
\(|\operatorname{tr}T^j|\le\|T\|_F^2\|T\|_{\rm op}^{j-2}\).
The trace-log series gives
\[
         -\log W(X)\le\frac{4k}{n}
               \left(1+\frac{1}{1-\|T\|_{\rm op}}\right)
               \le16/9 .
\]
The parity bound gives a lower limit
\(4(\sqrt2-\log(1+\sqrt2))>16/9\). Thus at all sufficiently large
odd \(m\), reaching any ordinary Hadamard matrix from \(X\) requires
changing more than \(n/9\) entries. This concerns entry changes;
a reflection on six rows can change a linear number of entries at once.

For a near-maximum output almost every row must change. In a mutually
orthogonal subset of the original rows, fix one of the four internal
positions of the tensor product. The corresponding indices \(i,j\)
have \(\Delta_{ij}=0\). By the congruence above, the principal
submatrix of \(DAD\) on those indices has constant off-diagonal sign
\(-\omega\). For \(b\) indices its operator norm is \(b-1\), so that
across the four positions at most \(4(1+\|A\|_{\rm op})\) rows can be
mutually orthogonal. The column Gram has the same form and gives the
same bound. If \(W(X)\ge e^{-L}\), then
\(x-\log(1+x)\le L/4\) for each normalized Gram deviation \(x\),
whence \(1+x=O(1+L)\). The eigenvalue relation
\(m(1+x)=\lambda^2+\lambda+1\) for \(\lambda\) in the spectrum of
\(A\) gives \(\|A\|_{\rm op}=O(\sqrt{m(1+L)})\).
At \(L=m^{o(1)}\), an ordinary matrix can therefore leave at most
\(n^{1/2+o(1)}\) of the original rows unchanged, and likewise for
columns. A repair using only six-row reflections requires at least
\((n-n^{1/2+o(1)})/6\) such moves.

## Loss from adjoining rows to a fixed symmetric Hadamard matrix

Suppose \(m=h+g\), and the first \(h\) rows and columns of \(K\)
are a symmetric Hadamard matrix \(H_h\) with its diagonal changed
to \(+1\). Write \(\zeta=(1+i\sqrt3)/2\). Then
\[
                 W(X)=\left(\frac{|\det(K-\zeta I)|}{m^{m/2}}\right)^8.
\]
For \(A_0=H_h+\operatorname{diag}(1-(H_h)_{ii})-\zeta I\) we have
\(\|A_0^{-1}\|_{\rm op}\le(\sqrt h-O(1))^{-1}\) and
\(\log|\det A_0|\le(h/2)\log h+O(1)\). Indeed \(A_0=H_h(I+T)\)
with \(\|T\|_{\rm op}=O(h^{-1/2})\) and \(\operatorname{tr}T=O(1)\),
the latter because the perturbation is diagonal and
\(H_h^{-1}=H_h/h\). Terms of degree at least two in the trace-log
series have total magnitude \(O(1)\).

Let \(B\) be the \(h\)-by-\(g\) sign border and \(C\) its symmetric
sign corner. The Schur complement
\(S=C-\zeta I-B^{\mathsf T}A_0^{-1}B\) has nuclear norm bounded by
\[
     \|S\|_*\le\sqrt g\,\|C-\zeta I\|_F
                     +\|B\|_F^2\|A_0^{-1}\|_{\rm op}
                 \le g\sqrt h+O(g^{3/2}+g).
\]
The arithmetic–geometric mean inequality for its singular values
gives \(|\det S|\le(\sqrt h+O(\sqrt g+1))^g\). For \(g=o(h)\),
\[
 \log W(X)\le -4g+
       O\!\left(1+g\sqrt{g/h}+g^2/h\right).
\]
In particular, when \(g\to\infty\), the loss exponential in \(g\)
in the companion lower bound has the correct scale for this border.
The upper bounds here use the specified transfer. They place no
ceiling below one on the maximum over the entire binary source.
