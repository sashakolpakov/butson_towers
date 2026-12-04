# A lower bound for the high determinant moments at every target order

Let \(n\) be a sufficiently large multiple of four. Use the
finite-field source containing all dephased sign arrays of the target
order with both off-diagonal Grams divisible by eight. Its square
determinant weight is \(W(X)=(\det X)^2/n^n\), with moments
\(Z_j=\mathbb E W^j\). Both the original parameter law and uniform
counting of the distinct source arrays are allowed here.
[Source laws and the existence test](theta_source_determinant.md)

Write \(n=4m\) when \(n\equiv4\pmod8\), and \(n=8m\) otherwise.
Suppose we have a symmetric Hadamard matrix of order \(h=m-g\), with
\(0\le g=o(\sqrt h)\). Then for an absolute constant \(C\) there is
a source array \(X\) with
\[
        W(X)\ge \exp[-C(g+1)],\qquad
        c\sqrt n\le\sigma_{\min}(X)\le\sigma_{\max}(X)\le C\sqrt n
\]
for an absolute \(c>0\). At every sufficiently large target one can
take \(g\le\exp(O(\log m/\log\log m))\). Indeed the symmetric
construction supplies an order a subpolynomial distance *above*
each large starting point. Starting at \(m-2L\), with
\(L=\lceil\exp(A\log m/\log\log m)\rceil\) for a sufficiently large
absolute \(A\), places that order below \(m\) and within \(2L\) of it.
[Symmetric orders in short intervals](symmetric_hadamard_orders.md)

The bound controls the actual moments even at the power used by the
existence criterion. For every integer \(j\ge1\),
\[
     \log\frac{Z_{j+1}}{Z_j}
         \ge -C(g+1)-\frac{n^2\log 2}{j}.
\]
To see this, the constructed array has probability at least
\(2^{-n^2}\) under either source law. Hölder's inequality makes
\(Z_{i+1}/Z_i\) nondecreasing, so \(Z_{j+1}/Z_j\ge Z_j^{1/j}\).
At \(j=n^3\) this gives a lower bound for the full-source tilted mean
at every admissible order. Existence would follow from a value greater
than \(1-2/n\). The estimates below leave a gap even when the border
has bounded size.

## A sign border with controlled singular values

Take a symmetric Hadamard matrix \(H\) of order \(h\). First make its
diagonal positive by changing just the negative diagonal entries,
giving \(A\). Thus \(\|A-H\|_{\mathrm{op}}\le2\); in particular
\(A\) is invertible for \(h>4\).

We want \(g\) new sign columns \(b\) for which the Schur complement of
\(A\) has no small eigenvalues. Independent uniform signs typically
give very little alignment with \(H\) in the quadratic form
\(b^{\mathsf T}Hb\). Instead take the coordinate signs of a centered
Gaussian with covariance
\[
                Q=I+\frac{H-\operatorname{diag}(H)}{4\sqrt h}.
\]
Here \(\operatorname{diag}(H)\) denotes the diagonal matrix of its
diagonal entries. This covariance has unit diagonal and eigenvalues
between \(1/2\) and \(3/2\). For two standard Gaussian coordinates
of correlation \(q\), rotation invariance in their plane gives
expected sign product \(2\arcsin(q)/\pi\). Thus the sign vector has
second-moment matrix
\[
  M= I+\gamma_h(H-\operatorname{diag}(H)),\qquad
  \gamma_h=\tfrac2\pi\arcsin(1/(4\sqrt h)),\qquad
  \|M\|_{\mathrm{op}}=O(1).
\]
In particular \(\mathbb E b^{\mathsf T}H b
=\operatorname{tr}H+\gamma_h h(h-1)\).
For all large \(h\) this exceeds \(h^{3/2}/9\), while
\(|b^{\mathsf T}Hb|\le h^{3/2}\) always. Retain a column when
\(b^{\mathsf T}Hb\ge h^{3/2}/12\). The retention probability is
bounded below by an absolute constant. The conditional second-moment
matrix still has bounded operator norm, by positivity of
\(bb^{\mathsf T}\).

Draw \(g\) independent retained columns to form \(B\). For independent
retained \(b,b'\) and any real matrix \(T\),
\(\mathbb E (b^{\mathsf T}Tb')^2\le C_1\|T\|_F^2\), by integrating one
vector at a time. Taking \(T=I\) and \(T=H/h\), summing over distinct
pairs, and applying Markov's inequality gives with probability at least
one half, for an absolute \(C_2\),
\[
 \|B^{\mathsf T}B-hI_g\|_F\le C_2g\sqrt h,\qquad
 \|\operatorname{offdiag}(B^{\mathsf T}HB/h)\|_F\le C_2g .
\]
Both inequalities hold trivially for \(g\le1\). Since
\(g=o(\sqrt h)\), the first gives \(\|B\|_{\mathrm{op}}=O(\sqrt h)\).
The second shows that every eigenvalue of \(B^{\mathsf T}HB/h\)
is at least \(\sqrt h/12-C_2g\).

Take the new corner to be the all-ones matrix \(J_g\), and write
\[
       K=\begin{pmatrix}A&B\\ B^{\mathsf T}&J_g\end{pmatrix}.
\]
It is symmetric with positive diagonal. The inverse identity and
\(H^{-1}=H/h\) give \(\|A^{-1}-H/h\|_{\mathrm{op}}=O(1/h)\).
Thus replacing \(H/h\) with \(A^{-1}\) costs \(O(1)\) in
\(B^{\mathsf T}A^{-1}B\). Since \(\|J_g\|_{\mathrm{op}}=g\), its Schur
complement \(J_g-B^{\mathsf T}A^{-1}B\) is negative definite with
every eigenvalue of magnitude between \(c_3\sqrt h\) and
\(C_3\sqrt h\). In the block triangular factorization of \(K\) the
multiplier \(B^{\mathsf T}A^{-1}\) has bounded norm. Both triangular
factors and their inverses therefore have bounded norm. This proves
\(c_4\sqrt m\le\sigma_{\min}(K)\le\sigma_{\max}(K)\le C_4\sqrt m\).
For \(g=0\) only the estimate for \(A\) is needed.

There is also a bound on the total squared spectral error. Put
\(K_*=H\oplus0_g\); then \(\|K-K_*\|_F^2\le4h+2hg+g^2\) and
\(\|K_*^2-mI\|_F^2=hg^2+gm^2\). Expanding the difference of the
squares, using the two operator bounds, gives
\[
                       \|K^2-mI\|_F\le C_5 m\sqrt{g+1}.
\]

## Placing the border in the finite-field source

For \(n=4m\) with \(m\) odd, use a skew Hadamard matrix \(T\) of
order four with positive diagonal, so \(T+T^{\mathsf T}=2I_4\). Set
\[
                  X=K\otimes T-2I_n.
\]
The subtraction flips positive diagonal signs. Direct multiplication
gives both Grams equal to \(4(K^2-K+I)\otimes I_4\). At distinct
block indices \((K^2)_{ij}\) is a sum of \(m\) signs and has the
same parity as \(K_{ij}\), giving the required divisibility by eight.
For \(n=8m\) use \(X=K\otimes H_8\) with a Sylvester matrix
\(H_8\). Both Grams are \(8K^2\otimes I_8\). The source
parametrizations include the two arrays after dephasing, which
preserves absolute determinant. [Odd branch](normalized_theta_kernels.md) ·
[Even branch](theta_even_source.md)

Write \(\lambda_i\) for the eigenvalues of \(XX^{\mathsf T}/n\).
The estimates for \(K\) put them in a fixed compact subinterval of
\((0,\infty)\). The Frobenius estimate gives
\(\sum_i(\lambda_i-1)^2\le C_6(g+1)\);
in the odd branch use also \(\|K-I\|_F=O(m)\). Their sum is \(n\)
because \(X\) has sign entries. Taylor's estimate for \(-\log\) on
the compact interval now gives
\[
               -\log W=\sum_i(\lambda_i-1-\log\lambda_i)
                           \le C_7(g+1).
\]
The unrestricted source is still essential for the existence test.
At large odd \(m\), parity in the four-by-four construction forces
\(W\) below an absolute constant strictly less than one, for every
choice of \(K\). [Parity obstruction](theta_border_ceiling.md)
