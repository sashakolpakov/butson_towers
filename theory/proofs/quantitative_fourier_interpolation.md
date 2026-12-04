# An explicit range of Fourier tests at odd lengths

There is an absolute \(c>0\) such that, for every sufficiently large odd \(m\), four length-\(m\) sign polynomials satisfy
\[
               \sum_{j=0}^3 |P_j(w)|^2=4m
          \quad\text{at every root of unity of order at most}\quad
               B=\left\lfloor c\frac{\sqrt{\log m}}{\log\log m}\right\rfloor .
\]
Here logarithms are natural. The four words are the same at all tested orders. The proof below uses a rational matrix in each cyclotomic field and strong approximation for the ordinary sum of four squares over \(\mathbb Q\). The implicit threshold for \(m\) is not evaluated.

Write \(Q=\operatorname{lcm}(1,\ldots,B)\) and \(R=\mathbb Z[x]/(x^Q-1)\). A star inverts \(x\) and transposes vectors or matrices. Our construction passes through four integer lists of length \(Q\), one list of residue-class sums per sign word. Let \(J_m=1+x+\cdots+x^{m-1}\). The required parity of each list in \(R/2R\) is \(J_m\).

## A matrix with a controllable denominator

Put \(e=0\) for \(m\equiv1\bmod4\) and \(e=1\) for \(m\equiv3\bmod4\). The reference four-square vectors at two will have parities \((e,1,0,e)\). In \(\mathbb F_2[x]\), divide \(J_m+1\) by \(1+x\), which divides the numerator since \(m\) is odd. Reduce the quotient plus \(e\) modulo \(x^Q-1\), then lift the coefficients to zero or one. Call the resulting polynomial \(G\). Thus
\[
                   1+(x-1)(e+G)=J_m\pmod {2R}.                     \tag{1}
\]

At a primitive \(d\)-th root \(x=\zeta_d\), \(1\le d\le B\), choose an odd positive integer \(s_d\) as specified below. Put \(F^*=s_dG(x)\) and
\[
 u=(1,F,F,0)^{\mathsf T},\quad N=u^*u=1+2F F^*,\quad
 M=I+(x-1)\frac{uu^*}{N}.
\]
Every conjugate of \(N\) is positive. The fraction is a self-adjoint projection, and multiplying it by \(x\) while fixing its perpendicular gives \(M^*M=I\). Write \(L_d=|\mathrm{Norm}_{\mathbb Q(\zeta_d)/\mathbb Q}(N)|\). It is odd, and \(L_d/N\) is an algebraic integer by the product of the other conjugates. For integral \(z=(z_0,z_1,z_2,z_3)\), the conditions
\[
                         L_d\mid z_0,\qquad L_d\mid z_1+z_2          \tag{2}
\]
therefore make \(M z\) integral, since \(u^*z=z_0+F^*(z_1+z_2)\). The norm sum of \(Mz\) at every embedding is \(\|z\|^2\).

At two, \(N\equiv1\). For \(z\) of the prescribed parities, \(\sum z_i\equiv1\), \(\sum u_i\equiv1\), and \(u^*z\equiv e+G\). Hence the sum of the entries of \(Mz\) has precisely the residue in (1). We will prescribe congruences before taking the inverse Fourier transform, so that division by \(Q\) preserves the intended coefficient parities.

## Choosing small denominators coprime to the target

For each \(d\) the polynomial
\[
        H_d(X)=\mathrm{Norm}_{\mathbb Q(\zeta_d)/\mathbb Q}
                       (1+2X^2G(\zeta_d)\overline{G(\zeta_d)})
\]
has integer coefficients, degree at most \(2d\), and constant term one. We choose \(s_d\) so that \(L_d=H_d(s_d)\) is coprime to \(2Qm\), with
\[
             \log(2Q L_d)\ll B^2(\log\log m)^2.                     \tag{3}
\]
The implied constant is absolute. We prove this for \(2\le B\le\sqrt{\log m}\).

Let \(T\) be the odd part of \(\operatorname{lcm}(1,\ldots,4B)\), and \(K=2^{1+v_2(Q)}\). Try \(s=T(h_0+Kj)\), \(1\le j\le X\), where \(1\le h_0\le K\) and \(Th_0\equiv1\bmod K\). Thus every scale is one modulo \(K\) and zero modulo the odd part of \(Q\). The small odd primes through \(4B\) cannot divide \(H_d(s)\). For each remaining prime \(p\mid m\), at most \(r_p\le2d<p/2\) residue classes of \(j\bmod p\) are forbidden. Indeed the variable change is invertible there, and the integer polynomial with constant term one cannot reduce to the zero polynomial.

Here are elementary bounds for sieving this progression. Let \(k\) be the number of these primes, \(\lambda=\sum r_p/p\), and \(\theta=\prod(1-r_p/p)\ge\exp(-2\lambda)\). One has \(k\le\log_2 m\) and \(\lambda\le 2B(1+\log(k+1))\), by listing the distinct primes in increasing order and bounding the harmonic sum. In the independent residue model the total of the inclusion–exclusion terms of degree \(h\) is at most \(\lambda^h/h!\). Truncate after an odd integer \(t\) between \(16(\lambda+1)\) and \(16(\lambda+1)+2\). The omitted absolute sum is less than \(\exp(-2\lambda)/2\), by the factorial bound \(h!\ge(h/\mathrm e)^h\). The odd truncation is a lower bound for the actual count. By the Chinese remainder theorem a subset of \(h\) primes contributes its model count times \(X\) with an absolute error at most the product of the \(r_p\) in the subset. The total error through \(t\) is at most \((1+2Bk)^{t+1}\). Thus \(X=\lceil4\exp(2\lambda)(1+2Bk)^{t+1}\rceil\) guarantees an allowed \(j\), including when there are no forbidden primes.

The elementary bound \(\log\operatorname{lcm}(1,\ldots,n)=O(n)\) gives \(\log T=O(B)\). Consequently \(\log s_d=O(B(\log\log m)^2)\) in the stated range. Although \(G\) may have degree nearly \(Q\), its coefficients are zero or one, so all its values at roots of unity have modulus at most \(Q\). Therefore \(L_d\le(1+2s_d^2Q^2)^{\varphi(d)}\). This proves (3).

## Four-square representations agreeing at the primes of the common grid

At each prime \(p\mid 2Q\), fix one local four-square vector \(z^{(p)}\in\mathbb Z_p^4\) of norm \(m\), the same for every conductor \(d\). At two use the pattern \((e,1,0,e)\) modulo two. Its one or three odd entries account for \(m\bmod4\). Set one even entry to two if an additional four is needed modulo eight, fix the other entries except for one odd coordinate, and take the remaining square root of a number congruent to one modulo eight. At an odd prime a nonsingular solution exists modulo \(p\), also when \(p\mid m\), because the four-square form contains a hyperbolic plane. Lift by Hensel's lemma. At odd primes outside \(2Q L_d\) the same argument gives local solvability.

For \(p\mid L_d\), choose a vector \((0,u,-u,v)\) of norm \(m\) over \(\mathbb Z_p\). Here \(p\) is odd and \(m\) is a unit. The form \(2u^2+v^2\) represents every nonzero element of the residue field: it is a split product or a scalar multiple of the norm from the quadratic extension. Such a representation is nonsingular and lifts. Prescribe these vectors modulo the \(p\)-part of \(L_d\) and the common vectors above modulo the \(p\)-part of \(2Q\). The coprimality in (3) gives a single residue vector modulo \(2QL_d\).

Apply [Sardari, *Optimal strong approximation for quadratic forms*, Theorem 1.2](https://arxiv.org/pdf/1510.00462#page=2) to the ordinary sum of four squares. Fix one real ball on the unit sphere. The four-variable theorem for odd \(m\), with its exponent \(6+\delta\) and \(\delta=1\), gives a vector \(z_d\in\mathbb Z^4\) of norm \(m\) in the prescribed residue class as soon as \(m\gg(2QL_d)^7\). The quadratic form and real ball in this application are fixed. By (3), an absolute \(c>0\) small enough makes \(2QL_d\le m^{1/8}\) simultaneously for every \(d\le B\) and all sufficiently large odd \(m\). In particular (2) holds for each \(z_d\). We use a separate representation for each \(d\); only the largest of their moduli enters this estimate.

## Recovering actual signs

We specify an integer reference vector \(a\in R^4\). Over \(\mathbb Z_2[C_Q]\) take the same projection formula for \(M\), now using \(F^*=G\) on the full grid. The denominator is a unit, since it is one modulo two. Prescribe \(a\equiv M z^{(2)}\bmod K\). For each odd \(p\mid Q\), prescribe \(a\equiv\operatorname{diag}(x,1,1,1)z^{(p)}\) modulo the \(p\)-part of \(Q\). Choose each coefficient by the Chinese remainder theorem, with absolute value at most \(Q\). Equation (1) gives \(\sum_i a_i\equiv J_m\bmod 2R\).

At a tested conductor \(d\), set \(A_d=M z_d\) with the scale \(s_d\). This vector is integral and differs from \(a(\zeta_d)\) by a multiple of \(2Q\) in \(\mathbb Z[\zeta_d]^4\). Indeed \(s_d\equiv1\bmod K\) at two. At odd prime powers dividing \(Q\) it is zero, so the matrix reduces to \(\operatorname{diag}(x,1,1,1)\). At every untested conductor dividing \(Q\) set \(A_d=a(\zeta_d)\).

Under inverse Fourier transformation the coefficient at \(x^k\) of the difference from \(a\) is
\[
 \frac1Q\sum_{d\mid Q}\operatorname{Tr}_{\mathbb Q(\zeta_d)/\mathbb Q}
                    \bigl((A_d-a(\zeta_d))\,\zeta_d^{-k}\bigr).
\]
It is an even integer in every coordinate. Thus the inverse transform \(A\) lies in \(R^4\) and has the same coefficient parities as \(a\). Multiply by the order-four Walsh matrix \(W\). At each tested root the four outputs have squared moduli summing to \(4m\), and no entry exceeds \(2\sqrt m\) in modulus. At every untested root they have modulus at most \(4Q^2\) since the reference has \(Q\) coefficients per coordinate. Fourier inversion therefore bounds every coefficient of \(WA\) by \(\max(2\sqrt m,4Q^2)\). Each output agrees with \(J_m\) modulo two because every Walsh entry is odd.

Since \(Q=\exp(O(B))=m^{o(1)}\), each residue class among the \(m\) sites has size at least \(\lfloor m/Q\rfloor\), larger than this coefficient bound for large \(m\). The parity and size conditions allow each class sum to be filled with signs. The four resulting words retain all tested values.
