# Four binary words with exact total power on a prescribed Fourier grid

Fix any positive integer \(q\). For every sufficiently large integer \(m\), four sign polynomials \(P_i\) of length \(m\) can be chosen to satisfy
\[
                  \sum_{i=1}^4 |P_i(w)|^2=4m\qquad(w^q=1).
\]
Consequently a single choice at each length works at **every root of unity of order at most \(B(m)\)** for some \(B(m)\to\infty\). The proof here uses integral representations over fixed totally real fields and gives a qualitative bound. For odd \(m\), a separate four-square argument gives \(B(m)\ge\lfloor c\log m\rfloor\) for an absolute \(c>0\). [Proof of the logarithmic cutoff](logarithmic_fourier_interpolation.md)

The points common to the prescribed grid and the order-\(m\) cyclic grid are exactly the \(\gcd(m,q)\)-th roots. The equations concern the aperiodic autocorrelation polynomial evaluated on the indicated grid. Its degree after clearing negative powers is at most \(2m-2\), so a grid of at least \(2m-1\) points would suffice for the full identity. Our result keeps \(q\) fixed while taking \(m\) large.

## What the binary entries require

First take \(q\) to be a power of two. Put \(R=\mathbb Z[x]/(x^q-1)\) with \(x^*=x^{-1}\), and let \(S\) denote the subring fixed by this involution. Write \(J_m=1+x+\cdots+x^{m-1}\). A polynomial of length \(m\) reduces in \(R\) to its vector of sums on residue classes modulo \(q\). A class of size \(n_j\) can realize every integer of parity \(n_j\) between \(-n_j\) and \(n_j\).

For odd \(m\) we seek four elements \(h_i\in S\) satisfying
\[
 \sum_i h_i^2=m,\qquad h_1+h_2+x^m(h_3+h_4)\equiv J_m\pmod {2R}.       \tag{1}
\]
Take the vector \((h_1,h_2,x^m h_3,x^m h_4)\) and multiply it by the order-four Walsh matrix \(W\), so \(W^{\mathsf T}W=4I\). The four resulting class vectors have the required parity because every Walsh entry is odd. At every \(q\)-th root their total squared modulus is \(4m\). Fourier inversion bounds each of their individual coefficients by \(2\sqrt m\). For fixed \(q\), every class eventually contains more than \(2\sqrt m\) sites. Filling each class with the required numbers of positive and negative signs realizes the four polynomials.

## A solution over the dyadic integers

First work in \(\bar R=\mathbb F_2[x]/(x^q-1)\). The oddness of \(m\) makes \(J_m\) a unit because its value at one is one and \(x^q-1=(x+1)^q\). In the rational function
\[
 b=\frac{J_m+1}{1+x^m}
\]
cancel \(1+x\) before evaluating in \(\bar R\). The denominator after cancellation is \(J_m\). The numerator and denominator before cancellation have the same center of reflection, since \(J_m+1=x+\cdots+x^{m-1}\). Hence \(b=b^*\). At \(m=1\) take \(b=0\). Put \(a=1+b\), \(\mu=(1-m)/2\bmod2\), and \(t=\mu+ab\). Use the four symmetric residues
\[
             t,\quad t+a,\quad t,\quad t+b .
\]
Their sum is one, and their shifted sum is \(a+x^m b=J_m\). Their second elementary symmetric function is \(t(a+b)+ab=\mu\).

Lift each vector by choosing symmetric integral coefficients. The sum of the lifts is one modulo two, so its square is one modulo four. Subtracting twice their second elementary symmetric function gives \(\sum h_i^2\equiv m\bmod4\). Suppose the equation holds modulo \(2^s\), \(s\ge2\). Add \(2^{s-1}u\) to both \(h_2\) and \(h_4\). The change in their norm sum modulo \(2^{s+1}\) is
\[
                    2^su(h_2+h_4)\equiv 2^su\pmod{2^{s+1}},
\]
since \(h_2+h_4\equiv1\bmod2\). The divided error is symmetric and we may take its residue for \(u\). Successive corrections converge to an exact solution of (1) over \(S\otimes\mathbb Z_2\). At each field component above two this solution is primitive, since the sum of its coordinates reduces to one in the residue field.

## Integral representations in the field components

For \(d\mid q\) let \(E_d=\mathbb Q(\zeta_d)\), \(K_d=\mathbb Q(\zeta_d+\zeta_d^{-1})\), taking \(K_1=K_2=\mathbb Q\). Evaluation identifies \(S\otimes\mathbb Q\) with \(\prod_{d\mid q}K_d\). With \(\mathcal O_d\) the integers of \(K_d\), one has
\[
             q\prod_{d\mid q}\mathcal O_d\ \subseteq\ S\
                  \subseteq\ \prod_{d\mid q}\mathcal O_d .
\]
Indeed the coefficient at \(x^j\) of the inverse transform of \(v=(v_d)\) is \(q^{-1}\sum_{d\mid q}\operatorname{Tr}_{E_d/\mathbb Q}(v_d\zeta_d^{-j})\), which also proves symmetry. We may therefore solve the norm equation separately over the fields if we match our prescribed dyadic solution modulo \(2q\) in every component. The inverse transform is then integral at two and has the desired parity. At all odd primes its denominator \(q\) is a unit.

In each \(K_d\) take the quadratic lattice \(\mathcal O_d^4\) with form \(\sum y_i^2\). At each place over two use the primitive local vector just constructed, and prescribe its congruence modulo \(2q\). At odd finite places the unimodular form is split. Its reduction over the finite residue field has dimension four and square discriminant, hence is the sum of two hyperbolic planes. The splitting lifts in odd residue characteristic. In a hyperbolic plane the product form represents each local integer primitively, including those divisible by the uniformizer. At real places \(m>0\).

We use Theorem 8 and Remark (i) following it in [Schulze-Pillot, *Local conditions for global representations of quadratic forms*](https://arxiv.org/pdf/0804.2158#page=6). For a fixed quaternary lattice, it represents a unary lattice of sufficiently large minimum if the local representations have bounded imprimitivity and, at one fixed finite place \(w\), the discriminant valuation is bounded and the orthogonal complement is isotropic. Fixed-depth congruences may be imposed at the other finite places. In our application every local representation can be primitive. At an odd place \(w\) the orthogonal complement of any vector of nonzero norm is isotropic, since its perpendicular hyperplane meets a totally isotropic plane in a line. The unary lattice of norm \(m\) has minimum \(m^{[K_d:\mathbb Q]}\) in the absolute norm convention of that theorem.

To supply a fixed auxiliary place with bounded valuation, choose a rational prime \(p\equiv1\bmod 2q\), and one place above it in each field. First apply the theorem to odd \(m_0\) with \(v_p(m_0)\le1\). These places are unramified and the discriminant valuations are bounded. The fields and congruence depths are fixed and only finitely many local classes modulo \(2q\) occur. Thus there is a common threshold \(B(q)\) above which all these \(m_0\) have the required simultaneous integral representations. For any odd \(m=p^{2e}m_0\), \(v_p(m_0)\le1\), with \(m_0>B(q)\), multiply each resulting vector by \(p^e\). The norm becomes \(m\). The parities, shift \(x^m\), and \(J_m\) modulo \((2,x^q-1)\) agree with those for \(m_0\), since \(m\equiv m_0\bmod 2q\).

If \(m_0\le B(q)\), choose a second fixed odd prime larger than \(B(q)\) and different from \(p\). Its valuation in \(m\) is always zero in this last case. Apply the same theorem directly to \(m\) with a place over this second prime. This covers every sufficiently large remaining \(m\). The inverse transform and the Walsh construction now prove the assertion for odd lengths.

## All lengths and the growing grid

For even lengths, doubling a pair \(A,B\) by taking \(A(z^2)+zB(z^2)\) and \(A(z^2)-zB(z^2)\) doubles the length and replaces its norm sum at \(z\) by twice its old value at \(z^2\). Apply this to both pairs of words. Write \(m=2^v t\) with \(t\) odd. For \(v<\log_2 q\), \(t\) tends to infinity with \(m\), so use the odd construction at \(t\) and double \(v\) times. For \(2^v\ge q\) only the equation at one is needed at length \(t\). Take the Walsh transform of any four-square vector of norm \(t\). Its entries are odd, bounded by \(2\sqrt t\), and their squares sum to \(4t\). They are attainable as length-\(t\) sign sums for \(t\ge5\). For \(t=1,3\) use sums \((1,1,1,1)\) and \((3,1,1,1)\).

For each \(k\), choose an increasing threshold for the construction with \(q=2^k\), tending to infinity with \(k\). At each \(m\) use the largest level whose threshold has passed. This proves the growing dyadic-grid assertion. Higher levels automatically retain all earlier dyadic tests.

The argument for odd \(m\) gives more. Any fixed \(q\) is allowed for the lengths with \(\gcd(m,q)=1\). Indeed \(J_m\) is still a unit in \(\mathbb F_2[x]/(x^q-1)\): a common root would be a nontrivial \(m\)-th and \(q\)-th root, and \(J_m(1)=1\). The dyadic construction works verbatim. At each odd rational prime dividing \(q\), choose a primitive representation of \(m\) by four squares over \(\mathbb Z_p\) and prescribe that same constant vector in every field component modulo the \(p\)-part of \(q\). The local vector is primitive after scalar extension. These finitely many congruences make the inverse transform integral there by the trace formula. Choose both auxiliary primes outside \(2q\), keeping \(p\equiv1\bmod 2q\) for the square removal. All other steps apply unchanged.

## Arbitrary grids, including shared factors of the length

We now drop symmetry from the four unknowns \(A_i\). The required conditions in \(R=\mathbb Z[C_q]\) are
\[
                  \sum A_iA_i^*=m,\qquad \sum A_i=J_m\pmod {2R}.          \tag{2}
\]
The Walsh matrix and the same class capacity bound turn (2) into four binary words. Write \(q=t d\) with \(t=2^b\) and \(d\) odd. In \(\mathbb Z_2[C_q]\) the two orthogonal idempotents
\[
 E=d^{-1}\sum_{j=0}^{d-1}x^{tj},\qquad C=1-E
\]
are fixed by inversion. The summand with identity \(E\) is the group algebra of the cyclic quotient of order \(t\). There the preceding dyadic solution applies at odd \(m\). In the remaining summand the element
\[
 v=-C\sum_{j=1}^{(d-1)/2}x^{tj}
\]
satisfies \(v+v^*=C\), since \(C(dE-1)=-C\). If \(d=1\) the remaining summand is absent.

Reduce the \(C\)-summand modulo two, write \(1\) for its identity, and put \(T=J_m\), write \(\bar m=m\bmod2\), and set \(B=v(\bar m+TT^*)\). Then the vector
\[
                        (T,\ 1,\ B,\ 1+B)
\]
has coordinate sum \(T\) and norm sum \(TT^*+B+B^*=\bar m\). It lifts to an exact local solution while preserving all coefficients modulo two. At precision \(2^s\), \(s\ge1\), let \(e\) be the invariant divided norm error modulo two. Changing the second coordinate by \(2^s c\) changes the next digit by \(c+c^*\), since that coordinate remains one modulo two. Use \(c=ve\). This construction also works for even \(m\), and the second coordinate is a unit on the whole orbit.

For odd \(m\), solve (2) over the global field components with the previous representation theorem. At \(d'\mid q\) with \(d'>2\) the lattice is now \(\mathcal O_{E_{d'}}^4\) over \(K_{d'}\) with quadratic form \(\sum_i N_{E_{d'}/K_{d'}}(A_i)\). Its rank is eight and it is positive at every real place. At \(d'=1,2\) keep the four-square lattice over \(\mathbb Q\). At all places above two prescribe the solution of (2) just constructed modulo \(2q\). At every odd rational prime \(l\mid q\) choose a primitive four-square vector for \(m\) over \(\mathbb Z_l\) and prescribe that same constant vector in all components modulo the \(l\)-part of \(q\). These vectors remain primitive after extension. Away from \(2q\), the rank-eight form is unimodular since the cyclotomic extensions are unramified there. Over the odd residue field it represents every element nonsingularly, including zero, and these solutions lift. Its perpendicular to a nonzero norm vector is isotropic at any auxiliary odd place, since its dimension is seven. For the two real components use the hyperbolic-plane argument above.

The same auxiliary-prime square removal applies with \(p\equiv1\bmod 2q\) and both auxiliary primes outside \(2q\). The nontrivial odd-character local vector has a unit coordinate. In the trivial odd sector the sum of the four unshifted coordinates is one modulo two, and the shifts are units. Thus all the local representations for odd \(m\) may be taken primitive. Theorem 8 with its finite congruences supplies the integral field vectors for all sufficiently large odd \(m\). Fourier inversion again has denominator \(q\). The prescribed dyadic data give the coefficient parities. The constant vectors at odd primes dividing \(q\) make every inverse coefficient integral at those primes. This proves (2), including when \(\gcd(q,m)>1\).

For even \(m=2^v t\), \(t\) odd, doubling the binary words proves the grid assertion whenever \(t\) exceeds the fixed odd-length threshold. Squaring a \(q\)-th root still gives a \(q\)-th root. In the remaining finite set of odd parts \(t\), it suffices to treat \(v\ge b+1\). Write \(m=4^a s\), \(s=t\) or \(2t\), and fix \(z=2^a z'\) with \(z'\) an ordinary integral four-square vector of norm \(s\). In every field component whose conductor is a power of two take \(A=z\) globally. In the dyadic group algebra of the trivial odd sector this gives the correct parity: \(J_m(y)=0\bmod2\) for \(y^{2^b}=1\), and \(\sum z_i\) is even. For all other components use the rank-eight lattices above, with the nontrivial odd-sector local solution at two and this same constant vector \(z\) at each odd prime dividing \(q\). The latter vectors have bounded imprimitivity, since \(s\) runs over a finite set and \(2^a\) is a unit there. At every other odd place use a primitive vector. As auxiliary prime take one larger than \(2q\) and every possible \(s\); it has valuation zero in \(m\). Theorem 8 applies as \(m\) tends to infinity. The same inverse transform gives (2), which finishes all lengths.

Finally apply the theorem with \(q=\operatorname{lcm}(1,\ldots,k)\) and let \(k\) grow by increasing thresholds as before. All roots of orders up to \(k\) occur on that one grid. The same four words satisfy all the asserted equations.

## How many tests would suffice for a Hadamard matrix?

The integer polynomial
\[
 H(x)=x^{m-1}\left(\sum_iP_i(x)P_i(x^{-1})-4m\right)
\]
has degree at most \(2m-2\). If the four words pass every test of order at most \(B\), each of the distinct cyclotomic polynomials \(\Phi_j\), \(1\le j\le B\), divides \(H\). Hence
\[
                   \sum_{j\le B}\varphi(j)>2m-2
                   \quad\Longrightarrow\quad H=0 .
\]
The degree sum is \(3B^2/\pi^2+O(B\log B)\). This follows by counting the coprime pairs in the \(B\)-by-\(B\) square with Möbius inversion and using symmetry about the diagonal. Thus \(B=(\pi\sqrt{2/3}+\epsilon)\sqrt m\) suffices for any fixed \(\epsilon>0\) and large \(m\). Vanishing of \(H\) gives complementary aperiodic words. Folding modulo \(x^m-1\) gives the four sign circulants for the order-\(4m\) Goethals–Seidel array.

This degree count does not supply the necessary words at that cutoff. In the common-grid argument \(q=\operatorname{lcm}(1,\ldots,B)\); even \(q>m\) leaves some residue classes empty. The present sign-realization step uses the stronger capacity inequality \(\lfloor m/q\rfloor\ge 2\sqrt m\). To use the square-root cutoff, one would need to realize the prescribed evaluations jointly with much shorter words than that step allows, or find a stronger reason that the remaining polynomial vanishes.

### Combining two sets of class sums without prescribing their common refinement

Suppose two lists of class sums, at moduli \(a,b\), have already been constructed for one sign word of length \(m\). Each entry must have the parity of its class size. Write \(g=\gcd(a,b)\), \(r=a/g\), \(c=b/g\), \(l=\operatorname{lcm}(a,b)\). Within each shared class modulo \(g\), write \(s_i\) for the \(r\) row sums and \(t_j\) for the \(c\) column sums. They must have the same total \(S\). A sufficient condition for one binary word to realize both lists is
\[
 \max_{i,j}\left|\,s_i/c+t_j/r-S/(rc)\,\right|
                         \le \lfloor m/l\rfloor
\]
in every shared class.

Indeed the expression inside the absolute value defines signed cell totals with the prescribed margins. Each cell consists of one residue class modulo \(l\) by the Chinese remainder theorem, so its size \(n_{ij}\) is at least \(\lfloor m/l\rfloor\). If the signed cell total is \(u_{ij}\), then \((n_{ij}+u_{ij})/2\) gives fractional positive counts between zero and capacity. Their row and column sums are integers by parity. Integral flow on a bipartite network gives integer positive counts with exactly those margins and capacities. Fill the actual sites accordingly. Each of four words may be treated independently.

In Fourier applications the sums \(s_i,t_j,S\) have absolute value at most \(2\sqrt m\) by Fourier inversion whenever both profiles satisfy the norm equations and agree on the shared grid. Thus
\[
             l+2\sqrt m\,(a+b+g)\le m
\]
suffices. This follows by multiplying the preceding bound by \(grc=l\) and using \(\lfloor m/l\rfloor\ge m/l-1\). For instance, two coprime moduli below \(\sqrt m/5\) pass this capacity test for large \(m\), even when their product is of order \(m\). The lemma requires mutually compatible profiles at the two moduli. Producing those profiles uniformly at growing moduli, and realizing many such lists in the same words, remain separate steps.

## Error away from the grid

The same four words may also have total squared aperiodic autocorrelation error \(o(m^2)\). This additional estimate uses the [all-length upper bound on the modulus of a sign polynomial](https://github.com/openai/math/tree/main/preprints/Asymptotically-minimal-maxima-of-real-Littlewood-polynomials-September-23-2026). For fixed \(q\) start with four copies of such a word \(U\) of length \(m\). Each class sum of \(U\) is \(O(\sqrt m)\) by Fourier inversion on the grid. The target sums of the four constructed words are also \(O(\sqrt m)\), so the classes have enough signs of either kind to reach the targets with \(O_q(\sqrt m)\) flips in each word. Call the perturbation \(D\). Its uniform norm is \(O_q(\sqrt m)\) and its squared \(L^2\) norm is \(O_q(\sqrt m)\) by Parseval. Hence
\[
  \big\||U+D|^2-|U|^2\big\|_2
       \le(2\|U\|_\infty+\|D\|_\infty)\|D\|_2=O_q(m^{3/4}).
\]
Here Haar measure has mass one. The upper bound \(\|U\|_\infty^2\le(1+o(1))m\) and \(\int |U|^2=m\) imply \(\||U|^2-m\|_2=o(m)\) by bounding the fourth moment by \(m\|U\|_\infty^2\). Apply Parseval to the sum of the four powers after the flips. Enlarging the thresholds at each successive grid level preserves the little-oh estimate along the growing grid.

The [local arithmetic replay](../tests/test_fixed_fourier_interpolation.py) checks both the norm and the class parities through modulus \(256\) by direct convolution. For odd grid sizes and odd lengths, a [separate argument](aperiodic_growing_fourier_grid.md) also controls each individual word uniformly on the circle.
