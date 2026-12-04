# A real fourth word with prescribed endpoint sums

For each sufficiently large odd \(m\), one can choose three sign polynomials \(P_1,P_2,P_3\) of length \(m\) so that
\[
 Q(z)=4m-\sum_{j=1}^3P_j(z)P_j(z^{-1})
\]
has a real polynomial factor \(Q(z)=D(z)D(z^{-1})\). It satisfies \(Q(z)=(1+o(1))m\) uniformly on the unit circle. The fourth polynomial has degree \(m-1\), endpoint coefficient product \(-1\), and evaluations at \(1,-1\) that agree with those of a binary word of length \(m\). The proof uses the two-sided, all-length theorem in the [October 2026 ultraflat Littlewood preprint](https://github.com/openai/math/tree/main/preprints/Ultraflat-real-Littlewood-polynomials-October-5-2026).

## Choosing the two sets of sums

Take a sign polynomial \(U\) of length \(m\) with \(|U(z)|=(1+o(1))\sqrt m\) uniformly on the circle. Change the global sign to make \(U(1)>0\), and put \(s=\operatorname{sgn} U(-1)\). Choose the largest nonnegative \(z_0<\sqrt m\) congruent to zero modulo four when \(m\bmod8\) is \(1,3,5\), and to two modulo four when it is \(7\). Thus \(0<m-z_0^2\le8\sqrt m\). This difference is odd and congruent to \(1,3,\) or \(5\) modulo eight. By the three-square theorem it equals \(z_1^2+z_2^2+z_3^2\), where \(|z_j|=O(m^{1/4})\) for \(j>0\), and at least one of the three is odd.

Use the symmetric Walsh matrix
\[
 W=\begin{pmatrix}
 1&1&1&1\\1&-1&1&-1\\1&1&-1&-1\\1&-1&-1&1
 \end{pmatrix}.
\]
The four entries of \(g=Wz\) are odd, equal to \(\sqrt m+O(m^{1/4})\), and have squared sum \(4m\). For any length-\(m\) sign word with evaluations \(a,b\) at \(1,-1\), the even-position sum is \((a+b)/2\) and the odd-position sum is \((a-b)/2\), indexing from zero. Since there are \((m+1)/2\) even positions and \((m-1)/2\) odd ones, we need \(b\equiv\delta a\bmod4\), where \(\delta=1\) for \(m\equiv1\bmod4\) and \(\delta=-1\) otherwise. Conversely this congruence and the two bounds on class sums suffice.

If \(s=\delta\), take \(g'=sg\). Otherwise negate one odd \(z_j\) with \(j>0\) to get \(\hat z\), and take \(g'=sW\hat z\). Negation adds two modulo four in each Walsh output, which sends an odd entry to its negative modulo four. Thus \(g'_j\equiv\delta g_j\bmod4\) in both cases. Also \(\sum (g'_j)^2=4m\) and \(g'_j=s\sqrt m+O(m^{1/4})\). All four pairs of evaluations are attainable by length-\(m\) sign words since their two class sums are \(O(\sqrt m)\).

## The spectral factor

Start three copies of \(U\). In each copy fix the coefficients of \(1\) and \(z^{m-1}\) to give endpoint products \(+1,+1,-1\), respectively. In copy \(j\) change as many of the other signs in each parity class as needed to reach evaluations \(g_j,g'_j\). The discrepancies in the two class sums are even and \(o(\sqrt m)\). Initially each class contains a linear number of each sign, because its size is asymptotic to \(m/2\) and its sum is \(O(\sqrt m)\). Thus the adjustments exist, change \(o(\sqrt m)\) coefficients, and perturb the polynomial uniformly by \(o(\sqrt m)\). Call the resulting polynomials \(P_j\). They retain \(|P_j|=(1+o(1))\sqrt m\), so \(Q\) is positive on the whole circle and \(Q=(1+o(1))m\) there. The two sum-of-squares identities give \(Q(1)=g_4^2\) and \(Q(-1)=(g'_4)^2\), with the four outputs numbered from one.

The real Fejér–Riesz factorization gives \(Q=D(z)D(z^{-1})\). To see this directly, \(H(z)=z^{m-1}Q(z)\) is real, reciprocal, and has no zero on the unit circle. Its leading and constant coefficients equal \(-1\). Select the roots inside the circle, with their multiplicities, to form a monic degree-\((m-1)\) polynomial. Its coefficients are real by conjugation. Its product with its reverse has the same roots as \(H\). Evaluating at \(1\) makes their scalar ratio positive, so a real rescaling gives \(D\). Its outer coefficient product equals that of \(Q\), namely \(-1\).

Take the global sign of \(D\) to give \(D(1)=g_4\). Since \(H(0)=-1\) while \(H(1)>0\), there is a real root \(r\in(0,1)\). If needed replace one factor \(z-r\) of \(D\) by \(1-rz\). The factors have identical modulus on the unit circle and agree at \(1\); they take opposite values at \(-1\). This gives \(D(-1)=g'_4\) as well.

## The integer condition

At \(z=i\), an integral fourth word would give \(Q(i)=a^2+b^2\) for integers \(a,b\). One can arrange that a fourth binary reference word simultaneously realizes the required squared moduli at \(1,-1,i,-i\), while retaining the real spectral factor above. One can also deliberately choose three words satisfying the endpoint and positivity conditions for which \(Q(i)\equiv3\bmod9\), ruling out even a rational fourth factor. Both constructions work at every sufficiently large odd length. [Proof at the fourth roots of unity](aperiodic_gaussian_evaluation.md)

The [integer factor test](aperiodic_fourth_word.md) determines whether a given triple admits a single fourth sign word at all displacements. The existence of an accepting triple for every sufficiently large odd \(m\) remains open.
