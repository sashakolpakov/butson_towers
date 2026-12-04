# Gaussian quantiles for the scores of a Hadamard matrix

Let \(H\) be a real Hadamard matrix of order \(m\ge4\), normalized so
that its first row and column are all \(+1\). Choose \(x\) uniformly
from the sign words of length \(m\) with an odd number of minus signs.
Write \(\gamma,\Phi,\phi\) for standard Gaussian measure, its distribution
function and its density. For \(Y=Hx/\sqrt m\),
\[
 \mathbb E W_2^2\!\left(m^{-1}\sum_{i=1}^m\delta_{Y_i},\gamma\right)
       \le C\,\frac{1+\log\log m}{m}.                                      \tag{1}
\]
The constant is absolute. More generally, choose any fixed set of
\(\ell\) rows, give them any fixed signs, and let \(\nu\) be the
empirical measure of their scores. Then
\[
 \mathbb E W_2^2(\nu,\gamma)
       \le C\left(\frac{1+\log\log(\ell+3)}{\ell}+\frac1m\right).             \tag{2}
\]

This estimates the error in sorting scores against a deterministic
list. If \(s_1\le\cdots\le s_\ell\) are the selected scores and
\(z_j=\Phi^{-1}((j-1/2)/\ell)\), then
\[
       \ell^{-1}\sum_{j=1}^{\ell}(s_j-z_j)^2\le 2W_2^2(\nu,\gamma).
\]
Indeed, on at least half of \(((j-1)/\ell,j/\ell)\), the distance
from \(s_j\) to \(\Phi^{-1}(u)\) is at least \(|s_j-z_j|\), by
monotonicity. Integration over the bins gives the inequality by the
one-dimensional quantile formula.

## One score and two scores

Let \(p_M(r)=2^{-M}\binom M{(M+r)/2}\) on its support, and zero
otherwise. Every row of \(H\) has an even number of minus signs since
\(4\mid m\) and every row after the first is balanced. Negating a
whole row preserves this parity. Thus the raw score \(\sqrt m\,Y_i\)
has mass \(P_r=2p_m(r)\) on \(r\equiv2\pmod4\). For two distinct rows
the mass at \(r,s\) on this grid is
\[
       P_{r,s}=2p_{m/2}\big((r+s)/2\big)\,p_{m/2}\big((r-s)/2\big).
\]
Before conditioning, the half sums over the coordinates where the
rows agree and where they disagree are independent. Their sum and
difference give the two scores. Conditioning on odd weight doubles
the probabilities on the displayed grid. In particular the joint
law is unchanged by any choice of the two row signs.

Put \(R=\sqrt{12\log\ell}\). It suffices to consider large \(\ell\),
since every score has bounded second moment by conditioning a
Rademacher sum on an event of probability \(1/2\).
Write \(u=r/\sqrt m,\ v=s/\sqrt m\) and \(\Delta=4/\sqrt m\).
Uniformly for \(|u|,|v|\le 2R\), Stirling's formula gives
\[
 \begin{split}
 P_r &= \Delta\phi(u)\left(1+O((1+u^4)/m)\right),\\
 P_{r,s} &= P_rP_s\left(1+O((1+u^4+v^4)/m)\right).                        \tag{3}
 \end{split}
\]
For the second line the standardized arguments of the two half sums
are \((u+v)/\sqrt2,(u-v)/\sqrt2\). Their squared sum is \(u^2+v^2\),
and the lattice factors agree on both sides. Expanding the logarithm
of \(p_M(z\sqrt M)/(2\phi(z)/\sqrt M)\) gives an error of
\(O((1+z^4)/M)\) for \(|z|=O(\sqrt{\log M})\).
The polynomial dependence on \(u,v\) in (3) matters when summing tails.

## The empirical distribution function

Write \(q(t)=1-\Phi(t)\) and \(b(t)=\Pr(Y_i>t)\), using the signed
score if the row was negated. For \(0\le t\le R\),
\[
 \begin{split}
 |b(t)-q(t)|
   &\le C q(t)\left(\frac{1+t}{\sqrt m}+\frac{(1+t)^4}{m}\right)
            +C\ell^{-24},\\
 \left|\Pr(Y_i>t,Y_j>t)-b(t)^2\right|
   &\le C\,q(t)^2(1+t)^4/m+C\ell^{-24}\qquad(i\ne j).                     \tag{4}
 \end{split}
\]
For the first bound, the Gaussian grid sum above \(t\) lies between
the Gaussian tails at \(t+\Delta\) and \(t-\Delta\) up to an error
of \(O(\Delta\phi(t))\) at the origin. This follows by upper and lower
rectangles for the decreasing density on the positive half-line.
Its difference from \(q(t)\) is \(O(\Delta(1+t)q(t))\), since
\(\phi(t)/q(t)\le C(1+t)\) and \(R\Delta=o(1)\).
To sum with weight \(1+u^4\) on \(t<u\le2R\), compare each grid
point with its adjacent interval of length \(\Delta\). Integrating the
Gaussian tail moment by parts bounds the sum by \(C(1+t)^4q(t)\).
Applying (3) gives the first line of (4).
On the square \(t<u,v\le2R\) the same bound on the weighted grid sum
applied to each coordinate gives the second line. Discarding scores
above \(2R\) in either calculation costs \(O(e^{-2R^2})\), by the
Rademacher tail bound with a factor two for conditioning. The same
tail bound holds for the Gaussian.

Clip each score to \([-R,R]\), and write \(F\) for the empirical
distribution function after clipping. For \(0\le t<R\), \(1-F(t)\)
is the proportion of scores above \(t\). The sum of the individual
indicator variances divided by \(\ell^2\) is at most \(b(t)/\ell\).
Bounding the covariances and the squared bias with (4) gives
\[
       \mathbb E(F(t)-\Phi(t))^2
       \le C\left(\frac{q(t)}{\ell}
               +\frac{(1+t)^8q(t)^2}{m}+\ell^{-24}\right).                  \tag{5}
\]
Reflection of the sign word preserves its odd weight, so the same
bound applies at \(-t\) off the score lattice. Values at those
finitely many points do not affect the integral below.

For any probability law with distribution function \(F\), Jourdain's
one-dimensional inequality bounds its squared distance from
\(\gamma\) by \(4\int_{\mathbb R}(F-\Phi)^2/\phi\). It applies to
the clipped empirical measure, including the atoms at its endpoints.
[Jourdain, Proposition 1.4](https://doi.org/10.1214/ECP.v17-2115)

On \([0,R]\), \(q(t)/\phi(t)\le C/(1+t)\), while
\((1+t)^8 q(t)^2/\phi(t)\) is integrable on the full half-line.
The last term in (5) contributes at most \(CR\ell^{-24}e^{R^2/2}\).
Beyond \(R\) the integrand is \(q(t)^2/\phi(t)\), with integral
\(O(e^{-R^2/2})\). The expected squared distance of the clipped law
is therefore \(O((1+\log(1+R))/\ell+1/m)\). Coupling each original
score to its clipped value costs at most \(Ce^{-R^2/2}\) in expected
mean square, by integrating its tail bound. The triangle inequality
for \(W_2\) now gives (2), and taking all \(m\) rows gives (1).
