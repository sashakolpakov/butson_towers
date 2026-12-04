# A periodic approximation to prime weights on the progression \(4u+3\)

Fix \(A>0\). Let \(x\) tend to infinity, \(P=x^{1/2+o(1)}\), and let
\(I\) be an interval of length \(U\ge P/(\log x)^A\) whose endpoints
are between fixed positive multiples of \(P\). Put
\[
 z=(\log x)^{7/10},\qquad W=\prod_{2<p\le z}p,\qquad
 \Omega(u)=\frac W{\varphi(W)}{\bf1}_{(4u+3,W)=1}.
\]
With \(e(t)=\exp(2\pi i t)\) and \(\Lambda\) the von Mangoldt function,
we have uniformly in \(I\)
\[
 \sup_{\alpha\in\mathbb R}
 \left|\sum_{u\in I\cap\mathbb Z}
 \left(\frac{\Lambda(4u+3)}2-\Omega(u)\right)e(\alpha u)\right|
 \ll_A \frac U{(\log x)^{7/10}}
 =o\!\left(\frac U{\sqrt{\log x}}\right).                       \tag{1}
\]
The implied constant may also depend on the fixed endpoint bounds.
The restriction to primes, replacing \(\Lambda(4u+3)\) by
\(\log(4u+3)\,{\bf1}_{4u+3\text{ prime}}\), satisfies the same estimate.
The total weight of higher prime powers up to \(O(P)\) is
\(O(\sqrt P\,\log^2 P)\).

## Comparison on all integers

Write \(L=\log P\), \(D=2W\), and
\(F(m)=D\,{\bf1}_{(m,D)=1}/\varphi(D)\). We prove that for any
interval \(J\) with endpoints \(\asymp P\) and length
\(P/L^A\ll V\ll P\),
\[
 \sup_\theta\left|\sum_{m\in J\cap\mathbb Z}
                       (\Lambda(m)-F(m))e(\theta m)\right|\ll_A V/z.   \tag{2}
\]
Chebyshev's estimate gives \(\log D=O(z)=o(\log P)\).
The normalized Fourier coefficient of \(F\) at a reduced fraction
\(a/q\) on the grid \(D^{-1}\mathbb Z/\mathbb Z\) is
\(\mu(q)/\varphi(q)\). Indeed, \(q\mid D\), and the average of
\(e(am/q)\) over the units modulo \(D\) is its average over the
units modulo \(q\). The latter Ramanujan sum is \(\mu(q)\) before
division by \(\varphi(q)\).

Use the expansion of \(F(m)\) in the characters \(e(-am/q)\), and
choose the grid point nearest to \(\theta\) modulo one. All the
other grid points together contribute \(O(D\log(2D))\) to the
interval sum. In fact their coefficients have absolute value at most
one, and the geometric sum at distance \(\delta>0\) is bounded by
\(1/(2\delta)\). Summing over the grid points in order of distance
gives the claim. This error is \(P^{o(1)}\).

Fix \(B>2A+12\). On a major arc write \(\theta=a/q+\beta\), with
\((a,q)=1\), \(q\le L^B\) and \(|\beta|\le 2L^B/P\). For every
fixed \(C>0\) the Siegel–Walfisz theorem and partial summation give
\[
 \sum_{m\in J\cap\mathbb Z}\Lambda(m)e(\theta m)
  =\frac{\mu(q)}{\varphi(q)}\int_J e(\beta t)\,dt+O_{B,C}(P L^{-C}).
                                                               \tag{3}
\]
To see the uniformity, apply the progression estimate in each reduced
class modulo \(q\) at endpoints \(\asymp P\). The losses from the
number of classes and from partial summation are at most
\(q(1+2\pi V|\beta|)\), a fixed power of \(L\). Prime powers in
nonunit classes have bases dividing \(q\) and total weight
\(O(\log(2q)\log P)\). [Walfisz, *Zur additiven Zahlentheorie II*](https://doi.org/10.1007/BF01218882) · [Vaughan, *The Hardy–Littlewood Method*, 2nd ed., Chapter 3, Lemma 3.1](https://doi.org/10.1017/CBO9780511470929)

If \(q\mid D\), then \(a/q\) is the nearest grid point for large
\(P\), since \(D L^B/P=o(1)\). Its contribution agrees with (3)
up to \(O(1+V|\beta|)\), the error from replacing the interval
integral by the sum of \(e(\beta m)\). If \(q\nmid D\), the distance
from \(a/q\) to the grid is at least \(1/(qD)\). For large \(P\),
the nearest point contributes \(O(qD)\). In this case the main term
in (3) vanishes unless \(q\) is squarefree. A squarefree \(q\nmid D\)
has a prime divisor \(p>z\), so \(1/\varphi(q)\le1/(p-1)\ll1/z\).
This proves (2) on the major arcs.

Elsewhere, Dirichlet approximation with cutoff \(\lfloor P/L^B\rfloor\)
gives \((a,q)=1\), \(L^B<q\le P/L^B\), and
\(|\theta-a/q|\le 1/q^2\). For each endpoint \(y\asymp P\),
Vaughan's estimate bounds the sum of \((\log p)e(\theta p)\) over
primes \(p\le y\) by
\[
       O\!\left(L^4(Pq^{-1/2}+P^{4/5}+\sqrt{Pq})\right).
\]
Subtract the two endpoint sums and include higher prime powers.
The result is \(O(P L^{4-B/2})\), which is \(o(V/z)\).
[Vaughan, *The Hardy–Littlewood Method*, 2nd ed., Chapter 3, Theorem 3.1](https://doi.org/10.1017/CBO9780511470929)

For \(F\), let \(a'/q'\) be the nearest grid point in lowest terms.
If \(q'>L^B\), its contribution is \(O(V/\sqrt{q'})\) by the
elementary bound \(\varphi(q')\ge\sqrt{q'/2}\). If \(q'\le L^B\),
the minor-arc hypothesis puts this point at distance greater than
\(2L^B/P\). The geometric sum is then \(O(P/L^B)\). Together with
the error from the other grid points, both estimates give \(o(V/z)\).
This completes the proof of (2).

## Restricting to the progression

Take \(J=4I+3\), of length \(4U\). On \(m=4u+3\) we have
\(F(m)=2\Omega(u)\), since \(D=2W\) and \(W\) is odd. Also
\(e(\alpha u)=e(-3\alpha/4)e(\alpha m/4)\). Expanding
\({\bf1}_{m\equiv3\bmod4}=\tfrac14\sum_{j=0}^3e(j(m-3)/4)\)
expresses the sum in (1), up to its factor \(1/2\) and a unit phase,
as an average of four sums from (2), with frequencies
\((\alpha+j)/4\) and coefficients of absolute value one. Applying
(2) to each finishes the proof.
