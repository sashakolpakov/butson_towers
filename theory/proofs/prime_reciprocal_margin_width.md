# Choosing a Paley width with a prescribed fractional remainder

Let \(4\mid n\), put \(B=n^{2/3}\), and fix \(A,C>0\). Suppose \(T\) is
a power of two and \(1\le T,L\le(\log n)^A\). Put \(Q=4T\) and
\(\epsilon=(\log n)^{-C}\). As \(n\to\infty\), the number of primes
\(p\) satisfying all three conditions
\[
  B\le b=p+1\le 2B,\qquad p\equiv n-1\pmod Q,\qquad
  \left\{\frac{n-b}{Lb}\right\}\in[\epsilon,2\epsilon)
\]
is
\[
          (1+o(1))\,\frac{\epsilon B}{\varphi(Q)\log B}.          \tag{1}
\]
The error is uniform in \(T,L\). In particular there is such a width
at every sufficiently large admissible order. The congruence gives
\(p\equiv3\pmod4\) and \(b\equiv n\pmod{4T}\). If
\(k=\lfloor(n-b)/(Lb)\rfloor\), its remaining width satisfies
\(\epsilon Lb\le n-b-kLb<2\epsilon Lb\).

## The exponential sum

Write \(e(t)=\exp(2\pi i t)\). Fix \(D>0\). For \(1\le h\le(\log B)^D\)
put \(Y=hn/L\) and \(F=Y/B=B^{1/2+o(1)}\). Uniformly for any Dirichlet
character \(\chi\bmod Q\) and any interval \(J\subset[B-1,2B]\),
\[
       \sum_{r\in J}\Lambda(r)\chi(r)e(Y/r)
                               \ll B^{9/10+o(1)}.                \tag{2}
\]
Here \(B^{o(1)}\) absorbs fixed powers of \(\log B\) and the usual divisor
bound. Replacing \(r\) in the phase denominator by \(r+1\) changes the
sum by \(O(B^{1/2+o(1)})\), since each exponential changes by at most
\(2\pi Y/(r(r+1))\).

Take \(U=V=B^{1/5}\). With subscripts indicating restrictions of
arithmetic functions, Vaughan's identity reads
\[
 \Lambda=\mu_{\le U}*\log-\mu_{\le U}*\Lambda_{\le V}*1
             +\Lambda_{\le V}+\mu_{>U}*1*\Lambda_{>V}.
\]
It follows from \(\log=1*\Lambda\) and \(\mu*1=\delta_1\).
The third term vanishes on \(J\). The first two are sums over \(r=mk\)
with \(m\le UV\), a divisor-bounded coefficient at \(m\), and weight
\(1\) or \(\log k\) at \(k\). In the last term group \(\mu_{>U}*1\)
as one coefficient. Both variables exceed \(B^{1/5}\), and both
coefficients are bounded by \(B^{o(1)}\).

For the first two terms fix \(m\) and put \(K=B/m\). On the permitted
interval \(k\asymp K\) the phase \(Y/(mk)\) has second derivative
comparable to \(F/K^2\). Split \(k\) by residue modulo \(Q\) to make
\(\chi(k)\) constant. In each residue the second derivative with
respect to the progression index is comparable to \(FQ^2/K^2\).
The second-derivative estimate, summed over the \(Q\) residues, gives
\(O(Q\sqrt F+K/\sqrt F)\), also on any subinterval. Partial summation
treats \(\log k\). Summing over \(m\le B^{2/5}\) gives
\[
        B^{o(1)}(B^{2/5}Q\sqrt F+B/\sqrt F)
                                          \le B^{3/4+o(1)}.
\]
We use the bound \(O(|I|\sqrt\lambda+1/\sqrt\lambda)\) when the
absolute second derivative on \(I\) is comparable to \(\lambda\).
[Graham and Kolesnik, Theorem 2.2](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=8)

For the last term split into dyadic rectangles and call the longer side
\(M\), the shorter \(K\). Thus \(MK\asymp B\), \(M\gg B^{1/2}\) and
\(K\gg B^{1/5}\). Absorb the two character factors into the
coefficients. Cauchy's inequality in the \(M\) variable removes its
coefficient at a cost \(\sum_{m\asymp M}|a_m|^2\le MB^{o(1)}\).
Upon expanding the other square, equal short indices contribute
\(O(B^{o(1)}KM)\) inside this factor. For two short indices
\(k,k'\) at distance \(d\ge1\), the remaining long sum has phase
\(Y(1/k-1/k')/m\). Its absolute second derivative is comparable to
\(Fd/(KM^2)\). The constraints \(mk,mk'\in J\) intersect the dyadic
long range in one interval. Hence the absolute value of this sum is
\[
       O\!\left(\sqrt{Fd/K}+M\sqrt{K/(Fd)}\right).
\]
There are \(O(K)\) pairs at each distance. Summing for \(1\le d\ll K\),
each bilinear sum \(S\) therefore satisfies
\[
       \frac{|S|^2}{(MK)^2}
       \ll B^{o(1)}
           \left(\frac1K+\frac{\sqrt F}{M}+\frac1{\sqrt F}\right)
       \le B^{-1/5+o(1)}.
\]
There are \(O((\log B)^2)\) rectangles. This proves (2).

## Counting the primes

The residue \(n-1\) is odd and hence coprime to \(Q\). Character
orthogonality transfers (2) to its progression. Restrict now to
\(B\le r+1\le2B\). Removing proper prime powers costs at most
\(B^{1/2+o(1)}\). In the original phase \(h(n-b)/(Lb)\) the extra
constant \(-h/L\) just multiplies the sum by a unit complex number.
Thus (2) bounds every required positive Fourier mode with weight
\(\log p\). At frequency zero, Siegel–Walfisz gives the total weight
\(W=(1+o(1))B/\varphi(Q)\), uniformly for our logarithmic moduli.
[Siegel–Walfisz, stated in Theorem 2.1](https://doi.org/10.1017/prm.2024.96)

For the weighted distribution, the Erdős–Turán inequality bounds
the absolute difference between the weight in any interval \(I\)
and \(|I|W\) by
\[
       O\!\left(W/H+B^{9/10+o(1)}
                         \sum_{h\le H}\frac1h\right).
\]
Its trigonometric majorants and minorants apply to any nonnegative
weights. Choose \(H=\lceil(\log B)^{C+2}\rceil\), using (2) with
\(D=C+3\). Both errors are \(o(\epsilon W)\).
For \(I=[\epsilon,2\epsilon)\) the weight is
\((1+o(1))\epsilon W\). Since every counted prime has
\(\log p=\log B+O(1)\), division by \(\log B\) yields (1).
[Erdős and Turán, *On a problem in the theory of uniform distribution*](https://users.renyi.hu/~p_erdos/1948-03.pdf)

One can also prescribe an interval of length at least \(B^{-1/10+\eta}\)
for any fixed \(\eta>0\). With \(H=\lfloor B^{1/10}\rfloor\), the
whole Fourier range has \(B^{1/2-o(1)}\le F\le B^{3/5}\). The first
two Vaughan terms are still \(O(B^{3/4+o(1)})\). In the bilinear
bound, \(\sqrt F/M\ll B^{-1/5}\) and the other terms retain their
previous bounds. The denominator change costs \(O(B^{3/5+o(1)})\).
Thus every nonzero mode is \(O(B^{9/10+o(1)})\), giving total
discrepancy \(O(B^{9/10+o(1)})\), which is \(o(|I|W)\) in this range.
