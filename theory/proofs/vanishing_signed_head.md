# A perpendicular row whose rational head converges to a sign word

Let \(a<b\) be Hadamard orders, \(d=b-a\), with
\[
              d=o(a),\qquad \log(a/d)=o(\log a).
\]
For **any** order-\(a\) and order-\(b\) Hadamard matrices \(A,H\), one
can take \(a\) distinct rows of \(H\), sign and order them to form
\(B\), and find sign words \(z,y\) of lengths \(a,b\) and a rational
word \(x\) of length \(a\) such that
\[
              Ax+By=0,\qquad \|x\|^2=a,\qquad \|x-z\|^2=o(1).          \tag{1}
\]
The convergence is uniform in the matrices. The randomized procedure
below achieves vanishing distance with probability tending to one.
In particular (1) holds at
every sufficiently large multiple of four \(n=a+b\) with a choice
\(d\asymp n/\log n\). For this choice the proof gives
\(\|x-z\|^2=O((\log n)^{-1/12})\).

The row \((x,y)\) has squared norm \(n\) and is perpendicular to all
\(a\) rows of \([A\ B]\). Rounding each head entry to the nearer sign
recovers \(z\) for all sufficiently large orders. The signed row
\((z,y)\) fails to be perpendicular to at most
\(a\|x-z\|^2/16=o(a)\) native rows. A signed extension would require
this count to vanish. The narrower gap \(d\asymp n^{21/40}\) gives
bounded squared distance. [Bounded-distance result](bounded_signed_head.md)

At \(d\asymp n/\log n\) a different sampling law biases selected
scores of the larger donor. It produces an exactly perpendicular sign
row with probability tending to one. The estimate below concerns
independent uniform odd-weight inputs.
[Exact extension with a biased suffix](donor_independent_sign_extension.md#capping-the-planting-energy-for-wider-gaps)

## The gap and the two score lists

To obtain the claimed split at every large \(4\mid n\), put
\(x_0=3n/4\), \(h=x_0^{21/40}\), and
\(y_0=\lfloor n/2-n/\log n\rfloor-2\).
The prime-in-progression estimate for the near-half split applies
uniformly with \(x_0/2\le y_0<x_0\). With the same dyadic modulus
\(Q\), it gives a prime \(p\equiv n-1\bmod Q\) in \((y_0-h,y_0]\).
The orders \(a=p+1\) and \(b=n-a\) follow from Paley's construction
and the dyadic grid. Their difference is \((2+o(1))n/\log n\).
[Prime estimate and dyadic grid](partial_row_join.md) ·
[Alweiss and Luo, Theorem 2.3](https://arxiv.org/pdf/1707.05437#page=8)

Normalize the two donors. Draw \(z,y\) independently from the respective
uniform odd-weight sign words. All absolute scores
\(|(Az)_i|, |(Hy)_j|\) belong to the levels \(4j+2\), \(j\ge0\).
We can oppose each target score by signing its assigned donor row.
Undoing the donor normalizations transports the words and row choices.
Write \(P_m(s)\) for the one-row probability of absolute score \(s\)
at order \(m\), four times its ordinary binomial point mass on the
positive grid. Put \(\lambda=d/(8b)\). Independently retain each donor
row of observed score \(s\) with probability
\[
                     \pi(s)=\frac{(1+\lambda)aP_a(s)}{bP_b(s)} .
\]
The ratio is maximized at \(s=2\) by comparing successive binomial
masses, and \(aP_a(2)/(bP_b(2))=\sqrt{a/b}(1+O(1/a))\). Thus these
are probabilities for all sufficiently large \(a\). Every expected
retained count is \(1+\lambda\) times the corresponding target mean.
[Thinning and pair estimates](bounded_signed_head.md#two-score-lists-with-the-same-expected-profile)

Put \(L=\lfloor\sqrt a/20\rfloor\) and reserve levels \(L\le j\le8L\).
With probability tending to one, every reserved level has at least
\(c\sqrt a\) targets and at least \(c\lambda\sqrt a\) more retained
donors than targets for an absolute \(c>0\). Indeed the unthinned
counts in either source have means \(\mu\asymp\sqrt a\) there. Their
fourth centered moments are \(O(a(\log a)^2)\) by the individual-level
moment bound. The probability of an error greater than
\(c_1\lambda\sqrt a\) at one level is
\(O((\log a)^2/(a\lambda^4))\) for each fixed \(c_1>0\).
Conditional on the unthinned count, the retained donor count is
binomial. When the original count is within the stated range the
probability of a further error at the same scale is
\(O(\exp(-c_2\lambda^2\sqrt a))\). Choose \(c_1\) small relative to
the minimum of \(\mu/\sqrt a\) and sum the bounds over \(O(\sqrt a)\)
levels, using \(\lambda=a^{-o(1)}\). Match every target in the band
exactly for now and keep the surplus donors for the norm correction.
[Fourth moment for absolute counts](sign_row_histograms.md#counts-at-individual-levels)

## Matching outside the reserved band

Add independent uniform displacements on \([-2,2]\) to the raw scores
in each list. The cell of level \(4j+2\) is \([4j,4j+4]\). In units
of \(\sqrt a\), let \(g\) be the target marginal density after this
displacement. On that cell it has constant value
\(P_a(4j+2)\sqrt a/4\). The two expected profiles are now exactly
proportional even on fractions of one cell. We only use the
displacements outside the reserved band.

Set
\[
 \epsilon=\frac{32(\log(1/\lambda)+\log\log a)}{\log a},
 \qquad w=a^{-\epsilon/8}.
\]
Take \(T,R\) to be the cell edges nearest
\(\sqrt{(2-\epsilon)\log a},\sqrt{2\log a}\), respectively, in the
standardized units. The gap assumptions give \(\epsilon\to0\) and
\(\epsilon\log a\to\infty\). Partition \([0,T]\) outside the reserved
cells into bins of lengths between \(w/2\) and \(2w\), with endpoints
at cell edges, possible since \(w\sqrt a\to\infty\). Use \([T,R]\)
as one tail bin. Write \(\phi\) for the standard normal density and
\(q(t)=\int_t^\infty\phi\). The local binomial estimate gives
\(g(t)\asymp\phi(t)\) on \([0,2R]\), uniformly with absolute constants.
On each short bin the ratio of the largest density to the smallest
is bounded since \(Tw=o(1)\). With probability tending to one neither
list has scores past \(R\). Indeed the expected count there is
\(O(aq(R))+o(1)=O(1/\sqrt{\log a})\) for each list, by the local
estimate to \(2R\) and the sign-sum bound past \(2R\).
[Marginal and joint lattice estimates](scalar_hadamard_scores.md#one-score-and-two-scores)

Write \(p(J)=\int_Jg\) and \(N(J)\) for the count of either list in an
interval \(J\subset[0,R]\). Its expectation is \(c_U a p(J)\), where
\(c_U=1\) or \(1+\lambda\). The relative error of the two-row joint
lattice mass from the product at standardized arguments \(s,t\) is
\(O((1+s^4+t^4)/a)\). Summing over signs establishes the same bound
for the absolute scores. Independent thinning and independent
displacements preserve the estimate, allowing shifts of at most
\(2/\sqrt a\) in its arguments. Thus the diagonal variances and the
sum of pair covariances give
\[
 \operatorname{Var}N(J)\le C a\left[p(J)+
                  p(J)\int_J(1+s^4)g(s)\,ds\right].                    \tag{2}
\]
The minimum short-bin mass is \(\gg a^{-1+\epsilon/2}w\), and the
tail bin has mass comparable to \(q(T)\). By Chebyshev's inequality
the probability that any count deviates by more than
\(\lambda ap(I)/4\) from its own mean is at most a constant times
\[
 (1+T/w)\left[\frac1{\lambda^2 a^{3\epsilon/8}}+
                   \frac{(\log a)^2}{a\lambda^2}\right]=o(1).
\]
In particular every bin has enough donors and both counts are
comparable to \(ap(I)\). Denote by \(\mathcal G\) the intersection
of these events, the reserved level bounds and the absence of scores
past \(R\).

In a bin with \(k\) targets and \(N\) donors, select donor ranks
\(\lfloor(j-1/2)N/k\rfloor+1\) for \(1\le j\le k\), and match in
order using the displaced scores. On \(\mathcal G\), \(1\le N/k\le2\)
for large \(a\). On any initial or final part of the bin the selected
empirical proportion differs from the original donor proportion by
at most \(1/k\). We keep the physical row assignments when removing
the displacements.

Use the reference density \(g/p(I)\) within each bin \(I\). If \(F\)
is a distribution function in the bin and \(F_0\) is the reference
distribution function, the one-dimensional transport bound gives
\[
               W_2^2(F,F_0)\le4p(I)\int_I(F-F_0)^2/g .
\]
It permits empirical atoms and a positive piecewise-constant
reference density. For example, interpolate the distribution
functions with weight \(1-(1-v)^2\) on \(F\). Differentiating the
quantiles in \(v\) and using the lower bound
\((1-v)^2g/p(I)\) on the interpolated density gives the inequality
first for smooth densities. Approximation on the finite interval
gives this version since \(g\) is bounded above and below on each
such bin. [Jourdain, Proposition 1.4](https://doi.org/10.1214/ECP.v17-2115)

A bin contributes \(kW_2^2\) to the raw mean squared cost. Multiplying
by \(a\) to undo the standardization cancels the division by \(a\)
for the mean over the entire target. For either list let \(N_U\)
count its original entries in the bin before midpoint selection.
For an initial or final part \(J\) with endpoint \(t\), put
\(\theta=p(J)/p(I)\). Its squared distance to the reference,
multiplied by \(k\) and averaged on the good event (with the event
indicator), is at most
\[
 \frac C a\int_I
    \frac{\mathbb E(N_U(J)-\theta N_U(I))^2+1}{g(t)}\,dt .              \tag{3}
\]
Indeed \(kp(I)/N_U(I)^2\ll1/a\) on \(\mathcal G\), and the added
constant bounds the rank error in the count. The count difference has
mean zero exactly. Its unconditional second moment bounds the
expectation on \(\mathcal G\), even though the event and rank
selection depend on the observed scores.

On the short bins (2) bounds this count moment by
\(Ca[p(I)+(\log a)^2p(I)^2]\). Since \(p(I)/g(t)\ll w\), summing
the first term in (3) costs \(O(Tw)\) and the second
\(O((\log a)^2w^2)\). In the tail take \(J=[t,R]\). The count
moment is \(O(a[q(t)+(1+t)^4q(t)^2])\). The full-bin variance
is multiplied by \(\theta^2\ll(q(t)/q(T))^2\), and
\(\int_t^R (1+s^4)g(s)\,ds\ll(1+t)^4q(t)\).
The first integral then costs \(O(\log(R/T))=O(\epsilon)\) by the
normal tail bound. The integral of \((1+t)^4q(t)^2/g(t)\) on this bin
is \(a^{-1+o(1)}\). Finally the added ones from all bins cost
\[
          O\left(a^{-1}\int_0^R e^{t^2/2}\,dt\right)
                     =O((\log a)^{-1/2})
\]
by splitting at \(R/2\) and using the exponential slope on
\([R/2,R]\). Therefore the triangle inequality through the reference
in each bin gives expected raw mean squared matching cost on
\(\mathcal G\) at most \(C h_a\), where
\(h_a=\epsilon+(\log a)^{-1/2}\). The reserved band contributes zero
raw cost and was excluded from the displacement calculation.

Undo the displacements with the assignments fixed. If a target is
farther than \(u\) from its cell boundaries and its partner's displaced
score is within \(u\), their raw levels coincide. Without any
conditioning, the expected fraction of targets within \(u\) of a
boundary is at most \(u/2\) for \(0<u<2\). Thus the expected fraction
of mismatched raw levels on \(\mathcal G\) is at most
\(u/2+C h_a/u^2\). On a mismatched pair the absolute difference
changes by at most four, and on a matched pair the raw cost is zero.
Setting \(u=h_a^{1/3}\) bounds the expected raw mean squared error on
\(\mathcal G\) by \(O(h_a^{1/3})\). Since \(\Pr(\mathcal G)\to1\),
there exists a draw in \(\mathcal G\) with mean squared error
\(e=O(h_a^{1/3})\). All bin widths and cutoffs above were explicit
functions of the gap.

## Restoring the exact norm

Let \(t_i,v_i\) be the matched raw target and donor magnitudes before
repair. The target has squared sum \(a^2\) exactly. Since
\(\sum_i(v_i-t_i)^2=ae\), the integer
\[
                       D=(a^2-\textstyle\sum_i v_i^2)/32
\]
satisfies \(|D|=O(a^{3/2}\sqrt e+ae)=o(a^{3/2})\).
It is integral because each list has \(a\) entries whose squares are
four modulo 32. Write \(T_j=j(j+1)/2\). The square of level \(4j+2\)
is \(4+32T_j\), so the required change in the selected triangular sum
is \(D\).

If \(D>0\), start a sweep at \(2L\) and choose a terminal level in
\([3L,4L]\). On each traversed edge \(j\to j+1\) assign one target
originally at \(j\) to a donor at \(j+1\), increasing the triangular
sum by \(j+1\). A full sweep supplies \(\Theta(L^2)\) using \(O(L)\)
such moves. Choose a new terminal for each full sweep. If the remaining
increment is smaller than the next full sweep, stop at the longest
prefix whose total fits. For \(D<0\), start at \(4L\), descend to
terminals in \([2L,3L]\) and decrease the sum by \(j\) on the edge
\(j\to j-1\). If \(D=0\) the original matching already has the
required norm. In either direction there are
\(O(|D|/L^2+1)=o(\sqrt a)\) sweeps. Enough distinct terminals are
available, and the \(\gg\sqrt a\) targets at every traversed level
allow a fresh original target for each visit. At the interior levels
of each sweep incoming and outgoing changes in donor demand cancel.
Net demand increases by one at each distinct terminal, and by at most
one more at the partial sweep's terminal. The reserved surplus covers
these increases. Each move has raw squared cost 16 since its original
target was exactly matched. The cost is \(O(|D|/L+L)\) in summed
squares.

The remaining signed increment has magnitude \(s\le4L\). Write \(s\)
in base four and use the disjoint center \(j_0=6L\). For each copy of
a digit at position \(l\), put \(u=2^l\). For a positive increment,
assign two targets at \(j_0\) to donors at \(j_0-u,j_0+u\). For a
negative increment, assign one target from each of these outer levels
to two donors at \(j_0\). The change in magnitude is
\[
                 T_{j_0-u}+T_{j_0+u}-2T_{j_0}=u^2.
\]
Here \(u\le2\sqrt L\), so all levels are inside the reserved band and
disjoint from the sweeps for large \(a\). The center requires at most
\(O(\log a)\) extra donors or targets, and each outer level requires
at most three. The available multiplicities and surplus
\(\gg\lambda\sqrt a\) suffice in both directions. These moves cost
\(32s=O(\sqrt a)\) in raw summed squares, because each pair moves by
\(4u\) on both entries. The corrected donor list has squared sum
exactly \(a^2\). Assign distinct physical rows at each level to meet
the final demands.

Sign and order the rows to match \(By\) against \(-Az\).
The corrected error satisfies
\[
 \frac{\|Az+By\|^2}{a}
    \ll e+\frac{|D|}{aL}+\frac{L}{a}
    \ll h_a^{1/6}+a^{-1/2}.
\]
Now \(x=-A^{\mathsf T}By/a\) has \(Ax=-By\),
\(\|x\|^2=\|By\|^2/a=a\), and
\(\|x-z\|^2=\|Az+By\|^2/a\). Each nonzero score error is an integer
multiple of four, giving the claimed bound on failed native pairs.
For \(d\asymp n/\log n\), we have \(h_a=O((\log a)^{-1/2})\),
which proves the quantitative existence bound. For the randomized
claim, Markov’s inequality before the norm correction gives
\(e\le h_a^{1/6}\) with probability tending to one, since the
probability of \(\mathcal G\) tends to one and the expected error
with its indicator is \(O(h_a^{1/3})\). On that event the same
exact correction has final squared distance \(O(h_a^{1/12})=o(1)\).
