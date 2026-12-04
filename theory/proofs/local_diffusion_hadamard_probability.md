# The probability that a local diffusion reaches a Hadamard matrix

Suppose a continuous martingale starts at the constant fixed-margin core and ends at a binary core. If each independent Brownian direction acts on at most \(k\) cells, the probability that the bordered signing is Hadamard is at most
\[
                         2\exp\{-n/(e k)\}.
\]
The directions and their rates may depend on the entire history. An adaptive choice of ordinary rectangle moves gives an exponentially small upper bound at every admissible order. There is also an all-order obstruction to the mixed-pair target itself. If \(k/n\le0.18668\), the expected number of failed pairs on the two axes combined is at least \(n\).

## Concentration around a binary word

Let \(X\) be a continuous martingale in \([0,1]^N\) with terminal value \(Y\in\{0,1\}^N\) almost surely. A terminal limit at infinite time is allowed. Write \(\Gamma\) for the density of its matrix of quadratic covariations with respect to the sum of its coordinate brackets. Assume, almost everywhere for this clock, that
\[
                      \Gamma\preceq k\,\operatorname{diag}(\Gamma).
\]
In particular this holds when the covariance is a sum of positive multiples of \(vv^{\mathsf T}\) with each \(v\) supported on at most \(k\) cells. Indeed \((u^{\mathsf T}v)^2\le k\sum_i u_i^2v_i^2\). Directions with overlapping supports are allowed. When several physical moves share a Brownian driver, the covariance test applies to their sum as one direction.

Fix a binary word \(h\). At any stopping time let \(q_i=|X_i-h_i|\) and \(z=\sum_i q_i\). Write \(D\) for the terminal Hamming distance from \(Y\) to \(h\). For every real \(\theta\),
\[
 \mathbb E[e^{\theta D}\mid\mathcal F_t]
 \le \prod_i[1+q_i(e^{k\theta}-1)]^{1/k}
 \le \exp\{z(e^{k\theta}-1)/k\}.
\]
To prove the first inequality, regard the product on its right as a function \(F(q)\). The mismatch coordinates are affine in \(X\), with slopes \(\pm1\), so their covariance \(\Gamma_q\) obeys the same bound. Put \(a_i=(e^{k\theta}-1)/(1+q_i(e^{k\theta}-1))\). The second-derivative term, before multiplication by one half, is
\[
 F^{-1}\operatorname{tr}(\Gamma_q\nabla^2 F)
       = k^{-2}a^{\mathsf T}\Gamma_q a
          -k^{-1}\sum_i a_i^2(\Gamma_q)_{ii}\le0.
\]
For finite \(\theta\) the factors are positive and smooth on the closed cube. Itô's formula and localization make the bounded product a supermartingale. Optional sampling and bounded convergence apply through the terminal limit, where the product equals \(e^{\theta D}\). The second inequality follows from \(1+u\le e^u\).

Sending \(\theta\) to minus infinity gives \(\Pr(D=0\mid\mathcal F_t)\le e^{-z/k}\) by bounded convergence. For \(0<z<d\) the positive choice \(k\theta=\log(d/z)\) gives
\[
 \Pr(D\ge d\mid\mathcal F_t)
 \le \exp\{-[d\log(d/z)-d+z]/k\}.
\]

## First approach to any possible solution

Let \(\mathcal C\subseteq\{0,1\}^N\) be any finite collection with distinct words separated by Hamming distance at least \(d>0\). Suppose the starting point has \(\ell^1\) distance at least \(d/e\) from every word in \(\mathcal C\). Stop on first reaching distance \(d/e\) from the collection. The closed balls of this radius are disjoint since \(2/e<1\), so on a hit the word \(h\) is determined at that time. Every path ending in \(\mathcal C\) hits one of these balls by continuity, including when the terminal value is a limit. Apply the two conditional bounds to the chosen word. Success requires \(D=0\) or \(D\ge d\). At \(z=d/e\) the two upper bounds are each \(\exp[-d/(ek)]\). Consequently
\[
                      \Pr(Y\in\mathcal C)\le 2e^{-d/(ek)}.
\]
This argument counts all possible successful endpoints in one stopping event.

For ordinary Hadamard sign squares take \(d=n\). To see the separation directly, take two distinct Hadamard matrices \(H,H'\) differing in \(s\) cells. Choose a row where they differ, and denote the two row words, viewed as columns, by \(h,h'\). Then \(Hh=H'h'=ne_i\), and
\[
 2n=\|H^{\mathsf T}H(h'-h)\|_\infty
    \le \|H(h'-h)\|_1=\|(H-H')h'\|_1\le2s.
\]
This separation is also the minimum-size theorem for a [real Hadamard trade](https://arxiv.org/abs/1502.02353). The same distance holds in binary coordinates. For the unrestricted cube, the center is at distance \(n^2/2\) from every sign square. For the normalized construction at \(n=4m\) the binary core has side \(v=n-1\), margins \(r=n/2-1\), and center \(X_{ij}=r/v\). Bordering \(2Y-J\) with ones changes no distances between cores. Each eligible core is at distance \(2r(v-r)=n(n-2)/2\) from the center. Both starting distances exceed \(n/e\).

There is a sharper cutoff for success with probability one. Conditional at distance \(z\), the bracket bound for the sum of the mismatch coordinates gives
\[
   \operatorname{Var}(D\mid\mathcal F_t)
     \le k\sum_i q_i(1-q_i)\le kz.
\]
Indeed the expected future bracket of each terminal bit equals its conditional Bernoulli variance. On success \(D(d-D)\le0\), and everywhere \(D(d-D)\le d^2/4\). Hence the conditional probability of failure is at least \(4z(d-k-z)/d^2\). For \(k<d\) stop at first distance \((d-k)/2\) from the collection, provided the start lies outside all these open balls. The same hitting argument gives
\[
          \Pr(Y\in\mathcal C)\le 1-(1-k/d)^2<1.
\]
Thus \(k\ge n\) is necessary for almost-sure Hadamard absorption from either center. In the unrestricted cube this particular cutoff is sharp at any order admitting a Hadamard matrix \(H\). Starting in sign coordinates at zero, run one scalar Brownian motion on each row in turn, in the direction of the corresponding row of \(H\), until the scalar reaches \(\pm1\). Every direction occupies exactly \(n\) cells, and every endpoint is a row signing of \(H\). This establishes sharpness conditional on an available matrix.

## Consequence for the mixed-pair target

Write \(S=e_r+e_c\) for the number of failed unordered row and column pairs combined and \(p=\mathbb ES/[n(n-1)]\). The [pair bound](gram_pair_threshold.md) gives \(S\ge n\) on every imperfect square. The count can be sharpened near a Hadamard matrix. Suppose a sign square \(Y\) differs from a Hadamard matrix \(H\) in \(t>0\) cells, spread over \(r\) rows and \(c\) columns. In changed row \(i\), let \(a_i\) be the number of changes and let \(v_i\) consist of the signs of \(H\) at those positions and zeros elsewhere. The coefficients \(H v_i\) have squared sum \(n a_i\) and maximum absolute value at most \(a_i\), so at least \(n/a_i\) are nonzero. At most \(r\) of them correspond to changed rows. Every other nonzero coefficient gives a failed pair between row \(i\) and an unchanged row, counted only once. Summing over changed rows and applying Cauchy–Schwarz gives
\[
  e_r\ge n\sum_i\frac1{a_i}-r^2\ge r^2(n/t-1).
\]
Likewise \(e_c\ge c^2(n/t-1)\). For \(t\le n\) we have \(r^2+c^2\ge2rc\ge2t\), giving
\[
                         S(Y)\ge 2(n-t),\qquad t>0.
\]
For \(t>n\) this inequality is automatic. Flipping one cell attains equality at \(t=1\).

At first distance \(z\in(0,n/2)\) from a Hadamard matrix, denote the chosen matrix by \(H\) and the terminal Hamming distance from it by \(D\). The martingale property gives \(\mathbb E[D\mid\mathcal F_t]=z\). Applying the last inequality when \(D>0\) and the zero-distance probability bound gives
\[
      \mathbb E[S\mid\mathcal F_t]
      \ge 2n\bigl(1-\Pr(D=0\mid\mathcal F_t)\bigr)-2z
      \ge 2n(1-e^{-z/k})-2z.
\]
Take \(z=k\log(n/k)\) for \(0<k<n\). This is at most \(n/e\), so both standard centers qualify. Put \(a=k/n\). The conditional mean on hitting is at least \(2n[1-a-a\log(1/a)]\). On paths never hitting the region no Hadamard matrix is attained, and \(S\ge n\), possibly with equality. Thus \(\mathbb ES\ge n\) whenever
\[
                    a(1+\log(1/a))\le\tfrac12 .
\]
The unique boundary in \((0,1)\) is \(a=0.18668230885\ldots\). Below it, a positive hitting probability gives \(\mathbb ES>n\). This rules out \(p<1/(n-1)\) under the stated locality condition, from either starting center at every admissible order. The constant is a sufficient obstruction. Establishing a constructive upper bound for more strongly coordinated diffusion remains open.

## Distance to an imperfect endpoint with exactly \(n\) failures

The count above gives \(t\ge n/2\) for every endpoint with \(S=n\). There is a further arithmetic distinction. The [equality classification](gram_pair_equality.md#the-equality-structure) gives \(n/2\) failed row pairs, active degree \(b\), and common edge magnitude \(b w\). Here \(w\) is a positive even matching coefficient of a compressed sign square of order \(M=n/b^2\). If \(s_i\) entries in row \(i\) differ from a proposed Hadamard matrix, each failed edge \(ij\) needs \(s_i+s_j\ge bw/2\), as one changed entry alters the dot by at most two. Summing gives \(b\sum_i s_i\ge nbw/4\). For \(M\ge4\), the compressed order is divisible by four and a third compressed row is perpendicular to both endpoints of a matching edge. Normalize it to ones. The two balanced endpoint words have dot divisible by four, hence \(w\ge4\) and the distance is at least \(n\). The exception \(M=2\) requires \(n=2b^2\), with \(b\) even at an admissible order. Its [rectangle repair](gram_support_repair.md#the-rectangle-and-its-switches) attains distance \(n/2\).

With \(\delta=n\) outside those exceptional orders and \(\delta=n/2\) otherwise, first approach within \(\delta/e\) gives conditional chance at most \(2e^{-\delta/(ek)}\) of ending at \(S\le n\), by the two distance tails. The conditional mean of \(S\) is then at least \((n+1)(1-2e^{-\delta/(ek)})\). For a normalized fixed-margin square at \(n\equiv4\pmod8\), the [clean-row equality criterion](gram_rank_pair_probability.md#equality-and-the-stopping-probability) gives \(S\ge n+1\) at every imperfect endpoint. There the same lower bound for the mean with \(\delta=n\) holds unconditionally.
