# Estimating $n$ signals in $n$ signed measurements

Consider $y=Mx+\varepsilon$, with one unknown real amplitude per column, one measurement per row, and a known $n\times n$ matrix of signs. Assume the noise has mean zero and covariance $\sigma^2 I$, independently of the chosen design. Least squares then has covariance $(\sigma^2/n)G^{-1}$, where $G=M^{\mathsf T}M/n$. An order-$n$ Hadamard matrix gives variance $\sigma^2/n$ in every unit direction. For any invertible sign design the mean variance is at least this large, since $\operatorname{tr}G=n$ and the harmonic mean of its eigenvalues is at most their arithmetic mean.

**Short-border theorem.** Let $H$ be a real Hadamard matrix of order $h$ and put $n=h+d$. If $1\le d=o(\sqrt h)$, the construction below produces, with probability $1-O(d^2/h)$, a square sign matrix $M$ whose singular values lie between $c\sqrt n$ and $C\sqrt n$, for absolute positive constants $c,C$. At least $n-3d$ of its squared singular values equal $h$. In particular its mean variance, as a multiple of $\sigma^2/n$, satisfies

$$
1\le a(M):=\frac1n\operatorname{tr}G^{-1}\le 1+O(d/n).
$$

For each matrix passing the construction's checks, every unit contrast has variance bounded by a constant times $\sigma^2/n$. If the experiment also permits a recorded, independent randomization of input labels and signs, every fixed unit contrast has variance exactly $a(M)\sigma^2/n$ when averaged over that randomization.

The construction uses the random border of Brent, Osborn and Smith, who studied the determinant. Their Lemmas 11–12 give a variance of at most $1/4$ for a diagonal entry of $CH^{-1}B$ in the original unconditioned sampling scheme at every Hadamard order $h\ge4$. Here a rejection step controls those diagonal entries directly. For the exact rectangular design obtained by taking columns of a Hadamard matrix, Koukouvinos and Seberry give the corresponding weighing-design optimality in Theorem 6. [Brent, Osborn and Smith, §5](https://arxiv.org/abs/1402.6817) · [Koukouvinos and Seberry, p. 93](https://documents.uow.edu.au/~/jennie/WEBPDF/1997_05.pdf#page=3)

## Choosing and checking the border

Draw a uniform sign column $b$ of length $h$. Let $c$ be the sign vector of $H^{\mathsf T}b$, choosing fresh independent fair signs at zero coordinates. Retain the pair if

$$
F(b):=c^{\mathsf T}H^{-1}b=\|H^{\mathsf T}b\|_1/h\ \ge\ \sqrt h/(2\sqrt3).
$$

Each entry of $H^{\mathsf T}b$ is distributed as a sum $S$ of $h$ independent fair signs. From $\mathbb E S^2=h$ and $\mathbb E S^4=3h^2-2h$, Hölder's inequality gives $\mathbb E|S|\ge (\mathbb E S^2)^{3/2}/(\mathbb E S^4)^{1/2}\ge\sqrt{h/3}$. Thus $\mathbb E F(b)\ge\sqrt{h/3}$. Cauchy–Schwarz gives $F(b)\le\sqrt h$, so each trial is retained with probability at least $p_0=1/(2\sqrt3)$.

Before conditioning, both $b$ and $c$ have second-moment matrix $I$. For $c$, take any two columns of $H$. After changing the input signs, the two corresponding forms are $U+V$ and $U-V$, where $U,V$ are independent sums of $h/2$ fair signs. Interchanging $U,V$ reverses the second form and preserves the first. At a tie the assigned sign has conditional mean zero. Thus the expected product is zero. After conditioning, the second-moment matrices of both vectors are bounded above by $p_0^{-1}I$, by testing against the square of any linear form.

Take $d$ independent retained pairs $(b_i,c_i)$. Form $B$ from the columns $b_i$, $C$ from the rows $c_i^{\mathsf T}$, and let $D$ be any $d\times d$ sign matrix. Write

$$
M=\begin{pmatrix}H&B\\ C&D\end{pmatrix},\qquad F=CH^{-1}B.
$$

For $i\ne j$, condition on one of the two independent pairs. The second-moment bound gives $\mathbb E(b_i^{\mathsf T}b_j)^2,\mathbb E(c_i^{\mathsf T}c_j)^2\le h/p_0$. It also gives $\mathbb E F_{ij}^2\le1/p_0$, because $\|H^{-\mathsf T}c_i\|_2=1$. The diagonal of $F/\sqrt h$ lies in $[p_0,1]$. Consequently the three matrices

$$
B^{\mathsf T}B/h-I,\qquad CC^{\mathsf T}/h-I,\qquad
(F-\operatorname{diag} F)/\sqrt h
$$

each have expected squared Frobenius norm at most $d(d-1)/(p_0 h)$. Require the first two norms to be at most $1$ and the third to be at most $p_0/4$. Markov's inequality gives simultaneous success probability $1-O(d^2/h)$, and unsuccessful borders can be discarded. Since $\|D\|_2\le d$, eventually $\|D\|_2/\sqrt h\le p_0/4$. The Schur complement $(D-F)/\sqrt h$ then has least singular value at least $p_0/2$. In $M/\sqrt h$ the upper left block is orthogonal, both off-diagonal blocks have norm at most $\sqrt2$, and the Schur complement and its inverse have bounded norm. Block elimination gives absolute upper bounds on $\|M/\sqrt h\|_2$ and $\|(M/\sqrt h)^{-1}\|_2$.

For any $v\in\ker C\cap\ker(B^{\mathsf T}H)$, the vector $(v,0)$ is an eigenvector of $M^{\mathsf T}M$ with eigenvalue $h$. This gives at least $h-2d=n-3d$ eigenvalues. Their contribution to $a(M)$ is at most $n/h=1+O(d/n)$, and the other at most $3d$ eigenvalues contribute $O(d/n)$ by the lower singular-value bound.

For the randomization in the theorem, use $MP$ in place of $M$, where $P$ is a uniform signed permutation independent of the noise, and record $P$ for reconstruction. Conditional on $P$, least squares is unbiased. Averaging $P^{\mathsf T}G^{-1}P$ first over column signs removes the off-diagonal entries, and averaging over column permutations makes each diagonal entry $a(M)$. This proves the asserted covariance for any fixed signal.

## Stable signal processing with one fixed binary transform

Suppose the noise is spherically symmetric with covariance \(\sigma^2 I\).
Let \(Z\) have the noise law divided by \(\sqrt n\). An ideal orthogonal
acquisition returns \(x+Z\). For a fixed invertible sign design \(M\),
write \(M=Q\sqrt{nG}\) with \(Q\) orthogonal. Since \(Q^{\mathsf T}\varepsilon\)
has the same law as \(\varepsilon\), ordinary inversion returns a vector
with law \(x+G^{-1/2}Z\). We can therefore use the *same* \(Z\) to
compare the two outputs at every signal.

In fact this coupling minimizes the mean squared Euclidean distance
over all ways to pair the two outputs. In an eigenbasis of \(G\),
Cauchy–Schwarz bounds each coordinate cross moment of the two centered
outputs by the product of their standard deviations. The common draw
attains equality in every coordinate. Writing \(W_2\) for the square
root of this minimum gives
\[
 W_2^2=\frac{\sigma^2}{n}\operatorname{tr}(G^{-1/2}-I)^2
       \ \le\ \sigma^2\bigl(a(M)-1\bigr).
\]
Indeed \(\operatorname{tr}G=n\), so convexity gives
\(\operatorname{tr}G^{-1/2}\ge n\). The equality is a special case of
the classical distance formula for elliptical laws.
[Gelbrich's formula](https://doi.org/10.1002/mana.19901470121)

Consequently, if changing the decoded signal by a vector \(v\) can
change a reported score by at most \(L\|v\|_2\),
the two expected scores differ by at most \(L\sigma\sqrt{a(M)-1}\).
For example, distance to any prescribed signal set has \(L=1\).
A denoiser that is nonexpansive in Euclidean norm also preserves the
same root-mean-square discrepancy bound for its vector output.
For example, the implementation's exact certificate \(a(M)\le 1.0001\)
would guarantee root-mean-square discrepancy at most \(0.01\sigma\)
at the chosen width. The short-border theorem with \(d=n^{o(1)}\) gives
\(W_2\le\sigma n^{-1/2+o(1)}\) at every sufficiently large width.
The ideal noise vector itself has root-mean-square norm \(\sigma\).
This guarantee holds for a fixed assignment of the signals to columns,
including at spherical noise laws concentrated on one sphere.

The power \(n^{-1/2}\) in this comparison is sharp already at odd widths.
Write \(\lambda_j\) for the eigenvalues of \(G\) and
\(\delta_j=\lambda_j^{-1/2}-1\). If any \(\lambda_j\ge2\), then
\(\|\delta\|_2\ge1-1/\sqrt2\). Otherwise
\[
 |\delta_j|=\frac{|\lambda_j-1|}{\sqrt{\lambda_j}(1+\sqrt{\lambda_j})}
             \ \ge\ \frac{|\lambda_j-1|}{2+\sqrt2}.
\]
The column parity calculation below gives \(\|G-I\|_F^2\ge2/3\) for
odd \(n>1\) and for \(n>2\) congruent to two modulo four. In either
case \(\|\delta\|_2\ge1/5\), so every invertible square sign design at
these widths has \(W_2\ge\sigma/(5\sqrt n)\).

For Gaussian noise one can even see this discrepancy in the expectation
of a single real-valued score. At \(x=0\), use coordinates \(z_j\)
in the eigenbasis of \(G\). When \(\delta\ne0\), the function
\(f(z)=\sum_j\delta_j |z_j|/\|\delta\|_2\) is 1-Lipschitz by
Cauchy–Schwarz. The change in its expectation is exactly
\(\sqrt{2/\pi}\,\sigma\|\delta\|_2/\sqrt n=\sqrt{2/\pi}\,W_2\),
using the mean absolute value of a centered normal variable. Thus
the same exponent is sharp for a bound uniform over all 1-Lipschitz
scores of the ordinary decoded signal.

## Computing the actual noise cost

For independent Gaussian noise, using a fresh assignment of labels and
signs each time also controls the joint distribution of the decoded
signal. Ordinary least squares approaches the ideal observation in total
variation in every dimension as the width grows. [Joint distribution and proof](square_sign_gaussian_law.md)

The square sign encoder and decoder take a supplied lower-order donor
and verify the relative mean variance of the actual border by rational
arithmetic. To see why only a small inverse is needed, put
\(R=H^{-1}B,\ L=CH^{-1},\ F=CH^{-1}B,\ K=D-F\).
Block elimination writes \(M^{-1}\) as \(\operatorname{diag}(H^{-1},0)\)
plus \(\binom{R}{-I}K^{-1}(L,-I)\). Taking its squared Frobenius norm gives
\[
 a(M)=1+\frac2h\operatorname{tr}(F K^{-1})+
 \operatorname{tr}\!\left(K^{-\mathsf T}(I+B^\mathsf T B/h)
                           K^{-1}(I+CC^\mathsf T/h)\right).
\]
Thus users can certify the actual mean variance of a square design,
including at finite sizes where an asymptotic error term would give
little guidance. The generator has a finite retry budget.
[Construction and decoder](../code/short_border_signal.py) ·
[Exact comparisons with full matrix inverses](../tests/test_short_border_signal.py)

## Rates and a finite check

The short-interval theorem supplies a lower donor at distance $d\le W(n)=2^{K3^{\log^*n}}$ for some absolute $K$ and all sufficiently large $n$. Indeed, apply its forward interval bound at $n-W(n)$, using monotonicity of the width. If the donor has order $n$, it already attains $a(M)=1$. Otherwise the theorem above gives $a(M)-1\le O(W(n)/n)=n^{-1+o(1)}$. [Short-interval manuscript, Corollary 2](../../manuscripts/hadamard_orders_in_short_intervals.tex)

For the dimensions in which exact orthogonality is impossible, the exponent $-1$ has an elementary lower bound. Put $z=\|G-I\|_F$. Each eigenvalue $\lambda$ of $G$ satisfies $\lambda\le1+z$, so

$$
n(a(M)-1)=\sum_{\lambda}\frac{(\lambda-1)^2}{\lambda}\ \ge\ \frac{z^2}{1+z}.
$$

For odd $n$, every off-diagonal integer column inner product is odd, hence $z^2\ge1-1/n$. If $n\equiv2\pmod4$, divide the columns by the parity of their number of minus signs. Within each class the inner products are $2\pmod4$. The two classes contain at least $n(n-2)/2$ ordered pairs of distinct columns in total within classes, so $z^2\ge2-4/n$. Thus every nonsingular sign design in either range, for $n>2$, has $a(M)-1\ge c'/n$ for an absolute $c'>0$.

For a direct check take $H$ to be the order-four Sylvester matrix in its usual recursive order, $d=1$, $b=c=(1,1,1,-1)^{\mathsf T}$ and $D=(-1)$. Then $H^{\mathsf T}b=2b$ and $M^{\mathsf T}M=4I_5+ww^{\mathsf T}$ with $w=(b^{\mathsf T},1)^{\mathsf T}$. Its eigenvalues are $9,4,4,4,4$, giving $a(M)=10/9$. Over all sixteen possible $b$ at this donor order, the unconditioned $F(b)$ equals $1$ eight times and $2$ eight times, verifying the diagonal variance $1/4$.
