# Recovering a polynomial number of deleted fourth-root rows

Let $N=2m\ge6$ with $m$ odd. Fix a full fourth-root Hadamard matrix $H$ of width $N$. Suppose every prime exponent in $m$ is at most $E$. Some set of

$$
                 \gg_E \bigl(N/\omega(m)\bigr)^{1/(2E+1)}
$$

rows can be deleted and recovered from the other rows, up to phases and order. Here $\omega(m)$ counts rational prime divisors. For a uniformly random deletion of $d$ rows the same recovery succeeds with probability tending to one if $\omega(m)d^{2E+2}=o(N)$ and $E$ is fixed. The conclusions hold for every input matrix at the indicated width.

The recovery test itself takes a prefix of mutually orthogonal fourth-root rows. Whenever it passes, it constructs a full matrix. The deletion argument shows that any full matrix admits prefixes that pass. It does not construct a prefix at an order where existence is unknown.

At every sufficiently large width $N\equiv2\bmod4$ we also construct $N/2-O_A(N/(\log N)^A)$ orthogonal fourth-root rows whose Gaussian integer linear equations can be solved for arbitrary right-hand sides divisible by $1+i$. For real sign rows the corresponding result holds at every sufficiently large multiple of four, with arbitrary even integral right-hand sides and the same height estimate. Both constructions are given below, with the sizes of the unknown entries left unrestricted.

## The lattice from the retained rows

Suppose the retained prefix $P$ has $N-d$ rows, where $1\le d<N$. Write $\pi=1+i$, $D=\{z\in\mathbb Z[i]^N:\sum z_j=0\bmod\pi\}$, and $K=NI-P^*P$. The [projected lattice calculation](quaternary_adjacent_column_completion.md#a-lattice-containing-other-forced-lines) shows that the vectors of squared length $N$ in $KD/\pi$ are eligible fourth-root columns. Distinct projective lines of that length are mutually perpendicular and every completion must contain their conjugate rows. Thus a prefix with $d$ such lines completes, and its lattice determines all the missing rows.

To study a deletion from $H$, let $Y$ be the $d$ missing rows and write $\Gamma=YD/\pi$. Then $\Gamma\subseteq\mathbb Z[i]^d$, and multiplication by $Y^*$ identifies it with $KD/\pi$ while multiplying squared lengths by $N$. The deletion recovers every missing row by this shell precisely when $\Gamma=\mathbb Z[i]^d$. Indeed the unit vectors of an integral coordinate lattice are the coordinate vectors times phases, and containing all coordinate vectors is equivalent to equality.

Here is an exact local criterion. For an odd Gaussian prime $\rho$ dividing $N$, reduce entries modulo $\rho$. Then

$$
 \Gamma=\mathbb Z[i]^d
 \quad\Longleftrightarrow\quad
 \operatorname{rank}_{\rho}Y=d
 \quad\text{for every such }\rho .
$$

Since $D$ contains $\pi e_j$ for each coordinate vector, $\Gamma$ contains all columns of $Y$, hence contains $N\mathbb Z[i]^d$ by $YY^*=NI_d$. At an odd prime $\pi$ is invertible, so the span of $\Gamma$ there equals the span of the columns of $Y$. The Smith form now leaves only the prime $\pi$ to check.

Normalize a retained row to all ones and all first-column entries to one. Row phases send $\Gamma$ to a coordinate rephasing, and column phases preserve $D$. At $\pi$, the generators furnished by $\pi e_1$ and $e_j-e_1$ reduce to the all-ones column and the columns of the binary imaginary masks on the missing rows. The $N-1$ nonconstant masks form a circuit: their binary Gram is $I+J$, its only possible dependence sums all the masks, and they lie in the $(N-2)$-dimensional space of even words with zero first coordinate. Hence proper subcollections are independent. For $d=N-1$ the extra all-ones column pairs nontrivially with the unique dependence because $N-1$ is odd. This proves full rank at $\pi$ for every $d<N$. [Mask calculation](quaternary_adjacent_column_completion.md#recovering-a-random-set-of-deleted-rows)

## How many rows can lie in a small modular span?

Fix an odd Gaussian prime $\rho$ with exponent $e$ in $N$. For any set of rows $T$, put $s=|T|$ and $r=\operatorname{rank}_\rho H_T$. Then

$$
       s\le F_e(r),\qquad
       F_e(r)=\sum_{j=0}^e \binom{r+2j}{2j+1}.
$$

For $e=1$ the argument is short. Write $A=H_T$. The left kernels of $A$ and $\bar A$ modulo $\rho$ pair to zero under the ordinary bilinear dot product. In fact for lifts $x,y$ their product $x^{\mathsf T}A\bar A^{\mathsf T}y=Nx^{\mathsf T}y$ is divisible by $\rho^2$, so $x^{\mathsf T}y$ vanishes modulo $\rho$. It follows that $s\le r+\operatorname{rank}_{\rho}\bar A$. The conjugate of each entry is its cube. Cubing a linear combination of $r$ basis rows coordinatewise puts the result in the span of their $\binom{r+2}{3}$ degree-three monomials, giving the bound. For an inert rational prime $p\equiv3\bmod4$ of exponent one, conjugation is a field automorphism of $\mathbb F_{p^2}$, so the sharper bound $s\le2r$ holds.

At a repeated factor use the local ring $R=\mathbb Z[i]_{(\rho)}$. Fix $r$ basis rows modulo $\rho$ and, for each row of $A$, lift its $r$ coefficients to $R$. Let $z$ denote a coordinate of the lifted linear combination, so that $z\equiv\zeta\bmod\rho$ for the actual entry $\zeta\in\mu_4$. For positive integers $a,b$ the respective polynomials

$$
 \begin{aligned}
 f_a(z)&=z\sum_{j=0}^{a-1}\binom{-1/4}{j}(z^4-1)^j,\\
 g_b(z)&=z^3\sum_{j=0}^{b-1}\binom{-3/4}{j}(z^4-1)^j
 \end{aligned}
$$

agree with $\zeta$ modulo $\rho^a$ and $\bar\zeta$ modulo $\rho^b$. The coefficients belong to $\mathbb Z[1/2]$. Indeed the formal fourth root of $1+X$ with constant coefficient 1 is obtained recursively by division by 4, and its inverse and inverse cube have coefficients in the same ring. Substitute $z=\zeta(1+w)$, where $w\in\rho R$. The formal fourth root of $(1+w)^4$ is $1+w$, which gives both congruences after truncation.

The polynomial $f_a$ uses degrees $1,5,\ldots,4a-3$ and $g_b$ uses $3,7,\ldots,4b-1$. Choose $a=\lfloor e/2\rfloor+1$ and $b=e+1-a$. Their combined degree lists comprise precisely the odd integers from 1 through $2e+1$. Substitution of a linear combination of the $r$ basis rows expresses the two approximations as combinations of at most $M_a,M_b$ coordinatewise monomials respectively. Counting the monomials at each degree gives $M_a+M_b=F_e(r)$ when each list is counted in full.

Let $V$ be the left kernel over $R$ of the $s$-by-$M_a$ coefficient matrix of the first approximation, and $W$ the corresponding kernel for the second. Each kernel is a direct summand of $R^s$, because the image is a free module over the local principal ideal domain. Their reductions therefore have dimensions at least $s-M_a$ and $s-M_b$. For $x\in V$ and $y\in W$, the coordinates of $x^{\mathsf T}A$ are multiples of $\rho^a$, and those of $\bar A^{\mathsf T}y$ are multiples of $\rho^b$. Now $a+b=e+1$ gives $\rho^{e+1}\mid Nx^{\mathsf T}y$. The reductions of $V,W$ are perpendicular, and the sum of their dimensions is at most $s$. Rearrangement proves $s\le F_e(r)$.

## Choosing the rows

Start with $\ell$ row indices independent modulo every odd Gaussian prime divisor of $m$. At a given $\rho$, all rows lying in their span have rank $\ell$ together, so there are at most $F_{e_\rho}(\ell)$ such rows, including the $\ell$ already chosen. Count Gaussian primes up to associates, including both primes over a split rational prime. If

$$
       \ell+\sum_{\rho\mid m}\bigl(F_{e_\rho}(\ell)-\ell\bigr)<N,
$$

we may choose one more row independently at every prime. The least $\ell$ for which this inequality fails is a lower bound on the size of an available deletion. When $m$ is squarefree, with $u$ inert and $v$ split rational prime divisors, the improved estimate above replaces the left side by $(1+u)\ell+2v\binom{\ell+2}{3}$.

For exponents at most $E$, there are at most $2\omega(m)$ primes to count and $F_E(\ell)=O_E(\ell^{2E+1})$ for $\ell\ge1$. This proves the asserted deletion size. For sampling without replacement, condition on the first $\ell$ indices remaining independent. At most $\sum_{\rho\mid m}(F_{e_\rho}(\ell)-\ell)$ of the $N-\ell$ possible next rows spoil independence. Summing this bound divided by $N-\ell$ over $0\le\ell<d$ gives failure probability $O_E(\omega(m)d^{2E+2}/N)$ for $d\le N/2$.

One consequence covers a density-one set of odd half-widths. For any function $g(N)\to\infty$, there is such a set on which a uniform deletion of $\lfloor N^{1/g(N)}\rfloor$ rows succeeds with probability tending to one for every full input matrix. Indeed, take $E(N)=\lfloor\min(\sqrt{g(N)},(\log N)^{1/3})\rfloor$. The odd integers with some prime exponent exceeding $E(N)$ have density zero: for any fixed cutoff $B$ their upper relative density is at most $2\sum_{k\ge3}k^{-B-1}$ once $E(N)\ge B$. On the other widths use the explicit bound $F_E(d)\le(E+1)(d+2E+1)^{2E+1}$. Then $d\,\omega(m)F_E(d)=N^{o(1)}$, since $E/g\to0$, $E\log(E+2)=o(\log N)$ and $\omega(m)=O(\log N)$. The explicit failure bound just proved is $N^{-1+o(1)}$. This density statement concerns how many rows can be recovered from an existing square. The rank argument for real sign matrices gives related deletion bounds over the rational primes. [Real projected-lattice argument](theta_lattice_completion.md#choosing-the-deletion-when-the-squarefree-quotient-is-even)

The [Gaussian integer checks](../tests/test_quaternary_projected_lattice.py) compute the lattice index from a real integer Hermite normal form. They compare it against the modular ranks at widths 6, 10 and 18. At width 10 one deletion has different ranks at the two primes above 5 and leaves index five. Another such deletion contains exactly one of the five coordinate unit lines. At width 18 the nine-row control has index one, and a ten-row deletion has index 81.

## Prescribing integral row sums in a partial frame

There is a consequence at every sufficiently large width $N=2m$ with $m$ odd, without a square input. One can construct $d$ mutually perpendicular fourth-root rows $Y$ for which every $b\in\mathbb Z[i]^d$ admits a solution

$$
                Yz=(1+i)b,\qquad
                z\in\mathbb Z[i]^N,\qquad \sum_jz_j=0\bmod(1+i).
$$

For each fixed $A>0$ one can take $d\ge N/2-O_A(N/(\log N)^A)$ at every sufficiently large such width. Thus the prescribed row sums have no additional integral restriction. The entries of the solution vector $z$ are Gaussian integers whose sizes may exceed one.

Take the largest power of two $Q\le N/2$, and put $R=N-Q$. Then $N/4<Q\le N/2$ and $R\equiv2\bmod4$. At width $R$ use the [pointwise construction of a fourth-root frame](quaternary_group_contrast_choices.md) of height $h\ge R/2-o(R)$. Concatenate $\min(Q,h)$ of its rows with distinct rows of an order-$Q$ Walsh matrix. This gives orthogonal rows at width $N$. Reserve one row and normalize it and the first column to ones. Let $Y$ consist of the remaining $d=\min(Q,h)-1\ge N/4-o(N)$ rows.

The Gram of the Walsh part is $QI_d$, so $Y$ has full row rank modulo every odd Gaussian prime. For any subset of the nonconstant rows the binary Gram of its imaginary masks is $I+J$. A dependence would have to be the all-ones word and could occur only for an odd number of rows. Adding the all-ones column to the masks eliminates that dependence. The argument at the ramified prime therefore works for this partial frame. Because $YY^*=NI$, the local criterion gives $YD/\pi=\mathbb Z[i]^d$ at this first choice of height.

To reach the stated height, choose a real Paley block of width $Q=q+1$ with $\gcd(Q,N)=2$ in place of the Walsh block. Put $X=N/2$, $H=X/(\log X)^A$ and take $X-H\le q<X$ with $q\equiv-1\bmod4$ prime. There are $\gg_A H/(\log X)^2$ such primes for which $q+1$ has no odd prime factor at most $X^{1/10}$. Here are the details of the sieve at this interval length. For odd squarefree $d$ the conditions $q\equiv-1\bmod4$ and $d\mid q+1$ give a single reduced class modulo $4d$. The local density relative to the primes in the fixed class is $1/\varphi(d)$. The odd-prime product $\prod_{p\le z}(1-1/(p-1))$ with $p=2$ omitted is comparable to $1/\log z$. Apply the dimension-one lower-bound sieve with level $X^{2/5}$ and $z=X^{1/10}$, whose logarithmic ratio is four. The main term is $\gg H/(\log X)^2$ by the prime number theorem with its classical remainder. The sum of absolute distribution errors is $O_B(X/(\log X)^B)$ for every fixed $B$, by Bombieri–Vinogradov at both endpoints: each modulus $4d$ occurs once and $4d\le4X^{2/5}$. Taking $B>A+3$ proves the lower bound. [Ford, sieve theorems and shifted primes](https://ford126.web.illinois.edu/sieve2023.pdf#page=35) · [Prime-count form of Bombieri–Vinogradov](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0010437X2500747X#page=3)

At most ten prime divisors of $m=X$ exceed $X^{1/10}$, and each excludes at most $H/X^{1/10}+1$ candidates. After removing those with $(q+1,m)>1$, the count is still $\gg_A H/(\log X)^2$. As $q$ varies, the even remainders $R=N-q-1$ occupy a translated interval of length $H+O(1)$. All but $O_A(H/(\log H)^3)$ of its even widths have an orthogonal fourth-root frame of height at least $R-R/(\log H)^A$. This removes fewer candidates than remain. Choose one of the surviving primes and concatenate its order-$Q$ Paley matrix with the frame at $R$ as before. Both components supply $N/2-O_A(N/(\log N)^A)$ rows. The Paley Gram $QI$ gives full rank at every odd prime dividing $N$, which is all the local criterion requires. [Near-full frames in translated intervals](quaternary_scalar_group_frames.md) · [Paley's construction](https://doi.org/10.1002/sapm1933121311)

In particular an exact correction can preserve a prescribed congruence on every entry. If $v\in\mathbb Z[i]^N$ and $Yv=\alpha\pi b$ for a nonzero Gaussian integer $\alpha$, solve $Yz=\pi b$ with $z\in D$. Then $v-\alpha z$ is exactly orthogonal to the rows in the column convention and agrees with $v$ modulo $\alpha$ in every position.

There is a direct way to solve for $z$ once $Y=[P\mid F]$ is given. Here $PP^*=QI$. Choose integers $u,v$ with $uN+vQ=2$. From the generators $Ye_1$ and $Y(e_j-e_1)/\pi$ choose $d$ independent modulo $\pi$. Their square matrix has invertible determinant modulo $2$, so solve for coefficients giving $b$ modulo $2$ and lift each coefficient to $0,1,i$ or $1+i$. The corresponding integral combination of $\pi e_1$ and $e_j-e_1$ gives $z_0\in D$ with $c=(b-Yz_0/\pi)/2$ integral. Then

$$
             z=z_0+\pi\left(uY^*c+v(P^*c,0)\right)
$$

belongs to $D$ and has $Yz=\pi b$. The construction uses linear algebra over the four-element ring $\mathbb Z[i]/(2)$ and the integer Euclidean algorithm. Choose $|u|,|v|\le N$. The $d$ lifted generator coefficients give $\|z_0\|_1=O(d)$, so the formula gives $\|z\|_\infty=O(Nd(d+\|b\|_\infty))$.

There is a version for an arbitrary supplied orthogonal frame of height $h$ at the same width, without a Walsh block. Reserve one row and dephase as above. At bounded prime exponent the closure argument uses only the Gram of the supplied rows, and gives $\gg_E(h/\omega(m))^{1/(2E+1)}$ rows with the same integral property when $h/\omega(m)$ grows. Without an exponent bound, a modular span of rank $r\ge1$ has $r$ coordinate pivots determining each of its vectors. The first coordinate equals one on each row, so it can be chosen as a pivot. Every row of the frame in that span is determined by $r-1$ fourth-root entries at the remaining pivots. The four entries stay distinct modulo every odd Gaussian prime, so at most $4^{r-1}$ rows lie in the span. If $2\omega(m)4^{r-1}<h-1$, the spans at all primes together leave a further row to choose.

## Real signs at every multiple of four

Let $n=4m$ be sufficiently large, with $m$ either odd or even. There exists a real sign frame $Y$ of height $d\ge n/2-O_A(n/(\log n)^A)$ and width $n$ with

$$
  Y\{z\in\mathbb Z^n:\ \sum_jz_j\equiv0\bmod2\}=2\mathbb Z^d .
$$

Thus the integer column span of $Y$ consists of every integer vector whose entries have a common parity. Indeed the first column can be normalized to ones, and every sign column is all ones modulo two.

Use the prime selection above with $X=n/2$ and $q\equiv3\bmod8$. For each odd squarefree sieve divisor the two congruences still give one reduced class, now modulo eight times that divisor. The [real translated-interval theorem](scalar_group_ramanujan_intervals.md) supplies the near-full remainder at $R=n-Q$, with $Q=q+1=4s$, $s$ odd and coprime to $m$. Reserve one row and normalize it and the first column to ones. Concatenating the two frames and omitting the reserved row gives the required height. Write $P$ for the Paley part on the selected rows, with the first column taken in this part.

Set $D_n=\{z\in\mathbb Z^n:\sum z_j=0\bmod2\}$ and $\Gamma=YD_n/2$. This lattice is generated by the ones column and the columns of the zero-one matrix marking the minus signs in $Y$, since $2e_1$ and all the $e_j-e_1$ generate $D_n$. It contains the columns of $Y$, hence it contains $n\mathbb Z^d$. At odd $p\mid m$ the Paley Gram $PP^{\mathsf T}=QI_d$ gives full rank. To check the prime 2, restrict the minus-sign matrix to the normalized Paley part and call it $B$. Each selected row there has $Q/2$ minus signs and two distinct rows have $Q/4$ common minus signs. Thus $BB^{\mathsf T}=s(I+J)$. Since $s$ is odd, every nonzero binary dependence of the rows would sum all of them and would require $d$ odd. The ones column rules out that dependence. This proves $\Gamma=\mathbb Z^d$.

The correction is explicit. Choose $u,v\in\mathbb Z$ with $un+vQ=4$. From the generators of $\Gamma$ choose $d$ independent columns modulo 2 and solve for coefficients giving any prescribed $b$ modulo 4. Lift their coefficients to integers to obtain $z_0\in D_n$ with $c=(b-Yz_0/2)/4$ integral. Then $z=z_0+2(uY^{\mathsf T}c+v(P^{\mathsf T}c,0))$ belongs to $D_n$ and gives $Yz=2b$. In particular a vector whose scores are divisible by $2\alpha$ admits a correction in $\alpha\mathbb Z^n$ to an exact null vector for every positive integer $\alpha$. The same coefficient count gives $\|z\|_\infty=O(nd(d+\|b\|_\infty))$. Producing sign entries in a null vector remains an additional requirement.

## Recovering a deletion from a real square

The modular lifting argument also applies to an ordinary real Hadamard matrix $H$ of order $n=4m$ with $m>1$, including even $m$. If every exponent in $m$ is at most $E$, put

$$
                 k=2\left\lceil\frac{E+1}{2}\right\rceil-1 .
$$

One can delete and recover $\gg_E(n/\omega(m))^{1/k}$ rows from any such $H$. A uniformly random $d$-row deletion succeeds with probability tending to one when $\omega(m)d^{k+1}=o(n)$. For $E=1$ this recovers the earlier linear bound. The same argument applies to repeated rational prime factors, including 2.

Fix one row which will be retained. Normalize it and the first column to ones, and restrict the selection to the other $n-1$ rows. For a uniform deletion this is equivalent to first distinguishing one uniformly random retained row. On row indices $T$ let $B_T$ mark the minus signs, and append a column of ones to get $A_T=[\mathbf1\mid B_T]$. Orthogonality gives $B_TB_T^{\mathsf T}=m(I+J)$. The real projected lattice recovers all the missing rows precisely when $A_T$ has full row rank at each $p\mid m$. The proof of this local criterion allows repeated prime factors. [Real lattice criterion](theta_lattice_completion.md#choosing-the-deletion-when-the-squarefree-quotient-is-even)

Fix $p^e\Vert m$ and write $r=\operatorname{rank}_p A_T$. For a lift $z$ of a binary entry $\epsilon$ modulo $p$, the integer polynomial

$$
    \beta_a(z)=\sum_{j=a}^{2a-1}\binom{2a-1}{j}z^j(1-z)^{2a-1-j}
$$

agrees with $\epsilon$ modulo $p^a$. Indeed $\beta_a$ is divisible by $z^a$ and $1-\beta_a$ by $(1-z)^a$. Use lifted coefficients on $r$ independent rows of $A_T$ as before. In evaluating the polynomial on a coordinate, the basis entries are binary, so all positive powers of a basis entry equal the entry itself. The approximation to accuracy $p^a$ factors through at most

$$
                  M_a(r)=\sum_{j=1}^{\min(r,2a-1)}\binom rj
$$

squarefree monomials. Take $a=\lceil(e+1)/2\rceil$ and $b=e+1-a$. Kernel vectors $x,y$ of the two coefficient matrices give $p^a\mid x^{\mathsf T}A_T$ and $p^b\mid A_T^{\mathsf T}y$ coordinatewise. In particular both coordinate sums vanish to their respective precisions. The identity

$$
 (x^{\mathsf T}B_T)(B_T^{\mathsf T}y)
    =m\left(x^{\mathsf T}y+\bigl(\textstyle\sum x_i\bigr)
                                 \bigl(\textstyle\sum y_i\bigr)\right)
$$

therefore gives $p\mid x^{\mathsf T}y$. Reducing the direct-summand kernels modulo $p$ proves $|T|\le M_a(r)+M_b(r)$. This is $2r$ when $e=1$ and $O_E(r^k)$ whenever $1\le e\le E$ and $r\ge1$. The greedy and uniform-sampling arguments above now apply to the $n-1$ eligible indices and the $\omega(m)$ rational primes. These conclusions use no assumption that $H$ comes from a fourth-root matrix.
