# Two Paley matrix calculations used in the pair estimates

## Real support in a prime-field Paley matrix

Let $q$ be a prime congruent to three modulo four, and let $F$ be the order-$`(q+1)`$ Paley matrix in its cyclic convention.
Row and column permutations or sign changes preserve the support
sizes in the argument. Write the finite part of a real input vector
$x$ as $f$ and the finite part of $Fx$ as $g$, reversing the output
labels if the symmetric convention was used. For the quadratic
character $\chi$, with $\chi(0)=0$,

```math
g=x_\infty\mathbf1+(\chi-\delta_0)*f .
```

Use the unnormalized discrete Fourier transform on $\mathbb F_q$
and set $\tau=\widehat\chi(1)$. At a nonzero frequency $j$ the
substitution $s=jx$ gives $\widehat\chi(j)=\chi(j)\tau$.
The number $\tau$ is purely imaginary since $\chi(-x)=-\chi(x)$.
It is nonzero by invertibility of the Fourier transform, since
$\widehat\chi(0)=0$ and $\chi$ is nonzero.

For $f\ne0$ the function $h=g+(1-\tau)f$ is nonzero, because $f,g$
are real. Its transform vanishes at the $(q-1)/2$ nonzero squares.
Tao's uncertainty principle on the cyclic group of prime order says
that the support sizes of any nonzero function and its Fourier
transform sum to at least $q+1$. Applying it to $h$ gives

```math
|\mathop{\mathrm{supp}}f|+|\mathop{\mathrm{supp}}g|
        \ \ge\ |\mathop{\mathrm{supp}}h|\ \ge\ (q+1)/2 .
```

[Tao, Theorem 1.1](https://arxiv.org/pdf/math/0308286#page=2)

If the only nonzero coordinate of $x$ is the infinity coordinate, $Fx$ has full support.

## The half-width integer basis

Write $`\chi`$ for the quadratic character of $`\mathbb F_p`$,
extended by zero at zero, and $`Q_{xy}=\chi(x-y)`$.
Use the Paley matrix with all ones in its infinity row and column
and finite square $`Q-I`$. Its row Gram follows from
$`Q^{\mathsf T}=-Q`$, $`Q\mathbf1=0`$ and
$`QQ^{\mathsf T}=pI-J`$.
The half-differences between the infinity row and the finite rows
on the finite columns form the zero-one circulant

```math
D=(J-Q+I)/2.
```

Its generating set is zero together with the nonzero quadratic
nonresidues. In particular its row sum is $`(p+1)/2`$.

Let $`p\equiv3\pmod4`$ be prime, $`t=(p-1)/2`$, and $`S`$ any $`t`$
consecutive finite labels, read cyclically. Write $`R=\mathbb F_p\setminus S`$.
Take just the $`t+1`$ finite rows $`R`$ and the columns $`S\cup\{\infty\}`$
of the normalized Paley matrix. Their square sign panel $`B`$ satisfies

```math
|\det B|=2^t.
```

This is the smallest positive determinant magnitude of any sign matrix of
this size, since subtracting one row from the others gives a factor $`2^t`$.
Its rows generate the full parity lattice in $`\mathbb Z^{t+1}`$.

The determinant was evaluated by Robin Chapman, who also determined its
sign for $`p>3`$. To identify his matrix, translate $`S`$ to
$`\{0,\ldots,t-1\}`$ and put the infinity column last. The first $`t`$
rows of $`B^{\mathsf T}`$ have entries $`\chi(t+j-i)`$ for
$`1\le i\le t`$ and $`1\le j\le t+1`$. Its last row is all ones. This is
the matrix $`D_p`$ in the proof of Chapman's Theorem 5.
[Chapman, *Determinants of Legendre symbol matrices*, §4, Theorem 5](https://www.impan.pl/shop/publication/transaction/download/product/83684#page=9)

Here is a proof of the magnitude by reduction modulo every prime. Put
$`U=[\mathbf1,D_{R,S}]`$, with $`D`$ as above. In characteristic
$`\ell\ne p`$, take a primitive $`p`$-th root $`z`$ in a splitting
field and set $`f(x)=D_{x,0}`$, so $`D_{xy}=f(x-y)`$. A column relation
in $`U`$ gives a scalar $`\lambda`$ and a vector $`\alpha`$ on $`S`$.
Extend $`\alpha`$ by zero and write

```math
g_x=\lambda+\sum_y f(x-y)\alpha_y.
```

The relation says that $`g`$ is supported on $`S`$. If $`S`$ starts at $`s`$, let
$`P(X)=\sum_{j=0}^{t-1}\alpha_{s+j}X^j`$ and
$`T(X)=\sum_{j=0}^{t-1}g_{s+j}X^j`$. With the convention
$`\widehat f(r)=\sum_x f(x)z^{rx}`$, the constant has zero transform
at every $`r\ne0`$, and the common factor $`z^{rs}`$ cancels. Hence
$`T(z^r)=\widehat f(r)P(z^r)`$ there. The two quadratic classes give
two transform values $`u,v`$, each attained $`t`$ times. In characteristic
two their sum is one. In odd characteristic their difference is, up to
sign, a nonconstant eigenvalue of $`Q`$, whose square is $`-p`$ by
$`Q^2=J-pI`$. Thus $`u\ne v`$ in both cases. Each of $`uP-T`$ and
$`vP-T`$ has degree less than $`t`$ and vanishes at $`t`$ distinct
points. Both vanish identically, so $`P=0`$ and then $`\lambda=0`$.

In characteristic $`p`$, the relation on $`R`$ becomes

```math
2\lambda+\sum_{y\in S}\alpha_y\bigl(1-(x-y)^t\bigr)=0
                    \qquad(x\in R)
```

by Euler's criterion. This polynomial has degree at most $`t`$ and
vanishes at $`t+1`$ points. Its coefficients of degrees $`t,t-1,\ldots,1`$
give the moment equations $`\sum_y\alpha_y y^j=0`$ for
$`0\le j<t`$, since the corresponding binomial coefficients are
units modulo $`p`$. Vandermonde invertibility gives $`\alpha=0`$,
and the constant term now gives $`\lambda=0`$.

Thus $`U`$ is square and nonsingular modulo every prime, so
$`|\det U|=1`$. Subtract the infinity column from every finite column of
$`B`$. The resulting finite block is $`-2D_{R,S}`$, giving the asserted
determinant magnitude. The sign rows lie in the parity lattice, whose
index in $`\mathbb Z^{t+1}`$ is also $`2^t`$, so they generate it.
In particular, for **any** $`J_0\subseteq S`$, the rows of
$`[\mathbf1,D_{R,J_0}]`$ generate $`\mathbb Z^{1+|J_0|}`$ by projection
of the unimodular row basis. Projecting $`B`$ to any nonempty set of
columns likewise gives the full parity lattice on those coordinates.

One may restore the infinity row and any finite rows in $`S`$ without
changing the parity lattice, since the square basis is already present.
This permits deletion of any consecutive interval of at most $`t`$
finite rows contained in $`S`$. If the prescribed row and column
positions start at different labels, permute the row labels separately
when placing the Paley block. The proof also works for the transposed
Paley matrix. Replacing $`Q`$ by $`-Q`$ interchanges the two Fourier
values and changes the sign of the positive-degree terms in the
characteristic-$`p`$ calculation.
