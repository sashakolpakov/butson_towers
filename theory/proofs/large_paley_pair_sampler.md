# Keeping nearly half the Paley rows

At every sufficiently large multiple of four $`n`$, one can draw an odd integer matrix $`Y`$ with at least


```math
a=\frac n3-O\!\left(\frac{n\log\log n}{\log n}\right)
```


ordinary sign rows and as many ordinary sign columns, each orthogonal to every other line on its axis. The construction first chooses an exterior, then solves two integer linear systems with a free square block. For **every** rule for choosing that block, let $`p_n`$ be the probability that two uniformly chosen distinct rows have nonzero inner product. One may instead sample columns, or choose fairly between the two axes. In each case there is an absolute $`c>0`$ such that


```math
\Pr(Y\text{ is Hadamard})\ \ge\ 1-e^{-cn}-1000p_n,\qquad
 p_n\ \le\ \frac{(n-a)(n-a-1)}{n(n-1)}=\frac49+o(1).
```


The second inequality counts all pairs outside the prescribed rows or columns as possible failures. To obtain Hadamard probability tending to one from the first inequality, one still needs a choice of the free block and exterior for which $`p_n=o(1)`$. [Integer corner construction](integral_paley_join.md) · [Pair test for a smaller random exterior](paley_pair_sampler.md)

## Source orders and the pool of labels

Write $`u=K\log\log n/\log n`$, where $`K`$ is a sufficiently large absolute constant specified by the threshold estimate below. Use the dyadic grid $`Q=2^{\lceil C\log n/\log\log n\rceil}`$ of Hadamard orders. Take a prime $`p\equiv n-1\bmod Q`$ in


```math
\left(\frac{2n}{3}+4un,\ \frac{2n}{3}+4un+n^{3/5}\right].
```


For the left endpoint $`x`$, the interval length divided by $`\varphi(Q)`$ exceeds $`x^{17/30+\epsilon}`$ for some fixed $`\epsilon>0`$. The prime-progression estimate applies, and the $`O(\sqrt n\log^2 n)`$ contribution of proper prime powers is smaller than the main term. Thus $`b=p+1`$ is a Paley order and $`a=n-b`$ is a multiple of $`Q`$ asymptotic to $`n/3`$, hence a Hadamard order. In particular $`b\sim2n/3`$ and $`b/2-a=6un+O(n^{3/5})`$. Fix any order-$`a`$ Hadamard matrix $`A`$. [Dyadic grid](symmetric_hadamard_orders.md#gaps-and-a-principal-submatrix-at-any-large-order) · [Prime split for partial rows](partial_row_join.md) · [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/html/2507.08296v2#S1)

Let $`F`$ be the normalized Paley matrix of order $`b`$. On each axis, independently, randomly order its $`b`$ row labels and take the first $`M=\lfloor(1/2-2u)b\rfloor`$ as a pool $`P`$. We will keep exactly $`a`$ labels. The number discarded, including the final trimming, is $`D=M-a=o(b)`$, with $`D>ub`$ for large $`n`$.

The method can extend a smaller set of lines already exposed in the same draw. Let $`\alpha>0`$ be the constant in the small-subset lattice theorem and expose the first $`r=\lfloor\alpha b/2\rfloor`$ labels on each axis. They constitute a set $`S_0\subset P`$. Keeping their original order preserves the corresponding full rows $`[A_{1:r,:}\ B_0]`$ and full columns $`[A_{:,1:r}^{\mathsf T}\ C_0]^{\mathsf T}`$, where $`B_0,C_0`$ are the two exposed arrays. [Small-subset lattice theorem](random_paley_row_lattice.md)

## Removing the modular dependencies

For a prime $`q\mid b`$, use the row-rank test over $`\mathbb F_q`$ on the augmented incidence matrix $`V`$ of the Paley array. A set of labels passes every such test precisely when its sign columns generate the entire integer lattice of vectors of common coordinate parity. Write $`\nu_q(T)=|T|-\mathop{\mathrm{rank}}_{\mathbb F_q} V_{T,:}`$ for the number of deletions needed at one prime. [Integer lattice and the tests at two](random_paley_row_lattice.md#the-finite-field-tests-for-the-integer-lattice)

In each self-dual case, let $`h_q(t)`$ be the probability that the vector at a given label lies in the span of the other labels selected independently with probability $`t`$. Double transitivity and duality give $`h_q(1/2)=1/2`$ and


```math
h_q'(t)\ge c_0\log(b-1)\,h_q(t)(1-h_q(t)),\qquad 1/4\le t\le1/2,
```


with $`c_0>0`$ absolute. Integrating the derivative of the log odds gives $`h_q(1/2-u)\le \exp(-c_0u\log(b-1))`$. Choose $`K`$ so that $`c_0K>6`$. For large $`n`$ the bound is at most $`(\log b)^{-5}`$. In the remaining binary case every proper set is independent. [Threshold proof and binary alternatives](random_paley_row_lattice.md) · [Kudekar et al., Theorem 19(a)](https://arxiv.org/pdf/1601.04689#page=7)

Take the first $`N`$ labels of the same random ordering with $`N`$ independently binomial of parameters $`b,1/2-u`$. This gives a Bernoulli set $`T`$. A basis of its selected rows leaves exactly $`\nu_q(T)`$ rows outside the basis, each spanned by other selected rows. Hence $`\mathbb E\nu_q(T)\le b h_q(1/2-u)`$ in the self-dual cases. On $`N\ge M`$ we have $`\nu_q(P)\le\nu_q(T)`$ by inclusion. The complementary event has probability at most $`\exp(-c_1 u^2 b)`$ by binomial concentration. The exceptional binary case has $`\nu_2(P)=0`$, as $`M<b`$. There are at most $`\log_2 b`$ primes to check, so


```math
\mathbb E\sum_{q\mid b,\ q\ {\rm prime}}\nu_q(P)
                    =O\bigl(b(\log b)^{-4}\bigr)=o(ub).
```


Reject a proposal if $`S_0`$ fails a test or if the sum of the deficits exceeds $`ub`$ on either axis. The small-subset theorem and Markov's inequality give joint acceptance probability $`1-o(1)`$. For each prime choose a basis of $`P`$ containing the independent set $`S_0`$. Remove the union of the complements of these bases. This removes at most $`ub<D`$ labels. All remaining labels are independent at every prime. Retain $`S_0`$ and trim to $`a`$ labels in any order. The resulting arrays $`B,C`$ have the required parity lattices. On acceptance the $`r`$ exposed lines on each axis have been extended by $`a-r=\Theta(n)`$ lines.

One can cap the procedure at $`n`$ independent proposals. If none passes, use $`a`$ labels from a deterministic consecutive half-width basis on each axis. This always supplies both lattices, and the fallback probability is at most $`2^{-n}`$ for large $`n`$. The assertion about keeping a random seed applies to an accepted proposal. [Consecutive basis](paley_sampler_inputs.md#the-half-width-integer-basis) · [Cropped Paley panels](paley_panel_completion.md#cropping-the-paley-rows-while-retaining-a-half-width-panel)

## Why the deletions preserve real support

We show that, except on an event of probability $`e^{-\Omega(b)}`$, **every** deletion of $`D`$ labels from $`P`$ leaves an array whose real kernel has no nonzero vector supported on at most $`b/20`$ columns. Fix a column set of size $`1\le s\le b/20`$. The rows of $`F`$ restricted to those columns span $`\mathbb R^s`$. If the rows remaining after deletion lose rank there, they lie in a hyperplane spanned by $`s-1`$ rows of the full restriction. Indeed, extend a basis of the surviving span to $`s-1`$ such rows. For $`s=1`$, take the zero subspace.

Extend a normal vector of this hyperplane by zeros off the chosen columns to obtain $`x\ne0`$. Let $`z`$ be the number of full Paley rows annihilating $`x`$. Then $`z\le b/2+s\le 11b/20`$. Indeed, when $`x`$ has nonzero finite part, prime-field Fourier uncertainty gives a sum of at least $`b/2`$ for the sizes of the finite supports of $`x`$ and $`Fx`$. If $`x`$ is supported only at infinity, $`Fx`$ is everywhere nonzero. At most $`D`$ labels from outside the hyperplane can have been sampled in the pool if all are to be removed. [Real Paley support inequality](paley_sampler_inputs.md#real-support-in-a-prime-field-paley-matrix) · [Arbitrary omissions](local_join_criterion.md#a-prime-field-paley-support-bound-for-arbitrary-omissions) · [Tao, Theorem 1.1](https://arxiv.org/pdf/math/0308286#page=2)

For this hyperplane the probability that the uniform size-$`M`$ pool has at most $`D`$ such labels is


```math
\sum_{j=0}^D
               \frac{\binom{b-z}{j}\binom z{M-j}}{\binom bM}.
```


This probability increases with $`z`$, by inclusion of zero sets, so use $`z=\lfloor 11b/20\rfloor`$ for the upper bound. Write $`H(t)=-t\log t-(1-t)\log(1-t)`$. Since $`D=o(b)`$, uniformly for $`0\le j\le D`$ the first numerator factor is $`\exp(o(b))`$, while $`(M-j)/z=10/11+o(1)`$. The logarithm of the denominator is $`b\log2+o(b)`$. Including the $`D+1`$ possible values of $`j`$, the log probability is at most


```math
b\bigl[(11/20)H(10/11)-\log2+o(1)\bigr].
```


There are at most $`\binom bs\binom b{s-1}`$ choices for the columns and spanning rows. Summing over $`s\le b/20`$ adds at most $`b[2H(1/20)+o(1)]`$ to the log bound. The resulting upper bound on the limiting exponent per label is


```math
2H(1/20)+(11/20)H(10/11)-\log2<-0.12.
```


Thus with exponentially high probability every such hyperplane has more than $`D`$ witnesses in the pool. The claim includes all deletions made to repair modular rank and all labels dropped to reach size $`a`$. It applies on both axes by a union bound. Conditioning on joint acceptance divides the exceptional probability by $`1-o(1)`$. Adding the probability of the deterministic fallback leaves an exceptional probability at most $`e^{-cn}`$ for some $`c>0`$.

## Counting failed pairs and the one-third limit

For the accepted or fallback arrays the integer corner construction returns


```math
Y=\begin{pmatrix}A&B\\ C^{\mathsf T}&Z\end{pmatrix},
          \qquad ZB^{\mathsf T}=-C^{\mathsf T}A^{\mathsf T},
          \qquad CZ=-A^{\mathsf T}B,
```


with $`Z`$ odd integral. All $`a`$ prescribed rows and columns have squared norm $`n`$ and are orthogonal to all their peers. Put $`\Delta=YY^{\mathsf T}-nI`$. Its first $`a`$ rows and columns vanish. Each of the first $`a`$ columns of $`Y`$ belongs to its kernel, because $`\Delta Y=Y(Y^{\mathsf T}Y-nI)`$. Hence the rows and columns in the remaining block of $`\Delta`$ lie in $`\ker C`$. The transpose argument gives $`\ker B`$ for the column defect. [Solving for the odd corner](integral_paley_join.md#solving-the-two-integer-equations-together)

On a good exterior put $`\ell=\lfloor b/20\rfloor+1`$. If a defect is nonzero, one nonzero column meets at least $`\ell`$ nonzero rows. Each such row contributes at least $`\ell-1`$ off-diagonal entries. For a square matrix, a zero defect on one axis is equivalent to a zero defect on both. A zero defect forces the odd entries to be signs, by the row norms. An imperfect draw on a good exterior therefore fails on at least $`\ell(\ell-1)/(n(n-1))`$ of the ordered distinct pairs on each axis. This lower bound tends to $`1/900`$, and exceeds $`1/1000`$ for all sufficiently large $`n`$. Accounting for the exceptional exteriors gives the lower bound on Hadamard probability in the opening display. The upper bound on $`p_n`$ holds for every draw because every failed pair lies among the last $`b=n-a`$ labels.

The fraction $`1/3`$ has a precise scope. Suppose an $`a\times b`$ sign array $`B`$ satisfies $`BB^{\mathsf T}=bI_a`$, its columns generate the full common-parity lattice, $`4\mid b`$, and $`b>4`$. Then $`a\le b/2`$. When an odd prime $`q`$ divides $`b`$, the lattice condition forces rank $`a`$ over $`\mathbb F_q`$, while the row space is totally isotropic, of dimension at most $`b/2`$. Otherwise $`b`$ is a power of two divisible by eight. Switch columns to make the first row all ones and apply the lattice isomorphism


```math
x\longmapsto (x_1,(x_1-x_2)/2,\ldots,(x_1-x_a)/2).
```


The transformed rows have full rank over $`\mathbb F_2`$. They are the ones row and the negative-position indicators of the other sign rows. These indicators have weight $`b/2`$, and distinct indicators intersect in $`b/4`$ positions by orthogonality. Since $`8\mid b`$, the transformed row space is self-orthogonal, again giving $`a\le b/2`$. With $`n=a+b`$ this bounds the size of the prescribed square Hadamard block by $`n/3`$. A particular completion may have further orthogonal sign lines.
