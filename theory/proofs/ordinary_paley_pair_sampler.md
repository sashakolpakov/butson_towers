# Detecting a failed sign completion with one row pair

Fix $`k`$ and $`\beta>0`$. Suppose that $`n`$ is the sum of $`k`$ prime-field Paley orders $`b_j\ge\beta n`$. Write $`F_j`$ for a Paley matrix of order $`b_j`$. We construct $`r=\lfloor\rho n\rfloor`$ orthogonal sign columns, where $`0<\rho\le\beta/8`$, and fill the other columns with signs. With probability at least $`1-\exp(-cn)`$ over the first $`r`$ columns, **every** such filling that keeps these columns orthogonal to all the others has the following property. Either the square is Hadamard or at least a fixed fraction $`\kappa>0`$ of its row pairs have nonzero inner product. The constants depend only on $`\rho,\beta`$.

The hypothesis on the widths holds at every sufficiently large multiple of four with $`k=3`$ and $`b_j=n/3+O(n^{3/4})`$. Apply Halupczok's ternary prime theorem to $`N=n-3`$, prescribing the first two primes to be $`3\bmod4`$ in intervals of length $`N^{3/4}`$ near $`N/3`$. The third is then $`3\bmod4`$ as well. Adding one to each prime gives the three orders. The fixed-modulus details and a second choice of widths appear in the companion proof. [Halupczok, Theorem 1.1](https://numdam.org/articles/10.5802/jtnb.839/) · [Widths and simultaneous bounds on both axes](paired_paley_panel_bounds.md)

## The protected columns

In panel $`j`$, independently permute the labels of the $`b_j`$ rows of $`F_j`$. For $`\alpha=1,\dots,r`$, concatenate the $`\alpha`$-th chosen row from every panel, switching its sign independently in each panel and at each $`\alpha`$. Stack the resulting length-$`n`$ words as the rows of $`P`$. Distinct words use distinct rows in every panel, so $`PP^{\mathsf T}=nI_r`$. Form the square $`Y=[P^{\mathsf T}\ Z]`$ by choosing each column of $`Z`$ in $`\{-1,1\}^n\cap\ker P`$. These choices can depend on one another and on $`P`$. There is always at least one choice. Concatenating any unused source row from each panel gives an eligible column.

There exists $`\eta>0`$ such that, with probability at least $`1-\exp(-cn)`$, every nonzero real $`x\in\ker P`$ has at least $`L=\lceil\eta n\rceil`$ nonzero coordinates. To prove it, fix a set $`S`$ of $`s<L`$ physical coordinates. If the restriction of the $`r`$ rows to $`S`$ has rank less than $`s`$, some $`s-1`$ of the rows span all of them on $`S`$. Here we take $`\eta<\rho/2`$, so a smaller spanning set can be padded. Fix those $`s-1`$ row indices, reveal their labels and signs, and choose a nonzero real normal $`x`$ on $`S`$ determined by the revealed data.

At least one panel component $`x_j`$ is nonzero. At least $`b_j/2-s`$ rows in that panel have nonzero inner product with $`x_j`$. This follows from the real Paley support inequality, using Fourier uncertainty over the prime field. A vector supported only at the infinity coordinate has nonzero inner product with every row. [Paley support inequality and its proof](paley_sampler_inputs.md#real-support-in-a-prime-field-paley-matrix) · [Arbitrary omissions](local_join_criterion.md#a-prime-field-paley-support-bound-for-arbitrary-omissions) · [Tao, Theorem 1.1](https://arxiv.org/abs/math/0308286)

Reveal the other $`r-s+1`$ rows one at a time. No more than $`r`$ labels of panel $`j`$ have been used. Conditional on all past choices, the probability of a nonzero contribution from that panel is at least $`(b_j/2-s-r)/b_j\ge1/4`$ if $`\eta\le\beta/8`$. Once this contribution is nonzero, at most one of its two signs cancels the contributions from the other panels. The probability that the row annihilates $`x`$ is therefore at most $`7/8`$. Exposing a full history at each step justifies multiplying these conditional bounds.

The chance that some $`S`$ has deficient rank is at most

```math
\sum_{1\le s\lt L}\binom ns\binom r{s-1}(7/8)^{r-s+1}.
```

For small enough fixed $`\eta`$ this is at most $`\exp(-cn)`$. For example, the logarithm of the product of the two binomial factors is at most $`2\eta n\log(e/\eta)+o(n)`$; the last factor contributes at most $`-(\rho-\eta)n\log(8/7)+O(1)`$. This proves the support claim.

## The probability bound

Let $`D=YY^{\mathsf T}-nI`$. Since $`PZ=0`$ and $`PP^{\mathsf T}=nI_r`$, we have $`PD=0`$. Every column of $`D`$ therefore belongs to $`\ker P`$. Its diagonal vanishes because every physical row consists of $`n`$ signs. On the support event, any nonzero column of $`D`$ meets at least $`L`$ nonzero rows. By symmetry each of these rows has at least $`L`$ nonzero entries. Thus a uniformly chosen pair of distinct rows detects a failed square with probability at least $`L^2/[n(n-1)]\ge\eta^2`$.

Take $`q_r`$ to be the probability of a failed row pair over the random square and the independent uniform pair. Then every filling law as above satisfies

```math
\Pr(Y\text{ is Hadamard})\ \ge\ 1-\exp(-cn)-q_r/\eta^2.
```

For a fair choice between a row pair and a column pair one can substitute $`2p_{\rm mix}`$ for $`q_r`$. The same fixed protected-column law must be used on both sides of this inequality. In particular, $`q_r=o(1)`$ for one fixed choice of $`\rho,\beta`$ would suffice for success with probability tending to one. The [explicit simultaneous filling](paired_paley_panel_bounds.md) gives $`q_r\le\varepsilon`$ and $`q_c=O_\varepsilon(1/n)`$, but its protected-column density depends on $`\varepsilon`$, and its rank is strictly less than $`n`$.

## Allowing some of the prescribed columns to acquire partners

Even if the other columns are filled with arbitrary signs, the test survives a small fraction of spoiled prescriptions. Call a prescribed column spoiled if it has nonzero inner product with at least one of the added columns. Write $`U`$ for the number spoiled. There are constants $`\tau,\eta,c>0`$, depending only on $`\rho,\beta`$, such that for any filling

```math
\Pr(Y\text{ is Hadamard})
 \ \ge\ 1-e^{-cn}-\Pr(U>\tau r)-q_r/\eta^2 .
```

In particular, at fixed panel proportions it suffices to show $`q_r=o(1)`$ and $`\mathbb E U=o(r)`$ to get success probability tending to one. The second estimate concerns the number of prescribed columns that have *any* failed partner. There may be many failed pairs incident to the same spoiled column.

Indeed, the same support conclusion holds after deleting any $`d=\lfloor\tau r\rfloor`$ rows of $`P`$, even if the deletion depends on the completed square. For a fixed set of $`d`$ deletions the remaining $`r-d`$ labels in each panel are still uniform without replacement. The preceding union bound is thus replaced by

```math
\binom rd\sum_{1\le s\lt L}\binom ns\binom{r-d}{s-1}
                 (7/8)^{r-d-s+1}.
```

First choose $`\tau>0`$ small enough that
$`\tau\log(e/\tau)<(1-\tau)\log(8/7)/2`$. The binomial factor for the deletions then consumes less than half the negative exponent at $`s=1`$. Taking $`\eta>0`$ sufficiently small makes the whole expression at most $`e^{-cn}`$. When $`U\le d`$, delete the spoiled columns from the list of prescriptions and pad the deletion list to $`d`$. Each retained column is orthogonal to every other column of the full $`Y`$, so every column of its row Gram defect lies in the kernel of the retained frame. The support count applies as before. Markov's inequality gives $`\Pr(U>\tau r)\le\mathbb E U/(\tau r)`$.

## Which sign columns can repair a panel?

Consider the $`b`$ physical rows belonging to one panel. Call a length-$`b`$ piece of a column *native* if it equals a signed row of the source $`F`$, written vertically. If $`m_i`$ counts use of its $`i`$-th row, then orthogonality of these $`b`$ physical rows requires the matrix $`U`$ of all the other pieces to satisfy

```math
UU^{\mathsf T}=nI_b-F^{\mathsf T}\mathop{\mathrm{diag}}(m_i)F .
```

The eigenvalues on the right are $`n-bm_i`$. When $`b\nmid n`$, positive semidefiniteness and integrality of $`m_i`$ make all $`b`$ eigenvalues strictly positive. At least $`b`$ nonnative pieces are then necessary. Using only native pieces forces $`m_i=n/b`$ for every $`i`$.

For a single panel this linear number of replacements suffices up to an absolute factor, even when some native pieces have been prescribed. Suppose $`4\mid n`$, $`b\le n/4`$ is a large Hadamard order, and distinct signed native rows must occur at prescribed column positions. Take the least integer $`t\equiv n\bmod b`$ with $`t\ge 2b+b^{9/10}`$. Then $`4\mid t`$, $`t<3b+b^{9/10}<n`$, and $`h=(n-t)/b\ge1`$. Use $`h`$ full copies of $`F^{\mathsf T}`$, permuting and signing columns so one copy contains all the prescriptions. At width $`t`$, the unconditional partial Hadamard bound supplies $`t/2-O(t^{113/132+o(1)})>b`$ mutually orthogonal sign rows. Append $`b`$ of them. The result has row Gram $`hbI_b+tI_b=nI_b`$ and at most $`(3+o(1))b`$ nonnative columns. [Partial Hadamard bound, Graham and Shparlinski, §3](https://arxiv.org/pdf/0709.2704#page=6)

The same repair can be made in every panel of width at most $`n/4`$ while keeping the designated column pieces fixed. This sets the diagonal blocks of the row Gram to $`nI_{b_j}`$. Coupling the repairs still requires control of its off-diagonal blocks. A prescribed column $`\alpha`$ stays clean precisely when $`(\sum_jP_jz_j)_\alpha=0`$ for every added column with pieces $`z_j`$, where $`P_j`$ denotes the restriction of $`P`$ to panel $`j`$. The separate Gram calculations give no estimate for the number of spoiled prescriptions.
