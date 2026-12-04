# Random Paley rows generate the integer parity lattice

Let $`p\equiv3\pmod4`$ be prime, $`b=p+1`$, and $`H`$ the normalized
Paley matrix of order $`b`$. There is an absolute $`\alpha>0`$ with the
following property. For any $`1\le a\le\alpha b`$, choose $`a`$ row labels
uniformly without replacement and let $`B`$ be the corresponding rows
of $`H`$. With probability tending to one as $`p\to\infty`$, their
integer column span is

```math
\{x\in\mathbb Z^a:x_i\equiv x_j\pmod2\text{ for all }i,j\}.
```

The estimate is uniform in $`a`$. It also holds if the infinity row must
be included or must be omitted.

## The finite-field tests for the integer lattice

Write $`Q_{xy}=\chi(x-y)`$ for finite labels, with $`\chi(0)=0`$. The
infinity row and column of $`H`$ consist of ones and its finite square
is $`Q-I_p`$. Define

```math
D=(J_p-Q+I_p)/2,\qquad
             V=[\mathbf1_b,\widetilde D],
```

where $`\widetilde D`$ is $`D`$ with a zero infinity row adjoined. Write
$`S`$ for the chosen row labels. The infinity column of $`B`$ is
$`\mathbf1_a`$, and its differences from the finite columns are twice
the columns of $`\widetilde D_{S,:}`$. Thus $`B`$ generates the parity
lattice exactly when $`V_{S,:}`$ generates $`\mathbb Z^a`$. Indeed,
$`2x=u\mathbf1_a+2\widetilde D_{S,:}v`$ forces $`u`$ even, and multiplying
any representation of $`x`$ by $`2`$ gives the converse.

The column lattice of $`V_{S,:}`$ contains that of $`B`$, which contains
$`b\mathbb Z^a`$ because $`BB^{\mathsf T}=bI_a`$. By Smith normal form
it suffices to show that $`V_{S,:}`$ has full row rank modulo every
prime $`q\mid b`$.

For odd $`q\mid b`$, the column spaces of $`V`$ and $`H`$ over
$`\mathbb F_q`$ are the same. This space $`L_q`$ is self-dual for the
ordinary dot product. Its columns are orthogonal because
$`H^{\mathsf T}H=bI_b`$. Its dimension is at least $`b/2`$ because $`H`$
has a half-width square minor with determinant $`\pm2^{b/2-1}`$.
[Paley interval minors and Chapman's determinant](paley_sampler_inputs.md#the-half-width-integer-basis) · [Cropped Paley panels](paley_panel_completion.md#cropping-the-paley-rows-while-retaining-a-half-width-panel)

For $`q=2`$, write $`\beta=(p+1)/4`$. The integer identities

```math
DD^{\mathsf T}=D^{\mathsf T}D=\beta(I_p+J_p),
        \qquad D\mathbf1_p=D^{\mathsf T}\mathbf1_p=2\beta\mathbf1_p
```

follow from $`Q^{\mathsf T}=-Q`$, $`Q\mathbf1_p=0`$ and $`Q^2=J_p-pI_p`$.
If $`\beta`$ is odd, $`I_p+J_p`$ has binary rank $`p-1`$, so $`D`$ has
binary rank $`p-1`$ as well. The ones column of $`V`$ is independent
of the incidence columns because its infinity coordinate is one.
Every column has even weight. Their span has dimension $`p=b-1`$
and its only nonzero dual word is $`\mathbf1_b`$. Every proper
subset of the rows of $`V`$ is therefore independent over $`\mathbb F_2`$.

If $`\beta`$ is even, the same identities show that the columns of
$`V`$ are self-orthogonal over $`\mathbb F_2`$. They have rank at least
$`b/2`$ because the half-width square $`[\mathbf1,D_{R,T}]`$ is unimodular,
where $`T`$ consists of $`(p-1)/2`$ consecutive finite labels and $`R`$ is
its finite complement. Thus their binary span $`L_2`$ is self-dual.
[Unimodularity of the augmented incidence matrix](paley_sampler_inputs.md#the-half-width-integer-basis) · [Cropping the augmented panel](paley_panel_completion.md#cropping-the-paley-rows-while-retaining-a-half-width-panel)

## Symmetry of the row-dependence tests

The coordinate action of $`\mathrm{PSL}_2(\mathbb F_p)`$ preserves all
the row-independence tests just described. To see the signs in this
action, take projective representatives $`v_\infty=(1,0)`$ and
$`v_t=(-t,1)`$ and put $`T_{ij}=\chi(\det(v_i,v_j))`$. Then
$`H=\mathop{\mathrm{diag}}(1,-I_p)(I_b+T)`$. For $`g\in\mathrm{SL}_2(\mathbb F_p)`$
write $`gv_i=\lambda_i v_{gi}`$. The signed permutation
$`e_i\mapsto\chi(\lambda_i)e_{gi}`$ preserves $`T`$ under conjugation
by invariance of the determinant. Thus permuting the row labels of $`H`$
by $`g`$, and making suitable row switches, is the same as permuting
and switching its columns. Over an odd field this preserves independence
of the row labels. On labels the group acts doubly transitively. It
acts transitively on the projective line, and the stabilizer of
infinity contains all translations of the finite labels.

For the binary incidence test let $`w_j=(\mathbf1_b-H_{:,j})/2`$
modulo two, including $`w_\infty=0`$. A projective row permutation
$`\pi`$ acts by $`\pi w_j=w_{\tau j}+y+\epsilon_j\mathbf1_b`$, where
$`y`$ records the row switches and $`\epsilon_j`$ the switch on column
$`j`$. Taking $`j=\infty`$ shows that $`y`$ belongs to the span of
$`\mathbf1_b`$ and the $`w_j`$. Hence that span, which is the column
space of $`V`$ modulo two, is preserved by the ordinary coordinate
permutation $`\pi`$.

## From one label to a whole random subset

Consider any of the self-dual spaces $`L_q`$ above. Take a generator
matrix with row space $`L_q`$ and denote its column at label $`i`$ by
$`u_i`$. Independence of the selected $`u_i`$ is equivalent to full
row rank of $`V_{S,:}`$. Fix $`i`$. Include each of the other $`b-1`$
labels independently with probability $`t`$, obtaining a set $`R`$.
Write

```math
h(t)=\Pr\{u_i\in\mathop{\mathrm{span}}(u_j:j\in R)\}.
```

The event is increasing, and its symmetries are transitive on those
$`b-1`$ labels, by double transitivity. It has $`h(1/2)=1/2`$ exactly.
Indeed $`u_i`$ is in the indicated span precisely when a dual word
supported on $`R\cup\{i\}`$ is nonzero at $`i`$. It is outside the
span precisely when there is a linear functional zero on the
$`u_j`$, $`j\in R`$, and nonzero on $`u_i`$. Applying this functional to
the full generator gives a word of $`L_q`$ supported on
$`(R\cup\{i\})^c\cup\{i\}`$ and nonzero at $`i`$. Since $`L_q=L_q^\perp`$,
complementation among the other labels exchanges the two events.

The sharp-threshold inequality for a monotone Boolean event with
equal coordinate influences gives

```math
h'(t)\ge c\log(b-1)\,h(t)(1-h(t))
```

for an absolute $`c>0`$ on $`1/4\le t\le1/2`$. Its inputs here are
the binary decisions to include labels. Its constant is independent of
the field defining linear dependence. Integrating the logarithmic
odds from $`1/4`$ to $`1/2`$ gives $`h(1/4)\le(b-1)^{-\gamma}`$ for
some absolute $`\gamma>0`$.
[Kudekar et al., Theorem 19(a)](https://arxiv.org/pdf/1601.04689#page=7)

Intersect $`k`$ independent random subsets of the other labels, each
drawn at probability $`1/4`$. The intersection includes each label
independently at probability $`\rho=4^{-k}`$. If $`u_i`$ lies in the
span of the intersection, it lies in the span of every one of the
$`k`$ sets. Independence gives

```math
h(\rho)\le h(1/4)^k\le(b-1)^{-k\gamma}.
```

Choose a fixed $`k`$ with $`k\gamma>3`$. A dependent subset contains a
label spanned by the others, so a union bound over $`b`$ labels bounds
the probability of dependence by $`b(b-1)^{-k\gamma}`$ at this field.
There are at most $`\log_2 b`$ primes dividing $`b`$. Summing over them
shows that a Bernoulli-$`\rho`$ set passes all the tests with probability
$`1-o(1)`$.

Finally take $`\alpha=\rho/2`$. In a uniform random ordering of the
labels, take the first $`a`$ for the fixed-size sample and the first
$`N`$ for the Bernoulli sample, where $`N`$ is an independent
$`\mathrm{Binomial}(b,\rho)`$ variable. With probability $`1-o(1)`$
we have $`N\ge a`$, and independence over all fields passes to every
subset. This proves the uniform fixed-size assertion. At any fixed
size, simultaneous success is invariant under the transitive
projective action. Conditional on success the probability of including
infinity is therefore $`a/b`$, exactly as without conditioning. Requiring
that particular label to be included or omitted leaves the success
probability unchanged.
