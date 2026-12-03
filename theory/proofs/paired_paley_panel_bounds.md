# Simultaneous row and column pair bounds from Paley panels

For a square sign matrix $`A`$, let $`p_{\rm row}(A)`$ be the fraction
of unordered pairs of distinct rows with nonzero inner product. Define
$`p_{\rm col}(A)`$ in the same way. Call a column *clean* if it is
orthogonal to every other column.

**Theorem.** Fix $`0<\varepsilon<1`$. There are constants
$`\rho_\varepsilon>0`$ and $`C_\varepsilon`$ such that every sufficiently
large $`n`$ divisible by four admits a sampler of ordinary $`n\times n`$
sign matrices with $`r=\lfloor\rho_\varepsilon n\rfloor`$ prescribed
clean columns. Every output satisfies

```math
p_{\rm row}(A)\le\varepsilon,\qquad
 p_{\rm col}(A)\le\frac{C_\varepsilon}{n-1},\qquad
 \mathop{\mathrm{rank}}_{\mathbb R}(A)=n-3r\ge(1-\varepsilon)n .
```

The prescribed columns come from matching signed source rows in each of
a fixed number of Paley panels. Within each panel, any ordered choice
of distinct rows and any signs are allowed. In particular the choices
can be sampled independently across panels. [Random matching of Paley rows](ordinary_paley_pair_sampler.md)

## Panel sizes

Choose a power of two $`K\ge8/\varepsilon`$, and put
$`\delta=\varepsilon/16`$. Take $`p`$ to be the largest prime
$`3\bmod 4`$ with $`p+1\le(1-\delta)n/K`$. The prime number theorem
in this fixed progression gives

```math
b=p+1=(1-\delta)n/K+o(n),\qquad s=n-Kb=\delta n+o(n).
```

Use $`K`$ panels of size $`b`$. The other three will have sizes
$`c_1,c_2,c_3`$ with sum $`s`$ and $`c_j=s/3+o(s)`$.

To obtain these last three sizes for every large $`4\mid s`$, set
$`N=s-3`$. Apply Halupczok's Theorem 1.1 with the two prime variables
in the class $`3\bmod4`$, both intervals starting at $`N/3`$ and of
length $`Y=N^{3/4}`$. The interval and modulus ranges in that theorem
hold for large $`N`$. Its sum of absolute errors bounds the individual
term with $`q_1=q_2=4`$ by $`O(Y^2/\log N)`$. The weighted main term is
$`\gg Y^2`$. At two the prescribed residues force the third prime to
be $`3\bmod4`$, which is admissible since $`N\equiv1\bmod4`$.
The odd-prime local factors are $`1-1/(\ell-1)^2`$ for $`\ell\mid N`$
and $`1+1/(\ell-1)^3`$ otherwise, with product bounded below by a
positive absolute constant. We thus have primes $`p_j\equiv3\bmod4`$
of sum $`N`$ with $`p_j=N/3+O(Y)`$. Set $`c_j=p_j+1`$.
Paley's construction supplies a real Hadamard matrix at each of these
sizes and at $`b`$. [Halupczok, Theorem 1.1 and §3](https://numdam.org/item/10.5802/jtnb.839.pdf#page=4) · [Paley, *On Orthogonal Matrices*](https://doi.org/10.1002/sapm1933121311)

Take

```math
\rho_\varepsilon=\min\{\delta/32,(1-\delta)/(16K)\}.
```

For all sufficiently large $`n`$, $`\rho_\varepsilon n`$ is less than
one eighth of the smallest panel width.
In particular, $`b-r`$ and all $`c_j-r`$ are bounded below by
positive multiples of $`n`$ depending only on $`\varepsilon`$.

## The columns

A panel consists of a set of physical row positions. Store each signed
source row vertically in those positions. In each panel choose the
$`r`$ distinct signed rows to be matched and number them
$`1,\ldots,r`$. In each of the $`K`$ equal panels also number the
remaining source rows arbitrarily from $`r+1`$ through $`b`$, and
give them any fixed signs. Use a Walsh matrix $`H_K=(h_{it})`$ with
all-ones first column.

The first $`Kb`$ columns come in $`b`$ groups of size $`K`$, one for
each label $`u=1,\ldots,b`$. In column $`t`$ of group $`u`$, equal
panel $`i`$ contributes its signed row $`u`$ multiplied by $`h_{it}`$.
When $`u\le r`$, column $`t=1`$ receives signed row $`u`$ in each
of the three residual panels as well. This is the prescribed column
$`P_u`$. In every other position of a residual panel use an unused
source row, meaning one outside the originally matched $`r`$. Reuse
of these rows is allowed.

It remains to supply exactly $`s`$ columns. Fix $`L=3^{2h+1}+1\ge K`$
for some nonnegative integer $`h`$. This is a Paley order with
$`L\equiv4\bmod8`$, so $`\gcd(K,L)=4`$. Every sufficiently large
multiple $`s`$ of four has the form $`s=xK+yL`$ with $`x,y\ge0`$.
Indeed choose $`0\le y<K/4`$ to satisfy $`yL\equiv s\bmod K`$.
Partition the $`s`$ columns into $`x`$ groups of size $`K`$ and
$`y`$ groups of size $`L`$. For a group of size $`d\in\{K,L\}`$,
take $`K`$ distinct rows of a Hadamard matrix of order $`d`$.
Throughout that group, equal panel $`i`$ uses one unused source row,
multiplied successively by the entries of the $`i`$-th of the $`K`$
chosen rows. In each equal panel, cycle through its $`b-r`$ unused
labels as the groups are filled. All residual panels use unused rows
throughout these $`s`$ columns.

We specify some of the residual choices now for the rank argument.
Assign each of the $`s-3r=\sum_j(c_j-r)`$ unused residual directions
to a different one of the last $`s`$ columns. In each assigned column
use that direction in its own panel, leaving its sign free.
In each residual panel fill all remaining slots for unused rows by
cycling through its unused labels. Give these occurrences fixed signs.

Two different prescribed columns are orthogonal separately in every
panel. The inner product of $`P_u`$ with another column of its own
group is $`b\sum_i h_{it}=0`$ for $`t>1`$, since all residual
directions there are unused. In every other group the inner product
vanishes panel by panel. Hence every $`P_u`$ is clean, for every
choice of the free signs.

## Counting pairs on both axes

Take two physical row positions in different equal panels $`i,i'`$.
In each column group their contribution to the row inner product is
the product of two fixed source entries times the inner product of
two distinct Hadamard rows of that group's size. It vanishes. There
are $`\binom K2 b^2`$ such pairs, giving

```math
p_{\rm row}(A)\le1-\frac{K(K-1)b^2}{n(n-1)}
 =1-(1-1/K)(1-\delta)^2+o(1)
 \le 1/K+2\delta+o(1)<\varepsilon .
```


Two columns with different source labels in every panel are
orthogonal. The maximum number $`M`$ of occurrences of any one source
label in any one panel is bounded in terms of $`\varepsilon`$. In
an equal panel a label occurs $`K`$ times among the first $`Kb`$
columns. The cycle for the last $`s`$ columns adds at most
$`L\lceil s/(K(b-r))\rceil`$ occurrences. In a residual panel an
unused label occurs at most $`1+\lceil n/(c_j-r)\rceil`$ times,
including its assigned column. A matched residual label occurs once.
If a panel uses its labels with multiplicities $`f_v`$, the number of
column pairs sharing a label there is at most
$`\sum_v\binom{f_v}{2}\le n(M-1)/2`$. Summing over the $`K+3`$
panels proves

```math
p_{\rm col}(A)\le\frac{(K+3)(M-1)}{n-1}.
```


## Choosing signs to attain the rank

Use source-row coordinates separately inside each panel. This
invertible change of coordinates turns every signed source row into
a signed unit vector. In these coordinates the first $`Kb`$ columns
on the $`Kb`$ equal-panel directions form an invertible square
matrix $`B`$. Grouping by label gives $`b`$ diagonal blocks $`H_K`$
up to signs. For a matched label $`u`$, the average of its $`K`$
equal-panel coordinate rows, oriented to agree with the prescribed
directions, is the indicator of column $`P_u`$. Walsh column sums
give this on its own group, and those directions occur nowhere else.
Each of the three residual coordinate rows of label $`u`$ is the
same indicator up to sign. These $`3r`$ residual rows lie in the span
of the equal-panel rows, so the rank is at most $`n-3r`$.

For the reverse inequality take the minor on the equal-panel
directions and the $`s-3r`$ unused residual directions. Keep the first
$`Kb`$ columns and the $`s-3r`$ assigned columns, ordered by their
target residual directions. A free sign in an assigned column affects
only its target coordinate. After elimination of $`B`$ the Schur
complement has the form

```math
C+\mathop{\mathrm{diag}}(t_1,\ldots,t_{s-3r}),\qquad t_j\in\{-1,1\},
```

with $`C`$ independent of all the signs. Choose them in order,
starting with the empty leading minor of determinant one. For $`t_j=1`$
and $`t_j=-1`$ the two candidate leading determinants of order $`j`$
differ by twice the preceding nonzero determinant. One choice keeps
the determinant nonzero, and later signs do not affect it. This gives
the required rank by rational elimination. The choice of
$`\rho_\varepsilon`$ gives $`3r\le\varepsilon n`$.

The parameter $`\varepsilon`$ is fixed before $`n`$ grows. The
construction proves an inverse-linear column failure rate and an
arbitrarily small fixed row failure rate in the same square. Its
positive rank deficit also shows that every output still has failed
pairs on both axes. Reaching the Hadamard threshold requires a
construction that removes this deficit.

## Why the groups must be changed

There is a second obstruction which persists even if the sign word
used in an equal panel and group is allowed to be arbitrary. As long
as the columns on that panel within a group are all signs times the
same word, the coordinatewise product of two physical rows is constant
on every group. Their Hamming distance is therefore a multiple of
four, since every group size is a multiple of four. At every
$`n\equiv4\bmod8`$, an orthogonal pair has distance $`n/2\equiv2\bmod4`$.
All pairs within each equal panel fail, giving the uniform lower bound

```math
p_{\rm row}\ge\frac{K b(b-1)}{n(n-1)} .
```

At $`n\equiv8\bmod16`$ no three such rows can be mutually orthogonal.
Otherwise, normalizing one to all ones, the four joint sign patterns
of the other two would each occur $`n/4`$ times. Each pattern occupies
whole groups after the normalization, whereas $`4\nmid n/4`$.

At $`n\equiv4\bmod8`$ one can also bound the number of different
columns a repair must touch. Start with any panel of $`b`$ rows all
of whose mutual Hamming distances are divisible by four. Edit signs
in at most $`t`$ column positions in this panel, and suppose the
result has $`a`$ mutually orthogonal rows. Then $`a\le2t+2`$.
To see this, take the binary words on the $`t`$ positions before and
after editing, and add the first of the $`a`$ words to the others
separately in each copy. For each of the remaining rows this gives
$`u_i=(x_i,y_i)\in\mathbb F_2^{2t}`$. Write
$`Q(x,y)=|y|-|x|\bmod4`$, where the bars denote Hamming weight.
The distance changes of the selected row pairs give
$`Q(u_i)=Q(u_i+u_j)=2\bmod4`$ for distinct nonreference rows
(with $`Q(u_i)=2`$ also when only one such row exists). Since

```math
Q(u)+Q(v)-Q(u+v)=2(u\cdot v)\pmod4 ,
```

their binary Gram matrix has zeros on the diagonal and ones elsewhere.
On $`a-1`$ labels this matrix has rank at least $`a-2`$, since its
kernel is contained in the span of the all-ones vector. Its rank is
at most $`2t`$, proving the bound.

In particular, exact orthogonality of the panel requires
$`t\ge(b-2)/2`$. More generally, Turán's theorem on the graph of
orthogonal row pairs leaves at least $`b^2/(4t+4)-b/2`$ failed pairs
in that panel. At fixed $`K,\varepsilon`$, each equal panel has
$`b\asymp n`$. Bringing its failure count down to $`O(n)`$ already
requires edits in $`\Omega(n)`$ different column positions there.

## Square-root bounds when the number of panels grows

At every sufficiently large multiple of four $`n`$, a growing number
of prime-field Paley panels gives ordinary sign matrices satisfying

```math
p_{\rm row}(A)\le n^{-1/2+o(1)},\qquad
 p_{\rm col}(A)\ll n^{-1/2},\qquad
 r=\lfloor\sqrt n/32\rfloor,\qquad
 \mathop{\mathrm{rank}}_{\mathbb R}(A)=n-3r .
```

Every choice of the matched signed rows works. The fraction of
prescribed columns now tends to zero.

Write $`X=\sqrt n`$. By the prime number theorem in the class
$`3\bmod4`$ choose $`p`$ with $`X<p\le2X`$, and put $`b=p+1`$.
There is a power of two $`T=X^{o(1)}`$ such that every multiple
of $`T`$ between $`X/3`$ and $`X`$ is a Hadamard order. Indeed
an odd part $`q\le X`$ needs at most $`O(\log X/\log\log X)`$
factors of two, uniformly in $`q`$.
[Dyadic Hadamard orders](symmetric_hadamard_orders.md)

Take $`K=T\lfloor(n-8X)/(Tb)\rfloor`$ and $`s=n-Kb`$. For all
large $`n`$ we have $`X/3<K<X`$ and

```math
8X\le s<8X+Tb=X^{1+o(1)} .
```

Use $`K`$ equal panels of width $`b`$ and three further Paley panels
of widths $`c_j=s/3+O(s^{3/4})`$ by the prime estimate above. The
prescribed $`r`$ is less than one eighth of every panel width. In the
first $`b`$ groups of columns replace the Walsh matrix by any
order-$`K`$ Hadamard matrix normalized to have all-ones first column.
Only this normalization and the orthogonality of its rows and columns
entered the proofs of cleanliness and rank.

For the last $`s`$ columns take groups of size $`K`$ until the
remaining width $`R`$ belongs to $`[4K,5K)`$. It is divisible by four.
The same three-prime result writes $`R`$ as the sum of three Paley
orders in $`[K,2K]`$, since $`R/3+O(R^{3/4})`$ lies between these
endpoints for large $`K`$. Thus each group has size between $`K`$
and $`2K`$ and supplies the required $`K`$ orthogonal sign rows.

Cycle through the same unused label numbers in the same order on all
equal panels. The signed rows bearing these labels can still be
chosen independently in each panel. Two columns share a label in
one equal panel exactly when they share one in all of them. The
collision count therefore uses just four lists, one for the equal
panels collectively and one for each residual panel. In the first
list the maximum multiplicity is at most

```math
K+2K\left\lceil s/(K(b-r))\right\rceil=O(X),
```

since $`s=o(n)`$ and $`K(b-r)\asymp n`$. In each residual list it is
at most $`1+\lceil n/(c_j-r)\rceil=O(X)`$, since $`s\ge8X`$.
Consequently $`p_{\rm col}(A)\ll X/n`$, with an absolute constant.
The cross-panel row count gives $`p_{\rm row}(A)\le1/K+2s/n`$,
which is $`n^{-1/2+o(1)}`$. Choosing the pivot signs in the three
residual panels gives exactly the same rank $`n-3r`$ as before.
