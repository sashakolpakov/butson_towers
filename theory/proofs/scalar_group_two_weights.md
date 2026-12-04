# Lifting orthogonal sign rows from width comparable to $n^{179/198}$

Let $r(n)$ denote the maximum number of mutually orthogonal sign rows of
length $n$. At every sufficiently large multiple of four $n$ there are
integers $t\asymp n^{19/198}$ and $M\asymp n^{179/198}$, with $4\mid M$, such that

$$
 r(n)\ge (t-1)r(M),\qquad n-(t-1)M\ll n^{179/198}.
$$

Any orthogonal sign frame at the constructed width $M$ supplies the
stated multiple of its height at $n$. If $H(M)$ exists, the resulting
frame lacks only $O(n^{179/198})$ rows. Even under this hypothesis the
method leaves at least $M$ rows to fill. The prime estimate used below
improves the earlier two-weight exponent $53/58$. The first scalar
construction gave $63/68$. [Earlier scalar lift](scalar_group_deficit.md)

## The Gram identity

Let $g$ be a power of two, $h=q+1$ for a prime $q\equiv3\pmod4$, and
suppose there is a symmetric Hadamard matrix of order $t$. Set
$\ell=t-1$ and $G=gh$. Its normalized core $S$ has row and column sums
$-1$ and satisfies $S^2=tI-J$, where $J=J_\ell$. Use the Paley skew
conference $C$ and symmetric Hadamard $H$ at order $h$, with
$CC^{\mathsf T}=(h-1)I$ and $HC=-CH$.
[Paley matrices and normalization](scalar_group_deficit.md#a-sign-square-with-prescribed-inner-products)

For nonnegative integers $a,b,c$ with $a+b+c=g$, take the disjoint coefficient matrices
$U,V,W$ of a full orthogonal design at order $g$ with these weights.
Form a sign square of side $\ell G$ by setting

$$
 X=U\otimes H\otimes S+V\otimes H\otimes J+
 W\otimes\bigl(I_h\otimes(J-2I)+C\otimes S\bigr).
$$

In the last term the diagonal spatial blocks use $J-2I$ and the
off-diagonal blocks use signed copies of $S$.
[Seberry Wallis, Corollary 4](https://doi.org/10.1016/0097-3165(76)90062-5)

On the constant vector of each group, $S$ acts by $-1$ and $J$ by $\ell$.
On its orthogonal complement $J$ vanishes and $S^2=tI$. The three
substituted matrices are pairwise amicable on both axes. Indeed, the
factors $S,J,I_\ell$ are symmetric and commute, and $HC^{\mathsf T}=CH$ and
$H^{\mathsf T}C=C^{\mathsf T}H$. The mixed terms between distinct
design coefficients therefore cancel. Within the last term its mixed
product vanishes by skew-symmetry of $C$. The three contrast Gram
weights are $th,0,t(h-1)+4$. The corresponding constant Gram weights
are $h,\ell^2h,(\ell-2)^2+h-1$. For each contrast weight $u$ its
constant weight is $\ell^2 h-(t-2)u$.

Consequently, if $d=tG-n$ satisfies

$$
 d=th\,b+(t-4)c,\qquad M=n-\ell G=G-d,
$$

then both Grams have eigenvalue $n$ on vectors summing to zero in each group and
$\ell^2G-(t-2)n=n-\ell M$ on group constants. In the original coordinates
this gives $XX^{\mathsf T}=X^{\mathsf T}X=nI-M(I_G\otimes J)$.
For $0<M\le G$, assign each of $r(M)$ orthogonal sign words of length
$M$ to a distinct group. Append that word to each of the group's
$\ell$ rows. Its contribution $MJ$ cancels the deficit within the
group, and distinct groups remain orthogonal.

## Choosing the widths at each order

Choose a prime $p\equiv3\pmod4$ with $p\asymp n^{19/198}$, by the
prime number theorem in this fixed progression. Set $t=4(p+1)$.
The tensor product of the symmetric Hadamard matrices at orders $4$
and $p+1$ supplies the required matrix at $t$. Choose $g$ dyadic in
$[4\sqrt n,8\sqrt n)$ and put $x=n/(tg)\asymp n^{40/99}$.
Choose the least prime $q>x$ with $q\equiv3\pmod4$ and $p\nmid q+1$,
and set $h=q+1$.

Put $X=3x/2$, $H=X^{21/40}$, and $y=x+H$, so $X/2\le y<X$
for large $x$. The prime minorant of Alweiss and Luo has mean
$\gg1/\log X$ in their comparison interval ending at $y$. At length
$H$, their progression estimate includes modulus four and has
absolute error $O(H/(\log X)^3)$. Thus $(x,x+H]$ contains
$\gg H/\log x$ primes congruent to three modulo four. At most
$H/p+1=o(H/\log x)$ integers there satisfy $p\mid q+1$. This gives
$1<h-x\ll x^{21/40}$ unconditionally for every large $n$.
[Alweiss and Luo, Theorem 2.3](https://arxiv.org/pdf/1707.05437#page=8)

Now $4\mid d=tg(h-x)$, $d>tg$ and $h\sim x$. Since
$ph/g\le (1+o(1))n/(4g^2)<1$, we have $d>pth$. Write $A=th/4$.
As $t/4=p+1$ and $p\nmid h$, $A$ is invertible modulo $p$.
Take the largest integer $b\le d/(th)$ with $A b\equiv d/4\pmod p$.
The bound $d>pth$ ensures $b\ge0$, and

$$
 c=\frac{d/4-A b}{p},\qquad 0\le c<A,\qquad
 b\le\frac{d}{th}=g\,\frac{h-x}{h}=o(g).
$$

Here $A/g\sim n/(4g^2)\le1/64+o(1)$, so $a=g-b-c\ge0$.
The required identity $d=th\,b+(t-4)c$ follows from $4p=t-4$.

Finally, $d=tg(h-x)\ll tg x^{21/40}\ll n^{80/99}$.
Since $G=(n+d)/t\sim n/t$, we get $0<M=G-d\sim n/t$ and $4\mid M$.
The loss from lifting a full frame is $n-\ell M=M+\ell d\ll
n^{179/198}$. Indeed, for $t\asymp n^\tau$ and $g\asymp\sqrt n$ the
two bounds to balance are $n^{1-\tau}$ and
$n^{2\tau+1/2+(21/40)(1/2-\tau)}$. Equating the exponents gives
$\tau=19/198$.
